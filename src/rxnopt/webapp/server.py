"""Flask web server for the RxnOpt Chemist Studio UI."""

from __future__ import annotations

import argparse
from functools import lru_cache
import json
from pathlib import Path
import re
from typing import Any
import webbrowser

from flask import Flask, Response, jsonify, request, send_file, send_from_directory
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem.Draw import rdMolDraw2D

from rxnopt import (
    CategoricalParameter,
    ChemicalParameter,
    DiscreteNumericalParameter,
    ObjectiveSpec,
    OptimizationConfig,
    ReactionCampaign,
    ReactionSpace,
    StockDispenseSpec,
)
from rxnopt.hte.plate_io import PLATE_DIMENSIONS, build_visual_grid
from rxnopt.space.constraints import CustomPredicateConstraint
from rxnopt.webapp.presets import (
    BUILT_IN_NAME_LOOKUP,
    CHEMICAL_ROLES,
    NUMERICAL_CONDITION_PRESETS,
    REAGENT_PRESETS,
    SOLVENT_BOILING_POINTS_C,
    STARTER_TEMPLATES,
    SUBSTRATE_ROLES,
)

STATIC_DIR = Path(__file__).resolve().parent / "static"


def _slugify(name: str) -> str:
    cleaned = re.sub(r"[^a-zA-Z0-9_-]+", "_", name.strip()).strip("_").lower()
    return cleaned or "campaign"


def _parse_numeric_list(raw: Any) -> list[float]:
    if isinstance(raw, (list, tuple)):
        out = []
        for x in raw:
            try:
                v = float(str(x).strip())
                if np.isfinite(v) and v > 0:
                    out.append(v)
            except ValueError:
                continue
        return out
    if raw is None or str(raw).strip() == "":
        return []
    out = []
    for part in str(raw).split(","):
        s = part.strip()
        if not s:
            continue
        try:
            v = float(s)
            if np.isfinite(v) and v > 0:
                out.append(v)
        except ValueError:
            continue
    return out


def _slug_loading_col(base_name: str, unit: str) -> str:
    clean = re.sub(r"[^a-z0-9]+", "_", str(base_name or "reagent").strip().lower()).strip("_") or "reagent"
    suffix = "mol_pct" if unit == "mol%" else "equiv"
    return clean if clean.endswith(f"_{suffix}") else f"{clean}_{suffix}"


def get_effective_parameters(spec: dict[str, Any]) -> list[dict[str, Any]]:
    """Expand any multi-value substrate or reagent loading (e.g. '5.0, 10.0' mol%) into a numerical parameter."""
    base_params = [dict(p) for p in spec.get("parameters", [])]
    existing = {str(p.get("name", "")).strip() for p in base_params}
    auto_params: list[dict[str, Any]] = []

    for sub in spec.get("substrates", []) or []:
        vals = _parse_numeric_list(sub.get("loading"))
        if len(vals) > 1:
            unit = "mol%" if sub.get("loading_unit") == "mol%" else "equiv"
            col = _slug_loading_col(str(sub.get("name", "substrate")), unit)
            if col not in existing:
                existing.add(col)
                auto_params.append({"name": col, "kind": "numerical", "unit": unit, "values": vals})

    for p in base_params:
        if p.get("kind", "chemical") == "chemical" and p.get("role") != "solvent":
            vals = _parse_numeric_list(p.get("loading"))
            if len(vals) > 1:
                unit = "mol%" if p.get("loading_unit") == "mol%" else "equiv"
                col = _slug_loading_col(str(p.get("name", "reagent")), unit)
                if col not in existing:
                    existing.add(col)
                    auto_params.append({"name": col, "kind": "numerical", "unit": unit, "values": vals})

    return base_params + auto_params


@lru_cache(maxsize=512)
def render_smiles_svg(
    smiles: str, width: int = 180, height: int = 120
) -> tuple[bool, str, float | None, str, str]:
    """Render a 2D chemical structure SVG + exact MW + MolBlock + canonical SMILES via RDKit."""
    s = (smiles or "").strip()
    if not s:
        return False, "", None, "", ""
    mol = Chem.MolFromSmiles(s)
    if mol is None:
        return False, "", None, "", ""
    mw = round(float(Descriptors.MolWt(mol)), 2)
    can_smi = Chem.MolToSmiles(mol, isomericSmiles=True)
    rdMolDraw2D.PrepareMolForDrawing(mol)
    molblock = Chem.MolToMolBlock(mol)
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    opts = drawer.drawOptions()
    opts.bondLineWidth = 1.8
    opts.padding = 0.08
    opts.clearBackground = False
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    return True, drawer.GetDrawingText(), mw, molblock, can_smi


def _evaluate_clause(row_val: Any, op: str, target_val: Any) -> bool:
    try:
        nr = float(row_val)
        nt = float(str(target_val).strip())
        both_num = np.isfinite(nr) and np.isfinite(nt)
    except Exception:
        nr, nt, both_num = 0.0, 0.0, False
    if op == "=":
        return abs(nr - nt) < 1e-9 if both_num else str(row_val) == str(target_val)
    if op == "!=":
        return abs(nr - nt) >= 1e-9 if both_num else str(row_val) != str(target_val)
    if op == ">=":
        return both_num and nr >= nt
    if op == "<=":
        return both_num and nr <= nt
    if op == ">":
        return both_num and nr > nt
    if op == "<":
        return both_num and nr < nt
    return False


def build_space_constraints(spec: dict[str, Any], eff_params: list[dict[str, Any]]) -> list[CustomPredicateConstraint]:
    """Build custom exclusion rules + solvent boiling-point guardrails for ReactionSpace."""
    out: list[CustomPredicateConstraint] = []
    for rule in spec.get("constraints", []) or []:
        clauses = [
            c
            for c in (rule.get("clauses") or [])
            if c.get("param") and str(c.get("value", "")).strip() != ""
        ]
        if clauses:
            def _make_pred(cls_list: list[dict[str, Any]]):
                def _pred(cand: Any) -> bool:
                    # Return False if ALL forbidden clauses match simultaneously
                    all_match = all(
                        c["param"] in cand and _evaluate_clause(cand[c["param"]], c.get("op", "="), c["value"])
                        for c in cls_list
                    )
                    return not all_match
                return _pred

            out.append(
                CustomPredicateConstraint(
                    predicate=_make_pred(clauses),
                    description=str(rule.get("reason", "Custom exclusion rule")),
                )
            )

    bp_mode = str(spec.get("boiling_guard_mode", "warn_only"))
    solv_p = next((p["name"] for p in eff_params if p.get("kind") == "chemical" and p.get("role") == "solvent"), None)
    temp_p = next(
        (p["name"] for p in eff_params if p.get("kind") == "numerical" and str(p["name"]).lower().startswith("temp")),
        None,
    )
    def_temp = float(spec.get("default_temperature_c") or 60.0)
    if solv_p and bp_mode in ("exclude_reflux", "exclude_sealed", "sealed_vial"):
        margin = 5.0 if bp_mode == "exclude_reflux" else 45.0

        def _bp_pred(cand: Any) -> bool:
            s_name = str(cand.get(solv_p, "")).strip().lower()
            bp = SOLVENT_BOILING_POINTS_C.get(s_name)
            if bp is None:
                return True
            t_val = float(cand[temp_p]) if (temp_p and temp_p in cand) else def_temp
            return t_val <= (bp + margin)

        out.append(CustomPredicateConstraint(predicate=_bp_pred, description=f"Boiling-point guard ({bp_mode})"))
    return out


def compute_stock_master_mix_plan(
    plate_df: pd.DataFrame,
    spec: dict[str, Any],
    overage_pct: float = 15.0,
    target_dispense_ul: float = 50.0,
) -> dict[str, Any]:
    """Compute concentrated stock solutions (+ dead-volume overage) & per-well pipetting map."""
    if plate_df is None or plate_df.empty:
        return {"overagePct": overage_pct, "targetDispenseUl": target_dispense_ul, "stockSolutions": [], "wellPipetting": []}

    overage_factor = 1.0 + max(0.0, float(overage_pct)) / 100.0
    min_well_ul = float(plate_df["solvent_volume_uL"].min()) if "solvent_volume_uL" in plate_df.columns else 500.0
    non_solv_cnt = len(spec.get("substrates", []) or []) + sum(
        1 for p in (spec.get("parameters", []) or []) if p.get("kind") == "chemical" and p.get("role") != "solvent"
    )
    safe_ul = max(10.0, min(float(target_dispense_ul), np.floor((min_well_ul * 0.8) / max(non_solv_cnt, 1))))

    recipes = compute_well_recipes(plate_df, spec)
    groups: dict[str, dict[str, Any]] = {}
    for (_, w_row), rec in zip(plate_df.iterrows(), recipes):
        w_id = str(w_row.get("well_id", ""))
        for it in rec:
            if it["category"] == "Solvent":
                continue
            key = f"{it['parameter']}||{it['reagent']}"
            if key not in groups:
                groups[key] = {
                    "parameter": it["parameter"],
                    "reagent": it["reagent"],
                    "mw": it["mw"],
                    "usages": [],
                }
            groups[key]["usages"].append(
                {"well_id": w_id, "mmol": float(it["mmol"] or 0.0), "explicit_ul": it["volume_uL"]}
            )

    stock_solutions: list[dict[str, Any]] = []
    disp_lookup: dict[str, float] = {}
    sid_lookup: dict[str, str] = {}
    counter = 1
    for key, grp in groups.items():
        min_mmol = min(u["mmol"] for u in grp["usages"])
        if min_mmol <= 0:
            continue
        s_id = f"S{counter:02d}"
        counter += 1
        sid_lookup[key] = s_id
        first_exp = grp["usages"][0]["explicit_ul"]
        base_ul = float(first_exp) if (first_exp is not None and float(first_exp) > 0) else safe_ul
        stock_m = min_mmol / (base_ul / 1000.0)
        sum_ul = 0.0
        w_disps = []
        for u in grp["usages"]:
            d_ul = round((u["mmol"] / stock_m) * 1000.0, 1)
            sum_ul += d_ul
            disp_lookup[f"{u['well_id']}||{key}"] = d_ul
            w_disps.append((u["well_id"], d_ul))
        prep_ul = sum_ul * overage_factor
        prep_ml = prep_ul / 1000.0
        tot_mmol = stock_m * prep_ml
        weigh_mg = round(tot_mmol * float(grp["mw"]), 2) if grp["mw"] is not None else None
        uniq_d = {d for _, d in w_disps}
        disp_str = f"{w_disps[0][1]} µL" if len(uniq_d) == 1 else ", ".join(f"{w}:{d}µL" for w, d in w_disps)
        stock_solutions.append(
            {
                "stock_id": s_id,
                "parameter": grp["parameter"],
                "reagent": grp["reagent"],
                "well_count": len(w_disps),
                "wells_list": ", ".join(w for w, _ in w_disps),
                "dispense_per_well_uL": disp_str,
                "stock_molarity_m": round(stock_m, 4),
                "prepare_volume_uL": round(prep_ul, 1),
                "prepare_volume_mL": round(prep_ml, 3),
                "weigh_mass_mg": weigh_mg,
                "mw_g_mol": grp["mw"],
            }
        )

    well_pipetting: list[dict[str, Any]] = []
    for (_, w_row), rec in zip(plate_df.iterrows(), recipes):
        w_id = str(w_row.get("well_id", ""))
        stock_sum = 0.0
        aliquots = []
        solv_name = "Neat/Buffer"
        for it in rec:
            if it["category"] == "Solvent":
                solv_name = it["reagent"]
                continue
            key = f"{it['parameter']}||{it['reagent']}"
            d_ul = disp_lookup.get(f"{w_id}||{key}", 0.0)
            s_id = sid_lookup.get(key, "")
            stock_sum += d_ul
            aliquots.append(f"{s_id} {it['reagent']}: {d_ul} µL")
        tot_ul = float(w_row.get("solvent_volume_uL") or 500.0)
        well_pipetting.append(
            {
                "well_id": w_id,
                "solvent": solv_name,
                "stock_aliquots": " + ".join(aliquots),
                "total_stock_uL": round(stock_sum, 1),
                "neat_makeup_solvent_uL": round(max(0.0, tot_ul - stock_sum), 1),
                "final_well_volume_uL": round(tot_ul, 1),
            }
        )

    return {
        "overagePct": overage_pct,
        "targetDispenseUl": safe_ul,
        "stockSolutions": stock_solutions,
        "wellPipetting": well_pipetting,
    }


@lru_cache(maxsize=512)
def _mol_wt(smiles: str) -> float | None:
    s = (smiles or "").strip()
    if not s:
        return None
    mol = Chem.MolFromSmiles(s)
    return round(float(Descriptors.MolWt(mol)), 2) if mol is not None else None


def enrich_plate_dataframe(plate_df: pd.DataFrame, spec: dict[str, Any]) -> pd.DataFrame:
    """Populate substrate_mmol, temperature_c, time_h, concentration_m, solvent_volume_uL/mL, and dispense µL."""
    df = plate_df.copy()
    eff_params = get_effective_parameters(spec)
    sub_mmol = float(spec.get("substrate_mmol") or 0.10)
    df["substrate_mmol"] = round(sub_mmol, 4)

    has_temp = any(
        p.get("kind") == "numerical" and str(p.get("name", "")).lower().startswith("temp")
        for p in eff_params
    )
    if not has_temp and spec.get("default_temperature_c") not in (None, ""):
        df["temperature_c"] = float(spec["default_temperature_c"])

    has_time = any(
        p.get("kind") == "numerical"
        and (str(p.get("name", "")).lower().startswith("time") or str(p.get("unit", "")) == "h")
        for p in eff_params
    )
    if not has_time and spec.get("default_time_h") not in (None, ""):
        df["time_h"] = float(spec["default_time_h"])

    # Concentration (M) <-> Solvent Volume (µL & mL)
    vol_col = next(
        (
            p["name"]
            for p in eff_params
            if p.get("kind") == "numerical"
            and (
                str(p["name"]).lower() in ("solvent_volume_ul", "solvent_ul", "volume_ul", "solvent_volume_ml")
                or (
                    str(p.get("unit", "")).strip().lower() in ("µl", "ul", "ml")
                    and ("solv" in str(p["name"]).lower() or "vol" in str(p["name"]).lower())
                )
            )
            and p["name"] in df.columns
        ),
        None,
    )
    conc_col = next(
        (
            p["name"]
            for p in eff_params
            if p.get("kind") == "numerical"
            and (
                str(p["name"]).lower() in ("concentration_m", "conc_m")
                or str(p["name"]).lower().startswith("concentration")
                or (str(p.get("unit", "")).strip() == "M" and "conc" in str(p["name"]).lower())
            )
            and p["name"] in df.columns
        ),
        None,
    )

    if vol_col is not None:
        unit_low = next(
            (str(p.get("unit", "")).strip().lower() for p in eff_params if p["name"] == vol_col), "ul"
        )
        raw_v = df[vol_col].to_numpy(dtype=np.float64)
        solv_ul = raw_v * 1000.0 if unit_low == "ml" else raw_v
        if conc_col is None:
            df["concentration_m"] = np.round(sub_mmol / np.maximum(solv_ul / 1000.0, 1e-9), 4)
    else:
        def_c = float(spec.get("default_concentration_m") or 0.10)
        conc_arr = df[conc_col].to_numpy(dtype=np.float64) if conc_col is not None else np.full(len(df), def_c)
        if conc_col is None:
            df["concentration_m"] = np.round(conc_arr, 4)
        solv_ul = (sub_mmol / np.maximum(conc_arr, 1e-9)) * 1000.0

    df["solvent_volume_uL"] = np.round(solv_ul, 1)
    df["solvent_volume_mL"] = np.round(solv_ul / 1000.0, 3)

    # Flag superheated solvents with bp_warning when T > bp + 3 °C
    solv_p = next((p["name"] for p in eff_params if p.get("kind") == "chemical" and p.get("role") == "solvent"), None)
    if solv_p and solv_p in df.columns and "temperature_c" in df.columns and spec.get("boiling_guard_mode") != "off":
        warns = []
        for _, r in df.iterrows():
            sn = str(r[solv_p]).strip()
            bp = SOLVENT_BOILING_POINTS_C.get(sn.lower())
            tc = float(r["temperature_c"]) if pd.notna(r["temperature_c"]) else None
            if bp is not None and tc is not None and tc > bp + 3.0:
                warns.append(f"{sn} bp {bp:g} °C < {tc:g} °C (use sealed cap)")
            else:
                warns.append(None)
        if any(warns):
            df["bp_warning"] = warns

    # Stock solution liquid dispense volumes (µL) if stock_molarity_m is specified
    disp_total = np.zeros(len(df), dtype=np.float64)
    any_stock = False
    for sub in spec.get("substrates", []) or []:
        raw_st = sub.get("stock_molarity_m")
        if raw_st not in (None, "") and float(raw_st) > 0:
            st_m = float(raw_st)
            unit = "mol%" if sub.get("loading_unit") == "mol%" else "equiv"
            col = _slug_loading_col(str(sub.get("name", "substrate")), unit)
            vals = _parse_numeric_list(sub.get("loading"))
            ld_arr = df[col].to_numpy(dtype=np.float64) if col in df.columns else np.full(len(df), vals[0] if vals else 1.0)
            eq_arr = ld_arr / 100.0 if unit == "mol%" else ld_arr
            v_ul = ((sub_mmol * eq_arr) / st_m) * 1000.0
            d_col = f"dispense_{re.sub(r'[^a-zA-Z0-9]+', '_', str(sub.get('name', 'sub')))}_uL"
            df[d_col] = np.round(v_ul, 1)
            disp_total += v_ul
            any_stock = True

    for p in spec.get("parameters", []) or []:
        if p.get("kind") == "chemical" and p.get("role") != "solvent":
            raw_st = p.get("stock_molarity_m")
            if raw_st not in (None, "") and float(raw_st) > 0:
                st_m = float(raw_st)
                unit = "mol%" if p.get("loading_unit") == "mol%" else "equiv"
                col = _slug_loading_col(str(p.get("name", "reagent")), unit)
                vals = _parse_numeric_list(p.get("loading"))
                ld_arr = df[col].to_numpy(dtype=np.float64) if col in df.columns else np.full(len(df), vals[0] if vals else 1.0)
                eq_arr = ld_arr / 100.0 if unit == "mol%" else ld_arr
                v_ul = ((sub_mmol * eq_arr) / st_m) * 1000.0
                df[f"dispense_{p['name']}_uL"] = np.round(v_ul, 1)
                disp_total += v_ul
                any_stock = True

    if any_stock:
        df["makeup_solvent_uL"] = np.round(np.maximum(0.0, solv_ul - disp_total), 1)

    return df


def compute_well_recipes(plate_df: pd.DataFrame, spec: dict[str, Any]) -> list[list[dict[str, Any]]]:
    """Compute per-well stoichiometry, mmol, RDKit MW, mg, and solvent µL for UI & Excel export."""
    all_recipes: list[list[dict[str, Any]]] = []
    for _, row in plate_df.iterrows():
        sub_mmol = float(row.get("substrate_mmol") or spec.get("substrate_mmol") or 0.10)
        items: list[dict[str, Any]] = []

        for sub in spec.get("substrates", []) or []:
            if not str(sub.get("name", "")).strip() and not str(sub.get("smiles", "")).strip():
                continue
            unit = "mol%" if sub.get("loading_unit") == "mol%" else "equiv"
            col = _slug_loading_col(str(sub.get("name", "substrate")), unit)
            vals = _parse_numeric_list(sub.get("loading"))
            ld_val = float(row[col]) if col in row and pd.notna(row[col]) else (vals[0] if vals else 1.0)
            eq = ld_val / 100.0 if unit == "mol%" else ld_val
            mmol = sub_mmol * eq
            smi = str(sub.get("smiles", ""))
            mw = _mol_wt(smi)
            mg = round(mmol * mw, 2) if mw is not None else None
            raw_st = sub.get("stock_molarity_m")
            disp_ul = round((mmol / float(raw_st)) * 1000.0, 1) if raw_st not in (None, "") and float(raw_st) > 0 else None
            items.append(
                {
                    "category": "Fixed Substrate / Reactant",
                    "parameter": str(sub.get("role", "substrate")),
                    "reagent": str(sub.get("name", "Substrate")),
                    "smiles": smi,
                    "loading": f"{ld_val:g} {unit}",
                    "mmol": round(mmol, 4),
                    "mw": mw,
                    "mass_mg": mg,
                    "volume_uL": disp_ul,
                }
            )

        for p in spec.get("parameters", []) or []:
            if p.get("kind") != "chemical":
                continue
            chosen = str(row.get(p["name"], ""))
            smi = next(
                (str(it["smiles"]) for it in p.get("items", []) if str(it.get("name")) == chosen),
                "",
            )
            if p.get("role") == "solvent":
                vol_use = (
                    float(row["makeup_solvent_uL"])
                    if "makeup_solvent_uL" in row and pd.notna(row["makeup_solvent_uL"])
                    else float(row.get("solvent_volume_uL", 0.0))
                )
                conc_v = row.get("concentration_m", spec.get("default_concentration_m", 0.10))
                items.append(
                    {
                        "category": "Solvent",
                        "parameter": str(p["name"]),
                        "reagent": chosen,
                        "smiles": smi,
                        "loading": f"{conc_v} M",
                        "mmol": None,
                        "mw": _mol_wt(smi),
                        "mass_mg": None,
                        "volume_uL": round(vol_use, 1),
                    }
                )
            else:
                unit = "mol%" if p.get("loading_unit") == "mol%" else "equiv"
                col = _slug_loading_col(str(p.get("name", "reagent")), unit)
                vals = _parse_numeric_list(p.get("loading"))
                ld_val = float(row[col]) if col in row and pd.notna(row[col]) else (vals[0] if vals else 1.0)
                eq = ld_val / 100.0 if unit == "mol%" else ld_val
                mmol = sub_mmol * eq
                mw = _mol_wt(smi)
                mg = round(mmol * mw, 2) if mw is not None else None
                raw_st = p.get("stock_molarity_m")
                disp_ul = round((mmol / float(raw_st)) * 1000.0, 1) if raw_st not in (None, "") and float(raw_st) > 0 else None
                items.append(
                    {
                        "category": f"Screened ({p.get('role', 'reagent')})",
                        "parameter": str(p["name"]),
                        "reagent": chosen,
                        "smiles": smi,
                        "loading": f"{ld_val:g} {unit}",
                        "mmol": round(mmol, 4),
                        "mw": mw,
                        "mass_mg": mg,
                        "volume_uL": disp_ul,
                    }
                )
        all_recipes.append(items)
    return all_recipes


def export_enriched_plate_xlsx(
    plate_df: pd.DataFrame,
    spec: dict[str, Any],
    filepath: Path,
    parameter_names: list[str],
    plate_format: int = 24,
) -> Path:
    """Export 4-sheet Excel workbook: well_list, visual_plate_map, bench_weighing_sheet, reagent_summary."""
    filepath.parent.mkdir(parents=True, exist_ok=True)
    recipes = compute_well_recipes(plate_df, spec)

    weighing_rows: list[dict[str, Any]] = []
    for (_, well_row), well_items in zip(plate_df.iterrows(), recipes):
        w_id = str(well_row.get("well_id", ""))
        for it in well_items:
            weighing_rows.append(
                {
                    "well_id": w_id,
                    "category": it["category"],
                    "parameter": it["parameter"],
                    "reagent": it["reagent"],
                    "loading": it["loading"],
                    "mmol": it["mmol"],
                    "mw_g_mol": it["mw"],
                    "mass_mg": it["mass_mg"],
                    "volume_uL": it["volume_uL"],
                }
            )
    weigh_df = pd.DataFrame(weighing_rows)

    summary_rows: list[dict[str, Any]] = []
    if not weigh_df.empty:
        for (prm, rg), grp in weigh_df.groupby(["parameter", "reagent"], sort=False):
            summary_rows.append(
                {
                    "parameter": prm,
                    "reagent": rg,
                    "well_count": int(len(grp)),
                    "total_mmol": round(float(grp["mmol"].dropna().sum()), 4) if grp["mmol"].notna().any() else None,
                    "total_mass_mg": round(float(grp["mass_mg"].dropna().sum()), 2) if grp["mass_mg"].notna().any() else None,
                    "total_volume_uL": round(float(grp["volume_uL"].dropna().sum()), 1) if grp["volume_uL"].notna().any() else None,
                }
            )

    with pd.ExcelWriter(filepath, engine="openpyxl") as writer:
        plate_df.to_excel(writer, sheet_name="well_list", index=False)
        max_plate = int(plate_df["plate_number"].max()) if "plate_number" in plate_df else 1
        vis_cols = list(parameter_names) + (["solvent_volume_uL"] if "solvent_volume_uL" in plate_df.columns else [])
        for p_num in range(1, max_plate + 1):
            grid = build_visual_grid(
                plate_df,
                parameter_names=vis_cols,
                plate_format=plate_format,
                plate_number=p_num,
            )
            sheet = "visual_plate_map" if max_plate == 1 else f"plate_{p_num}_map"
            grid.to_excel(writer, sheet_name=sheet)
        if not weigh_df.empty:
            weigh_df.to_excel(writer, sheet_name="bench_weighing_sheet", index=False)
        stock_plan = compute_stock_master_mix_plan(plate_df, spec)
        if stock_plan["stockSolutions"]:
            pd.DataFrame(stock_plan["stockSolutions"]).to_excel(
                writer, sheet_name="stock_master_mixes", index=False
            )
            pd.DataFrame(stock_plan["wellPipetting"]).to_excel(
                writer, sheet_name="pipetting_checklist", index=False
            )
        if summary_rows:
            pd.DataFrame(summary_rows).to_excel(writer, sheet_name="reagent_summary", index=False)
    return filepath


def _clean_json_records(df: pd.DataFrame) -> list[dict[str, Any]]:
    if df is None or df.empty:
        return []
    recs = df.replace({np.nan: None}).to_dict(orient="records")
    out: list[dict[str, Any]] = []
    for r in recs:
        clean_r: dict[str, Any] = {}
        for k, v in r.items():
            if isinstance(v, (np.integer,)):
                clean_r[k] = int(v)
            elif isinstance(v, (np.floating, float)):
                clean_r[k] = None if (v is None or not np.isfinite(v)) else round(float(v), 4)
            else:
                clean_r[k] = v
        out.append(clean_r)
    return out


class CampaignWorkspaceStore:
    """Persists campaigns, reaction definitions, stoichiometry, and Excel plates on disk."""

    def __init__(self, base_dir: Path) -> None:
        self.base_dir = base_dir
        self.base_dir.mkdir(parents=True, exist_ok=True)
        self._cache: dict[str, tuple[dict[str, Any], ReactionCampaign]] = {}

    def campaign_dir(self, slug: str) -> Path:
        return self.base_dir / slug

    def list_campaigns(self) -> list[dict[str, Any]]:
        items: list[dict[str, Any]] = []
        for meta_file in sorted(self.base_dir.glob("*/campaign_spec.json")):
            try:
                spec = json.loads(meta_file.read_text())
                slug = meta_file.parent.name
                _, camp = self.load(slug)
                items.append(
                    {
                        "slug": slug,
                        "name": spec.get("name", slug),
                        "current_round": camp.current_round,
                        "num_observations": camp.num_observations,
                        "is_converged": camp.is_converged,
                        "plate_format": spec.get("plate_format", 24),
                        "batch_size": spec.get("batch_size", 12),
                    }
                )
            except Exception:
                continue
        return items

    @staticmethod
    def build_campaign_from_spec(spec: dict[str, Any]) -> ReactionCampaign:
        # Validate any fixed substrate SMILES upfront
        for sub in spec.get("substrates", []) or []:
            smi = str(sub.get("smiles", "")).strip()
            if smi and Chem.MolFromSmiles(smi) is None:
                raise ValueError(f"Invalid SMILES for substrate '{sub.get('name', 'substrate')}': {smi}")

        eff_params = get_effective_parameters(spec)
        params = []
        for p in eff_params:
            p_name = str(p["name"]).strip()
            kind = p.get("kind", "chemical")
            if kind == "chemical":
                s_map = {
                    str(item["name"]).strip(): str(item["smiles"]).strip()
                    for item in p["items"]
                    if str(item.get("name", "")).strip() and str(item.get("smiles", "")).strip()
                }
                if not s_map:
                    raise ValueError(f"Chemical parameter '{p_name}' needs >=1 valid SMILES entry.")
                params.append(
                    ChemicalParameter(
                        name=p_name,
                        smiles_map=s_map,
                        role=str(p.get("role", "reagent")),
                    )
                )
            elif kind == "numerical":
                raw_vals = p.get("values", [])
                if isinstance(raw_vals, str):
                    vals = [float(x.strip()) for x in raw_vals.split(",") if x.strip()]
                else:
                    vals = [float(x) for x in raw_vals]
                if not vals:
                    raise ValueError(f"Numerical parameter '{p_name}' needs >=1 number.")
                params.append(
                    DiscreteNumericalParameter(
                        name=p_name, values=vals, unit=str(p.get("unit", ""))
                    )
                )
            elif kind == "categorical":
                raw_choices = p.get("choices", [])
                if isinstance(raw_choices, str):
                    choices = [x.strip() for x in raw_choices.split(",") if x.strip()]
                else:
                    choices = [str(x).strip() for x in raw_choices if str(x).strip()]
                params.append(CategoricalParameter(name=p_name, choices=choices))
            else:
                raise ValueError(f"Unknown parameter kind: {kind!r}")

        objectives = []
        for o in spec["objectives"]:
            low = o.get("low")
            high = o.get("high")
            bounds = (float(low), float(high)) if (low is not None and high is not None) else None
            thresh = o.get("target_threshold")
            thresh_val = float(thresh) if (thresh not in (None, "")) else None
            objectives.append(
                ObjectiveSpec(
                    name=str(o["name"]).strip(),
                    direction=o.get("direction", "maximize"),
                    bounds=bounds,
                    target_threshold=thresh_val,
                )
            )

        constraints_list = build_space_constraints(spec, eff_params)
        space = ReactionSpace(parameters=params, constraints=constraints_list)
        return ReactionCampaign(
            space=space,
            objectives=objectives,
            config=OptimizationConfig(num_mc_samples=64, seed=int(spec.get("seed", 42))),
            name=str(spec.get("name", "reaction_campaign")),
        )

    def create_or_reset(self, spec: dict[str, Any]) -> tuple[str, ReactionCampaign, pd.DataFrame]:
        slug = _slugify(str(spec.get("name", "reaction_campaign")))
        camp = self.build_campaign_from_spec(spec)
        cdir = self.campaign_dir(slug)
        cdir.mkdir(parents=True, exist_ok=True)

        (cdir / "campaign_spec.json").write_text(json.dumps(spec, indent=2))
        hist_file = cdir / "history.csv"
        if hist_file.exists():
            hist_file.unlink()

        plate_df = self._generate_and_save_pending_plate(slug, spec, camp)
        self._cache[slug] = (spec, camp)
        return slug, camp, plate_df

    def _build_stock_specs(self, spec: dict[str, Any]) -> list[StockDispenseSpec]:
        out: list[StockDispenseSpec] = []
        for s in spec.get("stock_specs", []) or []:
            if s.get("parameter_name") and s.get("equivalents") and s.get("stock_molarity_m"):
                out.append(
                    StockDispenseSpec(
                        parameter_name=str(s["parameter_name"]),
                        equivalents=float(s["equivalents"]),
                        stock_molarity_m=float(s["stock_molarity_m"]),
                        is_mol_percent=bool(s.get("is_mol_percent", False)),
                    )
                )
        return out

    def _generate_and_save_pending_plate(
        self, slug: str, spec: dict[str, Any], camp: ReactionCampaign
    ) -> pd.DataFrame:
        plate_format = int(spec.get("plate_format", 24))
        batch_size = int(spec.get("batch_size", 12))
        sub_mmol = spec.get("substrate_mmol", 0.10)
        tot_ul = spec.get("total_volume_ul")
        stocks = self._build_stock_specs(spec)

        raw_plate_df = camp.suggest_plate(
            batch_size=batch_size,
            plate_format=plate_format,
            init_strategy=spec.get("init_strategy", "maxmin"),
            substrate_mmol=float(sub_mmol) if sub_mmol else 0.10,
            total_volume_ul=float(tot_ul) if tot_ul else None,
            stock_specs=stocks if stocks else None,
        )
        plate_df = enrich_plate_dataframe(raw_plate_df, spec)

        cdir = self.campaign_dir(slug)
        next_r = camp.current_round + 1
        xlsx_path = cdir / f"round_{next_r}_to_run.xlsx"
        export_enriched_plate_xlsx(
            plate_df=plate_df,
            spec=spec,
            filepath=xlsx_path,
            parameter_names=list(camp.space.parameter_names),
            plate_format=plate_format,
        )
        plate_df.to_json(cdir / "pending_plate.json", orient="records", indent=2)
        return plate_df

    def load(self, slug: str) -> tuple[dict[str, Any], ReactionCampaign]:
        if slug in self._cache:
            return self._cache[slug]
        cdir = self.campaign_dir(slug)
        spec_path = cdir / "campaign_spec.json"
        if not spec_path.exists():
            raise FileNotFoundError(f"Campaign '{slug}' does not exist.")
        spec = json.loads(spec_path.read_text())
        camp = self.build_campaign_from_spec(spec)
        hist_file = cdir / "history.csv"
        if hist_file.exists():
            hist_df = pd.read_csv(hist_file)
            if not hist_df.empty:
                camp.observe(hist_df, refit=True)
        self._cache[slug] = (spec, camp)
        return spec, camp

    def get_pending_plate(self, slug: str) -> pd.DataFrame:
        spec, camp = self.load(slug)
        cdir = self.campaign_dir(slug)
        p_json = cdir / "pending_plate.json"
        if p_json.exists():
            return enrich_plate_dataframe(pd.read_json(p_json, orient="records"), spec)
        return self._generate_and_save_pending_plate(slug, spec, camp)

    def submit_observations_and_advance(
        self, slug: str, completed_df: pd.DataFrame
    ) -> pd.DataFrame:
        spec, camp = self.load(slug)
        camp.observe(completed_df, refit=True)
        cdir = self.campaign_dir(slug)
        camp.history.to_csv(cdir / "history.csv", index=False)
        next_plate = self._generate_and_save_pending_plate(slug, spec, camp)
        self._cache[slug] = (spec, camp)
        return next_plate

    def serialize_state(self, slug: str) -> dict[str, Any]:
        spec, camp = self.load(slug)
        pending_df = self.get_pending_plate(slug)
        plate_format = int(spec.get("plate_format", 24))
        n_rows, n_cols = PLATE_DIMENSIONS[plate_format]

        smiles_index: dict[str, dict[str, str]] = {}
        for p in spec["parameters"]:
            if p.get("kind") == "chemical":
                smiles_index[p["name"]] = {
                    it["name"]: it["smiles"] for it in p.get("items", [])
                }

        importance: list[dict[str, Any]] = []
        if camp.num_observations >= 4:
            try:
                importance = _clean_json_records(camp.parameter_importance())
            except Exception:
                importance = []

        next_round = camp.current_round + 1
        return {
            "slug": slug,
            "spec": spec,
            "effective_parameters": get_effective_parameters(spec),
            "space_summary": camp.space.summary(),
            "current_round": camp.current_round,
            "next_round": next_round,
            "num_observations": camp.num_observations,
            "is_converged": camp.is_converged,
            "plate_dimensions": {"rows": n_rows, "cols": n_cols, "format": plate_format},
            "smiles_index": smiles_index,
            "pending_plate": _clean_json_records(pending_df),
            "well_recipes": compute_well_recipes(pending_df, spec),
            "stock_plan": compute_stock_master_mix_plan(pending_df, spec),
            "download_url": f"/api/campaigns/{slug}/download_plate/{next_round}",
            "history": _clean_json_records(camp.history),
            "round_summary": _clean_json_records(camp.round_summary()),
            "best_experiments": _clean_json_records(camp.best_experiments(top_k=8)),
            "pareto_front": (
                _clean_json_records(camp.pareto_front())
                if len(camp.objectives) > 1 and camp.num_observations > 0
                else []
            ),
            "parameter_importance": importance,
        }


def create_app(storage_dir: str | Path | None = None) -> Flask:
    app = Flask(__name__, static_folder=str(STATIC_DIR), static_url_path="/static")
    default_dir = Path.cwd() / "campaigns_workspace"
    store = CampaignWorkspaceStore(Path(storage_dir) if storage_dir else default_dir)
    app.config["CAMPAIGN_STORE"] = store

    @app.get("/")
    def index() -> Response:
        return send_from_directory(STATIC_DIR, "index.html")

    @app.get("/api/presets")
    def get_presets() -> Response:
        return jsonify(
            {
                "chemical_roles": CHEMICAL_ROLES,
                "substrate_roles": SUBSTRATE_ROLES,
                "numerical_condition_presets": NUMERICAL_CONDITION_PRESETS,
                "solvent_boiling_points_c": SOLVENT_BOILING_POINTS_C,
                "built_in_name_lookup": BUILT_IN_NAME_LOOKUP,
                "reagent_presets": REAGENT_PRESETS,
                "starter_templates": STARTER_TEMPLATES,
            }
        )

    @app.get("/api/mol_svg")
    def get_mol_svg() -> Response:
        smiles = request.args.get("smiles", "")
        width = int(request.args.get("w", 180))
        height = int(request.args.get("h", 120))
        ok, svg, mw, molblock, can_smi = render_smiles_svg(smiles, width=width, height=height)
        return jsonify(
            {
                "valid": ok,
                "svg": svg,
                "mw": mw,
                "molblock": molblock,
                "canonical_smiles": can_smi,
                "smiles": smiles,
            }
        )

    @app.get("/api/campaigns")
    def list_campaigns() -> Response:
        return jsonify({"campaigns": store.list_campaigns()})

    @app.post("/api/campaigns")
    def create_campaign() -> tuple[Response, int] | Response:
        payload = request.get_json(force=True)
        try:
            slug, _, _ = store.create_or_reset(payload)
            return jsonify(store.serialize_state(slug))
        except Exception as exc:
            return jsonify({"error": str(exc)}), 400

    @app.get("/api/campaigns/<slug>")
    def get_campaign(slug: str) -> tuple[Response, int] | Response:
        try:
            return jsonify(store.serialize_state(slug))
        except FileNotFoundError as exc:
            return jsonify({"error": str(exc)}), 404

    @app.get("/api/campaigns/<slug>/download_plate/<int:round_num>")
    def download_plate(slug: str, round_num: int) -> tuple[Response, int] | Response:
        cdir = store.campaign_dir(slug)
        xlsx_path = cdir / f"round_{round_num}_to_run.xlsx"
        if not xlsx_path.exists():
            store.get_pending_plate(slug)
        if not xlsx_path.exists():
            return jsonify({"error": f"Plate file for round {round_num} not found."}), 404
        return send_file(
            xlsx_path,
            as_attachment=True,
            download_name=f"{slug}_round_{round_num}_plate.xlsx",
        )

    @app.post("/api/campaigns/<slug>/observe_table")
    def observe_from_table(slug: str) -> tuple[Response, int] | Response:
        """Accepts JSON table rows directly edited by the chemist in the web UI."""
        payload = request.get_json(force=True)
        rows = payload.get("rows", [])
        try:
            df = pd.DataFrame(rows)
            spec, camp = store.load(slug)
            for obj in camp.objectives:
                if obj.name in df.columns:
                    df[obj.name] = pd.to_numeric(df[obj.name], errors="coerce")
            store.submit_observations_and_advance(slug, df)
            return jsonify(store.serialize_state(slug))
        except Exception as exc:
            return jsonify({"error": str(exc)}), 400

    @app.post("/api/campaigns/<slug>/upload_plate")
    def upload_completed_plate(slug: str) -> tuple[Response, int] | Response:
        """Accepts an uploaded `.xlsx` or `.csv` file with LC-MS/HPLC yields."""
        if "file" not in request.files:
            return jsonify({"error": "No file uploaded."}), 400
        up_file = request.files["file"]
        filename = up_file.filename or "uploaded_plate.xlsx"
        cdir = store.campaign_dir(slug)
        cdir.mkdir(parents=True, exist_ok=True)
        saved_path = cdir / f"uploaded_{filename}"
        up_file.save(saved_path)

        try:
            _, camp = store.load(slug)
            from rxnopt.hte.plate_io import import_plate_results

            df = import_plate_results(
                filepath=saved_path,
                parameter_names=camp.space.parameter_names,
                objectives=camp.objectives,
            )
            store.submit_observations_and_advance(slug, df)
            return jsonify(store.serialize_state(slug))
        except Exception as exc:
            return jsonify({"error": str(exc)}), 400

    return app


def main() -> None:
    parser = argparse.ArgumentParser(description="Launch the RxnOpt Chemist Studio web interface.")
    parser.add_argument("--host", default="127.0.0.1", help="Bind host (default: 127.0.0.1)")
    parser.add_argument("--port", type=int, default=8501, help="Port (default: 8501)")
    parser.add_argument(
        "--workspace",
        default=str(Path.cwd() / "campaigns_workspace"),
        help="Folder where campaigns and Excel plates are saved",
    )
    parser.add_argument(
        "--no-browser",
        action="store_true",
        help="Do not automatically open the system web browser",
    )
    args = parser.parse_args()

    app = create_app(storage_dir=args.workspace)
    url = f"http://{args.host}:{args.port}"
    print(f"\n  RxnOpt Chemist Studio running at: {url}")
    print(f"  Campaigns & Excel sheets saved in: {args.workspace}\n")
    if not args.no_browser:
        webbrowser.open(url)
    app.run(host=args.host, port=args.port, debug=False)


if __name__ == "__main__":
    main()
