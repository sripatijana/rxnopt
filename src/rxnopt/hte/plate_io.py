"""HTE well-plate formatting, stock-solution volume calculation, and CSV/Excel I/O."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Mapping, Sequence

import numpy as np
import pandas as pd

from rxnopt.objectives import ObjectiveSpec

PLATE_DIMENSIONS: dict[int, tuple[int, int]] = {
    24: (4, 6),    # A01..D06
    48: (6, 8),    # A01..F08
    96: (8, 12),   # A01..H12
    384: (16, 24), # A01..P24
}


@dataclass(frozen=True)
class StockDispenseSpec:
    """Optional liquid-handling stock specification for calculating dispense volumes (µL).

    Parameters
    ----------
    parameter_name:
        Name of the reagent parameter (e.g., ``"ligand"`` or ``"base"``).
    equivalents:
        Stoichiometric equivalents relative to limiting substrate, or name of a numerical
        column in the plate DataFrame specifying equivalents/mol% (if ``is_mol_percent=True``).
    stock_molarity_m:
        Concentration of the stock solution in mol/L (M).
    is_mol_percent:
        If True, ``equivalents`` is interpreted in mol% (divided by 100).
    """

    parameter_name: str
    equivalents: float | str
    stock_molarity_m: float
    is_mol_percent: bool = False


def generate_well_labels(
    n_wells: int, plate_format: int = 24, order: str = "row"
) -> list[tuple[int, str, str, int]]:
    """Generate ``(plate_num, well_id, row_letter, col_num)`` tuples across >=1 plates."""
    if plate_format not in PLATE_DIMENSIONS:
        raise ValueError(
            f"Unsupported plate_format {plate_format}. Choose from {list(PLATE_DIMENSIONS)}"
        )
    n_rows, n_cols = PLATE_DIMENSIONS[plate_format]
    row_letters = [chr(ord("A") + r) for r in range(n_rows)]
    col_nums = list(range(1, n_cols + 1))

    single_plate: list[tuple[str, str, int]] = []
    if order == "row":
        for r in row_letters:
            for c in col_nums:
                single_plate.append((f"{r}{c:02d}", r, c))
    elif order == "column":
        for c in col_nums:
            for r in row_letters:
                single_plate.append((f"{r}{c:02d}", r, c))
    else:
        raise ValueError("order must be 'row' or 'column'")

    out: list[tuple[int, str, str, int]] = []
    for idx in range(n_wells):
        plate_num = (idx // plate_format) + 1
        well_id, r_let, c_num = single_plate[idx % plate_format]
        out.append((plate_num, well_id, r_let, c_num))
    return out


def format_hte_plate(
    suggestions_df: pd.DataFrame,
    objectives: Sequence[ObjectiveSpec],
    round_index: int = 1,
    plate_format: int = 24,
    well_order: str = "row",
    control_reaction: Mapping[str, object] | None = None,
    substrate_mmol: float | None = None,
    total_volume_ul: float | None = None,
    default_concentration_m: float | None = None,
    stock_specs: Sequence[StockDispenseSpec] | None = None,
) -> pd.DataFrame:
    """Assign HTE plate coordinates, optional control wells, solvent/dispense volumes, and blank target columns."""
    df = suggestions_df.copy().reset_index(drop=True)
    df["well_type"] = "optimization"

    if control_reaction is not None:
        ctrl_row = dict(control_reaction)
        ctrl_row["well_type"] = "control"
        df = pd.concat([df, pd.DataFrame([ctrl_row])], ignore_index=True)

    wells = generate_well_labels(len(df), plate_format=plate_format, order=well_order)
    meta_df = pd.DataFrame(
        [
            {
                "round": round_index,
                "plate_number": p_num,
                "well_id": w_id,
                "row": r_let,
                "column": c_num,
            }
            for (p_num, w_id, r_let, c_num) in wells
        ]
    )

    plate_df = pd.concat([meta_df, df], axis=1)

    # Compute per-well total solvent volume (µL & mL) if substrate_mmol and concentration are given
    per_well_total_ul: np.ndarray | None = None
    if total_volume_ul is not None:
        per_well_total_ul = np.full(len(plate_df), float(total_volume_ul), dtype=np.float64)
    elif substrate_mmol is not None:
        conc_col = next(
            (
                c
                for c in plate_df.columns
                if str(c).lower() in ("concentration_m", "conc_m", "molarity_m")
                or str(c).lower().startswith("concentration")
            ),
            None,
        )
        vol_col = next(
            (
                c
                for c in plate_df.columns
                if str(c).lower() in ("solvent_volume_ul", "solvent_ul", "volume_ul")
            ),
            None,
        )
        if vol_col is not None:
            per_well_total_ul = plate_df[vol_col].to_numpy(dtype=np.float64)
            plate_df["solvent_volume_uL"] = np.round(per_well_total_ul, 1)
            plate_df["solvent_volume_mL"] = np.round(per_well_total_ul / 1000.0, 3)
        elif conc_col is not None or default_concentration_m is not None:
            conc_arr = (
                plate_df[conc_col].to_numpy(dtype=np.float64)
                if conc_col is not None
                else np.full(len(plate_df), float(default_concentration_m), dtype=np.float64)
            )
            if conc_col is None:
                plate_df["concentration_m"] = np.round(conc_arr, 4)
            per_well_total_ul = (float(substrate_mmol) / conc_arr) * 1000.0
            plate_df["solvent_volume_uL"] = np.round(per_well_total_ul, 1)
            plate_df["solvent_volume_mL"] = np.round(per_well_total_ul / 1000.0, 3)

    # Compute optional stock-solution dispense volumes (µL)
    if substrate_mmol is not None and stock_specs:
        dispensed_sum = np.zeros(len(plate_df), dtype=np.float64)
        for spec in stock_specs:
            if isinstance(spec.equivalents, str):
                eq_vals = plate_df[spec.equivalents].to_numpy(dtype=np.float64)
            else:
                eq_vals = np.full(len(plate_df), float(spec.equivalents))
            if spec.is_mol_percent:
                eq_vals = eq_vals / 100.0
            mmol_reagent = substrate_mmol * eq_vals
            # mmol / (mol/L) = mL; * 1000 = uL
            vol_ul = np.round((mmol_reagent / spec.stock_molarity_m) * 1000.0, 2)
            col_name = f"dispense_{spec.parameter_name}_uL"
            plate_df[col_name] = vol_ul
            dispensed_sum += vol_ul

        if per_well_total_ul is not None:
            makeup = np.round(per_well_total_ul - dispensed_sum, 2)
            if np.any(makeup < -1e-6):
                raise ValueError(
                    "Calculated stock dispense volumes exceed total solvent volume in >=1 well."
                )
            plate_df["dispense_makeup_solvent_uL"] = np.maximum(makeup, 0.0)

    # Append empty objective columns ready for LC-MS / HPLC integration results
    for obj in objectives:
        if obj.name not in plate_df.columns:
            plate_df[obj.name] = np.nan

    return plate_df


def build_visual_grid(
    plate_df: pd.DataFrame,
    parameter_names: Sequence[str],
    plate_format: int = 24,
    plate_number: int = 1,
) -> pd.DataFrame:
    """Create a 2D visual bench-map DataFrame (rows A..H × columns 1..12) for glovebox/bench use."""
    n_rows, n_cols = PLATE_DIMENSIONS[plate_format]
    row_letters = [chr(ord("A") + r) for r in range(n_rows)]
    col_labels = [f"{c:02d}" for c in range(1, n_cols + 1)]
    grid = pd.DataFrame("", index=row_letters, columns=col_labels)

    sub = plate_df[plate_df["plate_number"] == plate_number]
    for _, row in sub.iterrows():
        r_let = str(row["row"])
        c_lbl = f"{int(row['column']):02d}"
        summary_parts = [f"{row[p]}" for p in parameter_names if p in row]
        grid.loc[r_let, c_lbl] = " | ".join(summary_parts)

    grid.index.name = "Row \\ Col"
    return grid


def export_plate_file(
    plate_df: pd.DataFrame,
    filepath: str | Path,
    parameter_names: Sequence[str],
    plate_format: int = 24,
) -> Path:
    """Export an HTE plate to ``.csv`` or multi-sheet ``.xlsx`` (well_list + visual_map + reagent_counts)."""
    path = Path(filepath)
    path.parent.mkdir(parents=True, exist_ok=True)
    suffix = path.suffix.lower()

    if suffix == ".csv":
        plate_df.to_csv(path, index=False)
        return path

    if suffix in (".xlsx", ".xls"):
        with pd.ExcelWriter(path, engine="openpyxl") as writer:
            plate_df.to_excel(writer, sheet_name="well_list", index=False)

            max_plate = int(plate_df["plate_number"].max()) if "plate_number" in plate_df else 1
            for p_num in range(1, max_plate + 1):
                grid = build_visual_grid(
                    plate_df,
                    parameter_names=parameter_names,
                    plate_format=plate_format,
                    plate_number=p_num,
                )
                sheet = "visual_plate_map" if max_plate == 1 else f"plate_{p_num}_map"
                grid.to_excel(writer, sheet_name=sheet)

            # Build reagent usage count summary for stock solution preparation
            usage_rows: list[dict[str, object]] = []
            for p_name in parameter_names:
                if p_name in plate_df.columns:
                    counts = plate_df[p_name].value_counts()
                    for val, cnt in counts.items():
                        usage_rows.append(
                            {
                                "parameter": p_name,
                                "value_or_reagent": val,
                                "well_count": int(cnt),
                            }
                        )
            if usage_rows:
                pd.DataFrame(usage_rows).to_excel(
                    writer, sheet_name="reagent_summary", index=False
                )
        return path

    raise ValueError(
        f"Unsupported export file extension {suffix!r}. Use '.csv' or '.xlsx'."
    )


def import_plate_results(
    filepath: str | Path,
    parameter_names: Sequence[str],
    objectives: Sequence[ObjectiveSpec],
    sheet_name: str = "well_list",
    include_controls: bool = False,
) -> pd.DataFrame:
    """Load completed LC-MS / HPLC results from a CSV or Excel HTE plate file."""
    path = Path(filepath)
    if not path.exists():
        raise FileNotFoundError(f"Plate file not found: {path}")

    suffix = path.suffix.lower()
    if suffix == ".csv":
        df = pd.read_csv(path)
    elif suffix in (".xlsx", ".xls"):
        df = pd.read_excel(path, sheet_name=sheet_name)
    else:
        raise ValueError(f"Unsupported plate file extension {suffix!r}")

    if not include_controls and "well_type" in df.columns:
        df = df[df["well_type"] != "control"].copy()

    missing_params = [p for p in parameter_names if p not in df.columns]
    if missing_params:
        raise ValueError(f"Imported plate missing parameter columns: {missing_params}")

    obj_cols = [o.name for o in objectives]
    missing_objs = [c for c in obj_cols if c not in df.columns]
    if missing_objs:
        raise ValueError(f"Imported plate missing objective columns: {missing_objs}")

    # Drop unmeasured / failed analytical wells where any objective is NaN
    valid_df = df.dropna(subset=obj_cols).reset_index(drop=True)
    if valid_df.empty:
        raise ValueError(
            f"No completed analytical measurements found in columns {obj_cols} of {path.name}."
        )
    return valid_df
