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
from rxnopt.hte.plate_io import PLATE_DIMENSIONS
from rxnopt.webapp.presets import REAGENT_PRESETS, STARTER_TEMPLATES

STATIC_DIR = Path(__file__).resolve().parent / "static"


def _slugify(name: str) -> str:
    cleaned = re.sub(r"[^a-zA-Z0-9_-]+", "_", name.strip()).strip("_").lower()
    return cleaned or "campaign"


@lru_cache(maxsize=512)
def render_smiles_svg(smiles: str, width: int = 180, height: int = 120) -> tuple[bool, str]:
    """Render a 2D chemical structure SVG via RDKit. Returns ``(is_valid, svg_markup)``."""
    s = (smiles or "").strip()
    if not s:
        return False, ""
    mol = Chem.MolFromSmiles(s)
    if mol is None:
        return False, ""
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    opts = drawer.drawOptions()
    opts.bondLineWidth = 1.8
    opts.padding = 0.08
    opts.clearBackground = False
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    return True, drawer.GetDrawingText()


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
    """Persists campaigns, reaction definitions, and Excel plates on disk."""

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
        params = []
        for p in spec["parameters"]:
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

        space = ReactionSpace(parameters=params)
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

        # Save spec & clear old history if resetting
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
        sub_mmol = spec.get("substrate_mmol")
        tot_ul = spec.get("total_volume_ul")
        stocks = self._build_stock_specs(spec)

        plate_df = camp.suggest_plate(
            batch_size=batch_size,
            plate_format=plate_format,
            init_strategy=spec.get("init_strategy", "maxmin"),
            substrate_mmol=float(sub_mmol) if sub_mmol else None,
            total_volume_ul=float(tot_ul) if tot_ul else None,
            stock_specs=stocks if stocks else None,
        )
        cdir = self.campaign_dir(slug)
        next_r = camp.current_round + 1
        xlsx_path = cdir / f"round_{next_r}_to_run.xlsx"
        camp.export_plate(plate_df, xlsx_path, plate_format=plate_format)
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
        cdir = self.campaign_dir(slug)
        p_json = cdir / "pending_plate.json"
        if p_json.exists():
            return pd.read_json(p_json, orient="records")
        spec, camp = self.load(slug)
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

        # Build SMILES lookup across all chemical parameters so UI can show molecule cards on well hover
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
            "space_summary": camp.space.summary(),
            "current_round": camp.current_round,
            "next_round": next_round,
            "num_observations": camp.num_observations,
            "is_converged": camp.is_converged,
            "plate_dimensions": {"rows": n_rows, "cols": n_cols, "format": plate_format},
            "smiles_index": smiles_index,
            "pending_plate": _clean_json_records(pending_df),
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
                "reagent_presets": REAGENT_PRESETS,
                "starter_templates": STARTER_TEMPLATES,
            }
        )

    @app.get("/api/mol_svg")
    def get_mol_svg() -> Response:
        smiles = request.args.get("smiles", "")
        width = int(request.args.get("w", 180))
        height = int(request.args.get("h", 120))
        ok, svg = render_smiles_svg(smiles, width=width, height=height)
        return jsonify({"valid": ok, "svg": svg, "smiles": smiles})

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
            # Regenerate if requested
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
            # Coerce empty strings to NaN in objective columns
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
