"""Integration tests for the RxnOpt Chemist Studio Flask web application."""

import io
import pandas as pd
from rxnopt.webapp import create_app


def test_webapp_end_to_end_campaign_flow(tmp_path):
    app = create_app(storage_dir=tmp_path / "ui_campaigns")
    client = app.test_client()

    # 1. Index HTML & presets
    r_index = client.get("/")
    assert r_index.status_code == 200
    assert b"RxnOpt Studio" in r_index.data

    r_presets = client.get("/api/presets")
    assert r_presets.status_code == 200
    presets_json = r_presets.get_json()
    assert "common_solvents" in presets_json["reagent_presets"]
    assert "time_h" in presets_json["numerical_condition_presets"]
    assert "concentration_m" in presets_json["numerical_condition_presets"]

    # 2. Live RDKit 2D SVG + Molecular Weight + MolBlock rendering (for 2D Sketcher)
    r_svg = client.get("/api/mol_svg?smiles=c1ccccc1")
    assert r_svg.status_code == 200
    svg_payload = r_svg.get_json()
    assert svg_payload["valid"] is True
    assert "<svg" in svg_payload["svg"]
    assert abs(svg_payload["mw"] - 78.11) < 0.05
    assert "V2000" in svg_payload["molblock"]

    r_bad = client.get("/api/mol_svg?smiles=NOT_SMILES")
    assert r_bad.get_json()["valid"] is False

    # 3. Create campaign with substrates, multi-value catalyst mol%, boiling guard & exclusion rule
    spec = presets_json["starter_templates"]["asymmetric_catalysis"]
    spec["batch_size"] = 6
    spec["boiling_guard_mode"] = "exclude_reflux"  # MTBE (bp 55 °C) excluded at >= 61 °C!
    spec["constraints"] = [
        {
            "clauses": [
                {"param": "base", "op": "=", "value": "DBU"},
                {"param": "solvent", "op": "=", "value": "Toluene"},
            ],
            "reason": "Exclude DBU + Toluene test rule",
        }
    ]
    r_create = client.post("/api/campaigns", json=spec)
    assert r_create.status_code == 200
    camp_state = r_create.get_json()
    slug = camp_state["slug"]
    assert camp_state["next_round"] == 1
    assert len(camp_state["pending_plate"]) == 6

    # Verify exclusion rules & boiling-point guard were enforced on suggested wells
    for well in camp_state["pending_plate"]:
        assert not (well["base"] == "DBU" and well["solvent"] == "Toluene")
        if well["solvent"] == "MTBE":
            assert float(well["temperature_c"]) <= 60.0

    # Verify auto-expanded catalyst mol% parameter ("5.0, 10.0" -> chiral_catalyst_mol_pct)
    eff_names = [p["name"] for p in camp_state["effective_parameters"]]
    assert "chiral_catalyst_mol_pct" in eff_names
    assert "time_h" in eff_names
    assert "concentration_m" in eff_names

    # Verify Stock Master-Mix Plan (+15% overage) & Pipetting Map
    assert len(camp_state["stock_plan"]["stockSolutions"]) >= 4
    assert len(camp_state["stock_plan"]["wellPipetting"]) == 6

    # Verify per-well solvent volume (µL) = (0.10 mmol / concentration_m) * 1000
    for well in camp_state["pending_plate"]:
        expected_ul = round((0.10 / float(well["concentration_m"])) * 1000.0, 1)
        assert well["solvent_volume_uL"] == expected_ul
        assert "time_h" in well
        assert "temperature_c" in well

    # Verify bench weighing recipes include substrates (mg/mmol) and solvent (µL)
    assert len(camp_state["well_recipes"]) == 6
    first_recipe = camp_state["well_recipes"][0]
    assert any("Benzaldehyde" in item["reagent"] and item["mass_mg"] > 0 for item in first_recipe)
    assert any(item["category"] == "Solvent" and item["volume_uL"] > 0 for item in first_recipe)

    # 4. Download 6-sheet Excel plate (.xlsx) including stock_master_mixes & pipetting_checklist
    r_dl = client.get(f"/api/campaigns/{slug}/download_plate/1")
    assert r_dl.status_code == 200
    xl = pd.ExcelFile(io.BytesIO(r_dl.data))
    assert {
        "well_list",
        "visual_plate_map",
        "bench_weighing_sheet",
        "stock_master_mixes",
        "pipetting_checklist",
        "reagent_summary",
    }.issubset(set(xl.sheet_names))

    # 5. Submit Round 1 yields + ee via web table -> triggers BoTorch GP & Round 2 plate
    rows = camp_state["pending_plate"]
    for idx, row in enumerate(rows):
        row["yield_pct"] = 55.0 + idx * 6.0
        row["ee_pct"] = 60.0 + idx * 7.0
    r_obs = client.post(f"/api/campaigns/{slug}/observe_table", json={"rows": rows})
    assert r_obs.status_code == 200
    next_state = r_obs.get_json()
    assert next_state["current_round"] == 1
    assert next_state["next_round"] == 2
    assert next_state["num_observations"] == 6
    assert "pred_yield_pct_mean" in next_state["pending_plate"][0]
    assert "solvent_volume_uL" in next_state["pending_plate"][0]
