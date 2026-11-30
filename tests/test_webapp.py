"""Integration tests for the RxnOpt Chemist Studio Flask web application."""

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

    # 2. Live RDKit 2D SVG rendering
    r_svg = client.get("/api/mol_svg?smiles=c1ccccc1")
    assert r_svg.status_code == 200
    assert r_svg.get_json()["valid"] is True
    assert "<svg" in r_svg.get_json()["svg"]

    r_bad = client.get("/api/mol_svg?smiles=NOT_SMILES")
    assert r_bad.get_json()["valid"] is False

    # 3. Create campaign & generate Round 1 plate
    spec = presets_json["starter_templates"]["blank_custom"]
    spec["batch_size"] = 5
    r_create = client.post("/api/campaigns", json=spec)
    assert r_create.status_code == 200
    camp_state = r_create.get_json()
    slug = camp_state["slug"]
    assert camp_state["next_round"] == 1
    assert len(camp_state["pending_plate"]) == 5

    # 4. Download Excel plate
    r_dl = client.get(f"/api/campaigns/{slug}/download_plate/1")
    assert r_dl.status_code == 200
    assert len(r_dl.data) > 1000

    # 5. Submit Round 1 yields via web table -> triggers BoTorch GP & Round 2 plate
    rows = camp_state["pending_plate"]
    for idx, row in enumerate(rows):
        row["yield_pct"] = 55.0 + idx * 8.0
    r_obs = client.post(f"/api/campaigns/{slug}/observe_table", json={"rows": rows})
    assert r_obs.status_code == 200
    next_state = r_obs.get_json()
    assert next_state["current_round"] == 1
    assert next_state["next_round"] == 2
    assert next_state["num_observations"] == 5
    assert "pred_yield_pct_mean" in next_state["pending_plate"][0]
