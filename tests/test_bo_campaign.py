"""Integration tests for single- and multi-objective BoTorch closed-loop HTE campaigns."""

import numpy as np

from rxnopt import (
    ChemicalParameter,
    DiscreteNumericalParameter,
    ObjectiveSpec,
    OptimizationConfig,
    PlateUniformParameterConstraint,
    ReactionCampaign,
    ReactionSpace,
)


def _small_reaction_space(uniform_temp: bool = False) -> ReactionSpace:
    ligands = ChemicalParameter(
        "ligand",
        {
            "BrettPhos": "COc1ccc(OC)c(c2ccccc2P(C2CCCCC2)C2CCCCC2)c1-c1c(C(C)C)cc(C(C)C)cc1C(C)C",
            "XPhos": "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1",
            "CyJohnPhos": "c1ccc(-c2ccccc2P(C2CCCCC2)C2CCCCC2)cc1",
            "PPh3": "c1ccc(P(c2ccccc2)c2ccccc2)cc1",
        },
    )
    solvents = ChemicalParameter(
        "solvent",
        {
            "1,4-dioxane": "O1CCOCC1",
            "toluene": "Cc1ccccc1",
            "MeCN": "CC#N",
        },
    )
    temp = DiscreteNumericalParameter("temp_c", [60.0, 90.0, 110.0])
    p_consts = [PlateUniformParameterConstraint("temp_c")] if uniform_temp else []
    return ReactionSpace([ligands, solvents, temp], plate_constraints=p_consts)


def test_single_objective_closed_loop_convergence():
    space = _small_reaction_space()
    campaign = ReactionCampaign(
        space=space,
        objectives=ObjectiveSpec(
            "yield_pct", direction="maximize", bounds=(0.0, 100.0), target_threshold=90.0
        ),
        config=OptimizationConfig(num_mc_samples=32, seed=21),
    )

    def oracle(row):
        lig_score = {"BrettPhos": 55.0, "XPhos": 40.0, "CyJohnPhos": 25.0, "PPh3": 10.0}[
            row["ligand"]
        ]
        sol_score = {"1,4-dioxane": 25.0, "toluene": 18.0, "MeCN": 8.0}[row["solvent"]]
        t_score = 15.0 if row["temp_c"] == 110.0 else (10.0 if row["temp_c"] == 90.0 else 2.0)
        return lig_score + sol_score + t_score

    for _ in range(3):
        batch = campaign.suggest(batch_size=6)
        assert len(batch) == 6
        batch["yield_pct"] = [oracle(r) for _, r in batch.iterrows()]
        campaign.observe(batch)
        if campaign.is_converged:
            break

    assert campaign.is_converged
    best = campaign.best_experiments(top_k=1).iloc[0]
    assert best["yield_pct"] >= 90.0
    assert best["ligand"] == "BrettPhos"

    imp = campaign.parameter_importance()
    assert set(imp["parameter"]) == {"ligand", "solvent", "temp_c"}


def test_multi_objective_qlognehvi_and_plate_constraint(tmp_path):
    space = _small_reaction_space(uniform_temp=True)
    campaign = ReactionCampaign(
        space=space,
        objectives=[
            ObjectiveSpec("yield_pct", direction="maximize", bounds=(0.0, 100.0)),
            ObjectiveSpec("impurity_pct", direction="minimize", bounds=(0.0, 50.0)),
        ],
        config=OptimizationConfig(num_mc_samples=32, seed=99),
    )

    for _ in range(2):
        plate = campaign.suggest_plate(batch_size=5, plate_format=24)
        # Uniform heating block constraint must hold on every suggested plate
        assert plate["temp_c"].nunique() == 1
        plate["yield_pct"] = np.linspace(55.0, 88.0, len(plate))
        plate["impurity_pct"] = np.linspace(12.0, 3.0, len(plate))
        csv_file = tmp_path / f"r_{campaign.current_round + 1}.csv"
        campaign.export_plate(plate, csv_file)
        campaign.observe_plate(csv_file)

    pareto = campaign.pareto_front()
    assert len(pareto) >= 1
    summary = campaign.round_summary()
    assert len(summary) == 2
    assert "hypervolume" in summary.columns
    assert summary["hypervolume"].iloc[1] >= summary["hypervolume"].iloc[0] - 1e-6

    preds = campaign.predict(space.candidate_pool()[0].head(4))
    assert "pred_yield_pct_mean" in preds.columns
    assert "pred_impurity_pct_std" in preds.columns
