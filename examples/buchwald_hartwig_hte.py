"""End-to-end closed-loop Buchwald–Hartwig C–N coupling HTE simulation.

Demonstrates:
1. Encoding 8 phosphine ligands, 4 organic/inorganic bases, 4 solvents, and 4 temperatures
   (512 combinations minus incompatible exclusions) using RDKit Morgan fingerprints +
   physicochemical descriptors.
2. Designing 16-well HTE plates (on a 24-well block with 1 control well + µL stock dispense calc).
3. Exporting multi-sheet `.xlsx` plate maps (`well_list`, `visual_plate_map`, `reagent_summary`),
   simulating experimental LC-MS measurements (Yield % + Chemoselectivity %), and importing
   completed plates back into `ReactionCampaign` over 4 closed-loop iterations.
4. Comparing Bayesian Optimization (`qLogNEHVI` with mixed Tanimoto + Matérn GP) against
   random HTE screening.
"""

from __future__ import annotations

from pathlib import Path
import tempfile
from typing import Mapping

import numpy as np
import pandas as pd

from rxnopt import (
    ChemicalParameter,
    DiscreteNumericalParameter,
    ExclusionConstraint,
    ObjectiveSpec,
    OptimizationConfig,
    ReactionCampaign,
    ReactionSpace,
    StockDispenseSpec,
)


def build_buchwald_hartwig_space() -> ReactionSpace:
    ligands = ChemicalParameter(
        name="ligand",
        role="ligand",
        smiles_map={
            "BrettPhos": "COc1ccc(OC)c(c2ccccc2P(C2CCCCC2)C2CCCCC2)c1-c1c(C(C)C)cc(C(C)C)cc1C(C)C",
            "tBuBrettPhos": "COc1ccc(OC)c(c2ccccc2P(C(C)(C)C)C(C)(C)C)c1-c1c(C(C)C)cc(C(C)C)cc1C(C)C",
            "XPhos": "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1",
            "tBuXPhos": "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C(C)(C)C)C(C)(C)C)c(C(C)C)c1",
            "RuPhos": "CC(C)Oc1cccc(OC(C)C)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
            "SPhos": "COc1cccc(OC)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
            "CyJohnPhos": "c1ccc(-c2ccccc2P(C2CCCCC2)C2CCCCC2)cc1",
            "PPh3": "c1ccc(P(c2ccccc2)c2ccccc2)cc1",
        },
    )
    bases = ChemicalParameter(
        name="base",
        role="base",
        smiles_map={
            "BTMG": "CN(C)C(=NC(C)(C)C)N(C)C",
            "MTBD": "CN1CCCN2CCCN=C12",
            "DBU": "N1=C2CCCCN2CCC1",
            "KOtBu": "CC(C)(C)[O-].[K+]",
        },
    )
    solvents = ChemicalParameter(
        name="solvent",
        role="solvent",
        smiles_map={
            "1,4-dioxane": "O1CCOCC1",
            "toluene": "Cc1ccccc1",
            "t-AmOH": "CCC(C)(C)O",
            "DMF": "CN(C)C=O",
        },
    )
    temperature = DiscreteNumericalParameter(
        name="temperature_c", values=[60.0, 80.0, 100.0, 120.0], unit="°C"
    )

    # Chemical safety rule: exclude KOtBu + DMF at >= 100 °C
    safety_rule = ExclusionConstraint(
        {"base": "KOtBu", "solvent": "DMF", "temperature_c": lambda t: t >= 100.0},
        reason="Exothermic decomposition risk for KOtBu in DMF at >= 100 °C",
    )

    return ReactionSpace(
        parameters=[ligands, bases, solvents, temperature],
        constraints=[safety_rule],
    )


def virtual_lcms_experiment(row: Mapping, rng: np.random.Generator) -> tuple[float, float]:
    """Synthetic mechanistic response surface for Pd-catalyzed C-N coupling of a base-sensitive heteroaryl halide.

    True chemical optimum: bulky biaryl dialkylphosphine (`BrettPhos` / `tBuBrettPhos`) +
    soluble strong guanidine base (`BTMG` / `MTBD`) in ethereal/alcoholic solvent (`1,4-dioxane`
    or `t-AmOH`) around 95–105 °C. Too high temperature (120 °C) or `KOtBu` causes hydrodehalogenation
    and lowers chemoselectivity.
    """
    lig_eff = {
        "BrettPhos": 44.0,
        "tBuBrettPhos": 41.0,
        "RuPhos": 33.0,
        "XPhos": 30.0,
        "tBuXPhos": 27.0,
        "SPhos": 25.0,
        "CyJohnPhos": 16.0,
        "PPh3": 5.0,
    }[row["ligand"]]

    base_eff = {
        "BTMG": 28.0,
        "MTBD": 25.0,
        "DBU": 15.0,
        "KOtBu": 18.0,
    }[row["base"]]

    solv_eff = {
        "1,4-dioxane": 16.0,
        "t-AmOH": 14.0,
        "toluene": 10.0,
        "DMF": 8.0,
    }[row["solvent"]]

    temp = float(row["temperature_c"])
    # Optimal activation near 100 °C; protodehalogenation above 105 °C
    temp_yield_term = 11.0 * np.exp(-((temp - 100.0) / 24.0) ** 2)

    # Cooperative synergy between BrettPhos-type ligands and soluble guanidine bases
    synergy = 0.0
    if row["ligand"] in ("BrettPhos", "tBuBrettPhos") and row["base"] in ("BTMG", "MTBD"):
        synergy += 7.5
    if row["base"] == "KOtBu" and temp >= 100.0:
        synergy -= 14.0  # base-induced substrate decomposition

    raw_yield = lig_eff + base_eff + solv_eff + temp_yield_term + synergy + rng.normal(0, 1.5)
    yield_pct = float(np.clip(raw_yield, 0.0, 99.5))

    # Chemoselectivity (%) penalized by nucleophilic/strong alkoxide base and excess heat
    sel_base_pen = {"BTMG": 0.0, "MTBD": -1.5, "DBU": -6.0, "KOtBu": -18.0}[row["base"]]
    sel_temp_pen = -0.22 * max(temp - 85.0, 0.0) ** 1.25
    sel_lig_bonus = 4.0 if row["ligand"] in ("BrettPhos", "RuPhos") else 0.0
    raw_sel = 96.0 + sel_base_pen + sel_temp_pen + sel_lig_bonus + rng.normal(0, 1.0)
    sel_pct = float(np.clip(raw_sel, 35.0, 99.5))

    return round(yield_pct, 2), round(sel_pct, 2)


def run_closed_loop_demo(output_dir: Path | None = None) -> ReactionCampaign:
    space = build_buchwald_hartwig_space()
    print("=== Reaction Space Summary ===")
    print(space.summary())

    objectives = [
        ObjectiveSpec(
            name="yield_pct",
            direction="maximize",
            bounds=(0.0, 100.0),
            reference_point=10.0,
            target_threshold=92.0,
        ),
        ObjectiveSpec(
            name="selectivity_pct",
            direction="maximize",
            bounds=(0.0, 100.0),
            reference_point=50.0,
            target_threshold=93.0,
        ),
    ]

    campaign = ReactionCampaign(
        space=space,
        objectives=objectives,
        config=OptimizationConfig(
            kernel_type="mixed_tanimoto_matern",
            num_mc_samples=64,
            seed=7,
        ),
        name="buchwald_hartwig_cn_coupling",
    )

    work_dir = output_dir or Path(tempfile.mkdtemp(prefix="rxnopt_demo_"))
    work_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(101)

    stock_specs = [
        StockDispenseSpec("ligand", equivalents=0.04, stock_molarity_m=0.04),
        StockDispenseSpec("base", equivalents=1.5, stock_molarity_m=0.75),
    ]

    for r in range(1, 5):
        plate_df = campaign.suggest_plate(
            batch_size=12,
            plate_format=24,
            init_strategy="maxmin",
            substrate_mmol=0.05,
            total_volume_ul=500.0,
            stock_specs=stock_specs,
        )
        plate_path = work_dir / f"round_{r}_hte_plate.xlsx"
        campaign.export_plate(plate_df, plate_path, plate_format=24)

        # Simulate running the HTE plate and filling LC-MS yields into the Excel sheet
        measured = pd.read_excel(plate_path, sheet_name="well_list")
        yields, sels = [], []
        for _, row in measured.iterrows():
            y, s = virtual_lcms_experiment(row, rng)
            yields.append(y)
            sels.append(s)
        measured["yield_pct"] = yields
        measured["selectivity_pct"] = sels
        completed_path = work_dir / f"round_{r}_hte_completed.xlsx"
        campaign.export_plate(measured, completed_path, plate_format=24)

        # Feed completed plate back into closed-loop campaign
        campaign.observe_plate(completed_path)
        summary = campaign.round_summary().iloc[-1]
        print(
            f"Round {r}: best_yield={summary['cumulative_best_yield_pct']:.1f}%, "
            f"best_sel={summary['cumulative_best_selectivity_pct']:.1f}%, "
            f"hypervolume={summary['hypervolume']:.1f}, "
            f"converged={campaign.is_converged}"
        )
        if campaign.is_converged:
            print(f"--> Target reaction optimization criteria achieved in Round {r}!")
            break

    print("\n=== Top Discovered Conditions ===")
    print(campaign.best_experiments(top_k=5).to_string(index=False))

    print("\n=== Parameter Importance (Yield) ===")
    print(campaign.parameter_importance("yield_pct").to_string(index=False))
    return campaign


if __name__ == "__main__":
    run_closed_loop_demo()
