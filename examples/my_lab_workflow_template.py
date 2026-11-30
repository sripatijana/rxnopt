"""Step-by-step template for running a real closed-loop HTE campaign in the lab.

Usage:
  1. Edit `build_my_reaction_space()` below with your own SMILES & reaction conditions.
  2. Run Round 1 to generate your first 24-well Excel sheet:
       ./.venv/bin/python3 examples/my_lab_workflow_template.py
  3. Open `plates/round_1_to_run.xlsx`, run the 24 reactions in the lab, type your
     LC-MS/HPLC/NMR yields into the `yield_pct` column of the `well_list` tab, and
     save it as `plates/round_1_completed.xlsx`.
  4. Re-run this script! It will automatically load all `round_*_completed.xlsx` files,
     train the Bayesian Optimization model, and generate `plates/round_2_to_run.xlsx`!
"""

from pathlib import Path

from rxnopt import (
    ChemicalParameter,
    DiscreteNumericalParameter,
    ObjectiveSpec,
    ReactionCampaign,
    ReactionSpace,
    StockDispenseSpec,
)

PLATES_DIR = Path(__file__).resolve().parent.parent / "plates"


def build_my_reaction_space() -> ReactionSpace:
    # Replace these SMILES with the catalysts/ligands/bases/solvents in your lab!
    ligand = ChemicalParameter(
        name="ligand",
        role="ligand",
        smiles_map={
            "BrettPhos": "COc1ccc(OC)c(c2ccccc2P(C2CCCCC2)C2CCCCC2)c1-c1c(C(C)C)cc(C(C)C)cc1C(C)C",
            "XPhos": "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1",
            "SPhos": "COc1cccc(OC)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
            "RuPhos": "CC(C)Oc1cccc(OC(C)C)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
            "PPh3": "c1ccc(P(c2ccccc2)c2ccccc2)cc1",
        },
    )
    base = ChemicalParameter(
        name="base",
        role="base",
        smiles_map={
            "BTMG": "CN(C)C(=NC(C)(C)C)N(C)C",
            "DBU": "N1=C2CCCCN2CCC1",
            "Et3N": "CCN(CC)CC",
            "KOtBu": "CC(C)(C)[O-].[K+]",
        },
    )
    solvent = ChemicalParameter(
        name="solvent",
        role="solvent",
        smiles_map={
            "1,4-dioxane": "O1CCOCC1",
            "toluene": "Cc1ccccc1",
            "MeCN": "CC#N",
            "DMF": "CN(C)C=O",
        },
    )
    temperature = DiscreteNumericalParameter(
        name="temperature_c",
        values=[60, 80, 100],
        unit="°C",
    )
    return ReactionSpace(parameters=[ligand, base, solvent, temperature])


def main() -> None:
    PLATES_DIR.mkdir(parents=True, exist_ok=True)
    space = build_my_reaction_space()

    # Single objective (Yield %); add a second ObjectiveSpec for selectivity/ee if needed!
    campaign = ReactionCampaign(
        space=space,
        objectives=[
            ObjectiveSpec(
                name="yield_pct",
                direction="maximize",
                bounds=(0.0, 100.0),
                target_threshold=90.0,
            ),
        ],
    )

    # Automatically load all completed plates from previous rounds (round_1_completed.xlsx, etc.)
    completed_files = sorted(PLATES_DIR.glob("round_*_completed.xlsx"))
    for xlsx_file in completed_files:
        print(f"Loading completed experimental data from: {xlsx_file.name}")
        campaign.observe_plate(xlsx_file)

    if campaign.num_observations > 0:
        print("\n=== Optimization Progress So Far ===")
        print(campaign.round_summary().to_string(index=False))
        print("\n=== Top 5 Reaction Conditions So Far ===")
        print(campaign.best_experiments(top_k=5).to_string(index=False))

        if campaign.is_converged:
            print("\nTarget yield reached! Optimization complete.")
            return

    # Propose the next 24-well HTE plate
    next_round = campaign.current_round + 1
    next_plate = campaign.suggest_plate(
        batch_size=24,
        plate_format=24,
        substrate_mmol=0.05,
        total_volume_ul=500.0,
        stock_specs=[
            StockDispenseSpec("ligand", equivalents=0.05, stock_molarity_m=0.05),
            StockDispenseSpec("base", equivalents=1.5, stock_molarity_m=0.75),
        ],
    )

    out_path = PLATES_DIR / f"round_{next_round}_to_run.xlsx"
    campaign.export_plate(next_plate, out_path, plate_format=24)
    print(f"\nGenerated Round {next_round} HTE plate -> {out_path}")
    print(
        f"Next step: Run these reactions in the lab, enter yields into the 'yield_pct' "
        f"column of '{out_path.name}', save it as 'round_{next_round}_completed.xlsx' "
        f"inside '{PLATES_DIR}', and run this script again!"
    )


if __name__ == "__main__":
    main()
