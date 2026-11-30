# `rxnopt` — Closed-Loop Bayesian Optimization for High-Throughput Organic Reaction Discovery

**[Launch Live Web App (RxnOpt Studio — No Installation Required) →](https://sripatijana.github.io/rxnopt/)**

`rxnopt` is a modular Python package and browser-native studio for **chemical space exploration** and **closed-loop Bayesian Optimization (BO)** coupled with **High-Throughput Experimentation (HTE)** (24-, 48-, 96-, and 384-well plates).

## Workflow Overview

```text
[1. Define ReactionSpace]  ──► Ligands, Bases, Solvents (SMILES -> RDKit Fingerprints + PhysChem)
                               + Continuous/Discrete Conditions (Temp, Loading, Stoichiometry)
                               + Safety & Hardware Constraints (Exclusions, Uniform Block Temp)
          │
          ▼
[2. Round 1 Cold-Start]    ──► Kennard–Stone MaxMin / K-Means / LHS Space-Filling Plate
          │
          ▼
[3. Export HTE Plate]      ──► .xlsx / .csv (Well list, 2D glovebox map, µL stock dispense volumes)
          │
          ▼
[4. Run HTE + LC-MS/HPLC]  ──► Chemist / liquid handler executes plate & fills analytical yields
          │
          ▼
[5. Ingest & Learn]        ──► campaign.observe_plate("round_1.xlsx")
                               Fits BoTorch GP with Mixed Tanimoto + Matérn-5/2 Kernel
          │
          ▼
[6. Propose Next Batch]    ──► Parallel qLogNEI (single-obj) or qLogNEHVI (multi-obj Yield + Selectivity)
                               Repeat 2–4 iterations until target yield/selectivity is reached!
```

## Installation

```bash
pip install -e ".[dev]"
```

## Graphical Web Interface (No Coding Needed)

Launch **RxnOpt Studio** in your browser to add SMILES with live 2D RDKit structure previews, inspect 24/48/96/384-well HTE plates, download `.xlsx` bench maps, and upload or type LC-MS yields across iterative Bayesian Optimization rounds:

```bash
rxnopt-ui
```
*(On macOS, you can also double-click `Launch_RxnOpt_Studio.command` directly in Finder.)*

## Python API Quickstart

```python
from rxnopt import (
    ChemicalParameter,
    DiscreteNumericalParameter,
    ExclusionConstraint,
    ObjectiveSpec,
    ReactionCampaign,
    ReactionSpace,
    StockDispenseSpec,
)

# 1. Define chemical components via SMILES (automatically featurized with RDKit)
ligand = ChemicalParameter(
    name="ligand",
    role="ligand",
    smiles_map={
        "BrettPhos": "COc1ccc(OC)c(c2ccccc2P(C2CCCCC2)C2CCCCC2)c1-c1c(C(C)C)cc(C(C)C)cc1C(C)C",
        "XPhos": "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1",
        "tBuXPhos": "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C(C)(C)C)C(C)(C)C)c(C(C)C)c1",
        "PPh3": "c1ccc(P(c2ccccc2)c2ccccc2)cc1",
    },
)
base = ChemicalParameter(
    name="base",
    role="base",
    smiles_map={
        "BTMG": "CN(C)C(=NC(C)(C)C)N(C)C",
        "DBU": "N1=C2CCCCN2CCC1",
        "KOtBu": "CC(C)(C)[O-].[K+]",
    },
)
solvent = ChemicalParameter(
    name="solvent",
    role="solvent",
    smiles_map={
        "1,4-dioxane": "O1CCOCC1",
        "toluene": "Cc1ccccc1",
        "DMF": "CN(C)C=O",
    },
)
temperature = DiscreteNumericalParameter("temperature_c", [60, 80, 100, 120], unit="°C")

# Optional safety/chemical compatibility constraint
no_kotbu_dmf_hot = ExclusionConstraint(
    {"base": "KOtBu", "solvent": "DMF", "temperature_c": lambda t: t >= 100},
    reason="Avoid exothermic KOtBu + DMF decomposition at high temperature",
)

space = ReactionSpace(
    parameters=[ligand, base, solvent, temperature],
    constraints=[no_kotbu_dmf_hot],
)

# 2. Initialize single- or multi-objective campaign
campaign = ReactionCampaign(
    space=space,
    objectives=[
        ObjectiveSpec("yield_pct", direction="maximize", bounds=(0, 100), target_threshold=90.0),
        ObjectiveSpec("selectivity_pct", direction="maximize", bounds=(0, 100), target_threshold=95.0),
    ],
)

# 3. Generate Round 1 24-well HTE plate & export multi-sheet Excel map
plate_r1 = campaign.suggest_plate(
    batch_size=24,
    plate_format=24,
    substrate_mmol=0.05,
    total_volume_ul=500.0,
    stock_specs=[
        StockDispenseSpec("ligand", equivalents=0.05, stock_molarity_m=0.05),
        StockDispenseSpec("base", equivalents=1.5, stock_molarity_m=0.75),
    ],
)
campaign.export_plate(plate_r1, "plates/round_1_plate.xlsx", plate_format=24)

# 4. After running HTE + LC-MS, import filled Excel sheet and suggest Round 2!
# campaign.observe_plate("plates/round_1_plate_completed.xlsx")
# plate_r2 = campaign.suggest_plate(batch_size=24, plate_format=24)
```
