"""Curated common lab reagent SMILES libraries and starter reaction templates for the UI."""

from __future__ import annotations

REAGENT_PRESETS: dict[str, dict[str, str]] = {
    "common_solvents": {
        "THF": "C1CCOC1",
        "1,4-Dioxane": "O1CCOCC1",
        "Toluene": "Cc1ccccc1",
        "MeCN": "CC#N",
        "DMF": "CN(C)C=O",
        "DMSO": "CS(=O)C",
        "DCM": "ClCCl",
        "t-AmOH": "CCC(C)(C)O",
    },
    "common_bases": {
        "Et3N": "CCN(CC)CC",
        "DIPEA": "CCN(C(C)C)C(C)C",
        "DBU": "N1=C2CCCCN2CCC1",
        "BTMG": "CN(C)C(=NC(C)(C)C)N(C)C",
        "K2CO3": "C(=O)([O-])[O-].[K+].[K+]",
        "Cs2CO3": "C(=O)([O-])[O-].[Cs+].[Cs+]",
        "KOtBu": "CC(C)(C)[O-].[K+]",
        "K3PO4": "[O-]P(=O)([O-])[O-].[K+].[K+].[K+]",
    },
    "phosphine_ligands": {
        "BrettPhos": "COc1ccc(OC)c(c2ccccc2P(C2CCCCC2)C2CCCCC2)c1-c1c(C(C)C)cc(C(C)C)cc1C(C)C",
        "XPhos": "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1",
        "SPhos": "COc1cccc(OC)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
        "RuPhos": "CC(C)Oc1cccc(OC(C)C)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
        "tBuXPhos": "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C(C)(C)C)C(C)(C)C)c(C(C)C)c1",
        "CyJohnPhos": "c1ccc(-c2ccccc2P(C2CCCCC2)C2CCCCC2)cc1",
        "PPh3": "c1ccc(P(c2ccccc2)c2ccccc2)cc1",
        "PCy3": "C1CCC(P(C2CCCCC2)C2CCCCC2)CC1",
    },
    "organic_photocatalysts": {
        "4CzIPN": "N#Cc1c(-n2c3ccccc3c3ccccc32)c(C#N)c(-n2c3ccccc3c3ccccc32)c(-n2c3ccccc3c3ccccc32)c1-n1c2ccccc2c2ccccc21",
        "Eosin_Y_neutral": "O=C1OC2(c3ccccc31)c1cc(Br)c(O)c(Br)c1Oc1c(Br)c(O)c(Br)cc12",
        "Acridinium_Mes": "Cc1cc(C)c(-c2c3ccccc3[n+](C)c3ccccc23)c(C)c1",
        "Benzophenone": "O=C(c1ccccc1)c1ccccc1",
    },
}

STARTER_TEMPLATES: dict[str, dict[str, object]] = {
    "blank_custom": {
        "label": "Blank Custom Reaction",
        "name": "my_reaction_campaign",
        "plate_format": 24,
        "batch_size": 12,
        "parameters": [
            {
                "name": "catalyst_or_ligand",
                "kind": "chemical",
                "role": "ligand",
                "items": [
                    {"name": "PPh3", "smiles": "c1ccc(P(c2ccccc2)c2ccccc2)cc1"},
                    {"name": "PCy3", "smiles": "C1CCC(P(C2CCCCC2)C2CCCCC2)CC1"},
                ],
            },
            {
                "name": "solvent",
                "kind": "chemical",
                "role": "solvent",
                "items": [
                    {"name": "THF", "smiles": "C1CCOC1"},
                    {"name": "Toluene", "smiles": "Cc1ccccc1"},
                    {"name": "MeCN", "smiles": "CC#N"},
                ],
            },
            {
                "name": "temperature_c",
                "kind": "numerical",
                "unit": "°C",
                "values": [40, 70, 100],
            },
        ],
        "objectives": [
            {
                "name": "yield_pct",
                "direction": "maximize",
                "low": 0.0,
                "high": 100.0,
                "target_threshold": 90.0,
            }
        ],
    },
    "cn_cross_coupling": {
        "label": "C–N Cross-Coupling (Yield + Selectivity)",
        "name": "buchwald_hartwig_hte",
        "plate_format": 24,
        "batch_size": 12,
        "parameters": [
            {
                "name": "ligand",
                "kind": "chemical",
                "role": "ligand",
                "items": [
                    {
                        "name": "BrettPhos",
                        "smiles": "COc1ccc(OC)c(c2ccccc2P(C2CCCCC2)C2CCCCC2)c1-c1c(C(C)C)cc(C(C)C)cc1C(C)C",
                    },
                    {
                        "name": "XPhos",
                        "smiles": "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1",
                    },
                    {
                        "name": "RuPhos",
                        "smiles": "CC(C)Oc1cccc(OC(C)C)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
                    },
                    {
                        "name": "SPhos",
                        "smiles": "COc1cccc(OC)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
                    },
                    {"name": "PPh3", "smiles": "c1ccc(P(c2ccccc2)c2ccccc2)cc1"},
                ],
            },
            {
                "name": "base",
                "kind": "chemical",
                "role": "base",
                "items": [
                    {"name": "BTMG", "smiles": "CN(C)C(=NC(C)(C)C)N(C)C"},
                    {"name": "DBU", "smiles": "N1=C2CCCCN2CCC1"},
                    {"name": "KOtBu", "smiles": "CC(C)(C)[O-].[K+]"},
                ],
            },
            {
                "name": "solvent",
                "kind": "chemical",
                "role": "solvent",
                "items": [
                    {"name": "1,4-Dioxane", "smiles": "O1CCOCC1"},
                    {"name": "Toluene", "smiles": "Cc1ccccc1"},
                    {"name": "t-AmOH", "smiles": "CCC(C)(C)O"},
                    {"name": "DMF", "smiles": "CN(C)C=O"},
                ],
            },
            {
                "name": "temperature_c",
                "kind": "numerical",
                "unit": "°C",
                "values": [60, 80, 100, 120],
            },
        ],
        "objectives": [
            {
                "name": "yield_pct",
                "direction": "maximize",
                "low": 0.0,
                "high": 100.0,
                "target_threshold": 90.0,
            },
            {
                "name": "selectivity_pct",
                "direction": "maximize",
                "low": 0.0,
                "high": 100.0,
                "target_threshold": 95.0,
            },
        ],
    },
    "photoredox_screen": {
        "label": "Photoredox Catalysis HTE Screen",
        "name": "photoredox_discovery",
        "plate_format": 24,
        "batch_size": 12,
        "parameters": [
            {
                "name": "photocatalyst",
                "kind": "chemical",
                "role": "catalyst",
                "items": [
                    {"name": k, "smiles": v}
                    for k, v in REAGENT_PRESETS["organic_photocatalysts"].items()
                ],
            },
            {
                "name": "base",
                "kind": "chemical",
                "role": "base",
                "items": [
                    {"name": "DIPEA", "smiles": "CCN(C(C)C)C(C)C"},
                    {"name": "DBU", "smiles": "N1=C2CCCCN2CCC1"},
                    {"name": "Cs2CO3", "smiles": "C(=O)([O-])[O-].[Cs+].[Cs+]"},
                ],
            },
            {
                "name": "solvent",
                "kind": "chemical",
                "role": "solvent",
                "items": [
                    {"name": "MeCN", "smiles": "CC#N"},
                    {"name": "DMSO", "smiles": "CS(=O)C"},
                    {"name": "DMF", "smiles": "CN(C)C=O"},
                ],
            },
            {
                "name": "wavelength_nm",
                "kind": "numerical",
                "unit": "nm",
                "values": [390, 427, 456],
            },
        ],
        "objectives": [
            {
                "name": "yield_pct",
                "direction": "maximize",
                "low": 0.0,
                "high": 100.0,
                "target_threshold": 85.0,
            }
        ],
    },
}
