"""Unit tests for HTE well-plate formatting, stock volume calculations, and CSV/Excel I/O."""

import numpy as np
import pandas as pd

from rxnopt.hte import (
    StockDispenseSpec,
    export_plate_file,
    format_hte_plate,
    import_plate_results,
)
from rxnopt.objectives import ObjectiveSpec


def test_plate_formatting_dispense_and_excel_roundtrip(tmp_path):
    suggestions = pd.DataFrame(
        {
            "ligand": ["XPhos", "BrettPhos", "SPhos", "RuPhos"],
            "base": ["BTMG", "DBU", "BTMG", "KOtBu"],
            "catalyst_mol_pct": [2.0, 4.0, 2.0, 5.0],
        }
    )
    objectives = [
        ObjectiveSpec("yield_pct", "maximize", bounds=(0, 100)),
        ObjectiveSpec("ee_pct", "maximize", bounds=(0, 100)),
    ]
    stocks = [
        StockDispenseSpec(
            "catalyst", equivalents="catalyst_mol_pct", stock_molarity_m=0.02, is_mol_percent=True
        ),
        StockDispenseSpec("base", equivalents=1.5, stock_molarity_m=0.5),
    ]
    plate = format_hte_plate(
        suggestions_df=suggestions,
        objectives=objectives,
        round_index=1,
        plate_format=24,
        control_reaction={"ligand": "XPhos", "base": "BTMG", "catalyst_mol_pct": 2.0},
        substrate_mmol=0.05,
        total_volume_ul=400.0,
        stock_specs=stocks,
    )

    assert len(plate) == 5  # 4 optimization + 1 control well
    assert list(plate["well_id"]) == ["A01", "A02", "A03", "A04", "A05"]
    # For 0.05 mmol * 2 mol% = 0.001 mmol; at 0.02 M -> 0.05 mL = 50 uL
    assert np.isclose(plate.loc[0, "dispense_catalyst_uL"], 50.0)
    # For 0.05 mmol * 1.5 eq = 0.075 mmol; at 0.5 M -> 0.15 mL = 150 uL
    assert np.isclose(plate.loc[0, "dispense_base_uL"], 150.0)
    assert np.isclose(plate.loc[0, "dispense_makeup_solvent_uL"], 200.0)

    xlsx_path = tmp_path / "plate_r1.xlsx"
    export_plate_file(
        plate, xlsx_path, parameter_names=["ligand", "base", "catalyst_mol_pct"], plate_format=24
    )
    assert xlsx_path.exists()

    # Simulate chemist filling yields in Excel (leaving one well failed/NaN)
    loaded = pd.read_excel(xlsx_path, sheet_name="well_list")
    loaded["yield_pct"] = [82.5, 94.0, np.nan, 71.0, 80.0]
    loaded["ee_pct"] = [88.0, 96.5, np.nan, 79.0, 87.5]
    completed_xlsx = tmp_path / "plate_r1_done.xlsx"
    export_plate_file(
        loaded,
        completed_xlsx,
        parameter_names=["ligand", "base", "catalyst_mol_pct"],
        plate_format=24,
    )

    ingested = import_plate_results(
        completed_xlsx,
        parameter_names=["ligand", "base", "catalyst_mol_pct"],
        objectives=objectives,
        include_controls=False,
    )
    # 4 optimization wells minus 1 failed NaN well = 3 valid wells (control excluded by default)
    assert len(ingested) == 3
    assert set(ingested["well_id"]) == {"A01", "A02", "A04"}
