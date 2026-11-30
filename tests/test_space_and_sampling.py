"""Unit tests for ReactionSpace, constraints, and cold-start samplers."""

import pytest

from rxnopt.initialization import sample_initial_experiments
from rxnopt.space import (
    CategoricalParameter,
    ChemicalParameter,
    ContinuousParameter,
    DiscreteNumericalParameter,
    ExclusionConstraint,
    PlateUniformParameterConstraint,
    ReactionSpace,
)


def _make_sample_space(with_plate_constraint: bool = False) -> ReactionSpace:
    solvents = ChemicalParameter(
        "solvent",
        {
            "THF": "C1CCOC1",
            "toluene": "Cc1ccccc1",
            "DMF": "CN(C)C=O",
            "MeCN": "CC#N",
        },
    )
    bases = ChemicalParameter(
        "base",
        {
            "Et3N": "CCN(CC)CC",
            "DBU": "N1=C2CCCCN2CCC1",
            "KOtBu": "CC(C)(C)[O-].[K+]",
        },
    )
    temp = ContinuousParameter("temp_c", bounds=(40.0, 120.0), grid_points=5)
    wavelength = DiscreteNumericalParameter("led_nm", [390, 440, 465])
    atmosphere = CategoricalParameter("atmosphere", ["N2", "air"])

    excl = ExclusionConstraint({"solvent": "DMF", "base": "KOtBu"})
    plate_consts = (
        [PlateUniformParameterConstraint("temp_c")] if with_plate_constraint else []
    )
    return ReactionSpace(
        parameters=[solvents, bases, temp, wavelength, atmosphere],
        constraints=[excl],
        plate_constraints=plate_consts,
    )


def test_space_encoding_and_constraints():
    space = _make_sample_space()
    pool_df, pool_feats = space.candidate_pool()

    # 4 * 3 * 5 * 3 * 2 = 360 total, minus 1 * 1 * 5 * 3 * 2 = 30 excluded = 330
    assert space.combinatorial_size == 360
    assert len(pool_df) == 330
    assert pool_feats.shape == (330, space.num_features)
    assert not ((pool_df["solvent"] == "DMF") & (pool_df["base"] == "KOtBu")).any()
    assert len(space.binary_indices) + len(space.continuous_indices) == space.num_features


@pytest.mark.parametrize("strategy", ["maxmin", "kmeans", "lhs", "random"])
def test_cold_start_samplers(strategy):
    space = _make_sample_space()
    batch = sample_initial_experiments(space, batch_size=12, strategy=strategy, seed=11)
    assert len(batch) == 12
    assert len(space.candidate_key_series(batch).unique()) == 12


def test_plate_uniform_constraint_in_cold_start():
    space = _make_sample_space(with_plate_constraint=True)
    batch = sample_initial_experiments(space, batch_size=10, strategy="maxmin")
    assert len(batch) == 10
    assert batch["temp_c"].nunique() == 1
