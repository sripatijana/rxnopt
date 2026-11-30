"""Unit tests for chemical featurizers (RDKit Morgan, MACCS, PhysChem, Hybrid, Custom, OneHot)."""

import numpy as np
import pandas as pd
import pytest

from rxnopt.featurizers import (
    CompositeFeaturizer,
    CustomDescriptorFeaturizer,
    HybridRDKitFeaturizer,
    MACCSFeaturizer,
    MorganFingerprintFeaturizer,
    OneHotFeaturizer,
    RDKitPhysChemFeaturizer,
)

LIGAND_SMILES = {
    "PPh3": "c1ccc(P(c2ccccc2)c2ccccc2)cc1",
    "PCy3": "C1CCC(P(C2CCCCC2)C2CCCCC2)CC1",
    "XPhos": "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1",
    "BrettPhos": "COc1ccc(OC)c(c2ccccc2P(C2CCCCC2)C2CCCCC2)c1-c1c(C(C)C)cc(C(C)C)cc1C(C)C",
}


def test_morgan_fingerprint_binary_and_pca():
    fp = MorganFingerprintFeaturizer(radius=2, n_bits=128, drop_constant_bits=True)
    block = fp.featurize(LIGAND_SMILES, prefix="lig")
    assert block.entity_names == tuple(LIGAND_SMILES.keys())
    assert block.values.shape[0] == 4
    assert 1 <= block.values.shape[1] <= 128
    assert block.is_binary is True
    assert set(np.unique(block.values)).issubset({0.0, 1.0})

    fp_pca = MorganFingerprintFeaturizer(radius=2, n_bits=128, pca_components=2)
    pca_block = fp_pca.featurize(LIGAND_SMILES, prefix="lig")
    assert pca_block.values.shape == (4, 2)
    assert pca_block.is_binary is False
    assert np.all(pca_block.values >= -1e-9) and np.all(pca_block.values <= 1.0 + 1e-9)


def test_maccs_and_physchem_featurizers():
    maccs = MACCSFeaturizer(drop_constant_bits=True).featurize(LIGAND_SMILES, prefix="lig")
    assert maccs.is_binary is True
    assert maccs.values.shape[0] == 4

    phys = RDKitPhysChemFeaturizer(pca_components=3).featurize(LIGAND_SMILES, prefix="lig")
    assert phys.is_binary is False
    assert phys.values.shape == (4, 3)
    assert not np.isnan(phys.values).any()


def test_hybrid_and_composite_binary_masks():
    hyb = HybridRDKitFeaturizer(fp_bits=64, desc_pca_components=2)
    block = hyb.featurize(LIGAND_SMILES, prefix="lig")
    mask = block.column_binary_mask
    assert len(mask) == block.values.shape[1]
    assert sum(mask) >= 1
    assert sum(not b for b in mask) == 2

    comp = CompositeFeaturizer([OneHotFeaturizer(), RDKitPhysChemFeaturizer(pca_components=2)])
    cblock = comp.featurize(LIGAND_SMILES, prefix="lig")
    assert cblock.values.shape == (4, 6)
    assert cblock.column_binary_mask[:4] == (True, True, True, True)
    assert cblock.column_binary_mask[4:] == (False, False)


def test_custom_descriptor_featurizer_and_invalid_smiles():
    df_desc = pd.DataFrame(
        {"cone_angle": [145.0, 170.0, 210.0, 220.0], "v_bur": [29.0, 32.0, 46.0, 49.0]},
        index=list(LIGAND_SMILES.keys()),
    )
    cust = CustomDescriptorFeaturizer(df_desc).featurize(LIGAND_SMILES, prefix="dft")
    assert cust.values.shape == (4, 2)
    assert cust.feature_names == ("dft_cone_angle", "dft_v_bur")

    with pytest.raises(ValueError, match="Invalid SMILES"):
        MorganFingerprintFeaturizer().featurize({"bad": "NOT_A_SMILES"})
