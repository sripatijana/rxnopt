"""RDKit cheminformatics featurizers for organic reaction components."""

from __future__ import annotations

from typing import Mapping

import numpy as np
from sklearn.decomposition import PCA
from sklearn.preprocessing import MinMaxScaler, StandardScaler

from rxnopt.featurizers.base import ChemicalFeaturizer, FeatureBlock

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem, Descriptors, MACCSkeys, rdMolDescriptors

    try:
        from rdkit.Chem import rdFingerprintGenerator

        _HAS_FP_GENERATOR = True
    except ImportError:
        _HAS_FP_GENERATOR = False
    _HAS_RDKIT = True
except ImportError:  # pragma: no cover
    _HAS_RDKIT = False
    _HAS_FP_GENERATOR = False


def _parse_mol(name: str, smiles: str) -> "Chem.Mol":
    if not _HAS_RDKIT:
        raise ImportError(
            "RDKit is required for molecular featurization. Install via `pip install rdkit`."
        )
    if not smiles or not smiles.strip():
        # Empty/none solvent or additive placeholder -> dummy methane/empty handling
        mol = Chem.MolFromSmiles("")
        if mol is not None:
            return mol
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES for reagent {name!r}: {smiles!r}")
    return mol


def _drop_zero_variance(
    matrix: np.ndarray, feature_names: list[str], tol: float = 1e-10
) -> tuple[np.ndarray, list[str]]:
    """Drop constant columns across a candidate reagent set, keeping >=1 column."""
    if matrix.shape[0] <= 1 or matrix.shape[1] <= 1:
        return matrix, feature_names
    variances = np.var(matrix, axis=0)
    keep_mask = variances > tol
    if not np.any(keep_mask):
        return matrix[:, :1], feature_names[:1]
    kept_names = [n for n, k in zip(feature_names, keep_mask) if k]
    return matrix[:, keep_mask], kept_names


class MorganFingerprintFeaturizer(ChemicalFeaturizer):
    """ECFP-like circular Morgan fingerprints via RDKit.

    Parameters
    ----------
    radius:
        Morgan radius (2 corresponds to ECFP4, 3 to ECFP6).
    n_bits:
        Length of folded bit vector before optional variance filtering or PCA.
    use_chirality:
        Include tetrahedral/bond stereochemistry in atom invariants (useful for chiral ligands).
    drop_constant_bits:
        Remove fingerprint bits that are identical across all reagents in the parameter pool.
    pca_components:
        If set (e.g., ``8``), compresses fingerprints to continuous principal components
        scaled to ``[0, 1]``. When ``None`` (default), preserves binary ``{0, 1}`` bits
        so Tanimoto GP kernels can operate directly on chemical similarity.
    """

    def __init__(
        self,
        radius: int = 2,
        n_bits: int = 512,
        use_chirality: bool = True,
        drop_constant_bits: bool = True,
        pca_components: int | None = None,
    ) -> None:
        self.radius = radius
        self.n_bits = n_bits
        self.use_chirality = use_chirality
        self.drop_constant_bits = drop_constant_bits
        self.pca_components = pca_components

    def featurize(
        self, smiles_map: Mapping[str, str], prefix: str = ""
    ) -> FeatureBlock:
        names = tuple(smiles_map.keys())
        mols = [_parse_mol(n, s) for n, s in smiles_map.items()]

        if _HAS_FP_GENERATOR:
            gen = rdFingerprintGenerator.GetMorganGenerator(
                radius=self.radius,
                fpSize=self.n_bits,
                includeChirality=self.use_chirality,
            )
            rows = [gen.GetFingerprintAsNumPy(m).astype(np.float64) for m in mols]
        else:  # pragma: no cover
            rows = []
            for m in mols:
                bv = AllChem.GetMorganFingerprintAsBitVect(
                    m,
                    self.radius,
                    nBits=self.n_bits,
                    useChirality=self.use_chirality,
                )
                arr = np.zeros((self.n_bits,), dtype=np.float64)
                Chem.DataStructs.ConvertToNumpyArray(bv, arr)
                rows.append(arr)

        mat = np.vstack(rows)
        col_prefix = f"{prefix}_" if prefix else ""
        feat_names = [f"{col_prefix}mfp_{i}" for i in range(self.n_bits)]

        if self.drop_constant_bits:
            mat, feat_names = _drop_zero_variance(mat, feat_names)

        is_binary = True
        if self.pca_components is not None and mat.shape[0] > 2:
            n_comp = min(self.pca_components, mat.shape[0] - 1, mat.shape[1])
            if n_comp >= 1:
                pca = PCA(n_components=n_comp, random_state=42)
                mat = pca.fit_transform(mat)
                mat = MinMaxScaler().fit_transform(mat)
                feat_names = [f"{col_prefix}mfp_pc{i+1}" for i in range(n_comp)]
                is_binary = False

        return FeatureBlock(
            entity_names=names,
            feature_names=tuple(feat_names),
            values=mat,
            is_binary=is_binary,
        )


class MACCSFeaturizer(ChemicalFeaturizer):
    """166-key MACCS structural keys via RDKit."""

    def __init__(self, drop_constant_bits: bool = True) -> None:
        self.drop_constant_bits = drop_constant_bits

    def featurize(
        self, smiles_map: Mapping[str, str], prefix: str = ""
    ) -> FeatureBlock:
        names = tuple(smiles_map.keys())
        mols = [_parse_mol(n, s) for n, s in smiles_map.items()]
        rows = []
        for m in mols:
            bv = MACCSkeys.GenMACCSKeys(m)
            arr = np.array(bv.ToList(), dtype=np.float64)[1:]  # 166 keys (1..166)
            rows.append(arr)

        mat = np.vstack(rows)
        col_prefix = f"{prefix}_" if prefix else ""
        feat_names = [f"{col_prefix}maccs_{i+1}" for i in range(166)]
        if self.drop_constant_bits:
            mat, feat_names = _drop_zero_variance(mat, feat_names)

        return FeatureBlock(
            entity_names=names,
            feature_names=tuple(feat_names),
            values=mat,
            is_binary=True,
        )


class RDKitPhysChemFeaturizer(ChemicalFeaturizer):
    """Curated 2D physicochemical, electronic, and topological RDKit descriptors.

    Captures steric bulk proxies (MW, LabuteASA, HeavyAtomCount, RotatableBonds),
    polarity/solvation (MolLogP, TPSA, HBD, HBA, FractionCSP3), and electronic
    effects (Gasteiger partial charge extrema, aromaticity, heteroatom count).
    """

    def __init__(
        self,
        pca_components: int | None = None,
        drop_constant: bool = True,
    ) -> None:
        self.pca_components = pca_components
        self.drop_constant = drop_constant

    @staticmethod
    def _compute_single(mol: "Chem.Mol") -> dict[str, float]:
        mol_charge = Chem.Mol(mol)
        try:
            AllChem.ComputeGasteigerCharges(mol_charge)
            charges = [
                float(a.GetProp("_GasteigerCharge"))
                for a in mol_charge.GetAtoms()
                if a.HasProp("_GasteigerCharge")
            ]
            charges = [c for c in charges if np.isfinite(c)]
        except Exception:
            charges = []

        max_q = max(charges) if charges else 0.0
        min_q = min(charges) if charges else 0.0
        abs_max_q = max((abs(c) for c in charges), default=0.0)

        raw = {
            "mw": Descriptors.MolWt(mol),
            "logp": Descriptors.MolLogP(mol),
            "tpsa": rdMolDescriptors.CalcTPSA(mol),
            "hbd": float(rdMolDescriptors.CalcNumHBD(mol)),
            "hba": float(rdMolDescriptors.CalcNumHBA(mol)),
            "rot_bonds": float(rdMolDescriptors.CalcNumRotatableBonds(mol)),
            "rings": float(rdMolDescriptors.CalcNumRings(mol)),
            "arom_rings": float(rdMolDescriptors.CalcNumAromaticRings(mol)),
            "fsp3": rdMolDescriptors.CalcFractionCSP3(mol),
            "heavy_atoms": float(mol.GetNumHeavyAtoms()),
            "heteroatoms": float(rdMolDescriptors.CalcNumHeteroatoms(mol)),
            "labute_asa": rdMolDescriptors.CalcLabuteASA(mol),
            "hall_kier_alpha": Descriptors.HallKierAlpha(mol),
            "bertz_ct": Descriptors.BertzCT(mol),
            "q_max": max_q,
            "q_min": min_q,
            "q_abs_max": abs_max_q,
        }
        return {k: (float(v) if np.isfinite(v) else 0.0) for k, v in raw.items()}

    def featurize(
        self, smiles_map: Mapping[str, str], prefix: str = ""
    ) -> FeatureBlock:
        names = tuple(smiles_map.keys())
        mols = [_parse_mol(n, s) for n, s in smiles_map.items()]
        records = [self._compute_single(m) for m in mols]
        raw_cols = list(records[0].keys())
        mat = np.array([[r[c] for c in raw_cols] for r in records], dtype=np.float64)

        col_prefix = f"{prefix}_" if prefix else ""
        feat_names = [f"{col_prefix}desc_{c}" for c in raw_cols]

        if self.drop_constant:
            mat, feat_names = _drop_zero_variance(mat, feat_names)

        if self.pca_components is not None and mat.shape[0] > 2:
            n_comp = min(self.pca_components, mat.shape[0] - 1, mat.shape[1])
            if n_comp >= 1:
                std_mat = StandardScaler().fit_transform(mat)
                mat = PCA(n_components=n_comp, random_state=42).fit_transform(std_mat)
                feat_names = [f"{col_prefix}desc_pc{i+1}" for i in range(n_comp)]

        if mat.shape[0] > 1:
            mat = MinMaxScaler().fit_transform(mat)

        return FeatureBlock(
            entity_names=names,
            feature_names=tuple(feat_names),
            values=mat,
            is_binary=False,
        )


class HybridRDKitFeaturizer(ChemicalFeaturizer):
    """Default reaction featurizer combining Morgan fingerprints + physicochemical descriptors.

    Preserves binary fingerprint columns alongside normalized continuous descriptors
    so mixed Tanimoto + Matérn GP kernels can leverage both substructure similarity
    and steric/electronic trends.
    """

    def __init__(
        self,
        fp_radius: int = 2,
        fp_bits: int = 256,
        desc_pca_components: int | None = 6,
    ) -> None:
        self.fp = MorganFingerprintFeaturizer(
            radius=fp_radius, n_bits=fp_bits, drop_constant_bits=True
        )
        self.desc = RDKitPhysChemFeaturizer(
            pca_components=desc_pca_components, drop_constant=True
        )

    def featurize(
        self, smiles_map: Mapping[str, str], prefix: str = ""
    ) -> FeatureBlock:
        fp_block = self.fp.featurize(smiles_map, prefix=prefix)
        desc_block = self.desc.featurize(smiles_map, prefix=prefix)
        mask = fp_block.column_binary_mask + desc_block.column_binary_mask
        return FeatureBlock(
            entity_names=fp_block.entity_names,
            feature_names=fp_block.feature_names + desc_block.feature_names,
            values=np.hstack([fp_block.values, desc_block.values]),
            is_binary=all(mask),
            binary_mask=mask,
        )
