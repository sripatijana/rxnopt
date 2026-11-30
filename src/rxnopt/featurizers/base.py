"""Base interfaces and general-purpose featurizers for chemical components."""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
from typing import Mapping, Sequence

import numpy as np
import pandas as pd


@dataclass(frozen=True)
class FeatureBlock:
    """Encoded feature matrix for a set of discrete chemical entities.

    Attributes
    ----------
    entity_names:
        Ordered names/identifiers of the reagents (e.g., ``["BrettPhos", "XPhos"]``).
    feature_names:
        Column labels for each descriptor/bit.
    values:
        2D float64 array of shape ``(n_entities, n_features)``.
    is_binary:
        True if all columns represent binary fingerprint bits in ``{0, 1}``
        (enables Tanimoto similarity kernels in the GP surrogate).
    """

    entity_names: tuple[str, ...]
    feature_names: tuple[str, ...]
    values: np.ndarray
    is_binary: bool = False
    binary_mask: tuple[bool, ...] | None = None

    def __post_init__(self) -> None:
        if self.values.ndim != 2:
            raise ValueError(f"values must be 2D, got shape {self.values.shape}")
        if self.values.shape[0] != len(self.entity_names):
            raise ValueError(
                f"Row count {self.values.shape[0]} != {len(self.entity_names)} entities"
            )
        if self.values.shape[1] != len(self.feature_names):
            raise ValueError(
                f"Col count {self.values.shape[1]} != {len(self.feature_names)} features"
            )

    @property
    def column_binary_mask(self) -> tuple[bool, ...]:
        if self.binary_mask is not None:
            return self.binary_mask
        return (self.is_binary,) * len(self.feature_names)

    def to_dataframe(self) -> pd.DataFrame:
        return pd.DataFrame(
            self.values, index=list(self.entity_names), columns=list(self.feature_names)
        )


class ChemicalFeaturizer(ABC):
    """Abstract base class for converting SMILES mappings into numerical features."""

    @abstractmethod
    def featurize(
        self, smiles_map: Mapping[str, str], prefix: str = ""
    ) -> FeatureBlock:
        """Featurize a mapping of ``{reagent_name: smiles}`` into a ``FeatureBlock``."""


class OneHotFeaturizer(ChemicalFeaturizer):
    """Structure-agnostic one-hot categorical encoding baseline."""

    def featurize(
        self, smiles_map: Mapping[str, str], prefix: str = ""
    ) -> FeatureBlock:
        names = tuple(smiles_map.keys())
        n = len(names)
        eye = np.eye(n, dtype=np.float64)
        col_prefix = f"{prefix}_" if prefix else "cat_"
        feat_names = tuple(f"{col_prefix}oh_{name}" for name in names)
        return FeatureBlock(
            entity_names=names,
            feature_names=feat_names,
            values=eye,
            is_binary=True,
        )


class CustomDescriptorFeaturizer(ChemicalFeaturizer):
    """Featurizer backed by precomputed descriptors (e.g., DFT, Sterimol, %Vbur).

    Parameters
    ----------
    descriptors:
        Either a ``pd.DataFrame`` indexed by reagent name or a nested mapping
        ``{reagent_name: {descriptor_name: value}}``.
    standardize:
        Whether to min-max scale descriptors to ``[0, 1]`` across the reagent pool.
    """

    def __init__(
        self,
        descriptors: pd.DataFrame | Mapping[str, Mapping[str, float]],
        standardize: bool = True,
    ) -> None:
        if isinstance(descriptors, pd.DataFrame):
            self._df = descriptors.copy().astype(np.float64)
        else:
            self._df = pd.DataFrame.from_dict(descriptors, orient="index").astype(
                np.float64
            )
        if self._df.isna().any().any():
            raise ValueError("Custom descriptor table contains NaN values.")
        self.standardize = standardize

    def featurize(
        self, smiles_map: Mapping[str, str], prefix: str = ""
    ) -> FeatureBlock:
        names = tuple(smiles_map.keys())
        missing = [n for n in names if n not in self._df.index]
        if missing:
            raise KeyError(
                f"Reagents missing from custom descriptor table: {missing}"
            )
        sub = self._df.loc[list(names)].to_numpy(dtype=np.float64, copy=True)
        if self.standardize and sub.shape[0] > 1:
            mins = sub.min(axis=0)
            spans = sub.max(axis=0) - mins
            spans[spans < 1e-12] = 1.0
            sub = (sub - mins) / spans

        col_prefix = f"{prefix}_" if prefix else ""
        feat_names = tuple(f"{col_prefix}{c}" for c in self._df.columns)
        return FeatureBlock(
            entity_names=names,
            feature_names=feat_names,
            values=sub,
            is_binary=False,
        )


class CompositeFeaturizer(ChemicalFeaturizer):
    """Concatenates multiple ``ChemicalFeaturizer`` outputs side-by-side."""

    def __init__(self, featurizers: Sequence[ChemicalFeaturizer]) -> None:
        if not featurizers:
            raise ValueError("CompositeFeaturizer requires at least one featurizer.")
        self.featurizers = list(featurizers)

    def featurize(
        self, smiles_map: Mapping[str, str], prefix: str = ""
    ) -> FeatureBlock:
        blocks = [f.featurize(smiles_map, prefix=prefix) for f in self.featurizers]
        entity_names = blocks[0].entity_names
        feature_names: list[str] = []
        binary_flags: list[bool] = []
        arrays: list[np.ndarray] = []
        for b in blocks:
            feature_names.extend(b.feature_names)
            binary_flags.extend(b.column_binary_mask)
            arrays.append(b.values)
        all_binary = all(binary_flags)
        return FeatureBlock(
            entity_names=entity_names,
            feature_names=tuple(feature_names),
            values=np.hstack(arrays),
            is_binary=all_binary,
            binary_mask=tuple(binary_flags),
        )
