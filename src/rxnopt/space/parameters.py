"""Reaction parameter definitions for discrete chemicals, continuous, and discrete settings."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Mapping, Sequence

import numpy as np

from rxnopt.featurizers.base import ChemicalFeaturizer, FeatureBlock, OneHotFeaturizer
from rxnopt.featurizers.rdkit_featurizer import HybridRDKitFeaturizer


@dataclass
class ChemicalParameter:
    """A discrete chemical reaction component (e.g., ligand, catalyst, base, solvent).

    Parameters
    ----------
    name:
        Parameter identifier (e.g., ``"ligand"``, ``"base"``, ``"solvent"``).
    smiles_map:
        Mapping of human-readable reagent names to SMILES strings.
    featurizer:
        ``ChemicalFeaturizer`` instance. Defaults to ``HybridRDKitFeaturizer()``
        combining Morgan fingerprints and physicochemical descriptors.
    role:
        Optional semantic role (``"catalyst"``, ``"ligand"``, ``"base"``, ``"solvent"``,
        ``"additive"``, ``"substrate"``) used by HTE plate stock calculators.
    """

    name: str
    smiles_map: Mapping[str, str]
    featurizer: ChemicalFeaturizer = field(default_factory=HybridRDKitFeaturizer)
    role: str = "reagent"

    def __post_init__(self) -> None:
        if len(self.smiles_map) < 1:
            raise ValueError(f"ChemicalParameter {self.name!r} requires >=1 reagent.")
        self._feature_block: FeatureBlock = self.featurizer.featurize(
            self.smiles_map, prefix=self.name
        )
        self._lookup: dict[str, np.ndarray] = {
            ent: self._feature_block.values[i]
            for i, ent in enumerate(self._feature_block.entity_names)
        }

    @property
    def choices(self) -> tuple[str, ...]:
        return self._feature_block.entity_names

    @property
    def feature_block(self) -> FeatureBlock:
        return self._feature_block

    @property
    def feature_names(self) -> tuple[str, ...]:
        return self._feature_block.feature_names

    @property
    def binary_mask(self) -> tuple[bool, ...]:
        return self._feature_block.column_binary_mask

    def encode_value(self, value: str) -> np.ndarray:
        if value not in self._lookup:
            raise KeyError(
                f"Unknown choice {value!r} for {self.name!r}. Valid: {self.choices}"
            )
        return self._lookup[value]


@dataclass
class CategoricalParameter:
    """Non-SMILES categorical parameter (e.g., light wavelength LED, stir mode)."""

    name: str
    choices: tuple[str, ...]

    def __init__(self, name: str, choices: Sequence[str]) -> None:
        if len(choices) < 1:
            raise ValueError(f"CategoricalParameter {name!r} requires >=1 choice.")
        self.name = name
        self.choices = tuple(str(c) for c in choices)
        dummy_map = {c: "" for c in self.choices}
        self._block = OneHotFeaturizer().featurize(dummy_map, prefix=self.name)
        self._lookup = {
            c: self._block.values[i] for i, c in enumerate(self.choices)
        }

    @property
    def feature_names(self) -> tuple[str, ...]:
        return self._block.feature_names

    @property
    def binary_mask(self) -> tuple[bool, ...]:
        return self._block.column_binary_mask

    def encode_value(self, value: str) -> np.ndarray:
        key = str(value)
        if key not in self._lookup:
            raise KeyError(
                f"Unknown choice {value!r} for {self.name!r}. Valid: {self.choices}"
            )
        return self._lookup[key]


@dataclass
class ContinuousParameter:
    """Continuous numerical reaction condition (e.g., temperature, concentration, equiv).

    Parameters
    ----------
    name:
        Parameter identifier (e.g., ``"temperature_c"``, ``"catalyst_mol_pct"``).
    bounds:
        ``(low, high)`` numerical bounds.
    grid_points:
        Number of discretized grid levels used when enumerating HTE candidate pools
        (e.g., liquid handlers dispense discrete volumes or heating blocks use discrete
        setpoints).
    unit:
        Optional display unit (e.g., ``"°C"``, ``"mol%"``, ``"M"``, ``"equiv"``).
    """

    name: str
    bounds: tuple[float, float]
    grid_points: int = 5
    unit: str = ""

    def __post_init__(self) -> None:
        low, high = float(self.bounds[0]), float(self.bounds[1])
        if low >= high:
            raise ValueError(
                f"ContinuousParameter {self.name!r} bounds {self.bounds} must satisfy low < high."
            )
        if self.grid_points < 2:
            raise ValueError("grid_points must be >= 2")
        self.bounds = (low, high)

    @property
    def choices(self) -> tuple[float, ...]:
        return tuple(
            float(np.round(v, 6))
            for v in np.linspace(self.bounds[0], self.bounds[1], self.grid_points)
        )

    @property
    def feature_names(self) -> tuple[str, ...]:
        return (self.name,)

    @property
    def binary_mask(self) -> tuple[bool, ...]:
        return (False,)

    def encode_value(self, value: float) -> np.ndarray:
        low, high = self.bounds
        val = float(value)
        norm = (val - low) / (high - low)
        return np.array([norm], dtype=np.float64)


@dataclass
class DiscreteNumericalParameter:
    """Explicitly discretized numerical variable (e.g., temperature = [60, 80, 100, 120] °C)."""

    name: str
    values: tuple[float, ...]
    unit: str = ""

    def __init__(self, name: str, values: Sequence[float], unit: str = "") -> None:
        if len(values) < 1:
            raise ValueError(f"DiscreteNumericalParameter {name!r} requires >=1 value.")
        sorted_vals = tuple(sorted(float(v) for v in set(values)))
        self.name = name
        self.values = sorted_vals
        self.unit = unit
        self._min = min(self.values)
        self._span = max(max(self.values) - self._min, 1e-12)

    @property
    def choices(self) -> tuple[float, ...]:
        return self.values

    @property
    def feature_names(self) -> tuple[str, ...]:
        return (self.name,)

    @property
    def binary_mask(self) -> tuple[bool, ...]:
        return (False,)

    def encode_value(self, value: float) -> np.ndarray:
        norm = (float(value) - self._min) / self._span
        return np.array([norm], dtype=np.float64)


ParameterType = (
    ChemicalParameter
    | CategoricalParameter
    | ContinuousParameter
    | DiscreteNumericalParameter
)
