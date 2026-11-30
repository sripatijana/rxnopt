"""Reaction search space combining chemical and process parameters."""

from __future__ import annotations

import itertools
from typing import Iterable, Mapping, Sequence

import numpy as np
import pandas as pd

from rxnopt.space.constraints import PlateUniformParameterConstraint, ReactionConstraint
from rxnopt.space.parameters import ParameterType


class ReactionSpace:
    """Represents the full chemical & process space of an organic reaction campaign.

    Handles:
    - Enumerating or subsampling feasible reaction candidates while respecting
      chemical compatibility constraints.
    - Encoding reaction condition DataFrames into ``[0, 1]`` / binary feature matrices
      for Gaussian Process surrogates.
    - Tracking binary vs. continuous feature indices for mixed Tanimoto/Matérn kernels.
    """

    def __init__(
        self,
        parameters: Sequence[ParameterType],
        constraints: Sequence[ReactionConstraint] | None = None,
        plate_constraints: Sequence[PlateUniformParameterConstraint] | None = None,
        max_pool_size: int = 25_000,
        seed: int = 42,
    ) -> None:
        if not parameters:
            raise ValueError("ReactionSpace requires at least one parameter.")
        names = [p.name for p in parameters]
        if len(set(names)) != len(names):
            raise ValueError(f"Duplicate parameter names in ReactionSpace: {names}")

        self.parameters: tuple[ParameterType, ...] = tuple(parameters)
        self._param_map: dict[str, ParameterType] = {p.name: p for p in parameters}
        self.constraints: tuple[ReactionConstraint, ...] = tuple(constraints or ())
        self.plate_constraints: tuple[PlateUniformParameterConstraint, ...] = tuple(
            plate_constraints or ()
        )
        self.max_pool_size = max_pool_size
        self.seed = seed

        feat_names: list[str] = []
        bin_mask: list[bool] = []
        self._param_slices: dict[str, slice] = {}
        cursor = 0
        for p in self.parameters:
            p_feats = p.feature_names
            feat_names.extend(p_feats)
            bin_mask.extend(p.binary_mask)
            self._param_slices[p.name] = slice(cursor, cursor + len(p_feats))
            cursor += len(p_feats)

        self.feature_names: tuple[str, ...] = tuple(feat_names)
        self.binary_mask: tuple[bool, ...] = tuple(bin_mask)
        self._candidate_df: pd.DataFrame | None = None
        self._candidate_features: np.ndarray | None = None

    @property
    def parameter_names(self) -> tuple[str, ...]:
        return tuple(p.name for p in self.parameters)

    @property
    def num_features(self) -> int:
        return len(self.feature_names)

    @property
    def binary_indices(self) -> list[int]:
        return [i for i, b in enumerate(self.binary_mask) if b]

    @property
    def continuous_indices(self) -> list[int]:
        return [i for i, b in enumerate(self.binary_mask) if not b]

    @property
    def parameter_feature_slices(self) -> dict[str, slice]:
        return dict(self._param_slices)

    @property
    def combinatorial_size(self) -> int:
        total = 1
        for p in self.parameters:
            total *= len(p.choices)
        return total

    def get_parameter(self, name: str) -> ParameterType:
        return self._param_map[name]

    def encode(self, conditions: pd.DataFrame | Sequence[Mapping[str, object]]) -> np.ndarray:
        """Encode experimental conditions into a 2D float64 feature array ``(N, D)``."""
        if isinstance(conditions, pd.DataFrame):
            records = conditions[list(self.parameter_names)].to_dict(orient="records")
        else:
            records = list(conditions)

        if not records:
            return np.empty((0, self.num_features), dtype=np.float64)

        rows: list[np.ndarray] = []
        for rec in records:
            parts = [p.encode_value(rec[p.name]) for p in self.parameters]  # type: ignore[arg-type]
            rows.append(np.concatenate(parts))
        return np.vstack(rows)

    def candidate_pool(self) -> tuple[pd.DataFrame, np.ndarray]:
        """Return ``(candidates_df, encoded_features)`` for the feasible search space.

        Enumerates the full Cartesian product when ``combinatorial_size <= max_pool_size``,
        or draws a stratified random pool when the combinatorial space is huge.
        """
        if self._candidate_df is not None and self._candidate_features is not None:
            return self._candidate_df, self._candidate_features

        choice_lists = [p.choices for p in self.parameters]
        col_names = list(self.parameter_names)

        if self.combinatorial_size <= self.max_pool_size:
            combos = list(itertools.product(*choice_lists))
            df = pd.DataFrame(combos, columns=col_names)
        else:
            rng = np.random.default_rng(self.seed)
            sampled_cols = {
                p.name: rng.choice(p.choices, size=self.max_pool_size, replace=True)
                for p in self.parameters
            }
            df = pd.DataFrame(sampled_cols, columns=col_names).drop_duplicates().reset_index(
                drop=True
            )

        for constraint in self.constraints:
            df = constraint.filter_dataframe(df)

        if df.empty:
            raise ValueError(
                "All candidates in ReactionSpace were eliminated by constraints."
            )

        feats = self.encode(df)
        self._candidate_df = df
        self._candidate_features = feats
        return df, feats

    def candidate_key_series(self, df: pd.DataFrame) -> pd.Series:
        """Create canonical string keys for deduplicating already-run experiments."""
        if df.empty:
            return pd.Series(dtype=str)
        parts: list[pd.Series] = []
        for p in self.parameters:
            col = df[p.name]
            if pd.api.types.is_float_dtype(col):
                parts.append(col.map(lambda x: f"{float(x):.4f}"))
            else:
                parts.append(col.astype(str))
        out = parts[0]
        for s in parts[1:]:
            out = out + "|" + s
        return out

    def filter_untested(
        self, candidates_df: pd.DataFrame, observed_df: pd.DataFrame | None
    ) -> pd.Series:
        """Return boolean mask of candidates not yet present in ``observed_df``."""
        if observed_df is None or observed_df.empty:
            return pd.Series(True, index=candidates_df.index)
        obs_keys = set(self.candidate_key_series(observed_df))
        cand_keys = self.candidate_key_series(candidates_df)
        return ~cand_keys.isin(obs_keys)

    def summary(self) -> dict[str, object]:
        df, _ = self.candidate_pool()
        return {
            "parameters": {p.name: len(p.choices) for p in self.parameters},
            "combinatorial_size": self.combinatorial_size,
            "feasible_pool_size": len(df),
            "num_features": self.num_features,
            "num_binary_features": len(self.binary_indices),
            "num_continuous_features": len(self.continuous_indices),
        }
