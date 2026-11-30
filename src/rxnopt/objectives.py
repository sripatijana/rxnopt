"""Objective specifications and optimization configuration."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal


@dataclass(frozen=True)
class ObjectiveSpec:
    """Defines a single reaction optimization target (e.g., yield, ee, TON, E-factor).

    Parameters
    ----------
    name:
        Column name used in experimental tables and plate I/O (e.g., ``"yield"``).
    direction:
        ``"maximize"`` (e.g., yield, selectivity, ee, TON) or ``"minimize"``
        (e.g., side-product %, cost, E-factor, PMI).
    bounds:
        Optional physical bounds ``(low, high)`` such as ``(0.0, 100.0)`` for % yield.
    reference_point:
        Reference value in raw objective units used when computing Pareto hypervolume
        in multi-objective optimization. If omitted, inferred automatically from data
        or ``bounds``.
    target_threshold:
        Optional stopping criterion value. When achieved (or all thresholds met in
        multi-objective mode), the campaign reports convergence.
    weight:
        Optional relative weight for scalarized rankings/diagnostics.
    """

    name: str
    direction: Literal["maximize", "minimize"] = "maximize"
    bounds: tuple[float, float] | None = None
    reference_point: float | None = None
    target_threshold: float | None = None
    weight: float = 1.0

    def __post_init__(self) -> None:
        if self.direction not in ("maximize", "minimize"):
            raise ValueError(
                f"direction must be 'maximize' or 'minimize', got {self.direction!r}"
            )
        if self.bounds is not None and self.bounds[0] >= self.bounds[1]:
            raise ValueError(f"Invalid bounds {self.bounds}: low must be < high")
        if self.weight <= 0:
            raise ValueError("weight must be positive")

    @property
    def sign(self) -> float:
        """Multiplier (+1 for maximize, -1 for minimize) to convert to maximization."""
        return 1.0 if self.direction == "maximize" else -1.0

    def is_satisfied(self, value: float) -> bool:
        """Check whether an observed value meets ``target_threshold`` (if set)."""
        if self.target_threshold is None:
            return False
        if self.direction == "maximize":
            return value >= self.target_threshold
        return value <= self.target_threshold


@dataclass
class OptimizationConfig:
    """Hyperparameters controlling surrogate modeling and batch BO acquisition."""

    kernel_type: Literal["mixed_tanimoto_matern", "matern", "tanimoto"] = (
        "mixed_tanimoto_matern"
    )
    acquisition_type: Literal["auto", "qlognei", "qlognehvi", "ucb", "greedy"] = "auto"
    num_mc_samples: int = 128
    ucb_beta: float = 2.0
    min_observations_for_bo: int = 4
    seed: int = 42
    extra_options: dict[str, object] = field(default_factory=dict)
