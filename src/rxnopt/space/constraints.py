"""Chemical and HTE hardware constraints for filtering reaction candidates and plates."""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
from typing import Callable, Mapping

import pandas as pd


class ReactionConstraint(ABC):
    """Base constraint filtering infeasible individual reaction conditions."""

    @abstractmethod
    def is_satisfied(self, candidate: Mapping[str, object]) -> bool:
        """Return True if ``candidate`` represents a valid experiment."""

    def filter_dataframe(self, df: pd.DataFrame) -> pd.DataFrame:
        mask = [self.is_satisfied(row) for row in df.to_dict(orient="records")]
        return df.loc[mask].reset_index(drop=True)


@dataclass(frozen=True)
class ExclusionConstraint(ReactionConstraint):
    """Forbids incompatible combinations (e.g., strong base NaOtBu in DMSO/MeCN above 100 °C).

    Parameters
    ----------
    conditions:
        Mapping of ``{param_name: forbidden_value_or_set_or_predicate}``. When *all*
        entries match simultaneously, the candidate is rejected.
    reason:
        Optional human-readable chemical safety/compatibility note.
    """

    conditions: Mapping[str, object]
    reason: str = ""

    def is_satisfied(self, candidate: Mapping[str, object]) -> bool:
        for param, rule in self.conditions.items():
            if param not in candidate:
                return True
            val = candidate[param]
            if callable(rule):
                if not rule(val):
                    return True
            elif isinstance(rule, (set, frozenset, list, tuple)):
                if val not in rule:
                    return True
            else:
                if val != rule:
                    return True
        # Every forbidden condition matched -> reject candidate
        return False


@dataclass(frozen=True)
class CustomPredicateConstraint(ReactionConstraint):
    """Arbitrary Python predicate ``fn(candidate_dict) -> bool``."""

    predicate: Callable[[Mapping[str, object]], bool]
    description: str = ""

    def is_satisfied(self, candidate: Mapping[str, object]) -> bool:
        return bool(self.predicate(candidate))


@dataclass(frozen=True)
class PlateUniformParameterConstraint:
    """HTE hardware constraint requiring an entire plate (or sub-block) to share one value.

    Common in parallel synthesis blocks where all 24 or 96 wells on an aluminum heating
    block must run at a single ``temperature_c`` or ``reaction_time_h`` per plate.
    """

    parameter_name: str
