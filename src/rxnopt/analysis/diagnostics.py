"""Diagnostics, Pareto analysis, hypervolume tracking, and parameter importance."""

from __future__ import annotations

from typing import Sequence

import numpy as np
import pandas as pd
import torch
from botorch.utils.multi_objective.hypervolume import Hypervolume
from botorch.utils.multi_objective.pareto import is_non_dominated
from sklearn.ensemble import RandomForestRegressor

from rxnopt.acquisition.batch_bo import compute_maximization_ref_point
from rxnopt.objectives import ObjectiveSpec
from rxnopt.space.reaction_space import ReactionSpace


def extract_pareto_front(
    observed_df: pd.DataFrame, objectives: Sequence[ObjectiveSpec]
) -> pd.DataFrame:
    """Return non-dominated Pareto-optimal reactions across all objectives."""
    if observed_df.empty:
        return observed_df.copy()

    obj_cols = [o.name for o in objectives]
    raw_Y = observed_df[obj_cols].to_numpy(dtype=np.float64)
    signs = np.array([o.sign for o in objectives], dtype=np.float64)
    y_max = torch.tensor(raw_Y * signs[None, :], dtype=torch.double)
    mask = is_non_dominated(y_max).cpu().numpy()
    return observed_df.loc[mask].reset_index(drop=True)


def compute_round_metrics(
    observed_df: pd.DataFrame, objectives: Sequence[ObjectiveSpec]
) -> pd.DataFrame:
    """Summarize cumulative optimization progress round-by-round."""
    if observed_df.empty:
        return pd.DataFrame()

    df = observed_df.copy()
    if "round" not in df.columns:
        df["round"] = 1

    obj_cols = [o.name for o in objectives]
    signs = np.array([o.sign for o in objectives], dtype=np.float64)
    all_y_max = torch.tensor(
        df[obj_cols].to_numpy(dtype=np.float64) * signs[None, :], dtype=torch.double
    )

    hv_calc: Hypervolume | None = None
    if len(objectives) > 1:
        ref_pt = compute_maximization_ref_point(objectives, all_y_max)
        hv_calc = Hypervolume(ref_point=torch.tensor(ref_pt, dtype=torch.double))

    rows: list[dict[str, object]] = []
    rounds = sorted(df["round"].unique())
    for r in rounds:
        cum_df = df[df["round"] <= r]
        round_df = df[df["round"] == r]
        rec: dict[str, object] = {
            "round": int(r),
            "round_experiments": len(round_df),
            "cumulative_experiments": len(cum_df),
        }
        for obj in objectives:
            if obj.direction == "maximize":
                rec[f"round_best_{obj.name}"] = float(round_df[obj.name].max())
                rec[f"cumulative_best_{obj.name}"] = float(cum_df[obj.name].max())
            else:
                rec[f"round_best_{obj.name}"] = float(round_df[obj.name].min())
                rec[f"cumulative_best_{obj.name}"] = float(cum_df[obj.name].min())

        if hv_calc is not None:
            cum_y = torch.tensor(
                cum_df[obj_cols].to_numpy(dtype=np.float64) * signs[None, :],
                dtype=torch.double,
            )
            pareto_y = cum_y[is_non_dominated(cum_y)]
            rec["hypervolume"] = float(hv_calc.compute(pareto_y))
            rec["pareto_size"] = int(len(pareto_y))

        rows.append(rec)

    return pd.DataFrame(rows)


def estimate_parameter_importance(
    space: ReactionSpace,
    observed_df: pd.DataFrame,
    objective: ObjectiveSpec,
    seed: int = 42,
) -> pd.DataFrame:
    """Estimate relative reaction parameter sensitivity from observed HTE data.

    Aggregates Random Forest impurity importances across all chemical descriptors/bits
    belonging to each reaction parameter (e.g., ``ligand`` vs ``base`` vs ``solvent``
    vs ``temperature_c``).
    """
    if len(observed_df) < 4:
        raise ValueError("Need at least 4 observations to estimate parameter importance.")

    X = space.encode(observed_df)
    y = observed_df[objective.name].to_numpy(dtype=np.float64)

    rf = RandomForestRegressor(n_estimators=150, random_state=seed)
    rf.fit(X, y)
    feat_imp = rf.feature_importances_

    slices = space.parameter_feature_slices
    records = []
    for p_name, sl in slices.items():
        records.append(
            {
                "parameter": p_name,
                "importance": float(np.sum(feat_imp[sl])),
                "num_encoded_features": int(sl.stop - sl.start),
            }
        )
    imp_df = pd.DataFrame(records).sort_values("importance", ascending=False)
    total = imp_df["importance"].sum()
    if total > 0:
        imp_df["importance"] = imp_df["importance"] / total
    return imp_df.reset_index(drop=True)
