"""Parallel batch Bayesian Optimization acquisition over HTE reaction spaces."""

from __future__ import annotations

from typing import Sequence

import gpytorch
import numpy as np
import pandas as pd
import torch
from botorch.acquisition.analytic import UpperConfidenceBound
from botorch.acquisition.logei import qLogNoisyExpectedImprovement
from botorch.acquisition.monte_carlo import qUpperConfidenceBound
from botorch.acquisition.multi_objective.logei import (
    qLogNoisyExpectedHypervolumeImprovement,
)
from botorch.optim.optimize import optimize_acqf_discrete
from botorch.sampling.normal import SobolQMCNormalSampler
from scipy.spatial.distance import cdist

from rxnopt.objectives import ObjectiveSpec, OptimizationConfig
from rxnopt.space.reaction_space import ReactionSpace
from rxnopt.surrogates.gp_models import ReactionGPSurrogate


def compute_maximization_ref_point(
    objectives: Sequence[ObjectiveSpec], train_Y_max: torch.Tensor
) -> list[float]:
    """Compute reference point in sign-aligned maximization units for qLogNEHVI."""
    ref: list[float] = []
    y_np = train_Y_max.detach().cpu().numpy()
    for idx, obj in enumerate(objectives):
        if obj.reference_point is not None:
            ref.append(float(obj.reference_point * obj.sign))
        elif obj.bounds is not None:
            worst = obj.bounds[0] if obj.direction == "maximize" else obj.bounds[1]
            ref.append(float(worst * obj.sign))
        else:
            col = y_np[:, idx]
            span = max(float(col.max() - col.min()), 1.0)
            ref.append(float(col.min() - 0.1 * span))
    return ref


def propose_hte_batch(
    space: ReactionSpace,
    surrogate: ReactionGPSurrogate,
    observed_df: pd.DataFrame,
    batch_size: int,
    config: OptimizationConfig | None = None,
) -> pd.DataFrame:
    """Select the next HTE batch of ``batch_size`` reactions using parallel BoTorch BO.

    Supports:
    - Single-objective: ``qLogNoisyExpectedImprovement`` (``qlognei``), ``qUCB`` (``ucb``),
      or pure exploitation (``greedy``).
    - Multi-objective: ``qLogNoisyExpectedHypervolumeImprovement`` (``qlognehvi``).
    - Plate-uniform hardware constraints (evaluates each valid plate slice and picks the
      slice achieving the highest total batch acquisition value).

    Returns a ``pd.DataFrame`` of suggested reactions augmented with GP posterior
    predictions (``pred_<obj>_mean``, ``pred_<obj>_std``) and ``acquisition_value``.
    """
    cfg = config or surrogate.config
    if surrogate.model is None or surrogate.train_X is None or surrogate.train_Y_max is None:
        raise RuntimeError("Surrogate must be fitted before proposing an HTE batch.")

    pool_df, pool_feats = space.candidate_pool()
    untested_mask = space.filter_untested(pool_df, observed_df).to_numpy()
    avail_df = pool_df.loc[untested_mask].reset_index(drop=True)
    avail_feats = pool_feats[untested_mask]

    if avail_df.empty:
        raise ValueError("All feasible reactions in ReactionSpace have already been tested.")

    if not space.plate_constraints:
        selected_df, acq_vals = _optimize_slice(
            avail_df=avail_df,
            avail_feats=avail_feats,
            surrogate=surrogate,
            batch_size=batch_size,
            cfg=cfg,
        )
    else:
        # Evaluate candidate batches conditioned on each plate-uniform parameter slice
        group_cols = [pc.parameter_name for pc in space.plate_constraints]
        best_score = -float("inf")
        best_df: pd.DataFrame | None = None
        best_acq: np.ndarray | None = None

        for _, sub_idx in avail_df.groupby(group_cols).groups.items():
            idx_arr = np.asarray(list(sub_idx), dtype=int)
            sub_df = avail_df.iloc[idx_arr].reset_index(drop=True)
            sub_feats = avail_feats[idx_arr]
            cand_df, cand_acq = _optimize_slice(
                avail_df=sub_df,
                avail_feats=sub_feats,
                surrogate=surrogate,
                batch_size=min(batch_size, len(sub_df)),
                cfg=cfg,
            )
            # Prefer slices that can fill the requested batch_size, ranked by total acq
            completeness_bonus = 1e6 if len(cand_df) == batch_size else 0.0
            score = completeness_bonus + float(np.sum(cand_acq))
            if score > best_score:
                best_score = score
                best_df = cand_df
                best_acq = cand_acq

        assert best_df is not None and best_acq is not None
        selected_df, acq_vals = best_df, best_acq

    # Attach posterior predictions for chemist interpretability
    sel_feats = space.encode(selected_df)
    pred_mean, pred_std = surrogate.predict(sel_feats)
    out_df = selected_df.copy()
    for m_idx, obj in enumerate(surrogate.objectives):
        out_df[f"pred_{obj.name}_mean"] = np.round(pred_mean[:, m_idx], 4)
        out_df[f"pred_{obj.name}_std"] = np.round(pred_std[:, m_idx], 4)
    out_df["acquisition_score"] = np.round(acq_vals, 6)
    return out_df


def _build_acquisition_function(
    surrogate: ReactionGPSurrogate, cfg: OptimizationConfig
) -> object:
    assert surrogate.model is not None
    assert surrogate.train_X is not None
    assert surrogate.train_Y_max is not None

    torch.manual_seed(cfg.seed)
    sampler = SobolQMCNormalSampler(sample_shape=torch.Size([cfg.num_mc_samples]))

    acq_mode = cfg.acquisition_type
    if acq_mode == "auto":
        acq_mode = "qlognehvi" if surrogate.is_multi_objective else "qlognei"

    if surrogate.is_multi_objective:
        if acq_mode not in ("qlognehvi", "greedy"):
            acq_mode = "qlognehvi"
        if acq_mode == "qlognehvi":
            ref_pt = compute_maximization_ref_point(
                surrogate.objectives, surrogate.train_Y_max
            )
            return qLogNoisyExpectedHypervolumeImprovement(
                model=surrogate.model,
                ref_point=ref_pt,
                X_baseline=surrogate.train_X,
                sampler=sampler,
                prune_baseline=True,
            )
        return None  # greedy handled directly via scalarized posterior mean

    # Single-objective modes
    if acq_mode == "qlognei":
        return qLogNoisyExpectedImprovement(
            model=surrogate.model,
            X_baseline=surrogate.train_X,
            sampler=sampler,
            prune_baseline=True,
        )
    if acq_mode == "ucb":
        return qUpperConfidenceBound(
            model=surrogate.model,
            beta=cfg.ucb_beta,
            sampler=sampler,
        )
    if acq_mode == "greedy":
        return UpperConfidenceBound(model=surrogate.model, beta=0.0)

    raise ValueError(f"Unsupported acquisition_type: {cfg.acquisition_type!r}")


def _optimize_slice(
    avail_df: pd.DataFrame,
    avail_feats: np.ndarray,
    surrogate: ReactionGPSurrogate,
    batch_size: int,
    cfg: OptimizationConfig,
) -> tuple[pd.DataFrame, np.ndarray]:
    q = min(batch_size, len(avail_df))
    if q == len(avail_df):
        return avail_df.copy(), np.zeros(q, dtype=np.float64)

    # Deduplicate identical feature rows before passing choices to optimize_acqf_discrete
    unique_feats, unique_inv = np.unique(avail_feats, axis=0, return_inverse=True)
    choices_tensor = torch.tensor(unique_feats, dtype=torch.double)

    acq_fn = _build_acquisition_function(surrogate, cfg)
    if acq_fn is None:
        # Multi-objective greedy scalarization fallback
        mean_raw, _ = surrogate.predict(avail_feats)
        weights = np.array([o.weight * o.sign for o in surrogate.objectives])
        scores = mean_raw @ weights
        top_idx = np.argsort(-scores)[:q]
        return avail_df.iloc[top_idx].reset_index(drop=True), scores[top_idx]

    q_unique = min(q, len(unique_feats))
    with gpytorch.settings.cholesky_jitter(1e-5):
        cand_X, acq_vals = optimize_acqf_discrete(
            acq_function=acq_fn,  # type: ignore[arg-type]
            q=q_unique,
            choices=choices_tensor,
            max_batch_size=1024,
            unique=True,
        )

    cand_np = cand_X.detach().cpu().numpy()
    acq_np = acq_vals.detach().cpu().numpy()
    if np.ndim(acq_np) == 0:
        acq_np = np.repeat(float(acq_np), q_unique)
    elif len(acq_np) < q_unique:
        acq_np = np.pad(acq_np, (0, q_unique - len(acq_np)), mode="edge")

    # Map selected feature vectors back to distinct rows in avail_df
    dists = cdist(cand_np, avail_feats)
    chosen_rows: list[int] = []
    chosen_scores: list[float] = []
    used: set[int] = set()
    for i in range(q_unique):
        for r_idx in np.argsort(dists[i]):
            r_int = int(r_idx)
            if r_int not in used:
                chosen_rows.append(r_int)
                chosen_scores.append(float(acq_np[i]))
                used.add(r_int)
                break

    # If feature collisions meant q_unique < q, top up remaining slots from unused rows
    if len(chosen_rows) < q:
        for r_int in range(len(avail_df)):
            if r_int not in used:
                chosen_rows.append(r_int)
                chosen_scores.append(float(chosen_scores[-1]) if chosen_scores else 0.0)
                used.add(r_int)
                if len(chosen_rows) == q:
                    break

    return (
        avail_df.iloc[chosen_rows].reset_index(drop=True),
        np.array(chosen_scores, dtype=np.float64),
    )
