"""Initial experimental design (Round 0 cold-start) samplers over chemical space."""

from __future__ import annotations

from typing import Literal

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import qmc

from rxnopt.space.reaction_space import ReactionSpace

InitStrategy = Literal["maxmin", "kmeans", "lhs", "random"]


def sample_initial_experiments(
    space: ReactionSpace,
    batch_size: int,
    strategy: InitStrategy = "maxmin",
    observed_df: pd.DataFrame | None = None,
    seed: int = 42,
) -> pd.DataFrame:
    """Select ``batch_size`` diverse Round-0 experiments from ``space``.

    Respects both per-reaction exclusion constraints and plate-uniform constraints
    (e.g., all wells on one heating block sharing one temperature).

    Parameters
    ----------
    space:
        ``ReactionSpace`` defining reagents, conditions, and constraints.
    batch_size:
        Number of HTE reaction wells to design (e.g., 24 or 96).
    strategy:
        - ``"maxmin"`` (default): Kennard–Stone / farthest-point greedy diversity in
          encoded RDKit feature space.
        - ``"kmeans"``: Clusters descriptor space into ``batch_size`` regions and selects
          the closest feasible reaction to each centroid.
        - ``"lhs"``: Latin Hypercube Sampling projected onto nearest feasible candidates.
        - ``"random"``: Uniform random sampling without replacement.
    observed_df:
        Optional prior experiments to avoid duplicating.
    seed:
        Random seed for reproducibility.
    """
    if batch_size < 1:
        raise ValueError("batch_size must be >= 1")

    pool_df, pool_feats = space.candidate_pool()
    untested_mask = space.filter_untested(pool_df, observed_df).to_numpy()
    avail_df = pool_df.loc[untested_mask].reset_index(drop=True)
    avail_feats = pool_feats[untested_mask]

    if avail_df.empty:
        raise ValueError("No untested feasible candidates remain in ReactionSpace.")

    rng = np.random.default_rng(seed)

    # Enforce PlateUniformParameterConstraint if present (e.g., constant block temp)
    if space.plate_constraints:
        for pc in space.plate_constraints:
            col = pc.parameter_name
            value_counts = avail_df[col].value_counts()
            viable_vals = value_counts[value_counts >= batch_size].index.tolist()
            if viable_vals:
                # Pick median/central value for cold-start exploration if numerical, else largest slice
                chosen_val = viable_vals[len(viable_vals) // 2]
            else:
                chosen_val = value_counts.index[0]
            sub_mask = (avail_df[col] == chosen_val).to_numpy()
            avail_df = avail_df.loc[sub_mask].reset_index(drop=True)
            avail_feats = avail_feats[sub_mask]

    n_avail = len(avail_df)
    if batch_size >= n_avail:
        return avail_df.copy()

    if strategy == "random":
        idx = rng.choice(n_avail, size=batch_size, replace=False)
        return avail_df.iloc[idx].reset_index(drop=True)

    if strategy == "maxmin":
        idx = _maxmin_kennard_stone(avail_feats, batch_size, rng)
        return avail_df.iloc[idx].reset_index(drop=True)

    if strategy == "kmeans":
        idx = _kmeans_medoids(avail_feats, batch_size, seed)
        return avail_df.iloc[idx].reset_index(drop=True)

    if strategy == "lhs":
        idx = _lhs_nearest(avail_feats, batch_size, seed)
        return avail_df.iloc[idx].reset_index(drop=True)

    raise ValueError(
        f"Unknown initialization strategy {strategy!r}. "
        "Choose from 'maxmin', 'kmeans', 'lhs', or 'random'."
    )


def _maxmin_kennard_stone(
    feats: np.ndarray, k: int, rng: np.random.Generator
) -> np.ndarray:
    """Kennard–Stone greedy farthest-point sampling starting near the space medoid."""
    n = feats.shape[0]
    centroid = feats.mean(axis=0, keepdims=True)
    dist_to_center = np.linalg.norm(feats - centroid, axis=1)
    # Break exact ties deterministically with tiny jitter
    jitter = rng.uniform(0.0, 1e-9, size=n)
    first = int(np.argmin(dist_to_center + jitter))

    selected = [first]
    min_dists = np.linalg.norm(feats - feats[first], axis=1)
    min_dists[first] = -1.0

    for _ in range(1, k):
        nxt = int(np.argmax(min_dists + rng.uniform(0.0, 1e-9, size=n)))
        selected.append(nxt)
        d_new = np.linalg.norm(feats - feats[nxt], axis=1)
        min_dists = np.minimum(min_dists, d_new)
        for s in selected:
            min_dists[s] = -1.0

    return np.array(selected, dtype=int)


def _kmeans_medoids(feats: np.ndarray, k: int, seed: int) -> np.ndarray:
    """Pure NumPy/SciPy K-Means++ clustering + nearest-medoid selection.

    Avoids macOS libomp/OpenMP thread deadlocks when PyTorch and scikit-learn
    Cython OpenMP kernels share a process.
    """
    rng = np.random.default_rng(seed)
    n = feats.shape[0]
    # K-Means++ initialization
    centers = np.empty((k, feats.shape[1]), dtype=np.float64)
    first = int(rng.integers(0, n))
    centers[0] = feats[first]
    min_sq_dists = np.sum((feats - centers[0]) ** 2, axis=1)

    for c_idx in range(1, k):
        total = float(min_sq_dists.sum())
        if total <= 1e-12:
            choice = int(rng.integers(0, n))
        else:
            probs = min_sq_dists / total
            choice = int(rng.choice(n, p=probs))
        centers[c_idx] = feats[choice]
        sq_d = np.sum((feats - centers[c_idx]) ** 2, axis=1)
        min_sq_dists = np.minimum(min_sq_dists, sq_d)

    # Lloyd's refinement iterations
    for _ in range(30):
        dists = cdist(feats, centers)
        labels = np.argmin(dists, axis=1)
        new_centers = centers.copy()
        for c_idx in range(k):
            members = feats[labels == c_idx]
            if len(members) > 0:
                new_centers[c_idx] = members.mean(axis=0)
        if np.allclose(new_centers, centers, atol=1e-6):
            centers = new_centers
            break
        centers = new_centers

    dists_to_pts = cdist(centers, feats)
    selected: list[int] = []
    used: set[int] = set()
    for c_idx in range(k):
        for cand in np.argsort(dists_to_pts[c_idx]):
            c_int = int(cand)
            if c_int not in used:
                selected.append(c_int)
                used.add(c_int)
                break
    return np.array(selected, dtype=int)


def _lhs_nearest(feats: np.ndarray, k: int, seed: int) -> np.ndarray:
    d = feats.shape[1]
    mins = feats.min(axis=0)
    maxs = feats.max(axis=0)
    spans = np.where((maxs - mins) > 1e-12, maxs - mins, 1.0)

    sampler = qmc.LatinHypercube(d=d, seed=seed)
    unit_pts = sampler.random(n=k)
    scaled_pts = mins + unit_pts * spans
    dists = cdist(scaled_pts, feats)

    selected: list[int] = []
    used: set[int] = set()
    for i in range(k):
        for cand in np.argsort(dists[i]):
            c_int = int(cand)
            if c_int not in used:
                selected.append(c_int)
                used.add(c_int)
                break
    return np.array(selected, dtype=int)
