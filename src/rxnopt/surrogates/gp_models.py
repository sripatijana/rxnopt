"""Gaussian Process surrogate models with chemical Tanimoto & Matérn kernels."""

from __future__ import annotations

from typing import Sequence

import gpytorch
import numpy as np
import torch
from botorch.fit import fit_gpytorch_mll
from botorch.models import ModelListGP, SingleTaskGP
from botorch.models.transforms.outcome import Standardize
from gpytorch.kernels import Kernel, MaternKernel, ScaleKernel
from gpytorch.mlls import ExactMarginalLogLikelihood, SumMarginalLogLikelihood
from gpytorch.priors import GammaPrior
from torch import Tensor

from rxnopt.objectives import ObjectiveSpec, OptimizationConfig


class TanimotoKernel(Kernel):
    """Positive semi-definite Tanimoto (Jaccard) similarity kernel for molecular fingerprints.

    .. math::
        k(x, y) = \\frac{\\langle x, y \\rangle}{\\|x\\|_2^2 + \\|y\\|_2^2 - \\langle x, y \\rangle + \\varepsilon}

    Reference: Ralaivola et al. (2005); Griffiths et al., *GAUCHE* (NeurIPS 2023).
    """

    is_stationary = False
    has_lengthscale = False

    def __init__(self, eps: float = 1e-8, **kwargs: object) -> None:
        super().__init__(**kwargs)
        self.eps = eps

    def forward(
        self,
        x1: Tensor,
        x2: Tensor,
        diag: bool = False,
        last_dim_is_batch: bool = False,
        **params: object,
    ) -> Tensor:
        if last_dim_is_batch:
            x1 = x1.transpose(-1, -2).unsqueeze(-1)
            x2 = x2.transpose(-1, -2).unsqueeze(-1)

        if diag:
            x1_norm = (x1**2).sum(dim=-1)
            x2_norm = (x2**2).sum(dim=-1)
            dot = (x1 * x2).sum(dim=-1)
            denom = (x1_norm + x2_norm - dot).clamp_min(self.eps)
            return torch.where(
                (x1_norm + x2_norm) < self.eps,
                torch.ones_like(dot),
                dot / denom,
            )

        x1_sq = (x1**2).sum(dim=-1, keepdim=True)  # (..., N, 1)
        x2_sq = (x2**2).sum(dim=-1, keepdim=True).transpose(-1, -2)  # (..., 1, M)
        dot = torch.matmul(x1, x2.transpose(-1, -2))  # (..., N, M)
        denom = x1_sq + x2_sq - dot
        # Handle all-zero fingerprint vectors gracefully (k(0, 0) = 1)
        both_zero = (x1_sq + x2_sq) < self.eps
        sim = dot / denom.clamp_min(self.eps)
        return torch.where(both_zero, torch.ones_like(sim), sim)


def build_chemical_covar_module(
    num_features: int,
    binary_indices: Sequence[int],
    continuous_indices: Sequence[int],
    kernel_type: str = "mixed_tanimoto_matern",
) -> Kernel:
    """Construct a covariance kernel tailored to mixed molecular + condition features."""
    bin_dims = list(binary_indices)
    cont_dims = list(continuous_indices)

    if kernel_type == "tanimoto" or (
        kernel_type == "mixed_tanimoto_matern" and bin_dims and not cont_dims
    ):
        return ScaleKernel(TanimotoKernel())

    if kernel_type == "matern" or not bin_dims:
        ard = num_features if num_features <= 16 else None
        return ScaleKernel(
            MaternKernel(
                nu=2.5,
                ard_num_dims=ard,
                lengthscale_prior=GammaPrior(3.0, 6.0),
            )
        )

    # Mixed Tanimoto (on fingerprints) + Matérn-5/2 (on descriptors & conditions)
    k_fp = TanimotoKernel(active_dims=bin_dims)
    ard_cont = len(cont_dims) if len(cont_dims) <= 16 else None
    k_cont = MaternKernel(
        nu=2.5,
        ard_num_dims=ard_cont,
        active_dims=cont_dims,
        lengthscale_prior=GammaPrior(3.0, 6.0),
    )
    # Sum + interaction kernel allows additive effects and reagent-condition synergy
    return ScaleKernel(k_fp * k_cont) + ScaleKernel(k_fp) + ScaleKernel(k_cont)


class ReactionGPSurrogate:
    """Wrapper fitting single- or multi-objective BoTorch GP models to reaction data."""

    def __init__(
        self,
        objectives: Sequence[ObjectiveSpec],
        binary_indices: Sequence[int],
        continuous_indices: Sequence[int],
        config: OptimizationConfig | None = None,
    ) -> None:
        self.objectives = tuple(objectives)
        self.binary_indices = list(binary_indices)
        self.continuous_indices = list(continuous_indices)
        self.config = config or OptimizationConfig()
        self.model: SingleTaskGP | ModelListGP | None = None
        self.train_X: Tensor | None = None
        self.train_Y_max: Tensor | None = None  # sign-aligned for maximization

    @property
    def is_multi_objective(self) -> bool:
        return len(self.objectives) > 1

    def _to_maximization_targets(self, raw_Y: np.ndarray) -> Tensor:
        signs = np.array([obj.sign for obj in self.objectives], dtype=np.float64)
        aligned = raw_Y * signs[None, :]
        return torch.tensor(aligned, dtype=torch.double)

    def fit(self, X: np.ndarray, raw_Y: np.ndarray) -> "ReactionGPSurrogate":
        """Fit GP surrogate(s) via Marginal Log-Likelihood maximization.

        Parameters
        ----------
        X:
            Encoded feature matrix ``(N, D)``.
        raw_Y:
            Observed objective values in raw units ``(N, M)``.
        """
        if X.shape[0] != raw_Y.shape[0]:
            raise ValueError(
                f"X rows ({X.shape[0]}) != Y rows ({raw_Y.shape[0]})"
            )
        if raw_Y.ndim == 1:
            raw_Y = raw_Y[:, None]

        train_X = torch.tensor(X, dtype=torch.double)
        train_Y = self._to_maximization_targets(raw_Y)
        num_features = X.shape[1]

        # Add tiny jitter if exact duplicate X rows exist (replicate wells on a plate)
        if not self.is_multi_objective:
            covar = build_chemical_covar_module(
                num_features=num_features,
                binary_indices=self.binary_indices,
                continuous_indices=self.continuous_indices,
                kernel_type=self.config.kernel_type,
            )
            gp = SingleTaskGP(
                train_X=train_X,
                train_Y=train_Y,
                covar_module=covar,
                outcome_transform=Standardize(m=1),
            )
            mll = ExactMarginalLogLikelihood(gp.likelihood, gp)
            with gpytorch.settings.cholesky_jitter(1e-5):
                fit_gpytorch_mll(mll)
            gp.eval()
            self.model = gp
        else:
            sub_models: list[SingleTaskGP] = []
            for m_idx in range(len(self.objectives)):
                covar = build_chemical_covar_module(
                    num_features=num_features,
                    binary_indices=self.binary_indices,
                    continuous_indices=self.continuous_indices,
                    kernel_type=self.config.kernel_type,
                )
                gp_m = SingleTaskGP(
                    train_X=train_X,
                    train_Y=train_Y[:, m_idx : m_idx + 1],
                    covar_module=covar,
                    outcome_transform=Standardize(m=1),
                )
                sub_models.append(gp_m)
            model_list = ModelListGP(*sub_models)
            mll = SumMarginalLogLikelihood(model_list.likelihood, model_list)
            with gpytorch.settings.cholesky_jitter(1e-5):
                fit_gpytorch_mll(mll)
            model_list.eval()
            self.model = model_list

        self.train_X = train_X
        self.train_Y_max = train_Y
        return self

    def predict(self, X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Predict ``(mean, std)`` in original raw objective units for ``X`` ``(K, D)``."""
        if self.model is None:
            raise RuntimeError("ReactionGPSurrogate must be fit before calling predict().")

        test_X = torch.tensor(X, dtype=torch.double)
        with torch.no_grad(), gpytorch.settings.cholesky_jitter(1e-5):
            posterior = self.model.posterior(test_X)
            mean_max = posterior.mean.cpu().numpy()
            std = posterior.variance.clamp_min(1e-12).sqrt().cpu().numpy()

        signs = np.array([obj.sign for obj in self.objectives], dtype=np.float64)
        raw_mean = mean_max * signs[None, :]
        return raw_mean, std
