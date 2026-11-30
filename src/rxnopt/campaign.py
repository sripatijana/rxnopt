"""Stateful closed-loop Bayesian Optimization campaign manager for HTE discovery."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Mapping, Sequence

import numpy as np
import pandas as pd

from rxnopt.acquisition.batch_bo import propose_hte_batch
from rxnopt.analysis.diagnostics import (
    compute_round_metrics,
    estimate_parameter_importance,
    extract_pareto_front,
)
from rxnopt.hte.plate_io import (
    StockDispenseSpec,
    export_plate_file,
    format_hte_plate,
    import_plate_results,
)
from rxnopt.initialization.samplers import InitStrategy, sample_initial_experiments
from rxnopt.objectives import ObjectiveSpec, OptimizationConfig
from rxnopt.space.reaction_space import ReactionSpace
from rxnopt.surrogates.gp_models import ReactionGPSurrogate


class ReactionCampaign:
    """Orchestrates iterative HTE + Bayesian Optimization reaction discovery.

    Typical workflow
    ----------------
    1. Define ``ReactionSpace`` (ligands, bases, solvents, temperatures) and ``ObjectiveSpec``.
    2. Call ``plate = campaign.suggest_plate(batch_size=24)`` -> Round 1 space-filling HTE plate.
    3. Export to liquid handler / bench Excel via ``campaign.export_plate(plate, "r1.xlsx")``.
    4. Run HTE plate + LC-MS/HPLC analysis and ingest results via ``campaign.observe_plate("r1.xlsx")``
       or ``campaign.observe(df)``.
    5. Repeat ``campaign.suggest_plate(batch_size=24)`` -> BoTorch GP + ``qLogNEI`` / ``qLogNEHVI``
       proposes Round 2, Round 3, ... until ``campaign.is_converged``.
    """

    def __init__(
        self,
        space: ReactionSpace,
        objectives: ObjectiveSpec | Sequence[ObjectiveSpec],
        config: OptimizationConfig | None = None,
        name: str = "reaction_optimization",
    ) -> None:
        self.space = space
        if isinstance(objectives, ObjectiveSpec):
            self.objectives: tuple[ObjectiveSpec, ...] = (objectives,)
        else:
            if not objectives:
                raise ValueError("At least one ObjectiveSpec is required.")
            self.objectives = tuple(objectives)

        self.config = config or OptimizationConfig()
        self.name = name
        self._history: pd.DataFrame = pd.DataFrame()
        self._surrogate: ReactionGPSurrogate | None = None
        self._current_round: int = 0

    @property
    def history(self) -> pd.DataFrame:
        """All observed experimental reactions and outcomes recorded so far."""
        return self._history.copy()

    @property
    def num_observations(self) -> int:
        return len(self._history)

    @property
    def current_round(self) -> int:
        return self._current_round

    @property
    def surrogate(self) -> ReactionGPSurrogate | None:
        return self._surrogate

    @property
    def is_converged(self) -> bool:
        """True if at least one observed reaction simultaneously satisfies all target thresholds."""
        if self._history.empty:
            return False
        thresholds_defined = [o for o in self.objectives if o.target_threshold is not None]
        if not thresholds_defined:
            return False

        mask = pd.Series(True, index=self._history.index)
        for obj in thresholds_defined:
            if obj.direction == "maximize":
                mask &= self._history[obj.name] >= obj.target_threshold
            else:
                mask &= self._history[obj.name] <= obj.target_threshold
        return bool(mask.any())

    def suggest(
        self,
        batch_size: int = 24,
        init_strategy: InitStrategy = "maxmin",
    ) -> pd.DataFrame:
        """Suggest the next ``batch_size`` reaction conditions.

        Automatically uses space-filling diversity sampling when fewer than
        ``config.min_observations_for_bo`` experiments have been observed, and
        switches to BoTorch GP + parallel batch acquisition thereafter.
        """
        if self.num_observations < self.config.min_observations_for_bo:
            suggestions = sample_initial_experiments(
                space=self.space,
                batch_size=batch_size,
                strategy=init_strategy,
                observed_df=self._history if not self._history.empty else None,
                seed=self.config.seed + self._current_round,
            )
            suggestions["design_method"] = f"cold_start_{init_strategy}"
            return suggestions

        if self._surrogate is None:
            self._fit_surrogate()
        assert self._surrogate is not None

        round_cfg = OptimizationConfig(
            kernel_type=self.config.kernel_type,
            acquisition_type=self.config.acquisition_type,
            num_mc_samples=self.config.num_mc_samples,
            ucb_beta=self.config.ucb_beta,
            min_observations_for_bo=self.config.min_observations_for_bo,
            seed=self.config.seed + self._current_round,
            extra_options=dict(self.config.extra_options),
        )
        suggestions = propose_hte_batch(
            space=self.space,
            surrogate=self._surrogate,
            observed_df=self._history,
            batch_size=batch_size,
            config=round_cfg,
        )
        acq_label = (
            ("qlognehvi" if len(self.objectives) > 1 else "qlognei")
            if self.config.acquisition_type == "auto"
            else self.config.acquisition_type
        )
        suggestions["design_method"] = f"bo_{acq_label}"
        return suggestions

    def suggest_plate(
        self,
        batch_size: int = 24,
        plate_format: int = 24,
        init_strategy: InitStrategy = "maxmin",
        well_order: str = "row",
        control_reaction: Mapping[str, object] | None = None,
        substrate_mmol: float | None = None,
        total_volume_ul: float | None = None,
        stock_specs: Sequence[StockDispenseSpec] | None = None,
    ) -> pd.DataFrame:
        """Suggest ``batch_size`` reactions formatted as an HTE well plate (e.g., 24- or 96-well)."""
        raw_suggestions = self.suggest(
            batch_size=batch_size, init_strategy=init_strategy
        )
        next_round = self._current_round + 1
        return format_hte_plate(
            suggestions_df=raw_suggestions,
            objectives=self.objectives,
            round_index=next_round,
            plate_format=plate_format,
            well_order=well_order,
            control_reaction=control_reaction,
            substrate_mmol=substrate_mmol,
            total_volume_ul=total_volume_ul,
            stock_specs=stock_specs,
        )

    def export_plate(
        self,
        plate_df: pd.DataFrame,
        filepath: str | Path,
        plate_format: int = 24,
    ) -> Path:
        """Export a suggested plate DataFrame to ``.csv`` or multi-sheet ``.xlsx``."""
        return export_plate_file(
            plate_df=plate_df,
            filepath=filepath,
            parameter_names=self.space.parameter_names,
            plate_format=plate_format,
        )

    def observe(
        self,
        results: pd.DataFrame | Sequence[Mapping[str, object]],
        round_index: int | None = None,
        refit: bool = True,
    ) -> "ReactionCampaign":
        """Ingest experimental reaction results and update the Gaussian Process surrogate."""
        df = pd.DataFrame(results).copy() if not isinstance(results, pd.DataFrame) else results.copy()
        if df.empty:
            raise ValueError("Cannot observe an empty dataset.")

        missing_params = [
            p for p in self.space.parameter_names if p not in df.columns
        ]
        if missing_params:
            raise ValueError(f"Observed data missing parameter columns: {missing_params}")

        obj_cols = [o.name for o in self.objectives]
        missing_objs = [c for c in obj_cols if c not in df.columns]
        if missing_objs:
            raise ValueError(f"Observed data missing objective columns: {missing_objs}")

        df = df.dropna(subset=obj_cols).reset_index(drop=True)
        if df.empty:
            raise ValueError("All rows had NaN objective measurements.")

        # Validate encoding of every row upfront
        _ = self.space.encode(df)

        if round_index is not None:
            df["round"] = int(round_index)
            self._current_round = max(self._current_round, int(round_index))
        elif "round" in df.columns and df["round"].notna().all():
            df["round"] = df["round"].astype(int)
            self._current_round = max(self._current_round, int(df["round"].max()))
        else:
            self._current_round += 1
            df["round"] = self._current_round

        keep_cols = list(self.space.parameter_names) + obj_cols + ["round"]
        for extra in ("well_id", "plate_number", "design_method"):
            if extra in df.columns and extra not in keep_cols:
                keep_cols.append(extra)

        clean_df = df[keep_cols].copy()
        for c in obj_cols:
            clean_df[c] = clean_df[c].astype(np.float64)

        self._history = pd.concat([self._history, clean_df], ignore_index=True)

        if refit and self.num_observations >= self.config.min_observations_for_bo:
            self._fit_surrogate()
        else:
            self._surrogate = None

        return self

    def observe_plate(
        self,
        filepath: str | Path,
        sheet_name: str = "well_list",
        include_controls: bool = False,
        refit: bool = True,
    ) -> "ReactionCampaign":
        """Read completed LC-MS/HPLC data from a CSV or Excel plate file and update the model."""
        df = import_plate_results(
            filepath=filepath,
            parameter_names=self.space.parameter_names,
            objectives=self.objectives,
            sheet_name=sheet_name,
            include_controls=include_controls,
        )
        return self.observe(df, refit=refit)

    def _fit_surrogate(self) -> None:
        X = self.space.encode(self._history)
        obj_cols = [o.name for o in self.objectives]
        Y = self._history[obj_cols].to_numpy(dtype=np.float64)

        surrogate = ReactionGPSurrogate(
            objectives=self.objectives,
            binary_indices=self.space.binary_indices,
            continuous_indices=self.space.continuous_indices,
            config=self.config,
        )
        surrogate.fit(X, Y)
        self._surrogate = surrogate

    def predict(
        self, conditions: pd.DataFrame | Sequence[Mapping[str, object]]
    ) -> pd.DataFrame:
        """Predict posterior mean and uncertainty across arbitrary reaction conditions."""
        if self._surrogate is None:
            if self.num_observations >= 2:
                self._fit_surrogate()
            else:
                raise RuntimeError("At least 2 observations are needed to fit a GP surrogate.")
        assert self._surrogate is not None

        cond_df = (
            conditions.copy()
            if isinstance(conditions, pd.DataFrame)
            else pd.DataFrame(conditions)
        )
        X = self.space.encode(cond_df)
        mean, std = self._surrogate.predict(X)
        for idx, obj in enumerate(self.objectives):
            cond_df[f"pred_{obj.name}_mean"] = mean[:, idx]
            cond_df[f"pred_{obj.name}_std"] = std[:, idx]
        return cond_df

    def best_experiments(self, top_k: int = 5) -> pd.DataFrame:
        """Return the top ``top_k`` observed reactions ranked by objective or weighted score."""
        if self._history.empty:
            return pd.DataFrame()

        df = self._history.copy()
        if len(self.objectives) == 1:
            obj = self.objectives[0]
            asc = obj.direction == "minimize"
            return df.sort_values(obj.name, ascending=asc).head(top_k).reset_index(drop=True)

        # Normalized weighted scalar score for multi-objective ranking
        score = np.zeros(len(df), dtype=np.float64)
        for obj in self.objectives:
            vals = df[obj.name].to_numpy(dtype=np.float64) * obj.sign
            vmin, vmax = vals.min(), vals.max()
            norm = (vals - vmin) / max(vmax - vmin, 1e-12)
            score += obj.weight * norm
        df["composite_score"] = np.round(score, 4)
        return df.sort_values("composite_score", ascending=False).head(top_k).reset_index(drop=True)

    def pareto_front(self) -> pd.DataFrame:
        """Return non-dominated Pareto-optimal reactions observed so far."""
        return extract_pareto_front(self._history, self.objectives)

    def round_summary(self) -> pd.DataFrame:
        """Return round-by-round best yields, cumulative counts, and hypervolume."""
        return compute_round_metrics(self._history, self.objectives)

    def parameter_importance(self, objective_name: str | None = None) -> pd.DataFrame:
        """Estimate relative importance of each reaction parameter from observed data."""
        if objective_name is None:
            target_obj = self.objectives[0]
        else:
            matches = [o for o in self.objectives if o.name == objective_name]
            if not matches:
                raise KeyError(f"Unknown objective {objective_name!r}")
            target_obj = matches[0]
        return estimate_parameter_importance(
            self.space, self._history, target_obj, seed=self.config.seed
        )

    def save_history(self, filepath: str | Path) -> Path:
        """Save campaign experimental history to CSV or JSON."""
        path = Path(filepath)
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.suffix.lower() == ".json":
            payload = {
                "name": self.name,
                "current_round": self._current_round,
                "objectives": [
                    {
                        "name": o.name,
                        "direction": o.direction,
                        "bounds": list(o.bounds) if o.bounds else None,
                        "reference_point": o.reference_point,
                        "target_threshold": o.target_threshold,
                        "weight": o.weight,
                    }
                    for o in self.objectives
                ],
                "history": self._history.to_dict(orient="records"),
            }
            path.write_text(json.dumps(payload, indent=2))
        else:
            self._history.to_csv(path, index=False)
        return path
