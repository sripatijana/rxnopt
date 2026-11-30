"""rxnopt: Closed-loop Bayesian Optimization & HTE Chemical Space Exploration."""

from rxnopt.analysis import (
    compute_round_metrics,
    estimate_parameter_importance,
    extract_pareto_front,
)
from rxnopt.campaign import ReactionCampaign
from rxnopt.featurizers import (
    ChemicalFeaturizer,
    CompositeFeaturizer,
    CustomDescriptorFeaturizer,
    FeatureBlock,
    HybridRDKitFeaturizer,
    MACCSFeaturizer,
    MorganFingerprintFeaturizer,
    OneHotFeaturizer,
    RDKitPhysChemFeaturizer,
)
from rxnopt.hte import (
    StockDispenseSpec,
    build_visual_grid,
    export_plate_file,
    format_hte_plate,
    import_plate_results,
)
from rxnopt.initialization import sample_initial_experiments
from rxnopt.objectives import ObjectiveSpec, OptimizationConfig
from rxnopt.space import (
    CategoricalParameter,
    ChemicalParameter,
    ContinuousParameter,
    CustomPredicateConstraint,
    DiscreteNumericalParameter,
    ExclusionConstraint,
    PlateUniformParameterConstraint,
    ReactionSpace,
)
from rxnopt.surrogates import ReactionGPSurrogate, TanimotoKernel

__version__ = "0.1.0"

__all__ = [
    "CategoricalParameter",
    "ChemicalFeaturizer",
    "ChemicalParameter",
    "CompositeFeaturizer",
    "ContinuousParameter",
    "CustomDescriptorFeaturizer",
    "CustomPredicateConstraint",
    "DiscreteNumericalParameter",
    "ExclusionConstraint",
    "FeatureBlock",
    "HybridRDKitFeaturizer",
    "MACCSFeaturizer",
    "MorganFingerprintFeaturizer",
    "ObjectiveSpec",
    "OneHotFeaturizer",
    "OptimizationConfig",
    "PlateUniformParameterConstraint",
    "RDKitPhysChemFeaturizer",
    "ReactionCampaign",
    "ReactionGPSurrogate",
    "ReactionSpace",
    "StockDispenseSpec",
    "TanimotoKernel",
    "build_visual_grid",
    "compute_round_metrics",
    "estimate_parameter_importance",
    "export_plate_file",
    "extract_pareto_front",
    "format_hte_plate",
    "import_plate_results",
    "sample_initial_experiments",
]
