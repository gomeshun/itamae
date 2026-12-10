"""Physical model objects and reusable numerical calculations for SASHIMI.

Construct fixed physical models with their numerical providers, explicitly
compile reusable work, and apply them to independent scientific inputs.
All public coordinates use Msun, Mpc, km/s and Gyr unless a method explicitly
states a dimensionless coordinate or logarithmic number-density convention.
"""

from .accretion import HostMassHistory, SubhaloAccretionHistory
from .backends import BackendConfig
from .compilation import AccuracyReport, AccuracyTarget, MassRedshiftDomain
from .cosmology import (
    ColossusLinearPower,
    Cosmology,
    CosmologyParameters,
    Planck18,
    Planck18Parameters,
)
from .eps import ExtendedPressSchechter, MarkovFirstCrossing
from .evolution import (
    BoundMassThreshold,
    CharacteristicSolver,
    ConstantConcentration,
    EvolutionDomain,
    HomologousProfileEvolution,
    NFWInitialStructure,
    PowerLawMassLoss,
    SubhaloEvolutionModel,
)
from .population import SubhaloPopulation
from .power import PowerSpectrum, SharpKWindow, SphericalTopHatWindow, TabulatedPowerSpectrum
from .trees import (
    AccretionTreeGenerator,
    BinarySplitSolver,
    ConsistentTreesReader,
    EPSMergerTreeGenerator,
    MergerForest,
    MergerTree,
    UchuuHDF5Reader,
)
from .variance import (
    CallableVarianceEvaluator,
    MassVariance,
    MeanDensityMassRadius,
    QuadratureVarianceEvaluator,
)

__all__ = [
    "AccretionTreeGenerator",
    "AccuracyReport",
    "AccuracyTarget",
    "BackendConfig",
    "BinarySplitSolver",
    "BoundMassThreshold",
    "CallableVarianceEvaluator",
    "CharacteristicSolver",
    "ColossusLinearPower",
    "ConsistentTreesReader",
    "ConstantConcentration",
    "Cosmology",
    "CosmologyParameters",
    "EPSMergerTreeGenerator",
    "EvolutionDomain",
    "ExtendedPressSchechter",
    "HomologousProfileEvolution",
    "HostMassHistory",
    "MarkovFirstCrossing",
    "MassRedshiftDomain",
    "MassVariance",
    "MeanDensityMassRadius",
    "MergerForest",
    "MergerTree",
    "NFWInitialStructure",
    "Planck18",
    "Planck18Parameters",
    "PowerLawMassLoss",
    "PowerSpectrum",
    "QuadratureVarianceEvaluator",
    "SharpKWindow",
    "SphericalTopHatWindow",
    "SubhaloAccretionHistory",
    "SubhaloEvolutionModel",
    "SubhaloPopulation",
    "TabulatedPowerSpectrum",
    "UchuuHDF5Reader",
]
__version__ = "0.3.0a1"
