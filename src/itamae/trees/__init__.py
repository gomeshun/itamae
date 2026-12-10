"""Resolved halo genealogies, EPS realizations and simulation-catalogue input.

Trees retain temporal descendants separately from simultaneous host membership.
HDF5 support is loaded only when a UchuuHDF5Reader is constructed; the core
genealogy, ASCII reader and EPS generator use NumPy and SciPy.
"""

from .core import MergerForest, MergerTree
from .from_history import AccretionTreeGenerator
from .generation import BinarySplitSolver, EPSMergerTreeGenerator
from .io import ConsistentTreesReader, UchuuHDF5Reader
from .serialization import load_merger_tree, save_merger_tree

__all__ = [
    "AccretionTreeGenerator",
    "BinarySplitSolver",
    "ConsistentTreesReader",
    "EPSMergerTreeGenerator",
    "MergerForest",
    "MergerTree",
    "UchuuHDF5Reader",
    "load_merger_tree",
    "save_merger_tree",
]
