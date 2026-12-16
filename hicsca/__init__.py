"""
HiC-SCA: Hi-C Spectral Compartment Assignment

A Python package for analyzing Hi-C data to predict A-B chromosomal compartments
using spectral decomposition and observed/expected normalization.
"""

from .hicsca import (
    HiCDataLoader,
    BackgroundNormalizer,
    LowCoverageFilter,
    EigenDecomposer,
    CompartmentAssigner,
    HiCSCA
)

# Import submodules for hicsca.eval and hicsca.formats access
from . import evals
from . import formats

# Version of the installed package (set from the git tag at build time)
from importlib.metadata import version, PackageNotFoundError

try:
    __version__ = version("hic-sca")
except PackageNotFoundError:
    # Running from a source folder that has not been installed
    __version__ = "unknown"
__all__ = [
    "HiCDataLoader",
    "BackgroundNormalizer",
    "LowCoverageFilter",
    "EigenDecomposer",
    "CompartmentAssigner",
    "HiCSCA",
    "evals",
    "formats"
]