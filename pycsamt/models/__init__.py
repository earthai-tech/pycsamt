# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""External inversion model formats, runners, and result readers.

Each subpackage wraps an external inversion
code and provides a Python interface that consumes EDI files (single source
of truth) and produces ready-to-run inversion inputs, a runner that calls
the compiled binary, and a post-processing layer for results.

Subpackages
-----------
occam1d
    1-D Occam inversion: data, model, forward response, Jacobian,
    inversion loop and plots.
modem
    ModEM 2-D/3-D input builders, data, model, covariance and control
    files, and result readers.
occam2d
    2-D smooth-model MT inversion using the Occam2DMT v3.0 Fortran code
    (Constable et al. 1987 / deGroot-Hedlin & Constable 1990).
mare2dem
    2.5-D FEM MT and CSEM inversion using MARE2DEM (Key 2016). Source
    is not bundled; use ``SourceManager`` to download and build. Includes
    download/build helpers, input builders, subprocess runner, result
    loader, and plot utilities.
"""

import sys as _sys
import types as _types
from importlib import import_module as _imp

_subpackages = ["occam2d", "mare2dem"]

for _pkg in _subpackages:
    try:
        globals()[_pkg] = _imp(f"pycsamt.models.{_pkg}")
    except ImportError:
        _dummy = _types.ModuleType(f"pycsamt.models.{_pkg}")
        _sys.modules[f"pycsamt.models.{_pkg}"] = _dummy
        globals()[_pkg] = _dummy

# occam1d and modem are loaded on first attribute access, so
# ``pycsamt.models.modem`` works without importing ModEM support at
# package import time.
_LAZY_SUBPACKAGES = ("occam1d", "modem")

__all__ = [*_subpackages, *_LAZY_SUBPACKAGES]


def __getattr__(name):
    if name in _LAZY_SUBPACKAGES:
        module = _imp(f"pycsamt.models.{name}")
        globals()[name] = module
        return module
    raise AttributeError(
        f"module {__name__!r} has no attribute {name!r}"
    )
