"""Converters from AVG, Jones, spectra and time-series data to EDI,
and bridges to MTpy v2 objects."""

from ._base import TransformerMixin
from .jedi import AVGtoEDI, JtoEDI
from .mtpy_interop import (
    from_mtpy,
    is_mtpy_collection,
    is_mtpy_object,
    to_mtpy,
)
from .spectra import SpectraToEDI, TransformResult
from .ts import TStoEDI

__all__ = [
    "TransformerMixin",
    "AVGtoEDI",
    "JtoEDI",
    "SpectraToEDI",
    "TransformResult",
    "TStoEDI",
    "from_mtpy",
    "is_mtpy_collection",
    "is_mtpy_object",
    "to_mtpy",
]
