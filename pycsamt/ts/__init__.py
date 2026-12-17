# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""
:mod:`pycsamt.ts` — MT field time series to EDI.

Read raw magnetotelluric field recordings (SAMTEX/LiMS
``.ts``, EMSLAB ``.asc``, EDI-embedded ``>TSERIES``, generic
ASCII, ATEXHG ``.atts``, Aether ``.oso``), estimate
band-averaged cross-power spectra, recover the impedance
tensor and tipper (also robustly, see
:mod:`pycsamt.ts.robust`), and write complete SEG EDI files.

Quick start
-----------
>>> from pycsamt.ts import read_ts, ts_to_edi
>>> rec = read_ts("data/MT/TS/kap103as.ts/kap103as.ts")
>>> out = ts_to_edi(rec, savepath="edi_from_ts", nfft=10240)

See Also
--------
pycsamt.seg.spectra.Spectra
    Cross-spectra container reused by this subpackage.
pycsamt.seg.edi.EDIFile
    EDI writer used for the final output.
"""

from __future__ import annotations

from importlib import import_module
from typing import TYPE_CHECKING

__all__ = [
    "TSData",
    "CHANNEL_ORDER",
    "read_ts",
    "read_lims",
    "read_emslab",
    "read_edi_tseries",
    "read_ascii",
    "read_atexhg",
    "read_atexhg_header",
    "read_oso",
    "read_oso_header",
    "SensorResponse",
    "read_sensor_response",
    "apply_sensor_response",
    "sniff_format",
    "preprocess",
    "target_frequencies",
    "cross_spectra",
    "ts_to_spectra",
    "ts_to_z",
    "ts_to_edifile",
    "ts_to_edi",
    "DecimationLevel",
    "default_levels",
    "harmonic_mask",
    "robust_regression",
    "robust_ts_to_z",
]

_EXPORTS = {
    "TSData": ("_base", "TSData"),
    "CHANNEL_ORDER": ("_base", "CHANNEL_ORDER"),
    "read_ts": ("readers", "read_ts"),
    "read_lims": ("readers", "read_lims"),
    "read_emslab": ("readers", "read_emslab"),
    "read_edi_tseries": ("readers", "read_edi_tseries"),
    "read_ascii": ("readers", "read_ascii"),
    "read_atexhg": ("atexhg", "read_atexhg"),
    "read_atexhg_header": ("atexhg", "read_atexhg_header"),
    "read_oso": ("oso", "read_oso"),
    "read_oso_header": ("oso", "read_oso_header"),
    "SensorResponse": ("calibrate", "SensorResponse"),
    "read_sensor_response": ("calibrate", "read_sensor_response"),
    "apply_sensor_response": ("calibrate", "apply_sensor_response"),
    "sniff_format": ("readers", "sniff_format"),
    "preprocess": ("process", "preprocess"),
    "target_frequencies": ("process", "target_frequencies"),
    "cross_spectra": ("process", "cross_spectra"),
    "ts_to_spectra": ("process", "ts_to_spectra"),
    "ts_to_z": ("convert", "ts_to_z"),
    "ts_to_edifile": ("convert", "ts_to_edifile"),
    "ts_to_edi": ("convert", "ts_to_edi"),
    "DecimationLevel": ("robust", "DecimationLevel"),
    "default_levels": ("robust", "default_levels"),
    "harmonic_mask": ("robust", "harmonic_mask"),
    "robust_regression": ("robust", "robust_regression"),
    "robust_ts_to_z": ("robust", "robust_ts_to_z"),
}


def __getattr__(name: str):
    if name in _EXPORTS:
        mod, attr = _EXPORTS[name]
        m = import_module(f".{mod}", package=__name__)
        val = getattr(m, attr)
        globals()[name] = val  # cache after first access
        return val
    raise AttributeError(name)


if TYPE_CHECKING:  # pragma: no cover
    from ._base import CHANNEL_ORDER, TSData
    from .convert import ts_to_edi, ts_to_edifile, ts_to_z
    from .oso import read_oso, read_oso_header
    from .process import (
        cross_spectra,
        preprocess,
        target_frequencies,
        ts_to_spectra,
    )
    from .readers import (
        read_ascii,
        read_edi_tseries,
        read_emslab,
        read_lims,
        read_ts,
        sniff_format,
    )
    from .robust import (
        DecimationLevel,
        default_levels,
        harmonic_mask,
        robust_regression,
        robust_ts_to_z,
    )
