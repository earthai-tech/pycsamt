# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""
Reader for Aether ``.oso`` binary AMT time series.

The ``.oso`` container is written by the Aether acquisition
software (files seen: version 1.1.8). No public specification is
known; the layout below was **inferred** from 123 four-channel
field files and is checked on every read (magic bytes, channel
count, sampling rate, sample count against file size). Fields
whose meaning is unknown are kept verbatim in
:attr:`OsoHeader.raw`.

Layout (little-endian)
----------------------
==========  ======  ==================================================
offset      type    content
==========  ======  ==================================================
0x000       4 B     magic ``b"OTS>"``
0x008       u16     number of channels ``n`` (4 in all files seen)
0x03A       8 B     recorder serial (ASCII, NUL padded)
0x042       u32     sampling rate (Hz)
0x046       u32     nominal duration (ms)
0x04E       ...     per-channel blocks of 0x22 bytes, not decoded
                    (gain-like codes; kept in ``raw``)
0x206       f32     Ex dipole length (m); azimuth (deg) at 0x21A
0x226       f32     Ey dipole length (m); azimuth (deg) at 0x23A
0x26A       8 B     Hx sensor serial (ASCII); azimuth at 0x27A
0x28A       8 B     Hy sensor serial (ASCII); azimuth at 0x29A
0x400       f32     samples, frame-interleaved ``Ex, Ey, Hx, Hy``
==========  ======  ==================================================

Samples are the recorded voltages (mV). Magnetic channels are the
raw induction-coil output: calibrate them with
:func:`pycsamt.ts.calibrate.apply_sensor_response` (or pass the
responses to :func:`pycsamt.ts.robust.robust_ts_to_z`) before
interpreting amplitudes in nT. The gain codes are not decoded, so
absolute amplitudes may differ from vendor processing by a
constant factor per channel; phases are unaffected.
"""

from __future__ import annotations

import re
import struct
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

import numpy as np

from ..exceptions import FileHandlingError
from ._base import TSData

__all__ = ["OsoHeader", "is_oso", "read_oso_header", "read_oso"]

MAGIC = b"OTS>"
HEADER_BYTES = 1024
_CHANNELS = ("EX", "EY", "HX", "HY")
_E_META = {"EX": (0x206, 0x21A), "EY": (0x226, 0x23A)}
_H_META = {"HX": (0x26A, 0x27A), "HY": (0x28A, 0x29A)}
_STAMP = re.compile(r"(\d{14})$")


@dataclass
class OsoHeader:
    """Parsed ``.oso`` header.

    Attributes
    ----------
    path : Path
        Source file.
    n_channels : int
        Number of interleaved channels.
    sampling_rate : float
        Sampling rate (Hz).
    duration_s : float
        Nominal duration written by the recorder (s).
    n_samples : int
        Complete frames present in the file (a truncated last
        frame is ignored).
    serial : str
        Recorder serial number.
    start : datetime or None
        Start time parsed from a trailing ``YYYYmmddHHMMSS``
        stamp in the file stem, when present.
    channels : list of dict
        Per channel, in file order: ``id``, ``kind`` (``"E"`` or
        ``"H"``), ``azimuth_deg``, ``dipole_m`` (electric, else
        NaN) and ``sensor`` (magnetic serial, else ``""``).
    raw : bytes
        The full 1024-byte header.
    """

    path: Path
    n_channels: int
    sampling_rate: float
    duration_s: float
    n_samples: int
    serial: str
    start: datetime | None
    channels: list[dict] = field(default_factory=list)
    raw: bytes = b""


def is_oso(path: str | Path) -> bool:
    """Return ``True`` when *path* starts with the ``.oso`` magic.

    Parameters
    ----------
    path : str or Path
        File to test.

    Returns
    -------
    bool
        ``False`` also when the file cannot be opened.

    Examples
    --------
    >>> from pycsamt.ts.oso import is_oso
    >>> is_oso("missing.oso")
    False
    """
    try:
        with Path(path).open("rb") as f:
            return f.read(len(MAGIC)) == MAGIC
    except OSError:
        return False


def _f32(h: bytes, off: int) -> float:
    return float(struct.unpack_from("<f", h, off)[0])


def _ascii(h: bytes, off: int, n: int = 8) -> str:
    return h[off:off + n].split(b"\0")[0].decode(
        "ascii", "replace").strip()


def read_oso_header(path: str | Path) -> OsoHeader:
    """Parse and validate the header of an ``.oso`` file.

    Parameters
    ----------
    path : str or Path
        Input file.

    Returns
    -------
    OsoHeader
        Parsed header.

    Raises
    ------
    FileHandlingError
        If the file is shorter than the header, the magic bytes
        are missing, the channel count is not the 4-channel layout
        the reader knows, the sampling rate is not positive, or the
        file holds no complete frame.

    See Also
    --------
    read_oso : Read the samples as :class:`~pycsamt.ts.TSData`.
    """
    p = Path(path)
    try:
        size = p.stat().st_size
        with p.open("rb") as f:
            h = f.read(HEADER_BYTES)
    except OSError as exc:
        raise FileHandlingError(f"Cannot read {p}: {exc}") from exc
    if len(h) < HEADER_BYTES or h[:4] != MAGIC:
        raise FileHandlingError(f"{p} is not an .oso file.")
    nch = struct.unpack_from("<H", h, 8)[0]
    if nch != len(_CHANNELS):
        raise FileHandlingError(
            f"{p}: {nch} channels; only the 4-channel layout "
            "(Ex, Ey, Hx, Hy) is known.")
    fs = float(struct.unpack_from("<I", h, 0x42)[0])
    if fs <= 0:
        raise FileHandlingError(f"{p}: invalid sampling rate {fs}.")
    n = (size - HEADER_BYTES) // (4 * nch)
    if n < 1:
        raise FileHandlingError(f"{p}: no samples after the header.")
    chans = []
    for cid in _CHANNELS:
        if cid in _E_META:
            lo, az = _E_META[cid]
            chans.append({"id": cid, "kind": "E",
                          "azimuth_deg": _f32(h, az),
                          "dipole_m": _f32(h, lo), "sensor": ""})
        else:
            sn, az = _H_META[cid]
            chans.append({"id": cid, "kind": "H",
                          "azimuth_deg": _f32(h, az),
                          "dipole_m": float("nan"),
                          "sensor": _ascii(h, sn)})
    m = _STAMP.search(p.stem)
    start = None
    if m is not None:
        try:
            start = datetime.strptime(m.group(1), "%Y%m%d%H%M%S")
        except ValueError:
            start = None
    return OsoHeader(
        path=p, n_channels=nch, sampling_rate=fs,
        duration_s=struct.unpack_from("<I", h, 0x46)[0] / 1000.0,
        n_samples=int(n), serial=_ascii(h, 0x3A), start=start,
        channels=chans, raw=bytes(h))


def read_oso(
    path: str | Path,
    *,
    station: str | None = None,
    start: int = 0,
    count: int | None = None,
    verbose: int = 0,
) -> TSData:
    """Read an Aether ``.oso`` time-series file.

    Parameters
    ----------
    path : str or Path
        Input file.
    station : str, optional
        Station name; defaults to the file stem.
    start : int, default 0
        First frame (sample index) to read, ``>= 0``.
    count : int, optional
        Number of frames to read; default reads to the end.
    verbose : int, default 0
        Verbosity forwarded to :class:`TSData`.

    Returns
    -------
    TSData
        Channels ``EX``, ``EY``, ``HX``, ``HY`` as float64 arrays
        of recorded voltage (mV); ``dt = 1 / sampling_rate``;
        ``azim``, ``dipole`` (electric channels, m), ``units``,
        ``sensor`` (coil serials), ``start`` (``YYYY-mm-dd
        HH:MM:SS`` when the file name carries a stamp) and, in
        ``meta``, ``calibrated=False`` and the parsed
        :class:`OsoHeader`.

    Raises
    ------
    FileHandlingError
        See :func:`read_oso_header`.
    ValueError
        If ``start`` is negative or beyond the last frame, or
        ``count`` is not positive.

    Examples
    --------
    >>> from pycsamt.ts import read_ts
    >>> ts = read_ts("L1P800_1_20260101120000.oso")  # doctest: +SKIP
    >>> ts.channels(), 1 / ts.dt                     # doctest: +SKIP
    (['EX', 'EY', 'HX', 'HY'], 4000.0)
    """
    hdr = read_oso_header(path)
    start = int(start)
    if not 0 <= start < hdr.n_samples:
        raise ValueError(
            f"start={start} outside [0, {hdr.n_samples}).")
    avail = hdr.n_samples - start
    if count is None:
        n = avail
    else:
        if int(count) < 1:
            raise ValueError("count must be >= 1.")
        n = min(int(count), avail)
    nch = hdr.n_channels
    raw = np.fromfile(hdr.path, dtype="<f4", count=n * nch,
                      offset=HEADER_BYTES + 4 * nch * start)
    raw = raw.reshape(n, nch)
    data = {c["id"]: raw[:, j].astype(float)
            for j, c in enumerate(hdr.channels)}
    return TSData(
        data=data,
        dt=1.0 / hdr.sampling_rate,
        station=station or hdr.path.stem,
        verbose=verbose,
        azim={c["id"]: c["azimuth_deg"] for c in hdr.channels},
        dipole={c["id"]: c["dipole_m"] for c in hdr.channels
                if c["kind"] == "E"},
        units={c["id"]: "mV" for c in hdr.channels},
        start=(None if hdr.start is None
               else hdr.start.strftime("%Y-%m-%d %H:%M:%S")),
        source=str(hdr.path),
        format="oso",
        sensor={c["id"]: c["sensor"] for c in hdr.channels
                if c["kind"] == "H"},
        calibrated=False,
        header=hdr,
    )
