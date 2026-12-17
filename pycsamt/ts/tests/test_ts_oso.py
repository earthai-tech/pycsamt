# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""Tests for the Aether ``.oso`` reader (synthetic files)."""

from __future__ import annotations

import struct
from datetime import datetime
from pathlib import Path

import numpy as np
import pytest

from pycsamt.exceptions import FileHandlingError
from pycsamt.ts import read_oso, read_oso_header, read_ts, sniff_format
from pycsamt.ts.oso import HEADER_BYTES, is_oso


def _write_oso(path: Path, data: np.ndarray, *, fs: int = 4000,
               nch: int = 4, magic: bytes = b"OTS>",
               extra: bytes = b"") -> Path:
    """Write a file in the inferred ``.oso`` layout."""
    h = bytearray(HEADER_BYTES)
    h[0:4] = magic
    struct.pack_into("<H", h, 8, nch)
    h[0x3A:0x41] = b"1804234"
    struct.pack_into("<I", h, 0x42, fs)
    struct.pack_into("<I", h, 0x46, 1_200_000)
    for off, val in ((0x206, 40.0), (0x21A, 114.0), (0x226, 40.0),
                     (0x23A, 204.0), (0x27A, 114.0), (0x29A, 204.0)):
        struct.pack_into("<f", h, off, val)
    h[0x26A:0x26D] = b"107"
    h[0x28A:0x28D] = b"108"
    path.write_bytes(bytes(h) + data.astype("<f4").tobytes() + extra)
    return path


@pytest.fixture
def frames():
    return np.arange(40, dtype=float).reshape(10, 4)


def test_header_and_read(tmp_path, frames):
    p = _write_oso(tmp_path / "L1P800_1_20260310093000.oso", frames,
                   extra=b"\0\0")  # truncated trailing frame
    h = read_oso_header(p)
    assert h.n_channels == 4 and h.sampling_rate == 4000.0
    assert h.n_samples == 10 and h.serial == "1804234"
    assert h.duration_s == pytest.approx(1200.0)
    assert h.start == datetime(2026, 3, 10, 9, 30, 0)
    ch = {c["id"]: c for c in h.channels}
    assert ch["EX"]["dipole_m"] == pytest.approx(40.0)
    assert ch["EY"]["azimuth_deg"] == pytest.approx(204.0)
    assert ch["HX"]["sensor"] == "107" and ch["HY"]["sensor"] == "108"
    assert np.isnan(ch["HX"]["dipole_m"])

    ts = read_oso(p, station="S1")
    assert ts.channels() == ["EX", "EY", "HX", "HY"]
    assert ts.dt == pytest.approx(1 / 4000)
    np.testing.assert_array_equal(ts.get("HX"), frames[:, 2])
    assert ts.dipole == {"EX": 40.0, "EY": 40.0}
    assert ts.sensor == {"HX": "107", "HY": "108"}
    assert ts.start == "2026-03-10 09:30:00"
    assert ts.meta["calibrated"] is False


def test_sniff_and_dispatch(tmp_path, frames):
    p = _write_oso(tmp_path / "rec.oso", frames)
    assert is_oso(p) and not is_oso(tmp_path / "none.oso")
    assert sniff_format(p) == "oso"
    ts = read_ts(p)
    assert ts.meta["format"] == "oso"
    assert read_oso_header(p).start is None  # no time stamp


def test_start_count(tmp_path, frames):
    p = _write_oso(tmp_path / "r.oso", frames)
    ts = read_oso(p, start=3, count=4)
    np.testing.assert_array_equal(ts.get("EX"), frames[3:7, 0])
    assert read_oso(p, start=8, count=50).get("EY").size == 2
    with pytest.raises(ValueError):
        read_oso(p, start=10)
    with pytest.raises(ValueError):
        read_oso(p, start=-1)
    with pytest.raises(ValueError):
        read_oso(p, count=0)


@pytest.mark.parametrize("kw, n", [({"magic": b"XXXX"}, 10),
                                   ({"nch": 5}, 10),
                                   ({"fs": 0}, 10),
                                   ({}, 0)])
def test_invalid_files(tmp_path, kw, n):
    p = _write_oso(tmp_path / "bad.oso", np.zeros((n, 4)), **kw)
    with pytest.raises(FileHandlingError):
        read_oso_header(p)


def test_short_and_missing(tmp_path):
    p = tmp_path / "short.oso"
    p.write_bytes(b"OTS>" + bytes(100))
    with pytest.raises(FileHandlingError):
        read_oso_header(p)
    with pytest.raises(FileHandlingError):
        read_oso_header(tmp_path / "missing.oso")
