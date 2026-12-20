# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""Tests for DataController (Phase 2/3 desktop) — no Qt required."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from pycsamt.app.desktop.controllers.data_controller import (
    DataController,
)

_EDI_DIR = Path(__file__).resolve().parents[3] / "data" / "3edis"
_EDI_PATHS = sorted(_EDI_DIR.glob("*.edi")) if _EDI_DIR.exists() else []
_HAS_EDIS = bool(_EDI_PATHS)

pytestmark = pytest.mark.skipif(
    not _HAS_EDIS, reason="data/3edis fixture EDIs not available"
)

# ── Construction / empty state ──────────────────────────────────────────────


def test_creates_empty():
    ctrl = DataController()
    assert ctrl.is_loaded() is False
    assert ctrl.sites is None


def test_dataframe_empty_before_load():
    ctrl = DataController()
    df = ctrl.dataframe
    assert isinstance(df, pd.DataFrame)
    assert df.empty
    assert list(df.columns) == DataController.STATION_COLUMNS


def test_station_coords_empty_before_load():
    ctrl = DataController()
    coords = ctrl.station_coords()
    assert isinstance(coords, pd.DataFrame)
    assert coords.empty


def test_filter_by_ids_empty_before_load():
    ctrl = DataController()
    sub = ctrl.filter_by_ids(["S01"])
    assert isinstance(sub, pd.DataFrame)
    assert sub.empty


# ── load() with real EDI data ───────────────────────────────────────────────


def test_load_returns_sites_and_marks_loaded():
    ctrl = DataController()
    sites = ctrl.load(_EDI_PATHS)
    assert sites is not None
    assert ctrl.is_loaded() is True
    assert ctrl.sites is sites


def test_load_builds_nonempty_dataframe():
    ctrl = DataController()
    ctrl.load(_EDI_PATHS)
    df = ctrl.dataframe
    assert isinstance(df, pd.DataFrame)
    assert not df.empty
    assert len(df) == len(_EDI_PATHS)
    assert list(df.columns) == DataController.STATION_COLUMNS


def test_load_dataframe_is_a_copy():
    ctrl = DataController()
    ctrl.load(_EDI_PATHS)
    df1 = ctrl.dataframe
    df1.loc[0, "ID"] = "MUTATED"
    df2 = ctrl.dataframe
    assert df2.loc[0, "ID"] != "MUTATED"


def test_load_progress_callback_invoked_with_ints():
    seen: list[int] = []
    ctrl = DataController(progress_callback=seen.append)
    ctrl.load(_EDI_PATHS)
    assert seen, "progress callback was never called"
    assert all(isinstance(v, int) for v in seen)
    assert seen[-1] == 100
    assert seen == sorted(seen)


def test_load_with_path_to_line_populates_line_column():
    ctrl = DataController()
    path_to_line = {str(p): "LINE-1" for p in _EDI_PATHS}
    ctrl.load(_EDI_PATHS, path_to_line=path_to_line)
    df = ctrl.dataframe
    assert (df["Line"] == "LINE-1").all()


def test_load_without_path_to_line_defaults_to_dash():
    ctrl = DataController()
    ctrl.load(_EDI_PATHS)
    df = ctrl.dataframe
    assert (df["Line"] == "—").all()


# ── filter_by_ids ────────────────────────────────────────────────────────────


def test_filter_by_ids_subset():
    ctrl = DataController()
    ctrl.load(_EDI_PATHS)
    all_ids = ctrl.dataframe["ID"].tolist()
    sub = ctrl.filter_by_ids(all_ids[:1])
    assert len(sub) == 1
    assert sub.iloc[0]["ID"] == all_ids[0]


def test_filter_by_ids_superset_returns_all_known():
    ctrl = DataController()
    ctrl.load(_EDI_PATHS)
    all_ids = ctrl.dataframe["ID"].tolist()
    sub = ctrl.filter_by_ids(all_ids + ["NOT_A_REAL_STATION"])
    assert len(sub) == len(all_ids)


def test_filter_by_ids_empty_list_returns_empty():
    ctrl = DataController()
    ctrl.load(_EDI_PATHS)
    sub = ctrl.filter_by_ids([])
    assert sub.empty


def test_filter_by_ids_unknown_id_returns_empty():
    ctrl = DataController()
    ctrl.load(_EDI_PATHS)
    sub = ctrl.filter_by_ids(["DOES_NOT_EXIST"])
    assert sub.empty


# ── station_coords ───────────────────────────────────────────────────────────


def test_station_coords_shape():
    ctrl = DataController()
    ctrl.load(_EDI_PATHS)
    coords = ctrl.station_coords()
    assert list(coords.columns) == ["ID", "Latitude", "Longitude"]
    assert len(coords) <= len(_EDI_PATHS)
