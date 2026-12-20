# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""Tests for SettingsController (Phase 2/3 desktop) — no Qt required.

SettingsController mediates a handful of module-level PYCSAMT_* API
singletons.  Since those singletons are process-global, every test resets
them to package defaults before *and* after running so no state leaks into
other test files in the suite.
"""

from __future__ import annotations

import json

import pytest

from pycsamt.app.desktop.controllers.settings_controller import (
    SettingsController,
)


@pytest.fixture(autouse=True)
def reset_singletons():
    ctrl = SettingsController()
    ctrl.reset_all()
    yield
    ctrl.reset_all()


# ── snapshot ─────────────────────────────────────────────────────────────────


def test_snapshot_returns_expected_top_level_keys():
    ctrl = SettingsController()
    snap = ctrl.snapshot()
    assert isinstance(snap, dict)
    for key in ("view_controls", "station", "section", "topography"):
        assert key in snap


def test_snapshot_is_json_serialisable():
    ctrl = SettingsController()
    snap = ctrl.snapshot()
    json.dumps(snap)  # must not raise


# ── apply_view_controls ──────────────────────────────────────────────────────


def test_apply_view_controls_changes_snapshot():
    ctrl = SettingsController()
    before = ctrl.snapshot()["view_controls"]["rho_view"]
    new_val = "linear" if before != "linear" else "log10"
    ctrl.apply_view_controls(rho_view=new_val)
    after = ctrl.snapshot()["view_controls"]["rho_view"]
    assert after == new_val
    assert after != before


def test_apply_view_controls_partial_kwargs_only_changes_given_keys():
    ctrl = SettingsController()
    before = ctrl.snapshot()["view_controls"]
    ctrl.apply_view_controls(phase_wrap=not before["phase_wrap"])
    after = ctrl.snapshot()["view_controls"]
    assert after["phase_wrap"] != before["phase_wrap"]
    assert after["rho_view"] == before["rho_view"]
    assert after["x_view"] == before["x_view"]


def test_apply_view_controls_phase_range():
    ctrl = SettingsController()
    ctrl.apply_view_controls(phase_range=[-90.0, 270.0])
    after = ctrl.snapshot()["view_controls"]["phase_range"]
    assert list(after) == [-90.0, 270.0]


# ── apply_station ────────────────────────────────────────────────────────────


def test_apply_station_changes_snapshot():
    ctrl = SettingsController()
    ctrl.apply_station(
        side="bottom",
        show_markers=False,
        marker_symbol="o",
        marker_size=50.0,
        marker_offset=1.1,
        max_labels=5,
    )
    after = ctrl.snapshot()["station"]
    assert after == {
        "side": "bottom",
        "show_markers": False,
        "marker_symbol": "o",
        "marker_size": 50.0,
        "marker_offset": 1.1,
        "max_labels": 5,
    }


# ── apply_section ─────────────────────────────────────────────────────────────


def test_apply_section_changes_snapshot():
    ctrl = SettingsController()
    before = ctrl.snapshot()["section"]["y_direction"]
    new_val = "up" if before != "up" else "down"
    ctrl.apply_section(y_direction=new_val)
    after = ctrl.snapshot()["section"]
    assert after["y_direction"] == new_val


# ── apply_topography ──────────────────────────────────────────────────────────


def test_apply_topography_changes_snapshot():
    ctrl = SettingsController()
    ctrl.apply_topography(enabled=True, exaggeration=3.5, marker_pad=0.05)
    after = ctrl.snapshot()["topography"]
    assert after == {
        "enabled": True,
        "exaggeration": 3.5,
        "marker_pad": 0.05,
    }


# ── restore ──────────────────────────────────────────────────────────────────


def test_restore_round_trip_preserves_snapshot():
    ctrl = SettingsController()
    ctrl.apply_view_controls(rho_view="linear")
    ctrl.apply_station(max_labels=3)
    ctrl.apply_topography(enabled=True)
    snap = ctrl.snapshot()

    # Mutate state further, then restore the earlier snapshot.
    ctrl.apply_view_controls(rho_view="log10")
    ctrl.apply_station(max_labels=99)
    ctrl.apply_topography(enabled=False)
    assert ctrl.snapshot() != snap

    ctrl.restore(snap)
    assert ctrl.snapshot() == snap


def test_restore_ignores_missing_keys():
    ctrl = SettingsController()
    before = ctrl.snapshot()
    ctrl.restore({})  # no keys — must not raise, no changes
    assert ctrl.snapshot() == before


# ── reset_tab / reset_all ────────────────────────────────────────────────────


@pytest.mark.parametrize(
    "tab",
    ["view_controls", "pseudosections", "topography", "display", "interpretation"],
)
def test_reset_tab_valid_names_do_not_raise(tab):
    ctrl = SettingsController()
    ctrl.reset_tab(tab)  # must not raise


def test_reset_tab_unknown_name_is_a_noop():
    ctrl = SettingsController()
    before = ctrl.snapshot()
    ctrl.reset_tab("not-a-real-tab")
    assert ctrl.snapshot() == before


def test_reset_tab_view_controls_restores_default():
    ctrl = SettingsController()
    ctrl.apply_view_controls(rho_view="linear")
    assert ctrl.snapshot()["view_controls"]["rho_view"] == "linear"
    ctrl.reset_tab("view_controls")
    assert ctrl.snapshot()["view_controls"]["rho_view"] != "linear"


def test_reset_tab_pseudosections_restores_station_and_section_defaults():
    ctrl = SettingsController()
    ctrl.apply_station(max_labels=1)
    ctrl.apply_section(y_direction="up")
    ctrl.reset_tab("pseudosections")
    after = ctrl.snapshot()
    assert after["station"]["max_labels"] != 1


def test_reset_tab_topography_restores_default():
    ctrl = SettingsController()
    ctrl.apply_topography(enabled=True, exaggeration=9.0)
    ctrl.reset_tab("topography")
    after = ctrl.snapshot()["topography"]
    assert after["enabled"] is False
    assert after["exaggeration"] == 1.0


def test_reset_all_resets_every_tab():
    ctrl = SettingsController()
    ctrl.apply_view_controls(rho_view="linear")
    ctrl.apply_topography(enabled=True)
    ctrl.apply_station(max_labels=1)
    ctrl.reset_all()
    after = ctrl.snapshot()
    assert after["view_controls"]["rho_view"] != "linear"
    assert after["topography"]["enabled"] is False
    assert after["station"]["max_labels"] != 1


# ── save / load persistence ──────────────────────────────────────────────────


def test_save_and_load_round_trip(tmp_path):
    path = tmp_path / "settings.json"
    ctrl = SettingsController()
    ctrl.apply_view_controls(rho_view="linear")
    ctrl.apply_topography(enabled=True, exaggeration=2.0)
    snap_before = ctrl.snapshot()

    ctrl.save(path)
    assert path.exists()

    ctrl2 = SettingsController()
    ctrl2.reset_all()
    ok = ctrl2.load(path)
    assert ok is True
    assert ctrl2.snapshot() == snap_before


def test_load_returns_false_when_file_missing(tmp_path):
    ctrl = SettingsController()
    ok = ctrl.load(tmp_path / "does-not-exist.json")
    assert ok is False


def test_load_returns_false_on_corrupt_json(tmp_path):
    path = tmp_path / "bad.json"
    path.write_text("{not valid json", encoding="utf-8")
    ctrl = SettingsController()
    ok = ctrl.load(path)
    assert ok is False


def test_save_default_path_uses_settings_path_constant(tmp_path, monkeypatch):
    # Redirect the class-level default so this test never touches the real
    # ~/.pycsamt/settings.json.
    fake_path = tmp_path / "settings.json"
    monkeypatch.setattr(SettingsController, "SETTINGS_PATH", fake_path)
    ctrl = SettingsController()
    ctrl.save()
    assert fake_path.exists()
    ok = ctrl.load()
    assert ok is True
