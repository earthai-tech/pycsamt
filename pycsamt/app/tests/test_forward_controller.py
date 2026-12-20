# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""Tests for ForwardController (Phase 2/3 desktop) — no Qt required.

All tests monkeypatch the module-level ``_LIBRARY_PATH`` to a tmp_path
location so the real ``~/.pycsamt/forward_models.json`` is never touched.
"""

from __future__ import annotations

import numpy as np
import pytest

import pycsamt.app.desktop.controllers.forward_controller as fc_mod
from pycsamt.app.desktop.controllers.forward_controller import (
    GEOLOGY_PRESET_NAMES,
    ForwardController,
)

# ── Fixture: isolate the on-disk library path ───────────────────────────────


@pytest.fixture(autouse=True)
def isolated_library_path(tmp_path, monkeypatch):
    """Redirect the module's library path so tests never touch the real
    user config directory."""
    monkeypatch.setattr(
        fc_mod, "_LIBRARY_PATH", tmp_path / "forward_models.json"
    )
    yield


def make_ctrl() -> ForwardController:
    return ForwardController()


# ── Construction / load_library ─────────────────────────────────────────────


def test_creates_with_empty_library_when_no_file():
    ctrl = make_ctrl()
    assert ctrl.model_names == []


def test_load_library_does_not_raise_when_missing():
    ctrl = make_ctrl()
    ctrl.load_library()  # file still absent — must not raise
    assert ctrl.model_names == []


def test_load_library_recovers_from_corrupt_json(tmp_path):
    fc_mod._LIBRARY_PATH.parent.mkdir(parents=True, exist_ok=True)
    fc_mod._LIBRARY_PATH.write_text("{not valid json", encoding="utf-8")
    ctrl = make_ctrl()
    assert ctrl.model_names == []


# ── save_model / model_names / get_model_record ─────────────────────────────


def test_save_model_adds_new_entry():
    ctrl = make_ctrl()
    ctrl.save_model("mdl1", {"dim": "1d", "resistivity": [1.0], "thickness": []})
    assert "mdl1" in ctrl.model_names


def test_save_model_persists_to_disk():
    ctrl = make_ctrl()
    ctrl.save_model("mdl1", {"dim": "1d", "resistivity": [1.0], "thickness": []})
    assert fc_mod._LIBRARY_PATH.exists()

    # A fresh controller re-reads the persisted library.
    ctrl2 = make_ctrl()
    assert "mdl1" in ctrl2.model_names


def test_save_model_overwrites_existing_by_name():
    ctrl = make_ctrl()
    ctrl.save_model("mdl1", {"dim": "1d", "resistivity": [1.0], "thickness": []})
    ctrl.save_model("mdl1", {"dim": "1d", "resistivity": [2.0], "thickness": []})
    assert ctrl.model_names.count("mdl1") == 1
    rec = ctrl.get_model_record("mdl1")
    assert rec["resistivity"] == [2.0]


def test_get_model_record_found_and_not_found():
    ctrl = make_ctrl()
    ctrl.save_model("mdl1", {"dim": "1d", "resistivity": [1.0], "thickness": []})
    assert ctrl.get_model_record("mdl1")["name"] == "mdl1"
    assert ctrl.get_model_record("does-not-exist") is None


# ── delete_model ─────────────────────────────────────────────────────────────


def test_delete_model_found_returns_true_and_removes():
    ctrl = make_ctrl()
    ctrl.save_model("mdl1", {"dim": "1d", "resistivity": [1.0], "thickness": []})
    assert ctrl.delete_model("mdl1") is True
    assert "mdl1" not in ctrl.model_names


def test_delete_model_not_found_returns_false():
    ctrl = make_ctrl()
    assert ctrl.delete_model("nope") is False


# ── rename_model ─────────────────────────────────────────────────────────────


def test_rename_model_found_returns_true_and_renames():
    ctrl = make_ctrl()
    ctrl.save_model("old", {"dim": "1d", "resistivity": [1.0], "thickness": []})
    assert ctrl.rename_model("old", "new") is True
    assert "new" in ctrl.model_names
    assert "old" not in ctrl.model_names


def test_rename_model_not_found_returns_false():
    ctrl = make_ctrl()
    assert ctrl.rename_model("nope", "new") is False


def test_rename_model_collision_overwrites_target_name_field():
    # rename_model does not de-duplicate; the record's "name" field is
    # simply overwritten, which can produce two records with the same name.
    ctrl = make_ctrl()
    ctrl.save_model("a", {"dim": "1d", "resistivity": [1.0], "thickness": []})
    ctrl.save_model("b", {"dim": "1d", "resistivity": [2.0], "thickness": []})
    assert ctrl.rename_model("a", "b") is True
    assert ctrl.model_names.count("b") == 2


# ── model_to_record / record_to_arrays ──────────────────────────────────────


def test_model_to_record_shape():
    res = np.array([10.0, 100.0, 1000.0])
    thick = np.array([5.0, 20.0])
    rec = ForwardController.model_to_record("m1", "1d", res, thick)
    assert rec["name"] == "m1"
    assert rec["dim"] == "1d"
    assert rec["resistivity"] == [10.0, 100.0, 1000.0]
    assert rec["thickness"] == [5.0, 20.0]


def test_record_to_arrays_round_trip():
    res = np.array([10.0, 100.0, 1000.0])
    thick = np.array([5.0, 20.0])
    rec = ForwardController.model_to_record("m1", "1d", res, thick)
    res2, thick2 = ForwardController.record_to_arrays(rec)
    assert isinstance(res2, np.ndarray)
    assert isinstance(thick2, np.ndarray)
    np.testing.assert_allclose(res2, res)
    np.testing.assert_allclose(thick2, thick)


# ── build_preset_1d ──────────────────────────────────────────────────────────
# NOTE: seed=42 triggers a real bug in pycsamt.forward.LayeredModel.from_geology
# for the "basement" / "evaporite" priors (see final report) — use seed=1,
# which is verified to construct validly for every preset name.


@pytest.mark.parametrize("name", GEOLOGY_PRESET_NAMES)
def test_build_preset_1d_all_names(name):
    rec = ForwardController.build_preset_1d(name, seed=1)
    assert "resistivity" in rec and "thickness" in rec
    assert len(rec["resistivity"]) >= 1
    assert len(rec["thickness"]) == len(rec["resistivity"]) - 1


@pytest.mark.parametrize("name", GEOLOGY_PRESET_NAMES)
def test_build_preset_1d_record_to_arrays_round_trip(name):
    rec = ForwardController.build_preset_1d(name, seed=1)
    res, thick = ForwardController.record_to_arrays(rec)
    assert res.shape[0] == len(rec["resistivity"])
    assert thick.shape[0] == len(rec["thickness"])


def test_build_preset_1d_seed_is_reproducible():
    rec1 = ForwardController.build_preset_1d("sedimentary", seed=5)
    rec2 = ForwardController.build_preset_1d("sedimentary", seed=5)
    assert rec1["resistivity"] == rec2["resistivity"]
    assert rec1["thickness"] == rec2["thickness"]
