# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""Tests for TDEMController (Phase 3 desktop) — no Qt required.

Uses the bundled real TDEM survey folder ``data/TEMAVG/JIANGSU``.  That
dataset has AVG/Z/LOG files but no coordinate rows, so map-style plot
classes (PlotSurveyMap, PlotElevationProfile) are used here to exercise the
error-annotation branch of ``draw()`` with a genuine, reproducible failure
rather than an injected one.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest

from pycsamt.app.desktop.controllers.tdem_controller import TDEMController

_TDEM_DIR = Path(__file__).resolve().parents[3] / "data" / "TEMAVG" / "JIANGSU"
_HAS_TDEM = _TDEM_DIR.exists()

pytestmark = pytest.mark.skipif(
    not _HAS_TDEM, reason="data/TEMAVG/JIANGSU fixture not available"
)


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


@pytest.fixture(scope="module")
def loaded_ctrl():
    ctrl = TDEMController()
    ok = ctrl.load_folder(str(_TDEM_DIR))
    if not ok:
        pytest.skip("TDEM fixture folder failed to load a survey")
    return ctrl


# ── Construction / is_loaded ─────────────────────────────────────────────────


def test_fresh_controller_not_loaded():
    ctrl = TDEMController()
    assert ctrl.is_loaded() is False
    assert ctrl.summary == ""


# ── load_folder ──────────────────────────────────────────────────────────────


def test_load_folder_returns_bool_and_reports_progress():
    ctrl = TDEMController()
    progress = []
    ok = ctrl.load_folder(str(_TDEM_DIR), progress.append)
    assert isinstance(ok, bool)
    assert progress, "progress_cb was never called"
    assert progress[0] <= progress[-1]
    assert ctrl.is_loaded() is ok


def test_load_folder_without_progress_cb_does_not_raise():
    ctrl = TDEMController()
    ctrl.load_folder(str(_TDEM_DIR))  # progress_cb=None — must not raise


def test_load_folder_builds_nonempty_summary(loaded_ctrl):
    assert isinstance(loaded_ctrl.summary, str)
    assert loaded_ctrl.summary != ""
    assert "Folder:" in loaded_ctrl.summary


def test_load_folder_on_bogus_path_reports_error(tmp_path):
    ctrl = TDEMController()
    ok = ctrl.load_folder(str(tmp_path))  # empty dir, no TDEM files
    assert isinstance(ok, bool)
    assert ctrl.is_loaded() is ok
    assert isinstance(ctrl.summary, str)
    assert ctrl.summary != ""


# ── draw — guard branches ────────────────────────────────────────────────────


def test_draw_before_load_annotates_and_returns_none():
    ctrl = TDEMController()
    fig = plt.figure()
    result = ctrl.draw("PlotDecayCurve", True, "soundings", fig)
    assert result is None
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    assert any("Load TDEM data first" in t for t in texts)


def test_draw_unknown_class_annotates_and_returns_none(loaded_ctrl):
    fig = plt.figure()
    result = loaded_ctrl.draw("NotARealPlotClass", True, "survey", fig)
    assert result is None
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    assert any("Class not found" in t for t in texts)


# ── draw — real classes ──────────────────────────────────────────────────────


@pytest.mark.parametrize(
    "class_name,data_key",
    [
        ("PlotDecayCurve", "soundings"),
        ("PlotTEMAVGSection", "survey"),
        ("PlotTEMZSection", "survey"),
        ("PlotGateProfile", "survey"),
    ],
)
def test_draw_has_ax_true_real_classes(loaded_ctrl, class_name, data_key):
    fig = plt.figure()
    result = loaded_ctrl.draw(class_name, True, data_key, fig)
    assert result is None
    assert len(fig.axes) >= 1


@pytest.mark.parametrize(
    "class_name,data_key",
    [
        ("PlotTransformedRho", "soundings"),
        ("PlotTEMDashboard", "dashboard"),
    ],
)
def test_draw_has_ax_false_real_classes(loaded_ctrl, class_name, data_key):
    fig = plt.figure()
    result = loaded_ctrl.draw(class_name, False, data_key, fig)
    assert result is not None
    assert hasattr(result, "get_axes")


def test_draw_survey_map_no_coords_hits_error_branch(loaded_ctrl):
    # This JIANGSU fixture carries no coordinate rows, so PlotSurveyMap
    # genuinely raises inside cls(data).plot() — exercising draw()'s
    # except-branch with a real (not injected) failure.
    fig = plt.figure()
    result = loaded_ctrl.draw("PlotSurveyMap", True, "survey", fig)
    assert result is None
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    assert any("PlotSurveyMap error" in t for t in texts)


def test_draw_survey_overview_no_figure_produced(loaded_ctrl):
    # PlotSurveyOverview(survey).plot() opens no new matplotlib figure on
    # this coordinate-less fixture, exercising the "No figure produced"
    # branch of draw().
    fig = plt.figure()
    result = loaded_ctrl.draw("PlotSurveyOverview", False, "survey", fig)
    assert result is None
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    assert any("No figure produced" in t for t in texts)


# ── draw — exception path (injected) ─────────────────────────────────────────


def test_draw_exception_path_annotates_error(loaded_ctrl, monkeypatch):
    import pycsamt.tdem as tdem

    class _Boom:
        def __init__(self, *a, **kw):
            raise RuntimeError("synthetic tdem failure")

    monkeypatch.setattr(tdem, "PlotDecayCurve", _Boom)
    fig = plt.figure()
    result = loaded_ctrl.draw("PlotDecayCurve", True, "soundings", fig)
    assert result is None
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    assert any(
        "PlotDecayCurve error" in t and "synthetic tdem failure" in t
        for t in texts
    )


# ── _call_figure_cls helper ──────────────────────────────────────────────────


def test_call_figure_cls_returns_none_on_exception(loaded_ctrl):
    class _AlwaysFails:
        def __init__(self, *a, **kw):
            pass

        def plot(self):
            raise RuntimeError("boom")

    result = loaded_ctrl._call_figure_cls(_AlwaysFails, loaded_ctrl._soundings)
    assert result is None
