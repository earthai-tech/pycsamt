# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""Tests for QCController (Phase 3 desktop) — no Qt required."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest

from pycsamt.app.desktop.controllers.qc_controller import (
    QCController,
    _annotate_empty,
    _style_all_axes,
    _style_ax,
    describe_plot,
)

_EDI_DIR = Path(__file__).resolve().parents[3] / "data" / "3edis"
_HAS_EDIS = _EDI_DIR.exists() and any(_EDI_DIR.glob("*.edi"))


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


@pytest.fixture(scope="module")
def real_sites():
    if not _HAS_EDIS:
        pytest.skip("data/3edis fixture EDIs not available")
    from pycsamt.app.desktop.controllers.data_controller import (
        DataController,
    )

    paths = sorted(_EDI_DIR.glob("*.edi"))
    dc = DataController()
    return dc.load(paths)


# ── describe_plot ────────────────────────────────────────────────────────────


def test_describe_plot_known_name():
    text = describe_plot("plot_qc_quicklook")
    assert "overview" in text.lower() or "coverage" in text.lower()


def test_describe_plot_unknown_name_falls_back():
    text = describe_plot("not_a_real_fn")
    assert text == "Render this QC diagnostic plot."


# ── module-level style helpers ───────────────────────────────────────────────


def test_style_ax_dark_and_light_do_not_raise():
    fig, ax = plt.subplots()
    _style_ax(ax, dark=True)
    _style_ax(ax, dark=False)


def test_annotate_empty_adds_text():
    fig, ax = plt.subplots()
    _annotate_empty(ax, "hello")
    texts = [t.get_text() for t in ax.texts]
    assert "hello" in texts


def test_style_all_axes_handles_multi_axes_figure():
    fig, axes = plt.subplots(1, 2)
    _style_all_axes(fig, dark=True)  # must not raise


# ── Construction / set_sites / clear ─────────────────────────────────────────


def test_creates_with_dark_default():
    ctrl = QCController()
    assert ctrl.dark is True


def test_set_sites_stores_object():
    ctrl = QCController()
    sentinel = object()
    ctrl.set_sites(sentinel)
    assert ctrl._sites is sentinel


def test_clear_resets_sites():
    ctrl = QCController()
    ctrl.set_sites(object())
    ctrl.clear()
    assert ctrl._sites is None


# ── filter_sites ─────────────────────────────────────────────────────────────


def test_filter_sites_noop_when_no_sites():
    ctrl = QCController()
    ctrl.filter_sites(["S01"])  # must not raise
    assert ctrl._sites is None


def test_filter_sites_noop_when_empty_ids(real_sites):
    ctrl = QCController()
    ctrl.set_sites(real_sites)
    ctrl.filter_sites([])
    assert ctrl._sites is real_sites


def test_filter_sites_restricts_to_selected_station(real_sites):
    ctrl = QCController()
    ctrl.set_sites(real_sites)
    all_stations = [ed.station for ed in real_sites.as_list()]
    ctrl.filter_sites(all_stations[:1])  # must not raise
    assert ctrl._sites is not None


# ── draw — guard branches ────────────────────────────────────────────────────


def test_draw_no_sites_annotates_and_returns_none():
    ctrl = QCController()
    fig = plt.figure()
    result = ctrl.draw("plot_snr_hist", True, fig)
    assert result is None
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    assert any("Load survey data first" in t for t in texts)


def test_draw_unknown_function_annotates_and_returns_none(real_sites):
    ctrl = QCController()
    ctrl.set_sites(real_sites)
    fig = plt.figure()
    result = ctrl.draw("not_a_real_emtools_fn", True, fig)
    assert result is None
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    assert any("Function not found" in t for t in texts)


def test_draw_figsize_resizes_figure(real_sites):
    ctrl = QCController()
    ctrl.set_sites(real_sites)
    fig = plt.figure(figsize=(4, 4))
    ctrl.draw("plot_snr_hist", True, fig, figsize=(6.0, 3.0))
    assert fig.get_size_inches() == pytest.approx([6.0, 3.0])


# ── draw — real functions, has_ax=True ───────────────────────────────────────


@pytest.mark.parametrize(
    "fn_name",
    ["plot_snr_hist", "plot_coverage", "plot_coverage_quality_heatmap"],
)
def test_draw_has_ax_true_real_function(real_sites, fn_name):
    ctrl = QCController()
    ctrl.set_sites(real_sites)
    fig = plt.figure()
    result = ctrl.draw(fn_name, True, fig)
    assert result is None
    assert len(fig.axes) >= 1


# ── draw — real functions, has_ax=False ──────────────────────────────────────


def test_draw_has_ax_false_returns_new_figure(real_sites):
    ctrl = QCController()
    ctrl.set_sites(real_sites)
    fig = plt.figure()
    result = ctrl.draw("plot_qc_quicklook", False, fig)
    assert result is not None
    assert hasattr(result, "get_axes")
    assert len(result.axes) >= 1


# ── draw — special dispatchers ───────────────────────────────────────────────


def test_draw_special_dispatcher_polar_coverage(real_sites):
    ctrl = QCController()
    ctrl.set_sites(real_sites)
    fig = plt.figure()
    result = ctrl.draw("plot_polar_coverage", True, fig)
    assert result is None
    assert len(fig.axes) == 1


def test_draw_special_dispatcher_ss_radar(real_sites):
    ctrl = QCController()
    ctrl.set_sites(real_sites)
    fig = plt.figure()
    result = ctrl.draw("plot_ss_radar", True, fig)
    assert result is None
    assert len(fig.axes) == 1


# ── draw — exception path ────────────────────────────────────────────────────


def test_draw_exception_path_annotates_error(real_sites, monkeypatch):
    import pycsamt.emtools as et

    def _boom(*args, **kwargs):
        raise RuntimeError("synthetic failure")

    monkeypatch.setattr(et, "plot_snr_hist", _boom)

    ctrl = QCController()
    ctrl.set_sites(real_sites)
    fig = plt.figure()
    result = ctrl.draw("plot_snr_hist", True, fig)
    assert result is None
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    assert any(
        "plot_snr_hist error" in t and "synthetic failure" in t for t in texts
    )


# ── _call_figure_fn helper ───────────────────────────────────────────────────


def test_call_figure_fn_returns_figure_object(real_sites):
    import pycsamt.emtools as et

    ctrl = QCController()
    ctrl.set_sites(real_sites)
    fn = getattr(et, "plot_qc_quicklook")
    result = ctrl._call_figure_fn(fn)
    assert result is not None
    assert hasattr(result, "get_axes")


def test_call_figure_fn_returns_none_when_no_figure_produced(real_sites):
    ctrl = QCController()
    ctrl.set_sites(real_sites)

    def _no_fig(*args, **kwargs):
        return None

    result = ctrl._call_figure_fn(_no_fig)
    assert result is None
