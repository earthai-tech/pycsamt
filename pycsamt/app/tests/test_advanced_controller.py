# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""
Coverage top-up for advanced_controller.py.

``test_advanced_tools.py`` already exercises AdvancedController.draw()
across the whole plot catalogue (with real WILLY/TIPPER data),
ConversionController's AVG/J/Spectra run() paths, and the no-data
branches of TopoPreviewController / ConversionController's plot methods.
This file targets what that baseline (~64%) does NOT reach:

* draw()'s TypeError-kwarg-fallback, "no figure produced", and generic
  error-annotation branches (needs monkeypatched emtools functions —
  the real catalogue never raises with the fixtures used elsewhere).
* _draw_atom_psection()'s error branch.
* TopoPreviewController.plot_elevation_profile() with real data (never
  called with sites elsewhere) and all three plot methods' "no data
  available" / exception branches.
* TopoPreviewController.get_stats()'s partial-branch paths.
* ConversionController._write_collection(), the small pure-function
  helpers (_freq_order, _split_labels, _jedi_transform_kwargs,
  _core_config_kwargs, _as_int_or_none), and the _avg_source() missing
  utm_zone/epsg ValueError branch.
* ConversionController.plot_impedance_curves() / plot_station_map()
  *with* a real result (existing tests only cover the no-result branch).
* build_stats()'s tipper/lat-lon-elev sub-branches and its outer
  except-pass branch.
* DimModelWorker / ConversionWorker construction and their run() bodies
  (called directly/synchronously — see note below).

Qt note
-------
QThread.run() is a plain Python method; calling it directly (without
.start()) executes the body on the calling thread with no event-loop
involvement, so it's safe to call synchronously here for coverage of
DimModelWorker.run() / ConversionWorker.run() without spinning up real
Qt threading.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest

from pycsamt.app.desktop.controllers.advanced_controller import (
    AdvancedController,
    ConversionController,
    ConversionWorker,
    DimModelWorker,
    TopoPreviewController,
    describe_advanced_plot,
)

_ROOT = Path(__file__).resolve().parents[3]  # pycsamt/
_EDI_DIR = _ROOT / "data" / "3edis"
_HAS_EDIS = _EDI_DIR.exists() and any(_EDI_DIR.glob("*.edi"))
_K1_AVG = _ROOT / "data" / "avg" / "K1.AVG"
_K1_STN = _ROOT / "data" / "avg" / "K1.stn"
_HAS_K1 = _K1_AVG.exists() and _K1_STN.exists()


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


@pytest.fixture(scope="session")
def edi_sites():
    if not _HAS_EDIS:
        pytest.skip("data/3edis not available")
    from pycsamt.agents import MTLoaderAgent

    r = MTLoaderAgent().execute({"path": str(_EDI_DIR)})
    if getattr(r, "status", None) != "success":
        pytest.skip("MTLoaderAgent could not load data/3edis")
    return r["sites"]


@pytest.fixture(scope="session")
def k1_collection():
    """Real AVG->EDI conversion result (47 stations) for plot/stats tests."""
    if not _HAS_K1:
        pytest.skip("data/avg/K1.AVG or K1.stn not available")
    conv = ConversionController()
    conv.set_source("AVG -> EDI", str(_K1_AVG))
    collection, failures = conv.run(
        {
            "freq_order": "descending",
            "stn_path": str(_K1_STN),
            "utm_zone": "49N",
            "convert_stn_coords": True,
        }
    )
    return collection, failures


def _fig():
    return plt.figure(figsize=(6, 4))


def _break_tight_layout(fig):
    """Force fig.tight_layout() to raise so the surrounding except is hit."""

    def _raise(*a, **k):
        raise RuntimeError("synthetic tight_layout failure")

    fig.tight_layout = _raise


# ── describe_advanced_plot ────────────────────────────────────────────────────


def test_describe_advanced_plot_known_key():
    text = describe_advanced_plot("plot_strike_rose")
    assert "Rose diagram" in text


def test_describe_advanced_plot_unknown_key_default_message():
    text = describe_advanced_plot("totally_unknown_fn")
    assert text == "Render this Advanced Tools diagnostic plot."


# ── AdvancedController.draw() — monkeypatched branch coverage ─────────────────


def test_draw_has_ax_typeerror_kwarg_falls_back(monkeypatch, edi_sites):
    """fn(sites, ax=ax, verbose=0, **kwargs) raising TypeError must retry
    without kwargs rather than bubbling the error up."""
    import pycsamt.emtools as et

    calls = []

    def fake(sites, ax=None, verbose=0, **kwargs):
        calls.append(kwargs)
        if kwargs:
            raise TypeError("no such kwarg")
        ax.plot([0, 1], [0, 1])

    monkeypatch.setattr(et, "plot_strike_ribbon", fake)
    ctrl = AdvancedController()
    ctrl.set_sites(edi_sites)
    fig = _fig()
    ctrl.draw("plot_strike_ribbon", True, fig, bogus_kw=1)
    assert calls == [{"bogus_kw": 1}, {}]
    assert len(fig.axes) >= 1


def test_draw_has_ax_generic_exception_annotates(monkeypatch, edi_sites):
    """A non-TypeError exception from the plot fn must be caught by the
    outer try/except and annotated onto the figure."""
    import pycsamt.emtools as et

    def fake(sites, ax=None, verbose=0, **kwargs):
        raise ValueError("boom")

    monkeypatch.setattr(et, "plot_strike_ribbon", fake)
    ctrl = AdvancedController()
    ctrl.set_sites(edi_sites)
    fig = _fig()
    ctrl.draw("plot_strike_ribbon", True, fig)
    texts = " ".join(t.get_text() for ax in fig.axes for t in ax.texts)
    assert "plot_strike_ribbon error" in texts
    assert "boom" in texts


def test_draw_has_ax_outer_tight_layout_failure_swallowed(
    monkeypatch, edi_sites
):
    """The final fig.tight_layout() call is wrapped in try/except — a
    failure there must not propagate."""
    import pycsamt.emtools as et

    def fake(sites, ax=None, verbose=0, **kwargs):
        ax.plot([0, 1], [0, 1])

    monkeypatch.setattr(et, "plot_strike_ribbon", fake)
    ctrl = AdvancedController()
    ctrl.set_sites(edi_sites)
    fig = _fig()
    _break_tight_layout(fig)
    ctrl.draw("plot_strike_ribbon", True, fig)  # must not raise


def test_draw_no_ax_typeerror_kwarg_falls_back(monkeypatch, edi_sites):
    """_call_figure_fn's own TypeError fallback (has_ax=False path)."""
    import pycsamt.emtools as et

    calls = []

    def fake(sites, verbose=0, **kwargs):
        calls.append(kwargs)
        if kwargs:
            raise TypeError("no such kwarg")
        return plt.figure()

    monkeypatch.setattr(et, "plot_strike_rose", fake)
    ctrl = AdvancedController()
    ctrl.set_sites(edi_sites)
    fig = _fig()
    ret = ctrl.draw("plot_strike_rose", False, fig, bogus_kw=1)
    assert calls == [{"bogus_kw": 1}, {}]
    assert ret is not None


def test_draw_no_ax_no_figure_produced(monkeypatch, edi_sites):
    """When the underlying fn returns nothing and creates no new figure,
    draw() must annotate 'No figure produced' rather than raising or
    returning something broken."""
    import pycsamt.emtools as et

    def fake(sites, verbose=0, **kwargs):
        return None

    monkeypatch.setattr(et, "plot_strike_rose", fake)
    ctrl = AdvancedController()
    ctrl.set_sites(edi_sites)
    fig = _fig()
    ret = ctrl.draw("plot_strike_rose", False, fig)
    assert ret is None
    texts = " ".join(t.get_text() for ax in fig.axes for t in ax.texts)
    assert "No figure produced" in texts


def test_call_figure_fn_returns_created_figure_by_fignum(edi_sites):
    """When fn doesn't return a Figure-like object but does create a new
    matplotlib figure as a side effect, _call_figure_fn must find it via
    the before/after fignums diff."""
    ctrl = AdvancedController()
    ctrl.set_sites(edi_sites)

    def fake(sites, verbose=0, **kwargs):
        plt.figure()  # side-effect figure, not returned
        return "not-a-figure"

    fig = ctrl._call_figure_fn(fake)
    assert fig is not None
    assert hasattr(fig, "get_axes")


# ── _draw_atom_psection() ──────────────────────────────────────────────────────


def test_draw_atom_psection_exception_annotates(monkeypatch, edi_sites):
    ctrl = AdvancedController()
    ctrl.set_sites(edi_sites)
    ctrl.train_dim_model(n_atoms=3, n_iter=5)

    import pycsamt.emtools as et

    def fake(sites, model, ax=None, verbose=0, **kwargs):
        raise RuntimeError("atom boom")

    monkeypatch.setattr(et, "plot_atom_psection", fake)
    fig = _fig()
    ctrl.draw("plot_atom_psection", True, fig)
    texts = " ".join(t.get_text() for ax in fig.axes for t in ax.texts)
    assert "plot_atom_psection error" in texts
    assert "atom boom" in texts


def test_draw_atom_psection_tight_layout_failure_swallowed(edi_sites):
    ctrl = AdvancedController()
    ctrl.set_sites(edi_sites)
    ctrl.train_dim_model(n_atoms=3, n_iter=5)
    fig = _fig()
    _break_tight_layout(fig)
    ctrl.draw("plot_atom_psection", True, fig)  # must not raise


# ── TopoPreviewController — plot_elevation_profile ─────────────────────────────


def test_elevation_profile_with_real_sites_renders(edi_sites):
    ctrl = TopoPreviewController()
    ctrl.set_sites(edi_sites)
    fig = _fig()
    ctrl.plot_elevation_profile(fig)
    assert len(fig.axes) >= 1


def test_elevation_profile_no_elevation_data_branch(monkeypatch, edi_sites):
    import pycsamt.topo.extract as te

    monkeypatch.setattr(
        te, "extract_chainage", lambda sites: __import__("numpy").array([])
    )
    ctrl = TopoPreviewController()
    ctrl.set_sites(edi_sites)
    fig = _fig()
    ctrl.plot_elevation_profile(fig)
    texts = " ".join(t.get_text() for ax in fig.axes for t in ax.texts)
    assert "No elevation data" in texts


def test_elevation_profile_exception_branch(monkeypatch, edi_sites):
    import pycsamt.topo.extract as te

    def _boom(sites):
        raise RuntimeError("chainage boom")

    monkeypatch.setattr(te, "extract_chainage", _boom)
    ctrl = TopoPreviewController()
    ctrl.set_sites(edi_sites)
    fig = _fig()
    ctrl.plot_elevation_profile(fig)  # must not raise
    texts = " ".join(t.get_text() for ax in fig.axes for t in ax.texts)
    assert "Error" in texts and "chainage boom" in texts


# ── TopoPreviewController — plot_fill_preview ───────────────────────────────────


def test_fill_preview_extract_chainage_failure_falls_back_to_8(
    monkeypatch, edi_sites
):
    import pycsamt.topo.extract as te

    def _boom(sites):
        raise RuntimeError("chainage boom")

    monkeypatch.setattr(te, "extract_chainage", _boom)
    ctrl = TopoPreviewController()
    ctrl.set_sites(edi_sites)
    fig = _fig()
    ctrl.plot_fill_preview(fig)  # must not raise, falls back to n_st=8
    assert len(fig.axes) >= 1


def test_fill_preview_tight_layout_failure_swallowed(edi_sites):
    ctrl = TopoPreviewController()
    ctrl.set_sites(edi_sites)
    fig = _fig()
    _break_tight_layout(fig)
    ctrl.plot_fill_preview(fig)  # must not raise


# ── TopoPreviewController — plot_elevation_histogram ────────────────────────────


def test_elevation_histogram_no_data_branch_with_sites(
    monkeypatch, edi_sites
):
    import pycsamt.topo.extract as te

    monkeypatch.setattr(
        te, "extract_elevation", lambda sites: __import__("numpy").array([])
    )
    ctrl = TopoPreviewController()
    ctrl.set_sites(edi_sites)
    fig = _fig()
    ctrl.plot_elevation_histogram(fig)
    texts = " ".join(t.get_text() for ax in fig.axes for t in ax.texts)
    assert "No elevation data" in texts


def test_elevation_histogram_exception_branch(monkeypatch, edi_sites):
    import pycsamt.topo.extract as te

    def _boom(sites):
        raise RuntimeError("elev boom")

    monkeypatch.setattr(te, "extract_elevation", _boom)
    ctrl = TopoPreviewController()
    ctrl.set_sites(edi_sites)
    fig = _fig()
    ctrl.plot_elevation_histogram(fig)  # must not raise
    texts = " ".join(t.get_text() for ax in fig.axes for t in ax.texts)
    assert "Error" in texts and "elev boom" in texts


def test_elevation_histogram_tight_layout_failure_swallowed(edi_sites):
    ctrl = TopoPreviewController()
    ctrl.set_sites(edi_sites)
    fig = _fig()
    _break_tight_layout(fig)
    ctrl.plot_elevation_histogram(fig)  # must not raise


# ── TopoPreviewController.get_stats() — partial branches ───────────────────────


def test_get_stats_elev_empty_chain_nonempty(monkeypatch, edi_sites):
    import numpy as np

    import pycsamt.topo.extract as te

    monkeypatch.setattr(te, "extract_elevation", lambda sites: np.array([]))
    monkeypatch.setattr(
        te, "extract_chainage", lambda sites: np.array([0.0, 1.0])
    )
    monkeypatch.setattr(te, "has_elevation", lambda sites: False)
    ctrl = TopoPreviewController()
    ctrl.set_sites(edi_sites)
    stats = ctrl.get_stats()
    assert stats["n_stations"] == 0
    assert stats["chainage_km"] == pytest.approx(1.0)
    import math

    assert math.isnan(stats["elev_min"])


def test_get_stats_elev_nonempty_chain_empty(monkeypatch, edi_sites):
    import math

    import numpy as np

    import pycsamt.topo.extract as te

    monkeypatch.setattr(
        te, "extract_elevation", lambda sites: np.array([1.0, 2.0, 3.0])
    )
    monkeypatch.setattr(te, "extract_chainage", lambda sites: np.array([]))
    monkeypatch.setattr(te, "has_elevation", lambda sites: True)
    ctrl = TopoPreviewController()
    ctrl.set_sites(edi_sites)
    stats = ctrl.get_stats()
    assert stats["elev_mean"] == pytest.approx(2.0)
    assert math.isnan(stats["chainage_km"])


def test_get_stats_exception_branch_returns_defaults(monkeypatch, edi_sites):
    import pycsamt.topo.extract as te

    def _boom(sites):
        raise RuntimeError("stats boom")

    monkeypatch.setattr(te, "extract_elevation", _boom)
    ctrl = TopoPreviewController()
    ctrl.set_sites(edi_sites)
    stats = ctrl.get_stats()  # must not raise
    assert stats["n_stations"] == 0


# ── ConversionController — small pure-function helpers ─────────────────────────


@pytest.mark.parametrize(
    "value,expected",
    [
        ("ascending", "asc"),
        ("asc", "asc"),
        ("up", "asc"),
        ("descending", "desc"),
        ("desc", "desc"),
        ("down", "desc"),
        ("", "desc"),
        (None, "desc"),
        ("garbage", "desc"),
        ("  ASCENDING  ", "asc"),
    ],
)
def test_freq_order(value, expected):
    assert ConversionController._freq_order(value) == expected


def test_split_labels_from_tuple():
    assert ConversionController._split_labels(("EX", "EY"), ("A", "B")) == (
        "EX",
        "EY",
    )


def test_split_labels_from_csv_string():
    assert ConversionController._split_labels("EX,EY", ("A", "B")) == (
        "EX",
        "EY",
    )


def test_split_labels_from_semicolon_string():
    assert ConversionController._split_labels("HX;HY", ("A", "B")) == (
        "HX",
        "HY",
    )


def test_split_labels_pads_with_default_when_short():
    assert ConversionController._split_labels("EX", ("A", "B")) == (
        "EX",
        "B",
    )


def test_split_labels_empty_uses_full_default():
    assert ConversionController._split_labels("", ("A", "B")) == ("A", "B")


def test_split_labels_truncates_extra_values():
    assert ConversionController._split_labels(
        "EX,EY,EZ", ("A", "B")
    ) == ("EX", "EY")


def test_jedi_transform_kwargs_includes_present_values():
    out = ConversionController._jedi_transform_kwargs(
        {"name": "K1", "station_id": "S01", "other": "ignored"}
    )
    assert out == {"name": "K1", "station_id": "S01"}


def test_jedi_transform_kwargs_skips_empty_and_missing():
    out = ConversionController._jedi_transform_kwargs(
        {"name": "", "station_id": None}
    )
    assert out == {}


def test_core_config_kwargs_minimal():
    cfg = ConversionController._core_config_kwargs({})
    assert cfg == {"freq_order": "desc"}


def test_core_config_kwargs_full():
    cfg = ConversionController._core_config_kwargs(
        {
            "freq_order": "ascending",
            "freq_tol": "1e-6",
            "compute_z": True,
            "compute_rho_phi": False,
        }
    )
    assert cfg["freq_order"] == "asc"
    assert cfg["freq_tol"] == pytest.approx(1e-6)
    assert cfg["compute_z_from_res"] is True
    assert cfg["compute_res_from_z"] is False


def test_as_int_or_none_empty_string():
    assert ConversionController._as_int_or_none("") is None
    assert ConversionController._as_int_or_none(None) is None
    assert ConversionController._as_int_or_none("  ") is None


def test_as_int_or_none_valid_value():
    assert ConversionController._as_int_or_none("32650") == 32650
    assert ConversionController._as_int_or_none(4326) == 4326


# ── ConversionController._avg_source() ───────────────────────────────────────


def test_avg_source_no_stn_path_returns_original_path():
    conv = ConversionController()
    assert conv._avg_source("/tmp/x.avg", {}) == "/tmp/x.avg"


def test_avg_source_missing_utm_and_epsg_raises(monkeypatch):
    class FakeTopo:
        def convert_coords(self, *, to, inplace):
            pass

    class FakeAVGObject:
        topo = FakeTopo()

        def add_topography(self, stn_file, *, utm_zone=None, epsg=None):
            return self

    class FakeAVG:
        @classmethod
        def from_file(cls, path):
            return FakeAVGObject()

    import pycsamt.zonge.avg as avg_mod

    monkeypatch.setattr(avg_mod, "AVG", FakeAVG)
    conv = ConversionController()
    with pytest.raises(ValueError, match="requires an EPSG code"):
        conv._avg_source(
            "/tmp/x.avg",
            {"stn_path": "/tmp/x.stn", "convert_stn_coords": True},
        )


def test_avg_source_convert_disabled_skips_coord_check(monkeypatch):
    class FakeTopo:
        def convert_coords(self, *, to, inplace):
            raise AssertionError("should not be called")

    class FakeAVGObject:
        topo = FakeTopo()

        def add_topography(self, stn_file, *, utm_zone=None, epsg=None):
            return self

    class FakeAVG:
        @classmethod
        def from_file(cls, path):
            return FakeAVGObject()

    import pycsamt.zonge.avg as avg_mod

    monkeypatch.setattr(avg_mod, "AVG", FakeAVG)
    conv = ConversionController()
    result = conv._avg_source(
        "/tmp/x.avg",
        {"stn_path": "/tmp/x.stn", "convert_stn_coords": False},
    )
    assert isinstance(result, FakeAVGObject)


# ── ConversionController._write_collection() ────────────────────────────────


def test_write_collection_empty_output_dir_returns_zero():
    assert ConversionController._write_collection(["x"], "") == 0
    assert ConversionController._write_collection(["x"], None) == 0


def test_write_collection_none_collection_returns_zero(tmp_path):
    assert ConversionController._write_collection(None, str(tmp_path)) == 0


def test_write_collection_writes_each_item(tmp_path):
    written = []

    class FakeEd:
        def write_edifile(self, save_dir=None):
            written.append(save_dir)

    class NoWriteEd:
        pass  # neither write_edifile nor write -> skipped

    out_dir = tmp_path / "out"
    n = ConversionController._write_collection(
        [FakeEd(), FakeEd(), NoWriteEd()], str(out_dir)
    )
    assert n == 2
    assert written == [str(out_dir), str(out_dir)]
    assert out_dir.is_dir()


def test_write_collection_uses_write_fallback(tmp_path):
    calls = []

    class FakeEdWithWrite:
        def write(self, save_dir=None):
            calls.append(save_dir)

    out_dir = tmp_path / "out2"
    n = ConversionController._write_collection(
        [FakeEdWithWrite()], str(out_dir)
    )
    assert n == 1
    assert calls == [str(out_dir)]


# ── ConversionController._spectra_kwargs() ──────────────────────────────────


def test_spectra_kwargs_minimal():
    init_kw, transform_kw = ConversionController._spectra_kwargs({})
    assert init_kw["e_labels"] == ("EX", "EY")
    assert init_kw["h_labels"] == ("HX", "HY")
    assert init_kw["skip_errors"] is True
    assert "station_suffix" not in init_kw
    assert transform_kw == {}


def test_spectra_kwargs_full():
    init_kw, transform_kw = ConversionController._spectra_kwargs(
        {
            "e_labels": "EX,EY",
            "h_labels": "HX,HY",
            "estimate_error": True,
            "use_remote": True,
            "skip_errors": False,
            "station_suffix": "_IMP",
            "output_dir": "/tmp/out",
            "station_name": "K1",
        }
    )
    assert init_kw["station_suffix"] == "_IMP"
    assert init_kw["estimate_error"] is True
    assert init_kw["use_remote"] is True
    assert transform_kw == {"output_dir": "/tmp/out", "station_name": "K1"}


def test_spectra_kwargs_alt_key_names():
    init_kw, _ = ConversionController._spectra_kwargs(
        {"estimate_errors": True, "use_remote_ref": True}
    )
    assert init_kw["estimate_error"] is True
    assert init_kw["use_remote"] is True


# ── ConversionController plot methods — with a real result ─────────────────────


def test_plot_impedance_curves_with_real_result(k1_collection):
    collection, failures = k1_collection
    conv = ConversionController()
    conv._result = collection
    fig = _fig()
    conv.plot_impedance_curves(fig)
    assert len(fig.axes) >= 1
    # Must have actually plotted lines, not just an error/empty annotation.
    ax = fig.axes[0]
    assert len(ax.lines) > 0


class _FakeEmptyIterCollection:
    """__len__ > 0 (so has_result is True) but iterates zero items."""

    def __len__(self):
        return 1

    def __iter__(self):
        return iter([])


def test_plot_impedance_curves_empty_collection_message():
    conv = ConversionController()
    conv._result = _FakeEmptyIterCollection()
    fig = _fig()
    conv.plot_impedance_curves(fig)
    texts = " ".join(t.get_text() for ax in fig.axes for t in ax.texts)
    assert "Empty collection" in texts


def test_plot_impedance_curves_no_valid_z_message(monkeypatch, k1_collection):
    collection, _ = k1_collection
    import pycsamt.emtools._core as core

    monkeypatch.setattr(
        core, "_get_z_block", lambda ed: (None, None, None)
    )
    conv = ConversionController()
    conv._result = collection
    fig = _fig()
    conv.plot_impedance_curves(fig)
    texts = " ".join(t.get_text() for ax in fig.axes for t in ax.texts)
    assert "No valid Z data" in texts


def test_plot_impedance_curves_exception_branch(monkeypatch, k1_collection):
    collection, _ = k1_collection
    import pycsamt.emtools._core as core

    def _boom(ed):
        raise RuntimeError("z block boom")

    monkeypatch.setattr(core, "_get_z_block", _boom)
    conv = ConversionController()
    conv._result = collection
    fig = _fig()
    conv.plot_impedance_curves(fig)  # must not raise
    texts = " ".join(t.get_text() for ax in fig.axes for t in ax.texts)
    assert "Error" in texts


def test_plot_station_map_with_real_result(k1_collection):
    collection, failures = k1_collection
    conv = ConversionController()
    conv._result = collection
    fig = _fig()
    conv.plot_station_map(fig)
    assert len(fig.axes) >= 1
    ax = fig.axes[0]
    assert len(ax.collections) > 0  # the scatter


def test_plot_station_map_no_coordinate_data_message():
    class BadHead:
        # non-numeric lat/lon -> float() raises -> row silently skipped
        lat = "not-a-number"
        lon = "not-a-number"

    class NoCoordEd:
        Head = BadHead()

    conv = ConversionController()
    conv._result = [NoCoordEd()]
    fig = _fig()
    conv.plot_station_map(fig)
    texts = " ".join(t.get_text() for ax in fig.axes for t in ax.texts)
    assert "No coordinate data" in texts


def test_plot_station_map_exception_branch(monkeypatch, k1_collection):
    collection, _ = k1_collection
    import pycsamt.emtools._core as core

    def _boom(sites):
        raise RuntimeError("iter boom")

    monkeypatch.setattr(core, "_iter_items", _boom)
    conv = ConversionController()
    conv._result = collection
    fig = _fig()
    conv.plot_station_map(fig)  # must not raise
    texts = " ".join(t.get_text() for ax in fig.axes for t in ax.texts)
    assert "Error" in texts


# ── ConversionController.build_stats() — real + synthetic branches ────────────


def test_build_stats_with_real_collection(k1_collection):
    collection, failures = k1_collection
    conv = ConversionController()
    stats = conv.build_stats(collection, failures)
    assert stats["n_total"] == len(list(collection))
    assert stats["rows"][0]["has_Z"] is True
    assert stats["rows"][0]["n_freqs"] > 0


def test_build_stats_outer_exception_returns_empty_rows():
    class BadIter:
        def __iter__(self):
            raise RuntimeError("cannot iterate")

    conv = ConversionController()
    stats = conv.build_stats(BadIter(), [])
    assert stats["rows"] == []
    assert stats["n_total"] == 0


def test_build_stats_tipper_detection_and_missing_head():
    import numpy as np

    class FakeTipper:
        tipper = np.array([[[0.1 + 0.1j]]])

    class FakeEd:
        Tipper = FakeTipper()

        def get_section(self, name):
            return None  # -> lat/lon/elev stay nan, no exception

    conv = ConversionController()
    stats = conv.build_stats([FakeEd()], [])
    row = stats["rows"][0]
    assert bool(row["has_tipper"]) is True
    import math

    assert math.isnan(row["lat"])


def test_build_stats_head_section_raises_is_swallowed():
    class FakeEd:
        def get_section(self, name):
            raise RuntimeError("no head section")

    conv = ConversionController()
    stats = conv.build_stats([FakeEd()], [])
    row = stats["rows"][0]
    assert row["has_tipper"] is False
    import math

    assert math.isnan(row["lat"])


# ── DimModelWorker / ConversionWorker ───────────────────────────────────────────


def test_dim_model_worker_constructs(qapp):
    ctrl = AdvancedController()
    worker = DimModelWorker(ctrl, 4, 10)
    assert worker._ctrl is ctrl
    assert worker._n_atoms == 4
    assert worker._n_iter == 10


def test_dim_model_worker_run_success_emits_finished(qapp, edi_sites):
    ctrl = AdvancedController()
    ctrl.set_sites(edi_sites)
    worker = DimModelWorker(ctrl, 3, 5)
    received = []
    worker.finished.connect(lambda m: received.append(m))
    worker.error.connect(lambda s: received.append(("error", s)))
    worker.run()  # call directly — no real QThread event loop needed
    assert len(received) == 1
    assert isinstance(received[0], dict)


def test_dim_model_worker_run_error_emits_error(qapp):
    ctrl = AdvancedController()  # no sites -> train_dim_model raises
    worker = DimModelWorker(ctrl, 4, 10)
    received = []
    worker.finished.connect(lambda m: received.append(("finished", m)))
    worker.error.connect(lambda s: received.append(("error", s)))
    worker.run()
    assert len(received) == 1
    assert received[0][0] == "error"
    assert "No survey data" in received[0][1]


def test_conversion_worker_constructs(qapp):
    conv = ConversionController()
    worker = ConversionWorker(conv, {"a": 1})
    assert worker._ctrl is conv
    assert worker._options == {"a": 1}


def test_conversion_worker_run_error_emits_error(qapp):
    conv = ConversionController()
    conv.set_source("UNKNOWN -> EDI", "/tmp/bad.xyz")
    worker = ConversionWorker(conv, {})
    received = []
    worker.finished.connect(lambda c, f: received.append(("finished", c, f)))
    worker.error.connect(lambda s: received.append(("error", s)))
    worker.run()
    assert len(received) == 1
    assert received[0][0] == "error"
    assert "Unknown source type" in received[0][1]


def test_conversion_worker_run_success_emits_finished(qapp):
    if not _HAS_K1:
        pytest.skip("data/avg/K1.AVG or K1.stn not available")
    conv = ConversionController()
    conv.set_source("AVG -> EDI", str(_K1_AVG))
    worker = ConversionWorker(
        conv,
        {
            "freq_order": "descending",
            "stn_path": str(_K1_STN),
            "utm_zone": "49N",
            "convert_stn_coords": True,
        },
    )
    received = []
    worker.finished.connect(lambda c, f: received.append(("finished", c, f)))
    worker.error.connect(lambda s: received.append(("error", s)))
    worker.run()
    assert len(received) == 1
    assert received[0][0] == "finished"
    assert len(received[0][1]) > 0
    assert received[0][2] == []
