# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""Tests for InterpController (Phase 3 desktop) — no Qt required.

Biggest controller in this batch (~600 statements, ~4 dozen ``plot_*``
methods).  Strategy, per the task brief: a cheap breadth pass exercising the
guard-clause branch of every ``plot_*`` method on an empty controller, then a
handful of deeper passes with a synthetic :class:`ResistivityModel`, a real
``RockDatabase``/``PetrophysicalConfig``, and real EDI sites, to reach the
"populated" branches of the highest-value methods.

Known bug (documented, NOT fixed — see ``test_plot_rock_db_...`` below):
``plot_rock_db`` (interp_controller.py:661) calls ``list(db)`` on a
``RockDatabase`` instance that implements ``__len__`` but not
``__iter__``/``__getitem__``, so it always raises ``TypeError`` whenever a
real database is attached (which happens automatically the first time the
method runs, since ``db is None`` triggers ``set_rock_db_default()``).
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.figure
import matplotlib.pyplot as plt
import numpy as np
import pytest

from pycsamt.app.desktop.controllers.interp_controller import (
    CATEGORIES,
    WORKFLOW_CATALOGUE,
    InterpController,
    InterpState,
)
from pycsamt.interp._base import ResistivityModel

_EDI_DIR = Path(__file__).resolve().parents[3] / "data" / "3edis"
_HAS_EDIS = _EDI_DIR.exists() and any(_EDI_DIR.glob("*.edi"))

_ALL_PLOT_METHODS = sorted(
    m for m in dir(InterpController) if m.startswith("plot_")
)
# plot_rock_db always raises (see module docstring) — excluded from the
# generic breadth loop and tested on its own below.
_BREADTH_METHODS = [m for m in _ALL_PLOT_METHODS if m != "plot_rock_db"]


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


def make_model(seed: int = 0, n_x: int = 10, n_z: int = 8) -> ResistivityModel:
    return ResistivityModel(
        x_centers=np.linspace(0, 100, n_x),
        z_centers=np.linspace(0, 200, n_z),
        rho_2d=np.random.default_rng(seed).uniform(1, 3, size=(n_z, n_x)),
        station_x=np.linspace(0, 100, n_x),
        station_names=[f"S{i}" for i in range(n_x)],
        method="generic",
        rms=1.2,
    )


@pytest.fixture(scope="module")
def real_sites():
    if not _HAS_EDIS:
        pytest.skip("data/3edis fixture EDIs not available")
    from pycsamt.app.desktop.controllers.data_controller import (
        DataController,
    )

    paths = sorted(_EDI_DIR.glob("*.edi"))
    return DataController().load(paths)


# ── Catalogue sanity ─────────────────────────────────────────────────────────


def test_workflow_catalogue_methods_all_exist_on_controller():
    for _cat, entries in WORKFLOW_CATALOGUE.items():
        for _label, method_name, _desc in entries:
            assert hasattr(InterpController, method_name), method_name


def test_categories_matches_catalogue_keys():
    assert CATEGORIES == list(WORKFLOW_CATALOGUE.keys())


# ── InterpState / construction ───────────────────────────────────────────────


def test_fresh_state_is_empty():
    ctrl = InterpController()
    assert isinstance(ctrl.state, InterpState)
    assert ctrl.state.sites is None
    assert ctrl.state.model is None
    assert ctrl.state.boreholes == []
    assert ctrl.has_model is False
    assert ctrl.has_sites is False


def test_model_status_empty():
    ctrl = InterpController()
    assert ctrl.model_status == {"loaded": False}


def test_model_status_populated():
    ctrl = InterpController()
    ctrl.set_model(make_model())
    status = ctrl.model_status
    assert status["loaded"] is True
    assert status["n_x"] == 10
    assert status["n_z"] == 8
    assert status["method"] == "generic"
    assert status["rms"] == 1.2


def test_set_sites_and_has_sites(real_sites):
    ctrl = InterpController()
    ctrl.set_sites(real_sites)
    assert ctrl.has_sites is True
    assert ctrl.state.sites is real_sites


# ── Breadth pass: every plot_* method on an empty controller ────────────────


def test_breadth_all_plot_methods_return_figure_on_empty_state():
    ctrl = InterpController()
    failures = []
    for name in _BREADTH_METHODS:
        try:
            fig = getattr(ctrl, name)()
            if not isinstance(fig, matplotlib.figure.Figure):
                failures.append((name, f"not a Figure: {type(fig)!r}"))
        except Exception as exc:  # noqa: BLE001
            failures.append((name, repr(exc)))
        finally:
            plt.close("all")
    assert failures == [], f"unexpected plot_* failures: {failures}"


def test_plot_rock_db_raises_typeerror_known_bug():
    """Documents interp_controller.py:661 — ``list(db)`` on a RockDatabase
    that has no __iter__/__getitem__. Not fixed here (controller code is
    out of scope); this test just pins current, reproducible behavior."""
    ctrl = InterpController()
    with pytest.raises(TypeError):
        ctrl.plot_rock_db()


# ── Synthetic model — populated branches ─────────────────────────────────────


def test_plot_model_summary_populated():
    ctrl = InterpController()
    ctrl.set_model(make_model())
    fig = ctrl.plot_model_summary()
    assert isinstance(fig, matplotlib.figure.Figure)
    assert len(fig.axes) >= 1


def test_plot_calibrated_model_populated():
    ctrl = InterpController()
    ctrl.set_model(make_model())
    fig = ctrl.plot_calibrated_model()
    assert isinstance(fig, matplotlib.figure.Figure)


def test_plot_borehole_map_with_model_no_boreholes():
    ctrl = InterpController()
    ctrl.set_model(make_model())
    fig = ctrl.plot_borehole_map()
    assert isinstance(fig, matplotlib.figure.Figure)


def test_plot_aquifer_zones_populated():
    ctrl = InterpController()
    ctrl.set_model(make_model())
    fig = ctrl.plot_aquifer_zones()
    assert isinstance(fig, matplotlib.figure.Figure)


def test_plot_depth_coverage_needs_sites_not_model():
    # plot_depth_coverage reads state.sites (via pycsamt.emtools), not
    # state.model — a model alone still hits the "no sites" guard.
    ctrl = InterpController()
    ctrl.set_model(make_model())
    fig = ctrl.plot_depth_coverage()
    assert isinstance(fig, matplotlib.figure.Figure)


def test_plot_depth_coverage_with_real_sites(real_sites):
    ctrl = InterpController()
    ctrl.set_sites(real_sites)
    fig = ctrl.plot_depth_coverage()
    assert isinstance(fig, matplotlib.figure.Figure)


# ── Rock DB / petro config setters ───────────────────────────────────────────


def test_set_rock_db_default():
    ctrl = InterpController()
    ctrl.set_rock_db_default()
    assert ctrl.state.db is not None
    assert len(ctrl.state.db) > 0


def test_set_petro_config_defaults_and_overrides():
    ctrl = InterpController()
    ctrl.set_petro_config(m=2.0, n=2.0, a=1.0, rho_w=10.0, phi=0.35, d50_m=5e-4)
    cfg = ctrl.state.petro_cfg
    assert cfg is not None
    assert cfg.rho_w == 10.0
    assert cfg.porosity_prior == 0.35


# ── EM diagnostics (_emtools_plot) with real sites ───────────────────────────


@pytest.mark.parametrize(
    "method_name",
    [
        "plot_pt_section",
        "plot_strike_rose",
        "plot_strike_profile",
        "plot_dimensionality",
        "plot_bostick_depths",
        "plot_snr_section",
        "plot_mohr_circles",
        "plot_argand",
        "plot_bode",
    ],
)
def test_emtools_plots_with_real_sites(real_sites, method_name):
    ctrl = InterpController()
    ctrl.set_sites(real_sites)
    fig = getattr(ctrl, method_name)()
    assert isinstance(fig, matplotlib.figure.Figure)


def test_emtools_plot_unknown_fn_name_not_implemented(real_sites, monkeypatch):
    ctrl = InterpController()
    ctrl.set_sites(real_sites)
    fig = ctrl._emtools_plot("not_a_real_emtools_fn", "Title")
    assert isinstance(fig, matplotlib.figure.Figure)


def test_emtools_plot_exception_path(real_sites, monkeypatch):
    import pycsamt.emtools as et

    def _boom(*a, **kw):
        raise RuntimeError("synthetic failure")

    monkeypatch.setattr(et, "plot_phase_tensor_psection", _boom)
    ctrl = InterpController()
    ctrl.set_sites(real_sites)
    fig = ctrl.plot_pt_section()
    assert isinstance(fig, matplotlib.figure.Figure)


# ── run_geological ────────────────────────────────────────────────────────────


def test_run_geological_no_model():
    ctrl = InterpController()
    assert ctrl.run_geological() == "No model loaded."


def test_run_geological_success_and_plots():
    ctrl = InterpController()
    ctrl.set_model(make_model())
    msg = ctrl.run_geological()
    assert msg.startswith("Classified")
    assert len(ctrl.state.strat_logs) == 10

    fig = ctrl.plot_strat_log()
    assert isinstance(fig, matplotlib.figure.Figure)
    fig2 = ctrl.plot_fence_diagram()
    assert isinstance(fig2, matplotlib.figure.Figure)


def test_run_geological_mismatched_station_names_is_caught():
    # station_names shorter than n_x triggers an IndexError inside the
    # controller's per-column loop; it is caught and reported as a string
    # rather than propagating — exercise that except-branch explicitly.
    ctrl = InterpController()
    model = ResistivityModel(
        x_centers=np.linspace(0, 100, 10),
        z_centers=np.linspace(0, 200, 8),
        rho_2d=np.random.default_rng(0).uniform(1, 3, size=(8, 10)),
        station_x=np.linspace(0, 100, 5),
        station_names=[f"S{i}" for i in range(5)],  # shorter than n_x=10
        method="generic",
        rms=1.2,
    )
    ctrl.set_model(model)
    msg = ctrl.run_geological()
    assert msg.startswith("Geological classification failed:")
    assert ctrl.state.strat_logs == []


# ── run_hydro ─────────────────────────────────────────────────────────────────


def test_run_hydro_no_model():
    ctrl = InterpController()
    assert ctrl.run_hydro() == "No model loaded."


def test_run_hydro_success_auto_creates_petro_cfg_and_plots():
    ctrl = InterpController()
    ctrl.set_model(make_model())
    assert ctrl.state.petro_cfg is None
    msg = ctrl.run_hydro()
    assert msg == "Hydro estimation complete."
    assert ctrl.state.petro_cfg is not None  # auto-created
    assert ctrl.state.hydro_result is not None

    for name in (
        "plot_K_map",
        "plot_Sw_map",
        "plot_water_table",
        "plot_transmissivity",
        "plot_aquifer_char",
        "plot_petrophys_xplot",
    ):
        fig = getattr(ctrl, name)()
        assert isinstance(fig, matplotlib.figure.Figure), name


# ── run_monte_carlo ───────────────────────────────────────────────────────────


def test_run_monte_carlo_requires_hydro_first():
    ctrl = InterpController()
    ctrl.set_model(make_model())
    assert ctrl.run_monte_carlo() == "Run hydro estimation first."


def test_run_monte_carlo_success_and_plots():
    # NOTE: plot_mc_histograms is deliberately NOT exercised here. It calls
    # scipy.stats.gaussian_kde on the MC ensemble (pycsamt/interp/plot.py
    # around line 2100); against this synthetic model that ensemble is
    # numerically near-degenerate, and the resulting covariance matrix
    # occasionally sends LAPACK's solve_triangular into a native SIGABRT —
    # not a catchable Python exception. It reproduced under `coverage run`
    # both at n_samples=20 and at the library's own default/recommended
    # n_samples=200, and did NOT reproduce in a bare `python -c` run with
    # identical inputs — i.e. it is execution-context-dependent (consistent
    # with BLAS-thread rounding noise near a singularity), not something a
    # fixed seed or sample count can reliably avoid from the test side. See
    # final report for full detail; not fixed here (library code).
    ctrl = InterpController()
    ctrl.set_model(make_model())
    ctrl.run_hydro()
    msg = ctrl.run_monte_carlo(n_samples=200)
    assert msg == "MC complete (200 samples)."
    assert ctrl.state.mc_result is not None

    for name in ("plot_mc_K_section", "plot_mc_wt_profile"):
        fig = getattr(ctrl, name)()
        assert isinstance(fig, matplotlib.figure.Figure), name


# ── Boreholes ─────────────────────────────────────────────────────────────────


def test_add_borehole_csv_and_plot(tmp_path):
    csv_path = tmp_path / "bh1.csv"
    csv_path.write_text(
        "top,bottom,lithology,resistivity\n"
        "0,10,Sand,50\n"
        "10,30,Clay,10\n"
        "30,60,Sandstone,200\n",
        encoding="utf-8",
    )
    ctrl = InterpController()
    ctrl.set_model(make_model())
    name = ctrl.add_borehole_csv(str(csv_path))
    assert name == "bh1"
    assert len(ctrl.state.boreholes) == 1

    fig = ctrl.plot_borehole_map()
    assert isinstance(fig, matplotlib.figure.Figure)

    ctrl.remove_borehole(name)
    assert ctrl.state.boreholes == []


def test_add_borehole_las_via_export_round_trip(tmp_path):
    # No bundled LAS fixture exists under pycsamt/interp/tests or data/, so
    # a real LAS file is produced via export_las() (round-tripping the
    # controller's own writer/reader) rather than hand-authoring one.
    ctrl = InterpController()
    ctrl.set_model(make_model())
    ctrl.run_geological()
    las_path = tmp_path / "log.las"
    ctrl.export_las(str(las_path))
    assert las_path.exists()

    name = ctrl.add_borehole_las(str(las_path))
    assert name
    assert len(ctrl.state.boreholes) == 1


# ── Fusion & time-lapse ───────────────────────────────────────────────────────


def test_plot_fused_model_populated():
    ctrl = InterpController()
    ctrl.state.fusion_model = make_model(seed=3)
    fig = ctrl.plot_fused_model()
    assert isinstance(fig, matplotlib.figure.Figure)


def test_plot_timelapse_change_populated():
    ctrl = InterpController()
    ctrl.state.timelapse_surveys = [make_model(seed=1), make_model(seed=2)]
    fig = ctrl.plot_timelapse_change()
    assert isinstance(fig, matplotlib.figure.Figure)


# ── generate() dispatcher ─────────────────────────────────────────────────────


def test_generate_dispatches_to_real_method():
    ctrl = InterpController()
    ctrl.set_model(make_model())
    fig = ctrl.generate("plot_model_summary")
    assert isinstance(fig, matplotlib.figure.Figure)


def test_generate_unknown_method_returns_not_implemented_fig():
    ctrl = InterpController()
    fig = ctrl.generate("plot_totally_made_up")
    assert isinstance(fig, matplotlib.figure.Figure)


def test_generate_catches_exception_from_method(monkeypatch):
    ctrl = InterpController()

    def _boom(**kw):
        raise RuntimeError("synthetic generate failure")

    monkeypatch.setattr(ctrl, "plot_model_summary", _boom)
    fig = ctrl.generate("plot_model_summary")
    assert isinstance(fig, matplotlib.figure.Figure)


# ── Export helpers ───────────────────────────────────────────────────────────


def test_export_helpers_guard_when_nothing_run(tmp_path):
    ctrl = InterpController()
    assert ctrl.export_xyz(str(tmp_path / "x.xyz")) == (
        "Run geological classification first."
    )
    assert ctrl.export_csv(str(tmp_path / "x.csv")) == (
        "Run geological classification first."
    )
    assert ctrl.export_vtk(str(tmp_path / "x.vtk")) == "No model loaded."


def test_export_helpers_success_after_geological_run(tmp_path):
    ctrl = InterpController()
    ctrl.set_model(make_model())
    ctrl.run_geological()

    xyz = tmp_path / "out.xyz"
    csv = tmp_path / "out.csv"
    vtk = tmp_path / "out.vtk"

    assert "Exported" in ctrl.export_xyz(str(xyz))
    assert xyz.exists()
    assert "Exported" in ctrl.export_csv(str(csv))
    assert csv.exists()
    assert "Exported" in ctrl.export_vtk(str(vtk))
    assert vtk.exists()


# ── Internal figure-builder helpers ──────────────────────────────────────────


def test_msg_fig_helpers_return_figures():
    ctrl = InterpController()
    for fig in (
        ctrl._no_model_fig(),
        ctrl._no_sites_fig(),
        ctrl._needs_run_fig("do X first"),
        ctrl._not_implemented("plot_x"),
        ctrl._error_fig("boom"),
        ctrl._msg_fig("plain message"),
    ):
        assert isinstance(fig, matplotlib.figure.Figure)
        assert len(fig.axes) == 1


def test_apply_fig_style_and_minimal_do_not_raise():
    ctrl = InterpController()
    fig, ax = plt.subplots()
    ctrl._apply_fig_style(fig, ax)
    ctrl._apply_fig_style_minimal(fig)


def test_style_cb_does_not_raise():
    ctrl = InterpController()
    fig, ax = plt.subplots()
    im = ax.pcolormesh(np.random.rand(4, 4))
    cb = fig.colorbar(im, ax=ax)
    ctrl._style_cb(cb)


def test_maybe_draw_topo_disabled_is_noop():
    from pycsamt.topo.config import PYCSAMT_TOPO

    prev = PYCSAMT_TOPO.enabled
    PYCSAMT_TOPO.enabled = False
    try:
        ctrl = InterpController()
        fig, ax = plt.subplots()
        model = make_model()
        n_before = len(ax.collections) + len(ax.lines)
        ctrl._maybe_draw_topo(ax, model)  # disabled — must be a no-op
        n_after = len(ax.collections) + len(ax.lines)
        assert n_after == n_before
    finally:
        PYCSAMT_TOPO.enabled = prev


# ── Light dark-mode toggle sanity ────────────────────────────────────────────


def test_dark_flag_affects_style_without_raising():
    ctrl = InterpController()
    ctrl.set_model(make_model())
    ctrl.dark = False
    fig = ctrl.plot_model_summary()
    assert isinstance(fig, matplotlib.figure.Figure)
