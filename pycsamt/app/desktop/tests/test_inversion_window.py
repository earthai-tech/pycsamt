# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""
Tests for InversionWindow (pycsamt.app.desktop.windows.inversion_window).

Strategy
--------
* The three real background workers (``InversionWorker``,
  ``AIInversionWorker``) are genuine ``QThread`` subclasses; every
  run-triggering test monkeypatches the module they're imported from
  (inversion_worker.py / ai_inversion_worker.py) with a lightweight fake
  (the same ``_FakeSignal`` idiom used elsewhere) instead of calling
  ``.start()`` for real.
* ``InputBuilder``/``*Config`` classes for occam2d/modem/mare2dem are
  likewise monkeypatched at their source modules so no real solver input
  files are written to disk.
* Plotting helpers (``_plot_trad_result`` / ``_plot_ai_result``) are
  exercised with small synthetic result objects (``SimpleNamespace`` /
  plain dicts) rather than a real inversion run.
"""

from __future__ import annotations

from types import SimpleNamespace
from unittest import mock

import matplotlib

matplotlib.use("Agg")
import numpy as np
import pytest

pytest.importorskip("PySide6", reason="PySide6 required")

from PySide6.QtWidgets import QFileDialog, QMessageBox

from pycsamt.app.desktop.windows.inversion_window import InversionWindow


class _FakeSignal:
    def __init__(self):
        self._fn = None

    def connect(self, fn):
        self._fn = fn

    def emit(self, *a):
        if self._fn is not None:
            self._fn(*a)


class _FakeWorkerBase:
    instances: list = []

    def __init__(self, *a, **kw):
        self.finished = _FakeSignal()
        self.error = _FakeSignal()
        self.progress = _FakeSignal()
        self._running = False
        type(self).instances.append(self)

    def isRunning(self):
        return self._running

    def quit(self):
        pass

    def terminate(self):
        pass

    def start(self):
        self._running = True


def _fake_inversion_worker_cls():
    class _FakeInversionWorker(_FakeWorkerBase):
        instances = []

        def __init__(self, *a, **kw):
            super().__init__(*a, **kw)
            self.stdout_line = _FakeSignal()
            self.kwargs = kw

        def cancel(self):
            pass

    return _FakeInversionWorker


def _fake_ai_worker_cls():
    class _FakeAIWorker(_FakeWorkerBase):
        instances = []

        def __init__(self, params, parent=None):
            super().__init__()
            self.params = params
            self.log_line = _FakeSignal()

    return _FakeAIWorker


@pytest.fixture
def win(qapp):
    w = InversionWindow(parent=None)
    w.show()
    yield w
    w.close()


# ── Construction ────────────────────────────────────────────────────────────


class TestConstruction:
    def test_window_title(self, win):
        assert "Inversion" in win.windowTitle()

    def test_default_dim_is_2d(self, win):
        assert win._current_dim() == "2D"

    def test_default_engine_is_modem(self, win):
        assert win._current_engine() == "modem"

    def test_trad_stack_visible_by_default(self, win):
        assert win._trad_stack.isVisible()
        assert not win._ai_stack.isVisible()

    def test_stop_button_disabled_initially(self, win):
        assert not win._btn_stop.isEnabled()

    def test_starting_model_label_default(self, win):
        assert "no model" in win._fwd_model_label.text()

    def test_result_tabs_present(self, win):
        assert win._tabs.count() == 6


# ── Dimension / engine switching ─────────────────────────────────────────────


class TestDimEngineSwitching:
    def test_1d_only_allows_inv1d(self, win):
        for btn in win._dim_group.buttons():
            if btn.property("dim") == "1D":
                btn.setChecked(True)
        win._on_dim_changed()
        assert not win._rb_occam2d.isEnabled()
        assert not win._rb_modem.isEnabled()
        assert not win._rb_mare2dem.isEnabled()
        assert win._rb_inv1d.isEnabled()
        assert win._current_engine() == "inv1d"
        assert win._ai_stack.isVisible()

    def test_3d_only_allows_modem_and_inv3d(self, win):
        for btn in win._dim_group.buttons():
            if btn.property("dim") == "3D":
                btn.setChecked(True)
        win._on_dim_changed()
        assert win._rb_modem.isEnabled()
        assert not win._rb_occam2d.isEnabled()
        assert not win._rb_mare2dem.isEnabled()
        assert win._rb_inv3d.isEnabled()

    def test_2d_allows_all_traditional(self, win):
        assert win._rb_occam2d.isEnabled()
        assert win._rb_modem.isEnabled()
        assert win._rb_mare2dem.isEnabled()
        assert win._rb_inv2d.isEnabled()

    def test_engine_switch_updates_stack_visibility(self, win):
        win._rb_occam2d.setChecked(True)
        win._on_engine_changed()
        assert win._trad_stack.currentIndex() == 0
        win._rb_inv2d.setChecked(True)
        win._on_engine_changed()
        assert win._ai_stack.isVisible()
        assert not win._trad_stack.isVisible()

    def test_on_engine_changed_noop_when_none_checked(self, win):
        win._engine_group.setExclusive(False)
        for btn in win._engine_group.buttons():
            btn.setChecked(False)
        win._on_engine_changed()  # must not raise
        win._engine_group.setExclusive(True)

    def test_current_engine_defaults_to_modem_when_none_checked(self, win):
        win._engine_group.setExclusive(False)
        for btn in win._engine_group.buttons():
            btn.setChecked(False)
        assert win._current_engine() == "modem"
        win._engine_group.setExclusive(True)

    def test_current_dim_defaults_to_2d_when_none_checked(self, win):
        win._dim_group.setExclusive(False)
        for btn in win._dim_group.buttons():
            btn.setChecked(False)
        assert win._current_dim() == "2D"
        win._dim_group.setExclusive(True)


# ── Starting model ────────────────────────────────────────────────────────────


class TestStartingModel:
    def test_load_starting_model_1d(self, win):
        win.load_starting_model(
            {"dim": "1D", "resistivity": [55.0, 550.0], "thickness": [10.0]}
        )
        assert win._current_dim() == "1D"
        assert win._init_rho.value() == pytest.approx(55.0)
        assert "1D" in win._fwd_model_label.text()
        assert "2 layers" in win._fwd_model_label.text()

    def test_load_starting_model_no_resistivity(self, win):
        win.load_starting_model({"dim": "2D"})
        assert win._init_rho.value() != 0  # untouched, still whatever default

    def test_clear_starting_model(self, win):
        win.load_starting_model({"dim": "1D", "resistivity": [1.0]})
        win._clear_starting_model()
        assert win._starting_model is None
        assert "no model" in win._fwd_model_label.text()


# ── set_sites / selected_sites ────────────────────────────────────────────────


class TestSetSitesAndSelection:
    def test_set_sites_none_clears_list(self, win):
        win.set_sites(None)
        assert win._station_list.count() == 0

    def test_set_sites_populates_list(self, win):
        sites = SimpleNamespace(
            as_list=lambda: [
                SimpleNamespace(name="A"),
                SimpleNamespace(name="B"),
            ]
        )
        win.set_sites(sites)
        assert win._station_list.count() == 2

    def test_set_sites_iteration_failure_swallowed(self, win):
        class _Bad:
            def as_list(self):
                raise RuntimeError("boom")

        win.set_sites(_Bad())  # must not raise

    def test_selected_sites_none_when_no_sites(self, win):
        assert win._selected_sites() is None

    def test_selected_sites_returns_all_when_none_selected(self, win):
        sites = SimpleNamespace(as_list=lambda: [SimpleNamespace(name="A")])
        win.set_sites(sites)
        assert win._selected_sites() is sites

    def test_selected_sites_filters_by_selection(self, win):
        selected = object()
        sites = SimpleNamespace(
            as_list=lambda: [
                SimpleNamespace(name="A"),
                SimpleNamespace(name="B"),
            ],
            select=lambda names: selected,
        )
        win.set_sites(sites)
        win._station_list.item(0).setSelected(True)
        assert win._selected_sites() is selected

    def test_selected_sites_select_raises_falls_back(self, win):
        sites = SimpleNamespace(
            as_list=lambda: [SimpleNamespace(name="A")],
            select=lambda names: (_ for _ in ()).throw(RuntimeError("boom")),
        )
        win.set_sites(sites)
        win._station_list.item(0).setSelected(True)
        assert win._selected_sites() is sites


# ── Browse dialogs ────────────────────────────────────────────────────────────


class TestBrowseDialogs:
    def test_browse_workdir_sets_text(self, win, monkeypatch):
        monkeypatch.setattr(
            QFileDialog,
            "getExistingDirectory",
            staticmethod(lambda *a, **k: "/chosen/workdir"),
        )
        win._browse_workdir()
        assert win._workdir_edit.text() == "/chosen/workdir"

    def test_browse_workdir_cancelled(self, win, monkeypatch):
        monkeypatch.setattr(
            QFileDialog,
            "getExistingDirectory",
            staticmethod(lambda *a, **k: ""),
        )
        win._workdir_edit.setText("unchanged")
        win._browse_workdir()
        assert win._workdir_edit.text() == "unchanged"

    def test_browse_binary_sets_text(self, win, monkeypatch):
        monkeypatch.setattr(
            QFileDialog,
            "getOpenFileName",
            staticmethod(lambda *a, **k: ("/chosen/bin", "")),
        )
        win._browse_binary(win._occ_binary)
        assert win._occ_binary.text() == "/chosen/bin"


# ── Run / Stop ────────────────────────────────────────────────────────────────


class TestRunStop:
    def test_run_no_workdir_warns(self, win, monkeypatch):
        calls = []
        monkeypatch.setattr(
            QMessageBox,
            "warning",
            staticmethod(lambda *a, **k: calls.append(1)),
        )
        win._rb_modem.setChecked(True)
        win._on_engine_changed()
        win._on_run()
        assert calls == [1]

    def test_run_occam2d_builds_and_starts_worker(self, win, monkeypatch, tmp_path):
        import pycsamt.models.occam2d as occam2d_mod

        class _FakeInputBuilder:
            def __init__(self, source, workdir, config):
                pass

            def build(self):
                return None

        monkeypatch.setattr(occam2d_mod, "InputBuilder", _FakeInputBuilder)
        fake_cls = _fake_inversion_worker_cls()
        monkeypatch.setattr(
            "pycsamt.app.desktop.workers.inversion_worker.InversionWorker",
            fake_cls,
        )
        win._workdir_edit.setText(str(tmp_path))
        win._rb_occam2d.setChecked(True)
        win._on_engine_changed()
        win._on_run()
        assert len(fake_cls.instances) == 1
        assert not win._btn_run.isEnabled()
        assert win._btn_stop.isEnabled()

    def test_run_occam2d_input_builder_failure_logged(self, win, monkeypatch, tmp_path):
        import pycsamt.models.occam2d as occam2d_mod

        class _BoomBuilder:
            def __init__(self, source, workdir, config):
                pass

            def build(self):
                raise RuntimeError("bad input")

        monkeypatch.setattr(occam2d_mod, "InputBuilder", _BoomBuilder)
        win._workdir_edit.setText(str(tmp_path))
        win._rb_occam2d.setChecked(True)
        win._on_engine_changed()
        win._on_run()
        assert "InputBuilder error" in win._log_edit.toPlainText()
        assert win._worker is None

    def test_run_modem_2d_builds_and_starts_worker(self, win, monkeypatch, tmp_path):
        import pycsamt.models.modem as modem_mod

        class _FakeInputBuilder:
            def __init__(self, source, workdir, config):
                pass

            def build(self):
                return None

        monkeypatch.setattr(modem_mod, "InputBuilder", _FakeInputBuilder)
        fake_cls = _fake_inversion_worker_cls()
        monkeypatch.setattr(
            "pycsamt.app.desktop.workers.inversion_worker.InversionWorker",
            fake_cls,
        )
        win._workdir_edit.setText(str(tmp_path))
        win._mod_mode.setCurrentText("2D")
        win._on_run()
        assert len(fake_cls.instances) == 1

    def test_run_mare2dem_builds_and_starts_worker(self, win, monkeypatch, tmp_path):
        import pycsamt.models.mare2dem as m2d_mod

        class _FakeInputBuilder:
            def __init__(self, source, workdir, config):
                pass

            def build(self):
                return None

        monkeypatch.setattr(m2d_mod, "InputBuilder", _FakeInputBuilder)
        fake_cls = _fake_inversion_worker_cls()
        monkeypatch.setattr(
            "pycsamt.app.desktop.workers.inversion_worker.InversionWorker",
            fake_cls,
        )
        win._workdir_edit.setText(str(tmp_path))
        win._rb_mare2dem.setChecked(True)
        win._on_engine_changed()
        win._on_run()
        assert len(fake_cls.instances) == 1

    def test_run_noop_while_worker_running(self, win, monkeypatch, tmp_path):
        fake_cls = _fake_inversion_worker_cls()
        w = fake_cls()
        w._running = True
        win._worker = w
        win._workdir_edit.setText(str(tmp_path))
        win._on_run()  # early return, no new worker attached
        assert win._worker is w

    def test_run_ai_starts_worker(self, win, monkeypatch):
        fake_cls = _fake_ai_worker_cls()
        monkeypatch.setattr(
            "pycsamt.app.desktop.workers.ai_inversion_worker.AIInversionWorker",
            fake_cls,
        )
        for btn in win._dim_group.buttons():
            if btn.property("dim") == "1D":
                btn.setChecked(True)
        win._on_dim_changed()
        win._on_run()
        assert len(fake_cls.instances) == 1
        assert win._tabs.currentIndex() == 0

    def test_on_stop_cancels_worker_with_cancel_method(self, win):
        fake_cls = _fake_inversion_worker_cls()
        w = fake_cls()
        w._running = True
        win._worker = w
        win._on_stop()
        assert win._btn_run.isEnabled()
        assert not win._btn_stop.isEnabled()
        assert "Stopped." in win._log_edit.toPlainText()

    def test_on_stop_falls_back_to_terminate(self, win):
        class _NoCancel(_FakeWorkerBase):
            pass

        w = _NoCancel()
        win._worker = w
        win._on_stop()  # AttributeError on cancel() -> terminate()
        assert win._run_status.text() == "Stopped."

    def test_on_stop_no_worker_noop(self, win):
        win._on_stop()  # must not raise


# ── build_ai_params ───────────────────────────────────────────────────────────


class TestBuildAiParams:
    def test_inv1d_params(self, win):
        p = win._build_ai_params("inv1d", "1D")
        assert p["arch"] == win._ai1_arch.currentText()
        assert p["geology"] is None  # "(none)" selected by default

    def test_inv1d_params_with_geology(self, win):
        win._ai1_geology.setCurrentText("volcanic")
        p = win._build_ai_params("inv1d", "1D")
        assert p["geology"] == "volcanic"

    def test_inv2d_params(self, win):
        p = win._build_ai_params("inv2d", "2D")
        assert p["n_components"] == win._ai2_n_comp.value()

    def test_inv3d_params_valid_hidden(self, win):
        win._ai3_hidden.setText("64, 32")
        p = win._build_ai_params("inv3d", "3D")
        assert p["hidden"] == [64, 32]

    def test_inv3d_params_invalid_hidden_falls_back(self, win):
        win._ai3_hidden.setText("not,numbers")
        p = win._build_ai_params("inv3d", "3D")
        assert p["hidden"] == [256, 128, 64]

    def test_build_x_obs_none_without_sites(self, win):
        p = {"f_min": 1e-3, "f_max": 1e3, "n_freq": 10}
        assert win._build_X_obs("inv1d", "1D", p) is None

    def test_build_x_obs_with_sites(self, win):
        class _FakeSite:
            def interpolate_rho_a(self, freqs):
                return np.full(len(freqs), 100.0)

            def interpolate_phase(self, freqs):
                return np.full(len(freqs), 45.0)

        sites = SimpleNamespace(as_list=lambda: [_FakeSite(), _FakeSite()])
        win.set_sites(sites)
        p = {"f_min": 1e-3, "f_max": 1e3, "n_freq": 10}
        X = win._build_X_obs("inv1d", "1D", p)
        assert X is not None
        assert X.shape == (2, 20)

    def test_build_x_obs_exception_returns_none(self, win):
        class _BadSites:
            def as_list(self):
                raise RuntimeError("boom")

        win._sites = _BadSites()
        p = {"f_min": 1e-3, "f_max": 1e3, "n_freq": 10}
        assert win._build_X_obs("inv1d", "1D", p) is None


# ── Result handlers / plotting ────────────────────────────────────────────────


class TestResultHandlersAndPlotting:
    # Occam2D's InversionResult is the only result class that implements
    # plot_model/plot_response/plot_misfit directly (confirmed by reading
    # results.py for all three engines) -- ModEM and MARE2DEM route through
    # dedicated models.<engine>.plot classes instead (see TestModemPlotDispatch
    # / TestMare2demPlotDispatch), so these generic ax=-based fakes only
    # exercise real behaviour under the occam2d engine.
    def test_on_trad_finished_success(self, win):
        received = []
        win.result_ready.connect(lambda p: received.append(p))
        win._rb_occam2d.setChecked(True)

        class _Result:
            def plot_model(self, ax):
                ax.set_title("model")

            def plot_response(self, ax):
                ax.set_title("resp")

            def plot_misfit(self, ax):
                ax.set_title("misfit")

        win._on_trad_finished(_Result())
        assert win._run_status.text() == "Done."
        assert received[0]["engine"] == win._current_engine()
        assert win._tab_model.figure.axes[0].get_title() == "model"
        assert win._tab_fit.figure.axes[0].get_title() == "resp"
        assert win._tab_convergence.figure.axes[0].get_title() == "misfit"

    def test_on_trad_finished_plot_model_fallback(self, win, monkeypatch):
        win._rb_occam2d.setChecked(True)

        class _Result:
            def plot_response(self, ax):
                pass

            def plot_misfit(self, ax):
                pass

        import pycsamt.models.occam2d as occam2d_mod

        class _FakePlotModel:
            def __init__(self, result):
                pass

            def plot(self, ax):
                ax.set_title("fallback")

        monkeypatch.setattr(occam2d_mod, "PlotModel", _FakePlotModel)
        win._on_trad_finished(_Result())  # plot_model raises AttributeError
        assert win._tab_model.figure.axes[0].get_title() == "fallback"

    def test_on_trad_finished_all_plots_unavailable(self, win, monkeypatch):
        win._rb_occam2d.setChecked(True)
        import pycsamt.models.occam2d as occam2d_mod

        def _boom(*a, **k):
            raise RuntimeError("nope")

        monkeypatch.setattr(occam2d_mod, "PlotModel", _boom)
        win._on_trad_finished(object())  # no plot_* methods at all
        assert win._tab_model_view.showing_canvas is False
        assert "unavailable" in win._tab_model_view._unavailable._title.text()

    def test_on_ai_finished_1d(self, win):
        received = []
        win.result_ready.connect(lambda p: received.append(p))
        y_pred = np.tile(np.concatenate([np.log10([100.0, 200.0]), [50.0]]), (3, 1))
        result = {
            "dim": "1D",
            "y_pred": y_pred,
            "n_layers": 2,
            "freqs": np.logspace(2, -1, 8),
        }
        win._on_ai_finished(result)
        assert win._run_status.text() == "Done."
        assert received[0]["engine"] == win._current_engine()

    # dim in ("2D", "3D") now routes through _plot_ai_agent_result, since
    # _run_2d/_run_3d delegate to Inv2DAgent/Inv3DAgent (see
    # TestAiInversionAgentDispatch below for the real agent-backed path);
    # these two only check the "no agent_result present" degrade case.
    def test_on_ai_finished_2d_without_agent_result_degrades(self, win):
        win._on_ai_finished({"dim": "2D"})
        assert win._tab_model_view.showing_canvas is False
        assert "No figure" in win._tab_model_view._unavailable._title.text()

    def test_on_ai_finished_3d_without_agent_result_degrades(self, win):
        win._on_ai_finished({"dim": "3D"})
        assert win._tab_model_view.showing_canvas is False
        assert "No figure" in win._tab_model_view._unavailable._title.text()

    def test_on_ai_finished_no_y_pred(self, win):
        win._on_ai_finished({"dim": "1D", "freqs": None})

    def test_on_ai_finished_with_loss_history(self, win):
        inv = SimpleNamespace(loss_history_=[1.0, 0.5, 0.1])
        result = {
            "dim": "1D",
            "y_pred": None,
            "freqs": None,
            "inverter": inv,
        }
        win._on_ai_finished(result)

    def test_ai_fit_plot_with_observed_data(self, win):
        n_freq = 8
        freqs = np.logspace(2, -1, n_freq)
        X_obs = np.tile(
            np.concatenate([np.log10(np.full(n_freq, 50.0)), np.full(n_freq, 45.0)]),
            (2, 1),
        )
        result = {"X_obs": X_obs}
        win._plot_ai_fit(win._tab_fit.figure.add_subplot(111), result, freqs)

    def test_ai_fit_plot_missing_data(self, win):
        ax = win._tab_fit.figure.add_subplot(111)
        win._plot_ai_fit(ax, {}, None)
        assert "No observed" in ax.get_title()

    def test_on_error_shows_message_and_resets_ui(self, win, monkeypatch):
        monkeypatch.setattr(QMessageBox, "critical", staticmethod(lambda *a, **k: None))
        win._on_error("solver crashed")
        assert win._run_status.text() == "Error."
        assert "ERROR: solver crashed" in win._log_edit.toPlainText()
        assert win._btn_run.isEnabled()


# ── 2-D Section tab ──────────────────────────────────────────────────────
#
# SectionPanel (the same widget InversionResult loads via its own
# "Load Result…" button) lives here, not in ProfilePanel -- a 2-D
# inversion result is a different kind of data from a survey's raw
# soundings, and every other result-viewing tab (Model/Fit/Convergence)
# is already in this window. Real Occam2D data (data/occam2D) exercises
# the genuine rho_2d/mesh attribute shape SectionPanel expects.


class TestSectionTab:
    def test_tab_present(self, win):
        labels = [win._tabs.tabText(i) for i in range(win._tabs.count())]
        assert "2-D Section" in labels
        from pycsamt.app.desktop.panels.section_panel import SectionPanel

        assert isinstance(win._tab_section, SectionPanel)

    def test_occam2d_result_populates_section_tab(self, win):
        import os

        occam_dir = os.path.join("data", "occam2D")
        if not os.path.isdir(occam_dir):
            pytest.skip(f"bundled occam2D data not found: {occam_dir}")
        from pycsamt.models.occam2d.results import InversionResult

        win._rb_occam2d.setChecked(True)
        result = InversionResult(workdir=occam_dir)

        win._on_trad_finished(result)

        assert win._tab_section._result is result

    def test_non_occam2d_engine_does_not_touch_section_tab(self, win):
        class _Result:
            def plot_model(self, ax):
                pass

            def plot_response(self, ax):
                pass

            def plot_misfit(self, ax):
                pass

        win._rb_modem.setChecked(True)
        win._on_trad_finished(_Result())

        assert win._tab_section._result is None

    def test_incompatible_occam2d_result_degrades_without_raising(self, win):
        """A result missing rho_2d/mesh must surface as SectionPanel's own
        on-canvas error text, not propagate and break the Model/Fit/
        Convergence tabs that already rendered successfully."""

        class _Result:
            def plot_model(self, ax):
                ax.set_title("model")

            def plot_response(self, ax):
                ax.set_title("resp")

            def plot_misfit(self, ax):
                ax.set_title("misfit")

        win._rb_occam2d.setChecked(True)
        win._on_trad_finished(_Result())  # no rho_2d/mesh at all

        assert win._run_status.text() == "Done."

    def test_set_dark_mode_forwards_to_section_tab(self, win):
        with mock.patch.object(win._tab_section, "set_dark_mode") as m:
            win.set_dark_mode(True)
            m.assert_called_once_with(True)


# ── ModEM / MARE2DEM per-engine plot dispatch ─────────────────────────────
#
# Before this fix, `_plot_trad_result` called the generic
# `result.plot_model(ax=ax)` / `plot_response(ax=ax)` / `plot_misfit(ax=ax)`
# for every engine. Occam2D's InversionResult implements those directly, but
# neither ModEM's nor MARE2DEM's result classes do (confirmed by reading
# both results.py -- zero plot_* methods), so a real ModEM/MARE2DEM run
# rendered nothing but "... plot unavailable" placeholders in Model/Fit/
# Convergence. Real bundled result directories (Broken Hill ModEM 3-D,
# MARE2DEM demo_mt_inversion) exercise the actual dedicated
# models.<engine>.plot classes end to end.


class TestModemPlotDispatch:
    _WORKDIR = "data/MT/broken-hill/final-models"

    def _result(self):
        import os

        if not os.path.isdir(self._WORKDIR):
            pytest.skip(f"bundled ModEM result not found: {self._WORKDIR}")
        from pycsamt.models.modem.results import InversionResult

        return InversionResult(self._WORKDIR)

    def test_3d_result_renders_depth_map_and_datafit(self, win):
        win._rb_modem.setChecked(True)
        result = self._result()
        assert result.mode == "3d"  # bundled result is a real 3-D run

        win._on_trad_finished(result)

        assert win._run_status.text() == "Done."
        # PlotDepthMap renders one axes per depth panel (+ colorbar).
        assert len(win._tab_model.figure.axes) > 1
        # PlotDataFit renders one axes per station/component/(rho,phase).
        assert len(win._tab_fit.figure.axes) > 1
        # PlotMisfitMap works off data_obs/data_pred, unlike PlotMisfit
        # (RMS-vs-iteration), which needs a parsed log the bundled
        # final-models-only directory doesn't carry.
        assert len(win._tab_misfitmap.figure.axes) >= 1
        assert "unavailable" not in win._tab_model.figure.axes[0].get_title()

    def test_missing_log_degrades_convergence_tab_without_raising(self, win):
        """The bundled result has no ModEM log (final-models only, no run
        log alongside it) -- PlotMisfit must raise internally and the
        window must degrade to on-canvas text instead of propagating."""
        win._rb_modem.setChecked(True)
        result = self._result()
        assert result.log is None

        win._on_trad_finished(result)

        assert win._tab_convergence_view.showing_canvas is False
        assert "unavailable" in win._tab_convergence_view._unavailable._title.text()

    def test_2d_mode_uses_plotmodel2d_not_depthmap(self, win, monkeypatch):
        win._rb_modem.setChecked(True)
        called = {}

        class _FakeModel2D:
            def __init__(self, result=None, **kw):
                called["model2d"] = True

            def plot(self):
                import matplotlib.pyplot as plt

                fig, ax = plt.subplots()
                ax.set_title("2d-model")
                return fig

        import pycsamt.models.modem.plot as modem_plot

        monkeypatch.setattr(modem_plot, "PlotModel2D", _FakeModel2D)
        result = SimpleNamespace(mode="2d")
        win._plot_modem_result(result)

        assert called.get("model2d") is True
        assert win._tab_model.figure.axes[0].get_title() == "2d-model"


class TestMare2demPlotDispatch:
    _WORKDIR = "data/mare2dem/demo_mt_inversion"

    def _result(self):
        import os

        if not os.path.isdir(self._WORKDIR):
            pytest.skip(f"bundled MARE2DEM result not found: {self._WORKDIR}")
        from pycsamt.models.mare2dem.results import InversionResult

        return InversionResult(workdir=self._WORKDIR)

    def test_real_result_renders_model_fit_and_convergence(self, win):
        win._rb_mare2dem.setChecked(True)
        result = self._result()
        assert result.log is not None and result.converged

        win._on_trad_finished(result)

        assert win._run_status.text() == "Done."
        for view, canvas in (
            (win._tab_model_view, win._tab_model),
            (win._tab_fit_view, win._tab_fit),
            (win._tab_convergence_view, win._tab_convergence),
        ):
            assert canvas.figure.axes
            assert "unavailable" not in canvas.figure.axes[0].get_title()
            assert view.showing_canvas is True
        # No dedicated per-station RMS map class exists for MARE2DEM yet.
        assert win._tab_misfitmap_view.showing_canvas is False

    def test_misfit_map_tab_is_placeholder_text_not_error(self, win):
        win._rb_mare2dem.setChecked(True)
        result = self._result()
        win._on_trad_finished(result)

        assert win._tab_misfitmap_view.showing_canvas is False
        assert "ModEM-only" in win._tab_misfitmap_view._unavailable._title.text()


# ── AI Inversion 2-D/3-D: Inv2DAgent / Inv3DAgent dispatch ────────────────
#
# _run_2d/_run_3d used to build their own synthetic dataset/training code
# in ai_inversion_worker.py. That duplicated (and, for 2-D, mis-shaped --
# EMInverter2D was constructed with n_components=4 while the array actually
# built only ever had 2 channels, a guaranteed crash) what
# pycsamt.agents.inv2d_agent.Inv2DAgent / inv3d_agent.Inv3DAgent already
# implement, validated, including a real mt1d/mt2d/mt3d physics dispatch and
# training+prediction directly against the real Sites survey. _run_2d/
# _run_3d now delegate to those agents; these tests exercise the real
# delegation end to end against real bundled WILLY L18PLT data, kept fast
# with tiny depth/epoch/profile counts.


class TestAiInversionAgentDispatch:
    _WORKDIR = "data/AMT/WILLY_DATA/L18PLT"

    def _sites(self):
        import os

        if not os.path.isdir(self._WORKDIR):
            pytest.skip(f"bundled L18PLT data not found: {self._WORKDIR}")
        from pycsamt.emtools._core import ensure_sites

        return ensure_sites(
            self._WORKDIR, recursive=True, strict=False, verbose=0
        )

    def test_build_ai_params_inv2d_attaches_sites_not_x_obs(self, win):
        win.set_sites(self._sites())
        win._rb_inv2d.setChecked(True)
        win._on_engine_changed()

        params = win._build_ai_params("inv2d", "2D")

        assert params["sites"] is not None
        assert "X_obs" not in params
        assert params["physics"] == "mt1d"

    def test_build_ai_params_inv3d_attaches_sites_not_x_obs(self, win):
        win.set_sites(self._sites())
        win._rb_inv3d.setChecked(True)
        win._on_engine_changed()

        params = win._build_ai_params("inv3d", "3D")

        assert params["sites"] is not None
        assert "X_obs" not in params
        assert params["physics"] == "mt1d"

    def test_physics_combo_index_1_selects_mt2d(self, win):
        win.set_sites(self._sites())
        win._rb_inv2d.setChecked(True)
        win._ai2_physics.setCurrentIndex(1)

        params = win._build_ai_params("inv2d", "2D")

        assert params["physics"] == "mt2d"

    def test_physics_combo_index_1_selects_mt3d(self, win):
        win.set_sites(self._sites())
        win._rb_inv3d.setChecked(True)
        win._ai3_physics.setCurrentIndex(1)

        params = win._build_ai_params("inv3d", "3D")

        assert params["physics"] == "mt3d"

    def test_run_2d_delegates_to_inv2d_agent_and_populates_tabs(self, win):
        from pycsamt.app.desktop.workers.ai_inversion_worker import (
            AIInversionWorker,
        )

        win.set_sites(self._sites())
        win._rb_inv2d.setChecked(True)
        win._ai2_n_depth.setValue(8)
        win._ai2_n_freq.setValue(6)
        win._ai2_n_sta.setValue(6)
        win._ai2_n_samples.setValue(8)
        win._ai2_epochs.setValue(2)

        params = win._build_ai_params("inv2d", "2D")
        worker = AIInversionWorker(params)
        result = worker._run_2d()

        assert result["dim"] == "2D"
        assert result["agent_result"].status == "success"

        win._on_ai_finished(result)
        assert win._run_status.text() == "Done."
        assert len(win._tab_model.figure.axes) >= 1
        assert win._tab_model.figure.axes[0].images or win._tab_model.figure.axes[0].collections

    def test_run_3d_delegates_to_inv3d_agent_and_populates_tabs(self, win):
        from pycsamt.app.desktop.workers.ai_inversion_worker import (
            AIInversionWorker,
        )

        win.set_sites(self._sites())
        win._rb_inv3d.setChecked(True)
        win._ai3_n_layers.setValue(5)
        win._ai3_n_samples.setValue(6)
        win._ai3_epochs.setValue(2)

        params = win._build_ai_params("inv3d", "3D")
        worker = AIInversionWorker(params)
        result = worker._run_3d()

        assert result["dim"] == "3D"
        assert result["agent_result"].status == "success"

        win._on_ai_finished(result)
        assert win._run_status.text() == "Done."
        assert len(win._tab_model.figure.axes) >= 1

    def test_run_2d_raises_without_sites(self, win):
        from pycsamt.app.desktop.workers.ai_inversion_worker import (
            AIInversionWorker,
        )

        worker = AIInversionWorker({"dim": "2D", "sites": None})
        with pytest.raises(RuntimeError, match="No sites loaded"):
            worker._run_2d()

    def test_run_3d_raises_without_sites(self, win):
        from pycsamt.app.desktop.workers.ai_inversion_worker import (
            AIInversionWorker,
        )

        worker = AIInversionWorker({"dim": "3D", "sites": None})
        with pytest.raises(RuntimeError, match="No sites loaded"):
            worker._run_3d()
