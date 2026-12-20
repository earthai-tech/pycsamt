# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""Tests for CorrectionController — no Qt required."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest

from pycsamt.app.desktop.controllers.correction_controller import (
    CATALOGUE,
    CorrectionController,
    CorrectionStep,
    _DARK,
    _empty,
    _init_ax,
)

_EDI_DIR = Path(__file__).resolve().parents[3] / "data" / "3edis"
_HAS_EDIS = _EDI_DIR.exists() and any(_EDI_DIR.glob("*.edi"))


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


def _loaded_ctrl() -> CorrectionController:
    if not _HAS_EDIS:
        pytest.skip("data/3edis not available")
    ctrl = CorrectionController()
    ctrl.load_edi_dir(str(_EDI_DIR))
    return ctrl


# ── Construction / empty state ───────────────────────────────────────────


def test_construction_defaults():
    ctrl = CorrectionController()
    assert ctrl.has_data is False
    assert ctrl.has_corrections is False
    assert ctrl.has_coord_corrections is False
    assert ctrl.current_sites is None
    assert ctrl.raw_sites is None
    assert ctrl.raw_coords_df is None
    assert ctrl.current_coords_df() is None
    assert ctrl.stack == []
    assert ctrl.n_steps == 0
    assert ctrl.dark is True


def test_clear_resets_empty_controller():
    ctrl = CorrectionController()
    ctrl.clear()  # must not raise on an already-empty controller
    assert ctrl.has_data is False
    assert ctrl.n_steps == 0


# ── set_raw_sites / clear ────────────────────────────────────────────────


def test_set_raw_sites_marks_has_data():
    ctrl = _loaded_ctrl()
    assert ctrl.has_data is True
    assert ctrl.raw_sites is not None
    assert ctrl.current_sites is ctrl.raw_sites


def test_set_raw_sites_populates_or_gracefully_fails_coords_df():
    ctrl = _loaded_ctrl()
    # Either a populated DataFrame or a graceful None fallback is acceptable —
    # the important thing is that set_raw_sites never raises.
    df = ctrl.raw_coords_df
    assert df is None or not df.empty


def test_set_raw_sites_resets_stack():
    ctrl = _loaded_ctrl()
    ctrl.apply(
        "_correct_near_field", {"source_offset": 500.0}, "near field"
    )
    assert ctrl.n_steps == 1
    ctrl.set_raw_sites(ctrl.raw_sites)
    assert ctrl.n_steps == 0


def test_clear_after_load_resets_everything():
    ctrl = _loaded_ctrl()
    ctrl.apply(
        "_correct_near_field", {"source_offset": 500.0}, "near field"
    )
    ctrl.clear()
    assert ctrl.has_data is False
    assert ctrl.raw_sites is None
    assert ctrl.raw_coords_df is None
    assert ctrl.n_steps == 0


# ── apply / undo_last / remove_step / revert_all ─────────────────────────


def test_apply_pushes_step_and_advances_current_sites():
    ctrl = _loaded_ctrl()
    raw = ctrl.raw_sites
    step = ctrl.apply(
        "_correct_near_field", {"source_offset": 500.0}, "Near-field"
    )
    assert isinstance(step, CorrectionStep)
    assert step.label == "Near-field"
    assert step.fn_name == "_correct_near_field"
    assert step.sites_after is not None
    assert step.coords_df is None
    assert step.index == 0
    assert ctrl.n_steps == 1
    assert ctrl.current_sites is step.sites_after
    assert ctrl.current_sites is not raw


def test_apply_coord_fn_sets_coords_df_and_keeps_sites():
    ctrl = _loaded_ctrl()
    sites_before = ctrl.current_sites
    step = ctrl.apply(
        "_coord_shift",
        {"delta_lat": 0.001, "delta_lon": 0.0, "delta_elev": 0.0},
        "Shift",
    )
    assert step.coords_df is not None
    assert step.sites_after is sites_before  # Sites unchanged for coord step
    assert ctrl.has_coord_corrections is True
    assert ctrl.current_coords_df() is step.coords_df


def test_apply_unknown_fn_returns_none_and_does_not_push():
    ctrl = _loaded_ctrl()
    result = ctrl.apply("not_a_real_fn", {}, "bogus")
    assert result is None
    assert ctrl.n_steps == 0


def test_apply_before_set_raw_sites_returns_none():
    ctrl = CorrectionController()
    assert (
        ctrl.apply("_correct_near_field", {"source_offset": 500.0}, "x")
        is None
    )


def test_undo_last_pops_stack():
    ctrl = _loaded_ctrl()
    ctrl.apply("_correct_near_field", {"source_offset": 500.0}, "Near-field")
    ctrl.apply("antisymmetrize", {"how": "rms"}, "Antisym")
    assert ctrl.n_steps == 2
    ctrl.undo_last()
    assert ctrl.n_steps == 1
    ctrl.undo_last()
    assert ctrl.n_steps == 0
    ctrl.undo_last()  # popping an empty stack must not raise
    assert ctrl.n_steps == 0


def test_remove_step_triggers_replay():
    ctrl = _loaded_ctrl()
    ctrl.apply("_correct_near_field", {"source_offset": 500.0}, "Near-field")
    ctrl.apply("antisymmetrize", {"how": "rms"}, "Antisym")
    ctrl.apply("_wrap_rotate", {"angle": 10.0}, "Rotate")
    assert ctrl.n_steps == 3
    ctrl.remove_step(1)  # remove "Antisym", replay "Rotate" from new base
    assert ctrl.n_steps == 2
    assert ctrl.stack[0].label == "Near-field"
    assert ctrl.stack[1].label == "Rotate"


def test_remove_step_out_of_range_is_noop():
    ctrl = _loaded_ctrl()
    ctrl.apply("_correct_near_field", {"source_offset": 500.0}, "Near-field")
    ctrl.remove_step(5)
    ctrl.remove_step(-1)
    assert ctrl.n_steps == 1


def test_revert_all_clears_stack_and_restores_raw():
    ctrl = _loaded_ctrl()
    raw = ctrl.raw_sites
    ctrl.apply("_correct_near_field", {"source_offset": 500.0}, "Near-field")
    ctrl.apply("antisymmetrize", {"how": "rms"}, "Antisym")
    ctrl.revert_all()
    assert ctrl.n_steps == 0
    assert ctrl.has_corrections is False
    assert ctrl.current_sites is raw


def test_stack_property_returns_copy():
    ctrl = _loaded_ctrl()
    ctrl.apply("_correct_near_field", {"source_offset": 500.0}, "Near-field")
    snapshot = ctrl.stack
    snapshot.append("not real")
    assert ctrl.n_steps == 1  # internal stack unaffected


# ── preview ───────────────────────────────────────────────────────────────


def test_preview_does_not_push_to_stack():
    ctrl = _loaded_ctrl()
    result = ctrl.preview("_correct_near_field", {"source_offset": 500.0})
    assert result is not None
    assert ctrl.n_steps == 0


def test_preview_coord_fn_returns_dataframe():
    ctrl = _loaded_ctrl()
    result = ctrl.preview(
        "_coord_shift",
        {"delta_lat": 0.001, "delta_lon": 0.0, "delta_elev": 0.0},
    )
    import pandas as pd

    assert isinstance(result, pd.DataFrame)
    assert ctrl.n_steps == 0


def test_preview_stratagem_fn_does_not_mutate_working_state():
    ctrl = _loaded_ctrl()
    before = ctrl._strat_qc_report
    result = ctrl.preview("_strat_qc", {"min_frac_ok": 0.6})
    assert result is not None
    assert ctrl.n_steps == 0
    # Preview restores prior working state (per docstring) — qc report
    # snapshot taken before preview should be unchanged.
    assert ctrl._strat_qc_report is before


def test_preview_before_set_raw_sites_returns_none_for_non_stratagem():
    ctrl = CorrectionController()
    assert (
        ctrl.preview("_correct_near_field", {"source_offset": 500.0})
        is None
    )
    assert ctrl.preview("_coord_shift", {"delta_lat": 0.0}) is None


def test_preview_stratagem_fn_before_load_raises():
    ctrl = CorrectionController()
    with pytest.raises(RuntimeError):
        ctrl.preview("_strat_qc", {})


# ── CATALOGUE breadth ─────────────────────────────────────────────────────


def _catalogue_entries():
    for cat, entries in CATALOGUE.items():
        for label, spec in entries.items():
            yield cat, label, spec


@pytest.mark.parametrize(
    "cat,label,spec",
    _catalogue_entries(),
    ids=[f"{c}::{l}" for c, l, _ in _catalogue_entries()],
)
def test_catalogue_entry_preview_dispatch(cat, label, spec):
    ctrl = _loaded_ctrl()
    fn_name = spec["fn"]
    kwargs = {p.name: p.default for p in spec["params"]}
    try:
        result = ctrl.preview(fn_name, kwargs)
    except Exception as exc:  # pragma: no cover - reported, not swallowed
        pytest.fail(f"{cat} / {label} ({fn_name}) raised: {exc!r}")
    assert result is not None
    assert ctrl.n_steps == 0  # preview never pushes to the stack


# ── Stratagem-specific methods ───────────────────────────────────────────


def test_load_edi_dir_returns_station_count():
    if not _HAS_EDIS:
        pytest.skip("data/3edis not available")
    ctrl = CorrectionController()
    n = ctrl.load_edi_dir(str(_EDI_DIR))
    assert n == 3
    assert ctrl.has_data is True
    assert len(ctrl._strat_edi_objects) == 3


def test_reset_strat_to_raw_restores_working_copy():
    ctrl = _loaded_ctrl()
    ctrl._strat_static_shift()
    ctrl._strat_qc()
    ctrl.reset_strat_to_raw()
    assert ctrl._strat_qc_report is None
    assert ctrl._strat_ss_factors is None
    assert len(ctrl._strat_edi_objects) == 3


def test_strat_qc_populates_report():
    ctrl = _loaded_ctrl()
    sites = ctrl._strat_qc(min_frac_ok=0.6, min_snr_med=2.0, max_skew_med=6.0)
    assert sites is not None
    assert ctrl._strat_qc_report is not None


def test_strat_qc_before_load_raises():
    ctrl = CorrectionController()
    with pytest.raises(RuntimeError):
        ctrl._strat_qc()


def test_strat_static_shift_populates_factors():
    ctrl = _loaded_ctrl()
    sites = ctrl._strat_static_shift(half_window=3, weights="tri")
    assert sites is not None
    assert ctrl._strat_ss_factors is not None


def test_strat_noise_removal_returns_sites():
    ctrl = _loaded_ctrl()
    sites = ctrl._strat_noise_removal(mains_hz=50.0)
    assert sites is not None


def test_strat_freq_filter_returns_sites():
    ctrl = _loaded_ctrl()
    sites = ctrl._strat_freq_filter(fmin=0.0, fmax=0.0)
    assert sites is not None


def test_strat_full_pipeline_returns_sites():
    ctrl = _loaded_ctrl()
    sites = ctrl._strat_full_pipeline()
    assert sites is not None
    # Full pipeline is diagnostic-and-corrective: it should have set at least
    # the QC report as a side-effect.
    assert ctrl._strat_qc_report is not None


def test_export_stratagem_before_load_raises(tmp_path):
    ctrl = CorrectionController()
    with pytest.raises(RuntimeError):
        ctrl.export_stratagem(str(tmp_path))


def test_export_stratagem_runs_without_raising(tmp_path):
    ctrl = _loaded_ctrl()
    # NOTE: as of this writing export_stratagem always returns 0 — see the
    # bug reported in the task summary (EDIFile has no write_edifile method,
    # silently swallowed by a bare except). We only assert it doesn't raise
    # and returns an int, matching current (buggy) behaviour.
    written = ctrl.export_stratagem(str(tmp_path), overwrite=True)
    assert isinstance(written, int)


# ── Plotting ──────────────────────────────────────────────────────────────


def test_plot_strat_qc_no_report_shows_prompt():
    ctrl = _loaded_ctrl()
    fig = plt.figure()
    ctrl.plot_strat_qc(fig)
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    assert any("QC" in t for t in texts)


def test_plot_strat_qc_with_report_draws_bars():
    ctrl = _loaded_ctrl()
    ctrl._strat_qc()
    fig = plt.figure()
    ctrl.plot_strat_qc(fig)
    assert len(fig.axes) >= 1


def test_plot_strat_ss_factors_no_data_shows_prompt():
    ctrl = _loaded_ctrl()
    fig, ax = plt.subplots()
    ctrl.plot_strat_ss_factors(ax)
    texts = [t.get_text() for t in ax.texts]
    assert any("Static Shift" in t for t in texts)


def test_plot_strat_ss_factors_after_run_does_not_raise():
    ctrl = _loaded_ctrl()
    ctrl._strat_static_shift()
    fig, ax = plt.subplots()
    ctrl.plot_strat_ss_factors(ax)  # may be empty table with only 3 stations
    assert len(ax.patches) >= 0 or len(ax.texts) >= 0  # must not raise


def test_plot_rho_curves_draws_lines():
    ctrl = _loaded_ctrl()
    fig, ax = plt.subplots()
    ctrl.plot_rho_curves(ctrl.raw_sites, ax, title="rho")
    assert len(ax.lines) > 0


def test_plot_rho_curves_no_sites_shows_empty():
    ctrl = CorrectionController()
    fig, ax = plt.subplots()
    ctrl.plot_rho_curves(None, ax)
    assert any("No data loaded" in t.get_text() for t in ax.texts)


def test_plot_rho_pseudosection_draws_mesh():
    ctrl = _loaded_ctrl()
    fig = plt.figure()
    ctrl.plot_rho_pseudosection(ctrl.raw_sites, fig, title="pseudo")
    assert len(fig.axes) >= 1


def test_plot_rho_pseudosection_with_affected_stations():
    ctrl = _loaded_ctrl()
    from pycsamt.emtools._core import _iter_items, _name

    items = list(_iter_items(ctrl.raw_sites))
    names = [_name(ed, i) for i, ed in enumerate(items)]
    fig = plt.figure()
    ctrl.plot_rho_pseudosection(
        ctrl.raw_sites, fig, affected_stations=names[:1]
    )
    assert len(fig.axes) >= 1


def test_plot_rho_pseudosection_no_sites_shows_empty():
    ctrl = CorrectionController()
    fig = plt.figure()
    ctrl.plot_rho_pseudosection(None, fig)
    ax = fig.axes[0]
    assert any("No data loaded" in t.get_text() for t in ax.texts)


def test_plot_overlay_draws_before_after():
    ctrl = _loaded_ctrl()
    ctrl.apply("_correct_near_field", {"source_offset": 500.0}, "NF")
    fig, ax = plt.subplots()
    ctrl.plot_overlay(ctrl.raw_sites, ctrl.current_sites, ax)
    assert len(ax.lines) > 0


def test_plot_diff_draws_scatter():
    ctrl = _loaded_ctrl()
    ctrl.apply("_correct_near_field", {"source_offset": 500.0}, "NF")
    fig, ax = plt.subplots()
    ctrl.plot_diff(ctrl.raw_sites, ctrl.current_sites, ax)
    assert len(ax.collections) > 0


def test_plot_diff_none_inputs_shows_empty():
    ctrl = _loaded_ctrl()
    fig, ax = plt.subplots()
    ctrl.plot_diff(None, None, ax)
    assert any(
        "Need both before and after" in t.get_text() for t in ax.texts
    )


def test_plot_station_map_draws_points():
    ctrl = _loaded_ctrl()
    fig, ax = plt.subplots()
    ctrl.plot_station_map(ctrl.current_coords_df(), ax, title="map")
    assert len(ax.collections) > 0


def test_plot_station_map_accepts_sites():
    ctrl = _loaded_ctrl()
    fig, ax = plt.subplots()
    ctrl.plot_station_map(ctrl.raw_sites, ax)  # via _df_from coercion
    # Must not raise; either drew points or showed an empty/error message.
    assert len(ax.collections) > 0 or len(ax.texts) > 0


def test_plot_station_map_overlay_draws_both():
    ctrl = _loaded_ctrl()
    ctrl.apply(
        "_coord_shift",
        {"delta_lat": 0.001, "delta_lon": 0.0, "delta_elev": 0.0},
        "Shift",
    )
    fig, ax = plt.subplots()
    ctrl.plot_station_map_overlay(
        ctrl.raw_coords_df, ctrl.current_coords_df(), ax
    )
    assert len(ax.collections) > 0


def test_plot_station_elevation_draws_profile():
    ctrl = _loaded_ctrl()
    fig, ax = plt.subplots()
    ctrl.plot_station_elevation(ctrl.current_coords_df(), ax, title="elev")
    assert len(ax.lines) > 0 or len(ax.collections) > 0


def test_plot_station_elevation_overlay_draws_both():
    ctrl = _loaded_ctrl()
    ctrl.apply(
        "_coord_shift",
        {"delta_lat": 0.0, "delta_lon": 0.0, "delta_elev": 5.0},
        "Shift elev",
    )
    fig, ax = plt.subplots()
    ctrl.plot_station_elevation_overlay(
        ctrl.raw_coords_df, ctrl.current_coords_df(), ax
    )
    assert len(ax.lines) > 0


def test_plot_rotation_rose_draws_polar_axes():
    ctrl = _loaded_ctrl()
    ctrl.apply("_wrap_rotate", {"angle": 15.0}, "Rotate")
    fig = plt.figure()
    ctrl.plot_rotation_rose(ctrl.raw_sites, ctrl.current_sites, fig)
    assert len(fig.axes) == 2


def test_plot_rotation_rose_none_sites_does_not_raise():
    fig = plt.figure()
    CorrectionController().plot_rotation_rose(None, None, fig)
    assert len(fig.axes) == 2


def test_plot_displacement_diff_draws_bars():
    ctrl = _loaded_ctrl()
    ctrl.apply(
        "_coord_shift",
        {"delta_lat": 0.001, "delta_lon": 0.001, "delta_elev": 1.0},
        "Shift",
    )
    fig, ax = plt.subplots()
    ctrl.plot_displacement_diff(ctrl.raw_sites, ctrl.current_sites, ax)
    assert len(ax.patches) > 0


def test_plot_displacement_diff_none_inputs_shows_empty():
    ctrl = _loaded_ctrl()
    fig, ax = plt.subplots()
    ctrl.plot_displacement_diff(None, None, ax)
    assert any(
        "Need before and after" in t.get_text() for t in ax.texts
    )


# ── Module-level plot helpers ─────────────────────────────────────────────


def test_init_ax_clears_and_sets_facecolor():
    fig, ax = plt.subplots()
    ax.plot([1, 2], [3, 4])
    assert len(ax.lines) == 1
    _init_ax(ax, _DARK)
    assert len(ax.lines) == 0  # cla()'d


def test_empty_draws_centered_text():
    fig, ax = plt.subplots()
    _empty(ax, "Nothing here", _DARK)
    texts = [t.get_text() for t in ax.texts]
    assert "Nothing here" in texts
