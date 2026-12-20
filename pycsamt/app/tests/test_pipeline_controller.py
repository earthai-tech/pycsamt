# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""
Tests for PipelineController, PipelineStep dataclasses and the 8-step
pipeline catalogue.

Real data
---------
data/3edis — 3 real EDI files, used to exercise the full execute_step()
dispatch (_run_step) across the pipeline's default and alternate methods.

Known bugs found while writing these tests (NOT fixed here — library code
is out of scope):

* pipeline_controller.py ~L827 — Export step calls
  ``et.export_edis(edis, savepath=folder)`` but
  ``emtools.export_edis(edi_objs, new_z, savepath=None, **kws)`` requires a
  ``new_z`` positional argument. The Export step therefore always raises
  ``TypeError`` with real Sites data. See
  ``test_export_step_new_z_signature_mismatch_is_current_behavior`` below,
  which pins the current (broken) behavior rather than papering over it.

* pipeline_controller.py ~L669 — Frequency Edit step's "regrid" method
  calls ``et.regrid_logspace(sites_in, n_freq=n)`` but
  ``emtools.regrid_logspace`` has no ``n_freq`` parameter (it takes
  ``per_decade`` / ``n_per_decade`` / ``fmin`` / ``fmax`` instead). The
  "regrid" method always raises ``TypeError``. See
  ``test_freq_edit_regrid_n_freq_signature_mismatch_is_current_behavior``.

* pipeline_controller.py ~L729-732 — Noise Removal step's "emap" method
  offers UI options ``method in {"median", "mean", "gaussian"}`` (see the
  ``MethodSpec`` for step 4 in ``_build_steps()``) but
  ``emtools.apply_emap_filter`` only accepts
  ``method in {"ama", "flma", "tma"}``. The default "median" choice always
  raises ``ValueError``. See
  ``test_noise_removal_emap_default_method_option_is_invalid``.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from pycsamt.app.desktop.controllers.pipeline_controller import (
    MethodSpec,
    ParamSpec,
    PipelineController,
    PipelineStep,
    StepStatus,
    _build_steps,
)

# ── Paths / real data ─────────────────────────────────────────────────────────

_ROOT = Path(__file__).resolve().parents[3]  # pycsamt/
_EDI_DIR = _ROOT / "data" / "3edis"
_HAS_EDIS = _EDI_DIR.exists() and any(_EDI_DIR.glob("*.edi"))


@pytest.fixture(scope="session")
def edi_sites():
    """3-station real Sites, loaded once for the whole session.

    Every emtools call exercised below defaults to ``inplace=False``, so
    it is safe to share one Sites object across many PipelineController
    instances/tests.
    """
    if not _HAS_EDIS:
        pytest.skip("data/3edis not available")
    from pycsamt.agents import MTLoaderAgent

    r = MTLoaderAgent().execute({"path": str(_EDI_DIR)})
    if getattr(r, "status", None) != "success":
        pytest.skip("MTLoaderAgent could not load data/3edis")
    return r["sites"]


def _ctrl(sites):
    ctrl = PipelineController()
    ctrl.set_input_sites(sites)
    return ctrl


def _run_default_through(ctrl, upto: int, logs=None):
    """Execute steps 0..upto (inclusive) with their default methods."""
    for i in range(upto + 1):
        ctrl.execute_step(i, logs.append if logs is not None else None)
    return ctrl


# ── StepStatus / STATUS_ICON ──────────────────────────────────────────────────


def test_step_status_members():
    assert StepStatus.PENDING.value == "pending"
    assert StepStatus.DONE.value == "done"
    assert StepStatus.ERROR.value == "error"


def test_status_icon_has_all_members():
    from pycsamt.app.desktop.controllers.pipeline_controller import (
        STATUS_ICON,
    )

    for s in StepStatus:
        assert s in STATUS_ICON
        assert isinstance(STATUS_ICON[s], str)


# ── ParamSpec / MethodSpec / PipelineStep dataclasses ─────────────────────────


def test_param_spec_defaults():
    p = ParamSpec("float", "Threshold", 0.5)
    assert p.options == []
    assert p.min_val == 0.0
    assert p.max_val == 1e9
    assert p.decimals == 3


def test_method_spec_defaults():
    m = MethodSpec("m1", "Method 1")
    assert m.params == {}


def test_pipeline_step_post_init_seeds_active_method():
    m1 = MethodSpec("a", "A", params={"x": ParamSpec("int", "X", 3)})
    step = PipelineStep(
        id=0,
        name="Test",
        description="d",
        methods=[m1],
        default_method="a",
    )
    assert step.active_method == "a"
    assert step.params == {"x": 3}


def test_pipeline_step_explicit_active_method_not_overridden():
    m1 = MethodSpec("a", "A", params={"x": ParamSpec("int", "X", 3)})
    m2 = MethodSpec("b", "B", params={"y": ParamSpec("int", "Y", 7)})
    step = PipelineStep(
        id=0,
        name="Test",
        description="d",
        methods=[m1, m2],
        default_method="a",
        active_method="b",
    )
    assert step.active_method == "b"
    # reset_params() seeds from the *active* method, not the default
    assert step.params == {"y": 7}


def test_reset_params_reseeds_from_active_method():
    m1 = MethodSpec("a", "A", params={"x": ParamSpec("int", "X", 3)})
    step = PipelineStep(
        id=0, name="T", description="d", methods=[m1], default_method="a"
    )
    step.params["x"] = 99
    step.reset_params()
    assert step.params["x"] == 3


def test_reset_params_no_matching_method_leaves_params_unchanged():
    m1 = MethodSpec("a", "A", params={"x": ParamSpec("int", "X", 3)})
    step = PipelineStep(
        id=0, name="T", description="d", methods=[m1], default_method="a"
    )
    step.active_method = "does-not-exist"
    step.params = {"stale": 1}
    step.reset_params()
    # get_method() returned None -> params untouched
    assert step.params == {"stale": 1}


def test_get_method_found_and_not_found():
    m1 = MethodSpec("a", "A")
    m2 = MethodSpec("b", "B")
    step = PipelineStep(
        id=0, name="T", description="d", methods=[m1, m2], default_method="a"
    )
    assert step.get_method("b") is m2
    assert step.get_method("nope") is None


def test_active_method_spec_property():
    m1 = MethodSpec("a", "A")
    step = PipelineStep(
        id=0, name="T", description="d", methods=[m1], default_method="a"
    )
    assert step.active_method_spec is m1
    step.active_method = "missing"
    assert step.active_method_spec is None


# ── _build_steps() catalogue ───────────────────────────────────────────────────


def test_build_steps_returns_eight():
    steps = _build_steps()
    assert len(steps) == 8


def test_build_steps_ids_sequential():
    steps = _build_steps()
    assert [s.id for s in steps] == list(range(8))


def test_build_steps_default_method_is_valid():
    for s in _build_steps():
        names = [m.name for m in s.methods]
        assert s.default_method in names, s.name


def test_build_steps_active_method_seeded():
    for s in _build_steps():
        assert s.active_method == s.default_method


def test_build_steps_load_and_export_cannot_skip():
    steps = _build_steps()
    assert steps[0].can_skip is False
    assert steps[7].can_skip is False


def test_build_steps_middle_steps_can_skip():
    steps = _build_steps()
    for s in steps[1:7]:
        assert s.can_skip is True


def test_build_steps_names():
    names = [s.name for s in _build_steps()]
    assert names == [
        "Load Data",
        "QC Screening",
        "Frequency Edit",
        "Static Shift Correction",
        "Noise Removal",
        "Strike Analysis",
        "Strike Rotation",
        "Export",
    ]


# ── PipelineController construction / readiness ───────────────────────────────


def test_controller_creates_with_eight_steps():
    ctrl = PipelineController()
    assert len(ctrl.steps) == 8


def test_is_ready_false_initially():
    assert PipelineController().is_ready() is False


def test_is_ready_true_after_set_input_sites():
    ctrl = PipelineController()
    ctrl.set_input_sites(object())
    assert ctrl.is_ready() is True


def test_set_input_sites_none_does_not_set_result_info():
    ctrl = PipelineController()
    ctrl.set_input_sites(None)
    assert ctrl.steps[0].result_info == ""


def test_set_input_sites_populates_step0_result_info(edi_sites):
    ctrl = PipelineController()
    ctrl.set_input_sites(edi_sites)
    assert "Ready" in ctrl.steps[0].result_info


def test_set_input_sites_no_result_info_when_not_current_method():
    ctrl = PipelineController()
    ctrl.steps[0].active_method = "folder"
    ctrl.set_input_sites(object())
    assert ctrl.steps[0].result_info == ""


# ── execute_step() — default-method happy path (steps 0-6) ────────────────────


def test_execute_step0_default_uses_current_sites(edi_sites):
    ctrl = _ctrl(edi_sites)
    logs = []
    out = ctrl.execute_step(0, logs.append)
    step = ctrl.steps[0]
    assert step.status == StepStatus.DONE
    assert step.output_sites is not None
    assert out is edi_sites
    assert step.elapsed_s >= 0
    assert len(logs) >= 1


def test_execute_steps_1_through_6_default_methods(edi_sites):
    ctrl = _ctrl(edi_sites)
    logs = []
    for i in range(7):  # 0..6
        out = ctrl.execute_step(i, logs.append)
        step = ctrl.steps[i]
        assert step.status == StepStatus.DONE, step.error_msg
        assert step.output_sites is not None
        assert out is not None
        assert step.elapsed_s >= 0
    assert len(logs) >= 7


def test_get_output_sites_after_partial_run(edi_sites):
    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 3)
    out = ctrl.get_output_sites()
    assert out is ctrl.steps[3].output_sites


def test_get_output_sites_falls_back_to_input_when_no_steps_run(edi_sites):
    ctrl = _ctrl(edi_sites)
    assert ctrl.get_output_sites() is edi_sites


# ── execute_step() — alternate methods (branch coverage) ──────────────────────


def test_step0_folder_missing_raises_value_error():
    ctrl = PipelineController()
    ctrl.set_input_sites(None)
    step0 = ctrl.steps[0]
    step0.active_method = "folder"
    step0.reset_params()
    step0.params["folder"] = ""
    with pytest.raises(ValueError, match="No folder selected"):
        ctrl.execute_step(0)
    assert step0.status == StepStatus.ERROR
    assert "No folder selected" in step0.error_msg


def test_step0_folder_no_edi_files_raises_value_error(tmp_path):
    ctrl = PipelineController()
    ctrl.set_input_sites(None)
    step0 = ctrl.steps[0]
    step0.active_method = "folder"
    step0.reset_params()
    step0.params["folder"] = str(tmp_path)  # empty dir, no .edi files
    with pytest.raises(ValueError, match="No EDI files found"):
        ctrl.execute_step(0)
    assert step0.status == StepStatus.ERROR


def test_step0_folder_loads_real_edis():
    ctrl = PipelineController()
    if not _HAS_EDIS:
        pytest.skip("data/3edis not available")
    ctrl.set_input_sites(None)
    step0 = ctrl.steps[0]
    step0.active_method = "folder"
    step0.reset_params()
    step0.params["folder"] = str(_EDI_DIR)
    logs = []
    out = ctrl.execute_step(0, logs.append)
    assert step0.status == StepStatus.DONE
    assert "stations" in step0.result_info
    assert out is not None
    # the controller also stashes the freshly loaded data as _sites_input
    assert ctrl._sites_input is out


def test_step1_flag_only(edi_sites):
    ctrl = _ctrl(edi_sites)
    ctrl.execute_step(0)
    step1 = ctrl.steps[1]
    step1.active_method = "flag_only"
    step1.reset_params()
    out = ctrl.execute_step(1)
    assert step1.status == StepStatus.DONE
    assert out is ctrl.steps[0].output_sites  # unchanged
    assert "unchanged" in step1.result_info


def test_step2_close_gaps(edi_sites):
    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 1)
    step2 = ctrl.steps[2]
    step2.active_method = "close_gaps"
    step2.reset_params()
    ctrl.execute_step(2)
    assert step2.status == StepStatus.DONE
    assert "Gaps closed" in step2.result_info


def test_freq_edit_regrid_n_freq_signature_mismatch_is_current_behavior(
    edi_sites,
):
    """Pins a real bug: regrid_logspace() has no n_freq kwarg (see module
    docstring). This documents current behavior — do not fix here."""
    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 1)
    step2 = ctrl.steps[2]
    step2.active_method = "regrid"
    step2.reset_params()
    with pytest.raises(TypeError, match="n_freq"):
        ctrl.execute_step(2)
    assert step2.status == StepStatus.ERROR


def test_step3_loess(edi_sites):
    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 2)
    step3 = ctrl.steps[3]
    step3.active_method = "loess"
    step3.reset_params()
    ctrl.execute_step(3)
    assert step3.status == StepStatus.DONE


def test_step3_bilateral(edi_sites):
    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 2)
    step3 = ctrl.steps[3]
    step3.active_method = "bilateral"
    step3.reset_params()
    ctrl.execute_step(3)
    assert step3.status == StepStatus.DONE


def test_step3_refmedian(edi_sites):
    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 2)
    step3 = ctrl.steps[3]
    step3.active_method = "refmedian"
    step3.reset_params()
    ctrl.execute_step(3)
    assert step3.status == StepStatus.DONE


def test_noise_removal_emap_default_method_option_is_invalid(edi_sites):
    """Pins a real bug: the "emap" MethodSpec offers
    method in {median, mean, gaussian} but apply_emap_filter only accepts
    {ama, flma, tma} (see module docstring). Documents current behavior."""
    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 3)
    step4 = ctrl.steps[4]
    step4.active_method = "emap"
    step4.reset_params()
    with pytest.raises(ValueError, match="ama.*flma.*tma"):
        ctrl.execute_step(4)
    assert step4.status == StepStatus.ERROR


def test_step4_emap_with_valid_method_override(edi_sites):
    """Exercise the emap success branch by overriding the (buggy default)
    param value with one apply_emap_filter actually accepts."""
    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 3)
    step4 = ctrl.steps[4]
    step4.active_method = "emap"
    step4.reset_params()
    step4.params["method"] = "ama"
    ctrl.execute_step(4)
    assert step4.status == StepStatus.DONE


def test_step4_rpca(edi_sites):
    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 3)
    step4 = ctrl.steps[4]
    step4.active_method = "rpca"
    step4.reset_params()
    ctrl.execute_step(4)
    assert step4.status == StepStatus.DONE
    assert "Noise removed" in step4.result_info


def test_step4_rpca_fallback_on_failure(edi_sites, monkeypatch):
    """Exercise the RPCA-failed -> remove_noise_pipeline fallback branch."""
    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 3)
    step4 = ctrl.steps[4]
    step4.active_method = "rpca"
    step4.reset_params()

    import pycsamt.emtools as et

    def _boom(*a, **k):
        raise RuntimeError("synthetic RPCA failure")

    monkeypatch.setattr(et, "rpca_offdiag_denoise", _boom)
    logs = []
    ctrl.execute_step(4, logs.append)
    assert step4.status == StepStatus.DONE
    assert any("falling back" in m.lower() for m in logs)


def test_step5_phase_tensor(edi_sites):
    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 4)
    step5 = ctrl.steps[5]
    step5.active_method = "phase_tensor"
    step5.reset_params()
    out = ctrl.execute_step(5)
    assert step5.status == StepStatus.DONE
    # strike step doesn't transform sites — it returns the input unchanged
    assert out is ctrl.steps[4].output_sites


def test_step5_sweep(edi_sites):
    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 4)
    step5 = ctrl.steps[5]
    step5.active_method = "sweep"
    step5.reset_params()
    ctrl.execute_step(5)
    assert step5.status == StepStatus.DONE


def test_step6_z_rotation(edi_sites):
    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 5)
    step6 = ctrl.steps[6]
    step6.active_method = "z_rotation"
    step6.reset_params()
    ctrl.execute_step(6)
    assert step6.status == StepStatus.DONE
    assert "Rotated" in step6.result_info


def test_step6_none_skips_rotation(edi_sites):
    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 5)
    step6 = ctrl.steps[6]
    step6.active_method = "none"
    step6.reset_params()
    out = ctrl.execute_step(6)
    assert step6.status == StepStatus.DONE
    assert "No rotation" in step6.result_info
    assert out is ctrl.steps[5].output_sites


# ── execute_step() — Export step (7) ───────────────────────────────────────────


def test_export_step_no_folder_raises_value_error(edi_sites):
    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 6)
    step7 = ctrl.steps[7]
    step7.params["folder"] = ""
    with pytest.raises(ValueError, match="No output folder selected"):
        ctrl.execute_step(7)
    assert step7.status == StepStatus.ERROR


def test_export_step_new_z_signature_mismatch_is_current_behavior(
    edi_sites, tmp_path
):
    """Pins a real bug: et.export_edis(edis, savepath=folder) omits the
    required `new_z` positional argument (see module docstring). The
    Export step currently always fails with real Sites data — documented,
    not fixed, here."""
    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 6)
    step7 = ctrl.steps[7]
    step7.params["folder"] = str(tmp_path / "export_out")
    with pytest.raises(TypeError, match="new_z"):
        ctrl.execute_step(7)
    assert step7.status == StepStatus.ERROR
    assert "new_z" in step7.error_msg
    # the output dir is still created before the failing call
    assert (tmp_path / "export_out").is_dir()


def test_export_step_success_with_patched_export_edis(
    edi_sites, tmp_path, monkeypatch
):
    """Simulate a correct export_edis() call (extra `new_z` positional) to
    exercise the success branch (result_info / log / return) without
    touching library code."""
    import pycsamt.emtools as et

    calls = {}

    def fake_export_edis(edi_objs, new_z=None, savepath=None, **kws):
        calls["n"] = len(edi_objs)
        calls["savepath"] = savepath
        return None

    monkeypatch.setattr(et, "export_edis", fake_export_edis)

    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 6)
    step7 = ctrl.steps[7]
    out_dir = tmp_path / "export_out2"
    step7.params["folder"] = str(out_dir)
    logs = []
    out = ctrl.execute_step(7, logs.append)
    assert step7.status == StepStatus.DONE
    assert "Exported" in step7.result_info
    assert out_dir.is_dir()
    assert calls["savepath"] == str(out_dir)
    assert calls["n"] >= 1
    assert any("Export complete" in m for m in logs)


def test_export_step_falls_back_to_as_list_when_no_edi_attr(
    tmp_path, monkeypatch
):
    """Covers the `if not edis: edis = list(sites_in.as_list())` branch."""
    import pycsamt.emtools as et

    monkeypatch.setattr(
        et, "export_edis", lambda edi_objs, new_z=None, savepath=None, **k: None
    )

    class FakeSitesIn:
        """Iterates plain objects (no .edi) but exposes as_list()."""

        def __iter__(self):
            return iter([object(), object()])

        def as_list(self):
            return ["a", "b", "c"]

    ctrl = PipelineController()
    ctrl.set_input_sites(FakeSitesIn())
    step7 = ctrl.steps[7]
    step7.params["folder"] = str(tmp_path / "out3")
    # Step 7 walks the chain backwards to step 6; with nothing executed yet
    # it falls back to self._sites_input (set above).
    out = ctrl.execute_step(7)
    assert step7.status == StepStatus.DONE
    assert "Exported 3" in step7.result_info


# ── reset() ─────────────────────────────────────────────────────────────────


def test_reset_clears_all_step_state(edi_sites):
    ctrl = _ctrl(edi_sites)
    _run_default_through(ctrl, 3)
    ctrl.reset()
    for step in ctrl.steps:
        assert step.status == StepStatus.PENDING
        assert step.output_sites is None
        assert step.result_info == ""
        assert step.error_msg == ""
        assert step.elapsed_s == 0.0
    assert ctrl.get_output_sites() is ctrl._sites_input


def test_reset_after_error_clears_error_msg(edi_sites):
    ctrl = _ctrl(edi_sites)
    step0 = ctrl.steps[0]
    step0.active_method = "folder"
    step0.reset_params()
    step0.params["folder"] = ""
    with pytest.raises(ValueError):
        ctrl.execute_step(0)
    assert step0.error_msg
    ctrl.reset()
    assert step0.error_msg == ""


# ── to_config() / from_config() ────────────────────────────────────────────────


def test_to_config_shape():
    ctrl = PipelineController()
    cfg = ctrl.to_config()
    assert "steps" in cfg
    assert len(cfg["steps"]) == 8
    entry = cfg["steps"][0]
    assert set(entry) == {"id", "name", "method", "params"}


def test_to_config_from_config_round_trip():
    ctrl = PipelineController()
    ctrl.steps[1].active_method = "flag_only"
    ctrl.steps[1].reset_params()
    ctrl.steps[1].params["threshold"] = 0.75
    cfg = ctrl.to_config()

    ctrl2 = PipelineController()
    ctrl2.from_config(cfg)
    assert ctrl2.steps[1].active_method == "flag_only"
    assert ctrl2.steps[1].params["threshold"] == 0.75


def test_from_config_ignores_unknown_step_id():
    ctrl = PipelineController()
    # Must not raise even though id=99 is out of range.
    ctrl.from_config({"steps": [{"id": 99, "method": "x", "params": {}}]})


def test_from_config_ignores_entry_without_id():
    ctrl = PipelineController()
    ctrl.from_config({"steps": [{"method": "x", "params": {}}]})  # no "id"


def test_from_config_ignores_unknown_param_keys():
    ctrl = PipelineController()
    ctrl.from_config(
        {
            "steps": [
                {
                    "id": 1,
                    "method": "drop_low_conf",
                    "params": {"not_a_real_param": 123, "threshold": 0.9},
                }
            ]
        }
    )
    assert "not_a_real_param" not in ctrl.steps[1].params
    assert ctrl.steps[1].params["threshold"] == 0.9


def test_from_config_missing_method_uses_default():
    ctrl = PipelineController()
    ctrl.from_config({"steps": [{"id": 2, "params": {}}]})
    assert ctrl.steps[2].active_method == ctrl.steps[2].default_method


def test_from_config_empty_dict_is_noop():
    ctrl = PipelineController()
    before = [s.active_method for s in ctrl.steps]
    ctrl.from_config({})
    after = [s.active_method for s in ctrl.steps]
    assert before == after


# ── get_output_sites() ─────────────────────────────────────────────────────────


def test_get_output_sites_none_when_nothing_set():
    ctrl = PipelineController()
    assert ctrl.get_output_sites() is None


# ── _n() static helper ──────────────────────────────────────────────────────────


def test_n_helper_with_list():
    assert PipelineController._n([1, 2, 3]) == 3


def test_n_helper_with_empty_list():
    assert PipelineController._n([]) == 0


def test_n_helper_with_none_returns_zero():
    assert PipelineController._n(None) == 0


def test_n_helper_with_generator():
    assert PipelineController._n(x for x in range(5)) == 5


# ── _coerce_sites() static helper ───────────────────────────────────────────────


class _FakeSites:
    def as_list(self):
        return []


class _Wrapper:
    def __init__(self, inner):
        self.sites = inner


class _DataWrapper:
    def __init__(self, inner):
        self.data = inner


def test_coerce_sites_none_returns_fallback():
    fallback = object()
    assert PipelineController._coerce_sites(None, fallback) is fallback


def test_coerce_sites_already_sites_like_returned_as_is():
    s = _FakeSites()
    assert PipelineController._coerce_sites(s, object()) is s


def test_coerce_sites_unwraps_sites_attr():
    inner = _FakeSites()
    wrapped = _Wrapper(inner)
    assert PipelineController._coerce_sites(wrapped, object()) is inner


def test_coerce_sites_unwraps_data_attr():
    inner = _FakeSites()
    wrapped = _DataWrapper(inner)
    assert PipelineController._coerce_sites(wrapped, object()) is inner


def test_coerce_sites_falls_back_when_unrecognized():
    fallback = object()
    assert PipelineController._coerce_sites("not sites-like", fallback) is fallback


def test_coerce_sites_falls_back_when_wrapper_inner_not_sites_like():
    fallback = object()
    wrapped = _Wrapper("plain string, no as_list")
    assert PipelineController._coerce_sites(wrapped, fallback) is fallback


# ── No-handler branch (defensive) ───────────────────────────────────────────────


def test_run_step_unknown_id_raises_value_error(edi_sites):
    """_run_step() has no dispatch branch beyond 0-7; simulate an
    out-of-range id by calling the private method directly."""
    ctrl = _ctrl(edi_sites)
    from pycsamt.app.desktop.controllers.pipeline_controller import (
        PipelineStep,
    )

    bogus_step = PipelineStep(
        id=42,
        name="Bogus",
        description="d",
        methods=[MethodSpec("x", "X")],
        default_method="x",
    )
    with pytest.raises(ValueError, match="No handler for step"):
        ctrl._run_step(bogus_step, edi_sites, lambda m: None)
