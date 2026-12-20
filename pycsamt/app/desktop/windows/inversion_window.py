# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""
InversionWindow — full 1-D / 2-D / 3-D MT inversion panel.

Three-panel layout (left params | right content)
────────────────────────────────────────────────
Left (290 px)
  • Dimension      : 1D / 2D / 3D radio buttons
  • Block A        : Traditional solver (Occam2D · ModEM · MARE2DEM)
                     config QStackedWidget per solver
  • Block B        : AI solver (EMInverter1D · EMInverter2D · GCNInverter3D)
                     config QStackedWidget per solver
  • Starting model : initial ρ + "← From Forward" load button
  • Data           : station list, TE/TM modes, freq range
  • Output         : working directory + Browse
  • [▶ Run]  [■ Stop]

Right (tabs)
  • Log         : live QPlainTextEdit + QProgressBar
  • Model       : resistivity result canvas
  • Fit         : observed vs. predicted response canvas
  • Convergence : RMS / loss vs. iteration canvas
"""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QAbstractItemView,
    QButtonGroup,
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QPlainTextEdit,
    QProgressBar,
    QPushButton,
    QRadioButton,
    QSizePolicy,
    QSpinBox,
    QStackedWidget,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from pycsamt.app.desktop.panels.section_panel import SectionPanel
from pycsamt.app.desktop.widgets.canvas_stack import CanvasResultView
from pycsamt.app.desktop.windows._base import (
    PanelWindow,
    icon_button,
    make_group,
)

logger = logging.getLogger(__name__)

# ── Dimension availability maps ───────────────────────────────────────────────
# Which solvers are valid for each dimension
_TRAD_FOR_DIM = {
    "1D": [],  # no traditional 1-D solver
    "2D": ["occam2d", "modem", "mare2dem"],
    "3D": ["modem"],
}
_AI_FOR_DIM = {
    "1D": ["inv1d"],
    "2D": ["inv2d"],
    "3D": ["inv3d"],
}


def _spin(value, lo, hi, decimals=0, step=1.0) -> QDoubleSpinBox:
    sb = QDoubleSpinBox()
    sb.setRange(lo, hi)
    sb.setDecimals(decimals)
    sb.setSingleStep(step)
    sb.setValue(value)
    sb.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
    return sb


def _ispin(value, lo, hi) -> QSpinBox:
    sb = QSpinBox()
    sb.setRange(lo, hi)
    sb.setValue(value)
    sb.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
    return sb


# ═════════════════════════════════════════════════════════════════════════════
# InversionWindow
# ═════════════════════════════════════════════════════════════════════════════


class InversionWindow(PanelWindow):
    """
    Full 1-D / 2-D / 3-D MT inversion panel window.

    Replaces the old ``InversionWizardDialog``.  Stays open as a floating
    window so the user can monitor long runs while using other panels.
    """

    # Emitted when a result is ready (payload for external consumers)
    result_ready = Signal(dict)

    def __init__(self, parent: QWidget | None = None) -> None:
        self._sites = None
        self._worker = None
        self._starting_model: dict | None = None

        super().__init__(
            title="Inversion",
            session_key="inversion_window",
            params_width=295,
            icon_name="inversion",
            parent=parent,
        )
        self.resize(1260, 820)

        # Wire dim + engine selectors (widgets already built by super)
        self._dim_group.buttonClicked.connect(self._on_dim_changed)
        self._engine_group.buttonClicked.connect(self._on_engine_changed)
        self._on_dim_changed()

    # =========================================================================
    # PanelWindow overrides
    # =========================================================================

    def _build_params(self, layout: QVBoxLayout) -> None:
        self._build_dim_selector(layout)
        self._build_engine_selector(layout)
        self._build_starting_model_group(layout)
        self._build_data_group(layout)
        self._build_output_group(layout)
        self._build_run_buttons(layout)

    def _build_content(self, layout: QVBoxLayout) -> None:
        self._tabs = QTabWidget()
        self._tabs.setObjectName("InversionTabWidget")

        self._tab_log = self._build_log_tab()
        self._tab_model_view = CanvasResultView(
            toolbar=True,
            empty_title="No model yet",
            empty_reason="Run an inversion to see the resistivity model.",
        )
        self._tab_fit_view = CanvasResultView(
            toolbar=True,
            empty_title="No fit data yet",
            empty_reason="Run an inversion to compare observed and modeled responses.",
        )
        self._tab_convergence_view = CanvasResultView(
            toolbar=True,
            empty_title="No convergence data yet",
            empty_reason="Run an inversion to see RMS/loss vs. iteration.",
        )
        self._tab_model = self._tab_model_view.canvas
        self._tab_fit = self._tab_fit_view.canvas
        self._tab_convergence = self._tab_convergence_view.canvas
        # Publication-quality 2-D section viewer (ρ range, depth clip,
        # colormap, topography drape, comparison overlay, export) — a
        # strict upgrade over the "Model" tab's single inline plot, and
        # independently loadable via its own "Load Result…" button, not
        # only from a run started in this window. Occam2D-shaped results
        # only (rho_2d/mesh.x_nodes/z_nodes/station_x); ModEM/MARE2DEM
        # results use a different shape and are not pushed into it.
        self._tab_section = SectionPanel()
        # Per-station RMS misfit map — ModEM only (needs data_obs/data_pred
        # with per-station geo/grid coordinates); complements the
        # RMS-vs-iteration curve on the Convergence tab by showing *where*
        # the fit is poor, not just how it evolved.
        self._tab_misfitmap_view = CanvasResultView(
            toolbar=True,
            empty_title="No misfit map yet",
            empty_reason="Run a ModEM inversion to see per-station RMS in plan view.",
        )
        self._tab_misfitmap = self._tab_misfitmap_view.canvas

        for canvas in (
            self._tab_model,
            self._tab_fit,
            self._tab_convergence,
            self._tab_misfitmap,
        ):
            canvas.set_refresh_callback(
                self._on_run,
                tooltip="Rerun inversion — repeats the full solve",
            )

        self._tabs.addTab(self._tab_log, "Log")
        self._tabs.addTab(self._tab_model_view, "Model")
        self._tabs.addTab(self._tab_section, "2-D Section")
        self._tabs.addTab(self._tab_fit_view, "Fit")
        self._tabs.addTab(self._tab_convergence_view, "Convergence")
        self._tabs.addTab(self._tab_misfitmap_view, "Misfit Map")

        layout.addWidget(self._tabs)

    # =========================================================================
    # Left-panel builders
    # =========================================================================

    # ── Dimension ──────────────────────────────────────────────────────────

    def _build_dim_selector(self, layout: QVBoxLayout) -> None:
        grp, lay = make_group("Dimension")
        row = QHBoxLayout()
        self._dim_group = QButtonGroup(self)
        for label in ("1D", "2D", "3D"):
            rb = QRadioButton(label)
            rb.setProperty("dim", label)
            if label == "2D":
                rb.setChecked(True)
            self._dim_group.addButton(rb)
            row.addWidget(rb)
        lay.addLayout(row)
        layout.addWidget(grp)

    # ── Engine selectors (Traditional + AI) ────────────────────────────────

    def _build_engine_selector(self, layout: QVBoxLayout) -> None:
        self._engine_group = QButtonGroup(
            self
        )  # global: only one engine active

        # ── Block A: Traditional ──────────────────────────────────────
        grp_a, lay_a = make_group("Traditional Solvers")

        self._rb_occam2d = QRadioButton("Occam2D  (2D)")
        self._rb_modem = QRadioButton("ModEM    (2D / 3D)")
        self._rb_mare2dem = QRadioButton("MARE2DEM (2D)")
        self._rb_occam2d.setProperty("engine", "occam2d")
        self._rb_modem.setProperty("engine", "modem")
        self._rb_mare2dem.setProperty("engine", "mare2dem")
        self._rb_modem.setChecked(True)

        for rb in (self._rb_occam2d, self._rb_modem, self._rb_mare2dem):
            self._engine_group.addButton(rb)
            lay_a.addWidget(rb)

        # Stacked config per traditional solver
        self._trad_stack = QStackedWidget()
        self._trad_stack.addWidget(self._build_cfg_occam2d())  # 0
        self._trad_stack.addWidget(self._build_cfg_modem())  # 1
        self._trad_stack.addWidget(self._build_cfg_mare2dem())  # 2
        lay_a.addWidget(self._trad_stack)
        layout.addWidget(grp_a)

        # ── Block B: AI ────────────────────────────────────────────────
        grp_b, lay_b = make_group("AI Inversion")

        self._rb_inv1d = QRadioButton("EMInverter1D  ResNet/CNN/FCN")
        self._rb_inv2d = QRadioButton("EMInverter2D  U-Net")
        self._rb_inv3d = QRadioButton("GCNInverter3D  Graph NN")
        self._rb_inv1d.setProperty("engine", "inv1d")
        self._rb_inv2d.setProperty("engine", "inv2d")
        self._rb_inv3d.setProperty("engine", "inv3d")

        for rb in (self._rb_inv1d, self._rb_inv2d, self._rb_inv3d):
            self._engine_group.addButton(rb)
            lay_b.addWidget(rb)

        self._ai_stack = QStackedWidget()
        self._ai_stack.addWidget(self._build_cfg_inv1d())  # 0
        self._ai_stack.addWidget(self._build_cfg_inv2d())  # 1
        self._ai_stack.addWidget(self._build_cfg_inv3d())  # 2
        lay_b.addWidget(self._ai_stack)
        layout.addWidget(grp_b)

        # Wire engine → stacked pages
        self._rb_occam2d.toggled.connect(
            lambda c: self._trad_stack.setCurrentIndex(0) if c else None
        )
        self._rb_modem.toggled.connect(
            lambda c: self._trad_stack.setCurrentIndex(1) if c else None
        )
        self._rb_mare2dem.toggled.connect(
            lambda c: self._trad_stack.setCurrentIndex(2) if c else None
        )
        self._rb_inv1d.toggled.connect(
            lambda c: self._ai_stack.setCurrentIndex(0) if c else None
        )
        self._rb_inv2d.toggled.connect(
            lambda c: self._ai_stack.setCurrentIndex(1) if c else None
        )
        self._rb_inv3d.toggled.connect(
            lambda c: self._ai_stack.setCurrentIndex(2) if c else None
        )

    # ── Traditional config panels ───────────────────────────────────────────

    def _build_cfg_occam2d(self) -> QWidget:
        w = QWidget()
        f = QFormLayout(w)
        f.setSpacing(3)
        self._occ_n_layers = _ispin(30, 5, 100)
        self._occ_n_air = _ispin(5, 1, 20)
        self._occ_cell_h = _spin(100.0, 10.0, 10000.0, 0, 10.0)
        self._occ_depth_scale = _spin(1.2, 1.01, 2.0, 2, 0.01)
        self._occ_max_iter = _ispin(100, 1, 500)
        self._occ_target_rms = _spin(1.0, 0.1, 50.0, 2, 0.1)
        self._occ_init_rho = _spin(100.0, 1.0, 1e5, 1, 10.0)
        self._occ_err_rho = _spin(0.05, 0.001, 1.0, 3, 0.01)
        self._occ_err_phase = _spin(0.5, 0.001, 10.0, 2, 0.1)
        self._occ_binary = QLineEdit()
        self._occ_binary.setPlaceholderText("occam2d binary path (optional)")
        btn_bin = QPushButton("…")
        btn_bin.setFixedWidth(26)
        btn_bin.clicked.connect(lambda: self._browse_binary(self._occ_binary))
        bin_row = QHBoxLayout()
        bin_row.addWidget(self._occ_binary)
        bin_row.addWidget(btn_bin)
        bin_w = QWidget()
        bin_w.setLayout(bin_row)
        f.addRow("Layers:", self._occ_n_layers)
        f.addRow("Air layers:", self._occ_n_air)
        f.addRow("Cell size h (m):", self._occ_cell_h)
        f.addRow("Depth scale:", self._occ_depth_scale)
        f.addRow("Max iter:", self._occ_max_iter)
        f.addRow("Target RMS:", self._occ_target_rms)
        f.addRow("Init ρ (Ω·m):", self._occ_init_rho)
        f.addRow("Err floor ρ:", self._occ_err_rho)
        f.addRow("Err floor φ (°):", self._occ_err_phase)
        f.addRow("Binary:", bin_w)
        return w

    def _build_cfg_modem(self) -> QWidget:
        w = QWidget()
        f = QFormLayout(w)
        f.setSpacing(3)
        self._mod_mode = QComboBox()
        self._mod_mode.addItems(["2D", "3D"])
        self._mod_nx = _ispin(30, 5, 200)
        self._mod_nz = _ispin(30, 5, 200)
        self._mod_n_air = _ispin(5, 1, 20)
        self._mod_cell_h = _spin(500.0, 10.0, 50000.0, 0, 50.0)
        self._mod_max_iter = _ispin(100, 1, 500)
        self._mod_target = _spin(1.0, 0.1, 50.0, 2, 0.1)
        self._mod_init_rho = _spin(100.0, 1.0, 1e5, 1, 10.0)
        self._mod_smooth_x = _spin(0.3, 0.01, 1.0, 2, 0.05)
        self._mod_smooth_z = _spin(0.3, 0.01, 1.0, 2, 0.05)
        self._mod_binary = QLineEdit()
        self._mod_binary.setPlaceholderText("ModEM binary path (optional)")
        btn_bin = QPushButton("…")
        btn_bin.setFixedWidth(26)
        btn_bin.clicked.connect(lambda: self._browse_binary(self._mod_binary))
        bin_row = QHBoxLayout()
        bin_row.addWidget(self._mod_binary)
        bin_row.addWidget(btn_bin)
        bin_w = QWidget()
        bin_w.setLayout(bin_row)
        f.addRow("Mode:", self._mod_mode)
        f.addRow("nx (x cells):", self._mod_nx)
        f.addRow("nz (z cells):", self._mod_nz)
        f.addRow("Air layers:", self._mod_n_air)
        f.addRow("Cell size h (m):", self._mod_cell_h)
        f.addRow("Max iter:", self._mod_max_iter)
        f.addRow("Target RMS:", self._mod_target)
        f.addRow("Init ρ (Ω·m):", self._mod_init_rho)
        f.addRow("Smooth X:", self._mod_smooth_x)
        f.addRow("Smooth Z:", self._mod_smooth_z)
        f.addRow("Binary:", bin_w)
        return w

    def _build_cfg_mare2dem(self) -> QWidget:
        w = QWidget()
        f = QFormLayout(w)
        f.setSpacing(3)
        self._m2d_max_iter = _ispin(30, 1, 200)
        self._m2d_target = _spin(1.0, 0.1, 50.0, 2, 0.1)
        self._m2d_init_rho = _spin(100.0, 1.0, 1e5, 1, 10.0)
        self._m2d_use_mpi = QCheckBox("Use MPI")
        self._m2d_n_procs = _ispin(4, 1, 128)
        self._m2d_binary = QLineEdit()
        self._m2d_binary.setPlaceholderText("MARE2DEM binary path (optional)")
        btn_bin = QPushButton("…")
        btn_bin.setFixedWidth(26)
        btn_bin.clicked.connect(lambda: self._browse_binary(self._m2d_binary))
        bin_row = QHBoxLayout()
        bin_row.addWidget(self._m2d_binary)
        bin_row.addWidget(btn_bin)
        bin_w = QWidget()
        bin_w.setLayout(bin_row)
        f.addRow("Max iter:", self._m2d_max_iter)
        f.addRow("Target RMS:", self._m2d_target)
        f.addRow("Init ρ (Ω·m):", self._m2d_init_rho)
        f.addRow("", self._m2d_use_mpi)
        f.addRow("MPI procs:", self._m2d_n_procs)
        f.addRow("Binary:", bin_w)
        return w

    # ── AI config panels ────────────────────────────────────────────────────

    def _build_cfg_inv1d(self) -> QWidget:
        w = QWidget()
        f = QFormLayout(w)
        f.setSpacing(3)
        self._ai1_arch = QComboBox()
        self._ai1_arch.addItems(["resnet", "cnn1d", "fcn"])
        self._ai1_solver = QComboBox()
        self._ai1_solver.addItems(["mt1d", "csamt1d", "tem1d"])
        self._ai1_n_layers = _ispin(5, 2, 20)
        self._ai1_n_samples = _ispin(2000, 100, 50000)
        self._ai1_epochs = _ispin(60, 5, 500)
        self._ai1_batch = _ispin(256, 8, 2048)
        self._ai1_lr = _spin(1e-3, 1e-5, 1e-1, 5, 1e-4)
        self._ai1_noise = _spin(0.05, 0.0, 0.5, 3, 0.01)
        self._ai1_geology = QComboBox()
        self._ai1_geology.addItems(
            [
                "(none)",
                "sedimentary",
                "crystalline",
                "geothermal",
                "marine",
                "permafrost",
                "basement",
                "coastal",
                "evaporite",
                "hydrothermal",
                "laterite",
                "mineralized",
                "porphyry",
                "volcanic",
            ]
        )
        f.addRow("Architecture:", self._ai1_arch)
        f.addRow("Solver:", self._ai1_solver)
        f.addRow("n_layers:", self._ai1_n_layers)
        f.addRow("Train samples:", self._ai1_n_samples)
        f.addRow("Epochs:", self._ai1_epochs)
        f.addRow("Batch size:", self._ai1_batch)
        f.addRow("Learning rate:", self._ai1_lr)
        f.addRow("Noise level:", self._ai1_noise)
        f.addRow("Geology prior:", self._ai1_geology)
        return w

    def _build_cfg_inv2d(self) -> QWidget:
        # Trains/predicts through pycsamt.agents.inv2d_agent.Inv2DAgent
        # (EMInverter2D U-Net), not a hand-rolled dataset/training path --
        # batch size and learning rate are fixed internally by the agent
        # (see its own execute()), so no widgets are exposed for them here;
        # exposing controls the agent silently ignores would be misleading.
        w = QWidget()
        f = QFormLayout(w)
        f.setSpacing(3)
        self._ai2_physics = QComboBox()
        self._ai2_physics.addItems(["mt1d (fast, tiled 1-D)", "mt2d (2-D finite-difference)"])
        self._ai2_n_comp = _ispin(2, 1, 8)
        self._ai2_n_depth = _ispin(40, 10, 200)
        self._ai2_n_sta = _ispin(20, 2, 100)
        self._ai2_n_freq = _ispin(32, 8, 128)
        self._ai2_n_samples = _ispin(500, 50, 10000)
        self._ai2_epochs = _ispin(40, 5, 300)
        f.addRow("Physics:", self._ai2_physics)
        f.addRow("n_components:", self._ai2_n_comp)
        f.addRow("n_depth:", self._ai2_n_depth)
        f.addRow("Stations/profile:", self._ai2_n_sta)
        f.addRow("n_freqs:", self._ai2_n_freq)
        f.addRow("Train profiles:", self._ai2_n_samples)
        f.addRow("Epochs:", self._ai2_epochs)
        return w

    def _build_cfg_inv3d(self) -> QWidget:
        # Trains/predicts through pycsamt.agents.inv3d_agent.Inv3DAgent
        # (GCNInverter3D) -- n_features is derived internally from n_freqs
        # (4 components x n_freqs) and station count/coordinates come from
        # the real loaded survey, not a configurable synthetic count, so
        # neither has a widget here (see the agent's own execute()).
        w = QWidget()
        f = QFormLayout(w)
        f.setSpacing(3)
        self._ai3_physics = QComboBox()
        self._ai3_physics.addItems(["mt1d (fast, tiled 1-D)", "mt3d (3-D finite-difference, small grid)"])
        self._ai3_n_layers = _ispin(5, 2, 20)
        self._ai3_hidden = QLineEdit("256,128,64")
        self._ai3_hidden.setToolTip("Hidden layer sizes, comma-separated")
        self._ai3_dropout = _spin(0.1, 0.0, 0.9, 2, 0.05)
        self._ai3_n_samples = _ispin(300, 50, 5000)
        self._ai3_epochs = _ispin(40, 5, 300)
        self._ai3_radius = _spin(5000.0, 100.0, 1e6, 0, 500.0)
        f.addRow("Physics:", self._ai3_physics)
        f.addRow("n_layers:", self._ai3_n_layers)
        f.addRow("Hidden layers:", self._ai3_hidden)
        f.addRow("Dropout:", self._ai3_dropout)
        f.addRow("Train profiles:", self._ai3_n_samples)
        f.addRow("Epochs:", self._ai3_epochs)
        f.addRow("Graph radius (m):", self._ai3_radius)
        return w

    # ── Starting model ──────────────────────────────────────────────────────

    def _build_starting_model_group(self, layout: QVBoxLayout) -> None:
        grp, lay = make_group("Starting Model")
        f = QFormLayout()
        f.setSpacing(3)
        self._init_rho = _spin(100.0, 0.1, 1e5, 1, 10.0)
        f.addRow("Init ρ (Ω·m):", self._init_rho)
        lay.addLayout(f)

        self._fwd_model_label = QLabel("(no model from Forward)")
        self._fwd_model_label.setWordWrap(True)
        self._fwd_model_label.setObjectName("FwdModelLabel")
        lay.addWidget(self._fwd_model_label)

        btn_clear = QPushButton("✕ Clear Forward model")
        btn_clear.clicked.connect(self._clear_starting_model)
        lay.addWidget(btn_clear)
        layout.addWidget(grp)

    # ── Data ────────────────────────────────────────────────────────────────

    def _build_data_group(self, layout: QVBoxLayout) -> None:
        grp, lay = make_group("Data")

        # Station list
        self._station_list = QListWidget()
        self._station_list.setSelectionMode(
            QAbstractItemView.SelectionMode.ExtendedSelection
        )
        self._station_list.setMaximumHeight(110)
        lay.addWidget(QLabel("Stations (Ctrl-click to select):"))
        lay.addWidget(self._station_list)

        # Modes
        mode_row = QHBoxLayout()
        self._mode_te = QCheckBox("TE (xy)")
        self._mode_te.setChecked(True)
        self._mode_tm = QCheckBox("TM (yx)")
        self._mode_tm.setChecked(True)
        mode_row.addWidget(self._mode_te)
        mode_row.addWidget(self._mode_tm)
        lay.addLayout(mode_row)

        # Frequency range
        f = QFormLayout()
        f.setSpacing(3)
        self._f_min = _spin(1e-3, 1e-4, 1e3, 4, 1e-4)
        self._f_max = _spin(1e3, 1e-3, 1e6, 1, 10.0)
        f.addRow("f_min (Hz):", self._f_min)
        f.addRow("f_max (Hz):", self._f_max)
        lay.addLayout(f)

        layout.addWidget(grp)

    # ── Output dir ──────────────────────────────────────────────────────────

    def _build_output_group(self, layout: QVBoxLayout) -> None:
        grp, lay = make_group("Output Directory")
        row = QHBoxLayout()
        self._workdir_edit = QLineEdit()
        self._workdir_edit.setPlaceholderText("Select working directory…")
        btn = QPushButton("Browse…")
        btn.clicked.connect(self._browse_workdir)
        row.addWidget(self._workdir_edit)
        row.addWidget(btn)
        lay.addLayout(row)
        layout.addWidget(grp)

    # ── Run / Stop buttons ──────────────────────────────────────────────────

    def _build_run_buttons(self, layout: QVBoxLayout) -> None:
        row = QHBoxLayout()
        self._btn_run = icon_button("▶  Run", "results", "Start inversion")
        self._btn_stop = icon_button("■  Stop", "export", "Stop inversion")
        self._btn_run.setObjectName("RunButton")
        self._btn_stop.setEnabled(False)
        self._btn_run.clicked.connect(self._on_run)
        self._btn_stop.clicked.connect(self._on_stop)
        row.addWidget(self._btn_run)
        row.addWidget(self._btn_stop)
        layout.addLayout(row)

        self._run_status = QLabel("")
        self._run_status.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self._run_status.setObjectName("RunStatusLabel")
        layout.addWidget(self._run_status)

    # =========================================================================
    # Right panel: log tab
    # =========================================================================

    def _build_log_tab(self) -> QWidget:
        w = QWidget()
        v = QVBoxLayout(w)
        v.setContentsMargins(4, 4, 4, 4)
        v.setSpacing(4)

        self._log_edit = QPlainTextEdit()
        self._log_edit.setReadOnly(True)
        self._log_edit.setMaximumBlockCount(4000)
        self._log_edit.setObjectName("InversionLog")
        v.addWidget(self._log_edit)

        self._progress_bar = QProgressBar()
        self._progress_bar.setRange(0, 100)
        self._progress_bar.setVisible(False)
        v.addWidget(self._progress_bar)
        return w

    # =========================================================================
    # Dimension switching
    # =========================================================================

    def _current_dim(self) -> str:
        btn = self._dim_group.checkedButton()
        return btn.property("dim") if btn else "2D"

    def _on_dim_changed(self, *_) -> None:
        dim = self._current_dim()
        trad_ok = _TRAD_FOR_DIM[dim]
        ai_ok = _AI_FOR_DIM[dim]

        for rb, key in [
            (self._rb_occam2d, "occam2d"),
            (self._rb_modem, "modem"),
            (self._rb_mare2dem, "mare2dem"),
        ]:
            rb.setEnabled(key in trad_ok)

        for rb, key in [
            (self._rb_inv1d, "inv1d"),
            (self._rb_inv2d, "inv2d"),
            (self._rb_inv3d, "inv3d"),
        ]:
            rb.setEnabled(key in ai_ok)

        # Auto-select a valid engine if current is now disabled
        checked = self._engine_group.checkedButton()
        if checked and not checked.isEnabled():
            # pick first available
            for rb in self._engine_group.buttons():
                if rb.isEnabled():
                    rb.setChecked(True)
                    break
        self._on_engine_changed()

    def _on_engine_changed(self, *_) -> None:
        btn = self._engine_group.checkedButton()
        if btn is None:
            return
        engine = btn.property("engine")
        # Show/hide stacked config widgets
        trad_engines = {"occam2d", "modem", "mare2dem"}
        if engine in trad_engines:
            self._trad_stack.setVisible(True)
            self._ai_stack.setVisible(False)
        else:
            self._trad_stack.setVisible(False)
            self._ai_stack.setVisible(True)

    def _current_engine(self) -> str:
        btn = self._engine_group.checkedButton()
        return btn.property("engine") if btn else "modem"

    # =========================================================================
    # Starting model (from ForwardModelWindow)
    # =========================================================================

    def load_starting_model(self, payload: dict) -> None:
        """Called by MainWindow when ForwardModelWindow.send_to_inversion fires."""
        self._starting_model = payload
        dim = payload.get("dim", "?")
        rho_list = payload.get("resistivity", [])
        label = f"Forward model: dim={dim}"
        if rho_list:
            label += f", {len(rho_list)} layers"
        self._fwd_model_label.setText(label)
        # Propagate init_rho from first layer if 1D
        if rho_list:
            self._init_rho.setValue(float(rho_list[0]))
        # Switch inversion dim to match
        for btn in self._dim_group.buttons():
            if btn.property("dim") == dim:
                btn.setChecked(True)
        self._on_dim_changed()
        self._log(f"Starting model received from Forward ({label}).")
        self._tabs.setCurrentIndex(0)  # show log tab

    def _clear_starting_model(self) -> None:
        self._starting_model = None
        self._fwd_model_label.setText("(no model from Forward)")

    # =========================================================================
    # Run / Stop
    # =========================================================================

    def _on_run(self) -> None:
        if self._worker and self._worker.isRunning():
            return
        engine = self._current_engine()
        if engine in {"occam2d", "modem", "mare2dem"}:
            self._run_traditional(engine)
        else:
            self._run_ai(engine)

    def _on_stop(self) -> None:
        if self._worker:
            try:
                self._worker.cancel()
            except AttributeError:
                self._worker.terminate()
            self._worker.quit()
        self._btn_run.setEnabled(True)
        self._btn_stop.setEnabled(False)
        self._progress_bar.setVisible(False)
        self._log("Stopped.")
        self._run_status.setText("Stopped.")

    # ── Traditional run ─────────────────────────────────────────────────────

    def _run_traditional(self, engine: str) -> None:

        workdir = self._workdir_edit.text().strip()
        if not workdir:
            QMessageBox.warning(
                self, "No workdir", "Please set an output directory."
            )
            return
        Path(workdir).mkdir(parents=True, exist_ok=True)

        if engine == "occam2d":
            ok = self._launch_occam2d(workdir)
        elif engine == "modem":
            ok = self._launch_modem(workdir)
        else:
            ok = self._launch_mare2dem(workdir)

        if not ok:
            return

    def _launch_occam2d(self, workdir: str) -> bool:
        from pycsamt.app.desktop.workers.inversion_worker import (
            InversionWorker,
        )
        from pycsamt.models.occam2d import (
            InputBuilder,
            OccamConfig,
        )

        modes = []
        if self._mode_te.isChecked():
            modes.append("te")
        if self._mode_tm.isChecked():
            modes.append("tm")
        cfg = OccamConfig(
            modes=modes,
            n_layers=self._occ_n_layers.value(),
            n_airlayers=self._occ_n_air.value(),
            cell_size_horizontal=self._occ_cell_h.value(),
            depth_scale=self._occ_depth_scale.value(),
            max_iterations=self._occ_max_iter.value(),
            target_misfit=self._occ_target_rms.value(),
            initial_rho=self._init_rho.value(),
            error_floor_rho=self._occ_err_rho.value(),
            error_floor_phase=self._occ_err_phase.value(),
        )
        sites = self._selected_sites()
        try:
            self._log("Building Occam2D input files…")
            InputBuilder(source=sites, workdir=workdir, config=cfg).build()
            self._log("Input files written.")
        except Exception as exc:
            self._log(f"InputBuilder error: {exc}")
            return False

        binary = self._occ_binary.text().strip() or None
        worker = InversionWorker(
            workdir=workdir,
            binary_path=binary,
            max_iter=self._occ_max_iter.value(),
            target_misfit=self._occ_target_rms.value(),
            parent=self,
        )
        self._attach_trad_worker(worker)
        return True

    def _launch_modem(self, workdir: str) -> bool:
        from pycsamt.app.desktop.workers.inversion_worker import (
            InversionWorker,
        )
        from pycsamt.models.modem import (
            InputBuilder,
            ModEmConfig,
        )

        mode_str = self._mod_mode.currentText().lower()  # "2d" or "3d"
        cfg = ModEmConfig(
            mode=mode_str,
            nx_2d=self._mod_nx.value(),
            nz_2d=self._mod_nz.value(),
            n_airlayers_2d=self._mod_n_air.value(),
            cell_size_h_2d=self._mod_cell_h.value(),
            max_iterations=self._mod_max_iter.value(),
            target_rms=self._mod_target.value(),
            initial_rho=self._init_rho.value(),
            smooth_x=self._mod_smooth_x.value(),
            smooth_z=self._mod_smooth_z.value(),
            binary_2d=self._mod_binary.text().strip() or None,
        )
        sites = self._selected_sites()
        try:
            self._log(f"Building ModEM {mode_str.upper()} input files…")
            InputBuilder(source=sites, workdir=workdir, config=cfg).build()
            self._log("Input files written.")
        except Exception as exc:
            self._log(f"InputBuilder error: {exc}")
            return False

        binary = self._mod_binary.text().strip() or (
            cfg.binary_2d
            if mode_str == "2d"
            else getattr(cfg, "binary_3d", None)
        )
        worker = InversionWorker(
            workdir=workdir,
            binary_path=binary,
            max_iter=self._mod_max_iter.value(),
            target_misfit=self._mod_target.value(),
            parent=self,
        )
        self._attach_trad_worker(worker)
        return True

    def _launch_mare2dem(self, workdir: str) -> bool:
        from pycsamt.app.desktop.workers.inversion_worker import (
            InversionWorker,
        )
        from pycsamt.models.mare2dem import (
            InputBuilder,
            Mare2DEMConfig,
        )

        cfg = Mare2DEMConfig(
            max_iterations=self._m2d_max_iter.value(),
            target_rms=self._m2d_target.value(),
            initial_rho=self._init_rho.value(),
            use_mpi=self._m2d_use_mpi.isChecked(),
            n_procs=self._m2d_n_procs.value(),
            binary=self._m2d_binary.text().strip() or None,
        )
        sites = self._selected_sites()
        try:
            self._log("Building MARE2DEM input files…")
            InputBuilder(source=sites, workdir=workdir, config=cfg).build()
            self._log("Input files written.")
        except Exception as exc:
            self._log(f"InputBuilder error: {exc}")
            return False

        binary = self._m2d_binary.text().strip() or None
        worker = InversionWorker(
            workdir=workdir,
            binary_path=binary,
            max_iter=self._m2d_max_iter.value(),
            target_misfit=self._m2d_target.value(),
            parent=self,
        )
        self._attach_trad_worker(worker)
        return True

    def _attach_trad_worker(self, worker) -> None:
        self._worker = worker
        worker.stdout_line.connect(self._log)
        worker.progress.connect(self._progress_bar.setValue)
        worker.finished.connect(self._on_trad_finished)
        worker.error.connect(self._on_error)
        self._start_worker()

    # ── AI run ───────────────────────────────────────────────────────────────

    def _run_ai(self, engine: str) -> None:
        from pycsamt.app.desktop.workers.ai_inversion_worker import (
            AIInversionWorker,
        )

        dim = self._current_dim()
        params = self._build_ai_params(engine, dim)
        self._worker = AIInversionWorker(params, parent=self)
        self._worker.log_line.connect(self._log)
        self._worker.progress.connect(self._progress_bar.setValue)
        self._worker.finished.connect(self._on_ai_finished)
        self._worker.error.connect(self._on_error)
        self._start_worker()

    def _build_ai_params(self, engine: str, dim: str) -> dict:
        p: dict = {
            "dim": dim,
            "f_min": self._f_min.value(),
            "f_max": self._f_max.value(),
        }
        if engine == "inv1d":
            geo = self._ai1_geology.currentText()
            p.update(
                {
                    "arch": self._ai1_arch.currentText(),
                    "solver": self._ai1_solver.currentText(),
                    "n_layers": self._ai1_n_layers.value(),
                    "n_samples": self._ai1_n_samples.value(),
                    "epochs": self._ai1_epochs.value(),
                    "batch_size": self._ai1_batch.value(),
                    "lr": self._ai1_lr.value(),
                    "noise_level": self._ai1_noise.value(),
                    "geology": None if geo == "(none)" else geo,
                    "n_freq": 30,
                }
            )
        elif engine == "inv2d":
            physics = "mt2d" if self._ai2_physics.currentIndex() == 1 else "mt1d"
            p.update(
                {
                    "physics": physics,
                    "n_components": self._ai2_n_comp.value(),
                    "n_depth": self._ai2_n_depth.value(),
                    "n_stations": self._ai2_n_sta.value(),
                    "n_freq": self._ai2_n_freq.value(),
                    "n_samples": self._ai2_n_samples.value(),
                    "epochs": self._ai2_epochs.value(),
                    # Inv2DAgent trains/predicts on the real loaded Sites
                    # directly, not a pre-built X_obs array.
                    "sites": self._selected_sites(),
                }
            )
            return p
        else:
            hidden_txt = self._ai3_hidden.text().strip()
            try:
                hidden = [
                    int(x.strip()) for x in hidden_txt.split(",") if x.strip()
                ]
            except ValueError:
                hidden = [256, 128, 64]
            physics = "mt3d" if self._ai3_physics.currentIndex() == 1 else "mt1d"
            p.update(
                {
                    "physics": physics,
                    "n_layers": self._ai3_n_layers.value(),
                    "hidden": hidden,
                    "dropout": self._ai3_dropout.value(),
                    "n_samples": self._ai3_n_samples.value(),
                    "epochs": self._ai3_epochs.value(),
                    "radius": self._ai3_radius.value(),
                    # Inv3DAgent trains/predicts on the real loaded Sites
                    # directly, not a pre-built X_obs array.
                    "sites": self._selected_sites(),
                }
            )
            return p
        # 1-D only: attach the legacy X_obs array (see _build_X_obs).
        p["X_obs"] = self._build_X_obs(engine, dim, p)
        return p

    def _build_X_obs(self, engine: str, dim: str, params: dict):
        """Convert loaded Sites to X_obs array expected by the AI inverter."""
        if self._sites is None:
            return None
        try:
            import numpy as np

            sites_list = self._selected_sites()
            if sites_list is None:
                return None
            f_min = max(float(params.get("f_min", 1e-3)), 1e-6)
            f_max = max(float(params.get("f_max", 1e3)), f_min * 10)
            n_freq = int(params.get("n_freq", 30))
            freqs = np.logspace(np.log10(f_min), np.log10(f_max), n_freq)
            rows = []
            for site in sites_list.as_list():
                rho_a = site.interpolate_rho_a(freqs)
                phase = site.interpolate_phase(freqs)
                rows.append(
                    np.concatenate(
                        [
                            np.log10(np.maximum(rho_a, 1e-12)),
                            phase,
                        ]
                    )
                )
            return np.array(rows, dtype=float) if rows else None
        except Exception:
            return None

    # ── Shared worker start ──────────────────────────────────────────────────

    def _start_worker(self) -> None:
        self._btn_run.setEnabled(False)
        self._btn_stop.setEnabled(True)
        self._progress_bar.setValue(0)
        self._progress_bar.setVisible(True)
        self._run_status.setText("Running…")
        self._tabs.setCurrentIndex(0)  # switch to Log tab
        self._worker.start()

    # =========================================================================
    # Result handlers
    # =========================================================================

    def _on_trad_finished(self, result) -> None:
        self._finish_run()
        self._log("Inversion finished.")
        self._run_status.setText("Done.")
        try:
            self._plot_trad_result(result)
        except Exception as exc:
            self._log(f"Plot error: {exc}")
        self.result_ready.emit(
            {"engine": self._current_engine(), "result": result}
        )

    def _on_ai_finished(self, result: dict) -> None:
        self._finish_run()
        self._log("AI inversion finished.")
        self._run_status.setText("Done.")
        try:
            self._plot_ai_result(result)
        except Exception as exc:
            self._log(f"Plot error: {exc}")
        self.result_ready.emit(
            {"engine": self._current_engine(), "result": result}
        )

    def _on_error(self, msg: str) -> None:
        self._finish_run()
        self._log(f"ERROR: {msg}")
        self._run_status.setText("Error.")
        QMessageBox.critical(self, "Inversion Error", msg)

    def _finish_run(self) -> None:
        self._btn_run.setEnabled(True)
        self._btn_stop.setEnabled(False)
        self._progress_bar.setVisible(False)

    # =========================================================================
    # Plotting helpers
    # =========================================================================

    def _plot_trad_result(self, result) -> None:
        """Plot Occam2D / ModEM / MARE2DEM result.

        Occam2D's ``InversionResult`` implements ``plot_model``/
        ``plot_response``/``plot_misfit`` directly, so the generic
        ``ax=`` path below works for it unmodified. **ModEM's and
        MARE2DEM's result classes implement neither** — all of their
        plotting lives in dedicated ``models.<engine>.plot`` classes
        (confirmed by reading both ``results.py`` files: zero ``plot_*``
        methods). Before this fix the generic calls silently fell through
        to Occam2D's own ``PlotModel`` for *any* engine (wrong shape,
        always raised) or to a bare ``except Exception`` for Fit/
        Convergence, so every ModEM/MARE2DEM run rendered nothing but
        "... plot unavailable" placeholders in all three tabs.
        """
        engine = self._current_engine()
        if engine == "modem":
            self._plot_modem_result(result)
        elif engine == "mare2dem":
            self._plot_mare2dem_result(result)
        else:
            self._plot_occam2d_result(result)
        self._tabs.setCurrentIndex(1)

        # 2-D Section tab — Occam2D-shaped results only (rho_2d/mesh.*);
        # ModEM/MARE2DEM results use a different shape SectionPanel does
        # not understand, so leave that tab as-is for those engines.
        if engine == "occam2d":
            try:
                self._tab_section.set_result(result)
            except Exception as exc:
                self._log(f"2-D Section plot error: {exc}")

    def _plot_occam2d_result(self, result) -> None:
        self._tab_model.figure.clear()
        ax = self._tab_model.figure.add_subplot(111)
        err = None
        try:
            result.plot_model(ax=ax)
        except AttributeError:
            try:
                from pycsamt.models.occam2d import PlotModel

                PlotModel(result).plot(ax=ax)
            except Exception as exc:
                err = str(exc)
        except Exception as exc:
            err = str(exc)
        if err is None:
            self._tab_model.figure.tight_layout()
            self._tab_model.draw()
            self._tab_model_view.show_canvas()
        else:
            self._tab_model_view.show_unavailable("Model plot unavailable", err)

        self._tab_fit.figure.clear()
        ax = self._tab_fit.figure.add_subplot(111)
        try:
            result.plot_response(ax=ax)
            self._tab_fit.figure.tight_layout()
            self._tab_fit.draw()
            self._tab_fit_view.show_canvas()
        except Exception as exc:
            self._tab_fit_view.show_unavailable("Response plot unavailable", str(exc))

        self._tab_convergence.figure.clear()
        ax = self._tab_convergence.figure.add_subplot(111)
        try:
            result.plot_misfit(ax=ax)
            self._tab_convergence.figure.tight_layout()
            self._tab_convergence.draw()
            self._tab_convergence_view.show_canvas()
        except Exception as exc:
            self._tab_convergence_view.show_unavailable(
                "Convergence plot unavailable", str(exc)
            )

        # No per-station RMS map for Occam2D (1-D-per-station profile fit,
        # not a spatial data file) — explain rather than leave it blank.
        self._tab_misfitmap_view.show_unavailable(
            "Misfit map is ModEM-only",
            "Occam2D reports a per-station profile fit rather than a "
            "spatial data file, so there is no plan-view RMS map to show.",
        )

    def _plot_modem_result(self, result) -> None:
        from pycsamt.models.modem.plot import (
            PlotDataFit,
            PlotDepthMap,
            PlotMisfit,
            PlotMisfitMap,
            PlotModel2D,
        )

        is_3d = str(getattr(result, "mode", "")).lower() == "3d"

        # Model tab — PlotDepthMap (geo-aware, hull mask, contours,
        # station markers) for a 3-D run; PlotModel2D cross-section
        # otherwise.
        try:
            if is_3d:
                fig = PlotDepthMap(result=result).plot()
            else:
                fig = PlotModel2D(result=result).plot()
            self._tab_model.show_figure(fig)
            self._tab_model_view.show_canvas()
        except Exception as exc:
            self._tab_model_view.show_unavailable("Model plot unavailable", str(exc))

        # Fit tab — observed-vs-model ρ/φ with per-station RMS, first few
        # stations (fast default; the full station list is available via
        # PlotDataFit's own `stations=` outside the desktop app).
        try:
            fig = PlotDataFit(result=result, max_stations=3).plot()
            self._tab_fit.show_figure(fig)
            self._tab_fit_view.show_canvas()
        except Exception as exc:
            self._tab_fit_view.show_unavailable("Response plot unavailable", str(exc))

        # Convergence tab — RMS vs iteration, parsed from the ModEM log.
        try:
            fig = PlotMisfit(result=result).plot()
            self._tab_convergence.show_figure(fig)
            self._tab_convergence_view.show_canvas()
        except Exception as exc:
            self._tab_convergence_view.show_unavailable(
                "Convergence plot unavailable", str(exc)
            )

        # Misfit Map tab — per-station RMS in plan view.
        try:
            fig = PlotMisfitMap(result=result).plot()
            self._tab_misfitmap.show_figure(fig)
            self._tab_misfitmap_view.show_canvas()
        except Exception as exc:
            self._tab_misfitmap_view.show_unavailable("Misfit map unavailable", str(exc))

    def _plot_mare2dem_result(self, result) -> None:
        from pycsamt.models.mare2dem.plot import (
            PlotConvergence,
            PlotModel,
            PlotResponse,
        )

        self._tab_model.figure.clear()
        ax = self._tab_model.figure.add_subplot(111)
        try:
            PlotModel(result).plot(ax=ax)
            self._tab_model.figure.tight_layout()
            self._tab_model.draw()
            self._tab_model_view.show_canvas()
        except Exception as exc:
            self._tab_model_view.show_unavailable("Model plot unavailable", str(exc))

        self._tab_fit.figure.clear()
        ax = self._tab_fit.figure.add_subplot(111)
        try:
            PlotResponse(result).plot(ax=ax)
            self._tab_fit.figure.tight_layout()
            self._tab_fit.draw()
            self._tab_fit_view.show_canvas()
        except Exception as exc:
            self._tab_fit_view.show_unavailable("Response plot unavailable", str(exc))

        self._tab_convergence.figure.clear()
        ax = self._tab_convergence.figure.add_subplot(111)
        try:
            PlotConvergence(result).plot(ax=ax)
            self._tab_convergence.figure.tight_layout()
            self._tab_convergence.draw()
            self._tab_convergence_view.show_canvas()
        except Exception as exc:
            self._tab_convergence_view.show_unavailable(
                "Convergence plot unavailable", str(exc)
            )

        # No dedicated per-station RMS map class exists for MARE2DEM yet.
        self._tab_misfitmap_view.show_unavailable(
            "Misfit map is ModEM-only",
            "No per-station RMS map is implemented for MARE2DEM results yet.",
        )

    def _plot_ai_result(self, result: dict) -> None:
        dim = result.get("dim", "1D")
        if dim in ("2D", "3D"):
            self._plot_ai_agent_result(result)
            self._tabs.setCurrentIndex(1)
            return

        y_pred = result.get("y_pred")
        freqs = result.get("freqs")

        # ── Model tab: predicted resistivity profile(s) ─────────────
        self._tab_model.figure.clear()
        ax = self._tab_model.figure.add_subplot(111)
        if y_pred is not None:
            try:
                self._plot_ai_model_1d(ax, y_pred, result)
                self._tab_model.figure.tight_layout()
                self._tab_model.draw()
                self._tab_model_view.show_canvas()
            except Exception as exc:
                self._tab_model_view.show_unavailable("AI model plot error", str(exc))
        else:
            self._tab_model_view.show_unavailable(
                "No model prediction returned",
                "The inversion did not return a resistivity prediction.",
            )
        self._tabs.setCurrentIndex(1)

        # ── Fit tab: forward re-predict vs observed ──────────────────
        self._tab_fit.figure.clear()
        ax = self._tab_fit.figure.add_subplot(111)
        try:
            self._plot_ai_fit(ax, result, freqs)
            self._tab_fit.figure.tight_layout()
            self._tab_fit.draw()
            self._tab_fit_view.show_canvas()
        except Exception as exc:
            self._tab_fit_view.show_unavailable("Fit plot unavailable", str(exc))

        # ── Convergence tab: training loss ───────────────────────────
        self._plot_ai_convergence(result.get("inverter"))

    def _plot_ai_agent_result(self, result: dict) -> None:
        """Model/Fit/Convergence for the Inv2DAgent/Inv3DAgent path.

        Both agents already produce a publication-ready section figure
        internally (``result["figures"]``) -- reuse it via
        ``MplCanvas.show_figure`` (the same mechanism the ModEM dispatch
        above and the Agents window already use) instead of re-deriving
        a plot from raw arrays, which is what the pre-agent code here
        used to do (and which the agents' own richer output supersedes).
        """
        agent_result = result.get("agent_result")
        figures = {} if agent_result is None else dict(agent_result.get("figures") or {})

        self._tab_model.figure.clear()
        if figures:
            fig = next(iter(figures.values()))
            self._tab_model.show_figure(fig)
            self._tab_model_view.show_canvas()
        else:
            self._tab_model_view.show_unavailable(
                "No figure returned",
                "The inversion agent did not return a result figure.",
            )

        # Fit tab: agents don't return a raw X_obs/pred pair here, only a
        # data-space RMS summary -- show that rather than nothing.
        self._tab_fit.figure.clear()
        ax = self._tab_fit.figure.add_subplot(111)
        ax.set_axis_off()
        rms = None if agent_result is None else agent_result.get("rms_global")
        physics = None if agent_result is None else agent_result.get("physics")
        lines = [f"Physics: {physics}" if physics else "", ]
        if rms is not None:
            lines.append(f"Data-space RMS: {rms:.3f}")
        if agent_result is not None and agent_result.warnings:
            lines.append(f"{len(agent_result.warnings)} warning(s) — see Log tab")
        ax.text(
            0.5, 0.5, "\n".join(l for l in lines if l) or "No summary available",
            transform=ax.transAxes, ha="center", va="center", fontsize=10,
        )
        self._tab_fit.draw()
        self._tab_fit_view.show_canvas()

        inv = None if agent_result is None else agent_result.get("inverter")
        self._plot_ai_convergence(inv)

    def _plot_ai_convergence(self, inv) -> None:
        if inv is None or not hasattr(inv, "loss_history_"):
            self._tab_convergence_view.show_unavailable(
                "Loss history not available",
                "This inverter did not record a training-loss history.",
            )
            return
        self._tab_convergence.figure.clear()
        ax = self._tab_convergence.figure.add_subplot(111)
        try:
            history = inv.loss_history_
            ax.plot(history, "b-", lw=1.5)
            ax.set_xlabel("Epoch")
            ax.set_ylabel("Loss")
            ax.set_title("Training loss")
            ax.set_yscale("log")
            self._tab_convergence.figure.tight_layout()
            self._tab_convergence.draw()
            self._tab_convergence_view.show_canvas()
        except Exception as exc:
            self._tab_convergence_view.show_unavailable("Convergence plot error", str(exc))

    def _plot_ai_model_1d(self, ax, y_pred, result: dict) -> None:
        n_layers = result.get("n_layers", 5)
        # y_pred shape: (n_stations, 2*n_layers-1)
        # first n_layers cols = log10(rho), rest = thickness
        for i, row in enumerate(y_pred[: min(5, len(y_pred))]):
            rho = 10.0 ** row[:n_layers]
            thick = row[n_layers:]
            depths = np.concatenate(
                [[0], np.cumsum(thick), [np.sum(thick) * 1.5]]
            )
            ax.step(
                np.append(rho, rho[-1]),
                depths,
                where="post",
                label=f"sta {i + 1}",
                alpha=0.8,
            )
        ax.set_xscale("log")
        ax.invert_yaxis()
        ax.set_xlabel("Resistivity (Ω·m)")
        ax.set_ylabel("Depth (m)")
        ax.set_title("AI 1-D predicted models")
        if len(y_pred) <= 5:
            ax.legend(fontsize=8)

    def _plot_ai_fit(self, ax, result: dict, freqs) -> None:
        X_obs = result.get("X_obs")
        if X_obs is None or freqs is None:
            ax.set_title("No observed data to compare")
            return
        n_freq = len(freqs)
        period = 1.0 / freqs
        # X_obs rows = [log_rho_a (n_freq), phase (n_freq)]
        for i, row in enumerate(X_obs[: min(3, len(X_obs))]):
            rho_a = 10.0 ** row[:n_freq]
            row[n_freq : 2 * n_freq]
            ax.loglog(period, rho_a, "o-", ms=3, label=f"obs {i + 1}")
        ax.set_xlabel("Period (s)")
        ax.set_ylabel("ρₐ (Ω·m)")
        ax.set_title("Observed apparent resistivity")
        ax.legend(fontsize=8)

    # =========================================================================
    # Helpers
    # =========================================================================

    def _selected_sites(self):
        if self._sites is None:
            return None
        selected_names = {
            item.text() for item in self._station_list.selectedItems()
        }
        if not selected_names:
            return self._sites
        try:
            return self._sites.select(list(selected_names))
        except Exception:
            return self._sites

    def set_sites(self, sites) -> None:
        self._sites = sites
        self._station_list.clear()
        if sites is None:
            return
        try:
            for site in sites.as_list():
                self._station_list.addItem(QListWidgetItem(site.name))
        except Exception:
            pass

    def set_dark_mode(self, dark: bool) -> None:
        super().set_dark_mode(dark)
        # SectionPanel does more on a theme change than the base class's
        # generic MplCanvas.apply_theme() sweep (topo-aware colouring,
        # colorbar, a full redraw) -- forward explicitly, same as every
        # other window embedding it.
        try:
            self._tab_section.set_dark_mode(dark)
        except Exception:
            pass

    def _browse_workdir(self) -> None:
        d = QFileDialog.getExistingDirectory(
            self,
            "Select output directory",
            self._workdir_edit.text() or str(Path.home()),
        )
        if d:
            self._workdir_edit.setText(d)

    def _browse_binary(self, line_edit: QLineEdit) -> None:
        p, _ = QFileDialog.getOpenFileName(
            self, "Select binary", str(Path.home())
        )
        if p:
            line_edit.setText(p)

    def _log(self, msg: str) -> None:
        self._log_edit.appendPlainText(msg)
