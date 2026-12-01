# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""
Shared fixtures for pycsamt.app.desktop tests.

Qt is initialised once per session with the offscreen platform so
tests can instantiate Qt widgets without a real display.

This directory is a sibling of ``pycsamt/app/mapview/tests`` and
``pycsamt/app/web/tests`` (previously all three lived together, flat,
under ``pycsamt/app/tests``), so pytest does not pick up any conftest.py
from those directories automatically -- this file carries the full Qt
fixture set every desktop test needs. ``pycsamt/app/converter/tests`` and
``pycsamt/app/agent_master/tests`` duplicate the same subset for the same
reason (see their own conftest.py docstrings); keep the three in sync when
one changes.
"""

from __future__ import annotations

import os
import sys

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

# Some tests import both torch and scipy in the same process. On
# Windows/conda that combination can abort the whole interpreter
# ("OMP: Error #15: Initializing libiomp5md.dll, but found ... already
# initialized") -- duplicate OpenMP runtime registration, not a bug in
# either library. Must be set before either one is imported.
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")

# Never contact GitHub for an update check from a test window.
os.environ.setdefault("PYCSAMT_NO_UPDATE_CHECK", "1")

_exit_status = 0
_qt_active = False
_IS_WINDOWS = sys.platform == "win32"


def _terminate_after_qt() -> None:
    """Exit without running the unsafe Qt/Shiboken finalizer graph."""

    if not _qt_active:
        return
    sys.stdout.flush()
    sys.stderr.flush()
    if _IS_WINDOWS:
        import ctypes

        kernel32 = ctypes.windll.kernel32
        kernel32.TerminateProcess(kernel32.GetCurrentProcess(), _exit_status)
    else:
        os._exit(_exit_status)


@pytest.hookimpl(trylast=True)
def pytest_sessionfinish(session, exitstatus):  # noqa: ARG001
    global _exit_status
    _exit_status = int(exitstatus)
    # Conftest plugins may be unregistered before pytest_unconfigure, so that
    # hook is not reliable on every pytest/Python combination. Sessionfinish
    # is guaranteed while this plugin is active; ``trylast`` lets coverage and
    # terminal reporters persist their results first.
    #
    # Not in an xdist worker, though: a worker reports ``workerfinished`` to
    # the controller around this hook, and exiting here killed it before
    # that message got out, so every worker that ran out of work showed up
    # as "node down: Not properly terminated" and was restarted, over and
    # over. Workers leave through pytest_unconfigure instead, well after the
    # message is sent; a native teardown crash after that point no longer
    # matters to the controller.
    # (POSIX only -- see the root conftest.py.)
    if os.environ.get("PYTEST_XDIST_WORKER") and not _IS_WINDOWS:
        return
    _terminate_after_qt()


def pytest_unconfigure(config):  # noqa: ARG001
    """
    Hard-kill the process to dodge a PySide6/Shiboken shutdown crash.

    Widgets created across the whole test session build up reference
    cycles that CPython's normal shutdown GC resolves in an order
    Shiboken doesn't expect (``QObject: shared QObject was deleted
    directly``), segfaulting *after* results and coverage have already
    been written. Nothing meaningful happens between here and process
    exit, so leave before interpreter shutdown touches the Qt object
    graph — without importing Qt or querying ``QApplication.instance()``
    here, since that state may already be corrupted.

    ``os._exit`` maps straight to the ``_exit(2)`` syscall on POSIX
    (where CI actually runs): it skips ``Py_Finalize`` entirely, and
    since shared objects loaded via the dynamic linker get no
    equivalent of a DLL-unload notification on ``_exit``, that's
    enough. On Windows, ``ExitProcess`` (which ``os._exit`` still goes
    through) *does* run ``DLL_PROCESS_DETACH`` for every loaded DLL,
    including Qt's native ones, so it crashes the same way there;
    ``TerminateProcess`` is the only call that skips that too, and it
    takes the exit code directly so status reporting stays intact.
    """
    _terminate_after_qt()


# ── Qt / offscreen setup ───────────────────────────────────────────────────


@pytest.fixture(scope="session", autouse=True)
def qt_offscreen():
    """Force Qt to use the offscreen (headless) platform for all tests."""
    global _qt_active
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    try:
        import PySide6  # noqa: F401
    except ImportError:
        yield
        return
    # Qt can be initialized by pytest-qt or directly by a test, bypassing our
    # local qapp fixture. Always enable the safe process-exit path whenever
    # the bindings used by this test tree are available.
    _qt_active = True
    yield


@pytest.fixture(scope="session")
def qapp():
    """Single QApplication shared across the whole test session."""
    from PySide6.QtWidgets import QApplication

    global _qt_active
    _qt_active = True

    existing = QApplication.instance()
    if existing is not None:
        yield existing
        return

    app = QApplication(["pytest", "-platform", "offscreen"])
    app.setApplicationName("pycsamt-test")
    yield app


@pytest.fixture(autouse=True)
def _settle_qt_gc_after_test():
    """Reclaim cyclic Qt garbage right after each test, not mid the next.

    Left to Python's automatic collector, the cyclic garbage from a
    closed widget (matplotlib canvases in particular) can get reclaimed
    at any later allocation -- including inside an unrelated widget's
    ``__init__`` several tests later -- which has been observed to
    segfault under Python 3.9 (see ``pycsamt.compat.qt.settle_qt_gc``).
    Autouse and undependent so it tears down last, after every widget
    fixture in this file has already closed its widgets.

    It also *deletes* every top-level widget the test created. ``close()``
    only hides a window, so without this each test's windows -- with their
    canvases, data and child panels -- stayed alive for the whole session;
    under xdist the workers grew until the CI runner ran out of memory and
    every worker died at once ("node down: Not properly terminated" at
    ~40 %). Widgets that already existed when the test started (module- or
    session-scoped fixtures set up first) are left alone.
    """
    before = _top_level_widget_ids() if _qt_active else set()
    yield
    if _qt_active:
        from pycsamt.compat.qt import settle_qt_gc

        _delete_new_top_level_widgets(before)
        settle_qt_gc()


def _top_level_widget_ids() -> set[int]:
    try:
        from PySide6.QtWidgets import QApplication
    except ImportError:
        return set()
    if QApplication.instance() is None:
        return set()
    return {_cpp_ptr(w) for w in QApplication.topLevelWidgets()}


def _cpp_ptr(widget) -> int:
    # Key on the C++ object: Shiboken may hand back a fresh Python wrapper
    # (with a recycled ``id()``) for the same widget between calls.
    import shiboken6

    return int(shiboken6.getCppPointer(widget)[0])


def _delete_new_top_level_widgets(before: set[int]) -> None:
    try:
        from PySide6.QtCore import QCoreApplication, QEvent
        from PySide6.QtWidgets import QApplication
    except ImportError:
        return
    if QApplication.instance() is None:
        return
    for widget in QApplication.topLevelWidgets():
        try:
            # Parented windows (panels built with ``parent=main_window``)
            # are listed as top-level too; they go with their parent.
            if widget.parent() is not None or _cpp_ptr(widget) in before:
                continue
            # hide(), not close(): closeEvent handlers (e.g. MainWindow's
            # unsaved-edits prompt) would block on a modal dialog now that
            # the no_modal_dialogs patch has been undone.
            widget.hide()
            widget.deleteLater()
        except RuntimeError:  # C++ object already gone
            continue
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)


@pytest.fixture(scope="session", autouse=True)
def _stub_mpl_qt_toolbar():
    """
    Replace matplotlib's Qt ``NavigationToolbar2QT`` with a lightweight stub.

    Constructing the real toolbar (``MplCanvas(toolbar=True)`` ->
    ``NavigationToolbar2QT(canvas, self)``) under the offscreen Qt platform
    while coverage's C tracer is active corrupts interpreter memory on the
    Python 3.9 / matplotlib 3.9.x combination and segfaults -- the crash
    surfaces mid-construction, e.g. in ``pathlib`` while the toolbar loads its
    icons (CI: "Python 3.9 / interfaces" shard, test_map_window.py). It is the
    same 3.9-only fragility that the terminal matplotlib 3.9.x line shows
    elsewhere; Python >=3.10 pulls matplotlib >=3.10 and is unaffected.

    The stub is a plain ``QToolBar`` (with the ``.canvas`` attribute
    matplotlib's toolbar carries): it skips matplotlib's own navigation
    buttons and icon loading -- where the crash happens -- but still
    satisfies ``MplCanvas._build_toolbar``'s ``setIconSize`` check, so
    pycsamt's own actions (Export, "Open in separate plot window") and the
    toolbar-height layout logic are still exercised. A bare ``QWidget`` stub
    skipped those, failing the detach/overlay tests on 3.9 only. ``MplCanvas`` resolves the class lazily via ``_qt_mpl_classes``
    (``from matplotlib.backends.backend_qtagg import NavigationToolbar2QT``),
    so patching the name on that module is enough.

    Scoped to Python < 3.10; set ``PYCSAMT_STUB_MPL_TOOLBAR=1`` to force it on
    newer interpreters (used to verify the stub is a valid drop-in locally).
    """
    force = os.environ.get("PYCSAMT_STUB_MPL_TOOLBAR") == "1"
    if not (force or sys.version_info < (3, 10)):
        yield
        return
    try:
        from matplotlib.backends import backend_qtagg
        from PySide6.QtWidgets import QToolBar
    except Exception:
        yield
        return

    class _StubNavigationToolbar(QToolBar):
        def __init__(self, canvas, parent=None):
            super().__init__(parent)
            self.canvas = canvas

    original = backend_qtagg.NavigationToolbar2QT
    backend_qtagg.NavigationToolbar2QT = _StubNavigationToolbar
    try:
        yield
    finally:
        backend_qtagg.NavigationToolbar2QT = original


@pytest.fixture(autouse=True)
def no_global_restyle(monkeypatch):
    """
    Make ``QApplication.setStyleSheet`` a no-op.

    Applying an application-wide stylesheet forces Qt to repolish
    every live widget (including matplotlib canvases), which hangs
    under the offscreen platform. No test asserts on the stylesheet
    text; theme tests assert on session state and icons instead.
    """
    try:
        from PySide6.QtWidgets import QApplication
    except ImportError:
        yield
        return

    monkeypatch.setattr(QApplication, "setStyleSheet", lambda self, *_a, **_k: None)
    yield


@pytest.fixture(autouse=True)
def no_modal_dialogs(monkeypatch):
    """
    Neutralize modal QMessageBox dialogs.

    Modal dialogs block forever under the offscreen platform (e.g.
    the quit confirmation in ``MainWindow.closeEvent``), hanging the
    whole suite. Every static box returns its affirmative button.
    """
    try:
        from PySide6.QtWidgets import QMessageBox
    except ImportError:
        yield
        return

    yes = QMessageBox.StandardButton.Yes
    ok = QMessageBox.StandardButton.Ok
    monkeypatch.setattr(
        QMessageBox,
        "question",
        staticmethod(lambda *a, **k: yes),
    )
    monkeypatch.setattr(
        QMessageBox,
        "information",
        staticmethod(lambda *a, **k: ok),
    )
    monkeypatch.setattr(
        QMessageBox,
        "warning",
        staticmethod(lambda *a, **k: ok),
    )
    monkeypatch.setattr(
        QMessageBox,
        "critical",
        staticmethod(lambda *a, **k: ok),
    )
    yield


# ── EDI fixtures ───────────────────────────────────────────────────────────


@pytest.fixture(scope="session")
def simulated_edi(tmp_path_factory):
    """Return a path to a minimal synthetic EDI file."""
    import numpy as np

    tmp = tmp_path_factory.mktemp("edi")
    edi_path = tmp / "SIM001.edi"

    # Build the minimal >INFO / >HEAD / >FREQ / >ZXXR … blocks
    nfreq = 8
    freqs = np.logspace(2, -1, nfreq)
    z_real = np.ones(nfreq) * 10.0
    np.ones(nfreq) * 8.0

    lines = [
        ">HEAD",
        " DATAID=SIM001",
        " LAT=48:30:0.0",
        " LONG=7:45:0.0",
        " ELEV=200.0",
        ">INFO",
        " MAXINFO=999",
        ">DEFINEMEAS",
        " MAXCHAN=7",
        " MAXRUN=999",
        " MAXMEAS=9999",
        " UNITS=M",
        " REFTYPE=CART",
        " REFLAT=48:30:0.0",
        " REFLONG=7:45:0.0",
        " REFELEV=200.0",
        ">=MTSECT",
        " SECTID=SIM001",
        f" NFREQ={nfreq}",
        " HX=1001.001",
        " HY=1002.001",
        " HZ=1003.001",
        " EX=1004.001",
        " EY=1005.001",
        f">FREQ // {nfreq}",
    ]
    lines.append("  " + "  ".join(f"{f:.6E}" for f in freqs))
    for comp in (
        "ZXXR",
        "ZXXI",
        "ZXYR",
        "ZXYI",
        "ZYXR",
        "ZYXI",
        "ZYYR",
        "ZYYI",
    ):
        lines.append(f">{comp} // {nfreq}")
        lines.append("  " + "  ".join(f"{v:.6E}" for v in z_real))
    lines.append(">END")

    edi_path.write_text("\n".join(lines), encoding="utf-8")
    return edi_path
