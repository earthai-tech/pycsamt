# Author: LKouadio
# License: LGPL-3.0
"""
Update notifier: status-bar notice, update dialog and deferred install.

:class:`UpdateController` checks for a newer release a few seconds after
start-up (at most once a day, off the GUI thread; disabled with the
``updates/enabled`` setting). When one exists it shows an *Update
available* button in the status bar. Nothing happens until the user
clicks it.

:class:`UpdateDialog` shows the release notes and lets the user download
the installer in the background, remind later, or skip that version. Once
the download is verified the user chooses **Restart and install now**
(the main window closes through its normal close path, so unsaved-work
prompts still apply; the installer runs after the app exits and the new
version starts) or **Install when I quit**. Source and pip installs are
pointed to ``pip install -U pycsamt`` instead.
"""

from __future__ import annotations

import datetime as _dt
import os
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path

from PySide6.QtCore import (
    QObject,
    QRunnable,
    QThreadPool,
    QTimer,
    QUrl,
    Signal,
)
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QProgressBar,
    QPushButton,
    QTextBrowser,
    QVBoxLayout,
)

from .. import branding, updates

_KEY_ENABLED = "updates/enabled"
_KEY_LAST = "updates/last_check"
_KEY_SKIP = "updates/skip_version"
_STARTUP_DELAY_MS = 8000


class _Signals(QObject):
    result = Signal(object)
    failed = Signal(str)
    progress = Signal(int, int)


class _Job(QRunnable):
    def __init__(self, fn: Callable[[_Signals], object]) -> None:
        super().__init__()
        self.signals = _Signals()
        self._fn = fn

    def run(self) -> None:  # pragma: no cover - exercised via signals
        try:
            self.signals.result.emit(self._fn(self.signals))
        except Exception as exc:  # noqa: BLE001 - reported to the UI
            self.signals.failed.emit(str(exc))


def _start(job: _Job, inline: bool) -> None:
    if inline:
        job.run()
    else:
        QThreadPool.globalInstance().start(job)


class UpdateDialog(QDialog):
    """Release notes, background download and install choices."""

    #: emitted with the verified installer and ``True`` for "now"
    install_requested = Signal(object, bool)
    skip_requested = Signal(str)

    def __init__(self, info: updates.UpdateInfo, parent=None, *,
                 download_fn=None, run_inline: bool = False) -> None:
        super().__init__(parent)
        self.info = info
        self._download_fn = download_fn or updates.download_update
        self._inline = run_inline
        self._cancel = False
        self._installer: Path | None = None
        self.setWindowTitle(f"{branding.APP_DISPLAY_NAME} update")
        self.setMinimumSize(520, 420)
        self._build()

    def _build(self) -> None:
        root = QVBoxLayout(self)
        current = branding.get_version()
        head = QLabel(
            f"<b style='font-size:15px'>pyCSAMT {self.info.version} is "
            f"available</b><br><span style='color:#6b7280'>You have "
            f"{current}.</span>"
        )
        root.addWidget(head)
        notes = QTextBrowser()
        notes.setOpenExternalLinks(True)
        notes.setMarkdown(self.info.notes or "See the release page.")
        root.addWidget(notes, 1)
        self._msg = QLabel("")
        self._msg.setWordWrap(True)
        root.addWidget(self._msg)
        self._bar = QProgressBar()
        self._bar.setVisible(False)
        root.addWidget(self._bar)

        row = QHBoxLayout()
        self._skip_btn = QPushButton("Skip this version")
        self._skip_btn.clicked.connect(self._on_skip)
        row.addWidget(self._skip_btn)
        row.addStretch()
        self._later_btn = QPushButton("Remind me later")
        self._later_btn.clicked.connect(self._on_later)
        row.addWidget(self._later_btn)
        self._quit_btn = QPushButton("Install when I quit")
        self._quit_btn.clicked.connect(lambda: self._request_install(False))
        self._now_btn = QPushButton("Restart and install now")
        self._now_btn.clicked.connect(lambda: self._request_install(True))
        self._get_btn = QPushButton()
        self._get_btn.setDefault(True)
        self._get_btn.clicked.connect(self._on_get)
        for b in (self._quit_btn, self._now_btn):
            b.setVisible(False)
            row.addWidget(b)
        row.addWidget(self._get_btn)
        root.addLayout(row)

        if self.info.installable:
            size = (f" ({self.info.size / 1e6:.0f} MB)"
                    if self.info.size else "")
            self._get_btn.setText(f"Download{size}")
            self._msg.setText(
                "The installer downloads in the background; you can keep "
                "working and choose when to install."
            )
        elif self.info.asset_url or not updates.can_self_update():
            self._get_btn.setText("Open release page")
            self._msg.setText(
                "This copy was installed with pip or from source. Update "
                "it with <code>pip install -U pycsamt</code>, or download "
                "the desktop installer from the release page."
            )
        else:
            self._get_btn.setText("Open release page")

    # ── actions ───────────────────────────────────────────────────────
    def _on_get(self) -> None:
        if not self.info.installable:
            QDesktopServices.openUrl(QUrl(self.info.page_url))
            return
        self._get_btn.setEnabled(False)
        self._bar.setVisible(True)
        self._bar.setRange(0, 0)
        self._msg.setText("Downloading…")
        self._cancel = False

        def work(signals):
            return self._download_fn(
                self.info,
                progress=lambda d, t: signals.progress.emit(d, t),
                cancelled=lambda: self._cancel,
            )

        job = _Job(work)
        job.signals.progress.connect(self._on_progress)
        job.signals.result.connect(self._on_downloaded)
        job.signals.failed.connect(self._on_failed)
        self._job = job
        _start(job, self._inline)

    def _on_progress(self, done: int, total: int) -> None:
        if total:
            self._bar.setRange(0, total)
            self._bar.setValue(done)

    def _on_downloaded(self, path) -> None:
        self._installer = Path(path)
        self._bar.setVisible(False)
        self._get_btn.setVisible(False)
        self._quit_btn.setVisible(True)
        self._now_btn.setVisible(True)
        self._now_btn.setDefault(True)
        checked = ("verified against the published checksum"
                   if self.info.sha256 else "downloaded")
        self._msg.setText(
            f"pyCSAMT {self.info.version} is {checked} and ready to "
            "install. Save your work first: installing closes pyCSAMT and "
            "starts the new version."
        )

    def _on_failed(self, message: str) -> None:
        self._bar.setVisible(False)
        self._get_btn.setEnabled(True)
        self._msg.setText(
            f"<span style='color:#dc2626'>Download failed: {message}"
            "</span>"
        )

    def _request_install(self, now: bool) -> None:
        if self._installer is None:
            return
        if now:
            answer = QMessageBox.question(
                self, "Install update",
                "pyCSAMT will close, install the update and start again. "
                "Have you saved your work?",
                QMessageBox.StandardButton.Yes
                | QMessageBox.StandardButton.Cancel,
                QMessageBox.StandardButton.Cancel,
            )
            if answer != QMessageBox.StandardButton.Yes:
                return
        self.install_requested.emit(self._installer, now)
        self.accept()

    def _on_skip(self) -> None:
        self.skip_requested.emit(self.info.version)
        self.reject()

    def _on_later(self) -> None:
        self._cancel = True
        self.reject()


class UpdateController(QObject):
    """Owns the update check, the status-bar notice and the install.

    Parameters
    ----------
    window : QMainWindow
        Main window; its status bar receives the notice and closing it
        is how "Restart and install now" quits.
    settings : QSettings-like, optional
    check_fn : callable, optional
        ``check_fn(current_version) -> UpdateInfo | None``; tests inject.
    launcher : callable, optional
        Starts the detached install command (tests inject).
    run_inline : bool, default False
        Run background work on the calling thread (tests).
    """

    update_available = Signal(object)

    def __init__(self, window, *, settings=None, check_fn=None,
                 launcher=None, run_inline: bool = False) -> None:
        super().__init__(window)
        if settings is None:
            from PySide6.QtCore import QSettings

            settings = QSettings(branding.ORG_NAME, branding.APP_NAME)
        self._window = window
        self._settings = settings
        self._check_fn = check_fn or updates.check_for_update
        self._launcher = launcher or _launch_detached
        self._inline = run_inline
        self.info: updates.UpdateInfo | None = None
        self._pending: Path | None = None

        self.button = QPushButton("")
        self.button.setObjectName("UpdateChip")
        self.button.setFlat(True)
        self.button.setStyleSheet(
            "QPushButton#UpdateChip { background: #2f9e44; color: white; "
            "border-radius: 8px; padding: 1px 10px; font-weight: 600; }")
        self.button.setVisible(False)
        self.button.clicked.connect(self.open_dialog)
        sb = getattr(window, "statusBar", None)
        if callable(sb):
            sb().addPermanentWidget(self.button)
        app = QApplication.instance()
        if app is not None:
            app.aboutToQuit.connect(self._install_on_quit)

    # ── checking ──────────────────────────────────────────────────────
    @property
    def enabled(self) -> bool:
        value = self._settings.value(_KEY_ENABLED, True)
        return value not in (False, "false", "0", 0)

    def schedule_startup_check(self) -> None:
        """Check a few seconds after start-up, at most once a day.

        Skipped when ``PYCSAMT_NO_UPDATE_CHECK`` is set (tests, offline
        deployments). The timer is owned by this controller, so closing
        the window before it fires cancels the check.
        """
        if os.environ.get("PYCSAMT_NO_UPDATE_CHECK"):
            return
        if not self.enabled or self._checked_recently():
            return
        QTimer.singleShot(_STARTUP_DELAY_MS, self, self.check_now)

    def _checked_recently(self) -> bool:
        raw = self._settings.value(_KEY_LAST, "") or ""
        try:
            last = _dt.datetime.fromisoformat(str(raw))
        except ValueError:
            return False
        age = _dt.datetime.now(_dt.timezone.utc) - last
        return age < _dt.timedelta(hours=updates.CHECK_INTERVAL_HOURS)

    def check_now(self, *, manual: bool = False) -> None:
        """Run a check in the background (``manual`` reports the result)."""
        current = branding.get_version()
        job = _Job(lambda _s: self._check_fn(current))
        job.signals.result.connect(lambda info: self._on_checked(info, manual))
        job.signals.failed.connect(lambda msg: self._on_check_failed(msg,
                                                                     manual))
        self._job = job
        _start(job, self._inline)

    def _on_checked(self, info, manual: bool) -> None:
        self._settings.setValue(
            _KEY_LAST, _dt.datetime.now(_dt.timezone.utc).isoformat())
        skipped = self._settings.value(_KEY_SKIP, "") or ""
        if info is None or (info.version == skipped and not manual):
            if manual:
                QMessageBox.information(
                    self._window, "Updates",
                    f"pyCSAMT {branding.get_version()} is the latest "
                    "version.")
            return
        self.info = info
        self.button.setText(f"⬆ Update to {info.version}")
        self.button.setToolTip("A new version of pyCSAMT is available — "
                               "click for details")
        self.button.setVisible(True)
        self.update_available.emit(info)
        if manual:
            self.open_dialog()

    def _on_check_failed(self, message: str, manual: bool) -> None:
        if manual:
            QMessageBox.warning(
                self._window, "Updates",
                f"Could not check for updates: {message}")

    # ── dialog and install ────────────────────────────────────────────
    def open_dialog(self, *, download_fn=None) -> UpdateDialog | None:
        if self.info is None:
            return None
        dlg = UpdateDialog(self.info, self._window, download_fn=download_fn,
                           run_inline=self._inline)
        dlg.install_requested.connect(self._on_install_requested)
        dlg.skip_requested.connect(self._on_skip)
        dlg.show()
        return dlg

    def _on_skip(self, version: str) -> None:
        self._settings.setValue(_KEY_SKIP, version)
        self.button.setVisible(False)

    def _on_install_requested(self, installer: Path, now: bool) -> None:
        self._pending = Path(installer)
        self.button.setText(f"Update {self.info.version} installs on quit")
        if now:
            # Normal close path: the window may still ask about unsaved
            # edits; if the user cancels, the install stays pending.
            self._window.close()

    def _install_on_quit(self) -> None:
        if self._pending is None:
            return
        self._launcher(updates.install_command(self._pending))
        self._pending = None


def _launch_detached(cmd: list[str]) -> None:
    """Start *cmd* so that it outlives this process."""
    kwargs = {"close_fds": True}
    if sys.platform == "win32":
        kwargs["creationflags"] = (
            subprocess.DETACHED_PROCESS | subprocess.CREATE_NEW_PROCESS_GROUP
        )
    else:
        kwargs["start_new_session"] = True
    subprocess.Popen(cmd, **kwargs)  # noqa: S603 - command built locally
