# Author: LKouadio
# License: LGPL-3.0
"""
LicenseExpiredDialog -- the panel shown when the trial or licence ends.

The app never opens without an active trial or a valid licence. When the
30-day trial ends (or a licence expires or fails verification), this modal
panel offers three routes, top to bottom:

1. **Students and researchers** enter their name, institution and
   institutional email; the licence service emails them a free one-year
   key (:mod:`pycsamt.app.desktop.licensing.academic`). The request runs
   in a worker thread so the panel stays responsive.
2. **No institutional email?** opens a pre-filled email to the licence
   contact, who replies with a key within 48 hours.
3. **Already have a key?** pastes it into the embedded
   :class:`~pycsamt.app.desktop.widgets.license_page.LicensePage`; the
   panel closes as soon as activation succeeds.

``dlg.exec() == QDialog.DialogCode.Accepted`` means "continue to the main
window"; anything else means "quit".
"""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtCore import QObject, QRunnable, QThreadPool, QUrl, Signal
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .. import branding
from ..licensing import academic
from ..licensing.interfaces import LicenseManager, LicenseStatus
from ..widgets.license_page import LicensePage


class _Signals(QObject):
    done = Signal(object)  # academic.AcademicResult


class _RequestJob(QRunnable):
    """Runs one academic-licence request off the GUI thread."""

    def __init__(self, fn: Callable[[], academic.AcademicResult]) -> None:
        super().__init__()
        self.signals = _Signals()
        self._fn = fn

    def run(self) -> None:  # pragma: no cover - exercised via signals
        try:
            result = self._fn()
        except Exception as exc:  # noqa: BLE001 - shown to the user
            result = academic.AcademicResult("error", str(exc))
        self.signals.done.emit(result)


class LicenseExpiredDialog(QDialog):
    """Blocking gate shown when the status is not ``TRIAL_ACTIVE`` or
    ``LICENSED``.

    Parameters
    ----------
    license_manager : LicenseManager
        Persists and verifies the key pasted by the user.
    parent : QWidget, optional
    request_fn : callable, optional
        ``(email, name, institution) -> AcademicResult``; defaults to
        :func:`~pycsamt.app.desktop.licensing.academic.request_academic_key`.
        Tests inject a stub so nothing touches the network.
    run_inline : bool, default False
        Run the request on the calling thread (tests).
    """

    def __init__(
        self,
        license_manager: LicenseManager,
        parent: QWidget | None = None,
        *,
        request_fn: Callable[..., academic.AcademicResult] | None = None,
        run_inline: bool = False,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle(f"{branding.APP_DISPLAY_NAME} — License required")
        self.setMinimumWidth(520)
        self.setModal(True)
        self._manager = license_manager
        self._request_fn = request_fn or self._default_request
        self._run_inline = run_inline
        self._job: _RequestJob | None = None
        self._build_ui()

    # ── UI ────────────────────────────────────────────────────────────
    def _build_ui(self) -> None:
        root = QVBoxLayout(self)
        root.setSpacing(12)

        status = self._manager.status()
        if status == LicenseStatus.TRIAL_EXPIRED:
            headline = "Your 30-day free trial has ended."
        elif status == LicenseStatus.INVALID:
            headline = ("Your license could not be verified or has "
                        "expired.")
        else:
            headline = "A license or active trial is required to continue."
        self._title_lbl = QLabel(f"<b style='font-size:15px'>{headline}</b>")
        self._title_lbl.setWordWrap(True)
        root.addWidget(self._title_lbl)

        intro = QLabel(
            f"{branding.APP_DISPLAY_NAME} is free for students and "
            "researchers: a one-year licence is sent to your institutional "
            "email. Without one, ask the author for a key."
        )
        intro.setWordWrap(True)
        intro.setObjectName("InfoLabel")
        root.addWidget(intro)

        # 1. academic licence
        box = QGroupBox("Students and researchers — free one-year licence")
        form = QFormLayout(box)
        self._name_edit = QLineEdit()
        self._name_edit.setPlaceholderText("Your full name")
        self._inst_edit = QLineEdit()
        self._inst_edit.setPlaceholderText("University or research institute")
        self._email_edit = QLineEdit()
        self._email_edit.setPlaceholderText("you@university.edu")
        form.addRow("Name", self._name_edit)
        form.addRow("Institution", self._inst_edit)
        form.addRow("Institutional email", self._email_edit)
        row = QHBoxLayout()
        self._request_btn = QPushButton("Email my licence key")
        self._request_btn.setDefault(True)
        self._request_btn.clicked.connect(self._on_request)
        row.addWidget(self._request_btn)
        row.addStretch()
        form.addRow(row)
        self._request_msg = QLabel("")
        self._request_msg.setWordWrap(True)
        form.addRow(self._request_msg)
        root.addWidget(box)

        # 2. manual route
        manual = QGroupBox("No institutional email?")
        mlay = QHBoxLayout(manual)
        mtxt = QLabel(
            "Email the author; you will receive a licence key within "
            f"{academic.MANUAL_REPLY_HOURS} hours."
        )
        mtxt.setWordWrap(True)
        mlay.addWidget(mtxt, 1)
        self._contact_btn = QPushButton("Email the author…")
        self._contact_btn.clicked.connect(self._open_contact)
        mlay.addWidget(self._contact_btn)
        root.addWidget(manual)
        # kept for callers that used the former "Buy a license…" button
        self._buy_btn = self._contact_btn

        # 3. key entry
        keybox = QGroupBox("Already have a key?")
        klay = QVBoxLayout(keybox)
        self._license_page = LicensePage(license_manager=self._manager)
        self._license_page.activated.connect(self.accept)
        # The page ends with a stretch meant for its Settings tab; inside
        # this panel it would only leave a gap.
        page_lay = self._license_page.layout()
        last = page_lay.itemAt(page_lay.count() - 1)
        if last is not None and last.spacerItem() is not None:
            page_lay.removeItem(last)
        page_lay.setContentsMargins(0, 0, 0, 0)
        klay.addWidget(self._license_page)
        root.addWidget(keybox)

        btn_row = QHBoxLayout()
        note = QLabel(
            f"{branding.APP_DISPLAY_NAME} closes if you exit without "
            "activating."
        )
        note.setObjectName("InfoLabel")
        btn_row.addWidget(note)
        btn_row.addStretch()
        self._exit_btn = QPushButton("Exit")
        self._exit_btn.clicked.connect(self.reject)
        btn_row.addWidget(self._exit_btn)
        root.addLayout(btn_row)

    # ── behaviour ─────────────────────────────────────────────────────
    @staticmethod
    def _default_request(email, name, institution):
        return academic.request_academic_key(
            email, name, institution, app_version=branding.get_version()
        )

    def _on_request(self) -> None:
        email = self._email_edit.text()
        name = self._name_edit.text()
        inst = self._inst_edit.text()
        problem = academic.precheck_email(email)
        if problem is None and not (name.strip() and inst.strip()):
            problem = "Enter your name and your institution."
        if problem:
            self._show_result(academic.AcademicResult("invalid", problem))
            return
        self._request_btn.setEnabled(False)
        self._request_msg.setText("Requesting your licence…")
        call = lambda: self._request_fn(email, name, inst)  # noqa: E731
        if self._run_inline:
            self._show_result(call())
            return
        self._job = _RequestJob(call)
        self._job.signals.done.connect(self._show_result)
        QThreadPool.globalInstance().start(self._job)

    def _show_result(self, result: academic.AcademicResult) -> None:
        self._request_btn.setEnabled(True)
        color = {"sent": "#16a34a", "not_institutional": "#b45309",
                 "rate_limited": "#b45309"}.get(result.status, "#dc2626")
        self._request_msg.setText(
            f"<span style='color:{color}'>{result.message}</span>"
        )
        if result.ok:
            self._license_page._key_edit.setFocus()

    def _open_contact(self) -> None:
        QDesktopServices.openUrl(QUrl(academic.manual_request_mailto(
            self._name_edit.text().strip(),
            self._inst_edit.text().strip(),
            branding.get_version(),
        )))
