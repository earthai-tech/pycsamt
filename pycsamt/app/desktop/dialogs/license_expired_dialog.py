# Author: LKouadio
# License: LGPL-3.0
"""
LicenseExpiredDialog -- the panel shown when the trial or licence ends.

The app never opens without an active trial or a valid licence. When the
30-day trial ends (or a licence expires or fails verification), this
modal panel asks one question first -- which situation fits the user --
and then shows only the step for that answer:

* **Institutional email** (students and researchers): name, institution
  and address; the licence service emails a free one-year key
  (:mod:`pycsamt.app.desktop.licensing.academic`). The request runs in a
  worker thread so the panel stays responsive. When the key is sent the
  panel moves on to the key step; when the service cannot issue it (the
  domain is not academic, or the address already has keys for two
  computers this year) it offers the author route with the details
  already filled in.
* **No institutional email** (individuals, companies, consultants): a
  short form that opens a pre-filled email to the author, or copies the
  request for webmail; the author replies with a key within 48 hours.
* **Already have a key**: the embedded
  :class:`~pycsamt.app.desktop.widgets.license_page.LicensePage`; the
  panel closes as soon as activation succeeds.

Every key is bound to this computer (an internal Machine ID sent with
each request and signed into the key), so a key cannot be shared between
computers. The ID stays internal: the panel never displays it.

``dlg.exec() == QDialog.DialogCode.Accepted`` means "continue to the main
window"; anything else means "quit".
"""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtCore import QObject, QRunnable, Qt, QThreadPool, QUrl, Signal
from PySide6.QtGui import QDesktopServices, QGuiApplication
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QCommandLinkButton,
    QDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QStackedWidget,
    QVBoxLayout,
    QWidget,
)

from .. import branding
from ..licensing import academic
from ..licensing.interfaces import LicenseManager, LicenseStatus
from ..widgets.license_page import LicensePage

#: Stack page indices.
PAGE_CHOOSE, PAGE_ACADEMIC, PAGE_AUTHOR, PAGE_KEY = range(4)

_COLORS = {
    "sent": "#16a34a",
    "not_institutional": "#b45309",
    "rate_limited": "#b45309",
    "limit": "#b45309",
}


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


def _info(text: str) -> QLabel:
    lbl = QLabel(text)
    lbl.setWordWrap(True)
    lbl.setObjectName("InfoLabel")
    return lbl


def _heading(text: str) -> QLabel:
    lbl = QLabel(f"<b style='font-size:14px'>{text}</b>")
    lbl.setWordWrap(True)
    return lbl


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
    machine : str, optional
        Machine ID sent with requests (never displayed); defaults to
        the manager's ``machine_id()`` or, failing that, this
        computer's.
    """

    def __init__(
        self,
        license_manager: LicenseManager,
        parent: QWidget | None = None,
        *,
        request_fn: Callable[..., academic.AcademicResult] | None = None,
        run_inline: bool = False,
        machine: str | None = None,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle(
            f"{branding.APP_DISPLAY_NAME} — License required"
        )
        self.setMinimumWidth(540)
        self.setModal(True)
        self._manager = license_manager
        self._request_fn = request_fn or self._default_request
        self._run_inline = run_inline
        self._machine = machine or self._resolve_machine(license_manager)
        self._job: _RequestJob | None = None
        self._build_ui()
        self._go(PAGE_CHOOSE)

    @staticmethod
    def _resolve_machine(manager) -> str:
        fn = getattr(manager, "machine_id", None)
        if callable(fn):
            return fn()
        from ..licensing.fingerprint import machine_id

        return machine_id()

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
        self._title_lbl = QLabel(
            f"<b style='font-size:15px'>{headline}</b>"
        )
        self._title_lbl.setWordWrap(True)
        root.addWidget(self._title_lbl)

        self._stack = QStackedWidget()
        self._stack.addWidget(self._build_choose_page())
        self._stack.addWidget(self._build_academic_page())
        self._stack.addWidget(self._build_author_page())
        self._stack.addWidget(self._build_key_page())
        root.addWidget(self._stack, 1)

        btn_row = QHBoxLayout()
        self._back_btn = QPushButton("← Back")
        self._back_btn.clicked.connect(lambda: self._go(PAGE_CHOOSE))
        btn_row.addWidget(self._back_btn)
        btn_row.addStretch()
        self._exit_btn = QPushButton("Exit")
        self._exit_btn.setToolTip(
            f"{branding.APP_DISPLAY_NAME} closes without a licence."
        )
        self._exit_btn.clicked.connect(self.reject)
        btn_row.addWidget(self._exit_btn)
        root.addLayout(btn_row)

    def _build_choose_page(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(_info(
            f"{branding.APP_DISPLAY_NAME} is free for students and "
            "researchers. Choose what fits you:"
        ))
        self._choose_academic = QCommandLinkButton(
            "I have an institutional email",
            "Students and researchers: a free one-year licence is sent "
            "to your university or institute address in a few minutes.",
        )
        self._choose_author = QCommandLinkButton(
            "I don't have an institutional email",
            "Individuals, companies and consultants: request a key from "
            f"the author, who replies within "
            f"{academic.MANUAL_REPLY_HOURS} hours.",
        )
        self._choose_key = QCommandLinkButton(
            "I already have a licence key",
            "Paste the key you received by email and activate it.",
        )
        self._choose_academic.clicked.connect(
            lambda: self._go(PAGE_ACADEMIC)
        )
        self._choose_author.clicked.connect(lambda: self._go(PAGE_AUTHOR))
        self._choose_key.clicked.connect(lambda: self._go(PAGE_KEY))
        for btn in (
            self._choose_academic, self._choose_author, self._choose_key
        ):
            lay.addWidget(btn)
        lay.addStretch()
        return page

    def _build_academic_page(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(_heading("Free academic licence"))
        lay.addWidget(_info(
            "The key is emailed to your institutional address and works "
            "on this computer for one year."
        ))
        form = QFormLayout()
        self._name_edit = QLineEdit()
        self._name_edit.setPlaceholderText("Your full name")
        self._inst_edit = QLineEdit()
        self._inst_edit.setPlaceholderText(
            "University or research institute"
        )
        self._email_edit = QLineEdit()
        self._email_edit.setPlaceholderText("you@university.edu")
        self._email_edit.returnPressed.connect(self._on_request)
        form.addRow("Name", self._name_edit)
        form.addRow("Institution", self._inst_edit)
        form.addRow("Institutional email", self._email_edit)
        lay.addLayout(form)
        row = QHBoxLayout()
        self._request_btn = QPushButton("Email my licence key")
        self._request_btn.clicked.connect(self._on_request)
        row.addWidget(self._request_btn)
        self._to_author_btn = QPushButton("Request from the author instead")
        self._to_author_btn.clicked.connect(self._author_from_academic)
        self._to_author_btn.setVisible(False)
        row.addWidget(self._to_author_btn)
        row.addStretch()
        lay.addLayout(row)
        self._request_msg = QLabel("")
        self._request_msg.setWordWrap(True)
        lay.addWidget(self._request_msg)
        lay.addStretch()
        return page

    def _build_author_page(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(_heading("Request a key from the author"))
        contact = academic.license_contact()
        lay.addWidget(_info(
            "Your request goes to "
            f"<b>{contact}</b>; a key for this computer arrives "
            "within "
            f"{academic.MANUAL_REPLY_HOURS} hours."
        ))
        form = QFormLayout()
        self._author_name_edit = QLineEdit()
        self._author_name_edit.setPlaceholderText("Your full name")
        self._author_inst_edit = QLineEdit()
        self._author_inst_edit.setPlaceholderText(
            "Company, institution, or \"individual\""
        )
        self._use_combo = QComboBox()
        self._use_combo.addItems(academic.USES)
        form.addRow("Name", self._author_name_edit)
        form.addRow("Organisation", self._author_inst_edit)
        form.addRow("Intended use", self._use_combo)
        lay.addLayout(form)
        # Alternative for computers that are never online: the request
        # code lets the author bind the key without online activation.
        self._offline_check = QCheckBox(
            "This computer is never connected to the internet"
        )
        self._offline_check.setToolTip(
            "Adds a request code for this computer to the email, so the "
            "author can send a key that activates offline."
        )
        lay.addWidget(self._offline_check)
        row = QHBoxLayout()
        self._contact_btn = QPushButton("Open email to the author")
        self._contact_btn.clicked.connect(self._open_contact)
        row.addWidget(self._contact_btn)
        self._copy_request_btn = QPushButton("Copy request")
        self._copy_request_btn.setToolTip(
            "Copy the request to paste into webmail"
        )
        self._copy_request_btn.clicked.connect(self._copy_request)
        row.addWidget(self._copy_request_btn)
        row.addStretch()
        lay.addLayout(row)
        # kept for callers that used the former "Buy a license…" button
        self._buy_btn = self._contact_btn
        self._author_msg = QLabel("")
        self._author_msg.setWordWrap(True)
        lay.addWidget(self._author_msg)
        self._have_key_btn = QPushButton("I received my key →")
        self._have_key_btn.setFlat(True)
        self._have_key_btn.clicked.connect(lambda: self._go(PAGE_KEY))
        lay.addWidget(self._have_key_btn, 0, Qt.AlignmentFlag.AlignLeft)
        lay.addStretch()
        return page

    def _build_key_page(self) -> QWidget:
        page = QWidget()
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(_heading("Activate your licence key"))
        self._key_hint = _info(
            "Copy the key from the email, click Paste, then Activate. "
            "A key from the author is activated online once; pyCSAMT "
            "then works offline."
        )
        lay.addWidget(self._key_hint)
        self._license_page = LicensePage(
            license_manager=self._manager
        )
        self._license_page.activated.connect(self.accept)
        # The page ends with a stretch meant for its Settings tab; inside
        # this panel it would only leave a gap.
        page_lay = self._license_page.layout()
        last = page_lay.itemAt(page_lay.count() - 1)
        if last is not None and last.spacerItem() is not None:
            page_lay.removeItem(last)
        page_lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self._license_page)
        lay.addStretch()
        return page

    # ── navigation ────────────────────────────────────────────────────
    def current_page(self) -> int:
        """Index of the step on screen (``PAGE_*`` constants)."""
        return self._stack.currentIndex()

    def _go(self, page: int) -> None:
        self._stack.setCurrentIndex(page)
        self._back_btn.setVisible(page != PAGE_CHOOSE)
        focus = {
            PAGE_ACADEMIC: self._name_edit,
            PAGE_AUTHOR: self._author_name_edit,
            PAGE_KEY: self._license_page._key_edit,
        }.get(page)
        if focus is not None:
            focus.setFocus()
        self._request_btn.setDefault(page == PAGE_ACADEMIC)
        self._license_page._btn_activate.setDefault(page == PAGE_KEY)

    def _author_from_academic(self) -> None:
        """Switch to the author route, keeping what was typed."""
        if not self._author_name_edit.text().strip():
            self._author_name_edit.setText(self._name_edit.text().strip())
        if not self._author_inst_edit.text().strip():
            self._author_inst_edit.setText(self._inst_edit.text().strip())
        self._go(PAGE_AUTHOR)

    # ── behaviour ─────────────────────────────────────────────────────
    def _default_request(self, email, name, institution):
        return academic.request_academic_key(
            email,
            name,
            institution,
            app_version=branding.get_version(),
            machine=self._machine,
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
        self._to_author_btn.setVisible(False)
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
        color = _COLORS.get(result.status, "#dc2626")
        self._request_msg.setText(
            f"<span style='color:{color}'>{result.message}</span>"
        )
        # Free-provider addresses are refused before any request; the
        # author route is the answer for them too.
        personal = (
            result.status == "invalid"
            and academic.email_domain(self._email_edit.text())
            in academic.FREE_EMAIL_DOMAINS
        )
        self._to_author_btn.setVisible(
            result.needs_author or result.status == "error" or personal
        )
        if result.ok:
            self._key_hint.setText(
                f"<span style='color:{_COLORS['sent']}'>"
                f"{result.message}</span>"
            )
            self._go(PAGE_KEY)

    def _request_parts(self) -> tuple[str, str, str, str, str]:
        return (
            self._author_name_edit.text().strip(),
            self._author_inst_edit.text().strip(),
            branding.get_version(),
            self._machine if self._offline_check.isChecked() else "",
            self._use_combo.currentText(),
        )

    def _open_contact(self) -> None:
        QDesktopServices.openUrl(
            QUrl(academic.manual_request_mailto(*self._request_parts()))
        )
        self._author_msg.setText(
            "Your email app should open with the request. If it does "
            "not, click Copy request and send it from your webmail."
        )

    def _copy_request(self) -> None:
        text = (
            f"To: {academic.license_contact()}\n"
            f"Subject: {academic.MANUAL_SUBJECT}\n\n"
            + academic.manual_request_body(*self._request_parts())
        )
        QGuiApplication.clipboard().setText(text)
        self._author_msg.setText(
            "Request copied. Paste it into a new email to "
            f"{academic.license_contact()}."
        )
