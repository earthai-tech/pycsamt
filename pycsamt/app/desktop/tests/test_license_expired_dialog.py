# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""Tests for pycsamt.app.desktop.dialogs.license_expired_dialog."""

from __future__ import annotations

import pytest

pytest.importorskip("PySide6", reason="PySide6 required")

from pycsamt.app.desktop.dialogs.license_expired_dialog import (
    PAGE_ACADEMIC,
    PAGE_AUTHOR,
    PAGE_CHOOSE,
    PAGE_KEY,
    LicenseExpiredDialog,
)

_MID = "0000-1111-2222-3333"
from pycsamt.app.desktop.licensing.interfaces import LicenseStatus


class _FakeManager:
    def __init__(self, status, activate_result=LicenseStatus.LICENSED):
        self._status = status
        self._activate_result = activate_result
        self.activated_with: list[str] = []

    def status(self):
        return self._status

    def trial_state(self):
        return None

    def activate(self, key):
        self.activated_with.append(key)
        return self._activate_result


def test_trial_expired_headline(qapp):
    dlg = LicenseExpiredDialog(_FakeManager(LicenseStatus.TRIAL_EXPIRED))
    assert "trial has ended" in dlg._title_lbl.text()


def test_invalid_status_headline(qapp):
    dlg = LicenseExpiredDialog(_FakeManager(LicenseStatus.INVALID))
    assert "could not be verified" in dlg._title_lbl.text()
    assert dlg.windowTitle().endswith("License required")


def test_unknown_status_gets_generic_headline(qapp):
    dlg = LicenseExpiredDialog(_FakeManager(LicenseStatus.UNKNOWN))
    assert "required to continue" in dlg._title_lbl.text()


def test_exit_button_rejects_dialog(qapp):
    dlg = LicenseExpiredDialog(_FakeManager(LicenseStatus.TRIAL_EXPIRED))
    dlg._exit_btn.click()
    assert dlg.result() == dlg.DialogCode.Rejected


def test_successful_activation_accepts_dialog(qapp):
    mgr = _FakeManager(
        LicenseStatus.TRIAL_EXPIRED, activate_result=LicenseStatus.LICENSED
    )
    dlg = LicenseExpiredDialog(mgr)
    dlg._license_page._key_edit.setText("REAL-KEY")
    dlg._license_page._on_activate()
    assert mgr.activated_with == ["REAL-KEY"]
    assert dlg.result() == dlg.DialogCode.Accepted


def test_failed_activation_does_not_close_dialog(qapp):
    mgr = _FakeManager(
        LicenseStatus.TRIAL_EXPIRED, activate_result=LicenseStatus.INVALID
    )
    dlg = LicenseExpiredDialog(mgr)
    dlg._license_page._key_edit.setText("BAD-KEY")
    dlg._license_page._on_activate()
    assert dlg.result() != dlg.DialogCode.Accepted


def test_contact_button_opens_prefilled_email(qapp, monkeypatch):
    from pycsamt.app.desktop import branding

    opened = []
    monkeypatch.setattr(
        "pycsamt.app.desktop.dialogs.license_expired_dialog.QDesktopServices.openUrl",
        lambda url: opened.append(url.toString()),
    )
    dlg = LicenseExpiredDialog(_FakeManager(LicenseStatus.TRIAL_EXPIRED),
                               machine=_MID)
    dlg._choose_author.click()
    dlg._author_name_edit.setText("Ada")
    dlg._use_combo.setCurrentText("Teaching")
    dlg._contact_btn.click()
    assert opened and opened[0].startswith("mailto:" + branding.LICENSE_CONTACT)
    assert "Ada" in opened[0] and _MID not in opened[0]
    assert "Teaching" in opened[0]


def _academic(status, message="msg"):
    from pycsamt.app.desktop.licensing.academic import AcademicResult

    return AcademicResult(status, message)


def _filled(dlg, email="ada@mit.edu"):
    dlg._choose_academic.click()
    dlg._name_edit.setText("Ada")
    dlg._inst_edit.setText("MIT")
    dlg._email_edit.setText(email)


def test_academic_request_reports_sent(qapp):
    calls = []

    def fake(email, name, inst):
        calls.append((email, name, inst))
        return _academic("sent", "Key sent")

    dlg = LicenseExpiredDialog(_FakeManager(LicenseStatus.TRIAL_EXPIRED),
                               request_fn=fake, run_inline=True)
    _filled(dlg)
    dlg._request_btn.click()
    assert calls == [("ada@mit.edu", "Ada", "MIT")]
    assert "Key sent" in dlg._request_msg.text()
    assert dlg._request_btn.isEnabled()
    # A sent key moves the user straight on to pasting it.
    assert dlg.current_page() == PAGE_KEY
    assert "Key sent" in dlg._key_hint.text()


def test_free_email_is_refused_without_network(qapp):
    def fake(*a):
        raise AssertionError("must not call the service")

    dlg = LicenseExpiredDialog(_FakeManager(LicenseStatus.TRIAL_EXPIRED),
                               request_fn=fake, run_inline=True)
    _filled(dlg, email="ada@gmail.com")
    dlg._request_btn.click()
    assert "Personal email" in dlg._request_msg.text()


def test_not_institutional_points_to_manual_route(qapp):
    dlg = LicenseExpiredDialog(
        _FakeManager(LicenseStatus.TRIAL_EXPIRED),
        request_fn=lambda *a: _academic("not_institutional", "use manual"),
        run_inline=True,
    )
    _filled(dlg, email="ada@corp.example")
    dlg._request_btn.click()
    assert "use manual" in dlg._request_msg.text()
    assert dlg.current_page() == PAGE_ACADEMIC
    assert not dlg._to_author_btn.isHidden()
    dlg._to_author_btn.click()
    assert dlg.current_page() == PAGE_AUTHOR
    # What was typed carries over to the author route.
    assert dlg._author_name_edit.text() == "Ada"
    assert dlg._author_inst_edit.text() == "MIT"


def test_academic_request_runs_in_worker_thread(qapp):
    import time

    dlg = LicenseExpiredDialog(
        _FakeManager(LicenseStatus.TRIAL_EXPIRED),
        request_fn=lambda *a: _academic("sent", "Threaded"),
    )
    _filled(dlg)
    dlg._request_btn.click()
    deadline = time.monotonic() + 5.0
    while "Threaded" not in dlg._request_msg.text():
        assert time.monotonic() < deadline, "worker result never arrived"
        qapp.processEvents()
        time.sleep(0.01)


# ------------------------------------------------------ guided choice
def test_panel_opens_on_the_choice(qapp):
    dlg = LicenseExpiredDialog(_FakeManager(LicenseStatus.TRIAL_EXPIRED),
                               machine=_MID)
    assert dlg.current_page() == PAGE_CHOOSE
    assert dlg._back_btn.isHidden()


def test_machine_id_is_never_displayed(qapp):
    from PySide6.QtWidgets import QAbstractButton, QLabel

    dlg = LicenseExpiredDialog(_FakeManager(LicenseStatus.TRIAL_EXPIRED),
                               machine=_MID)
    for page in (PAGE_CHOOSE, PAGE_ACADEMIC, PAGE_AUTHOR, PAGE_KEY):
        dlg._stack.setCurrentIndex(page)
        texts = [w.text() for w in dlg.findChildren(QLabel)]
        texts += [w.text() for w in dlg.findChildren(QAbstractButton)]
        assert not any(_MID in t or "Machine ID" in t for t in texts)


def test_each_choice_opens_its_step_and_back_returns(qapp):
    dlg = LicenseExpiredDialog(_FakeManager(LicenseStatus.TRIAL_EXPIRED),
                               machine=_MID)
    for btn, page in (
        (dlg._choose_academic, PAGE_ACADEMIC),
        (dlg._choose_author, PAGE_AUTHOR),
        (dlg._choose_key, PAGE_KEY),
    ):
        btn.click()
        assert dlg.current_page() == page
        assert not dlg._back_btn.isHidden()
        dlg._back_btn.click()
        assert dlg.current_page() == PAGE_CHOOSE


def test_limit_offers_author_route(qapp):
    dlg = LicenseExpiredDialog(
        _FakeManager(LicenseStatus.TRIAL_EXPIRED),
        request_fn=lambda *a: _academic("limit", "two computers"),
        run_inline=True, machine=_MID,
    )
    _filled(dlg)
    dlg._request_btn.click()
    assert not dlg._to_author_btn.isHidden()


def test_personal_email_offers_author_route(qapp):
    dlg = LicenseExpiredDialog(_FakeManager(LicenseStatus.TRIAL_EXPIRED),
                               request_fn=lambda *a: None,
                               run_inline=True, machine=_MID)
    _filled(dlg, email="ada@gmail.com")
    dlg._request_btn.click()
    assert not dlg._to_author_btn.isHidden()


def test_copy_request_puts_full_request_on_clipboard(qapp):
    from PySide6.QtGui import QGuiApplication

    from pycsamt.app.desktop import branding

    dlg = LicenseExpiredDialog(_FakeManager(LicenseStatus.TRIAL_EXPIRED),
                               machine=_MID)
    dlg._choose_author.click()
    dlg._author_name_edit.setText("Ada")
    dlg._copy_request_btn.click()
    text = QGuiApplication.clipboard().text()
    assert branding.LICENSE_CONTACT in text and "Ada" in text
    assert _MID not in text  # online activation needs no code


def test_request_uses_the_panel_machine_id(qapp, monkeypatch):
    from pycsamt.app.desktop.licensing import academic

    seen = {}

    def fake(email, name, inst, **kw):
        seen.update(kw)
        return _academic("sent", "ok")

    monkeypatch.setattr(academic, "request_academic_key", fake)
    dlg = LicenseExpiredDialog(_FakeManager(LicenseStatus.TRIAL_EXPIRED),
                               run_inline=True, machine=_MID)
    _filled(dlg)
    dlg._request_btn.click()
    assert seen["machine"] == _MID


def test_refusal_reason_from_manager_is_shown(qapp):
    mgr = _FakeManager(LicenseStatus.TRIAL_EXPIRED,
                       activate_result=LicenseStatus.INVALID)
    mgr.last_error = "This key belongs to another computer (X)."
    dlg = LicenseExpiredDialog(mgr, machine=_MID)
    dlg._choose_key.click()
    dlg._license_page._key_edit.setText("KEY")
    dlg._license_page._on_activate()
    assert "another computer" in dlg._license_page._activate_msg.text()


def test_offline_option_adds_request_code(qapp):
    from PySide6.QtGui import QGuiApplication

    dlg = LicenseExpiredDialog(_FakeManager(LicenseStatus.TRIAL_EXPIRED),
                               machine=_MID)
    dlg._choose_author.click()
    dlg._copy_request_btn.click()
    assert "Request code" not in QGuiApplication.clipboard().text()
    dlg._offline_check.setChecked(True)
    dlg._copy_request_btn.click()
    assert "Request code: " + _MID in QGuiApplication.clipboard().text()
