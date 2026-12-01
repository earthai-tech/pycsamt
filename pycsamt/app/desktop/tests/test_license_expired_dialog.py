# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""Tests for pycsamt.app.desktop.dialogs.license_expired_dialog."""

from __future__ import annotations

import pytest

pytest.importorskip("PySide6", reason="PySide6 required")

from pycsamt.app.desktop.dialogs.license_expired_dialog import (
    LicenseExpiredDialog,
)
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
    dlg = LicenseExpiredDialog(_FakeManager(LicenseStatus.TRIAL_EXPIRED))
    dlg._name_edit.setText("Ada")
    dlg._contact_btn.click()
    assert opened and opened[0].startswith("mailto:" + branding.LICENSE_CONTACT)
    assert "Ada" in opened[0]


def _academic(status, message="msg"):
    from pycsamt.app.desktop.licensing.academic import AcademicResult

    return AcademicResult(status, message)


def _filled(dlg, email="ada@mit.edu"):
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
