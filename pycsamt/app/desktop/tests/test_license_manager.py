# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""Tests for pycsamt.app.desktop.licensing.manager.OfflineLicenseManager.

Uses a throwaway Ed25519 keypair (monkeypatched over ``signing.
PUBLIC_KEY_HEX``, same technique as test_signing.py) plus a dict-backed
fake settings object -- no QSettings/Qt, no real filesystem/registry
writes.
"""

from __future__ import annotations

import datetime as dt

import pytest

pytest.importorskip("cryptography", reason="cryptography required")

from cryptography.hazmat.primitives import serialization
from cryptography.hazmat.primitives.asymmetric.ed25519 import (
    Ed25519PrivateKey,
)

from pycsamt.app.desktop.licensing import manager as manager_mod
from pycsamt.app.desktop.licensing import signing
from pycsamt.app.desktop.licensing.academic import ActivationResult
from pycsamt.app.desktop.licensing.interfaces import LicenseStatus
from pycsamt.app.desktop.licensing.manager import (
    OfflineLicenseManager,
    get_default_manager,
)


class _FakeSettings:
    def __init__(self):
        self._data: dict[str, str] = {}

    def value(self, key, default="", type=None):  # noqa: A002
        return self._data.get(key, default)

    def setValue(self, key, value):
        self._data[key] = value

    def sync(self):
        pass


THIS_MACHINE = "AAAA-BBBB-CCCC-DDDD"


@pytest.fixture()
def online(monkeypatch):
    """Stub of the licence service's activation endpoint.

    Set ``online.result`` to an ``ActivationResult`` to answer with it;
    by default it binds the key like the service does, using the test
    keypair. ``online.calls`` records each call.
    """

    class _Online:
        calls: list = []
        result = None
        signer = None

        def __call__(self, key, *, machine=None, **kw):
            self.calls.append((key, machine))
            if self.result is not None:
                return self.result
            lic = signing.verify_and_parse(key)
            return ActivationResult(
                "activated", "ok",
                self.signer(customer=lic.customer,
                            expires_at=lic.expires_at,
                            features=lic.features, machine=machine),
            )

    stub = _Online()
    stub.calls = []
    monkeypatch.setattr(manager_mod, "activate_online", stub)
    monkeypatch.setattr(manager_mod, "machine_id", lambda: THIS_MACHINE)
    return stub


@pytest.fixture()
def signed_key(monkeypatch, online):
    priv = Ed25519PrivateKey.generate()
    pub = priv.public_key()
    raw = pub.public_bytes(
        encoding=serialization.Encoding.Raw,
        format=serialization.PublicFormat.Raw,
    )
    monkeypatch.setattr(signing, "PUBLIC_KEY_HEX", raw.hex())

    def _make(**kwargs):
        payload_bytes = signing.build_signing_payload(**kwargs)
        sig = priv.sign(payload_bytes)
        return signing.encode_license_key(payload_bytes, sig)

    online.signer = _make
    return _make


def test_no_stored_key_reports_trial_active_on_first_use():
    mgr = OfflineLicenseManager(_FakeSettings())
    assert mgr.status() == LicenseStatus.TRIAL_ACTIVE
    assert mgr.trial_state() is not None


def test_activate_with_valid_key_persists_and_reports_licensed(signed_key):
    settings = _FakeSettings()
    mgr = OfflineLicenseManager(settings)
    key = signed_key(customer="Acme")

    result = mgr.activate(key)
    assert result == LicenseStatus.LICENSED
    assert mgr.status() == LicenseStatus.LICENSED
    assert mgr.trial_state() is None
    # The stored key is the one bound to this computer online.
    stored = settings.value("license/key")
    assert signing.verify_and_parse(stored).machine == THIS_MACHINE


def test_activate_with_garbage_key_reports_invalid_and_does_not_persist():
    settings = _FakeSettings()
    mgr = OfflineLicenseManager(settings)

    result = mgr.activate("not-a-real-key")
    assert result == LicenseStatus.INVALID
    assert settings.value("license/key") == ""
    assert mgr.status() == LicenseStatus.TRIAL_ACTIVE  # falls back to trial


def test_activate_with_already_expired_key_reports_invalid(signed_key):
    settings = _FakeSettings()
    mgr = OfflineLicenseManager(settings)
    past = dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=1)
    key = signed_key(customer="Acme", expires_at=past)

    result = mgr.activate(key)
    assert result == LicenseStatus.INVALID
    assert settings.value("license/key") == ""


def test_stored_expired_key_reports_invalid_on_status_check(signed_key):
    settings = _FakeSettings()
    # Sign a key that is valid *now* so activate() accepts it, then move
    # time forward by monkeypatching a pre-expired one directly into
    # storage to exercise the "previously valid, now expired" read path.
    past = dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=1)
    key = signed_key(customer="Acme", expires_at=past)
    settings.setValue("license/key", key)

    mgr = OfflineLicenseManager(settings)
    assert mgr.status() == LicenseStatus.INVALID


def test_stored_corrupted_key_reports_invalid_not_a_crash():
    settings = _FakeSettings()
    settings.setValue("license/key", "garbage.garbage")
    mgr = OfflineLicenseManager(settings)
    assert mgr.status() == LicenseStatus.INVALID


def test_get_default_manager_returns_the_same_instance(monkeypatch):
    # Fake out OfflineLicenseManager itself so this never touches a real
    # QSettings (the real default writes into the actual OS user-config
    # store under branding.ORG_NAME/APP_NAME -- not something a test run
    # should do as a side effect).
    built = []

    class _FakeOfflineLicenseManager:
        def __init__(self):
            built.append(self)

    monkeypatch.setattr(manager_mod, "OfflineLicenseManager", _FakeOfflineLicenseManager)
    manager_mod._default_manager = None
    try:
        first = get_default_manager()
        second = get_default_manager()
        assert first is second
        assert len(built) == 1
    finally:
        manager_mod._default_manager = None


# --------------------------------------------------- machine-bound keys
def test_key_bound_to_this_machine_activates(signed_key):
    mgr = OfflineLicenseManager(_FakeSettings())
    key = signed_key(customer="ada@inphb.ci", machine="aaaa-bbbb-cccc-dddd")
    assert mgr.activate(key) == LicenseStatus.LICENSED
    assert mgr.status() == LicenseStatus.LICENSED


def test_key_bound_to_another_machine_is_refused(signed_key):
    settings = _FakeSettings()
    mgr = OfflineLicenseManager(settings)
    key = signed_key(customer="ada@inphb.ci", machine="1111-2222-3333-4444")
    assert mgr.activate(key) == LicenseStatus.INVALID
    assert settings.value("license/key") == ""
    assert "another computer" in mgr.last_error
    # The IDs stay internal: the message never shows them.
    assert "1111-2222-3333-4444" not in mgr.last_error
    assert "AAAA-BBBB-CCCC-DDDD" not in mgr.last_error


def test_stored_key_copied_to_another_machine_is_invalid(signed_key):
    """A settings file copied with its key does not carry the licence."""
    settings = _FakeSettings()
    settings.setValue(
        "license/key",
        signed_key(customer="x", machine="1111-2222-3333-4444"),
    )
    assert OfflineLicenseManager(settings).status() == LicenseStatus.INVALID


def test_unbound_key_is_activated_online_once(signed_key, online):
    settings = _FakeSettings()
    mgr = OfflineLicenseManager(settings)
    key = signed_key(customer="Acme")
    assert mgr.activate(key) == LicenseStatus.LICENSED
    assert online.calls == [(key, THIS_MACHINE)]
    # Later checks are offline.
    assert mgr.status() == LicenseStatus.LICENSED
    assert len(online.calls) == 1


def test_bound_key_activates_without_network(signed_key, online):
    mgr = OfflineLicenseManager(_FakeSettings())
    key = signed_key(customer="Acme", machine=THIS_MACHINE)
    assert mgr.activate(key) == LicenseStatus.LICENSED
    assert online.calls == []


def test_online_refusal_is_reported(signed_key, online):
    online.result = ActivationResult(
        "taken", "This key is already active on 2 computers."
    )
    settings = _FakeSettings()
    mgr = OfflineLicenseManager(settings)
    assert mgr.activate(signed_key(customer="Acme")) \
        == LicenseStatus.INVALID
    assert "already active" in mgr.last_error
    assert settings.value("license/key") == ""


def test_offline_activation_failure_keeps_trial(signed_key, online):
    online.result = ActivationResult("error", "needs internet once")
    settings = _FakeSettings()
    mgr = OfflineLicenseManager(settings)
    assert mgr.activate(signed_key(customer="Acme")) \
        == LicenseStatus.INVALID
    assert "internet" in mgr.last_error
    assert mgr.status() == LicenseStatus.TRIAL_ACTIVE


def test_stored_unbound_key_is_not_a_licence(signed_key):
    """Writing an unbound key into the settings skips activation and
    must not count."""
    settings = _FakeSettings()
    settings.setValue("license/key", signed_key(customer="Acme"))
    assert OfflineLicenseManager(settings).status() \
        == LicenseStatus.INVALID


def test_expired_key_reports_reason(signed_key):
    mgr = OfflineLicenseManager(_FakeSettings())
    past = dt.datetime.now(dt.timezone.utc) - dt.timedelta(days=1)
    mgr.activate(signed_key(customer="Acme", expires_at=past))
    assert "expired" in mgr.last_error
