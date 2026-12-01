# License: LGPL-3.0
"""Academic licences: client checks, service protocol and key interop."""

from __future__ import annotations

import io
import json
import shutil
import subprocess
import urllib.error
from pathlib import Path

import pytest

from pycsamt.app.desktop.licensing import academic, signing

REPO = Path(__file__).resolve().parents[4]
FUNCTION = REPO / "netlify" / "functions" / "academic-license.mjs"


# ------------------------------------------------------------ prechecks
@pytest.mark.parametrize("email", ["x@gmail.com", "Y@QQ.com", "z@yahoo.fr"])
def test_free_providers_are_refused(email):
    assert "Personal email" in academic.precheck_email(email)


@pytest.mark.parametrize("email", ["no-at-sign", "a@b", "a@@b.edu"])
def test_malformed_addresses_are_refused(email):
    assert academic.precheck_email(email) == "Enter a valid email address."


@pytest.mark.parametrize(
    "email", ["a.b@inphb.ci", "x@mit.edu", "y@ox.ac.uk", "Z@Uni-Bonn.DE"]
)
def test_institution_like_addresses_pass_precheck(email):
    assert academic.precheck_email(email) is None


# ------------------------------------------------------ service protocol
class _Resp(io.BytesIO):
    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def _fake_urlopen(payload, *, capture=None, http_error=None):
    def opener(req, timeout=0):
        if capture is not None:
            capture["body"] = json.loads(req.data.decode())
            capture["url"] = req.full_url
        if http_error is not None:
            raise urllib.error.HTTPError(
                req.full_url, http_error, "err", {},
                io.BytesIO(json.dumps(payload).encode()),
            )
        return _Resp(json.dumps(payload).encode())
    return opener


def test_request_posts_normalized_fields(monkeypatch):
    seen = {}
    monkeypatch.setattr(
        academic.urllib.request, "urlopen",
        _fake_urlopen({"status": "sent", "message": "sent!"}, capture=seen),
    )
    res = academic.request_academic_key(
        " Ada@INPHB.ci ", "Ada", "INP-HB", app_version="2.7.0",
        machine="0000-1111-2222-3333",
    )
    assert res.ok and res.message == "sent!"
    assert seen["body"] == {"email": "ada@inphb.ci", "name": "Ada",
                            "institution": "INP-HB", "app_version": "2.7.0",
                            "machine": "0000-1111-2222-3333"}
    assert seen["url"] == academic.SERVICE_URL


def test_service_rejection_is_reported(monkeypatch):
    monkeypatch.setattr(
        academic.urllib.request, "urlopen",
        _fake_urlopen({"status": "not_institutional", "message": "no"},
                      http_error=200 and None),
    )
    res = academic.request_academic_key("a@corp.example", "A", "Corp")
    assert res.status == "not_institutional" and not res.ok


def test_http_error_body_is_used(monkeypatch):
    monkeypatch.setattr(
        academic.urllib.request, "urlopen",
        _fake_urlopen({"status": "rate_limited", "message": "slow down"},
                      http_error=429),
    )
    res = academic.request_academic_key("a@mit.edu", "A", "MIT")
    assert (res.status, res.message) == ("rate_limited", "slow down")


def test_network_failure_never_raises(monkeypatch):
    def boom(req, timeout=0):
        raise urllib.error.URLError("offline")
    monkeypatch.setattr(academic.urllib.request, "urlopen", boom)
    res = academic.request_academic_key("a@mit.edu", "A", "MIT")
    assert res.status == "error" and "author" in res.message


def test_missing_name_is_caught_before_network(monkeypatch):
    def fail(*a, **k):
        raise AssertionError("must not contact the service")
    monkeypatch.setattr(academic.urllib.request, "urlopen", fail)
    assert academic.request_academic_key("a@mit.edu", "", "MIT").status \
        == "invalid"


def test_manual_mailto_targets_license_contact():
    from pycsamt.app.desktop import branding

    link = academic.manual_request_mailto("Ada", "Lab", "2.7.0")
    assert link.startswith("mailto:" + branding.LICENSE_CONTACT + "?")
    assert "Ada" in link.replace("%20", " ")


# --------------------------------------------- server key <-> app verifier
@pytest.mark.skipif(shutil.which("node") is None, reason="needs Node.js")
def test_server_signed_key_verifies_in_the_app(monkeypatch):
    """A key signed by the Netlify function is accepted by signing.py."""
    from cryptography.hazmat.primitives import serialization
    from cryptography.hazmat.primitives.asymmetric.ed25519 import (
        Ed25519PrivateKey,
    )

    private = Ed25519PrivateKey.generate()  # throwaway test key
    seed = private.private_bytes(
        serialization.Encoding.Raw, serialization.PrivateFormat.Raw,
        serialization.NoEncryption(),
    ).hex()
    public = private.public_key().public_bytes(
        serialization.Encoding.Raw, serialization.PublicFormat.Raw
    ).hex()
    script = (
        f"import({json.dumps(FUNCTION.as_uri())}).then(m => {{"
        "const now = new Date();"
        "const exp = new Date(now.getTime() + 365 * 86400000);"
        f"process.stdout.write(m.signLicense('ada@inphb.ci', now, exp, "
        f"'{seed}'));"
        "});"
    )
    key = subprocess.run(
        ["node", "-e", script], capture_output=True, text=True, check=True,
        timeout=60,
    ).stdout.strip()
    monkeypatch.setattr(signing, "PUBLIC_KEY_HEX", public)
    lic = signing.verify_and_parse(key)
    assert lic.customer == "ada@inphb.ci"
    assert lic.features == ("academic",)
    assert lic.seats == 1 and not lic.is_expired
    days = (lic.expires_at - lic.issued_at).days
    assert days == 365
    # Tampering with the payload breaks the signature.
    with pytest.raises(signing.LicenseError):
        signing.verify_and_parse("x" + key)


# ------------------------------------------------------ machine binding
class _Resp:
    def __init__(self, body):
        self._body = body

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def read(self):
        return self._body


def test_machine_id_format_is_stable():
    import re

    from pycsamt.app.desktop.licensing.fingerprint import (
        format_machine_id,
        machine_id,
    )

    mid = format_machine_id("0" * 32)
    assert mid == "390D-8696-369D-78DE"
    assert format_machine_id("1" * 32) != mid
    assert re.fullmatch(r"[0-9A-F]{4}(-[0-9A-F]{4}){3}", machine_id())


def test_request_sends_machine_id(monkeypatch):
    sent = {}

    def fake_urlopen(req, timeout):
        sent.update(json.loads(req.data.decode("utf-8")))
        return _Resp(b'{"status": "sent", "message": "ok"}')

    monkeypatch.setattr(academic.urllib.request, "urlopen", fake_urlopen)
    academic.request_academic_key("a@mit.edu", "A", "MIT",
                                  machine="0000-1111-2222-3333")
    assert sent["machine"] == "0000-1111-2222-3333"


def test_limit_status_routes_to_author(monkeypatch):
    monkeypatch.setattr(
        academic.urllib.request, "urlopen",
        lambda req, timeout: _Resp(
            b'{"status": "limit", "message": "two computers"}'
        ),
    )
    res = academic.request_academic_key("a@mit.edu", "A", "MIT",
                                        machine="0000-1111-2222-3333")
    assert res.status == "limit" and res.needs_author and not res.ok


def test_manual_request_carries_machine_and_use():
    body = academic.manual_request_body(
        "Ada", "Lab", "2.7.0", machine="0000-1111-2222-3333",
        purpose="Teaching",
    )
    assert "Request code: 0000-1111-2222-3333" in body
    assert "Intended use: Teaching" in body
    link = academic.manual_request_mailto(
        "Ada", "Lab", "2.7.0", machine="0000-1111-2222-3333"
    )
    assert "0000-1111-2222-3333" in link


def test_issue_tool_binds_machine(monkeypatch):
    from cryptography.hazmat.primitives import serialization
    from cryptography.hazmat.primitives.asymmetric.ed25519 import (
        Ed25519PrivateKey,
    )

    from pycsamt.app.desktop.licensing.tools import issue_license

    private = Ed25519PrivateKey.generate()
    public = private.public_key().public_bytes(
        serialization.Encoding.Raw, serialization.PublicFormat.Raw
    ).hex()
    monkeypatch.setattr(signing, "PUBLIC_KEY_HEX", public)
    key = issue_license.issue("ada@inphb.ci", days=30,
                              private_key=private,
                              machine="0000-1111-2222-3333")
    assert signing.verify_and_parse(key).machine == "0000-1111-2222-3333"
    unbound = issue_license.issue("ada@inphb.ci", private_key=private)
    assert signing.verify_and_parse(unbound).machine is None


def _node(script):
    return subprocess.run(
        ["node", "-e", script], capture_output=True, text=True,
        check=True, timeout=60,
    ).stdout.strip()


@pytest.mark.skipif(shutil.which("node") is None, reason="needs Node.js")
def test_server_machine_bound_key_matches_python_payload(monkeypatch):
    """The function signs the same bytes as build_signing_payload."""
    from cryptography.hazmat.primitives import serialization
    from cryptography.hazmat.primitives.asymmetric.ed25519 import (
        Ed25519PrivateKey,
    )

    private = Ed25519PrivateKey.generate()
    seed = private.private_bytes(
        serialization.Encoding.Raw, serialization.PrivateFormat.Raw,
        serialization.NoEncryption(),
    ).hex()
    public = private.public_key().public_bytes(
        serialization.Encoding.Raw, serialization.PublicFormat.Raw
    ).hex()
    key = _node(
        f"import({json.dumps(FUNCTION.as_uri())}).then(m => {{"
        "const now = new Date();"
        "const exp = new Date(now.getTime() + 365 * 86400000);"
        "process.stdout.write(m.signLicense('ada@inphb.ci', now, exp, "
        f"'{seed}', ['academic'], '0000-1111-2222-3333'));"
        "});"
    )
    monkeypatch.setattr(signing, "PUBLIC_KEY_HEX", public)
    lic = signing.verify_and_parse(key)
    assert lic.machine == "0000-1111-2222-3333"
    rebuilt = signing.build_signing_payload(
        customer=lic.customer, seats=lic.seats, issued_at=lic.issued_at,
        expires_at=lic.expires_at, features=lic.features,
        machine=lic.machine,
    )
    assert signing._b64url_decode(key.split(".")[0]) == rebuilt


@pytest.mark.skipif(shutil.which("node") is None, reason="needs Node.js")
def test_service_machine_policy():
    """One key per computer; two computers per address and year."""
    out = _node(
        f"import({json.dumps(FUNCTION.as_uri())}).then(m => {{"
        "const now = new Date('2027-01-10T00:00:00Z');"
        "const day = (d) => new Date(now - d * 86400000).toISOString();"
        "const r = m.upgradeRecord(null);"
        "const res = {};"
        "res.first = m.decideIssue(r, 'A', now).action;"
        "r.machines.A = {issued: day(40), lastSent: day(40)};"
        "res.sameMachine = m.decideIssue(r, 'A', now).action;"
        "r.machines.A.lastSent = day(0.5);"
        "res.sameDay = m.decideIssue(r, 'A', now).action;"
        "res.replacement = m.decideIssue(r, 'B', now).action;"
        "r.machines.B = {issued: day(5), lastSent: day(5)};"
        "res.third = m.decideIssue(r, 'C', now).action;"
        "r.machines.A.issued = day(400);"
        "res.afterAYear = m.decideIssue(r, 'C', now).action;"
        "const legacy = m.upgradeRecord({key: 'k', issued: day(3),"
        " expires: day(-300), lastSent: day(3), name: 'n'});"
        "res.legacy = Object.keys(legacy.machines).join();"
        "process.stdout.write(JSON.stringify(res));"
        "});"
    )
    assert json.loads(out) == {
        "first": "issue",
        "sameMachine": "resend",
        "sameDay": "rate_limited",
        "replacement": "issue",
        "third": "limit",
        "afterAYear": "issue",
        "legacy": "UNBOUND",
    }


def test_manual_request_has_no_code_by_default():
    body = academic.manual_request_body("Ada", "Lab", "2.7.0")
    assert "Request code" not in body
    assert "0000" not in academic.manual_request_mailto("Ada", "Lab")


def test_activate_online_posts_key_and_machine(monkeypatch):
    sent = {}

    def fake_urlopen(req, timeout):
        sent.update(json.loads(req.data.decode("utf-8")))
        return _Resp(b'{"status": "activated", "message": "ok", '
                     b'"key": "BOUND"}')

    monkeypatch.setattr(academic.urllib.request, "urlopen", fake_urlopen)
    res = academic.activate_online(" KEY ", machine="0000-1111-2222-3333")
    assert res.ok and res.key == "BOUND"
    assert sent == {"action": "activate", "key": "KEY",
                    "machine": "0000-1111-2222-3333", "app_version": ""}


def test_activate_online_without_network_explains(monkeypatch):
    def boom(*a, **k):
        raise urllib.error.URLError("offline")

    monkeypatch.setattr(academic.urllib.request, "urlopen", boom)
    res = academic.activate_online("KEY", machine="0000-1111-2222-3333")
    assert res.status == "error" and not res.ok
    assert "internet connection once" in res.message


@pytest.mark.skipif(shutil.which("node") is None, reason="needs Node.js")
def test_service_verifies_and_rebinds_activation_keys(monkeypatch):
    """verifyLicense accepts the app's keys; the service-bound key
    verifies in the app; the activation policy matches the request
    policy."""
    from cryptography.hazmat.primitives import serialization
    from cryptography.hazmat.primitives.asymmetric.ed25519 import (
        Ed25519PrivateKey,
    )

    from pycsamt.app.desktop.licensing.tools import issue_license

    private = Ed25519PrivateKey.generate()
    seed = private.private_bytes(
        serialization.Encoding.Raw, serialization.PrivateFormat.Raw,
        serialization.NoEncryption(),
    ).hex()
    public = private.public_key().public_bytes(
        serialization.Encoding.Raw, serialization.PublicFormat.Raw
    ).hex()
    monkeypatch.setattr(signing, "PUBLIC_KEY_HEX", public)
    key = issue_license.issue("A. User", days=30, private_key=private)
    out = _node(
        f"import({json.dumps(FUNCTION.as_uri())}).then(m => {{"
        f"const p = m.verifyLicense('{key}', '{seed}');"
        f"const bad = m.verifyLicense('x{key}', '{seed}');"
        "const bound = m.signLicense(p.customer, new Date(),"
        " new Date(p.expires), "
        f"'{seed}', p.features, '0000-1111-2222-3333');"
        "const now = new Date('2027-01-10T00:00:00Z');"
        "const day = (d) => new Date(now - d * 86400000).toISOString();"
        "const r = {binds: {}};"
        "const res = {customer: p.customer, bad, bound};"
        "res.first = m.decideActivation(r, 'A', now).action;"
        "r.binds.A = {bound: day(10)};"
        "res.same = m.decideActivation(r, 'A', now).action;"
        "res.move = m.decideActivation(r, 'B', now).action;"
        "r.binds.B = {bound: day(2)};"
        "res.third = m.decideActivation(r, 'C', now).action;"
        "process.stdout.write(JSON.stringify(res));"
        "});"
    )
    res = json.loads(out)
    assert res["customer"] == "A. User" and res["bad"] is None
    lic = signing.verify_and_parse(res["bound"])
    assert lic.machine == "0000-1111-2222-3333"
    assert (res["first"], res["same"], res["move"], res["third"]) == (
        "bind", "same", "bind", "taken")
