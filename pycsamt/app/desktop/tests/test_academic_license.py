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
        " Ada@INPHB.ci ", "Ada", "INP-HB", app_version="2.7.0"
    )
    assert res.ok and res.message == "sent!"
    assert seen["body"] == {"email": "ada@inphb.ci", "name": "Ada",
                            "institution": "INP-HB", "app_version": "2.7.0"}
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
