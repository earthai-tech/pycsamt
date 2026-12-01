# Author: LKouadio
# License: LGPL-3.0
"""
Academic licences: free one-year keys for students and researchers.

After the 30-day trial, a user with an institutional email asks the
licence service (a Netlify Function on pycsamt.org, see
``netlify/functions/academic-license.mjs``) for a key. The service checks
that the address belongs to a university or research institution, signs a
one-year key with the private half of the licence keypair -- which never
ships with the app -- and emails it to that address. Receiving the email
is what proves ownership of the address; the app itself never sees a key
until the user pastes it into the licence field, where the usual offline
signature check (:mod:`.signing`) applies.

Users without an institutional address use the manual route:
:func:`manual_request_mailto` opens a pre-filled email to the licence
contact (``branding.LICENSE_CONTACT``), who replies with a key within
48 hours.

Only :func:`request_academic_key` touches the network, and only when the
user asks for a key. Nothing here is needed to *verify* a key.
"""

from __future__ import annotations

import json
import re
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass

#: Licence service endpoint (Netlify Function on the documentation site).
SERVICE_URL = "https://pycsamt.org/.netlify/functions/academic-license"

#: Reply time promised for manual requests.
MANUAL_REPLY_HOURS = 48

#: Validity of an academic licence, in days.
ACADEMIC_DAYS = 365

_EMAIL_RE = re.compile(
    r"^[A-Za-z0-9._%+'-]+@([A-Za-z0-9-]+\.)+[A-Za-z]{2,}$"
)

#: Free and consumer mail providers: never accepted as institutional.
FREE_EMAIL_DOMAINS = frozenset({
    "gmail.com", "googlemail.com", "outlook.com", "hotmail.com",
    "hotmail.fr", "live.com", "live.fr", "msn.com", "yahoo.com",
    "yahoo.fr", "yahoo.co.uk", "ymail.com", "icloud.com", "me.com",
    "mac.com", "aol.com", "gmx.com", "gmx.de", "gmx.net", "web.de",
    "mail.com", "proton.me", "protonmail.com", "pm.me", "zoho.com",
    "yandex.com", "yandex.ru", "mail.ru", "qq.com", "163.com",
    "126.com", "sina.com", "sohu.com", "foxmail.com", "aliyun.com",
    "naver.com", "daum.net", "orange.fr", "free.fr", "laposte.net",
    "wanadoo.fr", "tutanota.com", "fastmail.com", "hey.com",
})


def license_contact() -> str:
    """Address that handles manual licence requests."""
    from .. import branding

    return branding.LICENSE_CONTACT


def normalize_email(email: str) -> str:
    """Trim and lower-case an address (domains are case-insensitive)."""
    return (email or "").strip().lower()


def email_domain(email: str) -> str:
    """Domain part of a normalized address, or ``""``."""
    email = normalize_email(email)
    return email.rsplit("@", 1)[1] if "@" in email else ""


def precheck_email(email: str) -> str | None:
    """Client-side check before contacting the service.

    Parameters
    ----------
    email : str
        Address typed by the user.

    Returns
    -------
    str or None
        A message explaining why the address cannot be used, or ``None``
        when it may be sent to the service. The service makes the final
        decision on whether the domain is institutional.

    Examples
    --------
    >>> precheck_email("not-an-address")
    'Enter a valid email address.'
    """
    email = normalize_email(email)
    if not _EMAIL_RE.match(email):
        return "Enter a valid email address."
    if email_domain(email) in FREE_EMAIL_DOMAINS:
        return (
            "Personal email providers cannot receive an academic licence. "
            "Use your university or institute address, or request a key "
            "from the author."
        )
    return None


@dataclass(frozen=True)
class AcademicResult:
    """Outcome of an academic-licence request.

    Attributes
    ----------
    status : str
        ``"sent"`` (a key was emailed), ``"not_institutional"`` (the
        domain is not recognised; use the manual route), ``"invalid"``
        (bad input), ``"rate_limited"``, or ``"error"`` (network or
        service failure).
    message : str
        Text to show the user.
    """

    status: str
    message: str

    @property
    def ok(self) -> bool:
        return self.status == "sent"


_STATUSES = frozenset(
    {"sent", "not_institutional", "invalid", "rate_limited", "error"}
)


def request_academic_key(
    email: str,
    name: str,
    institution: str,
    *,
    app_version: str = "",
    url: str = SERVICE_URL,
    timeout: float = 20.0,
) -> AcademicResult:
    """Ask the licence service to email a one-year academic key.

    Parameters
    ----------
    email : str
        Institutional address that will receive the key.
    name, institution : str
        Shown in the email and recorded with the issued key.
    app_version : str, optional
        Running pyCSAMT version, for the service log.
    url : str, optional
        Service endpoint; tests point it elsewhere.
    timeout : float, default 20.0
        Seconds to wait for the service.

    Returns
    -------
    AcademicResult
        Never raises for network or service errors; they become
        ``status="error"`` with a message suggesting the manual route.
    """
    problem = precheck_email(email)
    if problem:
        return AcademicResult("invalid", problem)
    if not (name or "").strip() or not (institution or "").strip():
        return AcademicResult(
            "invalid", "Enter your name and your institution."
        )
    body = json.dumps({
        "email": normalize_email(email),
        "name": name.strip(),
        "institution": institution.strip(),
        "app_version": app_version,
    }).encode("utf-8")
    req = urllib.request.Request(
        url,
        data=body,
        headers={"Content-Type": "application/json"},
        method="POST",
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            payload = json.loads(resp.read().decode("utf-8") or "{}")
    except urllib.error.HTTPError as exc:
        try:
            payload = json.loads(exc.read().decode("utf-8") or "{}")
        except (ValueError, OSError):
            payload = {}
    except (urllib.error.URLError, OSError, ValueError):
        return AcademicResult("error", _service_down_message())
    status = str(payload.get("status", "error"))
    message = str(payload.get("message") or "")
    if status not in _STATUSES:
        status = "error"
    if not message:
        message = _service_down_message()
    return AcademicResult(status, message)


def _service_down_message() -> str:
    return (
        "The licence service could not be reached. Check your connection "
        "and try again, or request a key from the author."
    )


def manual_request_mailto(
    name: str = "",
    institution: str = "",
    app_version: str = "",
) -> str:
    """``mailto:`` link for a manual licence request.

    Parameters
    ----------
    name, institution, app_version : str, optional
        Pre-filled into the message body.

    Returns
    -------
    str
        Link addressed to :func:`license_contact`.
    """
    subject = "pyCSAMT Desktop licence request"
    body = (
        "Hello,\n\n"
        "I would like a licence key for pyCSAMT Desktop.\n\n"
        f"Name: {name}\n"
        f"Institution / organisation: {institution}\n"
        f"pyCSAMT version: {app_version}\n"
        "Intended use (research, teaching, project): \n\n"
        "Thank you.\n"
    )
    query = urllib.parse.urlencode(
        {"subject": subject, "body": body}, quote_via=urllib.parse.quote
    )
    return "mailto:" + license_contact() + "?" + query
