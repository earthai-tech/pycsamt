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

Every key is bound to the requesting computer's Machine ID
(:func:`.fingerprint.machine_id`), so a key cannot be shared: another
computer refuses it. Per address, the service issues keys for at most
two computers a year (the first computer and one replacement); beyond
that it answers ``"limit"`` and the author decides.

Users without an institutional address use the manual route:
:func:`manual_request_mailto` opens a pre-filled email to the licence
contact (``branding.LICENSE_CONTACT``), who replies with an activation
key within 48 hours.

Keys issued by hand by the author carry no computer: they are
activation keys. :func:`activate_online` sends one to the service with
this computer's Machine ID the first time it is activated and receives
the same licence bound to this computer; the user never sees or sends
the ID. For a computer that never goes online, the user can include a
*request code* (the Machine ID) in the email to the author, who then
issues a bound key with ``issue_license.py --machine``.

Only :func:`request_academic_key` and :func:`activate_online` touch the
network, and only when the user asks. Nothing here is needed to *verify*
a key.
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
        (bad input), ``"rate_limited"``, ``"limit"`` (the address
        already has keys for two computers this year; use the manual
        route), or ``"error"`` (network or service failure).
    message : str
        Text to show the user.
    """

    status: str
    message: str

    @property
    def ok(self) -> bool:
        return self.status == "sent"

    @property
    def needs_author(self) -> bool:
        """True when only the author can issue the key (manual route)."""
        return self.status in ("not_institutional", "limit")


_STATUSES = frozenset(
    {
        "sent", "not_institutional", "invalid", "rate_limited", "limit",
        "error",
    }
)


def request_academic_key(
    email: str,
    name: str,
    institution: str,
    *,
    app_version: str = "",
    machine: str | None = None,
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
    machine : str, optional
        Machine ID the key is bound to. Defaults to this computer's
        (:func:`.fingerprint.machine_id`).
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
        "machine": machine or _this_machine(),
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


def _this_machine() -> str:
    from .fingerprint import machine_id

    return machine_id()


def _service_down_message() -> str:
    return (
        "The licence service could not be reached. Check your connection "
        "and try again, or request a key from the author."
    )


#: Subject line of a manual licence request.
MANUAL_SUBJECT = "pyCSAMT Desktop licence request"

#: Uses offered by the request-from-the-author form.
USES = (
    "Research",
    "Teaching",
    "Student project",
    "Consulting or commercial work",
    "Other",
)


def manual_request_body(
    name: str = "",
    institution: str = "",
    app_version: str = "",
    machine: str | None = None,
    purpose: str = "",
) -> str:
    """Plain-text body of a manual licence request.

    Parameters
    ----------
    name, institution, app_version : str, optional
        Requester details, written as typed.
    machine : str, optional
        Request code (Machine ID) for an offline computer. Included
        only when given; by default the request carries no computer
        identifier and the key is bound at online activation.
    purpose : str, optional
        Intended use, e.g. one of :data:`USES`.

    Returns
    -------
    str
        Message the author needs to issue a key for this computer.

    Examples
    --------
    >>> body = manual_request_body("Ada", "Lab", "2.7.0")
    >>> "Request code" in body
    False
    >>> body = manual_request_body("Ada", "Lab", "2.7.0",
    ...                            machine="0000-1111-2222-3333")
    >>> "Request code: 0000-1111-2222-3333" in body
    True
    """
    return (
        "Hello,\n\n"
        "I would like a licence key for pyCSAMT Desktop.\n\n"
        f"Name: {name}\n"
        f"Institution / organisation: {institution}\n"
        f"Intended use: {purpose}\n"
        f"pyCSAMT version: {app_version}\n"
        + (
            "This computer is not connected to the internet.\n"
            f"Request code: {machine}\n"
            if machine else ""
        )
        + "\nThank you.\n"
    )


def manual_request_mailto(
    name: str = "",
    institution: str = "",
    app_version: str = "",
    machine: str | None = None,
    purpose: str = "",
) -> str:
    """``mailto:`` link for a manual licence request.

    Parameters
    ----------
    name, institution, app_version, machine, purpose : str, optional
        Passed to :func:`manual_request_body`.

    Returns
    -------
    str
        Link addressed to :func:`license_contact`.
    """
    body = manual_request_body(
        name, institution, app_version, machine, purpose
    )
    query = urllib.parse.urlencode(
        {"subject": MANUAL_SUBJECT, "body": body},
        quote_via=urllib.parse.quote,
    )
    return "mailto:" + license_contact() + "?" + query


@dataclass(frozen=True)
class ActivationResult:
    """Outcome of :func:`activate_online`.

    Attributes
    ----------
    status : str
        ``"activated"`` (``key`` holds the bound key), ``"taken"`` (the
        key is already active on the allowed number of computers),
        ``"invalid"``, ``"rate_limited"`` or ``"error"`` (network or
        service failure).
    message : str
        Text to show the user.
    key : str
        Licence bound to this computer; empty unless activated.
    """

    status: str
    message: str
    key: str = ""

    @property
    def ok(self) -> bool:
        return self.status == "activated" and bool(self.key)


_ACTIVATION_STATUSES = frozenset(
    {"activated", "taken", "invalid", "rate_limited", "error"}
)


def activate_online(
    license_key: str,
    *,
    machine: str | None = None,
    app_version: str = "",
    url: str = SERVICE_URL,
    timeout: float = 15.0,
) -> ActivationResult:
    """Exchange an unbound key for the same licence bound to *machine*.

    Parameters
    ----------
    license_key : str
        Activation key issued without a computer (by hand).
    machine : str, optional
        Machine ID to bind to; defaults to this computer's. It is sent
        to the service only, never displayed.
    app_version : str, optional
        Running pyCSAMT version, for the service log.
    url : str, optional
        Service endpoint; tests point it elsewhere.
    timeout : float, default 15.0
        Seconds to wait for the service.

    Returns
    -------
    ActivationResult
        Never raises for network or service errors.

    Notes
    -----
    Activating the same key again on the same computer returns the same
    bound key, so reinstalling is harmless. The service binds one key to
    at most two computers a year (the first one and a replacement).
    """
    body = json.dumps({
        "action": "activate",
        "key": (license_key or "").strip(),
        "machine": machine or _this_machine(),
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
        return ActivationResult("error", _offline_message())
    status = str(payload.get("status", "error"))
    if status not in _ACTIVATION_STATUSES:
        status = "error"
    message = str(payload.get("message") or "") or _offline_message()
    return ActivationResult(status, message, str(payload.get("key") or ""))


def _offline_message() -> str:
    return (
        "Activating this key needs an internet connection once. Connect "
        "and click Activate again; afterwards pyCSAMT works offline. "
        "For a computer that is never online, ask the author for an "
        "offline key."
    )

