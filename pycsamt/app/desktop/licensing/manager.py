# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""
OfflineLicenseManager -- the real ``LicenseManager`` implementation.

Combines a locally persisted, Ed25519-signed license key (``signing.py``)
with ``TrialTracker``'s local 30-day trial bookkeeping. Every check is
offline. The single exception is activating an *unbound* key (one issued
by hand, without a computer in it): :meth:`OfflineLicenseManager.activate`
sends it once to the licence service, which returns the same licence
bound to this computer (:func:`.academic.activate_online`). Only the
bound key is stored, and only bound keys count as a licence, so a key
cannot be shared between computers. This is the concrete
class :class:`~pycsamt.app.desktop.licensing.interfaces.LicenseManager`
callers (splash screen, About dialog, Settings ▸ License tab) should be
handed once Phase 11 lands -- see :func:`get_default_manager`.
"""

from __future__ import annotations

from typing import Optional

from .academic import activate_online
from .fingerprint import machine_id
from .interfaces import LicenseStatus, TrialState
from .signing import LicenseError, verify_and_parse
from .trial import TrialTracker

_KEY_LICENSE = "license/key"


class OfflineLicenseManager:
    """Offline, signed-license-file ``LicenseManager`` implementation."""

    def __init__(self, settings=None) -> None:
        if settings is None:
            from PySide6.QtCore import QSettings

            from .. import branding

            settings = QSettings(branding.ORG_NAME, branding.APP_NAME)
        self._settings = settings
        self._trial = TrialTracker(settings)
        #: Why the last key was refused (shown by the licence page).
        self.last_error = ""

    # ── LicenseManager protocol ─────────────────────────────────────

    def status(self) -> LicenseStatus:
        raw_key = self._settings.value(_KEY_LICENSE, "", type=str) or ""
        if raw_key:
            lic = self._verify(raw_key)
            if lic is None:
                return LicenseStatus.INVALID
            return (
                LicenseStatus.INVALID if lic.is_expired else LicenseStatus.LICENSED
            )
        trial = self._trial.state()
        return (
            LicenseStatus.TRIAL_EXPIRED
            if trial.is_expired
            else LicenseStatus.TRIAL_ACTIVE
        )

    def trial_state(self) -> Optional[TrialState]:
        raw_key = self._settings.value(_KEY_LICENSE, "", type=str) or ""
        if raw_key and self._verify(raw_key) is not None:
            return None  # a real license is active; no trial to report
        return self._trial.state()

    def activate(self, license_key: str) -> LicenseStatus:
        """Verify *license_key* and store it for this computer.

        A key bound to this computer is stored as is. An unbound key is
        exchanged once with the licence service for the same licence
        bound to this computer (this needs an internet connection); the
        bound key is stored. :attr:`last_error` says why a key was
        refused.
        """
        key = (license_key or "").strip()
        lic = self._verify(key, require_bound=False)
        if lic is None:
            return LicenseStatus.INVALID
        if lic.is_expired:
            self.last_error = "This licence key has expired."
            return LicenseStatus.INVALID
        if lic.machine is None:
            result = activate_online(key, machine=self.machine_id())
            if not result.ok:
                self.last_error = result.message
                return LicenseStatus.INVALID
            key = result.key
            if self._verify(key) is None:
                self.last_error = (
                    "The licence service returned an unusable key. Try "
                    "again later."
                )
                return LicenseStatus.INVALID
        self._settings.setValue(_KEY_LICENSE, key)
        sync = getattr(self._settings, "sync", None)
        if callable(sync):
            sync()
        return LicenseStatus.LICENSED

    # ── internals ────────────────────────────────────────────────────

    def machine_id(self) -> str:
        """Machine ID that keys must be bound to on this computer."""
        return machine_id()

    def _verify(self, license_key: str, *, require_bound: bool = True):
        """Verified licence for *this* computer, or ``None``.

        A key bound to another computer's Machine ID is refused, which is
        what keeps a key to one computer. Unbound keys are accepted only
        with ``require_bound=False`` (before online activation).
        """
        self.last_error = ""
        try:
            lic = verify_and_parse(license_key)
        except LicenseError:
            self.last_error = (
                "This licence key is not valid. Copy the whole key again."
            )
            return None
        if lic.machine and lic.machine != self.machine_id():
            self.last_error = (
                "This key was issued for another computer. Request a "
                "key from this computer."
            )
            return None
        if lic.machine is None and require_bound:
            self.last_error = (
                "This licence key has not been activated on this "
                "computer. Enter it again and click Activate."
            )
            return None
        return lic


_default_manager: Optional[OfflineLicenseManager] = None


def get_default_manager() -> OfflineLicenseManager:
    """The one ``OfflineLicenseManager`` the running app should share.

    All callers (About dialog, Preferences ▸ License tab, the future
    startup gate) should go through this rather than constructing their
    own, so activating a key in one place is immediately reflected
    everywhere else without re-reading ``QSettings`` from scratch.
    """
    global _default_manager
    if _default_manager is None:
        _default_manager = OfflineLicenseManager()
    return _default_manager
