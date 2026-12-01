# Author: LKouadio
# License: LGPL-3.0
"""
Update checks for pyCSAMT Desktop (no Qt; see ``widgets/update_notifier``).

The app asks GitHub for the latest release at most once a day, compares
its tag with the running version and, when a newer release has an
installer for this platform, offers it. Nothing is downloaded or
installed without the user's consent:

1. :func:`check_for_update` returns an :class:`UpdateInfo` (or ``None``).
2. :func:`download_update` fetches the installer to a cache folder and
   verifies its SHA-256 against the release's ``SHA256SUMS.txt`` when the
   release publishes one.
3. :func:`install_command` builds the command that runs the installer and
   relaunches the app; the notifier starts it after the app has closed.

Only frozen (installer) builds replace themselves. Source and pip
installs are told to run ``pip install -U pycsamt``.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shlex
import sys
import tempfile
import urllib.request
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

RELEASES_API = (
    "https://api.github.com/repos/earthai-tech/pycsamt/releases/latest"
)
CHECKSUM_ASSET = "SHA256SUMS.txt"
CHECK_INTERVAL_HOURS = 24

#: Installer asset name per platform (stable names on every release).
PLATFORM_ASSETS = {
    "win32": "pycsamt-desktop-setup.exe",
    "linux": "pycsamt-desktop-linux-x86_64.sh",
}


def _version_key(text: str) -> tuple:
    """Sortable key for ``"v2.7.1"``, ``"2.7.0rc1"``, ``"2.8.0"``."""
    m = re.match(r"^v?(\d+)\.(\d+)(?:\.(\d+))?(.*)$", (text or "").strip())
    if not m:
        return (-1,)
    major, minor, patch = (int(m.group(i) or 0) for i in (1, 2, 3))
    rest = m.group(4)
    # A pre-release sorts below its final release.
    final = 1 if not rest or rest.startswith("+") else 0
    return (major, minor, patch, final, rest)


def is_newer(remote: str, local: str) -> bool:
    """True when release *remote* is newer than the running *local*.

    Examples
    --------
    >>> is_newer("v2.7.1", "2.7.0")
    True
    >>> is_newer("v2.7.0", "2.7.0")
    False
    >>> is_newer("v2.8.0rc1", "2.8.0")
    False
    """
    return _version_key(remote) > _version_key(local)


@dataclass(frozen=True)
class UpdateInfo:
    """A newer release that can be offered to the user.

    Attributes
    ----------
    version : str
        Release version without the leading ``v``.
    notes : str
        Release notes (Markdown).
    page_url : str
        Release page.
    asset_name, asset_url : str
        Installer for this platform; empty when the release has none, in
        which case only the release page is offered.
    size : int
        Installer size in bytes (0 if unknown).
    sha256 : str
        Expected checksum, or ``""`` when the release publishes none.
    """

    version: str
    notes: str
    page_url: str
    asset_name: str = ""
    asset_url: str = ""
    size: int = 0
    sha256: str = ""

    @property
    def installable(self) -> bool:
        return bool(self.asset_url) and can_self_update()


def can_self_update() -> bool:
    """True for installer builds (PyInstaller-frozen) on Windows/Linux."""
    return bool(getattr(sys, "frozen", False)) and (
        sys.platform in PLATFORM_ASSETS
    )


def _fetch(url: str, opener, timeout: float) -> bytes:
    req = urllib.request.Request(
        url, headers={"Accept": "application/vnd.github+json"}
    )
    with opener(req, timeout=timeout) as resp:
        return resp.read()


def check_for_update(
    current_version: str,
    *,
    platform: str | None = None,
    opener: Callable = urllib.request.urlopen,
    timeout: float = 10.0,
) -> UpdateInfo | None:
    """Return the newer release, or ``None`` when up to date.

    Raises
    ------
    OSError, ValueError
        On network or parsing failures; callers treat them as "no
        update information" and try again later.
    """
    release = json.loads(_fetch(RELEASES_API, opener, timeout))
    if release.get("draft") or release.get("prerelease"):
        return None
    tag = str(release.get("tag_name", ""))
    if not is_newer(tag, current_version):
        return None
    platform = platform or sys.platform
    wanted = PLATFORM_ASSETS.get(platform, "")
    assets = {a.get("name"): a for a in release.get("assets", [])}
    asset = assets.get(wanted) if wanted else None
    sha = ""
    if asset is not None and CHECKSUM_ASSET in assets:
        sums = _fetch(assets[CHECKSUM_ASSET]["browser_download_url"],
                      opener, timeout).decode("utf-8", "replace")
        sha = parse_checksums(sums).get(wanted, "")
    return UpdateInfo(
        version=tag.lstrip("v"),
        notes=str(release.get("body") or ""),
        page_url=str(release.get("html_url") or ""),
        asset_name=wanted if asset else "",
        asset_url=str(asset.get("browser_download_url", "")) if asset else "",
        size=int(asset.get("size", 0)) if asset else 0,
        sha256=sha,
    )


def parse_checksums(text: str) -> dict[str, str]:
    """Parse ``sha256sum`` output: ``<hex>  <name>`` per line.

    Examples
    --------
    >>> parse_checksums("ab12  setup.exe\\n")
    {'setup.exe': 'ab12'}
    """
    out = {}
    for line in text.splitlines():
        parts = line.strip().split()
        if len(parts) >= 2:
            out[parts[-1].lstrip("*")] = parts[0].lower()
    return out


class ChecksumError(RuntimeError):
    """The downloaded installer does not match the published checksum."""


def download_update(
    info: UpdateInfo,
    dest_dir: Path | None = None,
    *,
    progress: Callable[[int, int], None] | None = None,
    cancelled: Callable[[], bool] | None = None,
    opener: Callable = urllib.request.urlopen,
    chunk: int = 1 << 16,
) -> Path:
    """Download the installer of *info* and verify it.

    Parameters
    ----------
    info : UpdateInfo
    dest_dir : Path, optional
        Defaults to ``<temp>/pycsamt-updates``.
    progress : callable, optional
        ``progress(done_bytes, total_bytes)``.
    cancelled : callable, optional
        Polled between chunks; returning ``True`` aborts (the partial file
        is removed and :class:`InterruptedError` raised).

    Returns
    -------
    Path
        The verified installer.

    Raises
    ------
    ChecksumError
        When the SHA-256 differs from the published one.
    """
    if not info.asset_url:
        raise ValueError("this release has no installer for this platform")
    dest_dir = Path(
        dest_dir or Path(tempfile.gettempdir()) / "pycsamt-updates"
    )
    dest_dir.mkdir(parents=True, exist_ok=True)
    target = dest_dir / f"{info.version}-{info.asset_name}"
    partial = target.with_suffix(target.suffix + ".part")
    digest = hashlib.sha256()
    done = 0
    req = urllib.request.Request(info.asset_url)
    try:
        with opener(req, timeout=60) as resp, open(partial, "wb") as fh:
            total = int(resp.headers.get("Content-Length") or info.size or 0)
            while True:
                if cancelled is not None and cancelled():
                    raise InterruptedError("download cancelled")
                block = resp.read(chunk)
                if not block:
                    break
                fh.write(block)
                digest.update(block)
                done += len(block)
                if progress is not None:
                    progress(done, total)
    except BaseException:
        partial.unlink(missing_ok=True)
        raise
    if info.sha256 and digest.hexdigest() != info.sha256.lower():
        partial.unlink(missing_ok=True)
        raise ChecksumError(
            "The downloaded installer does not match the published "
            "checksum; it was deleted."
        )
    os.replace(partial, target)
    if sys.platform != "win32":
        target.chmod(0o755)
    return target


def install_command(installer: Path, *, relaunch: bool = True) -> list[str]:
    """Command that installs *installer* over the running app.

    The command runs in a detached shell after the app has exited: on
    Windows the Inno Setup installer runs with ``/SILENT`` (a progress
    window, no questions) and closes any leftover instance; on Linux the
    self-extracting installer is pointed at the current install folder.
    With *relaunch*, the new version starts once the installer finishes.
    """
    exe = Path(sys.executable)
    if sys.platform == "win32":
        args = (f'"{installer}" /SILENT /SUPPRESSMSGBOXES /NORESTART '
                "/CLOSEAPPLICATIONS")
        tail = f' && start "" "{exe}"' if relaunch else ""
        # Wait two seconds so this process has fully exited first.
        return ["cmd", "/c",
                f"timeout /t 2 /nobreak >nul && {args}{tail}"]
    prefix = exe.parent
    script = (f"sleep 2; bash {shlex.quote(str(installer))} --prefix "
              f"{shlex.quote(str(prefix))}")
    if relaunch:
        script += f" && {shlex.quote(str(exe))} &"
    return ["/bin/sh", "-c", script]
