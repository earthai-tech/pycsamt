# License: LGPL-3.0
"""Update checks, verified download, install command and notifier."""

from __future__ import annotations

import hashlib
import io
import json
import sys

import pytest

from pycsamt.app.desktop import updates


class _Resp(io.BytesIO):
    def __init__(self, data: bytes):
        super().__init__(data)
        self.headers = {"Content-Length": str(len(data))}

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def _release(tag="v2.7.1", assets=None, **extra):
    return {
        "tag_name": tag, "body": "## Fixes\n- faster", "draft": False,
        "prerelease": False, "html_url": "https://example.test/rel",
        "assets": assets if assets is not None else [],
        **extra,
    }


def _opener(routes):
    def opener(req, timeout=0):
        url = req.full_url if hasattr(req, "full_url") else req
        return _Resp(routes[url])
    return opener


INSTALLER = b"installer-bytes" * 100
SHA = hashlib.sha256(INSTALLER).hexdigest()


def _routes(tag="v2.7.1", with_sums=True, sha=SHA):
    assets = [{"name": "pycsamt-desktop-setup.exe", "size": len(INSTALLER),
               "browser_download_url": "https://dl.test/setup.exe"}]
    routes = {"https://dl.test/setup.exe": INSTALLER}
    if with_sums:
        assets.append({"name": "SHA256SUMS.txt",
                       "browser_download_url": "https://dl.test/sums"})
        routes["https://dl.test/sums"] = (
            f"{sha}  pycsamt-desktop-setup.exe\n".encode())
    routes[updates.RELEASES_API] = json.dumps(_release(tag, assets)).encode()
    return routes


# ----------------------------------------------------------- versions
@pytest.mark.parametrize("remote, local, newer", [
    ("v2.7.1", "2.7.0", True), ("v2.8.0", "2.7.9", True),
    ("v2.7.0", "2.7.0", False), ("v2.6.5", "2.7.0", False),
    ("v3.0", "2.9.9", True), ("v2.8.0rc1", "2.8.0", False),
    ("v2.8.0", "2.8.0rc1", True), ("garbage", "2.7.0", False),
])
def test_is_newer(remote, local, newer):
    assert updates.is_newer(remote, local) is newer


# --------------------------------------------------------------- check
def test_check_finds_installer_and_checksum():
    info = updates.check_for_update(
        "2.7.0", platform="win32", opener=_opener(_routes()))
    assert info.version == "2.7.1"
    assert info.asset_name == "pycsamt-desktop-setup.exe"
    assert info.sha256 == SHA and info.size == len(INSTALLER)
    assert "faster" in info.notes


def test_check_up_to_date_returns_none():
    assert updates.check_for_update(
        "2.7.1", platform="win32", opener=_opener(_routes())) is None


def test_check_on_unsupported_platform_offers_page_only():
    info = updates.check_for_update(
        "2.7.0", platform="darwin", opener=_opener(_routes()))
    assert info.asset_url == "" and not info.installable
    assert info.page_url == "https://example.test/rel"


def test_prerelease_is_ignored():
    routes = _routes()
    routes[updates.RELEASES_API] = json.dumps(
        _release(prerelease=True)).encode()
    assert updates.check_for_update(
        "2.7.0", platform="win32", opener=_opener(routes)) is None


# ------------------------------------------------------------ download
def _info(sha=SHA):
    return updates.UpdateInfo(
        version="2.7.1", notes="", page_url="",
        asset_name="pycsamt-desktop-setup.exe",
        asset_url="https://dl.test/setup.exe", size=len(INSTALLER),
        sha256=sha)


def test_download_verifies_checksum(tmp_path):
    seen = []
    path = updates.download_update(
        _info(), tmp_path, progress=lambda d, t: seen.append((d, t)),
        opener=_opener(_routes()), chunk=256)
    assert path.read_bytes() == INSTALLER
    assert seen[-1] == (len(INSTALLER), len(INSTALLER))


def test_download_with_wrong_checksum_is_deleted(tmp_path):
    with pytest.raises(updates.ChecksumError):
        updates.download_update(_info(sha="00" * 32), tmp_path,
                                opener=_opener(_routes()))
    assert not list(tmp_path.iterdir())


def test_download_can_be_cancelled(tmp_path):
    with pytest.raises(InterruptedError):
        updates.download_update(_info(), tmp_path, cancelled=lambda: True,
                                opener=_opener(_routes()))
    assert not list(tmp_path.iterdir())


def test_install_command_windows(monkeypatch, tmp_path):
    monkeypatch.setattr(updates.sys, "platform", "win32")
    cmd = updates.install_command(tmp_path / "setup.exe")
    assert cmd[:2] == ["cmd", "/c"]
    assert "/SILENT" in cmd[2] and "start" in cmd[2]


def test_install_command_linux(monkeypatch, tmp_path):
    monkeypatch.setattr(updates.sys, "platform", "linux")
    cmd = updates.install_command(tmp_path / "inst.sh", relaunch=False)
    assert cmd[:2] == ["/bin/sh", "-c"]
    assert "--prefix" in cmd[2]


# ------------------------------------------------------------ notifier
pytest.importorskip("PySide6", reason="PySide6 required")


class _Settings(dict):
    def value(self, key, default=None, type=None):  # noqa: A002
        return self.get(key, default)

    def setValue(self, key, value):
        self[key] = value


def _window():
    from PySide6.QtWidgets import QMainWindow

    return QMainWindow()


def test_notifier_shows_button_when_newer(qapp):
    from pycsamt.app.desktop.widgets.update_notifier import UpdateController

    win = _window()
    ctl = UpdateController(win, settings=_Settings(),
                           check_fn=lambda v: _info(), run_inline=True)
    ctl.check_now()
    assert not ctl.button.isHidden() and "2.7.1" in ctl.button.text()


def test_skipped_version_stays_hidden(qapp):
    from pycsamt.app.desktop.widgets.update_notifier import UpdateController

    settings = _Settings({"updates/skip_version": "2.7.1"})
    ctl = UpdateController(_window(), settings=settings,
                           check_fn=lambda v: _info(), run_inline=True)
    ctl.check_now()
    assert ctl.button.isHidden()


def test_recent_check_is_not_repeated(qapp, monkeypatch):
    import datetime as dt

    from pycsamt.app.desktop.widgets import update_notifier as un

    settings = _Settings({"updates/last_check":
                          dt.datetime.now(dt.timezone.utc).isoformat()})
    ctl = un.UpdateController(_window(), settings=settings,
                              check_fn=lambda v: _info(), run_inline=True)
    scheduled = []
    monkeypatch.delenv("PYCSAMT_NO_UPDATE_CHECK", raising=False)
    monkeypatch.setattr(un.QTimer, "singleShot",
                        lambda ms, *a: scheduled.append(ms))
    ctl.schedule_startup_check()
    assert scheduled == []
    settings["updates/last_check"] = ""
    ctl.schedule_startup_check()
    assert scheduled == [un._STARTUP_DELAY_MS]


def test_install_on_quit_runs_installer(qapp, tmp_path, monkeypatch):
    from pycsamt.app.desktop.widgets.update_notifier import UpdateController

    launched = []
    ctl = UpdateController(_window(), settings=_Settings(),
                           check_fn=lambda v: _info(), run_inline=True,
                           launcher=launched.append)
    ctl.check_now()
    monkeypatch.setattr(updates, "can_self_update", lambda: True)
    dlg = ctl.open_dialog(download_fn=lambda info, **k: tmp_path / "s.exe")
    dlg._on_get()                       # inline download
    assert not dlg._quit_btn.isHidden()
    dlg._quit_btn.click()               # "Install when I quit"
    assert launched == []
    ctl._install_on_quit()
    assert launched and str(tmp_path / "s.exe") in " ".join(launched[0])
