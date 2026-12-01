"""Key objects importable from second-level packages.

Each ``from pycsamt.<pkg> import <name>`` must work and return the
same object as the defining module. Cold imports run in a fresh
interpreter so a circular import cannot hide behind modules that an
earlier test already loaded.
"""

from __future__ import annotations

import importlib
import subprocess
import sys

import pytest

SHORT_TO_LONG = {
    ("site", "Site"): "pycsamt.site.base",
    ("site", "Sites"): "pycsamt.site.base",
    ("site", "to_sites"): "pycsamt.site.base",
    ("site", "to_edis"): "pycsamt.site.base",
    ("site", "Profile"): "pycsamt.site.profile",
    ("seg", "EDIFile"): "pycsamt.seg.edi",
    ("seg", "EDICollection"): "pycsamt.seg.collection",
    ("log", "get_logger"): "pycsamt.log.logger",
    ("log", "configure_logging"): "pycsamt.log.logger",
    ("gis", "to_ll"): "pycsamt.gis.utils",
    ("gis", "to_utm"): "pycsamt.gis.utils",
    ("gis", "ll_to_utm"): "pycsamt.gis.utils",
    ("gis", "utm_to_ll"): "pycsamt.gis.utils",
    ("gis", "project_point_ll2utm"): "pycsamt.gis.utils",
    ("gis", "correct_profile_projection"): (
        "pycsamt.gis.coord_correction"
    ),
    ("gis", "read_station_table"): "pycsamt.gis.stations",
    ("gis", "embed_station_coordinates"): "pycsamt.gis.stations",
    ("z", "Tipper"): "pycsamt.z.tipper",
    ("ai", "PINNInverter1D"): "pycsamt.ai.inversion.pinn1d",
    ("ai", "PINNInverter2D"): "pycsamt.ai.inversion.pinn2d",
    ("transformers", "from_mtpy"): "pycsamt.transformers.mtpy_interop",
    ("transformers", "to_mtpy"): "pycsamt.transformers.mtpy_interop",
}


@pytest.mark.parametrize(
    "pkg, name", sorted(SHORT_TO_LONG), ids=lambda v: str(v)
)
def test_short_import_is_same_object(pkg, name):
    short = getattr(importlib.import_module(f"pycsamt.{pkg}"), name)
    long = getattr(
        importlib.import_module(SHORT_TO_LONG[(pkg, name)]), name
    )
    assert short is long
    assert name in importlib.import_module(f"pycsamt.{pkg}").__all__


@pytest.mark.parametrize("sub", ["occam1d", "occam2d", "modem"])
def test_models_subpackages(sub):
    import pycsamt.models as models

    mod = getattr(models, sub)
    assert mod.__name__ == f"pycsamt.models.{sub}"


def test_lazy_packages_raise_attribute_error():
    import pycsamt.gis
    import pycsamt.log

    for pkg in (pycsamt.gis, pycsamt.log):
        with pytest.raises(AttributeError):
            pkg.no_such_name  # noqa: B018


def test_cold_imports_have_no_cycles():
    stmts = sorted(
        {f"from pycsamt.{pkg} import {name}" for pkg, name in
         SHORT_TO_LONG}
        | {"from pycsamt.models import modem, occam1d"}
    )
    code = (
        "import importlib, subprocess, sys\n"
        f"stmts = {stmts!r}\n"
        "bad = []\n"
        "for s in stmts:\n"
        "    r = subprocess.run([sys.executable, '-c', s],\n"
        "                       capture_output=True, text=True)\n"
        "    if r.returncode:\n"
        "        bad.append((s, r.stderr.strip().splitlines()[-1]))\n"
        "print(bad)\n"
    )
    out = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        timeout=900,
    )
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip() == "[]", out.stdout
