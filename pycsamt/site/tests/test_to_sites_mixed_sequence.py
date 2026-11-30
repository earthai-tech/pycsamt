"""Regression: to_sites must keep paths mixed with EDI-like objects.

A list such as ``[path, Site(...)]`` used to reach the object-only
coercion branch, which cannot read paths and dropped them silently.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from pycsamt.site.base import Site, to_sites

EDI_DIR = (
    Path(__file__).resolve().parents[3]
    / "data"
    / "MT"
    / "broken-hill"
    / "edis"
)
P1 = EDI_DIR / "BH_1_imp.edi"
P2 = EDI_DIR / "BH_2_imp_rev.edi"

pytestmark = pytest.mark.skipif(
    not (P1.is_file() and P2.is_file()),
    reason="Broken Hill sample EDIs not available",
)


def test_path_and_site_are_both_kept():
    sites = to_sites([str(P1), Site(str(P2))])
    assert sorted(s.name for s in sites) == ["BH_1_imp", "BH_2_imp_rev"]


def test_pathlib_path_and_site_are_both_kept():
    sites = to_sites([P1, Site(str(P2))])
    assert len(sites) == 2


def test_mixed_sequence_still_deduplicates():
    sites = to_sites([str(P1), Site(str(P1))])
    assert [s.name for s in sites] == ["BH_1_imp"]
