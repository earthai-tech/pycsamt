"""Tests for pycsamt.transformers.mtpy_interop (MTpy v2 bridge).

The unit tests use stand-in classes whose ``__module__`` is set to
an ``mtpy`` module, so they run without MTpy installed. The
integration tests at the bottom need the real ``mtpy-v2`` package
and are skipped otherwise.
"""

from __future__ import annotations

import numpy as np
import pytest

from pycsamt.site.base import Site, Sites, to_sites
from pycsamt.transformers import (
    from_mtpy,
    is_mtpy_collection,
    is_mtpy_object,
    to_mtpy,
)
from pycsamt.transformers.mtpy_interop import _OHM_TO_FIELD

FREQ = np.array([100.0, 10.0, 1.0])


def _fake_class(name, module, attrs=None):
    ns = {"__module__": module}
    ns.update(attrs or {})
    return type(name, (), ns)


FakeZ = _fake_class("Z", "mtpy.core.transfer_function.z")
FakeTipper = _fake_class(
    "Tipper", "mtpy.core.transfer_function.tipper"
)
FakeMT = _fake_class("MT", "mtpy.core.mt")
FakeMTData = _fake_class("MTData", "mtpy.core.mt_data")


def _impedance(n=3, scale=1.0):
    z = np.zeros((n, 2, 2), dtype=complex)
    z[:, 0, 1] = scale * (1.0 + 1.0j)
    z[:, 1, 0] = -scale * (1.0 + 1.0j)
    return z


def make_mt(
    station="S01",
    *,
    z=None,
    z_error=None,
    units="mt",
    tipper=None,
    tipper_error=None,
    rotation=0.0,
    lat=-32.1,
    lon=20.4,
    elev=100.0,
    survey="L1",
):
    mt = FakeMT()
    mt.station = station
    mt.survey = survey
    mt.latitude = lat
    mt.longitude = lon
    mt.elevation = elev
    mt.frequency = FREQ.copy()
    zobj = FakeZ()
    zobj.z = _impedance() if z is None else z
    zobj.z_error = (
        np.full((3, 2, 2), 0.1) if z_error is None else z_error
    )
    zobj.units = units
    zobj.rotation_angle = rotation
    mt.Z = zobj
    mt.has_impedance = lambda: True
    if tipper is None:
        mt.Tipper = None
        mt.has_tipper = lambda: False
    else:
        tobj = FakeTipper()
        tobj.tipper = tipper
        tobj.tipper_error = tipper_error
        mt.Tipper = tobj
        mt.has_tipper = lambda: True
    return mt


def make_mtdata(*stations):
    md = FakeMTData()
    md._st = {f"surveys/L1/stations/{s.station}": s for s in stations}
    md.station_paths = list(md._st)
    md.get_station = lambda path, as_mt=False: md._st[path]
    return md


# ---------------------------------------------------------------
# detection
# ---------------------------------------------------------------
def test_is_mtpy_object_by_module():
    assert is_mtpy_object(make_mt())
    assert is_mtpy_object(make_mtdata(make_mt()))
    assert not is_mtpy_object(np.zeros(3))
    assert not is_mtpy_object("kap103.edi")


def test_is_mtpy_object_recognises_subclass():
    Sub = type("MySub", (FakeMT,), {"__module__": "user.code"})
    assert is_mtpy_object(Sub())


def test_is_mtpy_collection():
    assert is_mtpy_collection(make_mtdata(make_mt()))
    assert not is_mtpy_collection(make_mt())
    assert not is_mtpy_collection({"a": 1})


# ---------------------------------------------------------------
# MTpy -> pyCSAMT
# ---------------------------------------------------------------
def test_from_mtpy_single_station_values():
    site = from_mtpy(make_mt())
    assert isinstance(site, Site)
    assert site.backend == "xml"
    assert site.name == "S01"
    assert site.coords == pytest.approx((-32.1, 20.4, 100.0))
    np.testing.assert_allclose(site.freq, FREQ)
    np.testing.assert_allclose(site.z, _impedance())
    # rho_a = 0.2 / f * |Z|^2 with |Z|^2 = 2
    np.testing.assert_allclose(
        np.asarray(site.rho)[:, 0, 1], 0.2 / FREQ * 2.0
    )
    np.testing.assert_allclose(np.asarray(site.phase)[:, 0, 1], 45.0)
    assert site.site_meta.survey == "L1"


def test_from_mtpy_converts_ohm_units():
    z_si = _impedance(scale=1.0 / _OHM_TO_FIELD)
    site = from_mtpy(make_mt(z=z_si, units="ohm"))
    np.testing.assert_allclose(site.z, _impedance(), rtol=1e-12)


def test_from_mtpy_zero_errors_become_nan():
    err = np.full((3, 2, 2), 0.1)
    err[0, 0, 0] = 0.0
    site = from_mtpy(make_mt(z_error=err))
    zerr = np.asarray(site.z_err)
    assert np.isnan(zerr[0, 0, 0])
    assert zerr[1, 0, 1] == pytest.approx(0.1)


def test_from_mtpy_all_zero_errors_dropped():
    site = from_mtpy(make_mt(z_error=np.zeros((3, 2, 2))))
    assert site.tf.z_err is None


def test_from_mtpy_tipper_and_rotation():
    tip = np.full((3, 1, 2), 0.1 + 0.05j)
    site = from_mtpy(
        make_mt(
            tipper=tip,
            tipper_error=np.full((3, 1, 2), 0.01),
            rotation=30.0,
        )
    )
    np.testing.assert_allclose(
        np.asarray(site.tipper).reshape(-1, 2), tip.reshape(-1, 2)
    )
    assert site.tf.azimuth == pytest.approx(30.0)
    assert site.tf.attrs["mtpy_rotation_angle"] == [30.0] * 3


def test_from_mtpy_collection_keeps_order():
    md = make_mtdata(make_mt("B"), make_mt("A"))
    sites = from_mtpy(md)
    assert isinstance(sites, Sites)
    assert [s.name for s in sites] == ["B", "A"]


def test_from_mtpy_sequence_and_errors():
    sites = from_mtpy([make_mt("A"), make_mt("B")])
    assert [s.name for s in sites] == ["A", "B"]
    with pytest.raises(TypeError):
        from_mtpy([make_mt(), 3])
    with pytest.raises(TypeError):
        from_mtpy([])
    with pytest.raises(TypeError):
        from_mtpy(42)


def test_from_mtpy_unnamed_station_uses_file_stem():
    # Regression: MTpy leaves station None for DATAID=None EDIs.
    mt = make_mt(station=None)
    mt.fn = "data/BH_11_imp.edi"
    assert from_mtpy(mt).name == "BH_11_imp"


def test_from_mtpy_unnamed_stations_stay_distinct():
    a, b = make_mt(station=None), make_mt(station="None")
    sites = from_mtpy([a, b])
    assert [s.name for s in sites] == ["MT001", "MT002"]
    md = make_mtdata(make_mt("A"))
    md._st["surveys/L1/stations/x"] = make_mt(station=None)
    md.station_paths = list(md._st)
    assert [s.name for s in from_mtpy(md)] == ["A", "MT002"]


def test_from_mtpy_all_zero_frequency_is_missing():
    # Regression: MTpy reads a missing EDI frequency as 0+0j.
    z = _impedance()
    z[1] = 0.0
    mt = make_mt(z=z)
    site = from_mtpy(mt)
    assert np.all(np.isnan(np.asarray(site.z)[1]))
    np.testing.assert_allclose(np.asarray(site.z)[0], z[0])
    assert np.all(mt.Z.z[1] == 0.0)  # input left unchanged


def test_from_mtpy_rejects_bad_shapes():
    mt = make_mt()
    mt.frequency = FREQ[:2]
    with pytest.raises(ValueError, match="frequencies"):
        from_mtpy(mt)
    mt = make_mt()
    mt.has_impedance = lambda: False
    with pytest.raises(ValueError, match="neither"):
        from_mtpy(mt)


def test_site_and_sites_classmethods():
    assert Site.from_mtpy(make_mt()).name == "S01"
    with pytest.raises(TypeError):
        Site.from_mtpy(make_mtdata(make_mt()))
    sites = Sites.from_mtpy(make_mt())
    assert isinstance(sites, Sites) and len(sites) == 1


def test_to_sites_accepts_mtpy_objects():
    sites = to_sites(make_mtdata(make_mt("A"), make_mt("B")))
    assert [s.name for s in sites] == ["A", "B"]
    mixed = to_sites([make_mt("A"), from_mtpy(make_mt("C"))])
    assert sorted(s.name for s in mixed) == ["A", "C"]


def test_ensure_sites_accepts_mtpy_objects():
    from pycsamt.emtools._core import ensure_sites

    sites = ensure_sites(
        make_mtdata(make_mt("A"), make_mt("B")), order_by="input"
    )
    assert [s.name for s in sites] == ["A", "B"]


def test_edi_view_of_converted_site():
    edi = from_mtpy(make_mt()).edi
    assert edi.station == "S01"


# ---------------------------------------------------------------
# integration with the real MTpy v2
# ---------------------------------------------------------------
@pytest.fixture
def real_mt():
    mtpy = pytest.importorskip("mtpy")
    from mtpy.core.transfer_function.tipper import Tipper
    from mtpy.core.transfer_function.z import Z

    mt = mtpy.MT()
    mt.station = "R01"
    mt.survey = "line1"
    mt.latitude = -32.13
    mt.longitude = 20.46
    mt.elevation = 12.0
    err = np.full((3, 2, 2), 0.05)
    err[2, 0, 0] = 0.0
    z = _impedance()
    z[1] = 0.0  # MTpy's reading of a missing frequency
    mt.Z = Z(z=z, z_error=err, frequency=FREQ)
    mt.Tipper = Tipper(
        tipper=np.full((3, 1, 2), 0.1 + 0.05j),
        tipper_error=np.full((3, 1, 2), 0.01),
        frequency=FREQ,
    )
    return mt


def test_real_mtpy_round_trip(real_mt):
    site = from_mtpy(real_mt)
    assert np.all(np.isnan(np.asarray(site.z)[1]))
    ok = [0, 2]
    np.testing.assert_allclose(
        np.asarray(site.rho)[ok], real_mt.Z.resistivity[ok]
    )
    np.testing.assert_allclose(
        np.asarray(site.phase)[ok], real_mt.Z.phase[ok]
    )
    back = to_mtpy(site)
    np.testing.assert_allclose(back.Z.z, real_mt.Z.z)
    np.testing.assert_allclose(back.Z.z_error, real_mt.Z.z_error)
    np.testing.assert_allclose(
        back.Tipper.tipper, real_mt.Tipper.tipper
    )
    assert back.station == "R01"
    assert back.survey == "line1"
    assert back.latitude == pytest.approx(-32.13)


def test_real_mtpy_mtdata_round_trip(real_mt):
    from mtpy.core import MTData

    second = real_mt.copy()
    second.station = "R02"
    md = MTData()
    md.add_station([real_mt, second])
    sites = from_mtpy(md)
    assert [s.name for s in sites] == ["R01", "R02"]
    md2 = sites.to_mtpy()
    assert md2.n_stations == 2
