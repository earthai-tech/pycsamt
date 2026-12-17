# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""Tests for :mod:`pycsamt.ts.robust` (synthetic records)."""

from __future__ import annotations

import numpy as np
import pytest

from pycsamt.ts import (
    DecimationLevel,
    SensorResponse,
    TSData,
    default_levels,
    harmonic_mask,
    robust_regression,
    robust_ts_to_z,
)

FS = 1000.0
N = 2 ** 17


def _cplx(rng, shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


# ------------------------------------------------------ harmonic_mask
def test_harmonic_mask_values_and_shape():
    f = np.array([[0.5, 47.4], [150.0, 252.6]])
    m = harmonic_mask(f, base=50.0, tol=2.5)
    assert m.shape == f.shape
    assert m.tolist() == [[False, False], [True, False]]
    assert harmonic_mask([60.0, 119.0], base=60.0, tol=1.0).all()


@pytest.mark.parametrize("kw", [{"base": 0.0}, {"tol": -1.0},
                                {"tol": 25.0}])
def test_harmonic_mask_errors(kw):
    with pytest.raises(ValueError):
        harmonic_mask([50.0], **kw)


# ------------------------------------------------------------- levels
def test_default_levels_cover_range():
    lv = default_levels(4000.0, f_low=0.1)
    assert lv[0].fmax == pytest.approx(1000.0)
    for a, b in zip(lv[:-1], lv[1:]):
        assert a.fmin == pytest.approx(b.fmax)
        assert b.factor == 16 * a.factor
    assert lv[-1].fmin <= 0.1


@pytest.mark.parametrize("args", [(0.0, 1.0), (100.0, 0.0),
                                  (100.0, 30.0)])
def test_default_levels_errors(args):
    with pytest.raises(ValueError):
        default_levels(args[0], f_low=args[1])
    with pytest.raises(ValueError):
        default_levels(100.0, f_low=1.0, factor=1)


def test_decimation_level_validation():
    with pytest.raises(ValueError):
        DecimationLevel(0, 1024, 0.0, 1.0)
    with pytest.raises(ValueError):
        DecimationLevel(1, 1024, 2.0, 1.0)


# --------------------------------------------------------- regression
def test_regression_resists_outliers_and_bursts():
    rng = np.random.default_rng(3)
    x = _cplx(rng, (600, 2))
    z = np.array([2.0 - 1.0j, 0.5 + 3.0j])
    y = x @ z + 0.05 * _cplx(rng, 600)
    y[:60] += 30.0 * _cplx(rng, 60)            # output noise
    x[60:70] *= 40.0                            # input bursts
    y[60:70] = 0.0
    fit = robust_regression(y, x)
    np.testing.assert_allclose(fit.z, z, atol=0.02)
    ls = np.linalg.lstsq(x, y, rcond=None)[0]
    assert np.abs(ls - z).max() > 0.2           # plain LS is biased
    assert fit.n_used < 600 and fit.n_total == 600
    assert 0.9 < fit.coherence <= 1.0
    assert set(np.unique(fit.weights)) <= {0.0, 1.0}


def test_regression_error_is_calibrated():
    rng = np.random.default_rng(7)
    z0 = np.array([1.0 + 1.0j, -1.0])
    est, err = [], []
    for _ in range(200):
        x = _cplx(rng, (300, 2))
        y = x @ z0 + 0.5 * _cplx(rng, 300)
        fit = robust_regression(y, x, dof_inflate=1.0)
        est.append(fit.z[0])
        err.append(np.real(fit.cov[0, 0]))
    spread = np.mean(np.abs(np.array(est) - z0[0]) ** 2)
    # the hard-rejection passes trim Gaussian tails, so allow 30 %
    assert spread == pytest.approx(np.mean(err), rel=0.3)


def test_regression_degenerate_and_errors():
    fit = robust_regression(np.ones(3), np.ones((3, 2)))
    assert np.isnan(fit.z).all() and fit.n_used == 0
    sing = robust_regression(np.ones(50), np.ones((50, 2)))
    assert np.isnan(sing.z).all()
    with pytest.raises(ValueError):
        robust_regression(np.ones(5), np.ones((4, 2)))
    with pytest.raises(ValueError):
        robust_regression(np.ones(20), np.ones((20, 2)), huber_k=0)
    with pytest.raises(ValueError):
        robust_regression(np.ones(20), np.ones((20, 2)),
                          dof_inflate=0.5)


def test_regression_ignores_nan_rows():
    rng = np.random.default_rng(0)
    x = _cplx(rng, (200, 2))
    y = x @ np.array([1.0, 2.0])
    y[:5] = np.nan
    fit = robust_regression(y, x)
    np.testing.assert_allclose(fit.z, [1.0, 2.0], atol=1e-8)
    assert fit.weights[:5].sum() == 0


# ------------------------------------------------------- full record
def _record(rng, *, delay=0, mains_amp=0.0, gain=1.0, dipole=1000.0,
            hz=False):
    hx, hy = rng.normal(size=(2, N))
    t = np.arange(N) / FS
    ex = 2.0 * np.roll(hy, delay)
    ey = -3.0 * np.roll(hx, delay)
    ex = ex + mains_amp * np.sin(2 * np.pi * 50.0 * t)
    data = {"HX": gain * hx, "HY": gain * hy,
            "EX": ex * dipole / 1000.0, "EY": ey * dipole / 1000.0}
    if hz:
        data["HZ"] = 0.3 * hx - 0.1 * hy
    return TSData(data, dt=1 / FS,
                  dipole={"EX": dipole, "EY": dipole})


def test_robust_ts_to_z_recovers_impedance_and_phase():
    rng = np.random.default_rng(11)
    # a dense grid keeps the delay phase nearly constant per band
    delay = 1
    ts = _record(rng, delay=delay)
    f = np.geomspace(200.0, 8.0, 15)
    res = robust_ts_to_z(ts, f, mains=None)
    assert res.tf.shape == (15, 2, 2)
    # a delay tau gives Z = |Z| exp(-i 2 pi f tau) (e^{+i w t})
    ph = np.exp(-2j * np.pi * f * delay / FS)
    np.testing.assert_allclose(res.tf[:, 0, 1], 2.0 * ph, atol=0.08)
    np.testing.assert_allclose(res.tf[:, 1, 0], -3.0 * ph,
                               atol=0.12)
    assert np.all(np.abs(res.tf[:, 0, 0]) < 0.05)
    assert np.all(res.coherence > 0.99)
    assert np.all(res.n_total > 0)
    z = res.to_Z(name="S1")
    assert z.z.shape == (15, 2, 2)
    np.testing.assert_allclose(z.z_err, res.tf_err)


def test_mains_bins_are_excluded():
    rng = np.random.default_rng(5)
    ts = _record(rng, mains_amp=500.0)
    f = np.array([50.0, 100.0])
    kept = robust_ts_to_z(ts, f, mains=50.0, mains_tol=3.0)
    np.testing.assert_allclose(np.abs(kept.tf[:, 0, 1]), 2.0,
                               atol=0.05)
    raw = robust_ts_to_z(ts, f, mains=None)
    assert kept.n_total[0] < raw.n_total[0]


def test_sensor_response_and_dipole_units():
    rng = np.random.default_rng(2)
    ts = _record(rng, gain=4.0, dipole=50.0)
    s = SensorResponse([0.1, 1000.0], [4.0, 4.0], [0.0, 0.0])
    res = robust_ts_to_z(ts, [30.0], mains=None,
                         sensors={"HX": s, "HY": s})
    np.testing.assert_allclose(res.tf[0, 0, 1], 2.0, atol=0.05)


def test_tipper_row():
    rng = np.random.default_rng(4)
    ts = _record(rng, hz=True)
    res = robust_ts_to_z(ts, [30.0], mains=None,
                         outputs=("EX", "EY", "HZ"))
    np.testing.assert_allclose(res.tf[0, 2], [0.3, -0.1], atol=0.01)
    assert res.to_Z().z.shape == (1, 2, 2)


def test_default_grid_and_short_record():
    rng = np.random.default_rng(8)
    ts = _record(rng)
    res = robust_ts_to_z(ts, mains=None)
    assert np.all(np.diff(res.freq) < 0)
    assert np.isfinite(res.tf[:, 0, 1]).mean() > 0.8
    short = TSData({c: ts.get(c)[:3000] for c in ts.channels()},
                   dt=ts.dt, dipole=ts.dipole)
    out = robust_ts_to_z(short, [100.0, 0.05], mains=None)
    assert np.isnan(out.tf[1]).all()


def test_robust_ts_to_z_errors():
    rng = np.random.default_rng(9)
    ts = _record(rng)
    with pytest.raises(ValueError):
        robust_ts_to_z(TSData(ts.data, dipole=ts.dipole), [10.0])
    with pytest.raises(ValueError):
        robust_ts_to_z(ts, [10.0], outputs=("EZ",))
    bad = TSData({**ts.data, "EX": np.r_[np.nan, ts.get("EX")[1:]]},
                 dt=ts.dt, dipole=ts.dipole)
    with pytest.raises(ValueError):
        robust_ts_to_z(bad, [10.0])
    with pytest.raises(ValueError):
        robust_ts_to_z(TSData(ts.data, dt=ts.dt), [10.0])
    with pytest.raises(ValueError):
        robust_ts_to_z(ts, [10.0], overlap=0.95)
    with pytest.raises(ValueError):
        robust_ts_to_z(ts, [-1.0])
    res = robust_ts_to_z(ts, [10.0], mains=None, outputs=("EY",))
    with pytest.raises(ValueError):
        res.to_Z()
