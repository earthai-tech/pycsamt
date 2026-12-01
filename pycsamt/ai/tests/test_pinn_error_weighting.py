# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""Error weighting of the physics-informed (PINN) data loss.

Before v2.7.0 every apparent-resistivity and phase residual had
the same weight. The loss now weights each residual by its
inverse variance, propagated from the impedance errors and
floored like the deterministic backends.
"""

from __future__ import annotations

import numpy as np
import pytest

from pycsamt.ai.inversion._pinn_ops import data_weights, fit_station
from pycsamt.ai.inversion._sites_bridge import (
    SiteObs1D,
    SiteObs2D,
    impedance_errors_to_rho_phase,
    obs_errors_on_grid,
)

LN10 = np.log(10.0)


# -------------------------------------------------- error propagation
def test_impedance_errors_first_order_propagation():
    z = np.array([3.0 + 4.0j, 10.0 + 0.0j])
    z_err = np.array([0.05, 0.2])  # relative 1 % and 2 %
    lr, ph = impedance_errors_to_rho_phase(z, z_err)
    np.testing.assert_allclose(lr, 2.0 / LN10 * np.array([0.01, 0.02]))
    np.testing.assert_allclose(
        ph, np.degrees(np.arcsin([0.01, 0.02])), rtol=1e-12
    )


def test_impedance_errors_unknown_become_nan():
    z = np.array([1.0 + 1.0j, 1.0 + 1.0j, 0.0 + 0.0j, 1.0 + 0.0j])
    z_err = np.array([0.0, np.nan, 0.1, -1.0])
    lr, ph = impedance_errors_to_rho_phase(z, z_err)
    assert np.isnan(lr).all() and np.isnan(ph).all()


def test_impedance_errors_large_relative_error_is_bounded():
    _, ph = impedance_errors_to_rho_phase(
        np.array([1.0 + 0.0j]), np.array([5.0])
    )
    assert ph[0] == pytest.approx(90.0)


# --------------------------------------------------------- weights
def test_uniform_weighting_returns_none():
    assert data_weights(
        np.ones(3), np.ones(3), np.ones(3, bool), weighting="uniform"
    ) == (None, None)


def test_equal_errors_give_unit_weights_and_zero_at_missing():
    valid = np.array([True, True, True, False])
    w_rho, w_ph = data_weights(
        np.full(4, 0.1), np.full(4, 5.0), valid
    )
    np.testing.assert_allclose(w_rho, [1, 1, 1, 0])
    np.testing.assert_allclose(w_ph, [1, 1, 1, 0])


def test_floors_and_inverse_variance_scaling():
    valid = np.ones(3, bool)
    floor_lr = 0.05 / LN10
    lr_err = np.array([1e-4, 2 * floor_lr, np.nan])
    w_rho, _ = data_weights(lr_err, None, valid)
    sigma = np.array([floor_lr, 2 * floor_lr, floor_lr])
    expected = sigma**-2 / np.mean(sigma**-2)
    np.testing.assert_allclose(w_rho, expected)
    assert w_rho.mean() == pytest.approx(1.0)


def test_phase_floor_applies():
    w_rho, w_ph = data_weights(
        None, np.array([0.1, 6.0]), np.ones(2, bool),
        phase_error_floor=3.0,
    )
    np.testing.assert_allclose(w_rho, [1.0, 1.0])
    sigma = np.array([3.0, 6.0])
    np.testing.assert_allclose(w_ph, sigma**-2 / np.mean(sigma**-2))


@pytest.mark.parametrize(
    "kw",
    [{"weighting": "chi2"}, {"error_floor": 0.0},
     {"phase_error_floor": -1.0}],
)
def test_invalid_weighting_arguments_raise(kw):
    with pytest.raises(ValueError):
        data_weights(None, None, np.ones(2, bool), **kw)


# ----------------------------------------------------- grid errors
def test_obs_errors_on_grid_modes():
    freq = np.array([100.0, 10.0, 1.0])
    o = SiteObs2D(
        name="S1", freq=freq,
        rho_te=np.full(3, 10.0), phase_te=np.full(3, 45.0),
        rho_tm=np.full(3, 10.0), phase_tm=np.full(3, 45.0),
        log_rho_te_err=np.full(3, 0.03), phase_te_err=np.full(3, 2.0),
        log_rho_tm_err=np.full(3, 0.04), phase_tm_err=np.full(3, 4.0),
    )
    grid = np.array([1.0, 10.0, 100.0, 1000.0])
    lr_te, ph_te = obs_errors_on_grid([o], "te", grid)
    np.testing.assert_allclose(lr_te[0, :3], 0.03)
    assert np.isnan(lr_te[0, 3])  # outside the station band
    lr_b, ph_b = obs_errors_on_grid([o], "both", grid)
    np.testing.assert_allclose(lr_b[0, :3], 0.5 * 0.05)
    np.testing.assert_allclose(ph_b[0, :3], 0.5 * np.hypot(2.0, 4.0))


def test_obs_without_errors_gives_nan_grid():
    o = SiteObs2D(
        name="S1", freq=np.array([10.0, 1.0]),
        rho_te=np.ones(2), phase_te=np.ones(2),
        rho_tm=np.ones(2), phase_tm=np.ones(2),
    )
    lr, ph = obs_errors_on_grid([o], "tm", np.array([1.0, 10.0]))
    assert np.isnan(lr).all() and np.isnan(ph).all()


# ------------------------------------------------- real station data
def test_site_errors_reach_obs():
    from pathlib import Path

    from pycsamt.ai.inversion._sites_bridge import sites_to_obs_1d

    root = Path(__file__).resolve().parents[3]
    edi = sorted((root / "data/MT/broken-hill/edis").glob("*.edi"))
    if not edi:
        pytest.skip("Broken Hill sample data not available")
    obs = sites_to_obs_1d(str(edi[0]), comp="xy")[0]
    assert obs.log_rho_err is not None
    assert obs.log_rho_err.shape == obs.freq.shape
    assert obs.phase_err.shape == obs.freq.shape
    assert np.isfinite(obs.log_rho_err).any()
    assert np.nanmin(obs.log_rho_err) > 0.0


# ------------------------------------- differentiable Wait recursion
@pytest.mark.parametrize(
    "rho, thick",
    [([100.0, 10.0], [400.0]),
     ([10.0, 1000.0, 50.0], [200.0, 800.0]),
     ([1.0, 1.0e4], [5000.0])],  # thick conductor: Re(gamma d) >> 1
)
def test_torch_recursion_matches_mt1d_forward(rho, thick):
    """Regression for the v2.7.0 fix.

    The PINN kernels evaluated ``tanh(1j * gamma * d)`` instead of
    ``tanh(gamma * d)``; layered responses were wrong by up to a
    factor 7 in apparent resistivity and 235 degrees in phase.
    """
    torch = pytest.importorskip("torch")
    from pycsamt.ai.inversion._pinn_ops_torch import (
        _mt1d_torch,
        _mt1d_torch_batch,
    )
    from pycsamt.forward import MT1DForward
    from pycsamt.forward.synthetic import LayeredModel

    freq = np.logspace(4, -4, 40)
    ref = MT1DForward(freq).run(
        LayeredModel(resistivity=rho, thickness=thick)
    )
    log_rho = torch.tensor(np.log10(rho), requires_grad=True)
    rho_a, phase = _mt1d_torch(
        torch.tensor(freq), log_rho, torch.tensor(np.log10(thick))
    )
    rho_a.sum().backward()
    np.testing.assert_allclose(
        rho_a.detach().numpy(), ref.rho_a, rtol=1e-12
    )
    np.testing.assert_allclose(
        phase.detach().numpy(), ref.phase, atol=1e-10
    )
    assert torch.isfinite(log_rho.grad).all()
    rb, pb = _mt1d_torch_batch(
        torch.tensor(freq),
        torch.tensor(np.log10([rho, rho])),
        torch.tensor(np.log10([thick, thick])),
    )
    np.testing.assert_allclose(rb[1].numpy(), ref.rho_a, rtol=1e-12)
    np.testing.assert_allclose(pb[1].numpy(), ref.phase, atol=1e-10)


# ------------------------------------------------ PINN fits (torch)
def _synthetic_obs(errors=None, corrupt=None):
    from pycsamt.forward import MT1DForward
    from pycsamt.forward.synthetic import LayeredModel

    freq = np.logspace(3, -2, 24)
    resp = MT1DForward(freq).run(
        LayeredModel(resistivity=[100.0, 10.0], thickness=[400.0])
    )
    rho = resp.rho_a.copy()
    if corrupt is not None:
        rho[corrupt] *= 5.0
    lr_err = None if errors is None else errors[0]
    ph_err = None if errors is None else errors[1]
    return SiteObs1D(
        name="SYN", freq=freq, rho_obs=rho, phase_obs=resp.phase,
        log_rho_err=lr_err, phase_err=ph_err,
    ), resp


def _fit(obs, weighting, epochs=300):
    import torch

    torch.manual_seed(0)
    return fit_station(
        obs, n_layers=6, depth_max=1500.0, lam=0.01, lr=0.03,
        epochs=epochs, device="cpu", log_every=0, backend="torch",
        weighting=weighting,
    )


def test_equal_errors_reproduce_unweighted_fit():
    pytest.importorskip("torch")
    n = 24
    obs_w, _ = _synthetic_obs(
        errors=(np.full(n, 0.02), np.full(n, 1.0))
    )
    obs_u, _ = _synthetic_obs()
    a = _fit(obs_w, "errors", epochs=60)
    b = _fit(obs_u, "uniform", epochs=60)
    np.testing.assert_allclose(a["log_rho"], b["log_rho"], rtol=1e-10)
    np.testing.assert_allclose(a["history"], b["history"], rtol=1e-10)


def test_large_errors_down_weight_corrupted_data():
    """Corrupted data flagged by large errors must not bias the fit."""
    pytest.importorskip("torch")
    from pycsamt.forward import MT1DForward
    from pycsamt.forward.synthetic import LayeredModel

    n = 24
    bad = np.arange(0, n, 3)
    lr_err = np.full(n, 0.01)
    lr_err[bad] = 1.0  # the corrupted values are flagged
    ph_err = np.full(n, 0.5)
    obs, resp = _synthetic_obs(errors=(lr_err, ph_err), corrupt=bad)
    good = np.setdiff1d(np.arange(n), bad)

    def misfit(res):
        model = LayeredModel(
            resistivity=10.0 ** res["log_rho"],
            thickness=10.0 ** res["log_thick"],
        )
        pred = MT1DForward(obs.freq).run(model).rho_a
        return np.sqrt(np.mean(
            np.log10(pred[good] / resp.rho_a[good]) ** 2
        ))

    weighted = misfit(_fit(obs, "errors"))
    uniform = misfit(_fit(obs, "uniform"))
    assert weighted < 0.5 * uniform


# ----------------------------------------- public weighting accessors
def _synthetic_profile(n_st=3):
    from pycsamt.forward import MT1DForward
    from pycsamt.forward.synthetic import LayeredModel

    freq = np.logspace(3, -2, 16)
    obs = []
    for i in range(n_st):
        r = MT1DForward(freq).run(
            LayeredModel(resistivity=[100.0, 10.0 + i], thickness=[400.0])
        )
        err = np.full(freq.size, 0.01)
        err[-4:] = 0.2  # noisy long periods
        obs.append(SiteObs2D(
            name=f"S{i}", freq=freq,
            rho_te=r.rho_a, phase_te=r.phase,
            rho_tm=r.rho_a, phase_tm=r.phase,
            log_rho_te_err=err, phase_te_err=np.full(freq.size, 0.5),
            log_rho_tm_err=err, phase_tm_err=np.full(freq.size, 0.5),
        ))
    return obs


@pytest.mark.parametrize("weighting", ["errors", "uniform"])
def test_pinn2d_data_weights_and_normalized_rms(weighting):
    torch = pytest.importorskip("torch")
    from pycsamt.ai.inversion import PINNInverter2D

    torch.manual_seed(0)
    inv = PINNInverter2D(
        _synthetic_profile(), n_layers=6, depth_max=2000.0, n_freqs=12,
        epochs=40, lr=3e-2, device="cpu", weighting=weighting,
    ).fit(verbose=False)
    freqs = inv.frequencies
    w_rho, w_ph = inv.data_weights()
    assert w_rho.shape == w_ph.shape == (3, freqs.size)
    assert np.all(np.diff(freqs) > 0)
    observed = w_rho > 0
    assert w_rho[observed].mean() == pytest.approx(1.0)
    if weighting == "uniform":
        np.testing.assert_allclose(w_rho[observed], 1.0)
    else:
        # the noisy long periods carry less weight
        assert w_rho[:, 0].max() < 0.5 * w_rho[:, -1].min()
    nrms = inv.normalized_rms()
    assert np.isfinite(nrms) and nrms > 0.0


def test_pinn1d_has_no_common_grid():
    from pycsamt.ai.inversion import PINNInverter1D

    obs, _ = _synthetic_obs()
    inv = PINNInverter1D([obs])
    with pytest.raises(TypeError):
        inv.data_weights()
    with pytest.raises(TypeError):
        _ = inv.frequencies
