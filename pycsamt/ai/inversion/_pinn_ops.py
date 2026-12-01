# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""
Backend-dispatching PINN optimisation kernels.

Each public function probes the active backend via
:func:`pycsamt.backends.get_backend` and forwards the
call to either :mod:`_pinn_ops_torch` or
:mod:`_pinn_ops_tf`.

User code (pinn1d / pinn2d / pinn3d and the Hybrid
classes) should import from here rather than from the
backend-specific modules.
"""

from __future__ import annotations

import numpy as np

__all__ = [
    "data_weights",
    "fit_station",
    "fit_2d_joint",
    "fit_3d_joint",
]


def _backend() -> str:
    """Return active backend name or raise."""
    from pycsamt.backends import get_backend

    name = get_backend()
    if name == "none":
        raise ImportError(
            "PINNInverter requires PyTorch or "
            "TensorFlow.\n"
            "Install one with:\n"
            "    pip install torch\n"
            "    pip install tensorflow"
        )
    return name


_WEIGHTINGS = ("errors", "uniform")


def data_weights(
    log_rho_err: np.ndarray | None,
    phase_err: np.ndarray | None,
    valid: np.ndarray,
    *,
    weighting: str = "errors",
    error_floor: float = 0.05,
    phase_error_floor: float = 3.0,
) -> tuple[np.ndarray | None, np.ndarray | None]:
    r"""
    Inverse-variance weights for the PINN data loss.

    Parameters
    ----------
    log_rho_err : ndarray or None
        Standard errors of :math:`\log_{10}\rho_a`; NaN or
        ``None`` where unknown.
    phase_err : ndarray or None
        Standard errors of the phase in degrees; NaN or
        ``None`` where unknown.
    valid : ndarray of bool
        Mask of observed data; its shape sets the output
        shape.
    weighting : {'errors', 'uniform'}, default 'errors'
        ``'errors'`` weights each residual by its inverse
        variance; ``'uniform'`` returns ``(None, None)``,
        i.e. unit weights.
    error_floor : float, default 0.05
        Relative floor on the apparent-resistivity error
        (0.05 = 5 %), applied as
        :math:`\varepsilon/\ln 10` in
        :math:`\log_{10}\rho_a`.
    phase_error_floor : float, default 3.0
        Floor on the phase error in degrees.

    Returns
    -------
    w_rho, w_ph : ndarray or None
        Float64 weights with the shape of *valid*, zero at
        unobserved data and scaled to mean one over the
        observed data, or ``None`` for uniform weighting.

    Raises
    ------
    ValueError
        If *weighting* is unknown or a floor is not positive.

    Notes
    -----
    With floored errors
    :math:`\sigma_i = \max(\delta_i, \sigma_\mathrm{min})`,
    where an unknown :math:`\delta_i` takes the floor, the
    weight of datum :math:`i` among :math:`N_\mathrm{v}`
    observed data is

    .. math::

        w_i = \frac{\sigma_i^{-2}}
        {N_\mathrm{v}^{-1}\sum_{i'}\sigma_{i'}^{-2}}.

    Scaling to unit mean keeps the loss on the scale of the
    unweighted loss, so the smoothness weights keep their
    meaning; data with equal errors give the unweighted
    loss exactly. The floors match the defaults of
    :class:`~pycsamt.inversion.InversionConfig`.

    Examples
    --------
    >>> import numpy as np
    >>> from pycsamt.ai.inversion._pinn_ops import data_weights
    >>> valid = np.array([True, True, False])
    >>> w_rho, w_ph = data_weights(
    ...     np.array([0.01, 0.2, np.nan]), None, valid)
    >>> np.round(w_rho, 3).tolist()
    [1.979, 0.021, 0.0]
    >>> w_ph.tolist()
    [1.0, 1.0, 0.0]
    """
    if weighting not in _WEIGHTINGS:
        raise ValueError(
            f"weighting must be one of {_WEIGHTINGS}; "
            f"got {weighting!r}."
        )
    if not (error_floor > 0.0 and phase_error_floor > 0.0):
        raise ValueError("error floors must be positive.")
    if weighting == "uniform":
        return None, None
    valid = np.asarray(valid, dtype=bool)

    def _weights(err, floor):
        sigma = np.full(valid.shape, floor, dtype=np.float64)
        if err is not None:
            err = np.broadcast_to(
                np.asarray(err, dtype=np.float64), valid.shape
            )
            known = np.isfinite(err)
            sigma = np.where(known, np.maximum(err, floor), floor)
        w = np.where(valid, sigma**-2, 0.0)
        mean = w[valid].mean() if valid.any() else 1.0
        return w / mean

    return (
        _weights(log_rho_err, error_floor / np.log(10.0)),
        _weights(phase_err, phase_error_floor),
    )


# ── 1-D per-station ────────────────────────────────


def fit_station(
    obs,
    *,
    n_layers: int,
    depth_max: float,
    lam: float,
    lr: float,
    epochs: int,
    device: str,
    log_every: int,
    init_log_rho: np.ndarray | None = None,
    init_log_thick: np.ndarray | None = None,
    backend: str | None = None,
    weighting: str = "errors",
    error_floor: float = 0.05,
    phase_error_floor: float = 3.0,
) -> dict:
    """
    Optimise log-rho/log-thick for one station.

    Dispatches to the PyTorch or TensorFlow kernel
    based on the active backend.

    Parameters
    ----------
    obs : SiteObs1D
        Observed data container.
    n_layers : int
    depth_max : float
    lam : float
        Smoothness weight.
    lr : float
        Adam learning rate.
    epochs : int
    device : str
        Device string (``'cpu'``, ``'cuda'``,
        ``'/GPU:0'``, …).
    log_every : int
        Print-loss interval (0 = silent).
    init_log_rho : ndarray (n_layers,) or None
    init_log_thick : ndarray (n_layers-1,) or None
    backend : str or None
        Force ``'torch'`` or ``'tensorflow'``.
        Auto-detected when ``None``.
    weighting, error_floor, phase_error_floor
        Data weighting passed to :func:`data_weights`; the
        errors come from ``obs.log_rho_err`` and
        ``obs.phase_err``.

    Returns
    -------
    dict
        Keys: ``log_rho``, ``log_thick``, ``history``.
    """
    bk = backend or _backend()
    if bk == "torch":
        from ._pinn_ops_torch import (
            _fit_station_torch as _impl,
        )
    else:
        from ._pinn_ops_tf import (
            _fit_station_tf as _impl,
        )
    valid = np.isfinite(
        np.log10(np.maximum(np.asarray(obs.rho_obs, float), 1e-12))
    ) & np.isfinite(np.asarray(obs.phase_obs, float))
    w_rho, w_ph = data_weights(
        getattr(obs, "log_rho_err", None),
        getattr(obs, "phase_err", None),
        valid,
        weighting=weighting,
        error_floor=error_floor,
        phase_error_floor=phase_error_floor,
    )
    return _impl(
        obs,
        n_layers=n_layers,
        depth_max=depth_max,
        lam=lam,
        lr=lr,
        epochs=epochs,
        device=device,
        log_every=log_every,
        init_log_rho=init_log_rho,
        init_log_thick=init_log_thick,
        w_rho=w_rho,
        w_ph=w_ph,
    )


# ── 2-D joint ──────────────────────────────────────


def fit_2d_joint(
    log_rho_obs: np.ndarray,
    ph_obs: np.ndarray,
    freqs_t,
    *,
    n_layers: int,
    depth_max: float,
    lam_z: float,
    lam_x: float,
    lr: float,
    epochs: int,
    device: str,
    log_every: int,
    init_log_rho: np.ndarray | None = None,
    init_log_thick: np.ndarray | None = None,
    backend: str | None = None,
    verbose: bool | int | str | None = None,
    log_rho_err: np.ndarray | None = None,
    phase_err: np.ndarray | None = None,
    weighting: str = "errors",
    error_floor: float = 0.05,
    phase_error_floor: float = 3.0,
) -> dict:
    """
    Jointly optimise a pseudo-2D section via Adam.

    Parameters
    ----------
    log_rho_obs : ndarray (S, F)
        Observed log10(rho_a), NaN for missing.
    ph_obs : ndarray (S, F)
        Observed phase in degrees, NaN for missing.
    freqs_t : Tensor or ndarray (F,)
        Common frequency grid.
    n_layers : int
    depth_max : float
    lam_z : float
        Vertical smoothness weight.
    lam_x : float
        Lateral smoothness weight.
    lr : float
    epochs : int
    device : str
    log_every : int
    init_log_rho : ndarray (S, L) or None
    init_log_thick : ndarray (S, L-1) or None
    backend : str or None
    verbose : bool, int, str, or None
        Progress verbosity — see
        :func:`pycsamt.utils.progress.normalize_verbose`. When
        ``None``, falls back to the legacy ``log_every``-based
        print cadence (log mode if ``log_every > 0`` else silent).
    log_rho_err, phase_err : ndarray (S, F) or None
        Standard errors of the observations, NaN where
        unknown; see :func:`data_weights`.
    weighting, error_floor, phase_error_floor
        Data weighting passed to :func:`data_weights`.

    Returns
    -------
    dict
        Keys: ``log_rho``, ``log_thick``, ``history``.
    """
    bk = backend or _backend()
    if bk == "torch":
        from ._pinn_ops_torch import (
            _fit_2d_joint_torch as _impl,
        )
    else:
        from ._pinn_ops_tf import (
            _fit_2d_joint_tf as _impl,
        )
    w_rho, w_ph = data_weights(
        log_rho_err,
        phase_err,
        np.isfinite(log_rho_obs) & np.isfinite(ph_obs),
        weighting=weighting,
        error_floor=error_floor,
        phase_error_floor=phase_error_floor,
    )
    return _impl(
        log_rho_obs,
        ph_obs,
        freqs_t,
        n_layers=n_layers,
        depth_max=depth_max,
        lam_z=lam_z,
        lam_x=lam_x,
        lr=lr,
        epochs=epochs,
        device=device,
        log_every=log_every,
        init_log_rho=init_log_rho,
        init_log_thick=init_log_thick,
        verbose=verbose,
        w_rho=w_rho,
        w_ph=w_ph,
    )


# ── 3-D joint ──────────────────────────────────────


def fit_3d_joint(
    log_rho_obs: np.ndarray,
    ph_obs: np.ndarray,
    freqs_t,
    adjacency: np.ndarray,
    *,
    n_layers: int,
    depth_max: float,
    lam_z: float,
    lam_g: float,
    lr: float,
    epochs: int,
    device: str,
    log_every: int,
    init_log_rho: np.ndarray | None = None,
    init_log_thick: np.ndarray | None = None,
    backend: str | None = None,
    verbose: bool | int | str | None = None,
    log_rho_err: np.ndarray | None = None,
    phase_err: np.ndarray | None = None,
    weighting: str = "errors",
    error_floor: float = 0.05,
    phase_error_floor: float = 3.0,
) -> dict:
    """
    Jointly optimise a quasi-3D section via Adam.

    Parameters
    ----------
    log_rho_obs : ndarray (S, F)
    ph_obs : ndarray (S, F)
    freqs_t : Tensor or ndarray (F,)
    adjacency : ndarray (S, S)
        Station adjacency matrix.
    n_layers : int
    depth_max : float
    lam_z : float
        Vertical smoothness weight.
    lam_g : float
        Graph spatial smoothness weight.
    lr : float
    epochs : int
    device : str
    log_every : int
    init_log_rho : ndarray (S, L) or None
    init_log_thick : ndarray (S, L-1) or None
    backend : str or None
    verbose : bool, int, str, or None
        Progress verbosity — see
        :func:`pycsamt.utils.progress.normalize_verbose`. When
        ``None``, falls back to the legacy ``log_every``-based
        print cadence (log mode if ``log_every > 0`` else silent).
    log_rho_err, phase_err : ndarray (S, F) or None
        Standard errors of the observations, NaN where
        unknown; see :func:`data_weights`.
    weighting, error_floor, phase_error_floor
        Data weighting passed to :func:`data_weights`.

    Returns
    -------
    dict
        Keys: ``log_rho``, ``log_thick``, ``history``.
    """
    bk = backend or _backend()
    if bk == "torch":
        from ._pinn_ops_torch import (
            _fit_3d_joint_torch as _impl,
        )
    else:
        from ._pinn_ops_tf import (
            _fit_3d_joint_tf as _impl,
        )
    w_rho, w_ph = data_weights(
        log_rho_err,
        phase_err,
        np.isfinite(log_rho_obs) & np.isfinite(ph_obs),
        weighting=weighting,
        error_floor=error_floor,
        phase_error_floor=phase_error_floor,
    )
    return _impl(
        log_rho_obs,
        ph_obs,
        freqs_t,
        adjacency,
        n_layers=n_layers,
        depth_max=depth_max,
        lam_z=lam_z,
        lam_g=lam_g,
        lr=lr,
        epochs=epochs,
        device=device,
        log_every=log_every,
        init_log_rho=init_log_rho,
        init_log_thick=init_log_thick,
        verbose=verbose,
        w_rho=w_rho,
        w_ph=w_ph,
    )
