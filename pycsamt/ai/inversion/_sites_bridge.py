# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""
Convert arbitrary site inputs to numpy arrays
for AI inversion (PINN and Hybrid) modules.

Accepted inputs (passed through ``ensure_sites``):
    - filesystem path / glob / directory
    - ``EDIFile``, ``EDICollection``
    - ``Site``, ``Sites``
    - ``APISurvey``
    - iterables of any of the above
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import Any

import numpy as np

__all__ = [
    "SiteObs1D",
    "SiteObs2D",
    "sites_to_obs_1d",
    "sites_to_obs_2d",
    "sites_to_features_1d",
    "sites_to_panel_2d",
    "sites_to_coords_3d",
    "obs_to_features_1d",
    "impedance_errors_to_rho_phase",
    "obs_errors_on_grid",
]

_LN10 = float(np.log(10.0))

_COMP_IDX: dict = {
    "xy": (0, 1),
    "yx": (1, 0),
    "xx": (0, 0),
    "yy": (1, 1),
}


@dataclass
class SiteObs1D:
    r"""
    Observed 1-D MT/CSAMT data for one station.

    Parameters
    ----------
    name : str
        Station identifier.
    freq : ndarray (n_f,)
        Frequencies in Hz, sorted high to low.
    rho_obs : ndarray (n_f,)
        Apparent resistivity in Ohm.m.
    phase_obs : ndarray (n_f,)
        Impedance phase in degrees.
    log_rho_err : ndarray (n_f,) or None, default None
        Standard error of :math:`\log_{10}\rho_a`
        (dimensionless), propagated from the impedance
        error by :func:`impedance_errors_to_rho_phase`.
        NaN where the error is unknown; ``None`` when the
        station carries no impedance errors.
    phase_err : ndarray (n_f,) or None, default None
        Standard error of the phase in degrees, with the
        same conventions as *log_rho_err*.
    """

    name: str
    freq: np.ndarray
    rho_obs: np.ndarray
    phase_obs: np.ndarray
    log_rho_err: np.ndarray | None = None
    phase_err: np.ndarray | None = None


def _normalize_sites(
    sites: Any,
    *,
    recursive: bool = True,
    on_dup: str = "replace",
    strict: bool = False,
    verbose: int = 0,
):
    """Return a Sites object from any input."""
    from pycsamt.emtools._core import ensure_sites

    return ensure_sites(
        sites,
        recursive=recursive,
        on_dup=on_dup,
        strict=strict,
        verbose=verbose,
    )


def impedance_errors_to_rho_phase(
    z: np.ndarray,
    z_err: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    r"""
    Propagate impedance errors to log-resistivity and phase.

    Parameters
    ----------
    z : ndarray of complex
        Impedance values (any unit; only ratios are used).
    z_err : ndarray of float
        Standard errors of *z*, same shape and unit.

    Returns
    -------
    log_rho_err : ndarray of float
        Standard error of :math:`\log_{10}\rho_a`.
    phase_err : ndarray of float
        Standard error of the phase in degrees.

    Notes
    -----
    With :math:`\rho_a \propto |Z|^2` and a complex error
    of standard deviation :math:`\delta Z`, first-order
    propagation gives

    .. math::

        \delta(\log_{10}\rho_a) =
        \frac{2}{\ln 10}\,\frac{\delta Z}{|Z|},
        \qquad
        \delta\phi = \frac{180}{\pi}
        \arcsin\!\left(\min\!\left(1,
        \frac{\delta Z}{|Z|}\right)\right),

    the convention of MTpy and most MT codes. Errors that
    are zero, negative or not finite become NaN, so that a
    missing error is never read as a perfect datum.

    Examples
    --------
    >>> import numpy as np
    >>> from pycsamt.ai.inversion._sites_bridge import (
    ...     impedance_errors_to_rho_phase)
    >>> lr, ph = impedance_errors_to_rho_phase(
    ...     np.array([10 + 10j]), np.array([0.01 * np.sqrt(200)]))
    >>> round(float(lr[0]), 5), round(float(ph[0]), 4)
    (0.00869, 0.573)
    """
    z = np.asarray(z)
    z_err = np.asarray(z_err, dtype=float)
    mag = np.abs(z)
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = z_err / mag
    bad = ~np.isfinite(rel) | (rel <= 0.0) | ~(mag > 0.0)
    rel = np.where(bad, np.nan, rel)
    log_rho_err = 2.0 / _LN10 * rel
    phase_err = np.degrees(np.arcsin(np.minimum(rel, 1.0)))
    return log_rho_err, phase_err


def _component_errors(
    site: Any,
    comp: str,
    n_freq: int,
) -> tuple[np.ndarray | None, np.ndarray | None]:
    """Return (log_rho_err, phase_err) of one tensor component.

    Both are ``None`` when the site has no usable impedance or
    impedance errors; arrays follow the site's frequency order.
    """
    try:
        z = site.z
        z_err = site.z_err
    except (AttributeError, KeyError, TypeError, ValueError):
        return None, None
    if z is None or z_err is None:
        return None, None
    z = np.asarray(z)
    z_err = np.asarray(z_err, dtype=float)
    if z.shape != z_err.shape or z.ndim != 3 or z.shape[0] != n_freq:
        return None, None
    i, j = _COMP_IDX[comp]
    lr_err, ph_err = impedance_errors_to_rho_phase(
        z[:, i, j], z_err[:, i, j]
    )
    if not np.isfinite(lr_err).any():
        return None, None
    return lr_err, ph_err


def _extract_rho_phase(
    site: Any,
    comp: str,
) -> tuple[
    np.ndarray | None,
    np.ndarray | None,
    np.ndarray | None,
]:
    """
    Return (freq, rho_c, phase_c, log_rho_err, phase_err).

    Returns five ``None`` values when any array is
    missing or when no finite values survive masking;
    the two error arrays are ``None`` when the site has
    no impedance errors.
    """
    none5 = (None, None, None, None, None)
    freq = site.freq
    rho = site.rho
    ph = site.phase
    if freq is None or rho is None or ph is None:
        return none5

    freq = np.asarray(freq, dtype=float)
    rho = np.asarray(rho, dtype=float)
    ph = np.asarray(ph, dtype=float)
    lr_err, ph_err = _component_errors(site, comp, freq.size)

    if rho.ndim == 3:  # (n, 2, 2)
        i, j = _COMP_IDX[comp]
        rho_c = rho[:, i, j]
        ph_c = ph[:, i, j]
    elif rho.ndim == 1:
        rho_c = rho
        ph_c = ph
    else:
        name = getattr(site, "name", "?")
        warnings.warn(
            f"Unexpected rho shape {rho.shape} for site {name!r}. Skipping.",
            UserWarning,
            stacklevel=5,
        )
        return none5

    # Sort high-to-low frequency
    order = np.argsort(freq)[::-1]
    freq = freq[order]
    rho_c = rho_c[order]
    ph_c = ph_c[order]

    valid = np.isfinite(rho_c) & np.isfinite(ph_c) & (rho_c > 0)
    if not valid.any():
        return none5
    if lr_err is not None:
        lr_err = lr_err[order][valid]
        ph_err = ph_err[order][valid]

    return freq[valid], rho_c[valid], ph_c[valid], lr_err, ph_err


def _make_common_grid(
    all_freq: list[np.ndarray],
    n_freqs: int = 32,
    freq_min: float | None = None,
    freq_max: float | None = None,
) -> np.ndarray:
    """Build a log-spaced common frequency grid."""
    all_f = np.concatenate(all_freq)
    all_f = all_f[np.isfinite(all_f) & (all_f > 0)]
    fmin = freq_min if freq_min is not None else float(all_f.min())
    fmax = freq_max if freq_max is not None else float(all_f.max())
    return np.logspace(np.log10(fmin), np.log10(fmax), n_freqs)


def _interp_to_grid(
    freq: np.ndarray,
    rho_c: np.ndarray,
    ph_c: np.ndarray,
    freqs_grid: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Interpolate rho/phase to a common log-freq grid."""
    from scipy.interpolate import interp1d

    n = len(freqs_grid)
    if len(freq) < 2:
        return np.full(n, np.nan), np.full(n, np.nan)

    log_f_src = np.log10(freq)
    log_f_dst = np.log10(freqs_grid)
    log_rho_src = np.log10(np.maximum(rho_c, 1e-12))

    fn_rho = interp1d(
        log_f_src,
        log_rho_src,
        kind="linear",
        bounds_error=False,
        fill_value=np.nan,
    )
    fn_ph = interp1d(
        log_f_src,
        ph_c,
        kind="linear",
        bounds_error=False,
        fill_value=np.nan,
    )
    log_rho_g = fn_rho(log_f_dst)
    ph_g = fn_ph(log_f_dst)

    # Mask frequencies outside station range
    f_lo, f_hi = freq.min(), freq.max()
    oob = (freqs_grid < f_lo) | (freqs_grid > f_hi)
    log_rho_g[oob] = np.nan
    ph_g[oob] = np.nan
    return log_rho_g, ph_g


def _interp_err_to_grid(
    freq: np.ndarray,
    err: np.ndarray | None,
    freqs_grid: np.ndarray,
) -> np.ndarray:
    """Interpolate an error array linearly in log-frequency.

    Returns NaN everywhere when *err* is ``None`` and NaN at
    grid frequencies outside the station's band.
    """
    from scipy.interpolate import interp1d

    n = len(freqs_grid)
    if err is None or len(freq) < 2:
        return np.full(n, np.nan)
    err = np.asarray(err, dtype=float)
    ok = np.isfinite(err)
    if ok.sum() < 2:
        return np.full(n, np.nan)
    fn = interp1d(
        np.log10(freq[ok]),
        err[ok],
        kind="linear",
        bounds_error=False,
        fill_value=np.nan,
    )
    out = fn(np.log10(freqs_grid))
    oob = (freqs_grid < freq.min()) | (freqs_grid > freq.max())
    out[oob] = np.nan
    return out


def sites_to_obs_1d(
    sites: Any,
    *,
    comp: str = "xy",
    recursive: bool = True,
    on_dup: str = "replace",
    strict: bool = False,
    verbose: int = 0,
) -> list[SiteObs1D]:
    """
    Convert any site input to observed-data containers.

    Parameters
    ----------
    sites : Any
        Path, glob, ``EDIFile``, ``EDICollection``,
        ``Site``, ``Sites``, ``APISurvey``, or
        iterable of any of the above.
    comp : {'xy', 'yx', 'xx', 'yy'}, default 'xy'
        Impedance tensor component to extract.
    recursive, on_dup, strict, verbose
        Forwarded to ``ensure_sites``.

    Returns
    -------
    list of SiteObs1D
        One entry per valid station.

    Raises
    ------
    ValueError
        If *comp* is invalid or no valid site data
        survives extraction.
    """
    if isinstance(sites, list) and sites and isinstance(sites[0], SiteObs1D):
        return sites
    if comp not in _COMP_IDX:
        raise ValueError(
            f"comp must be one of {list(_COMP_IDX)}; got {comp!r}."
        )
    S = _normalize_sites(
        sites,
        recursive=recursive,
        on_dup=on_dup,
        strict=strict,
        verbose=verbose,
    )
    out: list[SiteObs1D] = []
    for site in S:
        name = getattr(site, "name", str(id(site)))
        freq, rho_c, ph_c, lr_err, ph_err = _extract_rho_phase(
            site, comp
        )
        if freq is None:
            if verbose > 0:
                warnings.warn(
                    f"No valid data for {name!r}. Skipping.",
                    UserWarning,
                    stacklevel=2,
                )
            continue
        out.append(
            SiteObs1D(
                name=name,
                freq=freq,
                rho_obs=rho_c,
                phase_obs=ph_c,
                log_rho_err=lr_err,
                phase_err=ph_err,
            )
        )
    if not out:
        raise ValueError(
            "sites_to_obs_1d: no valid sites after "
            "extraction.  Check comp= and data quality."
        )
    return out


def sites_to_features_1d(
    sites: Any,
    *,
    comp: str = "xy",
    n_freqs: int = 32,
    freq_min: float | None = None,
    freq_max: float | None = None,
    recursive: bool = True,
    on_dup: str = "replace",
    strict: bool = False,
    verbose: int = 0,
) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """
    Convert any site input to an ML feature matrix.

    The feature layout matches
    :meth:`~pycsamt.forward.em1d.ForwardResponse.to_array`
    so the result is directly compatible with a fitted
    :class:`~pycsamt.ai.inversion.inv1d.EMInverter1D`::

        X = [log10(rho_f1), ..., log10(rho_fn), phase_f1, ..., phase_fn]

    Parameters
    ----------
    sites : Any
        Same accepted types as :func:`sites_to_obs_1d`.
    comp : str, default ``'xy'``
        Tensor component.
    n_freqs : int, default 32
        Frequencies in the common interpolation grid.
    freq_min, freq_max : float or None
        Override the auto-detected frequency range.

    Returns
    -------
    X : ndarray, shape (n_stations, 2*n_freqs)
        Block-format feature matrix (rho block first,
        then phase block).
    freqs : ndarray, shape (n_freqs,)
        Common frequency grid in Hz.
    names : list of str
        Station names in the same row order as ``X``.
    """
    obs = sites_to_obs_1d(
        sites,
        comp=comp,
        recursive=recursive,
        on_dup=on_dup,
        strict=strict,
        verbose=verbose,
    )
    freqs_grid = _make_common_grid(
        [o.freq for o in obs],
        n_freqs=n_freqs,
        freq_min=freq_min,
        freq_max=freq_max,
    )
    rows: list[np.ndarray] = []
    names: list[str] = []
    for o in obs:
        log_rho_g, ph_g = _interp_to_grid(
            o.freq, o.rho_obs, o.phase_obs, freqs_grid
        )
        # Block layout: rho block then phase block
        feat = np.empty(2 * n_freqs, dtype=np.float32)
        feat[:n_freqs] = log_rho_g.astype(np.float32)
        feat[n_freqs:] = ph_g.astype(np.float32)
        rows.append(feat)
        names.append(o.name)

    X = np.vstack(rows)  # (n_stations, 2*n_freqs)
    return X, freqs_grid, names


def obs_to_features_1d(
    obs: list,
    n_freqs: int = 32,
    *,
    freq_min: float | None = None,
    freq_max: float | None = None,
) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """
    Build a feature matrix from a list of obs objects.

    Works with both :class:`SiteObs1D` (uses
    ``rho_obs``, ``phase_obs``) and
    :class:`SiteObs2D` (uses ``rho_te``,
    ``phase_te``).  Skips ``ensure_sites``, so it
    is safe to call with pre-extracted obs lists.

    Parameters
    ----------
    obs : list of SiteObs1D or SiteObs2D
    n_freqs : int, default 32

    Returns
    -------
    X : ndarray (n_stations, 2*n_freqs)
    freqs : ndarray (n_freqs,)
    names : list of str
    """
    freqs_grid = _make_common_grid(
        [o.freq for o in obs],
        n_freqs=n_freqs,
        freq_min=freq_min,
        freq_max=freq_max,
    )
    rows: list[np.ndarray] = []
    names: list[str] = []
    for o in obs:
        # Support SiteObs1D (rho_obs) and SiteObs2D
        # (rho_te).
        rho_src = getattr(
            o,
            "rho_obs",
            getattr(o, "rho_te", None),
        )
        ph_src = getattr(
            o,
            "phase_obs",
            getattr(o, "phase_te", None),
        )
        if rho_src is None or ph_src is None:
            continue
        lr_g, ph_g = _interp_to_grid(o.freq, rho_src, ph_src, freqs_grid)
        # Fill NaN with fallback constants
        lr_g = np.where(np.isfinite(lr_g), lr_g, 2.0)
        ph_g = np.where(np.isfinite(ph_g), ph_g, 45.0)
        feat = np.empty(2 * n_freqs, dtype=np.float32)
        feat[:n_freqs] = lr_g.astype(np.float32)
        feat[n_freqs:] = ph_g.astype(np.float32)
        rows.append(feat)
        names.append(o.name)

    if not rows:
        raise ValueError("obs_to_features_1d: no valid obs found.")
    return np.vstack(rows), freqs_grid, names


# ── 2-D helpers ──


@dataclass
class SiteObs2D:
    r"""
    Observed 2-D MT profile data for one station.

    Parameters
    ----------
    name : str
        Station identifier.
    freq : ndarray (n_f,)
        Frequencies in Hz, sorted high to low.
    rho_te : ndarray (n_f,)
        TE apparent resistivity in Ohm.m
        (Zxy convention).
    phase_te : ndarray (n_f,)
        TE phase in degrees.
    rho_tm : ndarray (n_f,)
        TM apparent resistivity in Ohm.m
        (Zyx convention).
    phase_tm : ndarray (n_f,)
        TM phase magnitude in degrees
        (absolute value stored).
    log_rho_te_err, phase_te_err : ndarray (n_f,) or None
        Standard errors of TE :math:`\log_{10}\rho_a` and
        phase (degrees); ``None`` without impedance errors.
    log_rho_tm_err, phase_tm_err : ndarray (n_f,) or None
        Same for the TM mode.
    """

    name: str
    freq: np.ndarray
    rho_te: np.ndarray
    phase_te: np.ndarray
    rho_tm: np.ndarray
    phase_tm: np.ndarray
    log_rho_te_err: np.ndarray | None = None
    phase_te_err: np.ndarray | None = None
    log_rho_tm_err: np.ndarray | None = None
    phase_tm_err: np.ndarray | None = None


def _extract_rho_phase_2d(
    site: Any,
    comp_te: str,
    comp_tm: str,
) -> tuple[
    np.ndarray | None,
    np.ndarray | None,
    np.ndarray | None,
    np.ndarray | None,
    np.ndarray | None,
]:
    """
    Return (freq, rho_te, ph_te, rho_tm, ph_tm, errors).

    TM phase is returned as absolute value. *errors* is a
    dict with keys ``log_rho_te_err``, ``phase_te_err``,
    ``log_rho_tm_err`` and ``phase_tm_err`` (values may be
    ``None``). Returns ``None`` for every item on failure.
    """
    none6 = (None, None, None, None, None, None)
    freq = site.freq
    rho = site.rho
    ph = site.phase
    if freq is None or rho is None or ph is None:
        return none6

    freq = np.asarray(freq, dtype=float)
    rho = np.asarray(rho, dtype=float)
    ph = np.asarray(ph, dtype=float)
    te_err = _component_errors(site, comp_te, freq.size)
    tm_err = _component_errors(site, comp_tm, freq.size)

    order = np.argsort(freq)[::-1]
    freq = freq[order]

    if rho.ndim == 3:
        i_te, j_te = _COMP_IDX[comp_te]
        i_tm, j_tm = _COMP_IDX[comp_tm]
        rho_te = rho[:, i_te, j_te][order]
        ph_te = ph[:, i_te, j_te][order]
        rho_tm = rho[:, i_tm, j_tm][order]
        ph_tm = ph[:, i_tm, j_tm][order]
    elif rho.ndim == 1:
        rho_te = rho[order]
        ph_te = ph[order]
        rho_tm = rho_te.copy()
        ph_tm = np.abs(ph_te)
        tm_err = te_err
    else:
        return none6

    valid = np.isfinite(rho_te) & np.isfinite(ph_te) & (rho_te > 0)
    valid_tm = np.isfinite(rho_tm) & np.isfinite(ph_tm) & (rho_tm > 0)
    # Use TE-valid mask; fill TM where TM missing
    if not valid.any():
        valid = valid_tm
    if not valid.any():
        return none6

    rho_tm = np.where(valid_tm, rho_tm, rho_te)
    ph_tm = np.where(valid_tm, np.abs(ph_tm), np.abs(ph_te))

    def _sel(err):
        return None if err is None else err[order][valid]

    lr_te_e, ph_te_e = (_sel(e) for e in te_err)
    lr_tm_e, ph_tm_e = (_sel(e) for e in tm_err)
    # TM values replaced by TE ones take the TE errors too.
    if lr_tm_e is not None and lr_te_e is not None:
        swap = ~valid_tm[valid]
        lr_tm_e = np.where(swap, lr_te_e, lr_tm_e)
        ph_tm_e = np.where(swap, ph_te_e, ph_tm_e)
    errors = {
        "log_rho_te_err": lr_te_e,
        "phase_te_err": ph_te_e,
        "log_rho_tm_err": lr_tm_e,
        "phase_tm_err": ph_tm_e,
    }

    return (
        freq[valid],
        rho_te[valid],
        ph_te[valid],
        rho_tm[valid],
        ph_tm[valid],
        errors,
    )


def sites_to_obs_2d(
    sites: Any,
    *,
    comp_te: str = "xy",
    comp_tm: str = "yx",
    recursive: bool = True,
    on_dup: str = "replace",
    strict: bool = False,
    verbose: int = 0,
) -> list[SiteObs2D]:
    """
    Convert any site input to 2-D observation containers.

    Parameters
    ----------
    sites : Any
        Path, glob, ``EDIFile``, ``EDICollection``,
        ``Site``, ``Sites``, ``APISurvey``, or
        iterable of any of the above.
    comp_te : str, default ``'xy'``
        Tensor component treated as TE mode.
    comp_tm : str, default ``'yx'``
        Tensor component treated as TM mode.
    recursive, on_dup, strict, verbose
        Forwarded to ``ensure_sites``.

    Returns
    -------
    list of SiteObs2D
        One entry per valid station, same order as
        input.

    Raises
    ------
    ValueError
        If no valid station data is found.
    """
    if isinstance(sites, list) and sites and isinstance(sites[0], SiteObs2D):
        return sites
    for comp in (comp_te, comp_tm):
        if comp not in _COMP_IDX:
            raise ValueError(
                f"comp must be one of {list(_COMP_IDX)}; got {comp!r}."
            )
    S = _normalize_sites(
        sites,
        recursive=recursive,
        on_dup=on_dup,
        strict=strict,
        verbose=verbose,
    )
    out: list[SiteObs2D] = []
    for site in S:
        name = getattr(site, "name", str(id(site)))
        result = _extract_rho_phase_2d(site, comp_te, comp_tm)
        freq, rho_te, ph_te, rho_tm, ph_tm, errors = result
        if freq is None:
            if verbose > 0:
                warnings.warn(
                    f"No valid data for {name!r}. Skipping.",
                    UserWarning,
                    stacklevel=2,
                )
            continue
        out.append(
            SiteObs2D(
                name=name,
                freq=freq,
                rho_te=rho_te,
                phase_te=ph_te,
                rho_tm=rho_tm,
                phase_tm=ph_tm,
                **errors,
            )
        )
    if not out:
        raise ValueError(
            "sites_to_obs_2d: no valid stations after "
            "extraction.  Check comp_te/comp_tm and "
            "data quality."
        )
    return out


def obs_errors_on_grid(
    obs: list[SiteObs2D],
    mode: str,
    freqs_grid: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    r"""
    Interpolate station errors to a common frequency grid.

    Parameters
    ----------
    obs : list of SiteObs2D
        Station observations, in profile order.
    mode : {'te', 'tm', 'both'}
        Polarisation whose errors are returned. ``'both'``
        returns the error of the TE--TM average,
        :math:`\tfrac12\sqrt{\sigma_\mathrm{TE}^2
        + \sigma_\mathrm{TM}^2}`, for independent modes.
    freqs_grid : ndarray (F,)
        Common frequency grid in Hz.

    Returns
    -------
    log_rho_err, phase_err : ndarray (S, F)
        Standard errors of :math:`\log_{10}\rho_a` and of
        the phase (degrees); NaN where unknown.
    """
    n_s, n_f = len(obs), len(freqs_grid)
    lr_err = np.full((n_s, n_f), np.nan)
    ph_err = np.full((n_s, n_f), np.nan)
    for i, o in enumerate(obs):
        te = (
            _interp_err_to_grid(o.freq, o.log_rho_te_err, freqs_grid),
            _interp_err_to_grid(o.freq, o.phase_te_err, freqs_grid),
        )
        tm = (
            _interp_err_to_grid(o.freq, o.log_rho_tm_err, freqs_grid),
            _interp_err_to_grid(o.freq, o.phase_tm_err, freqs_grid),
        )
        if mode == "te":
            lr_err[i], ph_err[i] = te
        elif mode == "tm":
            lr_err[i], ph_err[i] = tm
        else:
            lr_err[i] = 0.5 * np.hypot(te[0], tm[0])
            ph_err[i] = 0.5 * np.hypot(te[1], tm[1])
    return lr_err, ph_err


def sites_to_panel_2d(
    sites: Any,
    *,
    n_freqs: int = 32,
    n_components: int = 4,
    comp_te: str = "xy",
    comp_tm: str = "yx",
    freq_min: float | None = None,
    freq_max: float | None = None,
    recursive: bool = True,
    on_dup: str = "replace",
    strict: bool = False,
    verbose: int = 0,
) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """
    Build an ``EMInverter2D`` input panel from sites.

    Returns
    -------
    X_panel : ndarray
        Shape ``(1, n_components, n_freqs, n_stations)``.
        Channel layout (for ``n_components=4``):
        ``[log10(rho_te), phase_te, log10(rho_tm), phase_tm]``.
        For ``n_components=2``: TE channels only.
    freqs : ndarray (n_freqs,)
        Common frequency grid in Hz (high to low).
    names : list of str
        Station names in the same column order as
        ``X_panel``.
    """
    # Accept pre-built SiteObs2D list directly
    if isinstance(sites, list) and sites and isinstance(sites[0], SiteObs2D):
        obs: list[SiteObs2D] = sites
    else:
        obs = sites_to_obs_2d(
            sites,
            comp_te=comp_te,
            comp_tm=comp_tm,
            recursive=recursive,
            on_dup=on_dup,
            strict=strict,
            verbose=verbose,
        )
    freqs_grid = _make_common_grid(
        [o.freq for o in obs],
        n_freqs=n_freqs,
        freq_min=freq_min,
        freq_max=freq_max,
    )
    n_sta = len(obs)
    n_ch = min(n_components, 4)
    panel = np.full(
        (1, n_ch, n_freqs, n_sta),
        np.nan,
        dtype=np.float32,
    )
    names: list[str] = []
    for k, o in enumerate(obs):
        log_rho_te, ph_te = _interp_to_grid(
            o.freq, o.rho_te, o.phase_te, freqs_grid
        )
        log_rho_tm, ph_tm = _interp_to_grid(
            o.freq, o.rho_tm, o.phase_tm, freqs_grid
        )
        # freqs_grid is low-to-high from logspace;
        # panel freq axis = high-to-low
        lr_te = log_rho_te[::-1].astype(np.float32)
        p_te = ph_te[::-1].astype(np.float32)
        lr_tm = log_rho_tm[::-1].astype(np.float32)
        p_tm = ph_tm[::-1].astype(np.float32)
        channels = [lr_te, p_te, lr_tm, p_tm]
        for c in range(n_ch):
            panel[0, c, :, k] = channels[c]
        names.append(o.name)
    return panel, freqs_grid[::-1], names


def sites_to_coords_3d(
    sites: Any,
    *,
    station_spacing: float = 500.0,
    recursive: bool = True,
    on_dup: str = "replace",
    verbose: int = 0,
) -> np.ndarray:
    """
    Extract station (x, y) positions in metres.

    Tries ``site.coords`` (lat, lon); falls back to
    a uniform grid when coordinates are missing or
    all zero.

    Parameters
    ----------
    sites : Any
        Same accepted types as :func:`sites_to_obs_1d`.
    station_spacing : float, default 500.0
        Spacing in metres used when coordinates are
        unavailable (uniform-grid fallback).
    recursive, on_dup, verbose
        Forwarded to ``ensure_sites``.

    Returns
    -------
    xy : ndarray (n_stations, 2)
        Station (x, y) positions in metres.
    """
    S = _normalize_sites(
        sites,
        recursive=recursive,
        on_dup=on_dup,
        verbose=verbose,
    )
    station_list = list(S)
    n = len(station_list)

    lats = np.full(n, np.nan)
    lons = np.full(n, np.nan)

    for i, site in enumerate(station_list):
        c = getattr(site, "coords", None)
        if c is not None and len(c) >= 2:
            try:
                lats[i] = float(c[0])
                lons[i] = float(c[1])
            except (TypeError, ValueError):
                pass

    # Use flat-earth projection when coords span
    # more than 1 m in either direction (~1e-5 deg)
    lat_ok = np.isfinite(lats)
    lon_ok = np.isfinite(lons)
    all_ok = lat_ok & lon_ok
    lat_rng = (
        float(lats[all_ok].max() - lats[all_ok].min()) if all_ok.any() else 0.0
    )
    lon_rng = (
        float(lons[all_ok].max() - lons[all_ok].min()) if all_ok.any() else 0.0
    )
    _DEG_THRESH = 1e-5  # ~1 m

    if all_ok.sum() >= 2 and (lat_rng > _DEG_THRESH or lon_rng > _DEG_THRESH):
        lat_ref = float(np.nanmean(lats))
        lon_ref = float(np.nanmean(lons))
        cos_lat = float(np.cos(np.radians(lat_ref)))
        x = (lons - lon_ref) * cos_lat * 111320.0
        y = (lats - lat_ref) * 111320.0
        # Fill any remaining NaN with 0.0
        x = np.where(np.isfinite(x), x, 0.0)
        y = np.where(np.isfinite(y), y, 0.0)
        return np.column_stack([x, y])

    # Fallback: row-major uniform grid
    side = int(np.ceil(np.sqrt(n)))
    sp = float(station_spacing)
    xs = np.array([(i % side) * sp for i in range(n)])
    ys = np.array([(i // side) * sp for i in range(n)])
    return np.column_stack([xs, ys])
