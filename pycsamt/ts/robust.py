# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
r"""
Robust single-site transfer functions from noisy time series.

:func:`pycsamt.ts.convert.ts_to_z` stacks band-averaged cross
spectra and down-weights whole segments. Where cultural noise is
intermittent and no remote reference was recorded, that is not
enough: a few noisy Fourier coefficients dominate every segment.
This module works at the level of individual Fourier coefficients,
in the spirit of Egbert & Booker (1986) [1]_ and Chave & Thomson
(2004) [2]_:

1. **Decimation levels** (:class:`DecimationLevel`). Level *k*
   low-pass filters and decimates the record by a cumulative
   factor and serves one frequency range, so that every target
   frequency is estimated from windows of a reasonable length.
2. **Windows.** Segments of ``nfft`` samples (fractional
   ``overlap``), linearly detrended and Hann tapered, are Fourier
   transformed.
3. **Units.** Electric coefficients are divided by the dipole
   length (km); magnetic coefficients by the complex sensor
   response :math:`S(f)` when one is given, so that :math:`Z` is
   in (mV/km)/nT.
4. **Bands.** Each target frequency collects the Fourier bins of
   its geometric band from every window, minus the bins within
   ``mains_tol`` Hz of a power-line harmonic
   (:func:`harmonic_mask`).
5. **Regression** of each output channel on the input channels
   with :func:`robust_regression` (leverage screening, Huber
   IRLS, then hard rejection).

References
----------
.. [1] Egbert, G. D., & Booker, J. R. (1986). Robust estimation of
   geomagnetic transfer functions. *Geophysical Journal of the
   Royal Astronomical Society*, 87(1), 173-194.
.. [2] Chave, A. D., & Thomson, D. J. (2004). Bounded influence
   magnetotelluric response function estimation. *Geophysical
   Journal International*, 157(3), 988-1006.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import numpy as np
from scipy.signal import decimate, detrend

from ..log.logger import get_logger
from ._base import TSData
from .calibrate import SensorResponse
from .process import _band_edges, _segment_starts, target_frequencies

logger = get_logger(__name__)

__all__ = [
    "DecimationLevel",
    "RobustFit",
    "RobustTFResult",
    "default_levels",
    "harmonic_mask",
    "robust_regression",
    "robust_ts_to_z",
]


# ------------------------------------------------------------ helpers
def harmonic_mask(
    freq: np.ndarray | Sequence[float],
    *,
    base: float = 50.0,
    tol: float = 2.5,
) -> np.ndarray:
    r"""Flag frequencies close to a harmonic of a base frequency.

    Parameters
    ----------
    freq : array_like
        Frequencies (Hz), any shape.
    base : float, default 50.0
        Fundamental (Hz): 50 or 60 for power lines, 16.7 for some
        railways. Must be > 0.
    tol : float, default 2.5
        Half-width (Hz) of the excluded band around each harmonic,
        ``0 <= tol < base / 2``.

    Returns
    -------
    ndarray of bool
        Same shape as *freq*; True where
        :math:`\min_{k \ge 1} |f - k f_0| \le` ``tol``. The DC
        neighbourhood (:math:`k = 0`) is never flagged.

    Raises
    ------
    ValueError
        If ``base`` or ``tol`` is out of range.

    Examples
    --------
    >>> from pycsamt.ts.robust import harmonic_mask
    >>> harmonic_mask([10.0, 49.0, 101.0, 150.0, 175.0])
    array([False,  True,  True,  True, False])
    """
    base = float(base)
    tol = float(tol)
    if not base > 0:
        raise ValueError("base must be > 0.")
    if not 0 <= tol < base / 2:
        raise ValueError("tol must be in [0, base / 2).")
    f = np.asarray(freq, float)
    k = np.maximum(np.round(f / base), 1.0)
    return np.abs(f - k * base) <= tol


@dataclass(frozen=True)
class DecimationLevel:
    """One decimation level.

    Attributes
    ----------
    factor : int
        Cumulative decimation factor relative to the record.
    nfft : int
        Window length (samples at the decimated rate).
    fmin, fmax : float
        Target frequencies ``fmin <= f < fmax`` (Hz) are estimated
        at this level.
    """

    factor: int
    nfft: int
    fmin: float
    fmax: float

    def __post_init__(self) -> None:
        if int(self.factor) < 1 or int(self.nfft) < 16:
            raise ValueError("factor must be >= 1 and nfft >= 16.")
        if not 0 <= self.fmin < self.fmax:
            raise ValueError("need 0 <= fmin < fmax.")


def default_levels(
    fs: float,
    *,
    f_low: float,
    nfft: int = 1024,
    factor: int = 16,
    min_bins: int = 8,
) -> tuple[DecimationLevel, ...]:
    r"""Decimation levels covering ``[f_low, fs / 4)``.

    Level *k* has sampling rate :math:`f_k = f_s / q^k` (``q`` =
    *factor*) and serves :math:`[f_{k+1} / 4, f_k / 4)`; the upper
    limit keeps half the Nyquist band as an anti-alias margin, as
    :func:`pycsamt.ts.process.target_frequencies` does. Levels are
    added until one reaches below ``f_low``; the last one extends
    down to :math:`m f_k / N` (``m`` = *min_bins*, ``N`` = *nfft*),
    the lowest frequency with ``min_bins`` Fourier bins below it.

    Parameters
    ----------
    fs : float
        Sampling rate of the record (Hz), > 0.
    f_low : float
        Lowest target frequency (Hz), ``0 < f_low < fs / 4``.
    nfft : int, default 1024
        Window length at every level.
    factor : int, default 16
        Decimation ratio between successive levels, >= 2.
    min_bins : int, default 8
        Fourier bins required below a level's lowest frequency.

    Returns
    -------
    tuple of DecimationLevel
        Highest frequencies first.

    Raises
    ------
    ValueError
        If an argument is out of range.

    Examples
    --------
    >>> from pycsamt.ts.robust import default_levels
    >>> [(lv.factor, lv.fmax) for lv in default_levels(
    ...     4000.0, f_low=1.0)]
    [(1, 1000.0), (16, 62.5), (256, 3.90625)]
    """
    fs = float(fs)
    if not fs > 0:
        raise ValueError("fs must be > 0.")
    if not 0 < f_low < fs / 4:
        raise ValueError("f_low must be in (0, fs / 4).")
    if int(factor) < 2:
        raise ValueError("factor must be >= 2.")
    levels = []
    k = 0
    while True:
        fk = fs / factor ** k
        top = fk / 4.0
        bottom = fk / (4.0 * factor)
        if bottom <= f_low:
            levels.append(DecimationLevel(
                factor ** k, nfft, min_bins * fk / nfft, top))
            break
        levels.append(DecimationLevel(factor ** k, nfft, bottom,
                                      top))
        k += 1
    return tuple(levels)


def _decimate(x: np.ndarray, factor: int) -> np.ndarray:
    """Zero-phase FIR decimation in stages of at most 16."""
    y = x
    while factor > 1:
        q = max(d for d in range(2, 17) if factor % d == 0) \
            if any(factor % d == 0 for d in range(2, 17)) else factor
        y = decimate(y, q, ftype="fir", zero_phase=True)
        factor //= q
    return y


def _window_fft(x: np.ndarray, nfft: int, overlap: float
                ) -> np.ndarray:
    """Hann-tapered FFT of overlapping, detrended windows."""
    step = max(1, int(round(nfft * (1.0 - overlap))))
    starts = _segment_starts(x.size, nfft, step)
    if starts.size == 0:
        return np.empty((0, nfft // 2 + 1), complex)
    idx = starts[:, None] + np.arange(nfft)[None, :]
    seg = detrend(x[idx], axis=1) * np.hanning(nfft)[None, :]
    return np.fft.rfft(seg, axis=1)


# --------------------------------------------------------- regression
@dataclass
class RobustFit:
    """Result of :func:`robust_regression`.

    Attributes
    ----------
    z : ndarray of complex, shape (p,)
        Transfer-function row.
    cov : ndarray of complex, shape (p, p)
        Covariance of ``z``; ``cov[j, j].real`` is
        :math:`E|\\delta z_j|^2`.
    coherence : float
        Weighted multiple coherence in [0, 1].
    n_used : int
        Coefficients with non-zero final weight.
    n_total : int
        Coefficients supplied.
    weights : ndarray of float, shape (n,)
        Final weights in [0, 1].
    """

    z: np.ndarray
    cov: np.ndarray
    coherence: float
    n_used: int
    n_total: int
    weights: np.ndarray


def _huber(r: np.ndarray, k: float) -> np.ndarray:
    a = np.abs(r)
    return np.where(a <= k, 1.0, k / np.maximum(a, 1e-300))


def robust_regression(
    y: np.ndarray,
    x: np.ndarray,
    *,
    huber_k: float = 1.5,
    hard_cut: float = 2.8,
    n_huber: int = 5,
    n_hard: int = 3,
    leverage_max: float = 6.0,
    dof_inflate: float = 2.0,
    min_points: int = 8,
) -> RobustFit:
    r"""Robust complex regression :math:`y = X z + r`.

    Parameters
    ----------
    y : ndarray of complex, shape (n,)
        Output Fourier coefficients (e.g. one electric channel).
    x : ndarray of complex, shape (n, p)
        Input coefficients (e.g. ``Hx, Hy``), ``n > p``.
    huber_k : float, default 1.5
        Huber constant, in units of the residual scale.
    hard_cut : float, default 2.8
        Residuals beyond this many scales get zero weight in the
        final passes.
    n_huber, n_hard : int, default 5, 3
        Maximum Huber and hard-rejection iterations.
    leverage_max : float, default 6.0
        Coefficients whose leverage exceeds this multiple of the
        mean leverage are removed first (input-channel bursts).
        ``np.inf`` disables the screen.
    dof_inflate : float, default 2.0
        Variance inflation for the correlation between coefficients
        of overlapping Hann windows and adjacent bins (>= 1).
    min_points : int, default 8
        Fewer usable coefficients return NaN.

    Returns
    -------
    RobustFit
        Estimate; ``z`` and ``cov`` are NaN, ``coherence`` NaN and
        ``n_used`` 0 when the system is under-determined or
        singular.

    Raises
    ------
    ValueError
        If the shapes do not match or a tuning value is out of
        range.

    Notes
    -----
    With weights :math:`W = \mathrm{diag}(w_i)` the weighted least
    squares solution is :math:`\hat z = (X^H W X)^{-1} X^H W y`.
    The leverage of coefficient *i* is
    :math:`h_i = \mathbf x_i^H (X^H X)^{-1} \mathbf x_i`. The scale
    of the complex residuals :math:`r_i = y_i - \mathbf x_i^T \hat z`
    is estimated as :math:`s = \mathrm{med}|r_i| / \sqrt{\ln 2}`,
    exact for circular complex Gaussian residuals with
    :math:`E|r|^2 = s^2` (then :math:`|r|` is Rayleigh distributed
    with median :math:`s\sqrt{\ln 2}`). Huber weights are
    :math:`w_i = \min(1, k s / |r_i|)`; hard weights are
    :math:`w_i = [|r_i| \le c s]`. The covariance is

    .. math::

        \mathrm{cov}(\hat z) = \gamma\, \hat\sigma^2
        (X^H W X)^{-1},
        \qquad \hat\sigma^2 = \frac{\sum_i w_i |r_i|^2}
        {\sum_i w_i - p},

    with :math:`\gamma` = ``dof_inflate``, and the multiple
    coherence is :math:`1 - \sum w_i|r_i|^2 / \sum w_i|y_i|^2`.

    Examples
    --------
    >>> import numpy as np
    >>> from pycsamt.ts.robust import robust_regression
    >>> rng = np.random.default_rng(0)
    >>> x = rng.normal(size=(400, 2)) + 1j * rng.normal(
    ...     size=(400, 2))
    >>> y = x @ np.array([1 + 1j, -2.0]) + 0.01 * rng.normal(
    ...     size=400)
    >>> y[:20] += 50.0                         # outliers
    >>> fit = robust_regression(y, x)
    >>> np.round(fit.z, 2)
    array([ 1.+1.j, -2.+0.j])
    """
    y = np.asarray(y, complex).ravel()
    x = np.asarray(x, complex)
    if x.ndim == 1:
        x = x[:, None]
    if x.ndim != 2 or x.shape[0] != y.size:
        raise ValueError("x must have shape (len(y), p).")
    if huber_k <= 0 or hard_cut <= 0 or leverage_max <= 0:
        raise ValueError(
            "huber_k, hard_cut and leverage_max must be > 0.")
    if dof_inflate < 1:
        raise ValueError("dof_inflate must be >= 1.")
    n, p = x.shape
    ok = np.isfinite(y) & np.isfinite(x).all(axis=1)
    nan_fit = RobustFit(
        z=np.full(p, np.nan + 0j),
        cov=np.full((p, p), np.nan + 0j), coherence=np.nan,
        n_used=0, n_total=n, weights=np.zeros(n))
    if ok.sum() < max(int(min_points), p + 2):
        return nan_fit

    # zero the unusable rows so that 0 * NaN never enters a sum
    xs = np.where(ok[:, None], x, 0)
    ys = np.where(ok, y, 0)

    def solve(w):
        a = (xs.conj().T * w) @ xs
        return np.linalg.solve(a, (xs.conj().T * w) @ ys), a

    try:
        w = ok.astype(float)
        z, a = solve(w)
        lev = np.real(np.einsum("ij,jk,ik->i", xs.conj(),
                                np.linalg.inv(a), xs))
        keep = ok & (lev <= leverage_max * lev[ok].mean())
        w = keep.astype(float)
        z, a = solve(w)
        for kind, n_it in (("huber", n_huber), ("hard", n_hard)):
            for _ in range(int(n_it)):
                r = np.where(keep, ys - xs @ z, 0)
                s = max(np.median(np.abs(r[keep]))
                        / np.sqrt(np.log(2.0)), 1e-300)
                if kind == "huber":
                    w = _huber(r / s, huber_k) * keep
                else:
                    w = (np.abs(r / s) <= hard_cut) * keep * 1.0
                if w.sum() <= p + 1:
                    return nan_fit
                z_new, a = solve(w)
                done = np.allclose(z_new, z, rtol=1e-4, atol=0)
                z = z_new
                if done:
                    break
        r = np.where(keep, ys - xs @ z, 0)
        sw = w.sum()
        sig2 = np.sum(w * np.abs(r) ** 2) / (sw - p)
        cov = dof_inflate * sig2 * np.linalg.inv(a)
        den = np.sum(w * np.abs(np.where(keep, ys, 0)) ** 2)
        coh = 1.0 - np.sum(w * np.abs(r) ** 2) / den if den > 0 \
            else np.nan
    except np.linalg.LinAlgError:
        return nan_fit
    return RobustFit(z=z, cov=cov,
                     coherence=float(np.clip(coh, 0.0, 1.0)),
                     n_used=int((w > 0).sum()), n_total=n,
                     weights=w)


# ------------------------------------------------------------ records
@dataclass
class RobustTFResult:
    """Transfer functions estimated by :func:`robust_ts_to_z`.

    Attributes
    ----------
    freq : ndarray, shape (nf,)
        Target frequencies (Hz), descending.
    tf : ndarray of complex, shape (nf, n_out, n_in)
        Transfer functions; for outputs ``EX, EY`` and inputs
        ``HX, HY`` this is the impedance in (mV/km)/nT when the
        magnetic channels were calibrated.
    tf_var : ndarray of float, shape (nf, n_out, n_in)
        :math:`E|\\delta T|^2` of each element.
    coherence : ndarray, shape (nf, n_out)
        Multiple coherence of each output.
    n_used : ndarray of int, shape (nf, n_out)
        Coefficients kept by the regression.
    n_total : ndarray of int, shape (nf,)
        Coefficients available after harmonic exclusion.
    outputs, inputs : tuple of str
        Channel ids along axes 1 and 2.
    """

    freq: np.ndarray
    tf: np.ndarray
    tf_var: np.ndarray
    coherence: np.ndarray
    n_used: np.ndarray
    n_total: np.ndarray
    outputs: tuple[str, ...]
    inputs: tuple[str, ...]

    @property
    def tf_err(self) -> np.ndarray:
        r"""Standard error of :math:`|T_{ij}|`, :math:`\sqrt{v/2}`.

        For a circular complex error of variance :math:`v` the
        error of the modulus (and of each real component) has
        variance :math:`v/2`; this matches the ``z_err``
        convention of :class:`pycsamt.z.Z`.
        """
        return np.sqrt(self.tf_var / 2.0)

    def to_Z(self, name: str | None = None):
        """Impedance as a :class:`pycsamt.z.Z` object.

        Parameters
        ----------
        name : str, optional
            Station name.

        Returns
        -------
        pycsamt.z.Z

        Raises
        ------
        ValueError
            Unless ``outputs`` start with ``EX, EY`` and
            ``inputs == ("HX", "HY")``.
        """
        if self.outputs[:2] != ("EX", "EY") or \
                self.inputs != ("HX", "HY"):
            raise ValueError(
                "to_Z needs outputs ('EX', 'EY', ...) and inputs "
                "('HX', 'HY').")
        from ..z import Z

        return Z(self.tf[:, :2], self.tf_err[:, :2], self.freq,
                 name=name)


def robust_ts_to_z(
    ts: TSData,
    freqs: Sequence[float] | np.ndarray | None = None,
    *,
    levels: Sequence[DecimationLevel] | None = None,
    sensors: Mapping[str, SensorResponse] | None = None,
    outputs: Sequence[str] = ("EX", "EY"),
    inputs: Sequence[str] = ("HX", "HY"),
    mains: float | None = 50.0,
    mains_tol: float = 2.5,
    overlap: float = 0.5,
    per_decade: int = 8,
    **fit_kws,
) -> RobustTFResult:
    r"""Robust single-site transfer functions of a record.

    Parameters
    ----------
    ts : TSData
        Record with ``dt`` set and no NaN in the used channels (fill
        gaps first with :func:`pycsamt.ts.process.preprocess`).
    freqs : array_like, optional
        Target frequencies (Hz). Default: ``per_decade`` per decade
        over the range of ``levels``.
    levels : sequence of DecimationLevel, optional
        Default: :func:`default_levels` (factor 16, ``nfft`` 1024,
        shorter for short records), keeping only the levels whose
        decimated record holds at least two half-overlapping
        windows. Targets outside every level stay NaN.
    sensors : mapping of str to SensorResponse, optional
        Responses of input or output channels (typically ``HX``,
        ``HY``, ``HZ``); their coefficients are divided by
        :math:`S(f)`. Channels without a response are used as
        recorded.
    outputs, inputs : sequence of str
        Channel ids. Electric channels (``E*``) are divided by the
        dipole length in km taken from ``ts.dipole`` (metres).
        ``outputs=("EX", "EY", "HZ")`` adds the tipper row.
    mains : float or None, default 50.0
        Power-line fundamental (Hz) whose harmonics are excluded;
        ``None`` keeps every bin.
    mains_tol : float, default 2.5
        Half-width of each excluded band (Hz).
    overlap : float, default 0.5
        Fractional window overlap in [0, 0.9].
    per_decade : int, default 8
        Density of the default target grid.
    **fit_kws
        Passed to :func:`robust_regression`.

    Returns
    -------
    RobustTFResult
        Use :meth:`RobustTFResult.to_Z` for a
        :class:`pycsamt.z.Z`.

    Raises
    ------
    ValueError
        If ``dt`` is missing, a channel is absent or holds NaN, an
        electric channel has no positive dipole length,
        ``overlap`` is out of range, or the record is too short for
        a single window.

    See Also
    --------
    pycsamt.ts.convert.ts_to_z : Segment-weighted estimator with
        remote reference.
    robust_regression : The per-band estimator.
    harmonic_mask : Power-line bins removed before regression.

    Notes
    -----
    With the numpy transform :math:`X(f) = \sum_t x(t) e^{-2\pi i f
    t}` and the :math:`e^{+i\omega t}` time convention, a 1-D earth
    gives :math:`\phi_{xy}` in the first quadrant. A target
    frequency :math:`f_0` collects the bins with
    :math:`f_0 / \sqrt r < f \le f_0 \sqrt r` (``r`` the ratio of
    adjacent targets) of all windows of its level.

    Examples
    --------
    >>> import numpy as np
    >>> from pycsamt.ts import TSData
    >>> from pycsamt.ts.robust import robust_ts_to_z
    >>> rng = np.random.default_rng(1)
    >>> n = 2 ** 16
    >>> hx, hy = rng.normal(size=(2, n))
    >>> ts = TSData({"HX": hx, "HY": hy, "EX": 2.0 * hy,
    ...              "EY": -3.0 * hx}, dt=1e-3,
    ...             dipole={"EX": 1000.0, "EY": 1000.0})
    >>> res = robust_ts_to_z(ts, [100.0, 20.0], mains=None)
    >>> np.round(res.tf[0].real, 3) + 0.0
    array([[ 0.,  2.],
           [-3.,  0.]])
    """
    if ts.dt is None or not ts.dt > 0:
        raise ValueError("ts.dt must be set and > 0.")
    if not 0 <= overlap <= 0.9:
        raise ValueError("overlap must be in [0, 0.9].")
    outputs, inputs = tuple(outputs), tuple(inputs)
    fs = 1.0 / float(ts.dt)
    scale = {}
    for c in outputs + inputs:
        if c not in ts.channels():
            raise ValueError(f"channel {c!r} not in the record.")
        if np.isnan(ts.get(c)).any():
            raise ValueError(
                f"channel {c!r} holds NaN; fill gaps first.")
        if c.startswith("E"):
            d = float((ts.dipole or {}).get(c, np.nan))
            if not d > 0:
                raise ValueError(f"no dipole length for {c!r}.")
            scale[c] = d / 1000.0
    sensors = dict(sensors or {})
    if levels is None:
        levels = _auto_levels(fs, min(ts.get(c).size
                                      for c in outputs + inputs))
    if freqs is None:
        lv = list(levels)
        lo = min(v.fmin for v in lv)
        hi = max(v.fmax for v in lv)
        freqs = target_frequencies(1.0 / fs, 1024,
                                   per_decade=per_decade,
                                   fmin=max(lo, 1e-12),
                                   fmax=hi * 0.999)
    f = np.sort(np.asarray(freqs, float))[::-1]
    if f.size == 0 or np.any(~np.isfinite(f) | (f <= 0)):
        raise ValueError("freqs must be finite and > 0.")
    edges = _band_edges(f)
    nf, no, ni = f.size, len(outputs), len(inputs)
    res = RobustTFResult(
        freq=f, tf=np.full((nf, no, ni), np.nan + 0j),
        tf_var=np.full((nf, no, ni), np.nan),
        coherence=np.full((nf, no), np.nan),
        n_used=np.zeros((nf, no), int),
        n_total=np.zeros(nf, int), outputs=outputs, inputs=inputs)
    for lv in levels:
        sel = np.flatnonzero((f >= lv.fmin) & (f < lv.fmax))
        if sel.size == 0:
            continue
        fsl = fs / lv.factor
        spec = {c: _window_fft(_decimate(ts.get(c), lv.factor),
                               lv.nfft, overlap)
                for c in outputs + inputs}
        if spec[inputs[0]].shape[0] == 0:
            logger.warning(
                "record too short for level factor=%d nfft=%d",
                lv.factor, lv.nfft)
            continue
        fb = np.fft.rfftfreq(lv.nfft, 1.0 / fsl)
        drop = (harmonic_mask(fb, base=mains, tol=mains_tol)
                if mains else np.zeros(fb.size, bool))
        for k in sel:
            hi_, lo_ = edges[k], edges[k + 1]
            b = np.flatnonzero((fb > lo_) & (fb <= hi_) & ~drop
                               & (fb > 0))
            if b.size == 0:
                continue
            coef = {}
            for c in outputs + inputs:
                v = spec[c][:, b]
                if c in scale:
                    v = v / scale[c]
                if c in sensors:
                    v = v / sensors[c].at(fb[b])[None, :]
                coef[c] = v.ravel()
            xm = np.column_stack([coef[c] for c in inputs])
            res.n_total[k] = xm.shape[0]
            for i, c in enumerate(outputs):
                fit = robust_regression(coef[c], xm, **fit_kws)
                res.tf[k, i] = fit.z
                res.tf_var[k, i] = np.real(np.diag(fit.cov))
                res.coherence[k, i] = fit.coherence
                res.n_used[k, i] = fit.n_used
    return res


def _auto_levels(fs: float, n: int, *, nfft: int = 1024,
                 factor: int = 16, min_bins: int = 8
                 ) -> tuple[DecimationLevel, ...]:
    """Default levels limited to those holding two windows."""
    nfft_ = int(nfft)
    if n < 1.5 * nfft_:
        nfft_ = int(2 ** np.floor(np.log2(max(n / 1.5, 16))))
    if n < 1.5 * nfft_ or nfft_ < 16:
        raise ValueError(f"record of {n} samples is too short.")
    kmax = 0
    while n / factor ** (kmax + 1) >= 1.5 * nfft_:
        kmax += 1
    fk = fs / factor ** kmax
    out = list(default_levels(fs, f_low=min_bins * fk / nfft_,
                              nfft=nfft_, factor=factor,
                              min_bins=min_bins))[:kmax + 1]
    last = out[-1]
    out[-1] = DecimationLevel(last.factor, last.nfft,
                              min_bins * fk / nfft_, last.fmax)
    return tuple(out)
