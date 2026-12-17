# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
r"""
Profile-level cleaning of sparse, noisy MT/AMT responses.

When cultural noise leaves only a minority of usable points, the
station-by-station tools in :mod:`pycsamt.emtools.remove_noise`
(polynomial trends along frequency, Hampel filters) have too few
points per station to work with. The tools here use both axes of a
profile pseudo-section, distance along the line and frequency:

* :func:`neighbour_consistency_mask` keeps a point only when it
  agrees with the median of its good neighbours in a window of
  stations *and* frequencies;
* :func:`kernel_smooth_section` interpolates the surviving points
  onto a station-frequency grid with a Gaussian kernel and leaves
  empty the cells with too little nearby data;
* :func:`pass_rate_table` and :func:`plot_pass_rates` report how
  much of the data survives each stage, by frequency band.

All functions take a long table (one row per station, frequency
and, optionally, group such as a line), the layout produced by
:func:`pycsamt.emtools.fieldqc.point_qc_table`. Static shift
between the two steps is estimated with
:func:`pycsamt.emtools.fieldqc.estimate_static_shift_neighbours`.

Examples
--------
A typical chain for one mode::

    from pycsamt.emtools.fieldqc import (
        point_qc_table, estimate_static_shift_neighbours)
    from pycsamt.emtools.fieldclean import (
        neighbour_consistency_mask, kernel_smooth_section)

    tab = point_qc_table(sites, near_field=True, mains=50.0)
    tab["ok_xy"] = ~tab.bad_xy
    tab["ok_xy"] = neighbour_consistency_mask(
        tab, ["log_rho_xy", "phase_xy"], [0.6, 20.0],
        x="order", good="ok_xy", n_pass=2)
    grid = kernel_smooth_section(
        tab, ["log_rho_xy", "phase_xy"], x="order",
        good="ok_xy", sigma_x=1.5)
"""

from __future__ import annotations

import warnings
from collections.abc import Mapping, Sequence

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from ..api.style import PYCSAMT_STYLE

__all__ = [
    "neighbour_consistency_mask",
    "kernel_smooth_section",
    "pass_rate_table",
    "plot_pass_rates",
]


# ------------------------------------------------------------ helpers
def _check_columns(table: pd.DataFrame, cols: Sequence[str]) -> None:
    if not isinstance(table, pd.DataFrame):
        raise TypeError("table must be a pandas DataFrame.")
    miss = [c for c in cols if c not in table.columns]
    if miss:
        raise KeyError(f"missing columns: {miss}")


def _good(table: pd.DataFrame, good: str | np.ndarray | None
          ) -> np.ndarray:
    if good is None:
        return np.ones(len(table), bool)
    if isinstance(good, str):
        _check_columns(table, [good])
        return table[good].eq(True).to_numpy()
    g = np.asarray(good, bool)
    if g.shape != (len(table),):
        raise ValueError("good must have one value per row.")
    return g.copy()


def _groups(table: pd.DataFrame, by: str | None):
    if by is None:
        yield None, np.arange(len(table))
        return
    _check_columns(table, [by])
    for key, idx in table.groupby(by, sort=False).indices.items():
        yield key, np.asarray(idx)


def _ufreq(freq: np.ndarray) -> np.ndarray:
    """log10(f) rounded to 4 decimals (0.02 % frequency match)."""
    f = np.asarray(freq, float)
    if np.any(~(f > 0)):
        raise ValueError("frequencies must be > 0.")
    return np.round(np.log10(f), 4)


# ---------------------------------------------------- consistency mask
def neighbour_consistency_mask(
    table: pd.DataFrame,
    columns: Sequence[str],
    tolerances: Sequence[float],
    *,
    x: str = "x",
    freq: str = "freq",
    good: str | np.ndarray | None = None,
    n_station: int = 3,
    n_freq: int = 2,
    min_neighbours: int = 2,
    n_pass: int = 1,
    by: str | None = None,
) -> np.ndarray:
    r"""Keep points that agree with their station-frequency neighbours.

    Parameters
    ----------
    table : pandas.DataFrame
        Long table, one row per station and frequency (and group).
    columns : sequence of str
        Value columns tested, e.g. ``["log_rho_xy", "phase_xy"]``.
    tolerances : sequence of float
        Maximum absolute departure from the neighbour median, one
        per column, in the column's units (decades, degrees), > 0.
    x : str, default "x"
        Station position column (distance or station order). Rows
        with equal ``x`` belong to the same station.
    freq : str, default "freq"
        Frequency column (Hz).
    good : str or ndarray of bool, optional
        Points eligible before the test (column name or array);
        default all. Only good points serve as neighbours.
    n_station, n_freq : int, default 3, 2
        Half-widths of the window in stations and frequencies.
    min_neighbours : int, default 2
        Points with fewer good neighbours are rejected: an isolated
        point cannot be confirmed.
    n_pass : int, default 1
        Repetitions; each pass uses the survivors of the previous
        one as neighbours.
    by : str, optional
        Group column (e.g. ``"line"``); groups are tested apart.

    Returns
    -------
    ndarray of bool, shape (len(table),)
        True for kept points, in row order of *table*.

    Raises
    ------
    KeyError
        If a column is missing.
    ValueError
        If ``columns`` and ``tolerances`` differ in length, a
        tolerance is not positive, a window or count is negative, a
        frequency is not positive, ``good`` has the wrong length,
        or two rows of a group share a position and frequency.

    See Also
    --------
    pycsamt.emtools.fieldqc.point_qc_table : Builds the input table;
        its ``neighbour`` flag tests phase across stations only.
    kernel_smooth_section : Next step of the chain.

    Notes
    -----
    Let :math:`v_{s,k}` be a value at station :math:`s` and
    frequency index :math:`k`, and :math:`\mathcal N_{s,k}` the good
    points with :math:`|s' - s| \le n_s`, :math:`|k' - k| \le n_f`,
    :math:`(s', k') \ne (s, k)`. The point is kept when
    :math:`|\mathcal N_{s,k}| \ge m` and, for every tested column,
    :math:`|v_{s,k} - \mathrm{med}(v_{\mathcal N_{s,k}})| \le t`.
    Phase is free of galvanic static shift, so its tolerance can be
    tight; :math:`\log_{10}\rho_a` needs a tolerance wider than the
    expected static shifts, or a shift correction first. Indices
    :math:`s` and :math:`k` count the distinct positions and
    frequencies of the group, so irregular spacing is allowed.
    Cost: :math:`O(N n_s n_f)` per pass for :math:`N` points.

    Examples
    --------
    >>> import numpy as np, pandas as pd
    >>> from pycsamt.emtools.fieldclean import (
    ...     neighbour_consistency_mask)
    >>> x, f = np.meshgrid(np.arange(6.0), [100.0, 30.0, 10.0])
    >>> t = pd.DataFrame({"x": x.ravel(), "freq": f.ravel(),
    ...                   "v": np.zeros(18)})
    >>> t.loc[7, "v"] = 5.0                    # one outlier
    >>> keep = neighbour_consistency_mask(t, ["v"], [1.0])
    >>> np.flatnonzero(~keep).tolist()
    [7]
    """
    columns = list(columns)
    tol = np.asarray(tolerances, float)
    if tol.shape != (len(columns),) or not columns:
        raise ValueError("give one tolerance per column.")
    if np.any(~(tol > 0)):
        raise ValueError("tolerances must be > 0.")
    if min(n_station, n_freq, min_neighbours, n_pass) < 0:
        raise ValueError("windows and counts must be >= 0.")
    _check_columns(table, [x, freq, *columns])
    keep = _good(table, good)
    vals = table[columns].to_numpy(float)
    keep &= np.isfinite(vals).all(axis=1)
    xs = table[x].to_numpy(float)
    us = _ufreq(table[freq].to_numpy(float))
    for _ in range(int(n_pass)):
        new = keep.copy()
        for _, idx in _groups(table, by):
            st = np.unique(xs[idx])
            fr = np.unique(us[idx])
            si = np.searchsorted(st, xs[idx])
            fi = np.searchsorted(fr, us[idx])
            if np.unique(si * fr.size + fi).size < idx.size:
                raise ValueError(
                    "several rows share a position and frequency; "
                    "pass by= to separate lines or stations.")
            cube = np.full((st.size, fr.size, len(columns)), np.nan)
            ok = keep[idx]
            cube[si[ok], fi[ok]] = vals[idx][ok]
            for r in np.flatnonzero(ok):
                a, b = si[r], fi[r]
                win = cube[max(0, a - n_station): a + n_station + 1,
                           max(0, b - n_freq): b + n_freq + 1].copy()
                win[min(a, n_station), min(b, n_freq)] = np.nan
                win = win.reshape(-1, len(columns))
                win = win[np.isfinite(win).all(axis=1)]
                if win.shape[0] < max(int(min_neighbours), 1):
                    new[idx[r]] = False
                    continue
                dev = np.abs(vals[idx[r]] - np.median(win, axis=0))
                new[idx[r]] = bool(np.all(dev <= tol))
        keep = new
    return keep


# ---------------------------------------------------------- smoothing
def kernel_smooth_section(
    table: pd.DataFrame,
    columns: Sequence[str],
    *,
    sigma_x: float,
    sigma_logf: float = 0.15,
    x: str = "x",
    freq: str = "freq",
    good: str | np.ndarray | None = None,
    x_out: Sequence[float] | np.ndarray | None = None,
    freq_out: Sequence[float] | np.ndarray | None = None,
    support_min: float = 1.0,
    gap_x: float | None = None,
    gap_logf: float | None = None,
    by: str | None = None,
    station: str | None = None,
) -> pd.DataFrame:
    r"""Gaussian-kernel interpolation of a sparse pseudo-section.

    Parameters
    ----------
    table : pandas.DataFrame
        Long table, one row per station and frequency (and group).
    columns : sequence of str
        Columns to smooth, e.g. ``["log_rho_xy", "phase_xy"]``.
        Smooth :math:`\log_{10}\rho_a`, not :math:`\rho_a`.
    sigma_x : float
        Kernel width along the profile, in units of ``x``, > 0.
    sigma_logf : float, default 0.15
        Kernel width in decades of frequency, > 0.
    x, freq : str
        Position and frequency (Hz) columns.
    good : str or ndarray of bool, optional
        Points used; default all rows with finite values.
    x_out : array_like, optional
        Output positions; default the distinct ``x`` of each group.
    freq_out : array_like, optional
        Output frequencies (Hz); default the distinct frequencies of
        each group.
    support_min : float, default 1.0
        Minimum kernel weight sum :math:`\sum_i w_i` for a cell to
        be filled (about one point at zero distance).
    gap_x, gap_logf : float, optional
        A cell is filled only when at least one good point lies
        within ``gap_x`` and ``gap_logf`` of it; defaults
        ``2 * sigma_x`` and ``2 * sigma_logf``. This keeps the
        smoother from bridging gaps in the data.
    by : str, optional
        Group column; groups are smoothed apart.
    station : str, optional
        Column naming stations, copied to output rows whose ``x``
        matches a station position.

    Returns
    -------
    pandas.DataFrame
        One row per group, output position and frequency: ``x``,
        ``freq``, the group and station columns when given, the
        smoothed columns (NaN in unfilled cells), ``scatter_<col>``
        (kernel-weighted standard deviation, same units),
        ``support`` (weight sum) and ``n_near`` (good points within
        the gap limits), both for the first column.

    Raises
    ------
    KeyError
        If a column is missing.
    ValueError
        If a width, gap or ``support_min`` is not positive, or a
        frequency is not positive.

    See Also
    --------
    neighbour_consistency_mask : Selects the points to smooth.
    pycsamt.emtools.remove_noise.smooth_rho_phase : Per-station
        polynomial trend along frequency; needs dense data.

    Notes
    -----
    This is the Nadaraya-Watson estimator [1]_ [2]_ with a separable
    Gaussian kernel. For an output cell :math:`(x_0, u_0)`, with
    :math:`u = \log_{10} f`,

    .. math::

        w_i = \exp\!\left[-\frac{(x_i - x_0)^2}{2\sigma_x^2}
        - \frac{(u_i - u_0)^2}{2\sigma_u^2}\right],
        \qquad
        \hat v = \frac{\sum_i w_i v_i}{\sum_i w_i},
        \qquad
        s = \sqrt{\frac{\sum_i w_i (v_i - \hat v)^2}{\sum_i w_i}}.

    The cell is left empty unless :math:`\sum_i w_i \ge`
    ``support_min`` and a good point lies within the gap limits.
    :math:`\hat v` is a local weighted mean: it shrinks peaks of
    width comparable to the kernel, so widths should stay below the
    scale of the structures of interest. Smoothing
    :math:`\log_{10}\rho_a` and phase separately can break their
    mutual consistency (Kramers-Kronig); the ``scatter`` columns
    give an error estimate for inversion.

    References
    ----------
    .. [1] Nadaraya, E. A. (1964). On estimating regression.
       *Theory of Probability and Its Applications*, 9(1), 141-142.
    .. [2] Watson, G. S. (1964). Smooth regression analysis.
       *Sankhya, Series A*, 26(4), 359-372.

    Examples
    --------
    >>> import numpy as np, pandas as pd
    >>> from pycsamt.emtools.fieldclean import kernel_smooth_section
    >>> t = pd.DataFrame({"x": [0.0, 100.0, 200.0],
    ...                   "freq": [10.0, 10.0, 10.0],
    ...                   "v": [1.0, np.nan, 3.0]})
    >>> g = kernel_smooth_section(t, ["v"], sigma_x=60.0,
    ...                           gap_x=150.0, support_min=0.4)
    >>> g.v.round(1).tolist()
    [1.0, 2.0, 3.0]
    """
    columns = list(columns)
    if not columns:
        raise ValueError("give at least one column.")
    if not (sigma_x > 0 and sigma_logf > 0 and support_min > 0):
        raise ValueError(
            "sigma_x, sigma_logf and support_min must be > 0.")
    gap_x = 2.0 * sigma_x if gap_x is None else float(gap_x)
    gap_logf = 2.0 * sigma_logf if gap_logf is None \
        else float(gap_logf)
    if not (gap_x > 0 and gap_logf > 0):
        raise ValueError("gap_x and gap_logf must be > 0.")
    need = [x, freq, *columns] + [c for c in (by, station) if c]
    _check_columns(table, need)
    use = _good(table, good)
    vals = table[columns].to_numpy(float)
    xs = table[x].to_numpy(float)
    us = _ufreq(table[freq].to_numpy(float))
    uo_all = None if freq_out is None else _ufreq(
        np.asarray(freq_out, float))
    frames = []
    for key, idx in _groups(table, by):
        xo = (np.unique(xs[idx]) if x_out is None
              else np.asarray(x_out, float))
        uo = np.unique(us[idx])[::-1] if uo_all is None else uo_all
        rows = np.flatnonzero(use[idx])
        rows = idx[rows]
        out = {x: np.repeat(xo, uo.size),
               freq: np.tile(10.0 ** uo, xo.size)}
        n_cell = out[x].size
        sup = np.zeros(n_cell)
        near = np.zeros(n_cell, int)
        sm = np.full((n_cell, len(columns)), np.nan)
        sc = np.full((n_cell, len(columns)), np.nan)
        for j in range(len(columns)):
            ok = rows[np.isfinite(vals[rows, j])]
            if ok.size == 0:
                continue
            dx = xs[ok][None, :] - out[x][:, None]
            du = us[ok][None, :] - np.log10(out[freq])[:, None]
            w = np.exp(-0.5 * ((dx / sigma_x) ** 2
                               + (du / sigma_logf) ** 2))
            sw = w.sum(axis=1)
            nn = ((np.abs(dx) <= gap_x)
                  & (np.abs(du) <= gap_logf)).sum(axis=1)
            fill = (sw >= support_min) & (nn > 0)
            v = vals[ok, j]
            with np.errstate(invalid="ignore", divide="ignore"):
                m = (w @ v) / sw
                s = np.sqrt(np.maximum(
                    (w @ v ** 2) / sw - m ** 2, 0.0))
            sm[fill, j] = m[fill]
            sc[fill, j] = s[fill]
            # support and n_near describe the first column's data
            if j == 0:
                sup, near = sw, nn
        res = pd.DataFrame(out)
        if by is not None:
            res.insert(0, by, key)
        if station is not None:
            lut = (table.iloc[idx][[x, station]]
                   .drop_duplicates(x).set_index(x)[station])
            res.insert(1 if by else 0, station, res[x].map(lut))
        for j, c in enumerate(columns):
            res[c] = sm[:, j]
            res[f"scatter_{c}"] = sc[:, j]
        res["support"] = sup
        res["n_near"] = near
        frames.append(res)
    return pd.concat(frames, ignore_index=True)


# -------------------------------------------------------- data budget
def pass_rate_table(
    table: pd.DataFrame,
    stages: Mapping[str, str | np.ndarray],
    *,
    bands: Mapping[str, tuple[float, float]] | None = None,
    freq: str = "freq",
) -> pd.DataFrame:
    r"""Fraction of points kept at each stage, by frequency band.

    Parameters
    ----------
    table : pandas.DataFrame
        Long table, one row per data point.
    stages : mapping of str to str or ndarray of bool
        Stage label to the column name (or array) that is True for
        kept points, in processing order, e.g.
        ``{"QC": "ok0_xy", "consistency": "ok_xy"}``.
    bands : mapping of str to (float, float), optional
        Band label to ``(fmin, fmax)`` in Hz, ``fmin <= f < fmax``.
        An ``"all"`` row is always added.
    freq : str, default "freq"
        Frequency column (Hz).

    Returns
    -------
    pandas.DataFrame
        Index: band labels then ``"all"``; columns: stage labels;
        values: kept fraction in [0, 1] (NaN for an empty band).
        ``attrs["n"]`` holds the number of points per band.

    Raises
    ------
    KeyError
        If a column is missing.
    ValueError
        If ``stages`` is empty, an array has the wrong length, or a
        band has ``fmin >= fmax``.

    See Also
    --------
    plot_pass_rates : Bar chart of the returned table.

    Examples
    --------
    >>> import pandas as pd
    >>> from pycsamt.emtools.fieldclean import pass_rate_table
    >>> t = pd.DataFrame({"freq": [100.0, 100.0, 1.0, 1.0],
    ...                   "a": [True, True, True, False],
    ...                   "b": [True, False, False, False]})
    >>> pass_rate_table(t, {"a": "a", "b": "b"},
    ...                 bands={"hi": (10, 1000), "lo": (0.1, 10)})
            a     b
    hi   1.00  0.50
    lo   0.50  0.00
    all  0.75  0.25
    """
    if not stages:
        raise ValueError("give at least one stage.")
    _check_columns(table, [freq])
    f = table[freq].to_numpy(float)
    bands = dict(bands or {})
    for lab, (lo, hi) in bands.items():
        if not lo < hi:
            raise ValueError(f"band {lab!r}: need fmin < fmax.")
    sel = {lab: (f >= lo) & (f < hi) for lab, (lo, hi) in
           bands.items()}
    sel["all"] = np.ones(f.size, bool)
    data = {}
    for lab, col in stages.items():
        k = _good(table, col)
        data[lab] = [k[m].mean() if m.any() else np.nan
                     for m in sel.values()]
    out = pd.DataFrame(data, index=list(sel))
    out.attrs["n"] = {lab: int(m.sum()) for lab, m in sel.items()}
    return out


def plot_pass_rates(
    rates: pd.DataFrame,
    *,
    reference: float | None = None,
    reference_label: str = "reference",
    percent: bool = True,
    colors: Sequence[str] | None = None,
    ax: plt.Axes | None = None,
    figsize: tuple[float, float] = (6.0, 3.5),
) -> plt.Axes:
    """Grouped bar chart of :func:`pass_rate_table`.

    Parameters
    ----------
    rates : pandas.DataFrame
        Bands as rows, stages as columns, fractions in [0, 1].
    reference : float, optional
        Fraction drawn as a dotted horizontal line, e.g. the pass
        rate of a survey of known good quality.
    reference_label : str, default "reference"
        Legend label of the reference line.
    percent : bool, default True
        Show percentages instead of fractions.
    colors : sequence of str, optional
        One colour per stage; default
        ``PYCSAMT_STYLE.multiline.colors(n_stages)``.
    ax : matplotlib.axes.Axes, optional
        Target axes; a new figure is made otherwise.
    figsize : tuple of float, default (6.0, 3.5)
        Size of a new figure (inches).

    Returns
    -------
    matplotlib.axes.Axes

    Raises
    ------
    ValueError
        If *rates* is empty or ``colors`` is too short.

    See Also
    --------
    pass_rate_table

    Examples
    --------
    >>> import matplotlib
    >>> matplotlib.use("Agg")
    >>> import pandas as pd
    >>> from pycsamt.emtools.fieldclean import plot_pass_rates
    >>> r = pd.DataFrame({"QC": [0.3, 0.1]}, index=["hi", "lo"])
    >>> ax = plot_pass_rates(r, reference=0.7)
    >>> len(ax.patches)
    2
    """
    if not isinstance(rates, pd.DataFrame) or rates.empty:
        raise ValueError("rates must be a non-empty DataFrame.")
    ns = rates.shape[1]
    cols = list(colors) if colors is not None else \
        PYCSAMT_STYLE.multiline.colors(ns)
    if len(cols) < ns:
        raise ValueError("need one colour per stage.")
    k = 100.0 if percent else 1.0
    if ax is None:
        _, ax = plt.subplots(figsize=figsize)
    pos = np.arange(rates.shape[0])
    wid = 0.8 / ns
    for j, lab in enumerate(rates.columns):
        v = k * rates[lab].to_numpy(float)
        bars = ax.bar(pos + (j - (ns - 1) / 2) * wid, v, wid,
                      color=cols[j], label=str(lab))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ax.bar_label(bars, fmt="%.0f" if percent else "%.2f",
                         fontsize=7, padding=1)
    if reference is not None:
        ax.axhline(k * reference, color="0.3", ls=":", lw=1.0,
                   label=reference_label)
    ax.set_xticks(pos)
    ax.set_xticklabels([str(i) for i in rates.index])
    ax.set_ylim(0, k * 1.05)
    ax.set_ylabel("Points kept (%)" if percent else "Fraction kept")
    ax.legend(fontsize=8, frameon=False)
    return ax
