# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""Tests for :mod:`pycsamt.emtools.fieldclean` (synthetic tables)."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pytest  # noqa: E402

from pycsamt.emtools.fieldclean import (  # noqa: E402
    kernel_smooth_section,
    neighbour_consistency_mask,
    pass_rate_table,
    plot_pass_rates,
)

FREQS = np.geomspace(1000.0, 1.0, 13)


def _profile(nx=10, dx=40.0, line="L1", lr=2.0, ph=45.0):
    x, f = np.meshgrid(np.arange(nx) * dx, FREQS, indexing="ij")
    return pd.DataFrame({
        "line": line, "station": [f"S{int(v):04d}" for v in
                                  x.ravel()],
        "x": x.ravel(), "freq": f.ravel(),
        "lr": np.full(x.size, lr), "ph": np.full(x.size, ph)})


# --------------------------------------------------- consistency mask
def test_mask_rejects_outliers_only():
    t = _profile()
    t.loc[17, "lr"] += 1.5
    t.loc[40, "ph"] -= 40.0
    keep = neighbour_consistency_mask(t, ["lr", "ph"], [0.5, 15.0])
    assert keep.dtype == bool and keep.shape == (len(t),)
    assert np.flatnonzero(~keep).tolist() == [17, 40]


def test_mask_isolated_and_nan_points():
    t = _profile()
    good = np.zeros(len(t), bool)
    good[[0, 50]] = True
    keep = neighbour_consistency_mask(t, ["lr"], [1.0], good=good)
    assert not keep.any()           # no neighbour can confirm them
    t.loc[3, "lr"] = np.nan
    keep = neighbour_consistency_mask(t, ["lr"], [1.0],
                                      min_neighbours=0)
    assert not keep[3] and keep.sum() == len(t) - 1


def test_mask_groups_are_independent():
    a = _profile(line="A", lr=1.0)
    b = _profile(line="B", lr=3.0)  # same x and f, other level
    t = pd.concat([a, b], ignore_index=True)
    assert neighbour_consistency_mask(t, ["lr"], [0.5], by="line"
                                      ).all()
    with pytest.raises(ValueError, match="by="):
        neighbour_consistency_mask(t, ["lr"], [0.5])


def test_mask_good_column_and_passes():
    t = _profile()
    t["ok"] = True
    t.loc[[20, 21, 22], "lr"] += 2.0   # small coherent cluster
    one = neighbour_consistency_mask(t, ["lr"], [0.5], good="ok")
    two = neighbour_consistency_mask(t, ["lr"], [0.5], good="ok",
                                     n_pass=2)
    assert (~one).sum() >= 3 and (~two).sum() >= (~one).sum()


@pytest.mark.parametrize("args, kw, exc", [
    ((["lr"], [1.0, 2.0]), {}, ValueError),
    ((["lr"], [0.0]), {}, ValueError),
    ((["zz"], [1.0]), {}, KeyError),
    ((["lr"], [1.0]), {"n_station": -1}, ValueError),
    ((["lr"], [1.0]), {"good": np.ones(3, bool)}, ValueError),
])
def test_mask_errors(args, kw, exc):
    with pytest.raises(exc):
        neighbour_consistency_mask(_profile(), *args, **kw)
    with pytest.raises(TypeError):
        neighbour_consistency_mask({"lr": [1]}, ["lr"], [1.0])


def test_mask_rejects_non_positive_frequency():
    t = _profile()
    t.loc[0, "freq"] = 0.0
    with pytest.raises(ValueError):
        neighbour_consistency_mask(t, ["lr"], [1.0])


# ----------------------------------------------------------- smoothing
def test_smooth_reproduces_constant_and_keeps_columns():
    t = _profile()
    g = kernel_smooth_section(t, ["lr", "ph"], sigma_x=50.0,
                              by="line", station="station")
    assert len(g) == len(t)
    assert list(g.columns[:4]) == ["line", "station", "x", "freq"]
    np.testing.assert_allclose(g.lr, 2.0)
    np.testing.assert_allclose(g.ph, 45.0)
    np.testing.assert_allclose(g.scatter_lr, 0.0, atol=1e-7)
    assert (g.support > 1).all() and (g.n_near > 0).all()
    assert np.all(np.diff(g.freq[g.x == 0.0]) < 0)


def test_smooth_does_not_bridge_gaps():
    t = _profile(nx=20)
    good = ~t.x.between(200.0, 560.0)   # 10 stations missing
    g = kernel_smooth_section(t, ["lr"], sigma_x=40.0, good=good)
    mid = g[g.x.between(320.0, 440.0)]
    assert mid.lr.isna().all()
    assert g[g.x <= 160.0].lr.notna().all()


def test_smooth_linear_trend_and_custom_grid():
    t = _profile(nx=21, dx=10.0)
    t["lr"] = 0.01 * t.x                 # linear in x
    g = kernel_smooth_section(t, ["lr"], sigma_x=15.0,
                              x_out=[100.0], freq_out=[100.0, 10.0])
    assert len(g) == 2
    np.testing.assert_allclose(g.lr, 1.0, atol=1e-9)  # symmetric
    np.testing.assert_allclose(g.freq, [100.0, 10.0])


def test_smooth_scatter_and_support_min():
    t = _profile(nx=3)
    t.loc[t.x == 40.0, "lr"] = 4.0
    g = kernel_smooth_section(t, ["lr"], sigma_x=40.0)
    assert (g.scatter_lr > 0.5).all()
    g2 = kernel_smooth_section(t, ["lr"], sigma_x=40.0,
                               support_min=100.0)
    assert g2.lr.isna().all()


@pytest.mark.parametrize("kw", [{"sigma_x": 0.0},
                                {"sigma_x": 1.0, "sigma_logf": -1},
                                {"sigma_x": 1.0, "support_min": 0},
                                {"sigma_x": 1.0, "gap_x": 0.0}])
def test_smooth_errors(kw):
    with pytest.raises(ValueError):
        kernel_smooth_section(_profile(), ["lr"], **kw)
    with pytest.raises(ValueError):
        kernel_smooth_section(_profile(), [], sigma_x=1.0)
    with pytest.raises(KeyError):
        kernel_smooth_section(_profile(), ["lr"], sigma_x=1.0,
                              by="nope")


# --------------------------------------------------------- pass rates
def test_pass_rate_table_values():
    t = _profile()
    t["qc"] = t.freq > 50.0
    t["cons"] = t.qc & (t.x < 200.0)
    r = pass_rate_table(t, {"QC": "qc", "consistency": "cons"},
                        bands={"hi": (50.0, 2000.0),
                               "lo": (0.5, 50.0),
                               "none": (1e4, 1e5)})
    assert list(r.index) == ["hi", "lo", "none", "all"]
    assert r.loc["hi", "QC"] == 1.0 and r.loc["lo", "QC"] == 0.0
    assert r.loc["hi", "consistency"] == pytest.approx(0.5)
    assert np.isnan(r.loc["none", "QC"])
    assert r.attrs["n"]["all"] == len(t)
    with pytest.raises(ValueError):
        pass_rate_table(t, {})
    with pytest.raises(ValueError):
        pass_rate_table(t, {"a": "qc"}, bands={"b": (10.0, 1.0)})
    with pytest.raises(KeyError):
        pass_rate_table(t, {"a": "missing"})


def test_plot_pass_rates():
    r = pd.DataFrame({"a": [0.5, 0.1], "b": [0.2, 0.0]},
                     index=["hi", "lo"])
    ax = plot_pass_rates(r, reference=0.7, colors=["k", "r"])
    assert len(ax.patches) == 4
    assert ax.get_ylim()[1] == pytest.approx(105.0)
    assert ax.get_legend() is not None
    fig, ax2 = plt.subplots()
    assert plot_pass_rates(r, percent=False, ax=ax2) is ax2
    with pytest.raises(ValueError):
        plot_pass_rates(pd.DataFrame())
    with pytest.raises(ValueError):
        plot_pass_rates(r, colors=["k"])
    plt.close("all")
