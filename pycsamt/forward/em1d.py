# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0
"""
1-D electromagnetic forward solvers.

Three EM methods are provided, all using the same
:class:`LayeredModel` / :class:`ForwardResponse` objects:

``MT1DForward``
    Magnetotelluric (plane-wave source).  Uses the exact recursive
    Wait (1954) impedance formula — the standard for generating
    MT/AMT/CSAMT far-field training data.

``TEM1DForward``
    Central-loop time-domain EM (step-off waveform, or a linear
    turn-off ramp of given duration).  Delegates the
    Hankel/Fourier transform to :mod:`empymod`'s validated digital
    linear filters rather than a hand-rolled quadrature.

``CSAMT1DForward``
    Controlled-source AMT.  In the far-field limit this reduces to
    MT.  When a source–receiver distance is given, the exact layered-earth
    response of a grounded bipole (empymod) is returned instead, including
    near-field and transition-zone effects.

References
----------
Wait, J.R. (1954). On the relation between telluric currents and the
Earth's magnetic field. *Geophysics*, 19(2), 281-289.

Nabighian, M.N. (1979). Quasi-static transient response of a
conducting half-space. *Geophysics*, 44(10), 1700-1705.

Ward, S.H. & Hohmann, G.W. (1988). Electromagnetic theory for
geophysical applications. In: *Electromagnetic Methods in Applied
Geophysics*, 1, 130-311.

Puzyrev, V. et al. (2021). Inversion of 1D frequency- and
time-domain EM data with CNNs. *Computers & Geosciences*, 149,
104681.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from collections.abc import Sequence
from dataclasses import dataclass, field

import numpy as np

__all__ = [
    "MT1DForward",
    "TEM1DForward",
    "CSAMT1DForward",
    "ForwardResponse",
]

# Physical constants
MU0: float = 4.0e-7 * np.pi  # H/m — magnetic permeability of free space

# Gauss-Legendre nodes for the TEM ramp average (see TEM1DForward).
_RAMP_NODES: int = 8


# ─────────────────────────────────────────────────────────────────────────────
# Output container
# ─────────────────────────────────────────────────────────────────────────────


@dataclass
class ForwardResponse:
    """
    Container for the output of a 1-D forward solver.

    Parameters
    ----------
    method : str
        Solver identifier (``'MT1D'``, ``'TEM1D'``, ``'CSAMT1D'``).
    freqs : ndarray or None
        Frequencies in Hz (MT/CSAMT).
    times : ndarray or None
        Times in seconds (TEM).
    z : ndarray or None
        Complex surface impedance (n_freq,) for MT/CSAMT [V/A].
    rho_a : ndarray or None
        Apparent resistivity (n_freq,) [Ω·m].
    phase : ndarray or None
        Impedance phase (n_freq,) [degrees, 0–90° for normal models].
    dBz_dt : ndarray or None
        dBz/dt step-off response (n_times,) [T/s] for TEM.
    hz_freq : ndarray or None
        Complex frequency-domain H_z (n_freq,) [A/m] for TEM.
    model : LayeredModel or None
        The input model that produced this response.
    """

    method: str = "MT1D"
    freqs: np.ndarray | None = None
    times: np.ndarray | None = None
    z: np.ndarray | None = None
    rho_a: np.ndarray | None = None
    phase: np.ndarray | None = None
    dBz_dt: np.ndarray | None = None
    hz_freq: np.ndarray | None = None
    model: object = field(default=None, repr=False)

    def to_array(
        self, *, log_rho: bool = True, include_phase: bool = True
    ) -> np.ndarray:
        """
        Flatten to a 1-D feature vector for ML input.

        For MT/CSAMT returns ``[log10(rho_a), phase_deg]`` concatenated
        (length 2 × n_freq); for TEM returns ``log10(|dBz_dt|)``
        (length n_times).

        Parameters
        ----------
        log_rho : bool
            Apply log₁₀ to apparent resistivity (recommended).
        include_phase : bool
            Include phase alongside ρ_a (MT only).
        """
        if self.method in ("MT1D", "CSAMT1D"):
            ra = (
                np.log10(np.maximum(self.rho_a, 1e-12))
                if log_rho
                else self.rho_a
            )
            if include_phase:
                return np.concatenate([ra, self.phase])
            return ra
        # TEM
        db = np.abs(self.dBz_dt)
        db = np.where(db > 0, db, 1e-30)
        return np.log10(db) if log_rho else db

    def plot(self, ax=None, **kwargs):
        """Quick diagnostic plot.  Returns the Axes used."""
        import matplotlib.pyplot as plt

        if ax is None:
            _, ax = plt.subplots(figsize=(5, 4))
        if self.method in ("MT1D", "CSAMT1D"):
            period = 1.0 / self.freqs
            ax.loglog(period, self.rho_a, **kwargs)
            ax.set_xlabel("Period (s)")
            ax.set_ylabel(r"$\rho_a$ (Ω·m)")
            ax.set_title(f"{self.method} apparent resistivity")
        else:
            ax.loglog(self.times, np.abs(self.dBz_dt), **kwargs)
            ax.set_xlabel("Time (s)")
            ax.set_ylabel(r"$|d\mathbf{B}_z/dt|$ (T/s)")
            ax.set_title("TEM1D step-off response")
        return ax


# ─────────────────────────────────────────────────────────────────────────────
# Internal helpers
# ─────────────────────────────────────────────────────────────────────────────


def _z_surface_mt(omega: float, rho: np.ndarray, thick: np.ndarray) -> complex:
    """
    Compute the MT surface impedance for a single angular frequency.

    Uses the Wait (1954) downward-recursion formula from the halfspace
    upward through each layer.

    Parameters
    ----------
    omega : float
        Angular frequency 2πf  [rad/s].
    rho : ndarray (n_layers,)
        Layer resistivities [Ω·m], top → bottom. Last entry = halfspace.
    thick : ndarray (n_layers-1,)
        Layer thicknesses [m].

    Returns
    -------
    Z_s : complex
        Surface impedance  [V/A].
    """
    # Halfspace intrinsic impedance
    k_n = np.sqrt(1j * omega * MU0 / rho[-1])
    Z = 1j * omega * MU0 / k_n  # = sqrt(iωμρ_N)

    # Propagate upward
    for j in range(len(rho) - 2, -1, -1):
        k_j = np.sqrt(1j * omega * MU0 / rho[j])
        Z0_j = 1j * omega * MU0 / k_j  # intrinsic impedance of layer j
        th = np.tanh(k_j * thick[j])
        Z = Z0_j * (Z + Z0_j * th) / (Z0_j + Z * th)

    return Z


# TEM1DForward's frequency-domain Hankel transform and time-domain Fourier
# transform are delegated to empymod (Werthmüller, 2017) rather than
# hand-rolled here -- see TEM1DForward's docstring for why.


# ─────────────────────────────────────────────────────────────────────────────
# Abstract base solver
# ─────────────────────────────────────────────────────────────────────────────


class _Base1DForward(ABC):
    @abstractmethod
    def run(self, model) -> ForwardResponse:  # model: LayeredModel
        ...


# ─────────────────────────────────────────────────────────────────────────────
# MT 1-D forward
# ─────────────────────────────────────────────────────────────────────────────


class MT1DForward(_Base1DForward):
    """
    1-D magnetotelluric forward solver (plane-wave, isotropic earth).

    Uses the exact Wait (1954) recursive impedance algorithm.  Runs in
    O(n_freq × n_layers) time — fast enough for generating millions of
    synthetic training samples.

    Parameters
    ----------
    freqs : array-like
        Frequencies [Hz] at which to evaluate the response.
        Typical range: 1e-4 – 1e5 Hz for MT/AMT.

    Examples
    --------
    >>> import numpy as np
    >>> from pycsamt.forward.em1d import MT1DForward
    >>> from pycsamt.forward.synthetic import LayeredModel
    >>> freqs = np.logspace(-3, 4, 30)
    >>> model = LayeredModel(resistivity=[100, 10, 500], thickness=[500, 1000])
    >>> resp = MT1DForward(freqs).run(model)
    >>> resp.rho_a.shape
    (30,)
    """

    def __init__(self, freqs: Sequence[float] | np.ndarray):
        self.freqs = np.asarray(freqs, dtype=float)

    def run(self, model) -> ForwardResponse:
        """
        Compute the MT 1-D response for *model*.

        Parameters
        ----------
        model : LayeredModel
            Input earth model.

        Returns
        -------
        ForwardResponse
            Fields populated: ``z``, ``rho_a``, ``phase``, ``freqs``.
        """
        rho = model.resistivity
        thick = model.thickness
        omega = 2.0 * np.pi * self.freqs

        z_surf = np.array(
            [_z_surface_mt(w, rho, thick) for w in omega], dtype=complex
        )
        rho_a = np.abs(z_surf) ** 2 / (omega * MU0)
        phase = np.angle(z_surf, deg=True)

        return ForwardResponse(
            method="MT1D",
            freqs=self.freqs,
            z=z_surf,
            rho_a=rho_a,
            phase=phase,
            model=model,
        )


# ─────────────────────────────────────────────────────────────────────────────
# TEM 1-D forward
# ─────────────────────────────────────────────────────────────────────────────


class TEM1DForward(_Base1DForward):
    r"""
    1-D central-loop TEM forward solver (step-off or linear ramp).

    Computes the vertical magnetic field via :mod:`empymod`'s validated
    digital-linear-filter Hankel and Fourier transforms
    (Werthmüller, 2017), rather than a hand-rolled quadrature.

    .. note::
        An earlier from-scratch implementation (fixed-order Gauss-Legendre
        Hankel transform + naive trapezoidal cosine transform) did not
        converge at realistic time ranges -- its own frequency-domain
        kernel grew unboundedly at high frequency instead of decaying, and
        refining either quadrature's resolution changed the answer's
        *sign*, not just its accuracy, at several requested times. That
        implementation is gone; :mod:`empymod` is a peer-reviewed,
        independently validated EM modelling library built specifically
        for this class of problem. The returned ``dBz_dt`` is the
        step-off dB_z/dt in T s⁻¹ and is
        checked against the closed-form half-space response of Ward &
        Hohmann (1988) in this module's test suite.

    The loop itself is represented as a small tangential electric bipole
    at the loop radius, scaled by the loop's circumference -- the same
    "loop as a scaled dipole segment" construction :mod:`empymod` uses to
    reproduce Ward & Hohmann's own central-loop figures (4.7-4.8), valid
    by the axisymmetry of a horizontal circular loop.

    Parameters
    ----------
    times : array-like
        Measurement times [s], counted from the end of the
        current turn-off. Typical range: 1e-6 – 1e-2 s.
    loop_radius : float
        Transmitter loop radius [m].  Default 50 m.
    moment : float
        Transmitter magnetic moment [A·m²].  Default 1 A·m².
    n_freqs, n_lam : int
        Unused. Accepted only so existing callers (e.g.
        :class:`pycsamt.inversion.backends.builtin.Builtin1DBackend`,
        which threads ``backend_options`` straight through) do not break;
        :mod:`empymod`'s own filters pick their resolution automatically.
    ramp_time : float, default 0.0
        Duration :math:`\tau` [s] of a linear current turn-off
        that ends at :math:`t = 0`. ``0`` gives the ideal
        step-off response.

    Raises
    ------
    ValueError
        If *ramp_time* is negative or not finite.

    Notes
    -----
    A linear ramp is a uniform superposition of step-offs
    delayed over :math:`[-\tau, 0]`. By linearity the measured
    response is the step-off derivative averaged over the ramp,

    .. math::

        \frac{\partial B_z}{\partial t}\bigg|_\tau(t)
        = \frac{1}{\tau}\int_t^{t+\tau}
          \frac{\partial B_z^{\mathrm{off}}}{\partial t}(u)\,
          \mathrm{d}u
        = \frac{B_z^{\mathrm{off}}(t+\tau)
          - B_z^{\mathrm{off}}(t)}{\tau},

    where :math:`B_z^{\mathrm{off}}` is the step-off field. The
    integral is evaluated with an 8-point Gauss--Legendre rule
    in :math:`\ln u`, where the step-off derivative is smooth;
    subtracting the two fields would lose digits when
    :math:`\tau \ll t`. The response tends to the step-off
    derivative as :math:`\tau \to 0`. Receiver filters and
    other system responses are not modelled.

    References
    ----------
    Ward & Hohmann (1988), *Electromagnetic Methods in Applied
    Geophysics*, Vol. 1.

    Werthmüller, D. (2017). An open-source full 3D electromagnetic
    modeler for 1D VTI media in Python: empymod. *Geophysics*, 82(6),
    WB9-WB19.
    """

    def __init__(
        self,
        times: Sequence[float] | np.ndarray,
        loop_radius: float = 50.0,
        moment: float = 1.0,
        n_freqs: int = 64,
        n_lam: int = 100,
        ramp_time: float = 0.0,
    ):
        self.times = np.asarray(times, dtype=float)
        self.loop_radius = float(loop_radius)
        self.moment = float(moment)
        ramp_time = float(ramp_time)
        if not (np.isfinite(ramp_time) and ramp_time >= 0.0):
            raise ValueError(
                f"ramp_time must be finite and >= 0; got {ramp_time}."
            )
        self.ramp_time = ramp_time
        self.n_freqs = n_freqs
        self.n_lam = n_lam
        # Frequency grid for the (informational) hz_freq field only --
        # not used by the dBz/dt computation itself.
        t_min = self.times.min()
        t_max = self.times.max()
        self._omega = np.logspace(
            np.log10(2.0 * np.pi / (10.0 * t_max)),
            np.log10(2.0 * np.pi / (t_min / 10.0)),
            n_freqs,
        )

    def _empymod_kwargs(self, model) -> dict:
        rho = np.asarray(model.resistivity, dtype=float)
        thick = np.asarray(model.thickness, dtype=float)
        a = self.loop_radius

        res = np.concatenate(([2e14], rho))  # air, then earth layers
        depth = np.concatenate(([0.0], np.cumsum(thick)))

        # A loop driven by current I has magnetic moment m = I * area;
        # empymod's loop-as-bipole trick wants strength = I * circumference
        # = (m / area) * (2*pi*a) = 2*m/a.
        strength = 2.0 * self.moment / a

        return dict(
            src=[a, 0.0, 0.0, 90.0, 0.0],
            rec=[0.0, 0.0, 0.0, 0.0, 90.0],
            depth=depth.tolist(),
            res=res.tolist(),
            strength=strength,
            mrec=True,
            epermH=[0.0] * res.size,  # reduces early-time numerical noise
            verb=0,
        )

    def run(self, model) -> ForwardResponse:
        """
        Compute the TEM 1-D step-off response for *model*.

        Parameters
        ----------
        model : LayeredModel
            Input earth model.

        Returns
        -------
        ForwardResponse
            Fields populated: ``dBz_dt``, ``hz_freq``, ``times``.
        """
        import empymod

        kwargs = self._empymod_kwargs(model)

        # empymod with mrec=True returns the magnetic field H_z in A/m.
        # Its impulse response (signal=0) is dH_z/dt for a switch-ON
        # step; the switch-off derivative is its negative (LTI), and
        # B_z = mu0 H_z in air. Hence dBz/dt(step-off) = -mu0 * impulse.
        # Before v2.7.0 the impulse was returned unscaled (A m-1 s-1,
        # wrong sign); checked against the closed form of Ward &
        # Hohmann (1988) in test_forward_em1d.py.
        if self.ramp_time > 0.0:
            # Ramp average of the step-off derivative (see Notes):
            # Gauss-Legendre nodes in ln(u) on [t, t + tau].
            tau = self.ramp_time
            x, w = np.polynomial.legendre.leggauss(_RAMP_NODES)
            lo = np.log(self.times)[:, None]
            half = 0.5 * (np.log(self.times + tau)[:, None] - lo)
            u = np.exp(lo + half * (x + 1.0))
            h_impulse = np.asarray(
                empymod.bipole(
                    freqtime=u.ravel(), signal=0, **kwargs
                ).real,
                dtype=float,
            ).reshape(u.shape)
            step_off = -MU0 * h_impulse
            dBz_dt = (half * w * step_off * u).sum(axis=1) / tau
        else:
            h_impulse = np.asarray(
                empymod.bipole(
                    freqtime=self.times, signal=0, **kwargs
                ).real,
                dtype=float,
            )
            dBz_dt = -MU0 * h_impulse

        hz_fd = np.asarray(
            empymod.bipole(
                freqtime=self._omega / (2.0 * np.pi), signal=None, **kwargs
            ),
            dtype=complex,
        )

        return ForwardResponse(
            method="TEM1D",
            times=self.times,
            dBz_dt=dBz_dt,
            hz_freq=hz_fd,
            model=model,
        )


# ─────────────────────────────────────────────────────────────────────────────
# CSAMT 1-D forward
# ─────────────────────────────────────────────────────────────────────────────


class CSAMT1DForward(_Base1DForward):
    """
    1-D controlled-source AMT forward solver.

    In the far-field (source–receiver offset r ≫ skin depth δ) the
    CSAMT response approximates the MT plane-wave response. When
    *source_offset* is supplied, the plane-wave impedance is replaced
    by the exact layered-earth Cagniard impedance ``E_x / H_y`` of an
    x-directed grounded electric dipole observed broadside at that
    offset, computed with :mod:`empymod` and including all near-field
    and transition-zone terms (see
    :meth:`_apply_nearfield_correction`).

    Parameters
    ----------
    freqs : array-like
        Frequencies [Hz].
    source_offset : float or None
        Broadside source–receiver distance [m].  If ``None``, the
        far-field (plane-wave MT) response is returned.
    dipole_length : float
        Electric dipole length [m].  Default 1000 m.

    References
    ----------
    Zonge, K.L. & Hughes, L.J. (1991). Controlled source audio-
    frequency magnetotellurics. In *Electromagnetic Methods in Applied
    Geophysics*, 2B, 713-809.
    """

    def __init__(
        self,
        freqs: Sequence[float] | np.ndarray,
        source_offset: float | None = None,
        dipole_length: float = 1000.0,
    ):
        self.freqs = np.asarray(freqs, dtype=float)
        self.source_offset = source_offset
        self.dipole_length = float(dipole_length)
        self._mt = MT1DForward(self.freqs)

    def run(self, model) -> ForwardResponse:
        """
        Compute the CSAMT 1-D response for *model*.

        Returns
        -------
        ForwardResponse
            Fields populated: ``z``, ``rho_a``, ``phase``.
        """
        resp = self._mt.run(model)

        if self.source_offset is not None:
            resp = self._apply_nearfield_correction(resp, model)

        resp.method = "CSAMT1D"
        return resp

    def _apply_nearfield_correction(
        self, resp: ForwardResponse, model
    ) -> ForwardResponse:
        """
        Exact layered-earth CSAMT response at the finite source offset.

        Replaces the plane-wave impedance by the Cagniard impedance
        :math:`Z = E_x/H_y` of a grounded electric bipole of length
        ``dipole_length`` (x-directed, centred at the origin) observed at
        the broadside receiver ``(0, source_offset)``, computed with
        :mod:`empymod` in the quasi-static limit. Both fields include all
        near-field and transition-zone terms, so the apparent resistivity
        rises above the plane-wave value and the phase drops at low
        induction number, as observed in CSAMT data.

        Before v2.6.5 this method multiplied the plane-wave apparent
        resistivity by ``1/(1 + (r/delta)**-2)``, which *lowered* it in the
        near field -- the opposite of the physical behaviour.
        """
        import empymod

        res = np.asarray(model.resistivity, dtype=float)
        thk = np.asarray(model.thickness, dtype=float).ravel()
        depth = np.r_[0.0, np.cumsum(thk)] if thk.size else np.array([0.0])
        half = 0.5 * self.dipole_length
        r = float(self.source_offset)
        common = dict(
            src=[-half, half, 0.0, 0.0, 0.001, 0.001],
            depth=list(depth),
            res=[2e14, *res.tolist()],
            freqtime=self.freqs,
            epermH=[0.0] * (res.size + 1),
            epermV=[0.0] * (res.size + 1),
            verb=0,
        )
        ex = np.asarray(
            empymod.bipole(rec=[0.0, r, 0.001, 0.0, 0.0], mrec=False, **common)
        )
        hy = np.asarray(
            empymod.bipole(rec=[0.0, r, 0.001, 90.0, 0.0], mrec=True, **common)
        )
        z = ex / hy
        omega = 2.0 * np.pi * self.freqs
        return ForwardResponse(
            method="CSAMT1D",
            freqs=self.freqs,
            z=z,
            rho_a=np.abs(z) ** 2 / (omega * MU0),
            phase=np.angle(z, deg=True),
            model=model,
        )
