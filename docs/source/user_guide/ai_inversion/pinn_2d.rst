.. _ai_inversion_pinn_2d:

Physics-informed 2-D inversion
==============================

:class:`pycsamt.ai.inversion.PINNInverter2D` is a
:term:`physics-informed inversion` workflow that jointly optimizes layered
models for all stations on a profile. It uses a differentiable 1-D MT
:term:`forward operator` at each station and couples adjacent station models
with lateral smoothness. The result is a pseudo-2-D resistivity section: a set
of jointly regularized 1-D models, not a full finite-element or
finite-difference 2-D EM forward inversion.

This distinction is central to scientific use. The workflow can provide a
useful profile estimate when locally layered physics and lateral smoothness are
reasonable approximations. It should not be presented as equivalent to
Occam2D, MARE2DEM, ModEM, or another solver that explicitly models 2-D/3-D EM
fields.

.. admonition:: Meaning of “2-D”
   :class: important

   “2-D” here describes the jointly optimized station–layer section and its
   lateral regularization. Data fit is calculated with the differentiable
   Wait-style MT 1-D recursion independently at each station. Strong lateral
   induction, off-profile structure, anisotropy, topography, and other missing
   physics can therefore produce a smooth but biased section.

When to use this workflow
-------------------------

Consider PINN 2-D when:

* stations form an ordered survey profile;
* :term:`dimensionality` evidence suggests locally 1-D or gently varying 2-D
  structure, with :term:`phase tensor` and strike diagnostics reviewed;
* a common layered parameterization is scientifically acceptable as a
  :term:`model prior`;
* no labelled model dataset is available or desired;
* direct response-space optimization is preferred to supervised prediction;
* a fast pseudo-2-D baseline or starting model is useful;
* the result will be compared with classical inversion,
  :term:`response reconstruction`, and independent data.

Prefer a full 2-D or 3-D classical solver when:

* lateral induction is important to the target;
* strong contacts, topography, coast effects, anisotropy, or 3-D structure are
  expected;
* tensor components cannot be represented by per-station 1-D responses;
* model appraisal requires the corresponding numerical forward physics;
* regulatory or project standards require a recognized 2-D/3-D solver.

Workflow
--------

#. QC and order the profile data;
#. review strike and dimensionality evidence;
#. choose TE, TM, or the current averaged ``both`` mode;
#. define the common frequency grid and supported depth;
#. choose layer count, smoothness weights, optimizer, and epochs;
#. run baseline and sensitivity configurations;
#. inspect convergence and :term:`response-space metric` residuals;
#. compare section, thicknesses, and reconstructed responses across scenarios;
#. validate against classical inversion and independent evidence;
#. report the pseudo-2-D physics and all limitations explicitly.

1. Understand the model parameterization
----------------------------------------

For ``S`` stations and ``L`` layers, the optimizer uses:

.. code-block:: text

   log_rho.shape   = (S, L)
   log_thick.shape = (S, L - 1)

Both arrays are optimized jointly. Resistivity is represented as
:math:`\log_{10}(\rho/\Omega\mathrm{m})`; thickness is represented internally
in log10 metres and converted back for output.

The optimized station model is therefore

.. math::
   :label: eq-pinn2d-station-model

   \mathbf{m}_s =
   \left[
      u_{s1},\ldots,u_{sL},
      q_{s1},\ldots,q_{s,L-1}
   \right],

where :math:`u_{s\ell}=\log_{10}\rho_{s\ell}` and
:math:`q_{s\ell}=\log_{10}h_{s\ell}`. The pseudo-2-D section is the matrix
:math:`U=[u_{s\ell}]`, but the forward response at station :math:`s` still
depends only on :math:`\mathbf{m}_s`. Lateral coupling enters through
regularization, not through a 2-D electromagnetic field calculation.

The public section methods transpose the internal station-major layout:

.. code-block:: text

   resistivity_section.shape = (L, S)
   thickness_section.shape   = (L - 1, S)

Each station has its own interface thicknesses. Consequently, layer index is a
parameter correspondence, not automatically a continuous geological horizon.
Inspect cumulative interface depths before drawing boundaries between
stations.

For each station, cumulative interface depth is

.. math::
   :label: eq-pinn2d-interface-depth

   z_{sk}=\sum_{\ell=1}^{k}10^{q_{s\ell}}.

If thickness varies laterally, the same layer index can sit at different
physical depths from station to station. Plotting only layer index is useful
for debugging, but it is not a physical-depth interpretation.

``depth_max`` guides the layered depth parameterization and initialization; it
does not establish a geophysical depth of investigation. The defensible
interpretation depth must come from bandwidth, sensitivity, response fit, and
scenario stability.

The physics enters through a differentiable Wait recursion. For angular
frequency :math:`\omega=2\pi f`, magnetic permeability :math:`\mu_0`, and
layer :math:`\ell`, define the propagation constant and intrinsic impedance

.. math::
   :label: eq-pinn2d-layer-wave-quantities

   k_\ell=\sqrt{\frac{i\omega\mu_0}{\rho_\ell}},
   \qquad
   \eta_\ell=\frac{i\omega\mu_0}{k_\ell}.

Starting in the basement with :math:`Z_L=\eta_L`, the implementation moves
upward through each finite layer:

.. math::
   :label: eq-pinn2d-wait-recursion

   Z_\ell
   =
   \eta_\ell
   \frac{Z_{\ell+1}+\eta_\ell\tanh(i k_\ell h_\ell)}
        {\eta_\ell+Z_{\ell+1}\tanh(i k_\ell h_\ell)}.

The surface impedance gives the predicted observables

.. math::
   :label: eq-pinn2d-observables

   \rho_a(\omega)=\frac{|Z_1|^2}{\mu_0\omega},
   \qquad
   \phi(\omega)=\arg Z_1\frac{180}{\pi}.

Equations :eq:`eq-pinn2d-layer-wave-quantities` through
:eq:`eq-pinn2d-observables` are evaluated for all stations as one differentiable
batch. Automatic differentiation therefore supplies gradients with respect to
both :math:`u_{s\ell}` and :math:`q_{s\ell}`. The batch dimension improves
execution efficiency; it does not couple electromagnetic fields between
stations. Only :math:`\mathcal R_x` supplies lateral coupling.

2. Understand the loss function
-------------------------------

The implemented objective combines data fit, vertical smoothing, and lateral
smoothing:

.. math::
   :label: eq-pinn2d-objective

   \mathcal L = \mathcal L_{data}
   + \lambda_z\mathcal R_z
   + \lambda_x\mathcal R_x.

Data term
~~~~~~~~~

For valid station–frequency cells, the data term combines weighted squared
differences in log10 apparent resistivity and normalized phase:

.. math::
   :label: eq-pinn2d-data-loss

   \mathcal L_{data} = \frac{1}{N_v}\sum_{s,f}
   \left[
   w^{\rho}_{sf}(\log_{10}\rho_{a,sf}^{pred}-\log_{10}\rho_{a,sf}^{obs})^2
   + w^{\phi}_{sf}\left(\frac{\phi_{sf}^{pred}-\phi_{sf}^{obs}}{90}\right)^2
   \right].

With ``weighting="errors"`` (the default since 2.7.0) each weight is the
inverse variance of the datum, scaled to mean one over the valid cells,

.. math::
   :label: eq-pinn2d-weights

   w_{sf} = \frac{\sigma_{sf}^{-2}}
   {N_v^{-1}\sum_{s',f'}\sigma_{s'f'}^{-2}},
   \qquad
   \sigma_{sf} = \max(\delta_{sf},\ \sigma_{\min}),

where :math:`\delta_{sf}` is the standard error propagated from the impedance
error, :math:`\delta(\log_{10}\rho_a) = (2/\ln 10)\,\delta Z/|Z|` and
:math:`\delta\phi = \arcsin(\delta Z/|Z|)`, interpolated to the common grid.
The floors are ``error_floor`` (relative, default 5 % of :math:`\rho_a`) and
``phase_error_floor`` (default 3 degrees), the defaults of the deterministic
backends; a datum without an error takes the floor. Data with equal errors
give unit weights, and ``weighting="uniform"`` restores unit weights for all
data.

``N_v`` is the number of finite observations after common-grid interpolation.
Missing cells are excluded from the data term.

Equivalently, with finite-data mask :math:`M_{sf}`,

.. math::
   :label: eq-pinn2d-valid-count

   N_v = \sum_{s,f} M_{sf}.

A station with fewer valid frequencies contributes fewer residual terms. It
may still look smooth in the final section because lateral regularization
borrows structure from neighboring stations. Inspect valid-cell counts before
interpreting weakly constrained stations.

The 90-degree phase normalization makes the two residual blocks numerically
comparable. Because the weights are scaled to unit mean, they set the relative
influence of the data within each block; the loss is not a chi-squared
statistic.

If project errors are available, compare the final section with an external
normalized :term:`RMS misfit` calculation in :doc:`validation`. The optimizer
loss and a formal error-weighted inversion RMS are related diagnostics, not the
same statistic.

Vertical regularization
~~~~~~~~~~~~~~~~~~~~~~~

``smoothness_weight`` is :math:`\lambda_z`. It penalizes changes in log
resistivity between adjacent layers at each station. Larger values favor
vertically smooth models; smaller values permit sharper changes and greater
instability.

In station-layer notation, a representative vertical penalty is

.. math::
   :label: eq-pinn2d-vertical-roughness

   \mathcal R_z =
   \frac{1}{S(L-1)}
   \sum_{s=1}^{S}\sum_{\ell=1}^{L-1}
   \left(u_{s,\ell+1}-u_{s,\ell}\right)^2.

Lateral regularization
~~~~~~~~~~~~~~~~~~~~~~

``lateral_weight`` is :math:`\lambda_x`. It penalizes log-resistivity
differences between adjacent stations at the same layer index. It assumes the
input station order represents profile adjacency.

The corresponding chain penalty is

.. math::
   :label: eq-pinn2d-lateral-roughness

   \mathcal R_x =
   \frac{1}{(S-1)L}
   \sum_{s=1}^{S-1}\sum_{\ell=1}^{L}
   \left(u_{s+1,\ell}-u_{s,\ell}\right)^2.

The lateral term does not currently scale differences by physical station
spacing. Closely and widely spaced station pairs are treated as adjacent
indices. Resample carefully or interpret regularization strength in light of
irregular chainage.

Thickness regularization and constraints
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Resistivity smoothness is explicit in the documented objective. Layer
thicknesses are optimized in log space, but the same lateral/vertical
regularization description should not be assumed to apply to them unless
confirmed in the backend kernel. Audit thickness stability separately.

The backend confirms two further details. Thickness is not included in either
roughness term, and after every optimizer update its log10 value is clipped to
``[0, 5]``. Thus each finite-layer thickness is constrained to
:math:`1\le h\le100{,}000` m. Resistivity has no analogous explicit clamp.
These are numerical constraints, not geological bounds; project-specific
plausibility still needs an external acceptance check.

3. Prepare and order profile data
---------------------------------

Load the profile canonically and verify station order before constructing the
inverter:

.. code-block:: pycon

   >>> from pycsamt.emtools import ensure_sites
   >>>
   >>> sites = ensure_sites(  # doctest: +SKIP
   ...     "data/AMT/WILLY_data/L18PLT",
   ...     recursive=True,
   ...     verbose=0,
   ... )

The public observation bridge can then be inspected without starting an
optimizer. On the bundled line it produces 28 station records with aligned TE
and TM arrays at each station:

.. code-block:: pycon

   >>> from pycsamt.ai.inversion import sites_to_obs_2d
   >>> observations = sites_to_obs_2d(
   ...     "data/AMT/WILLY_data/L18PLT", verbose=0
   ... )
   >>> len(observations)
   28
   >>> first = observations[0]
   >>> first.name, first.freq.shape, first.rho_te.shape, first.rho_tm.shape
   ('18-001A', (53,), (53,), (53,))
   >>> coverage = (
   ...     min(float(item.freq.min()) for item in observations),
   ...     max(float(item.freq.max()) for item in observations),
   ... )
   >>> coverage
   (1.008, 10400.0)

The inverter uses :func:`pycsamt.ai.inversion.sites_to_obs_2d` internally and
preserves the order returned by the input. It does not sort stations by
chainage. Provide a :class:`~pycsamt.site.Sites` object already ordered along
the intended profile direction.

Retain a table containing:

* station name;
* profile distance in metres;
* easting, northing, and elevation;
* original and inversion order;
* valid frequency range;
* TE/TM component completeness;
* QC exclusions and corrections.

Do not infer physical x coordinates from array column number in a final plot.

4. Select polarization mode
---------------------------

``mode`` accepts ``"te"``, ``"tm"``, or ``"both"``.

``te``
   Uses the component named by ``comp_te``, default ``"xy"``.

``tm``
   Uses the component named by ``comp_tm``, default ``"yx"``. The public
   observation bridge stores TM phase as magnitude.

``both``
   In the current implementation, averages TE and TM apparent resistivity and
   averages TE and TM phase before optimization. It does not form two
   independent data-misfit blocks or jointly fit both modes separately.

.. warning::

   Averaging TE and TM can suppress genuine mode differences caused by 2-D/3-D
   structure. Use ``mode="both"`` only as an explicitly reviewed approximation.
   For scientific comparison, run TE and TM separately and inspect their
   disagreement.

Mode labels depend on profile orientation and strike convention. Verify these
before accepting the defaults.

5. Choose the common frequency grid
-----------------------------------

The constructor extracts valid observations and builds a log-spaced common
grid with ``n_freqs`` points spanning the combined available range:

.. code-block:: pycon

   >>> from pycsamt.ai.inversion import PINNInverter2D
   >>>
   >>> inversion = PINNInverter2D(  # doctest: +SKIP
   ...     sites,
   ...     n_layers=10,
   ...     depth_max=2000.0,
   ...     n_freqs=32,
   ...     mode="te",
   ... )

Each station is interpolated to this grid in log-frequency space. Values
outside a station's own range become NaN and do not contribute to the data
loss.

Because the public constructor does not expose explicit ``freq_min`` and
``freq_max`` arguments, the common endpoints follow the extracted survey
coverage. To enforce a project-specific range, prefilter the reviewed data or
extend the API through a tested project change rather than mutating private
attributes.

Inspect coverage per station. A station constrained by only a small subset of
the common grid can borrow visual smoothness from neighbors without having the
same depth sensitivity.

The public :func:`pycsamt.ai.inversion.sites_to_obs_2d` bridge makes the
pre-fit inspection reproducible. The following code extracts the actual WILLY
L18 TE/TM arrays, constructs a display grid without extrapolation, and compares
mode support and disagreement before any model is optimized.

.. code-dropdown:: ../../../scripts/generate_ai_inversion_figures.py
   :language: python
   :pyobject: make_pinn2d_input_diagnostic
   :linenos:
   :title: View PINN 2-D input-diagnostic source code

.. figure:: ../../images/user_guide/ai_inversion/pinn2d_input_diagnostic.png
   :alt: WILLY L18 common-frequency support and TE versus TM disagreement
   :align: center
   :width: 98%

   WILLY stations cover almost the same displayed frequency range, so the
   common-grid mask alone looks reassuring. The mode panels tell a different
   story: TE and TM apparent resistivity separate strongly over important
   bands, and the phase convention creates large systematic differences.
   Averaging these modes would erase evidence rather than resolve it. Separate
   TE and TM runs, dimensionality review, and component-aware residuals are
   required before choosing a preferred section.

6. Choose layer count and depth
-------------------------------

Start with the simplest parameterization able to represent expected electrical
units. Test several defensible combinations, for example:

.. code-block:: pycon

   >>> candidates = [
   ...     {"n_layers": 6, "depth_max": 1500.0},
   ...     {"n_layers": 10, "depth_max": 2000.0},
   ...     {"n_layers": 14, "depth_max": 3000.0},
   ... ]
   >>> len(candidates)
   3
   >>> candidates[1]
   {'n_layers': 10, 'depth_max': 2000.0}

Increasing layers can reduce response residuals while adding unstable
interfaces. Increasing ``depth_max`` can allocate parameters below meaningful
sensitivity. Compare:

* reconstructed response fit;
* interface-depth stability;
* deep-layer variation across runs;
* dependence on smoothing;
* classical inversion and sensitivity depth;
* independent borehole or geological evidence.

Do not interpret the bottom of the configured model as the investigation
depth.

7. Select regularization weights
--------------------------------

The defaults are:

.. code-block:: text

   smoothness_weight = 0.01
   lateral_weight    = 0.005

Treat them as starting values, not universal choices. Run a grid of plausible
weights:

.. code-block:: pycon

   >>> scenarios = [
   ...     (0.001, 0.0005),
   ...     (0.01, 0.005),
   ...     (0.05, 0.02),
   ... ]
   >>> len(scenarios)
   3
   >>> scenarios[0]
   (0.001, 0.0005)

For each scenario, retain total loss, response residuals, roughness measures,
section differences, and target stability. The reported convergence curve
contains total loss, not separate data and regularization histories, so
additional diagnostics may require calculation from outputs or backend
instrumentation.

Avoid choosing weights solely for a visually smooth section. Excessive lateral
smoothing can smear faults, isolated conductors, or station-specific problems.
Insufficient smoothing can fit noise with alternating layers.

The next controlled example isolates the geometry of the two penalties. It
solves a quadratic denoising analogue with the same vertical and lateral
first-difference operators; it does **not** claim to be an electromagnetic
inversion benchmark. That separation is useful because it shows what each
regularizer is capable of suppressing before forward-physics complexity is
introduced.

.. code-dropdown:: ../../../scripts/generate_ai_inversion_figures.py
   :language: python
   :pyobject: make_pinn2d_regularization_anatomy
   :linenos:
   :title: View regularization-anatomy source code

.. figure:: ../../images/user_guide/ai_inversion/pinn2d_regularization_anatomy.png
   :alt: Controlled comparison of vertical, lateral, and balanced smoothing
   :align: center
   :width: 98%

   Vertical smoothing blends layer boundaries within each station but leaves
   lateral noise; lateral smoothing preserves sharper vertical changes while
   spreading anomalies along the profile. Balanced smoothing suppresses both
   kinds of roughness but rounds the known conductor and resistor boundaries.
   The trade-off panel confirms that roughness reduction is purchased with
   departure from the data-fit proxy. In a real inversion the selected point
   must also pass response reconstruction and target-stability tests.

8. Select optimizer controls
----------------------------

``epochs``
   Maximum Adam iterations, default 300.

``lr``
   Adam learning rate, default ``1e-2``.

``device``
   PyTorch/TensorFlow device resolved through the active backend.

The current high-level ``fit()`` does not expose early stopping, validation
data, or learning-rate scheduling. Gradient clipping is active inside both
backends at norm 5, but its threshold is not a public option. The implementation
runs the requested optimization iterations through the backend kernel. Monitor
the curve and run repeat configurations rather than assuming the final epoch
is optimal.

Unless a hybrid workflow supplies an initial model to the lower-level kernel,
all stations and layers start at the global mean observed
:math:`\log_{10}\rho_a`; each finite thickness starts at
:math:`\max(d_{max}/L,1)` m. This laterally uniform initialization is another
prior. Repeated runs from the same inputs are not a meaningful initialization
ensemble unless initialization is deliberately changed through a supported
workflow.

A large learning rate can oscillate or diverge; a very small rate may appear
stable without reaching an adequate fit. Compare final sections across epochs
and learning rates.

9. Run a baseline inversion
----------------------------

.. code-block:: pycon

   >>> from pycsamt.ai.inversion import PINNInverter2D
   >>>
   >>> inversion = PINNInverter2D(  # doctest: +SKIP
   ...     sites,
   ...     n_layers=10,
   ...     depth_max=2000.0,
   ...     n_freqs=32,
   ...     mode="te",
   ...     smoothness_weight=0.01,
   ...     lateral_weight=0.005,
   ...     epochs=300,
   ...     lr=1e-2,
   ...     comp_te="xy",
   ...     comp_tm="yx",
   ...     device=None,
   ...     verbose=0,
   ... )
   >>> inversion.fit(verbose=True, log_every=25)  # doctest: +SKIP
   >>> print(inversion)  # doctest: +SKIP
   >>> print(inversion.stations)  # doctest: +SKIP
   >>> print(inversion.n_sites)  # doctest: +SKIP

The constructor performs data extraction immediately and can raise before
``fit()`` when no valid observations survive. The deep-learning backend is
required when fitting.

Executed WILLY smoke test
~~~~~~~~~~~~~~~~~~~~~~~~~

The documentation generator executed a deliberately short CPU run on the 28
EDI files in ``data/AMT/WILLY_data/L18PLT`` using eight layers, 24 common
frequencies, TE/``xy``, 2 km configured depth, 20 epochs, and the constructor's
default-scale learning rate of :math:`10^{-2}`, with the default error
weighting. The audit printed by the generator is:

.. code-block:: text

   stations=28
   section_shape=(8, 28)
   thickness_shape=(7, 28)
   loss_first=0.790696
   loss_final=0.583279
   minimum_loss=0.583279 at epoch 20
   log10_apparent_resistivity_RMSE=0.724132
   phase_RMSE_deg=39.807929
   normalized_RMS=14.257329
   finite_residual_rows=1484 of 1484

The objective decreases at every epoch and reaches its minimum at the last
one, so the optimization is behaving; it has simply not finished. Twenty
epochs leave the response far from the data: a phase misfit of about
:math:`40^\circ` and a normalized RMS of 14, against about one for a model that
fits the data to their errors. The colors below are therefore not WILLY
geology. They are kept because a short run is the right way to check the
diagnostics and the topographic display before committing to a long one.

.. figure:: ../../images/user_guide/ai_inversion/pinn2d_willy_topography_audit.png
   :alt: Decreasing WILLY PINN2D loss over 20 epochs, a flat depth section, and
         the same section draped below station elevations.
   :align: center
   :width: 100%

   Executed WILLY L18 smoke-test audit.  The middle and right panels contain
   the same resistivity values; only their vertical coordinates differ.  The
   title records that the model has not converged, so that the terrain
   rendering cannot be mistaken for a validated inversion result.

The complete executed plotting and audit code is available without interrupting
the interpretation flow:

.. code-dropdown:: ../../../scripts/generate_ai_inversion_figures.py
   :language: python
   :pyobject: make_pinn2d_willy_topography_audit
   :linenos:
   :title: View executed WILLY PINN 2-D audit source code

The misfit numbers outweigh the visual appeal of the section; terrain
following does not reduce a large phase residual. A scientific run needs many
more epochs, a check that the loss has levelled off, a normalized RMS near one
or an explanation of why it cannot be reached (for instance 2-D or 3-D effects
that layered columns cannot fit), and an independent response check.

10. Extract resistivity and thickness
-------------------------------------

.. code-block:: pycon

   >>> import numpy as np
   >>> log10_rho = np.ones((4, 3)) * 2.0
   >>> rho_ohm_m = 10.0 ** log10_rho
   >>> thickness_m = np.array([
   ...     [50.0, 60.0, 55.0],
   ...     [100.0, 120.0, 110.0],
   ...     [200.0, 240.0, 220.0],
   ... ])
   >>> print(log10_rho.shape)
   (4, 3)
   >>> print(thickness_m.shape)
   (3, 3)

For a fitted inverter, use the public section methods:

.. code-block:: pycon

   >>> log10_rho = inversion.resistivity_section(as_log10=True)  # doctest: +SKIP
   >>> rho_ohm_m = inversion.resistivity_section(as_log10=False)  # doctest: +SKIP
   >>> thickness_m = inversion.thickness_section()  # doctest: +SKIP

Build interface depths per station from cumulative thickness:

.. code-block:: pycon

   >>> interface_depth_m = np.cumsum(thickness_m, axis=0)
   >>> print(interface_depth_m.shape)
   (3, 3)
   >>> print(interface_depth_m[:, 0].astype(int).tolist())
   [50, 150, 350]
   >>> assert np.all(np.isfinite(rho_ohm_m))
   >>> assert np.all(rho_ohm_m > 0)
   >>> assert np.all(np.isfinite(thickness_m))
   >>> assert np.all(thickness_m > 0)

Check predictions against explicit parameter bounds used in project scenarios.
The optimizer's positivity through log representation does not guarantee
geological plausibility.

11. Review convergence
----------------------

.. code-block:: pycon

   >>> curve = inversion.convergence_curve()  # doctest: +SKIP
   >>> print(curve.tail())  # doctest: +SKIP

The returned pandas DataFrame contains ``epoch`` and total ``loss``.

Review:

* initial reduction rate;
* late oscillation or divergence;
* whether loss is still decreasing strongly at the final epoch;
* sensitivity to learning rate;
* repeatability across backend/device and repeated runs;
* whether lower loss corresponds to better response residuals and stable
  structure.

There is no separate validation loss because the optimization is
observation-specific rather than supervised dataset training. Overfitting can
still occur by fitting noise with an overly flexible or weakly regularized
model.

12. Review residuals
--------------------

.. code-block:: pycon

   >>> residuals = inversion.residuals()  # doctest: +SKIP
   >>> residuals["log_rho_residual"] = (  # doctest: +SKIP
   ...     np.log10(residuals["rho_pred"])
   ...     - np.log10(residuals["rho_obs"])
   ... )
   >>> residuals["phase_residual_deg"] = (  # doctest: +SKIP
   ...     residuals["phase_pred"] - residuals["phase_obs"]
   ... )
   >>> summary = residuals.groupby("station").agg(  # doctest: +SKIP
   ...     rho_rms=("log_rho_residual",
   ...              lambda values: float(np.sqrt(np.nanmean(values**2)))),
   ...     phase_rms_deg=("phase_residual_deg",
   ...                    lambda values: float(np.sqrt(np.nanmean(values**2)))),
   ... )
   >>> print(summary)  # doctest: +SKIP

The residual table uses each station's original frequencies, not only the
common optimization grid.

.. warning::

   For ``mode="both"``, the optimizer fits averaged TE/TM observations, while
   ``residuals()`` selects TE observations for its reported observed columns.
   The diagnostic therefore does not directly report residuals against the
   averaged data used in optimization. Run TE and TM separately or construct a
   custom audited residual table for the averaged mode.

Also verify the shapes/components returned by the forward response in the
installed version. A single aggregate RMS can hide station-, frequency-, or
mode-dependent mismatch.

13. Weight data by errors
-------------------------

The data term of :eq:`eq-pinn2d-data-loss` weights each residual by the
inverse variance of its datum (:eq:`eq-pinn2d-weights`). Field data rarely
have uniform quality: on the 21 Broken Hill stations distributed with
pyCSAMT the median impedance error is 0.7 %, but the errors grow at the
longest periods, where the transfer-function estimates are noisier. The example
below fits the TE apparent resistivity and phase twice, with error weights and
with uniform weights. The stations form an areal array, not a profile, so the
lateral weight is set to zero and every station is an independent 1-D column.

.. code-block:: pycon

   >>> import numpy as np
   >>> import torch
   >>> from pycsamt.ai.inversion import PINNInverter2D
   >>>
   >>> edis = "data/MT/broken-hill/edis"
   >>> runs = {}
   >>> for weighting in ("errors", "uniform"):
   ...     _ = torch.manual_seed(0)
   ...     runs[weighting] = PINNInverter2D(
   ...         edis, n_layers=12, depth_max=20000.0, n_freqs=32, mode="te",
   ...         lateral_weight=0.0, epochs=600, lr=2e-2, device="cpu",
   ...         weighting=weighting,
   ...     ).fit(verbose=False)
   ...
   >>> w_rho, w_phase = runs["errors"].data_weights()
   >>> valid = w_rho > 0
   >>> print(f"{valid.sum()} data on a {w_rho.shape} grid")
   635 data on a (21, 32) grid
   >>> print(f"rho weights {w_rho[valid].min():.3f} to {w_rho[valid].max():.2f}")
   rho weights 0.016 to 1.20
   >>> print(f"phase weights {w_phase[valid].min():.3f} to "
   ...       f"{w_phase[valid].max():.2f}")
   phase weights 0.061 to 1.06

``data_weights()`` returns the weights used in the loss on the common
frequency grid (``frequencies``), with zeros where a station has no datum.
Above about 1 Hz the errors lie below the floors of 5 % in apparent
resistivity and :math:`3^\circ` in phase, so these data share the same weight.
At longer periods the propagated errors exceed the floors and the weights fall
to 0.016, about 1/75 of the full weight: such a datum enters the loss as if its
residual were nine times smaller.

``normalized_rms()`` measures the fit in the same units, with each residual
divided by its floored standard error. It is the statistic a weighted fit
should improve:

.. code-block:: pycon

   >>> for name, inv in runs.items():
   ...     print(f"{name:8s} normalized RMS {inv.normalized_rms():.2f}")
   ...
   errors   normalized RMS 2.61
   uniform  normalized RMS 2.71

Both values exceed one because the layered columns cannot reproduce the 2-D
and 3-D effects present in these data; the weighted fit is closer to the data
within their errors. The sections show where the weighting acts. The plotting
code resamples each station's layers onto a common depth axis:

.. code-block:: pycon

   >>> import matplotlib.pyplot as plt
   >>>
   >>> def depth_section(inv, depth):
   ...     section = inv.resistivity_section(as_log10=True)
   ...     thickness = inv.thickness_section()
   ...     out = np.empty((depth.size, section.shape[1]))
   ...     for s in range(section.shape[1]):
   ...         layer = np.searchsorted(np.cumsum(thickness[:, s]), depth,
   ...                                 side="right")
   ...         out[:, s] = section[np.clip(layer, 0, section.shape[0] - 1), s]
   ...     return out
   ...
   >>> depth = np.linspace(0.0, 20000.0, 401)
   >>> weighted = depth_section(runs["errors"], depth)
   >>> uniform = depth_section(runs["uniform"], depth)
   >>> freqs = runs["errors"].frequencies
   >>> stations = np.arange(1, w_rho.shape[0] + 1)
   >>> print("max |difference|", np.abs(weighted - uniform).max().round(2))
   max |difference| 1.35
   >>> fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))
   >>> image = axes[0].pcolormesh(stations, freqs, w_rho.T, shading="nearest",
   ...                            cmap="viridis", vmin=0.0, vmax=1.2)
   >>> _ = axes[0].set(yscale="log", xlabel="Station", ylabel="Frequency (Hz)",
   ...                 title=r"Weights $w^{\rho}$ (TE)")
   >>> _ = fig.colorbar(image, ax=axes[0], label="weight")
   >>> image = axes[1].pcolormesh(stations, depth / 1000.0, weighted,
   ...                            shading="nearest", cmap="turbo_r",
   ...                            vmin=0.0, vmax=4.0)
   >>> axes[1].invert_yaxis()
   >>> _ = axes[1].set(xlabel="Station", ylabel="Depth (km)",
   ...                 title="Error-weighted section")
   >>> _ = fig.colorbar(image, ax=axes[1], label=r"$\log_{10}\rho$ ($\Omega$ m)")
   >>> image = axes[2].pcolormesh(stations, depth / 1000.0, weighted - uniform,
   ...                            shading="nearest", cmap="RdBu_r",
   ...                            vmin=-1.0, vmax=1.0)
   >>> axes[2].invert_yaxis()
   >>> _ = axes[2].set(xlabel="Station", ylabel="Depth (km)",
   ...                 title="Weighted minus uniform")
   >>> _ = fig.colorbar(image, ax=axes[2], label=r"$\Delta\log_{10}\rho$")
   >>> fig.tight_layout()
   >>> fig.savefig("pinn2d_error_weighting.png", dpi=150)

.. figure:: ../../images/user_guide/ai_inversion/pinn2d_error_weighting.png
   :alt: Weight map of the Broken Hill TE data, the error-weighted section and
         its difference from the uniformly weighted section.
   :align: center
   :width: 100%

   Broken Hill, TE mode. Left: weights :math:`w^{\rho}` on the common grid;
   the dark band below about 1 Hz marks data whose errors exceed the floor,
   and the bottom row has no data. Centre: error-weighted 1-D columns.
   Right: weighted minus uniformly weighted section.

The two sections agree closely in the upper part, which the well-determined
high-frequency data control. The largest differences, up to 1.35 in
:math:`\log_{10}\rho`, lie mostly at depth, which the down-weighted
long-period data constrain. Uniform weighting remains available with
``weighting="uniform"``; data with equal errors give the same loss either way.

14. Plot the section correctly
------------------------------

The section is defined by varying thicknesses, so ``imshow`` on layer index can
misrepresent depth. For a quick layer-index diagnostic:

.. code-block:: pycon

   >>> import matplotlib.pyplot as plt  # doctest: +SKIP
   >>>
   >>> fig, ax = plt.subplots(figsize=(10, 5))  # doctest: +SKIP
   >>> image = ax.imshow(  # doctest: +SKIP
   ...     log10_rho,
   ...     aspect="auto",
   ...     origin="upper",
   ...     interpolation="nearest",
   ... )
   >>> ax.set_xlabel("Station index")  # doctest: +SKIP
   >>> ax.set_ylabel("Layer index")  # doctest: +SKIP
   >>> fig.colorbar(image, ax=ax, label="log10 resistivity (ohm m)")  # doctest: +SKIP
   >>> fig.savefig(  # doctest: +SKIP
   ...     "review/pinn2d_layer_index.png",
   ...     dpi=200,
   ...     bbox_inches="tight",
   ... )

Label this explicitly as layer index. For a physical-depth section, resample
each layered model onto a common depth grid using its cumulative thicknesses,
then plot against reviewed profile distances. Preserve the original layered
outputs alongside any resampled image.

Do not connect layer boundaries as geological horizons without checking their
meaning and stability.

Add topography without changing the physics
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``PINNInverter2D`` does not accept elevation or a topographic mesh and its
station-wise MT recursion assumes a flat layered half-space.  Topography can be
added honestly to the *display* by converting depth below each station to
absolute elevation.  For station elevation :math:`e_s` and resampled depth
:math:`z_k`, plot the model at

.. math::
   :label: eq-pinn2d-topographic-coordinate

   y_{ks}=e_s-z_k.

Equation :eq:`eq-pinn2d-topographic-coordinate` drapes each column beneath its
surveyed surface.  It changes coordinates only: it does not introduce terrain
into :eq:`eq-pinn2d-data-loss`, alter electromagnetic boundary conditions, or
remove topographic distortion from the observations.

The WILLY EDI records expose coordinates as ``(latitude, longitude,
elevation)`` through each ``Site.coords`` tuple.  A minimal extraction is:

.. code-block:: pycon

   >>> import numpy as np
   >>> station_list = list(sites)  # doctest: +SKIP
   >>> elevation_m = np.array([s.coords[2] for s in station_list])  # doctest: +SKIP
   >>> print(float(elevation_m.min()), float(elevation_m.max()))  # doctest: +SKIP
   37.0 144.0
   >>> depth_m = np.linspace(0.0, 2000.0, 201)
   >>> plot_elevation_m = elevation_m[None, :] - depth_m[:, None]  # doctest: +SKIP
   >>> print(plot_elevation_m.shape)  # doctest: +SKIP
   (201, 28)

Compute profile chainage from projected survey coordinates when available. If
only latitude and longitude are available, use a documented geodesic distance
rather than treating angular degrees as metres. Preserve an undraped
depth-below-station panel beside the elevation panel, as in the figure, because
the former is the natural coordinate of the layered forward models.

Do not use vertical exaggeration for quantitative depth picking. If it is used
for presentation, label the factor prominently. Strong relief is also a reason
to compare against a solver whose forward mesh actually includes topography;
terrain draping alone is not a topographic correction.

15. Run TE/TM and regularization scenarios
------------------------------------------

A defensible study includes separate modes:

.. code-block:: pycon

   >>> results = {}  # doctest: +SKIP
   >>> for mode in ("te", "tm"):  # doctest: +SKIP
   ...     inv = PINNInverter2D(
   ...         sites,
   ...         n_layers=10,
   ...         depth_max=2000.0,
   ...         n_freqs=32,
   ...         mode=mode,
   ...         smoothness_weight=0.01,
   ...         lateral_weight=0.005,
   ...         epochs=300,
   ...         lr=1e-2,
   ...     ).fit(verbose=False)
   ...     results[mode] = {
   ...         "log10_rho": inv.resistivity_section(),
   ...         "thickness_m": inv.thickness_section(),
   ...         "residuals": inv.residuals(),
   ...     }

Compare:

* structures common to TE and TM;
* mode-specific conductive or resistive features;
* station and frequency residual patterns;
* boundary-depth differences;
* sensitivity to :math:`\lambda_z` and :math:`\lambda_x`;
* changes when suspicious stations or bands are excluded.

Large disagreement may indicate dimensionality, distortion, component quality,
or parameterization problems rather than a need to average modes.

16. Compare with 1-D and classical 2-D results
----------------------------------------------

The lateral weight should add demonstrable value over independent station
models. Compare against:

* :class:`pycsamt.ai.inversion.PINNInverter1D` at each station;
* a no/very-low lateral-weight scenario;
* a conventional layered 1-D inversion;
* Occam2D when a 2-D line assumption is appropriate;
* ModEM or MARE2DEM when geometry and resources justify them;
* boreholes and mapped geology.

Compare response fit using compatible error models. The PINN objective's phase
normalization and missing-value mask need not match the classical solver's RMS.
Do not rank methods by incomparable scalar values.

17. Use the PINN agent for orchestration
----------------------------------------

:class:`pycsamt.agents.PINNInversionAgent` wraps the workflow and returns an
:class:`pycsamt.agents.AgentResult`:

.. code-block:: pycon

   >>> from pycsamt.agents import PINNInversionAgent
   >>>
   >>> agent = PINNInversionAgent(  # doctest: +SKIP
   ...     dim=2,
   ...     n_layers=10,
   ...     depth_max=2000.0,
   ...     smoothness_weight=0.01,
   ...     lateral_weight=0.005,
   ...     epochs=300,
   ...     lr=1e-2,
   ...     solver="mt1d",
   ... )
   >>> result = agent.execute({  # doctest: +SKIP
   ...     "sites": sites,
   ...     "output_dir": "outputs/pinn2d/L18",
   ... })
   >>> if result.status == "failed":  # doctest: +SKIP
   ...     raise RuntimeError(result.error)
   >>> section = result["section"]  # doctest: +SKIP
   >>> loss_table = result.get("loss_df")  # doctest: +SKIP
   >>> residual_table = result.get("residuals_df")  # doctest: +SKIP

The agent is convenient for figures and standardized results, but inspect its
constructor mapping: the generic agent interface does not expose every
``PINNInverter2D`` option such as mode and component selection. Use the lower-
level class when those controls matter.

18. Consider hybrid 2-D refinement
----------------------------------

:class:`pycsamt.ai.inversion.HybridInverter2D` uses a fitted supervised
:class:`pycsamt.ai.inversion.EMInverter2D` to initialize the same joint physics
refinement:

.. code-block:: pycon

   >>> from pycsamt.ai.inversion import HybridInverter2D
   >>>
   >>> hybrid = HybridInverter2D(  # doctest: +SKIP
   ...     sites,
   ...     ai_inverter=fitted_ai_2d,
   ...     n_layers=10,
   ...     depth_max=2000.0,
   ...     n_freqs=32,
   ...     mode="te",
   ...     smoothness_weight=0.005,
   ...     lateral_weight=0.003,
   ...     epochs=150,
   ...     lr=5e-3,
   ... ).fit()
   >>> stage1 = hybrid.stage1_section()  # doctest: +SKIP
   >>> stage2 = hybrid.resistivity_section()  # doctest: +SKIP
   >>> residuals_stage1 = hybrid.residuals(stage=1)  # doctest: +SKIP
   >>> residuals_stage2 = hybrid.residuals(stage=2)  # doctest: +SKIP

The hybrid is justified only if Stage 2 improves response fit or scientific
stability without introducing unsupported structure. Preserve both stages.

``HybridInverter2D`` accepts an inverter object or a checkpoint path, and
``EMInverter2D`` inherits public ``save()``/``load()`` support from
:class:`pycsamt.ai.BaseEMNet`. Availability of those methods is not sufficient
validation: round-trip the exact checkpoint in the target environment and
compare Stage-1 predictions, normalization state, dimensions, and versions
before using it to initialize physics refinement.

19. Assess uncertainty
----------------------

``PINNInverter2D`` returns one optimized solution and a total loss history. It
does not itself return a posterior or calibrated interval.

Assess uncertainty with scenario ensembles:

* TE versus TM;
* layer count and ``depth_max``;
* vertical and lateral smoothness weights;
* learning rate and epochs;
* data masks and station exclusions;
* alternative initialization, including hybrid Stage 1;
* acceptable classical inversion configurations;
* data perturbations consistent with measurement errors.

Summarize model spread on a common physical depth grid and distinguish
optimizer variability from structural and data uncertainty. See
:doc:`uncertainty` for the wider framework.

For scenario set :math:`\mathcal{C}`, report spread in the same quantity used
for interpretation. For example, if :math:`u_c(z,x)` is the log-resistivity
section for scenario :math:`c`, a simple scenario standard deviation is

.. math::
   :label: eq-pinn2d-scenario-spread

   \sigma_u(z,x)
   =
   \sqrt{
      \frac{1}{|\mathcal{C}|-1}
      \sum_{c\in\mathcal{C}}
      \left(u_c(z,x)-\bar{u}(z,x)\right)^2
   }.

This is not a posterior distribution. It is a sensitivity diagnostic showing
where the interpretation depends on mode, regularization, layer count, data
masks, or optimizer settings.

20. Preserve a run record
-------------------------

.. code-block:: text

   pinn2d/L18_te_r001/
   ├── manifest.yml
   ├── input/
   │   ├── station_order.csv
   │   ├── qc_reference.yml
   │   └── frequency_coverage.csv
   ├── configuration/
   │   └── pinn2d.yml
   ├── outputs/
   │   ├── log10_resistivity.npy
   │   ├── thickness_m.npy
   │   ├── interface_depth_m.npy
   │   ├── convergence.csv
   │   └── residuals.csv
   ├── figures/
   └── review/
       ├── scenario_comparison.csv
       └── scientific_review.md

Record backend, device, software version, station order, modes/components,
frequency grid, layer/depth parameterization, weights, optimizer, epochs,
residual definitions, scenario set, classical comparison, reviewer, and
status.

Complete example
----------------

.. code-block:: pycon

   >>> from pathlib import Path  # doctest: +SKIP
   >>> import json  # doctest: +SKIP
   >>> import numpy as np  # doctest: +SKIP
   >>> from pycsamt.ai.inversion import PINNInverter2D  # doctest: +SKIP
   >>> from pycsamt.emtools import ensure_sites  # doctest: +SKIP
   >>>
   >>> output = Path("pinn2d/L18_te_r001")  # doctest: +SKIP
   >>> (output / "outputs").mkdir(parents=True, exist_ok=True)  # doctest: +SKIP
   >>> sites = ensure_sites(  # doctest: +SKIP
   ...     "data/AMT/WILLY_data/L18PLT",
   ...     recursive=True,
   ...     verbose=0,
   ... )
   >>> inversion = PINNInverter2D(  # doctest: +SKIP
   ...     sites,
   ...     n_layers=10,
   ...     depth_max=2000.0,
   ...     n_freqs=32,
   ...     mode="te",
   ...     smoothness_weight=0.01,
   ...     lateral_weight=0.005,
   ...     epochs=300,
   ...     lr=1e-2,
   ...     comp_te="xy",
   ...     comp_tm="yx",
   ...     verbose=0,
   ... ).fit(verbose=True, log_every=25)
   >>> log10_rho = inversion.resistivity_section()  # doctest: +SKIP
   >>> thickness_m = inversion.thickness_section()  # doctest: +SKIP
   >>> interface_depth_m = np.cumsum(thickness_m, axis=0)  # doctest: +SKIP
   >>> convergence = inversion.convergence_curve()  # doctest: +SKIP
   >>> residuals = inversion.residuals()  # doctest: +SKIP
   >>> np.save(output / "outputs" / "log10_resistivity.npy", log10_rho)  # doctest: +SKIP
   >>> np.save(output / "outputs" / "thickness_m.npy", thickness_m)  # doctest: +SKIP
   >>> np.save(output / "outputs" / "interface_depth_m.npy", interface_depth_m)  # doctest: +SKIP
   >>> convergence.to_csv(output / "outputs" / "convergence.csv", index=False)  # doctest: +SKIP
   >>> residuals.to_csv(output / "outputs" / "residuals.csv", index=False)  # doctest: +SKIP
   >>> manifest = {  # doctest: +SKIP
   ...     "workflow": "PINNInverter2D",
   ...     "physics": "per_station_mt1d_with_lateral_smoothing",
   ...     "mode": "te",
   ...     "component": "xy",
   ...     "stations": inversion.stations,
   ...     "n_layers": 10,
   ...     "depth_max_m": 2000.0,
   ...     "n_freqs": 32,
   ...     "smoothness_weight": 0.01,
   ...     "lateral_weight": 0.005,
   ...     "epochs": 300,
   ...     "learning_rate": 1e-2,
   ... }
   >>> (output / "manifest.json").write_text(  # doctest: +SKIP
   ...     json.dumps(manifest, indent=2),
   ...     encoding="utf-8",
   ... )

Review checklist
----------------

.. list-table::
   :header-rows: 1
   :widths: 31 69

   * - Check
     - Required evidence
   * - Pseudo-2-D scope is explicit
     - Per-station MT1D physics, lateral coupling, and missing full 2-D effects.
   * - Profile order is verified
     - Station names, chainage, coordinates, direction, gaps, and duplicates.
   * - Modes are defensible
     - Strike convention, TE/TM components, separate results, and any averaging.
   * - Frequency coverage is adequate
     - Valid cells by station, common grid, missingness, and supported depth.
   * - Parameterization is tested
     - Layers, depth, thickness stability, and interface-depth scenarios.
   * - Regularization is appraised
     - Vertical/lateral weight grid, roughness, response fit, and stable targets.
   * - Optimization converges
     - Loss curve, learning-rate/epoch sensitivity, repeats, and no divergence.
   * - Residuals are reviewed
     - Apparent resistivity and phase by station/frequency, not only one RMS.
   * - Baselines are included
     - Independent 1-D, classical 2-D/3-D where appropriate, and geology.
   * - Uncertainty is conditional
     - Data perturbation, configuration scenarios, initialization, and omitted
       physics.
   * - Run is reproducible
     - Input/QC IDs, order, configuration, arrays, backend, residuals, reviewer,
       and status.

Common mistakes
---------------

Avoid these errors:

* describing the workflow as a full numerical 2-D EM inversion;
* allowing arbitrary input order to define lateral neighbors;
* treating layer index as physical depth;
* calling ``depth_max`` the depth of investigation;
* selecting ``both`` mode without recognizing TE/TM averaging;
* assuming lateral smoothing accounts for irregular station spacing;
* selecting weights for visual smoothness alone;
* interpreting total loss as pure data misfit;
* reporting the ``both`` residual table as residuals against averaged inputs;
* comparing PINN loss directly with a differently weighted classical RMS;
* assuming a single optimized solution provides uncertainty;
* discarding thickness outputs when plotting resistivity;
* draping a section on elevation and claiming topography was included in the
  forward physics;
* treating the inherited Hybrid/EMInverter2D persistence API as evidence that
  an untested checkpoint will reproduce Stage 1.

Next steps
----------

Continue with:

* :doc:`validation` for acceptance and classical comparison;
* :doc:`uncertainty` for scenario and data-perturbation analysis;
* :doc:`inference` for distinctions between optimized and surrogate workflows;
* :doc:`agents` for PINN orchestration;
* :doc:`reporting` for pseudo-2-D provenance and deliverables;
* :doc:`../models/occam2d` for a classical smooth 2-D integration.
