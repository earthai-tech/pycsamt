# Author: LKouadio <etanoyau@gmail.com>
# License: LGPL-3.0

r"""
Interoperability with MTpy v2 transfer-function objects.

This module lets pyCSAMT consume and produce the station objects of
MTpy v2 (``mtpy-v2``) [1]_ so that a user can move between the
two libraries without writing intermediate files.

Two directions are supported:

* :func:`from_mtpy` converts an ``mtpy.MT`` station, a plain
  ``mt_metadata`` ``TF``, an ``mtpy.MTData`` container, an
  ``mtpy.MTCollection`` or a sequence of stations into a
  :class:`~pycsamt.site.base.Site` or
  :class:`~pycsamt.site.base.Sites`.
* :func:`to_mtpy` converts a ``Site`` into an ``mtpy.MT`` and a
  ``Sites`` (or a sequence of sites) into an ``mtpy.MTData``.

The conversion works on arrays, not files: frequency, impedance,
impedance error, tipper, tipper error, rotation angle and station
location are copied directly. It therefore does not depend on the
EDI writer or parser of either package.

MTpy is an optional dependency. :func:`is_mtpy_object` and
:func:`from_mtpy` never import it, because they only read attributes
of objects the caller already created. :func:`to_mtpy` imports
``mtpy`` lazily and raises :class:`ImportError` with installation
advice when it is missing (``pip install "pycsamt[mtpy]"``).

Notes
-----
Both packages store the impedance in the practical field units of
the EDI convention, :math:`[\mathrm{mV\,km^{-1}\,nT^{-1}}]`, with the
same :math:`e^{+i\omega t}` phase convention, so apparent resistivity

.. math::

    \rho_{a,ij} = \frac{0.2}{f}\,\lvert Z_{ij} \rvert^{2}

(:math:`\rho_a` in :math:`\Omega\,\mathrm{m}`, :math:`f` in Hz) and
phase :math:`\phi_{ij} = \arg Z_{ij}` agree without rescaling. An
MTpy object whose impedance is labelled in SI units (``"ohm"``) is
converted to field units with

.. math::

    Z_{\mathrm{field}} = \frac{Z_{\mathrm{SI}}}{\mu_0 \cdot 10^{3}},

where :math:`\mu_0 = 4\pi \times 10^{-7}\,\mathrm{H\,m^{-1}}` is
the magnetic permeability of free space.

MTpy writes an error of zero when no error estimate exists, whereas
pyCSAMT marks missing values with NaN. :func:`from_mtpy` therefore
maps zero errors to NaN element by element (a zero standard error is
unphysical) and drops an error array that is entirely missing. MTpy
also reads a frequency missing from the source file as all-zero
components, which :func:`from_mtpy` marks NaN. :func:`to_mtpy`
reverses both rules, so a round trip returns MTpy's own values.

References
----------
.. [1] Kirkby, A., Zhang, F., Peacock, J., Hassan, R., and Duan, J.:
   The MTPy software package for magnetotelluric data analysis and
   visualisation, Journal of Open Source Software, 4(37), 1358,
   https://doi.org/10.21105/joss.01358, 2019.
"""

from __future__ import annotations

import logging
from collections.abc import Iterable, Iterator, Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np

from ..core.base import TFBundle

if TYPE_CHECKING:  # pragma: no cover
    from ..site.base import Site, Sites

__all__ = [
    "from_mtpy",
    "is_mtpy_collection",
    "is_mtpy_object",
    "to_mtpy",
]

logger = logging.getLogger(__name__)

#: Top-level module names whose objects are treated as MTpy objects.
MTPY_MODULES: tuple[str, ...] = ("mtpy", "mt_metadata")

#: Conversion factor from SI impedance (ohm) to field units
#: (mV km^-1 nT^-1): Z_field = Z_SI / (mu0 * 1e3).
_OHM_TO_FIELD = 1.0 / (4.0e-4 * np.pi)

_COLLECTION_NAMES = frozenset({"MTData", "MTCollection"})


# ------------------------------------------------------------------
# Detection
# ------------------------------------------------------------------
def is_mtpy_object(obj: Any) -> bool:
    r"""
    Tell whether an object comes from MTpy v2 or ``mt_metadata``.

    The test inspects the defining module of each class in the
    method resolution order of ``type(obj)``, so it never imports
    MTpy and also recognises user subclasses of MTpy classes.

    Parameters
    ----------
    obj : Any
        Object to test.

    Returns
    -------
    bool
        ``True`` when any class of ``obj`` is defined in a module
        whose top-level package is ``mtpy`` or ``mt_metadata``.

    See Also
    --------
    is_mtpy_collection : Detect a multi-station MTpy container.
    from_mtpy : Convert MTpy objects to pyCSAMT sites.

    Examples
    --------
    >>> from pycsamt.transformers import is_mtpy_object
    >>> is_mtpy_object([1, 2, 3])
    False
    """
    for klass in type(obj).__mro__:
        root = (klass.__module__ or "").split(".", 1)[0]
        if root in MTPY_MODULES:
            return True
    return False


def is_mtpy_collection(obj: Any) -> bool:
    r"""
    Tell whether an object is a multi-station MTpy container.

    Parameters
    ----------
    obj : Any
        Object to test.

    Returns
    -------
    bool
        ``True`` for ``mtpy.MTData`` and ``mtpy.MTCollection``
        instances (or subclasses), ``False`` otherwise, including
        for a single ``mtpy.MT`` station.

    See Also
    --------
    is_mtpy_object : Detect any MTpy object.

    Examples
    --------
    >>> from pycsamt.transformers import is_mtpy_collection
    >>> is_mtpy_collection({"a": 1})
    False
    """
    if not is_mtpy_object(obj):
        return False
    names = {klass.__name__ for klass in type(obj).__mro__}
    return bool(names & _COLLECTION_NAMES)


# ------------------------------------------------------------------
# MTpy -> pyCSAMT
# ------------------------------------------------------------------
def from_mtpy(
    obj: Any,
    *,
    on_loss: str = "warn",
) -> Site | Sites:
    r"""
    Convert MTpy v2 objects to pyCSAMT sites.

    Parameters
    ----------
    obj : Any
        One of

        * an ``mtpy.MT`` station or an ``mt_metadata`` ``TF``,
          returned as a :class:`~pycsamt.site.base.Site`;
        * an ``mtpy.MTData`` or ``mtpy.MTCollection``, returned as
          :class:`~pycsamt.site.base.Sites` in the container's
          station order;
        * a non-string sequence of such stations, returned as
          ``Sites`` in input order.
    on_loss : {"warn", "raise", "ignore"}, default "warn"
        Policy used by pyCSAMT when a later EDI view of the site
        cannot represent some metadata. Passed to ``Site``.

    Returns
    -------
    Site or Sites
        A ``Site`` for one station, ``Sites`` otherwise. Each site
        is backed by a :class:`~pycsamt.emtf.document.EMTF`
        document (``site.backend == "xml"``); its EDI view is built
        on first access of ``site.edi``.

    Raises
    ------
    TypeError
        If ``obj`` is not an MTpy object or a sequence of MTpy
        stations.
    ValueError
        If a station has neither an impedance tensor nor a
        tipper, or its frequency vector is missing or does not
        match the array lengths.

    See Also
    --------
    to_mtpy : The inverse conversion.
    pycsamt.site.base.Site.from_mtpy : Method form for one station.
    pycsamt.site.base.Sites.from_mtpy : Method form for many.

    Notes
    -----
    Copied quantities: frequency (Hz), impedance ``(n, 2, 2)`` and
    its standard error, tipper ``(n, 1, 2)`` and its standard error,
    station name, survey identifier, latitude and longitude
    (decimal degrees), elevation (m), declination (degrees) and the
    impedance rotation angle (degrees, clockwise from north). The
    rotation angle is stored in ``tf.attrs["mtpy_rotation_angle"]``
    and, when it is the same at every frequency, in
    ``tf.azimuth``. The impedance values are not rotated.

    A station without a name (MTpy leaves ``station`` empty when the
    EDI ``DATAID`` is missing) is named after its source file, as
    pyCSAMT's EDI reader does, and otherwise ``MT001``, ``MT002``...
    by position. A frequency at which every impedance (or tipper)
    component is exactly zero is MTpy's reading of a missing value
    and becomes NaN. The input objects are never modified.

    Examples
    --------
    >>> from mtpy import MT  # doctest: +SKIP
    >>> from pycsamt.transformers import from_mtpy
    >>> mt = MT("kap103.edi")
    ... mt.read()  # doctest: +SKIP
    >>> site = from_mtpy(mt)  # doctest: +SKIP
    >>> site.name  # doctest: +SKIP
    'kap103'
    """
    from ..site.base import Sites

    if is_mtpy_collection(obj):
        stations = list(_iter_collection(obj))
        return Sites(
            [
                _station_to_site(st, on_loss, _default_name(i))
                for i, st in enumerate(stations)
            ],
            on_loss=on_loss,
        )
    if is_mtpy_object(obj):
        return _station_to_site(obj, on_loss)
    if isinstance(obj, Iterable) and not isinstance(obj, (str, bytes)):
        items = list(obj)
        foreign = [it for it in items if not is_mtpy_object(it)]
        bad = [type(it).__name__ for it in foreign]
        if bad or not items:
            raise TypeError(
                "from_mtpy expects MTpy objects; got "
                f"{bad or 'an empty sequence'}"
            )
        sites: list[Site] = []
        for it in items:
            if is_mtpy_collection(it):
                sites.extend(from_mtpy(it, on_loss=on_loss))
            else:
                default = _default_name(len(sites))
                sites.append(_station_to_site(it, on_loss, default))
        return Sites(sites, on_loss=on_loss)
    raise TypeError(
        "from_mtpy expects an mtpy MT, TF, MTData, MTCollection or "
        f"a sequence of stations; got {type(obj).__name__}"
    )


def _iter_collection(obj: Any) -> Iterator[Any]:
    """Yield the ``MT`` stations of an MTData or MTCollection."""
    is_tree = hasattr(obj, "station_paths")
    if hasattr(obj, "to_mt_data") and not is_tree:
        # MTCollection: materialise to MTData first.
        obj = obj.to_mt_data()
    if hasattr(obj, "station_paths"):
        # mtpy >= 2.1: tree-backed MTData keyed by station path.
        paths = obj.station_paths
        paths = paths() if callable(paths) else paths
        for path in paths:
            yield obj.get_station(path, as_mt=True)
        return
    if hasattr(obj, "values"):
        # mtpy 2.0.x: MTData is an OrderedDict of MT objects.
        yield from obj.values()
        return
    name = type(obj).__name__
    raise TypeError(f"cannot enumerate stations of {name}")


def _default_name(index: int) -> str:
    """Name for an unnamed station, by its position (1-based)."""
    return f"MT{index + 1:03d}"


def _station_to_site(
    st: Any, on_loss: str, default_name: str | None = None
) -> Site:
    """Convert one MT/TF station to a pyCSAMT ``Site``."""
    from ..emtf.document import EMTF
    from ..metadata.site import LocationMeta, SiteMeta
    from ..site.base import Site

    freq = _station_frequency(st)
    z, z_err, rot = _station_impedance(st)
    tip, tip_err = _station_tipper(st)
    if z is None and tip is None:
        raise ValueError(
            f"MTpy station {getattr(st, 'station', '?')!r} has "
            "neither an impedance tensor nor a tipper"
        )
    for name, arr in (("impedance", z), ("tipper", tip)):
        if arr is not None and arr.shape[0] != freq.size:
            raise ValueError(
                f"{name} has {arr.shape[0]} frequencies but the "
                f"frequency vector has {freq.size}"
            )

    station = _station_name(st) or default_name
    survey = _clean_str(getattr(st, "survey", None))
    lat = _float_or_none(getattr(st, "latitude", None))
    lon = _float_or_none(getattr(st, "longitude", None))
    elev = _float_or_none(getattr(st, "elevation", None))
    decl = _declination(st)

    attrs: dict[str, Any] = {"source": "mtpy"}
    azimuth = None
    if rot is not None:
        attrs["mtpy_rotation_angle"] = rot.tolist()
        if rot.size and np.allclose(rot, rot[0], equal_nan=False):
            azimuth = float(rot[0])

    bundle = TFBundle(
        freq=freq,
        z=z,
        z_err=z_err,
        tipper=tip,
        tipper_err=tip_err,
        station=station,
        lat=lat,
        lon=lon,
        elev=elev,
        azimuth=azimuth,
        attrs=attrs,
    )
    doc = EMTF.from_bundle(bundle)
    doc.site = SiteMeta(
        survey=survey,
        site_id=station,
        location=LocationMeta(
            latitude=lat,
            longitude=lon,
            elevation=elev,
            declination=decl,
        ),
    )
    return Site(doc, on_loss=on_loss)


def _station_name(st: Any) -> str | None:
    """Return the station name, falling back to the file stem.

    MTpy leaves ``station`` empty when the EDI ``DATAID`` is missing
    or ``None``; pyCSAMT names such a site after its file, so the
    same rule keeps the two readers consistent and stations unique.
    """
    for value in (
        getattr(st, "station", None),
        getattr(st, "tf_id", None),
    ):
        name = _clean_str(value)
        if name and name.lower() not in ("none", "null"):
            return name
    fn = getattr(st, "fn", None)
    if fn:
        return Path(str(fn)).stem
    return None


def _station_frequency(st: Any) -> np.ndarray:
    """Return the station frequency vector in Hz, shape ``(n,)``."""
    freq = getattr(st, "frequency", None)
    if freq is None or np.size(freq) == 0:
        period = getattr(st, "period", None)
        if period is not None and np.size(period):
            freq = 1.0 / np.asarray(period, dtype=float)
    if freq is None or np.size(freq) == 0:
        raise ValueError(
            f"MTpy station {getattr(st, 'station', '?')!r} has no "
            "frequency vector"
        )
    return np.asarray(freq, dtype=float).reshape(-1)


def _station_impedance(
    st: Any,
) -> tuple[np.ndarray | None, np.ndarray | None, np.ndarray | None]:
    """Return impedance (field units), its error, rotation angle."""
    has = getattr(st, "has_impedance", None)
    if callable(has) and not has():
        return None, None, None
    zobj = getattr(st, "Z", None)
    if zobj is not None and getattr(zobj, "z", None) is not None:
        z = np.array(zobj.z, dtype=complex)
        err = getattr(zobj, "z_error", None)
        units = getattr(zobj, "units", None) or "mt"
        rot = getattr(zobj, "rotation_angle", None)
    else:
        # Plain mt_metadata TF: xarray views on the TF dataset.
        imp = getattr(st, "impedance", None)
        if imp is None:
            return None, None, None
        z = np.array(imp, dtype=complex)
        err = getattr(st, "impedance_error", None)
        units = getattr(st, "impedance_units", None) or "mt"
        rot = None
    if z.ndim != 3 or z.shape[1:] != (2, 2):
        msg = f"impedance must have shape (n, 2, 2); got {z.shape}"
        raise ValueError(msg)
    err_arr = None if err is None else np.asarray(err, dtype=float)
    if str(units).lower() in ("ohm", "ohms"):
        z = z * _OHM_TO_FIELD
        if err_arr is not None:
            err_arr = err_arr * _OHM_TO_FIELD
    err_arr = _drop_empty_error(err_arr, z.shape)
    _blank_empty_rows(z)
    rot_arr = None
    if rot is not None:
        rot_arr = np.broadcast_to(
            np.asarray(rot, dtype=float), (z.shape[0],)
        ).copy()
    return z, err_arr, rot_arr


def _station_tipper(
    st: Any,
) -> tuple[np.ndarray | None, np.ndarray | None]:
    """Return tipper ``(n, 1, 2)`` and its error, or ``None``."""
    has = getattr(st, "has_tipper", None)
    if callable(has) and not has():
        return None, None
    tobj = getattr(st, "Tipper", None)
    if tobj is not None and getattr(tobj, "tipper", None) is not None:
        tip = tobj.tipper
        err = getattr(tobj, "tipper_error", None)
    else:
        tip = getattr(st, "tipper", None)
        err = getattr(st, "tipper_error", None)
    if tip is None:
        return None, None
    tip = np.array(tip, dtype=complex).reshape(-1, 1, 2)
    if not np.any(np.nan_to_num(tip)):
        return None, None
    _blank_empty_rows(tip)
    err_arr = None
    if err is not None:
        err_arr = np.asarray(err, dtype=float).reshape(-1, 1, 2)
    return tip, _drop_empty_error(err_arr, tip.shape)


def _blank_empty_rows(arr: np.ndarray) -> None:
    """Set frequencies whose components are all exactly 0 to NaN.

    MTpy reads a frequency that is missing from the source file as
    zeros; a measured tensor is never zero in every component, so
    the row is marked missing the way pyCSAMT marks it (in place).
    """
    empty = np.all(arr == 0, axis=tuple(range(1, arr.ndim)))
    arr[empty] = complex(np.nan, np.nan)


def _drop_empty_error(
    err: np.ndarray | None, shape: tuple[int, ...]
) -> np.ndarray | None:
    """Map MTpy zero errors to NaN; ``None`` if all missing."""
    if err is None or err.size == 0:
        return None
    if err.shape != shape:
        msg = f"error shape {err.shape} != data shape {shape}"
        raise ValueError(msg)
    # A zero standard error is unphysical; MTpy writes 0 where the
    # estimate is missing, pyCSAMT writes NaN.
    err = np.where(err == 0.0, np.nan, err)
    if np.all(np.isnan(err)):
        return None
    return err


def _declination(st: Any) -> float | None:
    """Read the magnetic declination (degrees) when available."""
    try:
        value = st.station_metadata.location.declination.value
    except AttributeError:
        return None
    return _float_or_none(value)


def _float_or_none(value: Any) -> float | None:
    """Return a finite float or ``None``."""
    try:
        out = float(value)
    except (TypeError, ValueError):
        return None
    return out if np.isfinite(out) else None


def _clean_str(value: Any) -> str | None:
    """Return a stripped non-empty string or ``None``."""
    if value is None:
        return None
    text = str(value).strip()
    return text or None


# ------------------------------------------------------------------
# pyCSAMT -> MTpy
# ------------------------------------------------------------------
def to_mtpy(obj: Any, *, survey: str | None = None) -> Any:
    r"""
    Convert pyCSAMT sites to MTpy v2 objects.

    Parameters
    ----------
    obj : Site, Sites or sequence of Site
        Sites to convert. Anything accepted by
        :func:`pycsamt.site.base.to_sites` (paths, ``EDIFile``,
        ``EDICollection``) is also accepted and returns
        ``MTData`` unless it resolves to a single ``Site``.
    survey : str, optional
        Survey identifier written on every station. When ``None``
        the site's own survey (``site.site_meta.survey``) is used,
        and MTpy's default otherwise.

    Returns
    -------
    mtpy.MT or mtpy.MTData
        An ``MT`` for one ``Site``, an ``MTData`` otherwise. The
        impedance is written in field units (``units="mt"``).
        NaN errors, and frequencies whose components are all NaN,
        are written as zero, MTpy's marker for a missing value.

    Raises
    ------
    ImportError
        If MTpy v2 is not installed.
    ValueError
        If a site has no frequency vector or neither impedance
        nor tipper data.

    See Also
    --------
    from_mtpy : The inverse conversion.

    Examples
    --------
    >>> from pycsamt.site.base import Site
    >>> from pycsamt.transformers import to_mtpy
    >>> mt = to_mtpy(Site("kap103.edi"))  # doctest: +SKIP
    >>> mt.Z.resistivity.shape  # doctest: +SKIP
    (20, 2, 2)
    """
    from ..site.base import Site, Sites, to_sites

    _require_mtpy()
    if isinstance(obj, Site):
        return _site_to_mt(obj, survey)
    if not isinstance(obj, Sites):
        if (
            isinstance(obj, Sequence)
            and not isinstance(obj, (str, bytes))
            and all(isinstance(it, Site) for it in obj)
        ):
            obj = Sites(list(obj))
        else:
            obj = to_sites(obj)
    return _mts_to_mtdata([_site_to_mt(site, survey) for site in obj])


def _require_mtpy() -> None:
    """Import mtpy or raise a helpful ImportError."""
    try:
        import mtpy  # noqa: F401
    except ImportError as exc:  # pragma: no cover - env dependent
        raise ImportError(
            "to_mtpy requires MTpy v2. Install it with "
            "'pip install \"pycsamt[mtpy]\"' or "
            "'pip install mtpy-v2'."
        ) from exc


def _site_to_mt(site: Site, survey: str | None) -> Any:
    """Build one ``mtpy.MT`` from a pyCSAMT ``Site``."""
    from mtpy import MT
    from mtpy.core.transfer_function.tipper import Tipper
    from mtpy.core.transfer_function.z import Z

    freq = site.freq
    if freq is None or np.size(freq) == 0:
        raise ValueError(f"site {site.name!r} has no frequencies")
    freq = np.asarray(freq, dtype=float).reshape(-1)
    z = site.z
    tip = site.tipper
    if z is None and tip is None:
        raise ValueError(
            f"site {site.name!r} has neither impedance nor tipper"
        )

    mt = MT()
    if site.name:
        mt.station = site.name
    sv = survey or _site_survey(site)
    if sv:
        mt.survey = sv
    lat, lon, elev = _site_coords(site)
    if lat is not None:
        mt.latitude = lat
    if lon is not None:
        mt.longitude = lon
    if elev is not None:
        mt.elevation = elev

    if z is not None:
        z = _zero_missing_rows(z)
        mt.Z = Z(
            z=z,
            z_error=_error_for_mtpy(site.z_err, z.shape),
            frequency=freq,
            units="mt",
        )
        rot = _site_rotation(site, freq.size)
        if rot is not None:
            mt.Z.rotation_angle = rot
    if tip is not None:
        tip = _zero_missing_rows(np.reshape(tip, (-1, 1, 2)))
        if np.any(tip):
            mt.Tipper = Tipper(
                tipper=tip,
                tipper_error=_error_for_mtpy(
                    _site_tipper_err(site), tip.shape
                ),
                frequency=freq,
            )
    return mt


def _zero_missing_rows(arr: Any) -> np.ndarray:
    """Copy ``arr`` with all-NaN frequencies written as MTpy zeros.

    The inverse of :func:`_blank_empty_rows`; isolated NaN
    components inside an otherwise valid frequency are kept.
    """
    out = np.array(arr, dtype=complex)
    missing = np.all(np.isnan(out), axis=tuple(range(1, out.ndim)))
    out[missing] = 0.0
    return out


def _error_for_mtpy(err: Any, shape: tuple[int, ...]) -> np.ndarray:
    """Map pyCSAMT NaN/missing errors to MTpy's zero marker."""
    if err is None:
        return np.zeros(shape, dtype=float)
    arr = np.asarray(err, dtype=float).reshape(shape)
    return np.nan_to_num(arr, nan=0.0, posinf=0.0, neginf=0.0)


def _site_tipper_err(site: Site) -> Any:
    """Return the tipper standard error of a site, if any."""
    tf = getattr(site, "tf", None)
    return None if tf is None else getattr(tf, "tipper_err", None)


def _site_survey(site: Site) -> str | None:
    """Return the survey identifier recorded on a site."""
    try:
        meta = site.site_meta
    except Exception:  # noqa: BLE001 - metadata view is optional
        logger.debug("no site metadata for %s", site.name)
        return None
    return _clean_str(getattr(meta, "survey", None))


def _site_coords(
    site: Site,
) -> tuple[float | None, float | None, float | None]:
    """Return (lat, lon, elev) of a site, ``None`` when unknown."""
    coords = getattr(site, "coords", None) or (None, None, None)
    lat, lon, elev = (list(coords) + [None, None, None])[:3]
    return (
        _float_or_none(lat),
        _float_or_none(lon),
        _float_or_none(elev),
    )


def _site_rotation(site: Site, n: int) -> np.ndarray | None:
    """Return a per-frequency rotation angle (degrees) or None."""
    tf = getattr(site, "tf", None)
    attrs = getattr(tf, "attrs", None) or {}
    rot = attrs.get("mtpy_rotation_angle")
    if rot is None:
        rot = getattr(tf, "azimuth", None)
    if rot is None:
        return None
    arr = np.asarray(rot, dtype=float).reshape(-1)
    if arr.size == 1:
        arr = np.full(n, float(arr[0]))
    if arr.size != n:
        logger.debug("rotation length %d != %d; dropped", arr.size, n)
        return None
    return arr


def _mts_to_mtdata(mts: list[Any]) -> Any:
    """Collect ``MT`` objects in an ``MTData`` container."""
    from mtpy.core import MTData

    if hasattr(MTData, "add_station"):
        md = MTData()
        if mts:
            md.add_station(mts)
        return md
    return MTData(mt_list=mts)  # pragma: no cover - mtpy 2.0.x
