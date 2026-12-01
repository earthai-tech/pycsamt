"""Coordinate systems, spatial corrections, GIS constants, and map
utilities.

The most used coordinate helpers are available here and loaded on
first access, so importing :mod:`pycsamt.gis` stays cheap and does
not pull in GDAL or pyproj until a helper is used.

Examples
--------
>>> from pycsamt.gis import dms_to_decimal
>>> dms_to_decimal("-31:58:27.4")
-31.974277777777775
"""

from __future__ import annotations

from importlib import import_module
from typing import TYPE_CHECKING, Any

__all__ = [
    "calculate_azimuth",
    "compare_crs",
    "convert_position_float2str",
    "convert_position_str2float",
    "correct_profile_projection",
    "decimal_to_dms",
    "dms_to_decimal",
    "embed_station_coordinates",
    "get_epsg",
    "get_utm_zone",
    "ll_to_utm",
    "project_point_ll2utm",
    "project_point_utm2ll",
    "read_station_table",
    "to_ll",
    "to_utm",
    "to_wgs84",
    "utm_to_ll",
    "utm_zone_to_epsg",
]

_EXPORTS = {name: "utils" for name in __all__}
_EXPORTS["correct_profile_projection"] = "coord_correction"
for _name in (
    "compare_crs",
    "embed_station_coordinates",
    "read_station_table",
    "to_wgs84",
):
    _EXPORTS[_name] = "stations"

if TYPE_CHECKING:  # pragma: no cover
    from .coord_correction import correct_profile_projection
    from .stations import (
        compare_crs,
        embed_station_coordinates,
        read_station_table,
        to_wgs84,
    )
    from .utils import (
        calculate_azimuth,
        convert_position_float2str,
        convert_position_str2float,
        decimal_to_dms,
        dms_to_decimal,
        get_epsg,
        get_utm_zone,
        ll_to_utm,
        project_point_ll2utm,
        project_point_utm2ll,
        to_ll,
        to_utm,
        utm_to_ll,
        utm_zone_to_epsg,
    )


def __getattr__(name: str) -> Any:
    if name in _EXPORTS:
        value = getattr(
            import_module(f".{_EXPORTS[name]}", __name__), name
        )
        globals()[name] = value
        return value
    raise AttributeError(
        f"module {__name__!r} has no attribute {name!r}"
    )


def __dir__() -> list[str]:
    return sorted(set(globals()) | set(__all__))
