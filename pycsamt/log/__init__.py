"""Logging configuration and named loggers for pyCSAMT.

The helpers are loaded on first access, so importing
:mod:`pycsamt.log` does not configure logging by itself.

Examples
--------
>>> from pycsamt.log import get_logger
>>> get_logger("pycsamt.demo").name
'pycsamt.demo'
"""

from __future__ import annotations

from importlib import import_module
from typing import TYPE_CHECKING, Any

__all__ = [
    "configure_logging",
    "enable_console_logging",
    "get_logger",
]

_EXPORTS = {name: "logger" for name in __all__}

if TYPE_CHECKING:  # pragma: no cover
    from .logger import (
        configure_logging,
        enable_console_logging,
        get_logger,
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
