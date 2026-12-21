"""Shared utilities for the FAROX25 analysis workflows."""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("farox25-fsc-analysis")
except PackageNotFoundError:  # pragma: no cover - source tree without installation
    __version__ = "0+unknown"

__all__ = ["__version__"]
