"""Runtime switches for the command-line analysis workflows."""

from __future__ import annotations

import os
from collections.abc import Iterable
from pathlib import Path

ENATL_ALLOW_COMPUTE_ENV = "FAROX_ENATL_ALLOW_COMPUTE"
ENATL_FORCE_RECOMPUTE_ENV = "FAROX_ENATL_FORCE_RECOMPUTE"
_TRUE_VALUES = {"1", "true", "yes", "on"}


def _enabled(name: str) -> bool:
    return os.environ.get(name, "").strip().lower() in _TRUE_VALUES


def enatl_heavy_processing_enabled() -> bool:
    """Whether the current process is explicitly allowed to read all daily files."""
    return _enabled(ENATL_ALLOW_COMPUTE_ENV)


def enatl_force_recompute_enabled() -> bool:
    """Whether existing eNATL60 intermediates should be replaced."""
    return _enabled(ENATL_FORCE_RECOMPUTE_ENV)


def require_enatl_processing(paths: Iterable[Path], product: str) -> None:
    """Prevent an ordinary figure rerun from starting expensive processing."""
    missing = [Path(path) for path in paths if not Path(path).is_file()]
    if not missing or enatl_heavy_processing_enabled():
        return
    names = ", ".join(path.name for path in missing)
    raise FileNotFoundError(
        f"Missing cached {product}: {names}. Run `uv run python "
        "scripts/process_enatl60.py` first. Heavy eNATL60 processing is disabled "
        "during ordinary figure and table builds."
    )
