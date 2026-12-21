"""Stable section identifiers and manuscript-facing display names."""

from __future__ import annotations

from collections.abc import Iterable

from .config import load_config

_CRUISE_CONFIG = load_config("observations")["cruise"]

SECTION_IDS = tuple(_CRUISE_CONFIG["sections"])
SECTION_LABELS = dict(_CRUISE_CONFIG["section_labels"])
SECTION_STATION_PLAN = dict(_CRUISE_CONFIG["section_station_plan"])


def section_label(section_id: str) -> str:
    """Return the confirmed manuscript label for an internal section ID."""
    try:
        return SECTION_LABELS[section_id]
    except KeyError as exc:
        raise KeyError(f"Unknown FAROX25 section identifier: {section_id!r}") from exc


def section_labels(section_ids: Iterable[str]) -> list[str]:
    """Return confirmed manuscript labels in the supplied section order."""
    return [section_label(section_id) for section_id in section_ids]


def station_numbers_west_to_east(section_id: str, count: int) -> list[int]:
    """Return chronological FAROX25 cast numbers in geographic plot order."""
    try:
        plan = SECTION_STATION_PLAN[section_id]
    except KeyError as exc:
        raise KeyError(f"No station plan for section: {section_id!r}") from exc
    start = int(plan["start"])
    end = int(plan["end"])
    expected = end - start + 1
    if count != expected:
        raise ValueError(
            f"{section_id} contains {count} casts; cruise plan expects {expected} ({start}-{end})."
        )
    numbers = list(range(start, end + 1))
    if str(plan["direction"]).upper() == "E2W":
        numbers.reverse()
    return numbers


def reach_label(upstream_id: str, downstream_id: str, separator: str = " → ") -> str:
    """Return a display label for a reach bounded by two sections."""
    return f"{section_label(upstream_id)}{separator}{section_label(downstream_id)}"
