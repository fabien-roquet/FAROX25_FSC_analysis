"""Execute standalone analysis stages in a shared Python namespace."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any

from farox25_analysis.config import load_config
from farox25_analysis.paths import baseline_v4_enabled, project_root

STAGE_DIRECTORY = Path(__file__).with_name("stages")


def stage_path(name: str) -> Path:
    """Resolve a descriptive stage name to its source file."""
    preserved = project_root() / "reference/v4/stages" / f"{name}.py"
    if baseline_v4_enabled() and preserved.is_file():
        return preserved
    path = STAGE_DIRECTORY / f"{name}.py"
    if not path.is_file():
        raise FileNotFoundError(f"Unknown analysis stage: {name!r} ({path})")
    return path


def run_stages(stages: Iterable[str], initial: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Execute *stages* in order."""
    observations = load_config("observations")["analysis"]
    import cartopy

    cartopy.config["pre_existing_data_dir"] = project_root() / "data/cartopy"
    cartopy.config["data_dir"] = project_root() / "data/cartopy"
    namespace: dict[str, Any] = {
        "__name__": "__farox25_analysis_stage__",
        # Establishes the section-plot setup. Later transport stages
        # intentionally use their own 8x horizontal/vertical constants.
        "UPSAMPLE": 12,
        "UPSAMPLE_X": 8,
        "UPSAMPLE_Z": 8,
        "VELOCITY_UNCERTAINTY_MS": observations["velocity_uncertainty_m_s"],
        "HILIGHT_ISOPYCNAL": observations["sigma0_threshold_kg_m3"],
        "SIG_THRESHOLD": observations["sigma0_threshold_kg_m3"],
    }
    if initial:
        namespace.update(initial)

    for stage in stages:
        path = stage_path(stage)
        namespace["__file__"] = str(path)
        source = path.read_text()
        exec(compile(source, str(path), "exec"), namespace, namespace)
    return namespace
