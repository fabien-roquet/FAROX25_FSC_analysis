"""Portable project, data, and generated-artifact paths."""

from __future__ import annotations

import os
import tomllib
from pathlib import Path


def project_root() -> Path:
    """Return the repository root, allowing an explicit environment override."""
    override = os.environ.get("FAROX_PROJECT_ROOT")
    if override:
        return Path(override).expanduser().resolve()
    return Path(__file__).resolve().parents[2]


def baseline_v4_enabled() -> bool:
    """Select the preserved v4 inputs and methods for a historical rebuild."""
    return os.environ.get("FAROX_BASELINE_V4") == "1"


def released_input_path(relative: str) -> Path:
    """Resolve a released input, using a preserved v4 copy when requested."""
    preserved = project_root() / "reference/v4" / relative
    if baseline_v4_enabled() and preserved.is_file():
        return preserved
    return project_root() / relative


def observation_data_dir() -> Path:
    """Return the observational data snapshot directory."""
    override = os.environ.get("FAROX_DATA_DIR")
    if override:
        return Path(override).expanduser().resolve()
    return project_root() / "data" / "raw"


def artifact_dir() -> Path:
    """Return the common root for generated analysis artifacts.

    ``FAROX_OUTPUT_DIR`` may point at an alternate build directory. Relative
    overrides are resolved from the project root.
    """
    configured = Path(os.environ.get("FAROX_OUTPUT_DIR", "outputs")).expanduser()
    if configured.is_absolute():
        return configured
    return project_root() / configured


def enatl_data_dir() -> Path:
    """Return the eNATL60 directory configured in ``configs/enatl.toml``.

    Relative paths are resolved from the repository root. The default is the
    ignored ``data/enatl60`` symbolic link.
    """
    override = os.environ.get("FAROX_ENATL_DATA_DIR")
    if override:
        return Path(override).expanduser().resolve()
    config_file = project_root() / "configs" / "enatl.toml"
    with config_file.open("rb") as stream:
        configured = Path(tomllib.load(stream)["data"]["path"]).expanduser()
    if configured.is_absolute():
        return configured
    return project_root() / configured


def vmp_data_dir() -> Path:
    """Return the external ODAS-converted VMP data directory.

    ``FAROX_VMP_DATA_DIR`` takes precedence over ``data.path`` in
    ``configs/vmp.toml``. Relative configured paths are resolved from the
    repository root.
    """
    override = os.environ.get("FAROX_VMP_DATA_DIR")
    if override:
        return Path(override).expanduser().resolve()

    config_file = project_root() / "configs" / "vmp.toml"
    with config_file.open("rb") as stream:
        configured = Path(tomllib.load(stream)["data"]["path"]).expanduser()
    if configured.is_absolute():
        return configured
    return project_root() / configured


def data_path(*parts: str) -> Path:
    """Build a path below the observational data directory."""
    preserved = project_root().joinpath("reference/v4/data/raw", *parts)
    if baseline_v4_enabled() and preserved.is_file():
        return preserved
    return observation_data_dir().joinpath(*parts)


def figure_path(filename: str) -> Path:
    """Resolve a staging panel or an explicitly requested diagnostic image."""
    target = os.environ.get("FAROX_BUILD_TARGET")
    panel = os.environ.get("FAROX_BUILD_PANEL")
    if target and filename == panel:
        directory = artifact_dir() / ".work" / "figures"
    else:
        directory = artifact_dir() / "diagnostics" / "figures"
    directory.mkdir(parents=True, exist_ok=True)
    return directory / filename


def table_path(filename: str) -> Path:
    """Resolve an internal calculation table, separate from manuscript exports."""
    directory = artifact_dir() / ".work" / "tables"
    directory.mkdir(parents=True, exist_ok=True)
    return directory / filename


def manuscript_table_path(filename: str) -> Path:
    """Resolve one of the deliberately small set of final manuscript tables."""
    directory = artifact_dir() / "tables"
    directory.mkdir(parents=True, exist_ok=True)
    return directory / filename


def diagnostics_enabled() -> bool:
    """Whether additional diagnostic exports were explicitly requested."""
    return os.environ.get("FAROX_DIAGNOSTICS") == "1"


def cache_path(filename: str) -> Path:
    """Resolve the released model intermediates independently of figure outputs."""
    directory = Path(os.environ.get("FAROX_CACHE_DIR", "data/intermediate/enatl60"))
    if not directory.is_absolute():
        directory = project_root() / directory
    directory.mkdir(parents=True, exist_ok=True)
    return directory / filename


def manuscript_figure_path(filename: str) -> Path:
    """Resolve a final, manuscript-numbered figure without a duplicate copy."""
    directory = artifact_dir() / "figures"
    directory.mkdir(parents=True, exist_ok=True)
    return directory / filename


def ensure_artifact_dirs() -> None:
    """Create the final output folders and the private calculation workspace."""
    for name in ("figures", "tables", ".work/tables", ".work/figures"):
        (artifact_dir() / name).mkdir(parents=True, exist_ok=True)
