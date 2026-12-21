"""Small TOML configuration loader."""

from __future__ import annotations

import tomllib
from pathlib import Path
from typing import Any

from .paths import project_root


def load_config(name: str) -> dict[str, Any]:
    """Load ``configs/<name>.toml`` from the repository."""
    path = project_root() / "configs" / f"{name}.toml"
    with path.open("rb") as stream:
        return tomllib.load(stream)


def config_path(name: str) -> Path:
    """Return the path of a named project configuration."""
    return project_root() / "configs" / f"{name}.toml"
