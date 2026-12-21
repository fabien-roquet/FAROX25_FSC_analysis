"""Explicit analysis revisions, kept separate from the unchanged v4 reference."""

from __future__ import annotations

import json

from .paths import baseline_v4_enabled, project_root


def analysis_revision() -> dict:
    """Load declared revised expectations; historical builds use v4 only."""
    path = project_root() / "reference/analysis_revision.json"
    if baseline_v4_enabled() or not path.is_file():
        return {}
    return json.loads(path.read_text())
