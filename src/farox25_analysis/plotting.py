"""Helpers for saving figures produced by FAROX25 analysis workflows."""

from __future__ import annotations

import os
from pathlib import Path

import matplotlib.pyplot as plt

from farox25_analysis.paths import artifact_dir, diagnostics_enabled, figure_path


def _png_name(name: str) -> str:
    """Return a PNG filename while accepting a stem for convenience."""
    return name if Path(name).suffix else f"{name}.png"


def save_figure(name: str, figure=None, *, dpi: int = 300) -> Path:
    """Save one figure under a stable descriptive filename.

    Existing files are intentionally replaced. This makes analysis reruns
    deterministic and keeps manuscript recipes independent of execution order.
    """
    if figure is None:
        figure = plt.gcf()
    filename = _png_name(name)
    target = os.environ.get("FAROX_BUILD_TARGET")
    is_manuscript_panel = filename == os.environ.get("FAROX_BUILD_PANEL")
    if target and not is_manuscript_panel and not diagnostics_enabled():
        # Mark as handled so later save_all_figures calls retain their original
        # numbering, while avoiding rendering and writing unused images.
        figure._farox25_saved = True
        return artifact_dir() / "diagnostics" / "figures" / filename
    path = figure_path(filename)
    figure.savefig(path, dpi=dpi, bbox_inches="tight")
    figure._farox25_saved = True
    print(f"Saved figure: {path}")
    return path


def save_all_figures(stem: str, *, dpi: int = 300) -> list[Path]:
    """Save every currently open figure that has not already been saved.

    A single unsaved figure is written exactly as ``<stem>.png``. If several
    figures are open, a deterministic ``_01``, ``_02``, ... suffix is added.
    Callers that create figures in a loop should pass a descriptive stem for
    each iteration.
    """
    figures = [plt.figure(number) for number in plt.get_fignums()]
    unsaved = [figure for figure in figures if not getattr(figure, "_farox25_saved", False)]
    if not unsaved:
        return []

    paths: list[Path] = []
    multiple = len(unsaved) > 1
    for figure_number, figure in enumerate(unsaved, start=1):
        name = f"{stem}_{figure_number:02d}" if multiple else stem
        paths.append(save_figure(name, figure, dpi=dpi))
    return paths
