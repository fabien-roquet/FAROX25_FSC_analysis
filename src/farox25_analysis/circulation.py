"""Config-driven circulation annotations for the regional context map."""

from __future__ import annotations

import tomllib
from typing import Any

import cartopy.crs as ccrs
import numpy as np
from matplotlib.axes import Axes
from matplotlib.patches import FancyArrowPatch
from matplotlib.path import Path

from .config import load_config
from .paths import baseline_v4_enabled, project_root


def load_figure01_circulation() -> dict[str, Any]:
    """Load and validate the code-native Figure 1 circulation overlay."""
    if baseline_v4_enabled():
        with (project_root() / "reference/v4/configs/figure01_circulation.toml").open(
            "rb"
        ) as stream:
            config = tomllib.load(stream)
    else:
        config = load_config("figure01_circulation")
    provenance = config.get("provenance", {})
    arrows = config.get("arrows", [])
    labels = config.get("labels", [])
    if len(arrows) != provenance.get("arrow_count"):
        raise ValueError("Figure 1 circulation arrow count does not match provenance")
    if len(labels) != provenance.get("label_count"):
        raise ValueError("Figure 1 circulation label count does not match provenance")
    for arrow in arrows:
        points = np.asarray(arrow.get("points", []), dtype=float)
        if points.ndim != 2 or points.shape[0] < 2 or points.shape[1] != 2:
            raise ValueError(f"Invalid coordinate path for {arrow.get('id', 'unnamed arrow')}")
        if not np.isfinite(points).all():
            raise ValueError(f"Non-finite coordinate in {arrow.get('id', 'unnamed arrow')}")
    return config


def plot_figure01_circulation(ax: Axes) -> None:
    """Draw Figure 1 arrows and water-mass/current labels on a GeoAxes."""
    config = load_figure01_circulation()
    rendering = config["rendering"]
    geographic = ccrs.PlateCarree()

    for arrow in config["arrows"]:
        coordinates = np.asarray(arrow["points"], dtype=float)
        projected = ax.projection.transform_points(
            geographic,
            coordinates[:, 0],
            coordinates[:, 1],
        )[:, :2]
        path = Path(
            projected,
            [Path.MOVETO] + [Path.LINETO] * (len(projected) - 1),
        )
        patch = FancyArrowPatch(
            path=path,
            arrowstyle="-|>",
            mutation_scale=float(rendering["arrowhead_size_pt"]),
            color=arrow["color"],
            linewidth=float(arrow["linewidth_pt"]),
            linestyle=arrow["linestyle"],
            capstyle="round",
            joinstyle="round",
            zorder=9,
        )
        patch.set_clip_path(ax.patch)
        ax.add_patch(patch)

    for label in config["labels"]:
        revised = not baseline_v4_enabled()
        water_mass = label.get("kind") == "water_mass"
        ax.text(
            label["longitude"],
            label["latitude"],
            label["text"],
            transform=geographic,
            ha="center",
            va="center",
            color=label["color"],
            fontsize=float(rendering["label_fontsize_pt"]),
            fontweight=rendering["label_weight"],
            **({"fontstyle": "italic" if water_mass else "normal"} if revised else {}),
            bbox={
                "facecolor": label["background"],
                "edgecolor": label["color"] if revised else "none",
                **(
                    {
                        "linewidth": 0.5,
                        "alpha": 0.95,
                        "boxstyle": "round,pad=0.15" if water_mass else "square,pad=0.12",
                    }
                    if revised
                    else {}
                ),
                "pad": float(rendering["label_box_pad"]),
            },
            zorder=10,
        )
