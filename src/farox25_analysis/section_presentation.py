"""Shared approved presentation for observed and model section figures."""

import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from scipy.interpolate import interp1d

from .paths import artifact_dir
from .section_plotting import observed_section_grid, station_geometry, station_numbers


def shared_depth_limits(datasets, cache):
    return [
        float(
            100
            * np.ceil(
                max(
                    section["bathymetry_m"].max(),
                    observed_section_grid(
                        datasets[section["section_id"]], ("theta", "sal", "sigma", "absgvel")
                    )[3].max(),
                )
                / 100
            )
        )
        for section in cache["sections"]
    ]


def lighten(cmap):
    rgba = cmap(np.linspace(0, 1, 256))
    rgba[:, :3] = 0.70 * rgba[:, :3] + 0.30
    return ListedColormap(rgba)


def save_section_figure(name, datasets, cache, *, model=False):
    ns = {
        "section_depth_limits": shared_depth_limits(datasets, cache),
        "section_order": list(datasets),
        "combined_datasets": datasets,
        "enatl_exact_sections": cache,
    }
    target = "fig09" if model else "fig03"
    output = artifact_dir() / "checks/section_layout"
    output.mkdir(parents=True, exist_ok=True)
    from farox25_analysis.plotting import save_all_figures

    figure = plt.gcf()
    figure.set_layout_engine(None)
    figure.set_size_inches(13.5, 13.8)
    axes = figure.axes[:12]
    limits = ns["section_depth_limits"]
    scale = (0.94 - 0.16 - 3 * 0.045) / sum(limits)
    top = 0.94
    model_sections = ns["enatl_exact_sections"]["sections"]
    for row, (section_id, maximum) in enumerate(zip(ns["section_order"], limits)):
        height = scale * maximum
        stations, longitude, _ = station_geometry(ns["combined_datasets"][section_id])
        numbers = station_numbers(ns["combined_datasets"][section_id])
        if model:
            section = model_sections[row]
            stations = interp1d(
                section["longitude"],
                section["distance_km"],
                bounds_error=False,
                fill_value="extrapolate",
            )(longitude)
        for column in range(3):
            axis = axes[row * 3 + column]
            axis.set_position([0.09 + column * 0.301, top - height, 0.28, height])
            axis.set_ylim(maximum, 0)
            axis.set_yticks(np.arange(0, maximum + 1, 200))
            axis.set_xlim(0, 173)
            axis.tick_params(labelleft=column == 0)
            if row == 0:
                axis.set_title(axis.get_title(), pad=24)
            if model:
                axis.scatter(
                    stations,
                    np.ones_like(stations),
                    transform=axis.get_xaxis_transform(),
                    marker="v",
                    s=18,
                    facecolor="black",
                    edgecolor="white",
                    linewidth=0.45,
                    clip_on=False,
                    zorder=10,
                )
            for position, number in zip(stations, numbers):
                axis.text(
                    position,
                    1.018,
                    str(number),
                    fontsize=7,
                    transform=axis.get_xaxis_transform(),
                    ha="center",
                    va="bottom",
                    clip_on=False,
                )
        top -= height + 0.045
    for column, axis in enumerate(figure.axes[12:]):
        axis.set_position([0.09 + column * 0.301, 0.065, 0.28, 0.018])
    figure.canvas.draw()
    pixels_per_100m = [
        abs(axis.transData.transform((0, 100))[1] - axis.transData.transform((0, 0))[1])
        for axis in axes
    ]
    np.testing.assert_allclose(pixels_per_100m, pixels_per_100m[0], rtol=1e-10)
    (output / f"{target}_layout_checks.json").write_text(
        json.dumps(
            {
                "row_maximum_depth_m": limits,
                "pixels_per_100m": pixels_per_100m,
                "figure_size_inches": [13.5, 13.8],
                "model_cast_positions": (
                    "longitude mapped to model distance; endpoint extrapolation"
                ),
            },
            indent=2,
        )
        + "\n"
    )
    return save_all_figures(name)
