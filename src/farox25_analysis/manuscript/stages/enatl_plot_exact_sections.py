from functools import partial
from farox25_analysis.enatl_sections import load_cache
from farox25_analysis.section_presentation import shared_depth_limits, lighten, save_section_figure
"""Plot eNATL60 hydrography and flow on the exact FAROX25 transects."""

import cmocean
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm

from farox25_analysis.plotting import save_all_figures
plt.rcParams["hatch.linewidth"] = 0.35
presentation_cache = load_cache()
section_depth_limits = shared_depth_limits(combined_datasets, presentation_cache)
save_sections = partial(save_section_figure, datasets=combined_datasets,
                        cache=presentation_cache, model=True)



depth = np.asarray(enatl_exact_sections["native_depth_m"], float)
threshold = float(enatl_exact_sections["model_equivalent_sigma0_threshold_kg_m3"])
observational_reference = 27.8
DASHED_ISOPYCNALS = (27.4, 27.6, observational_reference, 28.0)
columns = (
    ("temperature", "Temperature", r"$^\circ$C", cmocean.cm.thermal),
    ("salinity", "Salinity", r"g kg$^{-1}$", cmocean.cm.haline),
    ("velocity", "Section-normal velocity", r"cm s$^{-1}$", cmocean.cm.balance),
)


def _all_values(key, scale=1.0):
    return np.concatenate(
        [
            np.asarray(section[f"{period}_{key}"], float).ravel() * scale
            for section in enatl_exact_sections["sections"]
            for period in ("annual", "july")
        ]
    )


limits = {}
for variable in ("temperature", "salinity"):
    finite = _all_values(f"{variable}_mean")
    finite = finite[np.isfinite(finite)]
    limits[variable] = tuple(np.nanpercentile(finite, [1, 99]))
velocity = _all_values("velocity_mean", 100.0)
velocity = velocity[np.isfinite(velocity)]
velocity_bound = 5.0 * np.ceil(np.nanpercentile(np.abs(velocity), 99) / 5.0)
limits["velocity"] = (-velocity_bound, velocity_bound)


def plot_period(period, filename):
    figure, axes = plt.subplots(
        len(enatl_exact_sections["sections"]),
        len(columns),
        figsize=(13.5, 13.5),
        sharex=True,
        sharey=False,
        constrained_layout=True,
    )
    mappables = []
    letters = iter("abcdefghijkl")
    max_distance = max(
        float(np.nanmax(section["distance_km"]))
        for section in enatl_exact_sections["sections"]
    )
    for row, section in enumerate(enatl_exact_sections["sections"]):
        distance = np.asarray(section["distance_km"], float)
        bathymetry = np.asarray(section["bathymetry_m"], float)
        sigma0 = np.asarray(section[f"{period}_sigma0_mean"], float)
        below_bottom = depth[:, None] > bathymetry[None, :]
        finite_sigma = sigma0[np.isfinite(sigma0)]
        for column_index, (variable, column_title, units, cmap) in enumerate(columns):
            axis = axes[row, column_index]
            values = np.asarray(section[f"{period}_{variable}_mean"], float).copy()
            if variable == "velocity":
                values *= 100.0
            values[below_bottom] = np.nan
            lower, upper = limits[variable]
            norm = (
                TwoSlopeNorm(vmin=lower, vcenter=0.0, vmax=upper)
                if variable == "velocity"
                else None
            )
            cmap = lighten(cmap) if variable != "velocity" else cmap
            image = axis.pcolormesh(
                distance,
                depth,
                values,
                cmap=cmap,
                norm=norm,
                vmin=None if norm is not None else lower,
                vmax=None if norm is not None else upper,
                shading="auto",
            )
            if row == 0:
                mappables.append((image, units, variable))
            present = [
                level
                for level in DASHED_ISOPYCNALS
                if finite_sigma.min() <= level <= finite_sigma.max()
            ]
            if present:
                dashed = axis.contour(
                    distance,
                    depth,
                    sigma0,
                    levels=present,
                    colors="0.18",
                    linewidths=0.75,
                    linestyles="dashed",
                )
                axis.clabel(dashed, fmt="%.1f", fontsize=8.5, inline=True)
            if finite_sigma.min() <= threshold <= finite_sigma.max():
                axis.contour(
                    distance,
                    depth,
                    sigma0,
                    levels=[threshold],
                    colors="#111111",
                    linewidths=1.7,
                    linestyles="solid",
                )
            if variable == "velocity":
                # Mark the strongest southward flow in the displayed dense layer,
                # using the model-equivalent density threshold, not 27.8.
                dense_southward = np.where(
                    np.isfinite(sigma0) & (sigma0 >= threshold) & (values < 0),
                    values,
                    np.nan,
                )
                if np.isfinite(dense_southward).any():
                    iz, ix = np.unravel_index(
                        np.nanargmin(dense_southward), dense_southward.shape
                    )
                    axis.scatter(
                        distance[ix], depth[iz], marker="*", s=160,
                        facecolor="#ffd43b", edgecolor="black", linewidth=0.6,
                        zorder=8,
                    )
            axis.fill_between(
                distance,
                bathymetry,
                section_depth_limits[row],
                color="0.88", hatch="/",
                edgecolor="0.55",
                linewidth=0.6,
                zorder=5,
            )
            axis.text(
                0.02,
                0.95,
                f"({next(letters)})",
                transform=axis.transAxes,
                ha="left",
                va="top",
                fontsize=11,
                fontweight="bold",
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.75, "pad": 1.2},
                zorder=8,
            )
            axis.set_xlim(0, max_distance)
            axis.set_ylim(1700, 0)
            axis.tick_params(labelsize=10, direction="out")
            if row == 0:
                axis.set_title(column_title, fontsize=13, fontweight="bold")
            if column_index == 0:
                axis.set_ylabel(f"{section['label']}\nDepth (m)", fontsize=11.5)
            if row == len(enatl_exact_sections["sections"]) - 1:
                axis.set_xlabel("Distance from western end (km)", fontsize=11)
                for label, position, align in (
                    ("Faroe", float(distance[0]) + 2, "left"),
                    ("Shetland", float(distance[-1]) - 2, "right"),
                ):
                    axis.text(position, 0.04, label,
                              transform=axis.get_xaxis_transform(),
                              ha=align, va="bottom", fontsize=10,
                              color="0.15", zorder=12)

    for column_index, (image, units, variable) in enumerate(mappables):
        lower, upper = limits[variable]
        colorbar = figure.colorbar(
            image,
            ax=axes[:, column_index],
            orientation="horizontal",
            pad=0.035,
            fraction=0.035,
            aspect=35,
            ticks=np.linspace(lower, upper, 5),
            extend="both",
            format={"temperature": "%.1f", "salinity": "%.2f", "velocity": "%.0f"}[
                variable
            ],
        )
        colorbar.set_label(units, fontsize=11)
        colorbar.ax.tick_params(labelsize=10)
    save_sections(filename)
    plt.close(figure)


plot_period(
    "annual",
    "enatl60_farox_exact_section_annual_means",
)
plot_period(
    "july",
    "enatl60_farox_exact_section_july_means",
)
