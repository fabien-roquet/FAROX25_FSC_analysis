from functools import partial
from farox25_analysis.enatl_sections import load_cache
from farox25_analysis.section_presentation import shared_depth_limits, lighten, save_section_figure
"""Plot FAROX25 temperature, salinity, and velocity on the four sections."""

import cmocean
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm

from farox25_analysis.section_plotting import observed_section_grid, station_geometry
from farox25_analysis.paths import baseline_v4_enabled
plt.rcParams["hatch.linewidth"] = 0.35
presentation_cache = load_cache()
r19_limits = shared_depth_limits(combined_datasets, presentation_cache)
save_sections = partial(save_section_figure, datasets=combined_datasets,
                        cache=presentation_cache, model=False)



VARIABLES = (
    ("theta", "Conservative temperature", r"$^\circ$C", cmocean.cm.thermal),
    ("sal", "Absolute salinity", r"g kg$^{-1}$", cmocean.cm.haline),
    ("absgvel", "Section-normal velocity", r"cm s$^{-1}$", cmocean.cm.balance),
)
DASHED_ISOPYCNALS = (27.4, 27.6, 28.0)


def _shared_limits(variable):
    values = np.concatenate(
        [
            np.asarray(combined_datasets[section][variable].values, float).ravel()
            for section in section_order
        ]
    )
    values = values[np.isfinite(values)]
    if variable == "absgvel":
        bound = float(np.nanpercentile(np.abs(values), 99))
        bound = max(5.0, 5.0 * np.ceil(bound / 5.0))
        return -bound, bound
    return tuple(float(value) for value in np.nanpercentile(values, [1, 99]))


limits = {variable: _shared_limits(variable) for variable, *_ in VARIABLES}
max_station_distance = max(
    float(np.nanmax(np.asarray(combined_datasets[section].attrs["stations"], float)))
    for section in section_order
)
max_depth = max(float(combined_datasets[section]["depth"].max()) for section in section_order)
max_depth = 100.0 * np.ceil(max_depth / 100.0)

figure, axes = plt.subplots(
    len(section_order),
    len(VARIABLES),
    figsize=(13.5, 14.0),
    sharex=True,
    sharey=False,
    constrained_layout=True,
)

contours_by_column = []
letters = iter("abcdefghijkl")

for row, section in enumerate(section_order):
    ds = combined_datasets[section]
    x, depth, fields, bottom = observed_section_grid(
        ds,
        ("theta", "sal", "sigma", "absgvel"),
    )
    sigma = fields["sigma"]
    finite_sigma = sigma[np.isfinite(sigma)]

    for column, (variable, title, units, cmap) in enumerate(VARIABLES):
        axis = axes[row, column]
        values = fields[variable]
        lower, upper = limits[variable]
        levels = np.linspace(lower, upper, 25)
        norm = (
            TwoSlopeNorm(vmin=lower, vcenter=0.0, vmax=upper)
            if variable == "absgvel"
            else None
        )
        cmap = lighten(cmap) if variable != "absgvel" else cmap
        contour = axis.contourf(
            x,
            depth,
            values,
            levels=levels,
            cmap=cmap,
            norm=norm,
            extend="both",
            antialiased=False,
        )
        if row == 0:
            contours_by_column.append(contour)

        present = [
            level
            for level in DASHED_ISOPYCNALS
            if finite_sigma.min() <= level <= finite_sigma.max()
        ]
        if present:
            dashed = axis.contour(
                x,
                depth,
                sigma,
                levels=present,
                colors="0.18",
                linewidths=0.65,
                linestyles="dashed",
            )
            axis.clabel(dashed, fmt="%.1f", fontsize=8.5, inline=True)
        if finite_sigma.min() <= HILIGHT_ISOPYCNAL <= finite_sigma.max():
            axis.contour(
                x,
                depth,
                sigma,
                levels=[HILIGHT_ISOPYCNAL],
                colors="#111111",
                linewidths=1.8,
                linestyles="solid",
            )

        if variable == "absgvel":
            record = phase3_section_summary.set_index("section_id").loc[section]
            axis.scatter(
                float(record["dense_jet_core_distance_from_west_km"]),
                float(record["dense_jet_core_depth_m"]),
                marker="*",
                s=160,
                facecolor="#ffd43b",
                edgecolor="black",
                linewidth=0.6,
                zorder=8,
            )

        axis.fill_between(
            x,
            bottom,
            r19_limits[row],
            color="0.88", hatch="/",
            edgecolor="0.45",
            linewidth=0.7,
            zorder=6,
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
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.75, "pad": 1.5},
            zorder=8,
        )
        axis.set_xlim(0, max_station_distance)
        axis.set_ylim(max_depth, 0)
        if not baseline_v4_enabled():
            cast_distance, _, _ = station_geometry(ds)
            axis.scatter(
                cast_distance, np.ones_like(cast_distance),
                transform=axis.get_xaxis_transform(),
                marker="v", s=18, facecolor="black", edgecolor="white",
                linewidth=0.45, clip_on=False, zorder=10,
            )
        axis.tick_params(labelsize=10, direction="out")
        if row == 0:
            axis.set_title(title, fontsize=13, fontweight="bold")
        if column == 0:
            axis.set_ylabel(f"{section_label(section)}\nDepth (m)", fontsize=11.5)
        if row == len(section_order) - 1:
            axis.set_xlabel("Distance from western end (km)", fontsize=11)
            for label, position, align in (
                ("Faroe", float(x[0]) + 2, "left"),
                ("Shetland", float(x[-1]) - 2, "right"),
            ):
                axis.text(position, 0.04, label,
                          transform=axis.get_xaxis_transform(),
                          ha=align, va="bottom", fontsize=10,
                          color="0.15", zorder=12)


for column, ((variable, _, units, _), contour) in enumerate(
    zip(VARIABLES, contours_by_column, strict=True)
):
    lower, upper = limits[variable]
    colorbar = figure.colorbar(
        contour,
        ax=axes[:, column],
        orientation="horizontal",
        pad=0.035,
        fraction=0.035,
        aspect=35,
        ticks=np.linspace(lower, upper, 5),
        format={"theta": "%.1f", "sal": "%.2f", "absgvel": "%.0f"}[variable],
    )
    colorbar.set_label(units, fontsize=11)
    colorbar.ax.tick_params(labelsize=10)

save_sections("observed_synoptic_hydrography_velocity_sections")
plt.close(figure)
