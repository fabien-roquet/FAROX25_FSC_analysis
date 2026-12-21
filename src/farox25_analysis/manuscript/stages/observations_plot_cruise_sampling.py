"""Plot the four FAROX25 section positions and occupation dates."""

import cmocean
import matplotlib.pyplot as plt
import matplotlib.patheffects as path_effects
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import xarray as xr

from farox25_analysis.paths import baseline_v4_enabled, data_path
from farox25_analysis.control_volumes import lateral_segments, observed_reaches
from farox25_analysis.map_style import bathymetry_style, style_depth_colorbar, map_land_color
from farox25_analysis.section_plotting import station_geometry, station_numbers
from farox25_analysis.vmp import converted_vmp_station_inventory


bathymetry = xr.open_dataset(gebco_path)
elevation = bathymetry["elevation"]
longitude = np.asarray(elevation["lon"].values, float)
latitude = np.asarray(elevation["lat"].values, float)

# A station is marked only if a converted profile is in the released input
# inventory. The compact reproduction starts from those profiles' shear-bin
# products; optional multi-gigabyte MAT files do not affect the map markers.
figure02_vmp_casts = converted_vmp_station_inventory()
vmp_station_numbers = {
    section: set(
        figure02_vmp_casts.loc[
            figure02_vmp_casts["section_key"].eq(section), "ctd_station_number"
        ].unique()
    )
    for section in section_order
}

save_table(figure02_vmp_casts, "farox25_vmp_cast_locations_figure02")

section_tracks = []
section_casts = []
for section in section_order:
    ds = combined_datasets[section]
    station_distance = np.asarray(ds.attrs.get("stations", []), float)
    mask = (
        (ds["distance"].values >= np.nanmin(station_distance))
        & (ds["distance"].values <= np.nanmax(station_distance))
    )
    track_lon = np.asarray(ds["lon"].values[mask], float)
    track_lat = np.asarray(ds["lat"].values[mask], float)
    _, cast_lon, cast_lat = station_geometry(ds)
    section_tracks.append((track_lon, track_lat))
    section_casts.append((cast_lon, cast_lat, station_numbers(ds)))

lon_min = min(-7.2, min(np.nanmin(values[0]) for values in section_tracks) - 0.55)
lon_max = max(np.nanmax(values[0]) for values in section_tracks) + 0.55
lat_min = min(np.nanmin(values[1]) for values in section_tracks) - 0.45
lat_max = max(np.nanmax(values[1]) for values in section_tracks) + 0.45

sub = elevation.sel(lon=slice(lon_min, lon_max), lat=slice(lat_min, lat_max))
ocean_depth = -sub.where(sub < 0)

figure, axis = plt.subplots(figsize=(9.2, 7.5), constrained_layout=True)
mesh = axis.pcolormesh(
    sub["lon"],
    sub["lat"],
    ocean_depth,
    shading="auto",
    **({"cmap": cmocean.cm.deep, "vmin": 0, "vmax": 2000}
       if baseline_v4_enabled() else bathymetry_style()),
)
axis.contour(
    sub["lon"],
    sub["lat"],
    sub,
    levels=[-1500, -1000, -500, -200],
    colors="white",
    linewidths=[0.45, 0.55, 0.7, 0.9],
    alpha=0.85,
)
axis.contourf(
    sub["lon"],
    sub["lat"],
    sub,
    levels=[0, float(np.nanmax(sub)) + 1],
    colors=["0.82" if baseline_v4_enabled() else map_land_color()],
)
axis.contour(sub["lon"], sub["lat"], sub, levels=[0], colors="0.25", linewidths=0.8)

colors = ("#0072B2", "#009E73", "#D55E00", "#CC79A7")
if not baseline_v4_enabled():
    from shapely.geometry import Polygon

    for boundary in lateral_segments(combined_datasets, section_order):
        points = boundary["coordinates"]
        line, = axis.plot(points[:, 0], points[:, 1], color="0.1", linewidth=1.1,
                          linestyle=(0, (5, 3)), zorder=4)
        line.set_path_effects([path_effects.Stroke(linewidth=2.5, foreground="white"),
                               path_effects.Normal()])
    for reach in observed_reaches(combined_datasets, section_order):
        center = Polygon(np.column_stack([reach["lon"], reach["lat"]])).centroid
        offset_lon, offset_lat = {"R3": (0.70, -0.08)}.get(reach["reach_id"], (0, 0))
        axis.text(center.x + offset_lon, center.y + offset_lat, reach["reach_id"],
                  fontsize=10, fontweight="bold",
                  ha="center", va="center", zorder=8,
                  bbox={"boxstyle": "round,pad=0.2", "facecolor": "white",
                        "edgecolor": "0.35", "alpha": 0.9})
for section, track, casts, color in zip(
    section_order, section_tracks, section_casts, colors, strict=True
):
    lon_line, lat_line = track
    cast_lon, cast_lat, cast_numbers = casts
    record = phase3_section_summary.set_index("section_id").loc[section]
    axis.plot(lon_line, lat_line, color=color, linewidth=2.4, zorder=5)
    axis.scatter(
        cast_lon,
        cast_lat,
        s=30,
        facecolor="white",
        edgecolor=color,
        linewidth=1.25,
        zorder=6,
    )
    has_vmp = np.isin(cast_numbers, list(vmp_station_numbers[section]))
    axis.scatter(
        cast_lon[has_vmp],
        cast_lat[has_vmp],
        s=42,
        marker="s",
        facecolor="#D62728",
        edgecolor="white",
        linewidth=0.65,
        zorder=7,
    )
    for cast_lon_value, cast_lat_value, cast_number in zip(
        cast_lon, cast_lat, cast_numbers, strict=True
    ):
        if cast_number % 5 == 0:
            axis.annotate(
                str(cast_number),
                (cast_lon_value, cast_lat_value),
                xytext=(3, 3),
                textcoords="offset points",
                fontsize=7,
                fontweight="bold",
                color="0.1",
                zorder=8,
            )
    midpoint = len(cast_lon) // 2
    date_label = pd.Timestamp(record["occupation_start"]).strftime("%d %b")
    axis.annotate(
        f"{section_label(section)}\n{date_label}",
        (cast_lon[midpoint], cast_lat[midpoint]),
        xytext=(4, 7),
        textcoords="offset points",
        fontsize=9,
        fontweight="bold",
        color="black",
        bbox={"boxstyle": "round,pad=0.2", "facecolor": "white", "edgecolor": color, "alpha": 0.9},
        zorder=7,
    )

axis.text(-6.95, 62.05, "Faroe Islands", fontsize=10, fontweight="bold")
axis.text(-1.55, 60.45, "Shetland", fontsize=10, fontweight="bold", rotation=78)
axis.set_xlim(lon_min, lon_max)
axis.set_ylim(lat_min, lat_max)
axis.set_aspect(1.0 / np.cos(np.deg2rad(61.2)))
axis.set_xlabel("Longitude")
axis.set_ylabel("Latitude")
axis.grid(color="white", linewidth=0.5, alpha=0.5)
colorbar = figure.colorbar(mesh, ax=axis, pad=0.02, shrink=0.78,
                           **({} if baseline_v4_enabled() else {"extend": "max"}))
colorbar.set_label("Ocean depth (m)")
if not baseline_v4_enabled():
    style_depth_colorbar(colorbar)
axis.legend(
    handles=[
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markerfacecolor="white",
            markeredgecolor="0.2",
            markersize=6,
            label="CTD cast",
        ),
        Line2D(
            [0],
            [0],
            marker="s",
            linestyle="none",
            markerfacecolor="#D62728",
            markeredgecolor="white",
            markersize=7,
            label="CTD cast with VMP data",
        ),
    ] + ([] if baseline_v4_enabled() else [
        Line2D([0], [0], color="0.15", linestyle="--", linewidth=1.1,
               label="Lateral control-volume boundary"),
    ]),
    loc="lower left",
    frameon=True,
    facecolor="white",
    edgecolor="none",
    framealpha=0.85,
    fontsize=8,
)

save_all_figures("farox25_section_locations_occupations")
plt.close(figure)
