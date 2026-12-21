"""Plot 4--8 July mean DUACS ADT and upper-ocean ABSGVEL arrows."""

import cmocean
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from farox25_analysis.section_plotting import station_geometry, station_numbers


START_DATE = "2025-07-04"
END_DATE = "2025-07-08"
SURFACE_LAYER_MAX_DEPTH_M = 100.0


from farox25_analysis.paths import baseline_v4_enabled
from farox25_analysis.section_currents import (
    left_normals as _left_normals,
    upper_layer_velocity_at_casts as _upper_layer_velocity_at_casts,
    eastward_key_component,
)

REFERENCE_LATITUDE = 61.2
LABEL_POSITIONS = {
    "FSC_North": (-1.7, 62.22),
    "FSC_NF": (-2.35, 61.55),
    "FSC_Center": (-5.55, 61.10),
    "FSC_South": (-5.2, 60.15),
}


adt_data = xr.open_dataset(SLA_PATH)
latitude_name = "latitude" if "latitude" in adt_data.coords else "lat"
longitude_name = "longitude" if "longitude" in adt_data.coords else "lon"
bathymetry = xr.open_dataset(gebco_path)["elevation"]

section_geometry = {}
all_lon = []
all_lat = []
arrow_rows = []
for section in section_order:
    ds = combined_datasets[section]
    stations, cast_lon, cast_lat = station_geometry(ds)
    numbers = station_numbers(ds)
    normal_east, normal_north = _left_normals(cast_lon, cast_lat)
    speed = _upper_layer_velocity_at_casts(ds, stations)
    east_velocity = speed * normal_east
    north_velocity = speed * normal_north
    section_geometry[section] = {
        "longitude": cast_lon,
        "latitude": cast_lat,
        "east_velocity": east_velocity,
        "north_velocity": north_velocity,
    }
    all_lon.append(cast_lon)
    all_lat.append(cast_lat)
    for values in zip(
        numbers,
        stations,
        cast_lon,
        cast_lat,
        speed,
        normal_east,
        normal_north,
        east_velocity,
        north_velocity,
        strict=True,
    ):
        arrow_rows.append(
            dict(
                zip(
                    (
                        "cast_number",
                        "distance_from_west_km",
                        "longitude",
                        "latitude",
                        "section_normal_velocity_m_s",
                        "normal_east",
                        "normal_north",
                        "east_velocity_m_s",
                        "north_velocity_m_s",
                    ),
                    values,
                    strict=True,
                ),
                section_id=section,
                section=section_label(section),
                averaging_depth_range_m=f"0-{SURFACE_LAYER_MAX_DEPTH_M:g}",
            )
        )
save_table(pd.DataFrame(arrow_rows), "observed_upper_100m_section_normal_velocity_vectors")

lon_min = min(np.nanmin(values) for values in all_lon) - 0.55
lon_max = max(np.nanmax(values) for values in all_lon) + 0.55
lat_min = min(np.nanmin(values) for values in all_lat) - 0.45
lat_max = max(np.nanmax(values) for values in all_lat) + 0.45
lon_slice = slice(lon_min, lon_max)
lat_slice = slice(lat_min, lat_max)

adt = (
    adt_data["adt"]
    .sel(time=slice(np.datetime64(START_DATE), np.datetime64(END_DATE)))
    .sel({longitude_name: lon_slice, latitude_name: lat_slice})
)
if adt.sizes.get("time", 0) != 5:
    raise ValueError(
        f"Expected five daily DUACS fields from {START_DATE} to {END_DATE}; "
        f"found {adt.sizes.get('time', 0)}."
    )
mean_adt_cm = adt.mean("time", skipna=True) * 100.0
finite = np.asarray(mean_adt_cm.values, float)
raw_lower, raw_upper = np.nanpercentile(finite[np.isfinite(finite)], [1, 99])
contour_step_cm = 2.0
lower = contour_step_cm * np.floor(float(raw_lower) / contour_step_cm)
upper = contour_step_cm * np.ceil(float(raw_upper) / contour_step_cm)
levels = np.arange(lower, upper + 0.5 * contour_step_cm, contour_step_cm)
line_levels = levels[::2]
bathy_sub = bathymetry.sel(lon=lon_slice, lat=lat_slice)

figure, axis = plt.subplots(figsize=(10.5, 8.4), constrained_layout=True)
contour = axis.contourf(
    mean_adt_cm[longitude_name],
    mean_adt_cm[latitude_name],
    mean_adt_cm,
    levels=levels,
    cmap=cmocean.cm.thermal,
    extend="both",
)
adt_lines = axis.contour(
    mean_adt_cm[longitude_name],
    mean_adt_cm[latitude_name],
    mean_adt_cm,
    levels=line_levels,
    colors="0.2",
    linewidths=0.5,
    alpha=0.75,
)
axis.clabel(adt_lines, fmt="%.0f", fontsize=9, inline=True)
axis.contour(
    bathy_sub["lon"],
    bathy_sub["lat"],
    bathy_sub,
    levels=[-1500, -1000, -500],
    colors="white",
    linewidths=0.6,
    linestyles="dashed",
    alpha=0.9,
)
axis.contourf(
    bathy_sub["lon"],
    bathy_sub["lat"],
    bathy_sub,
    levels=[0, float(np.nanmax(bathy_sub)) + 1],
    colors=["0.8"],
)
axis.contour(
    bathy_sub["lon"],
    bathy_sub["lat"],
    bathy_sub,
    levels=[0],
    colors="0.25",
    linewidths=0.7,
)

colors = ("#0072B2", "#009E73", "#D55E00", "#CC79A7")
last_quiver = None
for section, color in zip(section_order, colors, strict=True):
    geometry = section_geometry[section]
    longitude = geometry["longitude"]
    latitude = geometry["latitude"]
    axis.plot(longitude, latitude, color=color, linewidth=1.8, zorder=6)
    axis.scatter(
        longitude,
        latitude,
        s=22,
        facecolor="white",
        edgecolor=color,
        linewidth=0.9,
        zorder=7,
    )
    # Longitude components are divided by cos(latitude) so the arrows retain
    # their geographic direction on the equal-distance map aspect.
    last_quiver = axis.quiver(
        longitude,
        latitude,
        geometry["east_velocity"] / np.cos(np.deg2rad(latitude)),
        geometry["north_velocity"],
        color="black",
        angles="xy",
        scale_units="xy",
        scale=2.2,
        width=0.0025,
        headwidth=3.2,
        alpha=0.9,
        zorder=8,
    )
    midpoint = longitude.size // 2
    if baseline_v4_enabled():
        axis.annotate(
            section_label(section),
            (longitude[midpoint], latitude[midpoint]),
            xytext=(5, 6),
            textcoords="offset points",
            fontsize=10.5,
            fontweight="bold",
            color=color,
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.75},
            zorder=9,
        )
    else:
        anchor = 0 if section == "FSC_Center" else midpoint
        axis.annotate(
            section_label(section),
            (longitude[anchor], latitude[anchor]),
            xytext=LABEL_POSITIONS[section], textcoords="data",
            ha="center", va="center", fontsize=10.5, fontweight="bold", color=color,
            bbox={"facecolor": "white", "edgecolor": color, "alpha": 0.92,
                  "boxstyle": "round,pad=0.22"},
            arrowprops={"arrowstyle": "-", "color": color, "linewidth": 0.9},
            zorder=9,
        )

velocity_key = axis.quiverkey(
    last_quiver,
    0.87,
    0.045,
    0.2 if baseline_v4_enabled() else eastward_key_component(0.2, REFERENCE_LATITUDE),
    r"0.2 m s$^{-1}$",
    labelpos="E",
    coordinates="axes",
    fontproperties={"size": 10},
)
axis.text(
    0.015,
    0.02,
    "Arrows: 0-100 m mean section-normal ABSGVEL\n(one arrow per CTD cast)",
    transform=axis.transAxes,
    fontsize=9.5,
    color="0.15",
    bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.82},
    zorder=9,
)
axis.set_title(
    "Mean absolute dynamic topography, 4-8 July 2025",
    fontsize=15,
    fontweight="bold",
)
axis.set_xlim(lon_min, lon_max)
axis.set_ylim(lat_min, lat_max)
axis.set_aspect(1.0 / np.cos(np.deg2rad(61.2)))
axis.set_xlabel("Longitude", fontsize=12)
axis.set_ylabel("Latitude", fontsize=12)
axis.tick_params(labelsize=11)
axis.grid(color="white", linewidth=0.45, alpha=0.45)
colorbar = figure.colorbar(
    contour,
    ax=axis,
    pad=0.015,
    shrink=0.84,
    ticks=line_levels,
    format="%.0f",
)
colorbar.set_label("Absolute dynamic topography (cm)", fontsize=12)
colorbar.ax.tick_params(labelsize=10.5)

save_all_figures("observed_mean_adt_surface_velocity_2025_07_04_08")
plt.close(figure)
