"""Calculate Section section and cruise-day ADT diagnostics."""

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from farox25_analysis.paths import table_path
from farox25_analysis.tables import save_table


def _interface_depth(ds, threshold):
    """Interpolate the shallowest crossing of *threshold* in every column."""
    depth = np.asarray(ds["depth"].values, float)
    sigma = np.asarray(ds["sigma"].values, float)
    result = np.full(sigma.shape[1], np.nan)

    for column_index in range(sigma.shape[1]):
        column = sigma[:, column_index]
        valid = np.isfinite(depth) & np.isfinite(column)
        z = depth[valid]
        s = column[valid]
        if z.size < 2:
            continue
        order = np.argsort(z)
        z = z[order]
        s = s[order]
        crossing = np.flatnonzero((s[:-1] < threshold) & (s[1:] >= threshold))
        if crossing.size == 0:
            continue
        index = int(crossing[0])
        if np.isclose(s[index + 1], s[index]):
            result[column_index] = z[index]
        else:
            weight = (threshold - s[index]) / (s[index + 1] - s[index])
            result[column_index] = z[index] + weight * (z[index + 1] - z[index])
    return result


def _coord_name(dataset, candidates):
    for candidate in candidates:
        if candidate in dataset.coords:
            return candidate
    raise KeyError(f"None of {candidates!r} is a coordinate in the ADT product")


threshold = float(OBSERVATION_CONFIG["analysis"]["sigma0_threshold_kg_m3"])
configured_dates = OBSERVATION_CONFIG["cruise"]["section_dates"]
section_dates = {section: dates[0] for section, dates in configured_dates.items()}

adt_dataset = xr.open_dataset(SLA_PATH)
adt_latitude = _coord_name(adt_dataset, ("latitude", "lat"))
adt_longitude = _coord_name(adt_dataset, ("longitude", "lon"))

records = []
section_diagnostics_interface_depths = {}
section_diagnostics_adt_lines = {}

for section in section_order:
    ds = combined_datasets[section]
    distance = np.asarray(ds["distance"].values, float)
    longitude = np.asarray(ds["lon"].values, float)
    latitude = np.asarray(ds["lat"].values, float)
    station_distance = np.asarray(ds.attrs.get("stations", []), float)
    if station_distance.size:
        section_mask = (
            (distance >= np.nanmin(station_distance))
            & (distance <= np.nanmax(station_distance))
        )
    else:
        section_mask = np.isfinite(distance)

    interface = _interface_depth(ds, threshold)
    interface[~section_mask] = np.nan
    section_diagnostics_interface_depths[section] = interface

    sigma = np.asarray(ds["sigma"].values, float)
    velocity = np.asarray(ds["absgvel"].values, float)
    dense_velocity = np.where(
        (sigma >= threshold) & section_mask[np.newaxis, :], velocity, np.nan
    )
    core_index = np.unravel_index(np.nanargmin(dense_velocity), dense_velocity.shape)
    core_depth_index, core_distance_index = core_index

    date = section_dates[section]
    adt_day = adt_dataset["adt"].sel(time=np.datetime64(date), method="nearest")
    adt_line = adt_day.interp(
        {
            adt_latitude: xr.DataArray(latitude[section_mask], dims="point"),
            adt_longitude: xr.DataArray(longitude[section_mask], dims="point"),
        }
    ).values
    section_diagnostics_adt_lines[section] = np.asarray(adt_line, float)

    valid_interface = interface[np.isfinite(interface)]
    valid_adt = np.asarray(adt_line, float)[np.isfinite(adt_line)]
    section_span = float(np.nanmax(distance[section_mask]) - np.nanmin(distance[section_mask]))
    core_from_west = float(
        distance[core_distance_index] - np.nanmin(distance[section_mask])
    )

    records.append(
        {
            "section_id": section,
            "section": section_label(section),
            "occupation_start": date,
            "occupation_end": configured_dates[section][-1],
            "western_longitude_deg_e": float(longitude[section_mask][0]),
            "eastern_longitude_deg_e": float(longitude[section_mask][-1]),
            "section_span_km": section_span,
            "interface_depth_median_m": float(np.nanmedian(valid_interface)),
            "interface_depth_p10_m": float(np.nanpercentile(valid_interface, 10)),
            "interface_depth_p90_m": float(np.nanpercentile(valid_interface, 90)),
            "dense_jet_core_velocity_cm_s": float(dense_velocity[core_index]),
            "dense_jet_core_depth_m": float(ds["depth"].values[core_depth_index]),
            "dense_jet_core_distance_from_west_km": core_from_west,
            "dense_jet_core_distance_fraction": core_from_west / section_span,
            "adt_section_min_m": float(np.nanmin(valid_adt)),
            "adt_section_max_m": float(np.nanmax(valid_adt)),
            "adt_section_range_cm": float(100.0 * np.ptp(valid_adt)),
            "adt_east_minus_west_cm": float(100.0 * (valid_adt[-1] - valid_adt[0])),
        }
    )

section_diagnostics_section_summary = pd.DataFrame.from_records(records)
save_table(section_diagnostics_section_summary, "section_diagnostics_synoptic_section_summary")

jet_speed = np.abs(section_diagnostics_section_summary["dense_jet_core_velocity_cm_s"])
jet_depth = section_diagnostics_section_summary["dense_jet_core_depth_m"]
interface_median = section_diagnostics_section_summary["interface_depth_median_m"]
adt_range = section_diagnostics_section_summary["adt_section_range_cm"]
occupation_start = pd.to_datetime(
    section_diagnostics_section_summary.set_index("section_id")["occupation_start"]
)
end_section_start_separation_days = int(
    (occupation_start["FSC_South"] - occupation_start["FSC_North"]).days
)

section_diagnostics_statistics = pd.DataFrame(
    [
        {"statistic": "dense_jet_core_speed_min_cm_s", "value": jet_speed.min()},
        {"statistic": "dense_jet_core_speed_max_cm_s", "value": jet_speed.max()},
        {"statistic": "dense_jet_core_depth_min_m", "value": jet_depth.min()},
        {"statistic": "dense_jet_core_depth_max_m", "value": jet_depth.max()},
        {"statistic": "interface_median_depth_min_m", "value": interface_median.min()},
        {"statistic": "interface_median_depth_max_m", "value": interface_median.max()},
        {"statistic": "section_adt_range_min_cm", "value": adt_range.min()},
        {"statistic": "section_adt_range_max_cm", "value": adt_range.max()},
        {
            "statistic": "end_section_start_separation_days",
            "value": end_section_start_separation_days,
        },
    ]
)
save_table(section_diagnostics_statistics, "section_diagnostics_manuscript_statistics")
