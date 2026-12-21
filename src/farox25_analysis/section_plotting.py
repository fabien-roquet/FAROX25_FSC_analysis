"""Plot-ready geometry for the processed FAROX25 section products."""

from __future__ import annotations

from collections.abc import Iterable

import numpy as np
import xarray as xr

from .sections import station_numbers_west_to_east


def station_geometry(dataset: xr.Dataset) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Interpolate the processed track to the actual CTD cast distances."""
    distance = np.asarray(dataset["distance"].values, float)
    stations = np.asarray(dataset.attrs.get("stations", []), float)
    if not stations.size:
        raise ValueError(f"No CTD cast distances for {dataset.attrs.get('section', '?')}.")
    valid_track = (
        np.isfinite(distance)
        & np.isfinite(np.asarray(dataset["longitude" if "longitude" in dataset else "lon"], float))
        & np.isfinite(np.asarray(dataset["latitude" if "latitude" in dataset else "lat"], float))
    )
    if np.count_nonzero(valid_track) < 2:
        raise ValueError(f"No usable cast track for {dataset.attrs.get('section', '?')}.")
    longitude_name = "longitude" if "longitude" in dataset else "lon"
    latitude_name = "latitude" if "latitude" in dataset else "lat"
    longitude = np.interp(
        stations,
        distance[valid_track],
        np.asarray(dataset[longitude_name].values, float)[valid_track],
    )
    latitude = np.interp(
        stations,
        distance[valid_track],
        np.asarray(dataset[latitude_name].values, float)[valid_track],
    )
    return stations, longitude, latitude


def station_numbers(dataset: xr.Dataset) -> np.ndarray:
    """Return cast numbers aligned with the west-to-east station distances."""
    stations = np.asarray(dataset.attrs.get("stations", []), float)
    return np.asarray(
        station_numbers_west_to_east(str(dataset.attrs["section"]), stations.size),
        dtype=int,
    )


def _nan_running_mean(values: np.ndarray, window: int) -> np.ndarray:
    if window < 3:
        return values
    if window % 2 == 0:
        window += 1
    valid = np.isfinite(values).astype(float)
    numerator = np.convolve(np.where(np.isfinite(values), values, 0.0), np.ones(window), "same")
    denominator = np.convolve(valid, np.ones(window), "same")
    return numerator / np.where(denominator > 0, denominator, np.nan)


def observed_section_grid(
    dataset: xr.Dataset,
    variables: Iterable[str],
    *,
    horizontal_upsample: int = 8,
    vertical_upsample: int = 2,
    bottom_smoothing_points: int = 3,
) -> tuple[np.ndarray, np.ndarray, dict[str, np.ndarray], np.ndarray]:
    """Interpolate fields over the cast span and mask them with local bathymetry.

    The mask follows the high-resolution ``regdist``/``regbat`` product used in
    the original ABSGVEL handover, rather than inferring a staircase bottom
    from the last finite hydrographic grid cell.
    """
    variable_names = tuple(dict.fromkeys(variables))
    distance = np.asarray(dataset["distance"].values, float)
    depth = np.asarray(dataset["depth"].values, float)
    stations = np.asarray(dataset.attrs.get("stations", []), float)
    lower = float(np.nanmin(stations)) if stations.size else float(np.nanmin(distance))
    upper = float(np.nanmax(stations)) if stations.size else float(np.nanmax(distance))
    regdist = np.asarray(dataset.attrs.get("regdist", []), float)
    regbat = np.asarray(dataset.attrs.get("regbat", []), float)
    if regdist.size and regbat.size:
        valid_bottom = np.isfinite(regdist) & np.isfinite(regbat)
        lower = max(lower, float(np.nanmin(regdist[valid_bottom])))
        upper = min(upper, float(np.nanmax(regdist[valid_bottom])))
    finite_any = np.zeros(distance.size, dtype=bool)
    for variable in variable_names:
        finite_any |= np.any(np.isfinite(np.asarray(dataset[variable].values, float)), axis=0)
    if np.any(finite_any):
        lower = max(lower, float(np.nanmin(distance[finite_any])))
        upper = min(upper, float(np.nanmax(distance[finite_any])))
    if not upper > lower:
        raise ValueError(f"Empty plot domain for {dataset.attrs.get('section', '?')}.")

    source_count = int(np.count_nonzero((distance >= lower) & (distance <= upper)))
    horizontal_count = max(80, source_count * horizontal_upsample)
    vertical_count = max(depth.size, depth.size * vertical_upsample)
    plot_distance = np.linspace(lower, upper, horizontal_count)
    plot_depth = np.linspace(float(np.nanmin(depth)), float(np.nanmax(depth)), vertical_count)
    interpolated = dataset[list(variable_names)].interp(
        distance=plot_distance,
        depth=plot_depth,
        method="linear",
    )

    if regdist.size and regbat.size:
        valid_bottom = np.isfinite(regdist) & np.isfinite(regbat)
        order = np.argsort(regdist[valid_bottom])
        bottom = np.interp(
            plot_distance,
            regdist[valid_bottom][order],
            regbat[valid_bottom][order],
        )
        bottom = _nan_running_mean(bottom, bottom_smoothing_points)
        bottom = np.clip(bottom, plot_depth.min(), plot_depth.max())
    else:
        bottom = np.full(plot_distance.size, plot_depth.max())

    below_bottom = plot_depth[:, None] > bottom[None, :]
    fields: dict[str, np.ndarray] = {}
    for variable in variable_names:
        values = np.asarray(interpolated[variable].values, float).copy()
        values[below_bottom] = np.nan
        fields[variable] = values
    return plot_distance - lower, plot_depth, fields, bottom
