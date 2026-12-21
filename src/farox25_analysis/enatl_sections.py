"""Exact-section eNATL60 intermediates for FAROX25 model comparisons.

The expensive daily-file loop is deliberately isolated in :func:`process_cache`.
Figure and table stages only call :func:`load_cache`, which never starts the
processing implicitly.
"""

from __future__ import annotations

import gc
import hashlib
import json
import tempfile
from dataclasses import dataclass
from datetime import date, timedelta
from pathlib import Path
from typing import Any

import gsw
import numpy as np
import scipy.io as sio
import xarray as xr
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
from tqdm import tqdm

from .config import load_config
from .density_thresholds import (
    model_equivalent_threshold,
    model_thresholds,
)
from .paths import cache_path, data_path, enatl_data_dir
from .sections import SECTION_IDS, section_label
from .workflow import enatl_heavy_processing_enabled

EARTH_RADIUS_M = 6_371_000.0
FIELD_SUFFIXES = {"u": "U", "v": "V", "temperature": "T", "salinity": "S"}
FIELD_VARIABLES = {
    "u": "vozocrtx",
    "v": "vomecrty",
    "temperature": "votemper",
    "salinity": "vosaline",
}
CACHE_PREFIX = "enatl60_farox_exact_sections"
DIAGNOSTIC_CACHE_SCHEMA_VERSION = 4


@dataclass(frozen=True)
class SectionGeometry:
    """One station-bounded FAROX25 polyline on a uniform distance grid."""

    section_id: str
    label: str
    source_distance_km: np.ndarray
    source_longitude: np.ndarray
    source_latitude: np.ndarray
    distance_km: np.ndarray
    longitude: np.ndarray
    latitude: np.ndarray
    normal_east: np.ndarray
    normal_north: np.ndarray
    width_m: np.ndarray


def _date_range(start: date, end: date) -> list[date]:
    return [start + timedelta(days=offset) for offset in range((end - start).days + 1)]


def _horizontal_distance_m(
    longitude_a: np.ndarray,
    latitude_a: np.ndarray,
    longitude_b: np.ndarray,
    latitude_b: np.ndarray,
) -> np.ndarray:
    """Return short-range equirectangular distances in metres."""
    latitude_mid = np.deg2rad(0.5 * (latitude_a + latitude_b))
    east = np.deg2rad(longitude_b - longitude_a) * np.cos(latitude_mid)
    north = np.deg2rad(latitude_b - latitude_a)
    return EARTH_RADIUS_M * np.hypot(east, north)


def _point_widths_m(distance_km: np.ndarray) -> np.ndarray:
    """Trapezoidal integration weights for points along a section."""
    distance_m = np.asarray(distance_km, float) * 1000.0
    widths = np.empty_like(distance_m)
    widths[0] = 0.5 * (distance_m[1] - distance_m[0])
    widths[-1] = 0.5 * (distance_m[-1] - distance_m[-2])
    widths[1:-1] = 0.5 * (distance_m[2:] - distance_m[:-2])
    return widths


def _local_normals(longitude: np.ndarray, latitude: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return the left-hand normal to a west-to-east geographic polyline."""
    latitude_radians = np.deg2rad(latitude)
    east = np.gradient(np.deg2rad(longitude)) * np.cos(latitude_radians)
    north = np.gradient(np.deg2rad(latitude))
    magnitude = np.hypot(east, north)
    if np.any(magnitude == 0):
        raise ValueError("Section geometry contains a zero-length tangent.")
    tangent_east = east / magnitude
    tangent_north = north / magnitude
    normal_east = -tangent_north
    normal_north = tangent_east
    return normal_east, normal_north


def _station_span_geometry(section_id: str, spacing_km: float) -> SectionGeometry:
    hydrography = data_path(
        "ADCP_CTD_processed", "Hydrography", f"{section_id}_07_2025_datagrid.mat"
    )
    source = sio.loadmat(hydrography, squeeze_me=True, struct_as_record=False)
    x = np.asarray(source["X"], float)
    if x.ndim == 2:
        x = x[0, :]
    longitude = np.asarray(source["lon"], float).squeeze()
    latitude = np.asarray(source["lat"], float).squeeze()
    stations = np.asarray(source["distp"], float).ravel()
    stations = stations[np.isfinite(stations)]
    if not stations.size:
        raise ValueError(f"No station distances found in {hydrography}.")
    if np.ptp(stations) > 10.0 * np.ptp(x):
        stations = stations / 1000.0

    keep = (
        np.isfinite(x)
        & np.isfinite(longitude)
        & np.isfinite(latitude)
        & (x >= np.min(stations))
        & (x <= np.max(stations))
    )
    source_x = x[keep]
    source_lon = longitude[keep]
    source_lat = latitude[keep]
    if source_x.size < 2:
        raise ValueError(f"The station-bounded geometry is empty for {section_id}.")

    # Always expose model and observation sections from geographic west to east.
    if source_lon[-1] < source_lon[0]:
        source_x = source_x[::-1]
        source_lon = source_lon[::-1]
        source_lat = source_lat[::-1]
    segment_m = _horizontal_distance_m(
        source_lon[:-1], source_lat[:-1], source_lon[1:], source_lat[1:]
    )
    cumulative_km = np.concatenate(([0.0], np.cumsum(segment_m) / 1000.0))
    unique = np.concatenate(([True], np.diff(cumulative_km) > 1e-6))
    cumulative_km = cumulative_km[unique]
    source_lon = source_lon[unique]
    source_lat = source_lat[unique]

    target_km = np.arange(0.0, cumulative_km[-1], spacing_km)
    if not target_km.size or not np.isclose(target_km[-1], cumulative_km[-1]):
        target_km = np.append(target_km, cumulative_km[-1])
    target_lon = np.interp(target_km, cumulative_km, source_lon)
    target_lat = np.interp(target_km, cumulative_km, source_lat)
    normal_east, normal_north = _local_normals(target_lon, target_lat)
    return SectionGeometry(
        section_id=section_id,
        label=section_label(section_id),
        source_distance_km=cumulative_km,
        source_longitude=source_lon,
        source_latitude=source_lat,
        distance_km=target_km,
        longitude=target_lon,
        latitude=target_lat,
        normal_east=normal_east,
        normal_north=normal_north,
        width_m=_point_widths_m(target_km),
    )


def load_exact_geometries(config: dict[str, Any] | None = None) -> list[SectionGeometry]:
    """Load and uniformly resample the four processed FAROX25 transects."""
    config = config or load_config("enatl")
    comparison = config["section_comparison"]
    if comparison["geometry_source"] != "processed_station_span":
        raise ValueError("Only geometry_source='processed_station_span' is implemented.")
    spacing_km = float(comparison["horizontal_spacing_km"])
    return [_station_span_geometry(section_id, spacing_km) for section_id in SECTION_IDS]


def comparison_depth_m(config: dict[str, Any] | None = None) -> np.ndarray:
    """Return the configured common vertical comparison grid."""
    config = config or load_config("enatl")
    comparison = config["section_comparison"]
    minimum = float(comparison["comparison_depth_min_m"])
    maximum = float(comparison["comparison_depth_max_m"])
    step = float(comparison["comparison_depth_step_m"])
    return np.arange(minimum, maximum + 0.5 * step, step)


def cache_metadata(config: dict[str, Any], geometries: list[SectionGeometry]) -> dict[str, Any]:
    """Return the complete, canonical configuration represented by a cache."""
    analysis = config["analysis"]
    comparison = config["section_comparison"]
    data = config["data"]
    geometry = []
    for section in geometries:
        packed = np.column_stack((section.longitude, section.latitude)).round(8)
        geometry.append(
            {
                "section_id": section.section_id,
                "label": section.label,
                "coordinate_sha256": hashlib.sha256(packed.tobytes()).hexdigest(),
                "point_count": int(section.distance_km.size),
                "length_km": float(section.distance_km[-1]),
            }
        )
    thresholds = model_thresholds(config)
    return {
        "schema": "farox25.enatl_exact_sections",
        "schema_version": int(comparison["schema_version"]),
        "start_date": analysis["start_date"],
        "end_date": analysis["end_date"],
        "model_sigma0_thresholds_kg_m3": thresholds.tolist(),
        "model_equivalent_sigma0_threshold_kg_m3": model_equivalent_threshold(config),
        "threshold_dimension": "model_sigma0_threshold_kg_m3",
        "equation_of_state": analysis["equation_of_state"],
        "horizontal_spacing_km": float(comparison["horizontal_spacing_km"]),
        "comparison_depth_m": comparison_depth_m(config).tolist(),
        "july_months": list(comparison["july_months"]),
        "interpolation_order": int(comparison["interpolation_order"]),
        "crop_buffer_degrees": float(comparison["crop_buffer_degrees"]),
        "minimum_valid_day_fraction": float(comparison["minimum_valid_day_fraction"]),
        "geometry_source": comparison["geometry_source"],
        "velocity_destagger": comparison["velocity_destagger"],
        "velocity_rotation": comparison["velocity_rotation"],
        "horizontal_quadrature": comparison["horizontal_quadrature"],
        "comparison_mask": comparison["comparison_mask"],
        "daily_file_stem": data["daily_file_stem"],
        "horizontal_mesh": data["horizontal_mesh"],
        "vertical_mesh": data["vertical_mesh"],
        "mask": data["mask"],
        "positive_velocity_direction": "left normal to west-to-east section (northeastward)",
        # Schema-v4 identity contains this legacy description. The operands
        # are Absolute Salinity and Conservative Temperature, as verified in
        # docs/a2_teos10_consistency.md and its thermodynamic_sources.json.
        # Preserve the literal to avoid invalidating the unchanged caches.
        "density_mean_method": "mean of daily gsw.sigma0(salinity, potential_temperature)",
        "geometry": geometry,
    }


def exact_sections_cache_path(
    config: dict[str, Any] | None = None,
    geometries: list[SectionGeometry] | None = None,
) -> Path:
    """Return the versioned exact-section cache path."""
    config = config or load_config("enatl")
    geometries = geometries or load_exact_geometries(config)
    metadata = cache_metadata(config, geometries)
    canonical = json.dumps(metadata, sort_keys=True, separators=(",", ":"))
    tag = hashlib.sha256(canonical.encode()).hexdigest()[:12]
    version = metadata["schema_version"]
    return cache_path(f"{CACHE_PREFIX}_v{version}_{tag}.npz")


def diagnostic_cache_paths(config: dict[str, Any] | None = None) -> dict[str, Path]:
    """Return versioned paths for the control-volume and along-channel caches."""
    config = config or load_config("enatl")
    analysis = config["analysis"]
    control_volume = config["control_volume"]
    common = {
        "schema_version": DIAGNOSTIC_CACHE_SCHEMA_VERSION,
        "control_volume": control_volume,
        "model_sigma0_thresholds_kg_m3": model_thresholds(config).tolist(),
        "model_equivalent_sigma0_threshold_kg_m3": model_equivalent_threshold(config),
        "start_date": analysis["start_date"],
        "end_date": analysis["end_date"],
        "equation_of_state": analysis["equation_of_state"],
    }

    def tagged_path(prefix: str, metadata: dict[str, Any]) -> Path:
        canonical = json.dumps(metadata, sort_keys=True, separators=(",", ":"))
        tag = hashlib.sha256(canonical.encode()).hexdigest()[:12]
        return cache_path(
            f"{prefix}_v{DIAGNOSTIC_CACHE_SCHEMA_VERSION}_{analysis['equation_of_state']}_{tag}.npz"
        )

    return {
        "control_volume": tagged_path("enatl60_control_volume_budget", common),
        "along_channel": tagged_path(
            "enatl60_along_channel",
            {**common, "downstream_bins": int(analysis["downstream_bins"])},
        ),
    }


def _daily_file_stem(day: date, configured: str) -> str:
    return (
        configured.replace("YYYY", f"{day.year:04d}")
        .replace("MM", f"{day.month:02d}")
        .replace("DD", f"{day.day:02d}")
    )


def daily_field_path(day: date, field: str, config: dict[str, Any] | None = None) -> Path:
    """Return one configured daily model-field path."""
    config = config or load_config("enatl")
    stem = _daily_file_stem(day, config["data"]["daily_file_stem"])
    return enatl_data_dir() / f"{stem}.1d_{FIELD_SUFFIXES[field]}.nc"


def preflight(
    config: dict[str, Any] | None = None, *, check_headers: bool = True
) -> dict[str, Any]:
    """Validate manuscript-model inputs without loading model field arrays."""
    config = config or load_config("enatl")
    data = config["data"]
    analysis = config["analysis"]
    start = date.fromisoformat(analysis["start_date"])
    end = date.fromisoformat(analysis["end_date"])
    dates = _date_range(start, end)
    directory = enatl_data_dir()
    required_static = [
        directory / data["horizontal_mesh"],
        directory / data["vertical_mesh"],
        directory / data["mask"],
    ]
    missing_static = [str(path) for path in required_static if not path.is_file()]
    empty_static = [
        str(path) for path in required_static if path.is_file() and path.stat().st_size == 0
    ]

    missing_daily: list[str] = []
    empty_daily: list[str] = []
    for day in dates:
        for field in FIELD_SUFFIXES:
            path = daily_field_path(day, field, config)
            if not path.is_file():
                missing_daily.append(str(path))
            elif path.stat().st_size == 0:
                empty_daily.append(str(path))

    header_errors: list[str] = []
    if check_headers and not missing_static and not empty_static:
        expected_static = {
            required_static[0]: {"nav_lon", "nav_lat"},
            required_static[1]: {"e3t_0", "gdept_1d"},
            required_static[2]: {"tmask"},
        }
        for path, variables in expected_static.items():
            try:
                with xr.open_dataset(path, decode_times=False) as dataset:
                    absent = variables.difference(dataset.variables)
                    if absent:
                        header_errors.append(f"{path}: missing {sorted(absent)}")
            except Exception as exc:  # pragma: no cover - backend-specific errors
                header_errors.append(f"{path}: {exc}")
    if check_headers and not missing_daily and not empty_daily:
        first_day = dates[0]
        for field, variable in FIELD_VARIABLES.items():
            path = daily_field_path(first_day, field, config)
            try:
                with xr.open_dataset(path, decode_times=False) as dataset:
                    if variable not in dataset:
                        header_errors.append(f"{path}: missing {variable}")
            except Exception as exc:  # pragma: no cover - backend-specific errors
                header_errors.append(f"{path}: {exc}")

    geometries = load_exact_geometries(config)
    return {
        "ok": not (missing_static or empty_static or missing_daily or empty_daily or header_errors),
        "data_directory": str(directory),
        "date_count": len(dates),
        "daily_file_count": len(dates) * len(FIELD_SUFFIXES),
        "model_sigma0_thresholds_kg_m3": model_thresholds(config).tolist(),
        "model_equivalent_sigma0_threshold_kg_m3": model_equivalent_threshold(config),
        "missing_static": missing_static,
        "empty_static": empty_static,
        "missing_daily": missing_daily,
        "empty_daily": empty_daily,
        "header_errors": header_errors,
        "sections": [
            {
                "section_id": geometry.section_id,
                "points": int(geometry.distance_km.size),
                "length_km": float(geometry.distance_km[-1]),
            }
            for geometry in geometries
        ],
        "cache_paths": {
            "exact_sections": str(exact_sections_cache_path(config, geometries)),
            **{key: str(path) for key, path in diagnostic_cache_paths(config).items()},
        },
    }


def format_preflight(result: dict[str, Any]) -> str:
    """Format a compact human-readable preflight report."""
    lines = [
        f"eNATL60 directory: {result['data_directory']}",
        f"Daily inputs: {result['daily_file_count']} files for {result['date_count']} days",
        "Production eNATL60 sigma0 threshold: "
        + ", ".join(f"{value:.3f}" for value in result["model_sigma0_thresholds_kg_m3"])
        + " kg m-3",
        "Hydrographically calibrated threshold: "
        f"{result['model_equivalent_sigma0_threshold_kg_m3']:.3f} kg m-3",
        "Exact FAROX25 section grids:",
    ]
    for section in result["sections"]:
        lines.append(
            f"  {section['section_id']}: {section['points']} points, {section['length_km']:.1f} km"
        )
    for key, label in (
        ("missing_static", "Missing static files"),
        ("empty_static", "Empty static files"),
        ("missing_daily", "Missing daily files"),
        ("empty_daily", "Empty daily files"),
        ("header_errors", "Header errors"),
    ):
        values = result[key]
        if values:
            lines.append(f"{label}: {len(values)}")
            lines.extend(f"  {value}" for value in values[:10])
            if len(values) > 10:
                lines.append(f"  ... and {len(values) - 10} more")
    lines.append("Target caches:")
    for key, path in result["cache_paths"].items():
        lines.append(f"  {key}: {path}")
    lines.append("Preflight passed." if result["ok"] else "Preflight failed.")
    return "\n".join(lines)


def _fractional_grid_indices(
    nav_lon: np.ndarray,
    nav_lat: np.ndarray,
    target_lon: np.ndarray,
    target_lat: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Invert a smooth curvilinear lon/lat grid to fractional row/column indices."""
    cosine = np.cos(np.deg2rad(np.nanmean(target_lat)))
    tree = cKDTree(np.column_stack((nav_lon.ravel() * cosine, nav_lat.ravel())))
    _, flat = tree.query(np.column_stack((target_lon * cosine, target_lat)))
    rows, columns = np.unravel_index(flat, nav_lon.shape)
    rows = rows.astype(float)
    columns = columns.astype(float)

    lon_row, lon_column = np.gradient(nav_lon)
    lat_row, lat_column = np.gradient(nav_lat)
    for _ in range(4):
        coordinates = [rows, columns]
        current_lon = map_coordinates(nav_lon, coordinates, order=1, mode="nearest")
        current_lat = map_coordinates(nav_lat, coordinates, order=1, mode="nearest")
        a = map_coordinates(lon_row, coordinates, order=1, mode="nearest") * cosine
        b = map_coordinates(lon_column, coordinates, order=1, mode="nearest") * cosine
        c = map_coordinates(lat_row, coordinates, order=1, mode="nearest")
        d = map_coordinates(lat_column, coordinates, order=1, mode="nearest")
        residual_lon = (target_lon - current_lon) * cosine
        residual_lat = target_lat - current_lat
        determinant = a * d - b * c
        safe = np.abs(determinant) > 1e-12
        delta_row = np.zeros_like(rows)
        delta_column = np.zeros_like(columns)
        delta_row[safe] = (
            residual_lon[safe] * d[safe] - b[safe] * residual_lat[safe]
        ) / determinant[safe]
        delta_column[safe] = (
            a[safe] * residual_lat[safe] - residual_lon[safe] * c[safe]
        ) / determinant[safe]
        rows = np.clip(rows + delta_row, 0, nav_lon.shape[0] - 1)
        columns = np.clip(columns + delta_column, 0, nav_lon.shape[1] - 1)
    return rows, columns


def _sample_3d(values: np.ndarray, rows: np.ndarray, columns: np.ndarray, order: int) -> np.ndarray:
    nz = values.shape[0]
    shape = (nz, rows.size)
    levels = np.broadcast_to(np.arange(nz, dtype=float)[:, None], shape)
    row_grid = np.broadcast_to(rows[None, :], shape)
    column_grid = np.broadcast_to(columns[None, :], shape)
    return map_coordinates(
        values,
        [levels, row_grid, column_grid],
        order=order,
        mode="constant",
        cval=np.nan,
        prefilter=False,
    )


def _sample_2d(values: np.ndarray, rows: np.ndarray, columns: np.ndarray) -> np.ndarray:
    return map_coordinates(values, [rows, columns], order=1, mode="nearest", prefilter=False)


def _grid_i_axis(nav_lon: np.ndarray, nav_lat: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return east/north components of the model grid's local i direction."""
    latitude_radians = np.deg2rad(nav_lat)
    east = np.gradient(np.deg2rad(nav_lon), axis=1) * np.cos(latitude_radians)
    north = np.gradient(np.deg2rad(nav_lat), axis=1)
    magnitude = np.hypot(east, north)
    return east / magnitude, north / magnitude


def _destagger_to_t(u: np.ndarray, v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    u_t = np.empty_like(u)
    u_t[:, :, 0] = u[:, :, 0]
    u_t[:, :, 1:] = 0.5 * (u[:, :, :-1] + u[:, :, 1:])
    v_t = np.empty_like(v)
    v_t[:, 0, :] = v[:, 0, :]
    v_t[:, 1:, :] = 0.5 * (v[:, :-1, :] + v[:, 1:, :])
    return u_t, v_t


def _initialize_accumulators(shape: tuple[int, int]) -> dict[str, np.ndarray]:
    output: dict[str, np.ndarray] = {}
    for period in ("annual", "july"):
        for variable in ("temperature", "salinity", "sigma0", "velocity"):
            output[f"{period}_{variable}_sum"] = np.zeros(shape, dtype=np.float64)
            output[f"{period}_{variable}_sum_square"] = np.zeros(shape, dtype=np.float64)
            output[f"{period}_{variable}_count"] = np.zeros(shape, dtype=np.uint16)
    return output


def _accumulate(
    accumulators: dict[str, np.ndarray], period: str, variable: str, values: np.ndarray
) -> None:
    finite = np.isfinite(values)
    prefix = f"{period}_{variable}"
    accumulators[f"{prefix}_sum"] += np.where(finite, values, 0.0)
    accumulators[f"{prefix}_sum_square"] += np.where(finite, values**2, 0.0)
    accumulators[f"{prefix}_count"] += finite.astype(np.uint16)


def _interface_depth(sigma0: np.ndarray, depth_m: np.ndarray, threshold: float) -> np.ndarray:
    output = np.full(sigma0.shape[1], np.nan, dtype=np.float32)
    for column in range(sigma0.shape[1]):
        density = sigma0[:, column]
        valid = np.isfinite(density) & np.isfinite(depth_m)
        density = density[valid]
        depth = depth_m[valid]
        if not density.size:
            continue
        crossings = np.flatnonzero(density >= threshold)
        if not crossings.size:
            continue
        index = int(crossings[0])
        if index == 0:
            output[column] = max(0.0, float(depth[0]))
            continue
        lower_density, upper_density = density[index - 1 : index + 1]
        lower_depth, upper_depth = depth[index - 1 : index + 1]
        if upper_density == lower_density:
            output[column] = upper_depth
        else:
            fraction = (threshold - lower_density) / (upper_density - lower_density)
            output[column] = lower_depth + fraction * (upper_depth - lower_depth)
    return output


def _daily_transport(
    velocity: np.ndarray,
    sigma0: np.ndarray,
    thickness_m: np.ndarray,
    width_m: np.ndarray,
    threshold: float,
    dense: bool,
) -> tuple[float, float, float, float]:
    layer = sigma0 >= threshold if dense else sigma0 < threshold
    valid = layer & np.isfinite(velocity) & np.isfinite(thickness_m)
    area_m2 = thickness_m * width_m[None, :]
    positive = float(np.nansum(np.where(valid & (velocity > 0), velocity * area_m2, 0.0)))
    negative = float(np.nansum(np.where(valid & (velocity < 0), velocity * area_m2, 0.0)))
    positive /= 1e6
    negative /= 1e6
    net = positive + negative
    gross = positive + abs(negative)
    unidirectionality = abs(net) / gross if gross > 0 else np.nan
    return positive, negative, net, unidirectionality


def _finish_statistics(
    accumulators: dict[str, np.ndarray],
    period_days: dict[str, int],
    minimum_fraction: float,
) -> dict[str, np.ndarray]:
    output: dict[str, np.ndarray] = {}
    for period in ("annual", "july"):
        minimum_count = int(np.ceil(minimum_fraction * period_days[period]))
        for variable in ("temperature", "salinity", "sigma0", "velocity"):
            prefix = f"{period}_{variable}"
            count = accumulators[f"{prefix}_count"]
            denominator = np.maximum(count, 1)
            mean = accumulators[f"{prefix}_sum"] / denominator
            variance = accumulators[f"{prefix}_sum_square"] / denominator - mean**2
            valid = count >= minimum_count
            output[f"{prefix}_mean"] = np.where(valid, mean, np.nan).astype(np.float32)
            output[f"{prefix}_std"] = np.where(
                valid, np.sqrt(np.maximum(variance, 0.0)), np.nan
            ).astype(np.float32)
            output[f"{prefix}_count"] = count
    for period in ("annual", "july"):
        output[f"{period}_sigma0_from_mean_ts"] = gsw.sigma0(
            output[f"{period}_salinity_mean"], output[f"{period}_temperature_mean"]
        ).astype(np.float32)
    return output


def _read_daily_crop(path: Path, variable: str, crop: tuple[slice, slice]) -> np.ndarray:
    y_slice, x_slice = crop
    with xr.open_dataset(path, decode_times=False) as dataset:
        data = dataset[variable].isel(time_counter=0, y=y_slice, x=x_slice)
        return np.asarray(data.values, dtype=np.float32)


def process_cache(*, force: bool = False) -> Path:
    """Run the expensive exact-section daily loop and save its compact cache."""
    if not enatl_heavy_processing_enabled():
        raise RuntimeError("Heavy eNATL60 processing is disabled. Use scripts/process_enatl60.py.")
    config = load_config("enatl")
    comparison = config["section_comparison"]
    analysis = config["analysis"]
    geometries = load_exact_geometries(config)
    output_path = exact_sections_cache_path(config, geometries)
    if output_path.is_file() and not force:
        print(f"Exact-section cache already exists: {output_path}")
        return output_path

    report = preflight(config)
    if not report["ok"]:
        raise FileNotFoundError(format_preflight(report))

    start = date.fromisoformat(analysis["start_date"])
    end = date.fromisoformat(analysis["end_date"])
    dates = _date_range(start, end)
    july_months = {int(month) for month in comparison["july_months"]}
    thresholds = model_thresholds(config)
    order = int(comparison["interpolation_order"])
    buffer = float(comparison["crop_buffer_degrees"])
    minimum_fraction = float(comparison["minimum_valid_day_fraction"])
    model_directory = enatl_data_dir()
    horizontal_path = model_directory / config["data"]["horizontal_mesh"]
    vertical_path = model_directory / config["data"]["vertical_mesh"]
    mask_path = model_directory / config["data"]["mask"]

    with xr.open_dataset(horizontal_path, decode_times=False) as horizontal:
        nav_lon_full = np.asarray(horizontal["nav_lon"].values, dtype=np.float32)
        nav_lat_full = np.asarray(horizontal["nav_lat"].values, dtype=np.float32)
    all_lon = np.concatenate([geometry.longitude for geometry in geometries])
    all_lat = np.concatenate([geometry.latitude for geometry in geometries])
    region = (
        (nav_lon_full >= np.min(all_lon) - buffer)
        & (nav_lon_full <= np.max(all_lon) + buffer)
        & (nav_lat_full >= np.min(all_lat) - buffer)
        & (nav_lat_full <= np.max(all_lat) + buffer)
    )
    rows, columns = np.where(region)
    if not rows.size:
        raise ValueError("The exact FAROX25 sections do not overlap the model grid.")
    y_slice = slice(max(0, int(rows.min()) - 2), min(region.shape[0], int(rows.max()) + 3))
    x_slice = slice(max(0, int(columns.min()) - 2), min(region.shape[1], int(columns.max()) + 3))
    nav_lon = nav_lon_full[y_slice, x_slice]
    nav_lat = nav_lat_full[y_slice, x_slice]
    grid_i_east, grid_i_north = _grid_i_axis(nav_lon, nav_lat)

    with xr.open_dataset(vertical_path, decode_times=False) as vertical:
        depth_m = np.asarray(vertical["gdept_1d"].values, dtype=np.float32).squeeze()
        thickness = np.asarray(
            vertical["e3t_0"].isel(t=0, y=y_slice, x=x_slice).values,
            dtype=np.float32,
        )
    with xr.open_dataset(mask_path, decode_times=False) as mask_dataset:
        tmask = np.asarray(
            mask_dataset["tmask"].isel(t=0, y=y_slice, x=x_slice).values,
            dtype=bool,
        )

    section_state: list[dict[str, Any]] = []
    for geometry in geometries:
        section_rows, section_columns = _fractional_grid_indices(
            nav_lon, nav_lat, geometry.longitude, geometry.latitude
        )
        wet_fraction = _sample_3d(tmask.astype(np.float32), section_rows, section_columns, order)
        thickness_section = _sample_3d(thickness, section_rows, section_columns, order)
        thickness_section[wet_fraction < 0.999] = np.nan
        state: dict[str, Any] = {
            "geometry": geometry,
            "rows": section_rows,
            "columns": section_columns,
            "wet_fraction": wet_fraction,
            "thickness_m": thickness_section.astype(np.float32),
            "grid_i_east": _sample_2d(grid_i_east, section_rows, section_columns),
            "grid_i_north": _sample_2d(grid_i_north, section_rows, section_columns),
            "accumulators": _initialize_accumulators((depth_m.size, geometry.distance_km.size)),
            "daily": {
                key: np.full((thresholds.size, len(dates)), np.nan, dtype=np.float32)
                for layer in ("dense", "light")
                for key in (
                    f"{layer}_positive_transport_sv",
                    f"{layer}_negative_transport_sv",
                    f"{layer}_net_transport_sv",
                    f"{layer}_unidirectionality",
                )
            },
            "interface_depth_m": np.full(
                (thresholds.size, len(dates), geometry.distance_km.size),
                np.nan,
                dtype=np.float32,
            ),
            "dense_layer_thickness_m": np.full(
                (thresholds.size, len(dates), geometry.distance_km.size),
                np.nan,
                dtype=np.float32,
            ),
        }
        section_state.append(state)

    period_days = {"annual": 0, "july": 0}
    print(
        f"Processing {len(dates)} model days on the four exact FAROX25 sections; "
        f"thresholds={thresholds.tolist()} kg m-3; cache will be {output_path.name}."
    )
    crop = (y_slice, x_slice)
    for day_index, day in enumerate(tqdm(dates, desc="eNATL60 exact sections")):
        u = _read_daily_crop(daily_field_path(day, "u", config), FIELD_VARIABLES["u"], crop)
        v = _read_daily_crop(daily_field_path(day, "v", config), FIELD_VARIABLES["v"], crop)
        temperature = _read_daily_crop(
            daily_field_path(day, "temperature", config),
            FIELD_VARIABLES["temperature"],
            crop,
        )
        salinity = _read_daily_crop(
            daily_field_path(day, "salinity", config), FIELD_VARIABLES["salinity"], crop
        )
        u_t, v_t = _destagger_to_t(u, v)
        u_t = np.where(tmask, u_t, np.nan)
        v_t = np.where(tmask, v_t, np.nan)
        temperature = np.where(tmask, temperature, np.nan)
        salinity = np.where(tmask, salinity, np.nan)

        periods = ["annual"]
        period_days["annual"] += 1
        if day.month in july_months:
            periods.append("july")
            period_days["july"] += 1
        for state in section_state:
            rows = state["rows"]
            columns = state["columns"]
            wet = state["wet_fraction"] >= 0.999
            u_section = _sample_3d(u_t, rows, columns, order)
            v_section = _sample_3d(v_t, rows, columns, order)
            temperature_section = _sample_3d(temperature, rows, columns, order)
            salinity_section = _sample_3d(salinity, rows, columns, order)
            for values in (u_section, v_section, temperature_section, salinity_section):
                values[~wet] = np.nan

            east = (
                u_section * state["grid_i_east"][None, :]
                - v_section * state["grid_i_north"][None, :]
            )
            north = (
                u_section * state["grid_i_north"][None, :]
                + v_section * state["grid_i_east"][None, :]
            )
            geometry = state["geometry"]
            normal_velocity = (
                east * geometry.normal_east[None, :] + north * geometry.normal_north[None, :]
            )
            sigma0 = gsw.sigma0(salinity_section, temperature_section).astype(np.float32)
            variables = {
                "temperature": temperature_section,
                "salinity": salinity_section,
                "sigma0": sigma0,
                "velocity": normal_velocity,
            }
            for period in periods:
                for variable, values in variables.items():
                    _accumulate(state["accumulators"], period, variable, values)

            valid_column = np.any(np.isfinite(sigma0) & np.isfinite(state["thickness_m"]), axis=0)
            for threshold_number, threshold in enumerate(thresholds):
                for dense, layer in ((True, "dense"), (False, "light")):
                    transport = _daily_transport(
                        normal_velocity,
                        sigma0,
                        state["thickness_m"],
                        geometry.width_m,
                        float(threshold),
                        dense,
                    )
                    for name, value in zip(
                        (
                            "positive_transport_sv",
                            "negative_transport_sv",
                            "net_transport_sv",
                            "unidirectionality",
                        ),
                        transport,
                        strict=True,
                    ):
                        state["daily"][f"{layer}_{name}"][threshold_number, day_index] = value
                state["interface_depth_m"][threshold_number, day_index] = _interface_depth(
                    sigma0, depth_m, float(threshold)
                )
                dense_thickness = np.nansum(
                    np.where(
                        sigma0 >= threshold,
                        state["thickness_m"],
                        np.nan,
                    ),
                    axis=0,
                )
                state["dense_layer_thickness_m"][threshold_number, day_index] = np.where(
                    valid_column, dense_thickness, np.nan
                )
        del u, v, temperature, salinity, u_t, v_t
        gc.collect()

    metadata = cache_metadata(config, geometries)
    metadata["annual_day_count"] = period_days["annual"]
    metadata["july_day_count"] = period_days["july"]
    save: dict[str, Any] = {
        "metadata_json": json.dumps(metadata, sort_keys=True),
        "dates": np.asarray([day.isoformat() for day in dates]),
        "model_sigma0_thresholds_kg_m3": thresholds,
        "native_depth_m": depth_m,
        "comparison_depth_m": comparison_depth_m(config),
        "section_count": np.asarray(len(section_state), dtype=np.int16),
    }
    for index, state in enumerate(section_state):
        geometry = state["geometry"]
        prefix = f"s{index}_"
        save.update(
            {
                f"{prefix}section_id": geometry.section_id,
                f"{prefix}label": geometry.label,
                f"{prefix}distance_km": geometry.distance_km,
                f"{prefix}longitude": geometry.longitude,
                f"{prefix}latitude": geometry.latitude,
                f"{prefix}normal_east": geometry.normal_east,
                f"{prefix}normal_north": geometry.normal_north,
                f"{prefix}width_m": geometry.width_m,
                f"{prefix}native_cell_thickness_m": state["thickness_m"],
                f"{prefix}bathymetry_m": np.nansum(state["thickness_m"], axis=0),
                f"{prefix}daily_interface_depth_m_by_threshold": state["interface_depth_m"],
                f"{prefix}daily_dense_layer_thickness_m_by_threshold": state[
                    "dense_layer_thickness_m"
                ],
            }
        )
        statistics = _finish_statistics(state["accumulators"], period_days, minimum_fraction)
        for key, values in statistics.items():
            save[f"{prefix}{key}"] = values
        for key, values in state["daily"].items():
            save[f"{prefix}daily_{key}_by_threshold"] = values

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        prefix=f".{output_path.stem}_", suffix=".npz", dir=output_path.parent, delete=False
    ) as stream:
        temporary = Path(stream.name)
    try:
        np.savez_compressed(temporary, **save)
        temporary.replace(output_path)
    finally:
        if temporary.exists():
            temporary.unlink()
    print(f"Exact-section cache saved: {output_path}")
    return output_path


def load_cache(path: Path | None = None) -> dict[str, Any]:
    """Load a completed exact-section cache into a structured dictionary."""
    path = path or exact_sections_cache_path()
    if not path.is_file():
        raise FileNotFoundError(
            f"Missing exact-section cache {path.name}. Run `uv run python "
            "scripts/process_enatl60.py` first."
        )
    with np.load(path, allow_pickle=False) as archive:
        metadata = json.loads(str(archive["metadata_json"]))
        thresholds = np.asarray(archive["model_sigma0_thresholds_kg_m3"], dtype=float).copy()
        if thresholds.shape != (1,):
            raise ValueError(
                "The current exact-section schema requires exactly one calibrated "
                "eNATL60 density threshold."
            )
        primary_threshold = float(metadata["model_equivalent_sigma0_threshold_kg_m3"])
        if not np.isclose(thresholds[0], primary_threshold, rtol=0.0, atol=1e-9):
            raise ValueError("Cache threshold coordinate and metadata disagree.")
        primary_index = 0
        shared = {
            "path": path,
            "metadata": metadata,
            "dates": archive["dates"].astype(str),
            "model_sigma0_thresholds_kg_m3": thresholds,
            "model_equivalent_sigma0_threshold_kg_m3": primary_threshold,
            "model_equivalent_threshold_index": primary_index,
            "native_depth_m": archive["native_depth_m"].copy(),
            "comparison_depth_m": archive["comparison_depth_m"].copy(),
        }
        sections = []
        for index in range(int(archive["section_count"])):
            prefix = f"s{index}_"
            section = {
                key[len(prefix) :]: archive[key].copy()
                for key in archive.files
                if key.startswith(prefix)
            }
            section["section_id"] = str(section["section_id"])
            section["label"] = str(section["label"])
            for key, values in tuple(section.items()):
                if not key.endswith("_by_threshold"):
                    continue
                if values.shape[0] != thresholds.size:
                    raise ValueError(
                        f"{key} has {values.shape[0]} thresholds; expected {thresholds.size}."
                    )
                section[key.removesuffix("_by_threshold")] = values[primary_index]
            sections.append(section)
    shared["sections"] = sections
    return shared
