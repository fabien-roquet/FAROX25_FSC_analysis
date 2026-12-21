"""Simple fixed-footprint ADT comparison for the FAROX25 survey (A4).

Writes two small comparison tables, the native-cell inventory, one diagnostic
figure and provenance. Uses local data; does not change manuscript products.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import cmocean
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.colors import TwoSlopeNorm
from matplotlib.path import Path as Polygon
from matplotlib.ticker import FuncFormatter
from scipy.io import loadmat

from farox25_analysis.config import load_config
from farox25_analysis.paths import artifact_dir, data_path, project_root
from farox25_analysis.reproduce import validate_inputs


def sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def survey_tracks(config: dict) -> tuple[list[np.ndarray], list[Path]]:
    """Use the supplied section tracks between their first and last casts."""
    tracks, paths = [], []
    for section in config["cruise"]["sections"]:
        path = data_path("ADCP_CTD_processed/Hydrography", f"{section}_07_2025_datagrid.mat")
        source = loadmat(path, squeeze_me=True)
        x = np.asarray(source["X"][0], float)
        station = np.asarray(source["distp"], float)
        positions = np.linspace(station.min(), station.max(), 300)
        longitude = np.interp(positions, x, source["lon"])
        latitude = np.interp(positions, x, source["lat"])
        track = np.column_stack([longitude, latitude])
        if track[-1, 0] < track[0, 0]:
            track = track[::-1]
        tracks.append(track)
        paths.append(path)
    return tracks, paths


def cell_areas(longitude: np.ndarray, latitude: np.ndarray) -> np.ndarray:
    """Spherical cell areas on the original regular DUACS coordinate grid."""

    def edges(values):
        result = np.empty(values.size + 1)
        result[1:-1] = (values[1:] + values[:-1]) / 2
        result[0] = values[0] - (values[1] - values[0]) / 2
        result[-1] = values[-1] + (values[-1] - values[-2]) / 2
        return np.deg2rad(result)

    return 6_371_000.0**2 * (
        np.diff(np.sin(edges(latitude)))[:, None] * np.diff(edges(longitude))[None, :]
    )


def compare_maps(reference: np.ndarray, current: np.ndarray, weights: np.ndarray) -> dict:
    """Descriptive spatial statistics; grid cells are not independent replicates."""
    weights = weights / weights.sum()

    def mean(values):
        return float(np.sum(weights * values))

    first_mean, current_mean = mean(reference), mean(current)
    first_anomaly, current_anomaly = reference - first_mean, current - current_mean
    first_std = np.sqrt(mean(first_anomaly**2))
    current_std = np.sqrt(mean(current_anomaly**2))
    difference = current - reference
    average_change = mean(difference)
    rms = np.sqrt(mean(difference**2))
    pattern_rms = np.sqrt(mean((difference - average_change) ** 2))
    np.testing.assert_allclose(rms**2, average_change**2 + pattern_rms**2, atol=1e-15)
    return {
        "spatial_pattern_correlation": mean(first_anomaly * current_anomaly)
        / (first_std * current_std),
        "mean_adt_cm": 100 * current_mean,
        "mean_change_cm": 100 * average_change,
        "rms_change_cm": 100 * rms,
        "rms_pattern_change_cm": 100 * pattern_rms,
        "spatial_standard_deviation_cm": 100 * current_std,
        "spatial_range_cm": 100 * (current.max() - current.min()),
    }


def plot_comparison(adt, mask, tracks, polygons, end_date: str, bathymetry_path, output):
    longitude, latitude = adt.longitude.values, adt.latitude.values
    first = adt.isel(time=0).values * 100
    last = adt.sel(time=end_date).values * 100
    difference = last - first
    limits = np.r_[first[mask], last[mask]]
    levels = np.arange(2 * np.floor(limits.min() / 2), 2 * np.ceil(limits.max() / 2) + 1, 2)
    change_limit = max(1.0, float(np.ceil(np.max(abs(difference[mask])))))
    locations = np.vstack(tracks)
    extent = [
        locations[:, 0].min() - 0.3,
        locations[:, 0].max() + 0.3,
        locations[:, 1].min() - 0.15,
        locations[:, 1].max() + 0.15,
    ]
    with xr.open_dataset(bathymetry_path) as ds:
        bathymetry = ds.elevation.sel(lon=slice(*extent[:2]), lat=slice(*extent[2:])).load()
    figure, axes = plt.subplots(1, 3, figsize=(15, 5.2), layout="constrained")
    colors, changes = None, None
    dates = [str(adt.time.values[0])[:10], end_date]
    for index, (axis, values) in enumerate(zip(axes, [first, last, difference], strict=True)):
        selected = np.ma.masked_where(~mask, values)
        if index < 2:
            colors = axis.contourf(
                longitude, latitude, selected, levels=levels, cmap=cmocean.cm.thermal, extend="both"
            )
            lines = axis.contour(
                longitude, latitude, selected, levels=levels[::2], colors="0.25", linewidths=0.6
            )
            axis.clabel(lines, fmt="%.0f", fontsize=9)
        else:
            changes = axis.pcolormesh(
                longitude,
                latitude,
                selected,
                cmap=cmocean.cm.balance,
                norm=TwoSlopeNorm(vmin=-change_limit, vcenter=0, vmax=change_limit),
                shading="nearest",
            )
        if bool((bathymetry.values > 0).any()):
            axis.contourf(
                bathymetry.lon,
                bathymetry.lat,
                bathymetry,
                levels=[0, float(bathymetry.max()) + 1],
                colors=["0.82"],
            )
        for polygon in polygons:
            axis.plot(polygon[:, 0], polygon[:, 1], color="0.25", linewidth=0.6)
        for track in tracks:
            axis.plot(track[:, 0], track[:, 1], color="black", linewidth=1.0)
        axis.set(xlim=extent[:2], ylim=extent[2:], xlabel="Longitude")
        axis.set_aspect(1 / np.cos(np.deg2rad(locations[:, 1].mean())))
        axis.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{abs(value):g}°W"))
        axis.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}°N"))
        axis.tick_params(labelsize=10)
        axis.grid(alpha=0.2)
        title = (
            pd.Timestamp(dates[index]).strftime("%d %B %Y").lstrip("0")
            if index < 2
            else "Change over four days"
        )
        axis.set_title(f"({chr(97 + index)}) {title}", fontsize=12)
    axes[0].set_ylabel("Latitude")
    figure.colorbar(
        colors, ax=axes[:2], orientation="horizontal", shrink=0.85, pad=0.03, label="ADT (cm)"
    )
    figure.colorbar(
        changes,
        ax=axes[2],
        orientation="horizontal",
        shrink=0.85,
        pad=0.03,
        label="ADT change (cm)",
    )
    figure.savefig(output, dpi=200, bbox_inches="tight")
    plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    validate_inputs()
    config = load_config("observations")
    dates = sorted({day for days in config["cruise"]["section_dates"].values() for day in days})
    start, end = dates[0], dates[-1]
    four_day_end = str((pd.Timestamp(start) + pd.Timedelta(days=4)).date())
    output = args.output_dir or artifact_dir() / "diagnostics/a4_survey_adt_2026-11-12"
    output.mkdir(parents=True, exist_ok=True)
    tracks, paths = survey_tracks(config)
    adt_path = data_path(config["data"]["adt"])
    with xr.open_dataset(adt_path) as ds:
        adt = ds.adt.sel(time=slice(start, end)).transpose("time", "latitude", "longitude").load()
    expected = pd.date_range(start, end, freq="D")
    if not np.array_equal(
        adt.time.values.astype("datetime64[D]"), expected.values.astype("datetime64[D]")
    ):
        raise ValueError("The complete daily occupation window is not available")
    longitude, latitude = np.meshgrid(adt.longitude.values, adt.latitude.values)
    inside = np.zeros(longitude.shape, bool)
    polygons = []
    for first, second in zip(tracks[:-1], tracks[1:], strict=True):
        polygon = np.vstack([first, second[::-1], first[0]])
        polygons.append(polygon)
        inside |= (
            Polygon(polygon)
            .contains_points(np.column_stack([longitude.ravel(), latitude.ravel()]))
            .reshape(inside.shape)
        )
    values = np.asarray(adt.values, float)
    mask = inside & np.isfinite(values).all(axis=0)
    if not mask.any():
        raise ValueError("No common wet DUACS cells in the survey footprint")
    areas = cell_areas(adt.longitude.values.astype(float), adt.latitude.values.astype(float))
    weights = areas[mask]
    reference = values[0][mask]
    rows = []
    for index, day in enumerate(expected):
        current = values[index][mask]
        rows.append(
            {
                "date": str(day.date()),
                "reference_date": start,
                "elapsed_days": (day - expected[0]).days,
                "wet_cell_count": int(mask.sum()),
                **compare_maps(reference, current, weights),
            }
        )
    daily = pd.DataFrame(rows)
    daily.to_csv(output / "daily_adt_comparison.csv", index=False)
    endpoint = daily[daily.date.isin([four_day_end, end])].copy()
    endpoint.to_csv(output / "endpoint_summary.csv", index=False)
    cells = pd.DataFrame(
        {"longitude": longitude[mask], "latitude": latitude[mask], "area_m2": areas[mask]}
    )
    for index, day in enumerate(expected):
        cells[f"adt_m_{day.date()}"] = values[index][mask]
    cells.to_csv(output / "survey_footprint_native_cells.csv", index=False)
    bathymetry_path = data_path(config["data"]["gebco_local"])
    plot_comparison(
        adt,
        mask,
        tracks,
        polygons,
        four_day_end,
        bathymetry_path,
        output / "survey_adt_2025_07_04_08.png",
    )
    paths += [adt_path, bathymetry_path]
    provenance = {
        "audit": "A4",
        "date": "2026-11-12",
        "dates": list(daily.date),
        "primary_comparison": [start, four_day_end],
        "full_occupation_comparison": [start, end],
        "footprint": "union of adjacent station-bounded section-track polygons",
        "wet_mask": "same native DUACS cell centers, finite on every occupation day",
        "weighting": "native spherical cell area",
        "wet_cell_count": int(mask.sum()),
        "geometric_cell_count": int(inside.sum()),
        "sampled_area_km2": float(weights.sum() / 1e6),
        "independent_samples_or_significance_assumed": False,
        "temporal_filter_or_spatial_upsampling": False,
        "production_figures_or_numbers_changed": False,
        "manuscript_modified": False,
        "input_sha256": {str(path.relative_to(project_root())): sha256(path) for path in paths},
        "script_sha256": sha256(Path(__file__)),
    }
    (output / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(endpoint.to_string(index=False))
    print(f"A4 diagnostic: {output}")


if __name__ == "__main__":
    main()
