"""Lightweight eNATL60 SSH-to-dense-volume proxy processing."""

from __future__ import annotations

import hashlib
import json
from datetime import date, timedelta
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.path import Path as MatplotlibPath
from tqdm import tqdm

from .config import load_config
from .paths import cache_path, enatl_data_dir, table_path


def _dates(start: str, end: str) -> list[date]:
    first = date.fromisoformat(start)
    last = date.fromisoformat(end)
    return [first + timedelta(days=offset) for offset in range((last - first).days + 1)]


def load_observed_regression(config: dict | None = None) -> dict[str, float]:
    """Load the generated FAROX25 SSH--interface regression constants."""
    config = config or load_config("enatl")
    filename = config["ssh_proxy"]["observed_regression_table"]
    path = table_path(filename)
    if not path.is_file():
        raise FileNotFoundError(
            f"Missing {path}. Run `uv run python scripts/tables/build_manuscript_tables.py` first."
        )
    row = pd.read_csv(path).iloc[0]
    required = ("slope_m_per_m", "predictor_mean_m", "response_mean_m")
    missing = [name for name in required if name not in row.index]
    if missing:
        raise ValueError(
            f"{path} lacks {missing}. Rebuild the observation tables with the current code."
        )
    return {name: float(row[name]) for name in required}


def model_ssh_proxy_cache_path(config: dict | None = None) -> Path:
    """Return the configuration- and regression-specific proxy cache path."""
    config = config or load_config("enatl")
    analysis = config["analysis"]
    proxy = config["ssh_proxy"]
    metadata = {
        "schema": "farox25.enatl_ssh_volume_proxy",
        "schema_version": int(proxy["schema_version"]),
        "start_date": analysis["start_date"],
        "end_date": analysis["end_date"],
        "control_volume": config["control_volume"],
        "daily_file_suffix": proxy["daily_file_suffix"],
        "variable": proxy["variable"],
        "regression": load_observed_regression(config),
    }
    canonical = json.dumps(metadata, sort_keys=True, separators=(",", ":"))
    digest = hashlib.sha256(canonical.encode()).hexdigest()[:12]
    return cache_path(f"enatl60_ssh_volume_proxy_v{proxy['schema_version']}_{digest}.npz")


def _polygon_mask(longitude: np.ndarray, latitude: np.ndarray, config: dict) -> np.ndarray:
    control = config["control_volume"]
    vertices = np.asarray(
        [control["A"], control["B"], control["D"], control["C"]],
        float,
    )
    points = np.column_stack((longitude.ravel(), latitude.ravel()))
    return MatplotlibPath(vertices).contains_points(points).reshape(longitude.shape)


def process_model_ssh_proxy(*, force: bool = False) -> Path:
    """Read only daily 2-D SSH and save compact volume-proxy diagnostics."""
    config = load_config("enatl")
    analysis = config["analysis"]
    proxy = config["ssh_proxy"]
    regression = load_observed_regression(config)
    output = model_ssh_proxy_cache_path(config)
    if output.exists() and not force:
        print(f"SSH proxy cache already exists: {output}")
        return output

    root = enatl_data_dir()
    mesh_h = xr.open_dataset(root / config["data"]["horizontal_mesh"])
    mesh_z = xr.open_dataset(root / config["data"]["vertical_mesh"])
    mask_data = xr.open_dataset(root / config["data"]["mask"])
    longitude = np.asarray(mesh_h["nav_lon"].values, float)
    latitude = np.asarray(mesh_h["nav_lat"].values, float)
    selected = _polygon_mask(longitude, latitude, config)
    valid_y, valid_x = np.where(selected)
    y_slice = slice(valid_y.min(), valid_y.max() + 1)
    x_slice = slice(valid_x.min(), valid_x.max() + 1)
    selected = selected[y_slice, x_slice]
    surface_wet = np.squeeze(mask_data["tmask"].isel(y=y_slice, x=x_slice).values)[0].astype(bool)
    selected &= surface_wet
    cell_area = (
        np.squeeze(mesh_h["e1t"].values)[y_slice, x_slice]
        * np.squeeze(mesh_h["e2t"].values)[y_slice, x_slice]
    )[selected]
    water_depth = np.sum(
        np.squeeze(mesh_z["e3t_0"].isel(y=y_slice, x=x_slice).values)
        * np.squeeze(mask_data["tmask"].isel(y=y_slice, x=x_slice).values),
        axis=0,
    )[selected]
    mesh_h.close()
    mesh_z.close()
    mask_data.close()

    dates = _dates(analysis["start_date"], analysis["end_date"])
    fields = []
    time_values = []
    print(f"Reading {len(dates)} native 2-D eNATL60 SSH fields...")
    for day in tqdm(dates):
        tag = f"y{day.year}m{day.month:02d}d{day.day:02d}"
        path = root / f"eNATL60FAROE-BLBT02_{tag}.{proxy['daily_file_suffix']}"
        if not path.is_file():
            raise FileNotFoundError(f"Missing daily model SSH file: {path}")
        with xr.open_dataset(path) as dataset:
            field = np.asarray(
                dataset[proxy["variable"]].isel(y=y_slice, x=x_slice).squeeze().values,
                np.float32,
            )[selected]
            fields.append(field)
            time_values.append(str(np.asarray(dataset["time_counter"].values).ravel()[0]))

    ssh = np.stack(fields)
    mean_field = np.nanmean(ssh, axis=0)
    # Model and observed absolute dynamic topography do not share a guaranteed
    # datum. Align one domain-and-time mean only, without using the true dense
    # volume. A scalar reference preserves the model's native spatial SSH
    # gradients as well as its temporal anomalies.
    model_ssh_reference = float(np.average(mean_field, weights=cell_area))
    anomaly = ssh - model_ssh_reference
    reference_depth = regression["response_mean_m"]
    slope = regression["slope_m_per_m"]
    proxy_volume = np.empty(len(dates), float)
    clipped_at_surface_fraction = np.empty(len(dates), float)
    clipped_at_bottom_fraction = np.empty(len(dates), float)
    for index in range(len(dates)):
        interface_depth = reference_depth + slope * anomaly[index]
        clipped_at_surface_fraction[index] = np.average(
            interface_depth < 0.0,
            weights=cell_area,
        )
        clipped_at_bottom_fraction[index] = np.average(
            interface_depth > water_depth,
            weights=cell_area,
        )
        dense_thickness = np.clip(water_depth - interface_depth, 0.0, water_depth)
        proxy_volume[index] = np.sum(cell_area * dense_thickness)

    metadata = {
        "schema": "farox25.enatl_ssh_volume_proxy",
        "schema_version": int(proxy["schema_version"]),
        "start_date": analysis["start_date"],
        "end_date": analysis["end_date"],
        "ssh_variable": proxy["variable"],
        "ssh_units": "m",
        "ssh_temporal_sampling": "native daily mean",
        "interface_relation": (
            "D = observed pooled mean D + b * (model SSH - model domain-time mean SSH)"
        ),
        "observed_reference_adt_m": regression["predictor_mean_m"],
        "observed_reference_interface_depth_m": reference_depth,
        "model_domain_time_mean_ssh_m": model_ssh_reference,
        "slope_m_per_m": slope,
        "control_volume": config["control_volume"],
        "grid_point_count": int(cell_area.size),
        "horizontal_area_m2": float(np.sum(cell_area)),
    }
    np.savez_compressed(
        output,
        metadata_json=json.dumps(metadata, sort_keys=True),
        dates=np.asarray([day.isoformat() for day in dates]),
        model_time_values=np.asarray(time_values),
        area_weighted_ssh_m=np.average(ssh, axis=1, weights=cell_area),
        proxy_dense_volume_m3=proxy_volume,
        clipped_at_surface_area_fraction=clipped_at_surface_fraction,
        clipped_at_bottom_area_fraction=clipped_at_bottom_fraction,
    )
    print(f"Saved SSH proxy cache: {output}")
    return output


def load_model_ssh_proxy() -> dict[str, np.ndarray | dict]:
    """Load the compact model SSH proxy cache without starting processing."""
    path = model_ssh_proxy_cache_path()
    if not path.is_file():
        raise FileNotFoundError(
            f"Missing {path}. Run `uv run python scripts/process_enatl60_ssh.py`."
        )
    with np.load(path, allow_pickle=False) as cache:
        return {
            "metadata": json.loads(str(cache["metadata_json"])),
            **{name: np.asarray(cache[name]) for name in cache.files if name != "metadata_json"},
        }
