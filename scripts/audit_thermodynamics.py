"""Audit A2 thermodynamics without modifying inputs, caches or manuscript files.

The default run uses only released compact inputs. --model-data-dir enables
three-date T/S spot checks against the existing native archive; it does not
invoke either heavy processor. No products are downloaded.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import gsw
import numpy as np
import pandas as pd
import xarray as xr
from scipy.io import loadmat

from farox25_analysis.config import load_config
from farox25_analysis.density_thresholds import calibration_candidates
from farox25_analysis.enatl_sections import (
    _fractional_grid_indices,
    _interface_depth,
    _read_daily_crop,
    _sample_3d,
    load_cache,
)
from farox25_analysis.paths import project_root
from farox25_analysis.reproduce import validate_inputs
from farox25_analysis.section_comparison import interface_depth, interpolate_section, paired_metrics
from farox25_analysis.threshold_calibration import build_calibration_table


def sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def difference_summary(reference, candidate, mask=None) -> dict:
    old, new = np.broadcast_arrays(reference, candidate)
    valid = np.isfinite(old) & np.isfinite(new)
    if mask is not None:
        valid &= np.broadcast_to(mask, valid.shape)
    values = (new - old)[valid]
    if not values.size:
        return {"sample_size": 0}
    return {
        "sample_size": int(values.size),
        "mean_difference": float(np.mean(values)),
        "rmse": float(np.sqrt(np.mean(values**2))),
        "median_difference": float(np.median(values)),
        "p95_absolute_difference": float(np.percentile(abs(values), 95)),
        "maximum_absolute_difference": float(np.max(abs(values))),
    }


def save(frame: pd.DataFrame, path: Path) -> None:
    frame.to_csv(path, index=False)


def compact_audit(cache: dict, output: Path) -> dict:
    root = project_root()
    depth = cache["comparison_depth_m"]
    native_depth = cache["native_depth_m"]
    obs_rows, interface_rows, bias_rows, mean_rows, precision_rows = [], [], [], [], []
    variants = {
        name: []
        for name in (
            "production_stored_observed_density",
            "sensitivity_recomputed_observed_density",
            "sensitivity_density_of_model_mean_ts",
        )
    }
    inputs = {}
    for model in cache["sections"]:
        sid = model["section_id"]
        path = root / f"data/raw/ADCP_CTD_processed/Hydrography/{sid}_07_2025_datagrid.mat"
        inputs[str(path.relative_to(root))] = sha256(path)
        hydro = loadmat(path, squeeze_me=True)
        salinity, temperature, stored = (
            np.asarray(hydro[key], float) for key in ("SAL", "THETA", "SIGMA")
        )
        recomputed = gsw.sigma0(salinity, temperature)
        x, z = hydro["X"][0], hydro["Y"][:, 0]
        within_stations = (x >= np.min(hydro["distp"])) & (x <= np.max(hydro["distp"]))
        # Match production: trim to gridded columns within actual station span,
        # then rebase from the first retained grid column.
        selected_x = x[within_stations]
        selected_x = selected_x - selected_x.min()
        for scope, mask in (
            ("all_supplied_finite_grid_cells", None),
            ("station_span", within_stations[None, :]),
            ("stored_density_within_0p05_of_interface", abs(stored - 27.8) <= 0.05),
        ):
            obs_rows.append(
                {
                    "section_id": sid,
                    "scope": scope,
                    "units": "kg m-3",
                    "difference": "gsw_sigma0_SA_CT_minus_supplied_SIGMA",
                    **difference_summary(stored, recomputed, mask),
                }
            )

        def observed_common(field):
            return interpolate_section(
                field[:, within_stations], z, selected_x, depth, model["distance_km"]
            )

        def model_common(field):
            return interpolate_section(
                field, native_depth, model["distance_km"], depth, model["distance_km"]
            )

        observed_sigma = observed_common(stored)
        observed_recomputed = observed_common(recomputed)
        obs_interface = interface_depth(observed_sigma, depth, 27.8)
        rec_interface = interface_depth(observed_recomputed, depth, 27.8)
        interface_rows.append(
            {
                "section_id": sid,
                "units": "m",
                "difference": "interface_from_recomputed_minus_supplied_observed_density",
                "stored_interface_column_count": int(np.isfinite(obs_interface).sum()),
                "recomputed_interface_column_count": int(np.isfinite(rec_interface).sum()),
                **difference_summary(obs_interface, rec_interface),
            }
        )
        annual = model_common(model["annual_sigma0_mean"])
        for label, observed in (
            ("production_stored_observed_density", observed_sigma),
            ("sensitivity_recomputed_observed_density", observed_recomputed),
        ):
            bias_rows.append(
                {
                    "section_id": sid,
                    "variant": label,
                    "units": "kg m-3",
                    **paired_metrics(annual, observed),
                }
            )
        for period in ("annual", "july"):
            density_of_mean = gsw.sigma0(
                model[f"{period}_salinity_mean"], model[f"{period}_temperature_mean"]
            )
            precision_rows.append(
                {
                    "section_id": sid,
                    "period": period,
                    "comparison": "cached_density_of_mean_ts_minus_recomputed_gsw",
                    "units": "kg m-3",
                    **difference_summary(density_of_mean, model[f"{period}_sigma0_from_mean_ts"]),
                }
            )
            # Compare on the common comparison grid, as in published metrics.
            mean_rows.append(
                {
                    "section_id": sid,
                    "period": period,
                    "units": "kg m-3",
                    "difference": "mean_of_daily_density_minus_density_of_mean_ts",
                    **difference_summary(
                        model_common(model[f"{period}_sigma0_from_mean_ts"]),
                        model_common(model[f"{period}_sigma0_mean"]),
                    ),
                }
            )
        for variant, obs, model_sigma in (
            ("production_stored_observed_density", observed_sigma, annual),
            ("sensitivity_recomputed_observed_density", observed_recomputed, annual),
            (
                "sensitivity_density_of_model_mean_ts",
                observed_sigma,
                model_common(model["annual_sigma0_from_mean_ts"]),
            ),
        ):
            variants[variant].append(
                {
                    "section_id": sid,
                    "section": model["label"],
                    "observed_sigma0": obs,
                    "annual_sigma0": model_sigma,
                }
            )
    tables = {
        "observed_density_consistency": pd.DataFrame(obs_rows),
        "observed_interface_sensitivity": pd.DataFrame(interface_rows),
        "model_observation_density_bias": pd.DataFrame(bias_rows),
        "model_density_averaging": pd.DataFrame(mean_rows),
        "cached_mean_ts_density_precision": pd.DataFrame(precision_rows),
    }
    calibration_rows, recommendations = [], []
    config = load_config("enatl")
    selected_threshold = config["analysis"]["model_equivalent_sigma0_threshold_kg_m3"]
    for variant, sections in variants.items():
        frame = build_calibration_table(
            sections,
            depth,
            calibration_candidates(config),
            observed_threshold=27.8,
            selected_model_threshold=selected_threshold,
            periods=("annual",),
        )
        frame.insert(0, "variant", variant)
        calibration_rows.append(frame)
        pooled = frame[frame.scope.eq("pooled")]
        optimum = pooled.loc[pooled.interface_depth_rmse_m.idxmin()]
        recommendations.append(
            {
                "variant": variant,
                "optimum_sigma0_kg_m3": optimum.model_sigma0_threshold_kg_m3,
                "optimum_interface_rmse_m": optimum.interface_depth_rmse_m,
                "optimum_interface_bias_m": optimum.interface_depth_bias_m,
                "production_selected_sigma0_kg_m3": selected_threshold,
                "applied_to_production": variant == "production_stored_observed_density",
            }
        )
    tables["threshold_sensitivity_scan"] = pd.concat(calibration_rows, ignore_index=True)
    tables["threshold_sensitivity_summary"] = pd.DataFrame(recommendations)
    for name, frame in tables.items():
        save(frame, output / f"{name}.csv")
    precision = tables["cached_mean_ts_density_precision"].maximum_absolute_difference.max()
    if precision > 2e-6:
        raise ValueError(f"Cached mean-T/S density differs beyond float32 rounding: {precision}")
    return {"input_sha256": inputs, "threshold_sensitivity": recommendations}


def native_spot_checks(cache: dict, directory: Path, dates: list[str], output: Path) -> dict:
    """Read only T/S on three dates, reproducing the original exact-section crop."""
    config = load_config("enatl")
    sections = cache["sections"]
    paths, array_hashes, headers, rows, points = {}, {}, {}, [], []
    horizontal_path = directory / config["data"]["horizontal_mesh"]
    mask_path = directory / config["data"]["mask"]
    with xr.open_dataset(horizontal_path, decode_times=False) as ds:
        lon_full = np.asarray(ds.nav_lon.values, dtype=np.float32)
        lat_full = np.asarray(ds.nav_lat.values, dtype=np.float32)
    all_lon = np.concatenate([section["longitude"] for section in sections])
    all_lat = np.concatenate([section["latitude"] for section in sections])
    buffer = float(config["section_comparison"]["crop_buffer_degrees"])
    region = (
        (lon_full >= min(all_lon) - buffer)
        & (lon_full <= max(all_lon) + buffer)
        & (lat_full >= min(all_lat) - buffer)
        & (lat_full <= max(all_lat) + buffer)
    )
    y, x = np.where(region)
    crop = (
        slice(max(0, int(y.min()) - 2), min(region.shape[0], int(y.max()) + 3)),
        slice(max(0, int(x.min()) - 2), min(region.shape[1], int(x.max()) + 3)),
    )
    lon, lat = lon_full[crop], lat_full[crop]
    with xr.open_dataset(mask_path, decode_times=False) as ds:
        mask = np.asarray(ds.tmask.isel(t=0, y=crop[0], x=crop[1]).values, bool)
    depth = cache["native_depth_m"]
    for day in dates:
        if day not in set(cache["dates"]):
            raise ValueError(f"Requested date outside released cache: {day}")
        day_index = list(cache["dates"]).index(day)
        print(f"A2 native T/S check: {day} (no velocity or annual processing)", flush=True)
        fields = {}
        for key, suffix, variable in (("CT", "T", "votemper"), ("SA", "S", "vosaline")):
            stem = config["data"]["daily_file_stem"]
            year, month, date = day.split("-")
            stem = stem.replace("YYYY", year).replace("MM", month).replace("DD", date)
            path = directory / f"{stem}.1d_{suffix}.nc"
            stat = path.stat()
            paths[path.name] = {"bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns}
            with xr.open_dataset(path, decode_times=False) as ds:
                headers[path.name] = {
                    "variable": variable,
                    "attributes": dict(ds[variable].attrs),
                    "global_attributes": dict(ds.attrs),
                }
            field = _read_daily_crop(path, variable, crop)
            array_hashes[path.name] = hashlib.sha256(field.tobytes()).hexdigest()
            fields[key] = np.where(mask, field, np.nan)
        for section in sections:
            sid = section["section_id"]
            row, column = _fractional_grid_indices(
                lon, lat, section["longitude"], section["latitude"]
            )
            wet = _sample_3d(mask.astype(np.float32), row, column, 1) >= 0.999
            ct, sa = (_sample_3d(fields[key], row, column, 1) for key in ("CT", "SA"))
            ct[~wet], sa[~wet] = np.nan, np.nan
            density = gsw.sigma0(sa, ct).astype(np.float32)
            threshold = config["analysis"]["model_equivalent_sigma0_threshold_kg_m3"]
            calculated = _interface_depth(density, depth, threshold)
            cached = section["daily_interface_depth_m"][day_index]
            stats = difference_summary(cached, calculated)
            equal_missing = bool(np.array_equal(np.isfinite(cached), np.isfinite(calculated)))
            rows.append(
                {
                    "date": day,
                    "section_id": sid,
                    "units": "m",
                    "missing_support_identical": equal_missing,
                    "difference": "recomputed_native_interface_minus_cached_interface",
                    **stats,
                }
            )
            if not equal_missing or stats.get("maximum_absolute_difference", 0) > 0.01:
                raise ValueError(f"Native T/S do not reproduce cached interface: {day}, {sid}")
            pressure = gsw.p_from_z(-depth[:, None], section["latitude"][None, :])
            # Deliberately incorrect alternatives quantify the scale of a
            # second SP->SA or potential->CT conversion. Never applied to inputs.
            wrong_sa = gsw.SA_from_SP(
                sa, pressure, section["longitude"][None, :], section["latitude"][None, :]
            )
            wrong_ct = gsw.CT_from_pt(sa, ct)
            for label, alternative in (
                ("incorrect_second_SP_to_SA_conversion", gsw.sigma0(wrong_sa, ct)),
                ("incorrect_second_potential_to_CT_conversion", gsw.sigma0(sa, wrong_ct)),
            ):
                rows.append(
                    {
                        "date": day,
                        "section_id": sid,
                        "units": "kg m-3",
                        "difference": label,
                        **difference_summary(density, alternative),
                    }
                )
            # Inspect deterministic points over the full section and native
            # water column; they are diagnostics, not independent statistics.
            for column_index in sorted(
                set([0, len(row) // 4, len(row) // 2, 3 * len(row) // 4, len(row) - 1])
            ):
                for target in (10, 100, 500, 800, 1200):
                    level = int(np.argmin(abs(depth - target)))
                    if np.isfinite(density[level, column_index]):
                        points.append(
                            {
                                "date": day,
                                "section_id": sid,
                                "section_column": column_index,
                                "depth_m": float(depth[level]),
                                "longitude_deg_e": float(section["longitude"][column_index]),
                                "latitude_deg_n": float(section["latitude"][column_index]),
                                "absolute_salinity_g_kg": float(sa[level, column_index]),
                                "conservative_temperature_deg_c": float(ct[level, column_index]),
                                "sigma0_kg_m3": float(density[level, column_index]),
                            }
                        )
        del fields
    save(pd.DataFrame(rows), output / "native_model_consistency.csv")
    save(pd.DataFrame(points), output / "native_model_spot_values.csv")
    (output / "native_model_headers.json").write_text(
        json.dumps(headers, indent=2, default=lambda value: value.item()) + "\n"
    )
    return {
        "dates": dates,
        "archive": str(directory),
        "file_metadata": paths,
        "cropped_array_sha256": array_hashes,
        "crop_y": [crop[0].start, crop[0].stop],
        "crop_x": [crop[1].start, crop[1].stop],
        "all_selected_interfaces_reproduce_within_m": 0.01,
        "full_model_files_hashed": False,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model-data-dir", type=Path)
    parser.add_argument("--date", action="append", dest="dates")
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    root = project_root()
    output = args.output_dir or root / "outputs/diagnostics/a2_thermodynamics_2026-11-12"
    output = output.expanduser().resolve()
    output.mkdir(parents=True, exist_ok=True)
    validated = validate_inputs()
    cache = load_cache()
    cache_hash = sha256(cache["path"])
    compact = compact_audit(cache, output)
    native = None
    if args.model_data_dir:
        native = native_spot_checks(
            cache,
            args.model_data_dir.expanduser().resolve(),
            args.dates or ["2009-07-01", "2010-01-01", "2010-06-30"],
            output,
        )
    if sha256(cache["path"]) != cache_hash:
        raise RuntimeError("Read-only audit changed the model cache")
    sources = json.loads((root / "docs/provenance/thermodynamic_sources.json").read_text())
    readme = root / sources["observations"]["readme_path"]
    if sha256(readme) != sources["observations"]["readme_sha256"]:
        raise ValueError("Supplied hydrography readme differs from its recorded source hash")
    provenance = {
        "audit": "A2",
        "date": "2026-11-12",
        "validated_inputs": validated,
        "script_sha256": sha256(Path(__file__)),
        "gsw_version": gsw.__version__,
        "exact_section_cache_sha256": cache_hash,
        "analysis_source_sha256": {
            name: sha256(root / "src/farox25_analysis" / name)
            for name in (
                "enatl_sections.py",
                "section_comparison.py",
                "threshold_calibration.py",
                "density_thresholds.py",
            )
        },
        "compact": compact,
        "native_spot_checks": native,
        "sources": sources,
        "production_thresholds_changed": False,
        "production_inputs_changed": False,
        "heavy_processors_run": False,
        "manuscript_modified": False,
    }
    (output / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(pd.DataFrame(compact["threshold_sensitivity"]).to_string(index=False))
    print(f"A2 diagnostic tables: {output}")


if __name__ == "__main__":
    main()
