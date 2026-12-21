"""Audit A5 domain geometry and integration masks; no heavy cache is rebuilt.

The compact check exports named footprints and verifies the observed reaches
form a disjoint union with additive same-date volumes. Optional native-model
input reads static mesh fields and one day only for a cache spot check.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path

import gsw
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.collections import LineCollection
from shapely.geometry import LineString, Polygon, mapping
from shapely.ops import transform, unary_union

from farox25_analysis.config import load_config
from farox25_analysis.control_volumes import (
    MODEL_DOMAIN,
    MODEL_EDGE_NAMES,
    OBSERVED_DOMAIN,
    bounded_spherical_cell_areas,
    lateral_segments,
    local_xy_km,
    mask_boundary_differences,
    model_edge_assignment,
    model_vertices,
    observed_reaches,
    polygon_mask,
    station_span_coordinates,
)
from farox25_analysis.enatl_sections import diagnostic_cache_paths
from farox25_analysis.manuscript.registry import SSH_PROXY_SETUP
from farox25_analysis.manuscript.runner import run_stages
from farox25_analysis.paths import artifact_dir, data_path, project_root
from farox25_analysis.reproduce import validate_inputs


def sha256(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def project(shape):
    return transform(lambda x, y, z=None: local_xy_km(x, y, lon0=-3.5, lat0=61.2), shape)


def outline(datasets, sections):
    tracks = []
    for name in sections:
        lon, lat = station_span_coordinates(datasets[name], 500)
        tracks.append(np.column_stack([lon, lat]))
    return Polygon(
        np.vstack(
            [
                tracks[-1],
                [track[-1] for track in tracks[-2::-1]],
                tracks[0][::-1],
                [track[0] for track in tracks[1:]],
                tracks[-1][0],
            ]
        )
    )


def compact_audit(output):
    observations, model = load_config("observations"), load_config("enatl")
    os.environ["FAROX_OUTPUT_DIR"] = str(output / "prerequisites")
    os.environ["FAROX_BUILD_TARGET"] = "numbers"
    os.environ["FAROX_DIAGNOSTICS"] = "0"
    namespace = run_stages(
        SSH_PROXY_SETUP
        + (
            "observations_control_volume_areas",
            "observations_volume_timeseries",
        )
    )
    datasets, sections = namespace["combined_datasets"], namespace["section_order"]
    reaches = observed_reaches(datasets, sections)
    shapes = [Polygon(np.column_stack([item["lon"], item["lat"]])) for item in reaches]
    if not all(shape.is_valid for shape in shapes):
        raise ValueError("An observed reach polygon is invalid")
    union, external = unary_union(shapes), outline(datasets, sections)
    if not union.is_valid or not external.is_valid:
        raise ValueError("Invalid complete observed footprint")
    union_difference = project(union.symmetric_difference(external)).area
    overlap = sum(
        project(first.intersection(second)).area
        for i, first in enumerate(shapes)
        for second in shapes[i + 1 :]
    )
    if union_difference > 1e-6 or overlap > 1e-6:
        raise ValueError("Observed reaches overlap or fail to form their full outer boundary")
    model_shape = Polygon(model_vertices(model))
    if not model_shape.is_valid:
        raise ValueError("The model quadrilateral is invalid")
    masks = np.stack([namespace["poly_masks"][item["name"]] for item in reaches])
    overlapping_cells = int(np.count_nonzero(masks.sum(axis=0) > 1))
    np.testing.assert_array_equal(masks.any(axis=0), namespace["union_mask"])
    if overlapping_cells:
        raise ValueError("Observed reach masks double count native ADT cells")
    volumes = np.stack([namespace["V_area"][item["name"]] for item in reaches])
    volume_difference = np.sum(volumes, axis=0) - namespace["V_total"]
    np.testing.assert_allclose(np.sum(volumes, axis=0), namespace["V_total"], rtol=1e-12)
    bootstrap = np.sum([namespace["V_bootstrap_area"][item["name"]] for item in reaches], axis=0)
    np.testing.assert_allclose(bootstrap, namespace["V_bootstrap_total"], rtol=1e-12)
    areas, rows, features = namespace["A_cell"], [], []
    water_depth, eta = namespace["Hmap"], namespace["ETA_all"]
    interface = namespace["A_POOL"] + namespace["B_POOL"] * eta
    active = (
        np.isfinite(interface)
        & np.isfinite(water_depth)[None, :, :]
        & (water_depth[None, :, :] > 0)
        & (interface >= 0)
        & (interface <= water_depth[None, :, :])
    )
    for index, (item, shape, mask) in enumerate(zip(reaches, shapes, masks, strict=True)):
        wet = mask & np.isfinite(water_depth) & (water_depth > 0)
        active_area = np.sum(np.where(active & mask[None, :, :], areas, 0), axis=(1, 2))
        rows.append(
            {
                "domain_id": OBSERVED_DOMAIN,
                "name": item["reach_id"],
                "section_pair": item["display_name"],
                "geometry_valid": shape.is_valid,
                "legacy_geometric_footprint_km2": item["A_m2"] / 1e6,
                "duacs_cell_count": int(mask.sum()),
                "duacs_cell_area_km2": areas[mask].sum() / 1e6,
                "wet_cell_count": int(wet.sum()),
                "wet_cell_area_km2": areas[wet].sum() / 1e6,
                "active_interface_area_min_km2": active_area.min() / 1e6,
                "active_interface_area_max_km2": active_area.max() / 1e6,
            }
        )
        features.append(
            {
                "type": "Feature",
                "properties": {
                    "domain_id": OBSERVED_DOMAIN,
                    "reach_id": item["reach_id"],
                    "name": item["display_name"],
                    "role": "observed_2025_reach_footprint",
                },
                "geometry": mapping(shape),
            }
        )
    union_mask = masks.any(axis=0)
    wet_union = union_mask & np.isfinite(water_depth) & (water_depth > 0)
    rows.append(
        {
            "domain_id": OBSERVED_DOMAIN,
            "name": "Full North–South",
            "geometry_valid": union.is_valid,
            "legacy_geometric_footprint_km2": sum(item["A_m2"] for item in reaches) / 1e6,
            "duacs_cell_count": int(union_mask.sum()),
            "duacs_cell_area_km2": areas[union_mask].sum() / 1e6,
            "wet_cell_count": int(wet_union.sum()),
            "wet_cell_area_km2": areas[wet_union].sum() / 1e6,
            "active_interface_area_min_km2": np.sum(
                np.where(active & union_mask[None, :, :], areas, 0), axis=(1, 2)
            ).min()
            / 1e6,
            "active_interface_area_max_km2": np.sum(
                np.where(active & union_mask[None, :, :], areas, 0), axis=(1, 2)
            ).max()
            / 1e6,
        }
    )
    features += [
        {
            "type": "Feature",
            "properties": {
                "domain_id": OBSERVED_DOMAIN,
                "name": "Full North–South",
                "role": "union_of_observed_reaches",
            },
            "geometry": mapping(union),
        },
        {
            "type": "Feature",
            "properties": {
                "domain_id": MODEL_DOMAIN,
                "name": "A–B–D–C",
                "role": "model_and_historical_duacs_footprint",
            },
            "geometry": mapping(model_shape),
        },
    ]
    for boundary in lateral_segments(datasets, sections):
        shape = shapes[int(boundary["reach_id"][1:]) - 1]
        connector = LineString(boundary["coordinates"])
        if connector.difference(shape.boundary).length > 1e-10:
            raise ValueError("A Figure 2 lateral connector differs from its integration boundary")
        features.append(
            {
                "type": "Feature",
                "properties": {
                    key: value for key, value in boundary.items() if key != "coordinates"
                },
                "geometry": {"type": "LineString", "coordinates": boundary["coordinates"].tolist()},
            }
        )
    (output / "control_volume_domains.geojson").write_text(
        json.dumps(
            {
                "type": "FeatureCollection",
                "features": features,
            },
            indent=2,
        )
        + "\n"
    )
    with xr.open_dataset(data_path(observations["data"]["adt_multiyear_2009_2010"])) as ds:
        lon, lat = np.meshgrid(ds.longitude.values, ds.latitude.values)
        model_poly_mask = polygon_mask(lon, lat, *model_vertices(model).T)
        native_area = bounded_spherical_cell_areas(ds.longitude.values, ds.latitude.values)
    with xr.open_dataset(data_path(observations["data"]["gebco_local"])) as ds:
        elevation = ds.elevation.interp(
            lon=xr.DataArray(lon[0], dims="longitude"),
            lat=xr.DataArray(lat[:, 0], dims="latitude"),
        ).values
    historical_wet = model_poly_mask & np.isfinite(elevation) & (elevation < 0)
    rows.append(
        {
            "domain_id": MODEL_DOMAIN,
            "name": "Historical DUACS",
            "geometry_valid": model_shape.is_valid,
            "duacs_cell_count": int(model_poly_mask.sum()),
            "duacs_cell_area_km2": native_area[model_poly_mask].sum() / 1e6,
            "wet_cell_count": int(historical_wet.sum()),
            "wet_cell_area_km2": native_area[historical_wet].sum() / 1e6,
        }
    )
    pd.DataFrame(rows).to_csv(output / "domain_areas_and_masks.csv", index=False)
    cache_path = diagnostic_cache_paths(model)["control_volume"]
    with np.load(cache_path, allow_pickle=False) as cache:
        metadata = json.loads(str(cache["metadata_json"]))
        for key in "ABCD":
            np.testing.assert_array_equal(
                metadata["control_volume"][key], model["control_volume"][key]
            )
        side_values = {key: cache["T_" + key][0].copy() for key in MODEL_EDGE_NAMES}
        summed_flux = sum(side_values.values())
        valid = np.isfinite(cache["Qnet"][0])
        np.testing.assert_allclose(summed_flux[valid], cache["Qnet"][0][valid], atol=1e-6)
    pd.DataFrame(
        [
            {
                "edge": key,
                "mean_dense_flux_sv": values.mean(),
                "standard_deviation_sv": values.std(),
                "minimum_sv": values.min(),
                "maximum_sv": values.max(),
                "positive_direction": "into control volume",
            }
            for key, values in side_values.items()
        ]
    ).to_csv(output / "model_boundary_fluxes.csv", index=False)
    checks = {
        "observed_polygons_valid": True,
        "figure02_lateral_connectors_match_integration_boundaries": True,
        "observed_union_matches_outer_boundary": True,
        "observed_overlap_km2": overlap,
        "union_outer_boundary_difference_km2": union_difference,
        "native_duacs_overlap_cell_count": overlapping_cells,
        "same_date_volume_sum_max_error_m3": float(np.max(abs(volume_difference))),
        "bootstrap_volume_additivity": True,
        "common_projection": "local equirectangular, reference latitude 61.2 degrees N",
        "observed_union_projected_area_km2": project(union).area,
        "model_quadrilateral_projected_area_km2": project(model_shape).area,
        "geographic_intersection_km2": project(union.intersection(model_shape)).area,
        "observed_area_outside_model_polygon_km2": project(union.difference(model_shape)).area,
        "model_area_outside_observed_union_km2": project(model_shape.difference(union)).area,
        "model_cached_boundary_partition_consistent": True,
    }
    (output / "geometry_checks.json").write_text(json.dumps(checks, indent=2) + "\n")
    plot_domains(reaches, model_vertices(model, closed=True), output)
    return {
        "checks": checks,
        "model_cache_sha256": sha256(cache_path),
        "model_cache_path": str(cache_path),
        "areas": rows,
    }


def plot_domains(reaches, vertices, output):
    figure, axis = plt.subplots(figsize=(8, 7), layout="constrained")
    for item, color in zip(reaches, ["#0072b2", "#009e73", "#d55e00"], strict=True):
        axis.fill(item["lon"], item["lat"], color=color, alpha=0.12)
        axis.plot(
            item["lon"],
            item["lat"],
            color=color,
            linewidth=1.5,
            label=f"{item['reach_id']}: {item['display_name']}",
        )
    axis.plot(
        vertices[:, 0], vertices[:, 1], "k--", linewidth=1.6, label="Model / historical DUACS"
    )
    for name, point in zip("ABDC", vertices[:-1], strict=True):
        axis.annotate(name, point, xytext=(5, 5), textcoords="offset points", fontsize=12)
    axis.set(xlabel="Longitude", ylabel="Latitude")
    axis.set_aspect(1 / np.cos(np.deg2rad(61.2)))
    axis.grid(alpha=0.2)
    axis.legend(fontsize=9, loc="upper right")
    figure.savefig(output / "observed_and_model_domains.png", dpi=180, bbox_inches="tight")
    plt.close(figure)


def native_audit(directory, day, output):
    """Rebuild the static boundary and inspect exactly one model day."""
    config = load_config("enatl")
    vertices = model_vertices(config)
    paths = [
        directory / config["data"][key] for key in ("horizontal_mesh", "vertical_mesh", "mask")
    ]
    with xr.open_dataset(paths[0], decode_times=False) as ds:
        longitude, latitude = ds.nav_lon.values, ds.nav_lat.values
        full_mask = polygon_mask(longitude, latitude, *vertices.T)
        y, x = np.where(full_mask)
        crop = (
            slice(max(0, int(y.min()) - 5), min(longitude.shape[0], int(y.max()) + 5)),
            slice(max(0, int(x.min()) - 5), min(longitude.shape[1], int(x.max()) + 5)),
        )
        metrics = {
            key: np.asarray(ds[key].values).squeeze()[crop].astype(np.float32)
            for key in ("e1t", "e2t", "e2u", "e1v")
        }
        f_lon = np.asarray(ds.glamf.values).squeeze()[crop]
        f_lat = np.asarray(ds.gphif.values).squeeze()[crop]
    longitude, latitude = longitude[crop], latitude[crop]
    mask = full_mask[crop]
    with xr.open_dataset(paths[1], decode_times=False) as ds:
        thickness = {
            key: ds[key].isel(t=0, y=crop[0], x=crop[1]).values.astype(np.float32)
            for key in ("e3t_0", "e3u_0", "e3v_0")
        }
    with xr.open_dataset(paths[2], decode_times=False) as ds:
        wet = {
            key: ds[key].isel(t=0, y=crop[0], x=crop[1]).values.astype(bool)
            for key in ("tmask", "umask", "vmask")
        }
    area = metrics["e1t"] * metrics["e2t"]
    capacity = area[None, :, :] * thickness["e3t_0"] * wet["tmask"]
    dx, dy = mask_boundary_differences(mask)
    assert dx.sum() == 0 and dy.sum() == 0
    assignment = model_edge_assignment(longitude, latitude, config)
    segments = []
    face_counts = []
    for axis_name, difference, valid in (
        ("U", dx, wet["umask"].any(axis=0)),
        ("V", dy, wet["vmask"].any(axis=0)),
    ):
        yy, xx = np.where((difference != 0) & valid)
        if axis_name == "U":
            starts = np.column_stack([f_lon[yy - 1, xx], f_lat[yy - 1, xx]])
        else:
            starts = np.column_stack([f_lon[yy, xx - 1], f_lat[yy, xx - 1]])
        ends = np.column_stack([f_lon[yy, xx], f_lat[yy, xx]])
        segments.extend(np.stack([starts, ends], axis=1))
        for index, edge in enumerate(MODEL_EDGE_NAMES):
            face_counts.append(
                {
                    "edge": edge,
                    "axis": axis_name,
                    "wet_boundary_faces": int(np.sum(assignment[yy, xx] == index)),
                }
            )
    pd.DataFrame(face_counts).to_csv(output / "native_boundary_face_counts.csv", index=False)
    figure, axis = plt.subplots(figsize=(8, 7), layout="constrained")
    axis.add_collection(
        LineCollection(segments, colors="#0072b2", linewidths=1.0, label="Native wet C-grid faces")
    )
    closed = model_vertices(config, closed=True)
    axis.plot(closed[:, 0], closed[:, 1], "k--", label="Configured polygon")
    axis.set(xlim=(-4.35, -3.4), ylim=(61.8, 62.4), xlabel="Longitude", ylabel="Latitude")
    axis.set_aspect(1 / np.cos(np.deg2rad(61.2)))
    axis.grid(alpha=0.2)
    axis.legend(loc="lower left", fontsize=9)
    figure.savefig(output / "native_cgrid_boundary.png", dpi=180, bbox_inches="tight")
    plt.close(figure)
    fields, hashes = {}, {}
    stem = config["data"]["daily_file_stem"]
    year, month, date = day.split("-")
    stem = stem.replace("YYYY", year).replace("MM", month).replace("DD", date)
    for key, variable in (
        ("T", "votemper"),
        ("S", "vosaline"),
        ("U", "vozocrtx"),
        ("V", "vomecrty"),
    ):
        path = directory / f"{stem}.1d_{key}.nc"
        paths.append(path)
        with xr.open_dataset(path, decode_times=False) as ds:
            fields[key] = ds[variable].isel(time_counter=0, y=crop[0], x=crop[1]).values
        hashes[path.name] = hashlib.sha256(fields[key].tobytes()).hexdigest()
    sigma = gsw.sigma0(fields["S"], fields["T"])
    sx, sy = np.zeros_like(sigma), np.zeros_like(sigma)
    sx[:, :, :-1] = 0.5 * (sigma[:, :, :-1] + sigma[:, :, 1:])
    sy[:, :-1, :] = 0.5 * (sigma[:, :-1, :] + sigma[:, 1:, :])
    threshold = config["analysis"]["model_equivalent_sigma0_threshold_kg_m3"]
    calculated_volume = float(np.sum(capacity * (sigma >= threshold) * (mask[None] & wet["tmask"])))
    flux_x = fields["U"] * (metrics["e2u"][None] * thickness["e3u_0"] * wet["umask"])
    flux_y = fields["V"] * (metrics["e1v"][None] * thickness["e3v_0"] * wet["vmask"])
    boundary = flux_x * dx[None] * (sx >= threshold) + flux_y * dy[None] * (sy >= threshold)
    with np.load(diagnostic_cache_paths(config)["control_volume"], allow_pickle=False) as cache:
        capacity_total = float(np.sum(capacity * mask[None]))
        if not (
            np.isfinite(cache["V"]).all()
            and (cache["V"] >= 0).all()
            and (cache["V"] <= capacity_total * (1 + 2e-6)).all()
        ):
            raise ValueError("Cached dense-water volume exceeds the selected wet capacity")
        index = list(cache["dates"].astype(str)).index(day)
        cached_volume = float(cache["V"][0, index])
        np.testing.assert_allclose(calculated_volume, cached_volume, rtol=2e-6)
        rows = [
            {
                "quantity": "dense_volume_m3",
                "recomputed": calculated_volume,
                "cached": cached_volume,
                "difference": calculated_volume - cached_volume,
            }
        ]
        for number, edge in enumerate(MODEL_EDGE_NAMES):
            value = float(np.sum(boundary * (assignment == number)[None])) / 1e6
            expected = float(cache["T_" + edge][0, index])
            np.testing.assert_allclose(value, expected, atol=1e-5)
            rows.append(
                {
                    "quantity": f"T_{edge}_Sv",
                    "recomputed": value,
                    "cached": expected,
                    "difference": value - expected,
                }
            )
    pd.DataFrame(rows).to_csv(output / "native_one_day_cache_check.csv", index=False)
    return {
        "day": day,
        "native_levels": sigma.shape[0],
        "wet_t_cell_count": int((mask & wet["tmask"][0]).sum()),
        "wet_t_area_km2": float(area[mask & wet["tmask"][0]].sum()) / 1e6,
        "total_wet_capacity_m3": float(np.sum(capacity * mask[None])),
        "cropped_field_sha256": hashes,
        "files": {
            path.name: {"bytes": path.stat().st_size, "mtime_ns": path.stat().st_mtime_ns}
            for path in paths
        },
        "volume_relative_tolerance": 2e-6,
        "flux_absolute_tolerance_sv": 1e-5,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model-data-dir", type=Path)
    parser.add_argument("--model-day", default="2009-07-02")
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    validate_inputs()
    output = args.output_dir or artifact_dir() / "diagnostics/a5_control_volumes_2026-11-12"
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    result = compact_audit(output)
    if args.model_data_dir:
        print("Checking static C-grid geometry and one model day; no cache writes.", flush=True)
        result["native_check"] = native_audit(args.model_data_dir.resolve(), args.model_day, output)
    if sha256(result["model_cache_path"]) != result["model_cache_sha256"]:
        raise RuntimeError("Model cache changed during a read-only geometry audit")
    result.update(
        {
            "audit": "A5",
            "date": "2026-11-12",
            "script_sha256": sha256(__file__),
            "geometry_module_sha256": sha256(
                project_root() / "src/farox25_analysis/control_volumes.py"
            ),
            "annual_processing_run": False,
            "model_domain_changed": False,
            "manuscript_modified": False,
        }
    )
    (output / "provenance.json").write_text(json.dumps(result, indent=2) + "\n")
    print(pd.DataFrame(result["areas"]).to_string(index=False))
    print(json.dumps(result["checks"], indent=2))
    print(f"A5 geometry audit: {output}")


if __name__ == "__main__":
    main()
