"""CTD association association of measured VMP dissipation with matched CTD profiles."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import gsw
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.io as sio
from matplotlib.figure import Figure

from .config import load_config
from .paths import data_path
from .section_comparison import interface_depth
from .sections import SECTION_IDS, section_label, station_numbers_west_to_east


@dataclass(frozen=True)
class Stage4Settings:
    """Configuration controlling CTD sampling and VMP interpolation."""

    dense_threshold_kg_m3: float
    maximum_horizontal_bracket_km: float
    maximum_vertical_bracket_dbar: float
    minimum_valid_ctd_levels: int


@dataclass(frozen=True)
class CTDStationProfile:
    """One processed CTD station profile sampled from a section grid."""

    section_key: str
    station_id: str
    station_number: int
    station_distance_km: float
    processed_track_longitude_deg_e: float
    processed_track_latitude_deg_n: float
    bottom_depth_m: float
    depth_m: np.ndarray
    absolute_salinity_g_kg: np.ndarray
    conservative_temperature_deg_c: np.ndarray
    sigma0_kg_m3: np.ndarray
    interface_depth_m: float


def load_stage4_settings() -> Stage4Settings:
    """Load CTD association settings and the established observational threshold."""
    vmp = load_config("vmp")["ctd_matchup"]
    observations = load_config("observations")["analysis"]
    return Stage4Settings(
        dense_threshold_kg_m3=float(observations["sigma0_threshold_kg_m3"]),
        maximum_horizontal_bracket_km=float(vmp["maximum_horizontal_bracket_km"]),
        maximum_vertical_bracket_dbar=float(vmp["maximum_vertical_bracket_dbar"]),
        minimum_valid_ctd_levels=int(vmp["minimum_valid_ctd_levels"]),
    )


def interpolate_without_extrapolation(
    coordinate: np.ndarray,
    values: np.ndarray,
    targets: np.ndarray,
    *,
    maximum_bracket: float,
) -> np.ndarray:
    """Linearly interpolate only between nearby finite brackets."""
    x = np.asarray(coordinate, dtype=float).reshape(-1)
    y = np.asarray(values, dtype=float).reshape(-1)
    target = np.asarray(targets, dtype=float)
    valid = np.isfinite(x) & np.isfinite(y)
    x = x[valid]
    y = y[valid]
    output = np.full(target.shape, np.nan, dtype=float)
    if x.size == 0:
        return output
    order = np.argsort(x)
    x = x[order]
    y = y[order]
    unique = np.concatenate(([True], np.diff(x) > 0))
    x = x[unique]
    y = y[unique]
    for index in np.ndindex(target.shape):
        value = float(target[index])
        if not np.isfinite(value):
            continue
        exact = np.flatnonzero(np.isclose(x, value, rtol=0.0, atol=1e-9))
        if exact.size:
            output[index] = y[exact[0]]
            continue
        upper = int(np.searchsorted(x, value))
        if upper == 0 or upper == x.size:
            continue
        lower = upper - 1
        if x[upper] - x[lower] > maximum_bracket:
            continue
        fraction = (value - x[lower]) / (x[upper] - x[lower])
        output[index] = y[lower] + fraction * (y[upper] - y[lower])
    return output


def _section_axis(source: dict[str, Any], name: str, dimension: int) -> np.ndarray:
    values = np.asarray(source[name], dtype=float)
    if values.ndim == 2:
        values = values[0, :] if dimension == 1 else values[:, 0]
    return values.reshape(-1)


def _sample_field_at_station(
    field: np.ndarray,
    distance_km: np.ndarray,
    station_distance_km: float,
    maximum_bracket_km: float,
) -> np.ndarray:
    values = np.asarray(field, dtype=float)
    return np.asarray(
        [
            interpolate_without_extrapolation(
                distance_km,
                row,
                np.array([station_distance_km]),
                maximum_bracket=maximum_bracket_km,
            )[0]
            for row in values
        ]
    )


def load_ctd_station_profiles(
    directory: Path | None = None,
    *,
    settings: Stage4Settings | None = None,
) -> tuple[dict[str, CTDStationProfile], pd.DataFrame]:
    """Load all processed CTD stations and return profiles plus an inventory."""
    configured = load_stage4_settings() if settings is None else settings
    root = data_path("ADCP_CTD_processed", "Hydrography") if directory is None else Path(directory)
    profiles: dict[str, CTDStationProfile] = {}
    inventory: list[dict[str, Any]] = []
    for section_key in SECTION_IDS:
        path = root / f"{section_key}_07_2025_datagrid.mat"
        source = sio.loadmat(path, squeeze_me=True, struct_as_record=False)
        distance = _section_axis(source, "X", 1)
        depth = _section_axis(source, "Y", 0)
        station_distance = np.asarray(source["distp"], dtype=float).reshape(-1)
        if "bot" in source:
            bottom = np.asarray(source["bot"], dtype=float).reshape(-1)
        else:
            support = pd.read_csv(
                data_path(
                    "ADCP_CTD_processed", "BathymetryPositions", "station_bottom_support.csv"
                ),
                float_precision="round_trip",
            )
            support = support.loc[support.section_id.eq(section_key)].sort_values("station_index")
            if support.station_index.tolist() != list(range(station_distance.size)):
                raise ValueError(f"Incomplete station-bottom support for {section_key}")
            bottom = support.bottom_depth_m.to_numpy(float)
        numbers = station_numbers_west_to_east(section_key, station_distance.size)
        longitude = np.asarray(source["lon"], dtype=float).reshape(-1)
        latitude = np.asarray(source["lat"], dtype=float).reshape(-1)

        for station_number, station_km, station_bottom in zip(
            numbers, station_distance, bottom, strict=True
        ):
            salinity = _sample_field_at_station(
                source["SAL"],
                distance,
                float(station_km),
                configured.maximum_horizontal_bracket_km,
            )
            temperature = _sample_field_at_station(
                source["THETA"],
                distance,
                float(station_km),
                configured.maximum_horizontal_bracket_km,
            )
            sigma0 = _sample_field_at_station(
                source["SIGMA"],
                distance,
                float(station_km),
                configured.maximum_horizontal_bracket_km,
            )
            below_bottom = depth > float(station_bottom)
            salinity[below_bottom] = np.nan
            temperature[below_bottom] = np.nan
            sigma0[below_bottom] = np.nan
            finite = np.isfinite(salinity) & np.isfinite(temperature) & np.isfinite(sigma0)
            if np.count_nonzero(finite) < configured.minimum_valid_ctd_levels:
                raise ValueError(
                    f"{path}: insufficient CTD support for station {station_number:03d}"
                )
            interface = interface_depth(sigma0[:, None], depth, configured.dense_threshold_kg_m3)[0]
            station_id = f"STA{station_number:03d}"
            track_lon = interpolate_without_extrapolation(
                distance,
                longitude,
                np.array([station_km]),
                maximum_bracket=configured.maximum_horizontal_bracket_km,
            )[0]
            track_lat = interpolate_without_extrapolation(
                distance,
                latitude,
                np.array([station_km]),
                maximum_bracket=configured.maximum_horizontal_bracket_km,
            )[0]
            profile = CTDStationProfile(
                section_key=section_key,
                station_id=station_id,
                station_number=station_number,
                station_distance_km=float(station_km),
                processed_track_longitude_deg_e=float(track_lon),
                processed_track_latitude_deg_n=float(track_lat),
                bottom_depth_m=float(station_bottom),
                depth_m=depth.copy(),
                absolute_salinity_g_kg=salinity,
                conservative_temperature_deg_c=temperature,
                sigma0_kg_m3=sigma0,
                interface_depth_m=float(interface),
            )
            if station_id in profiles:
                raise ValueError(f"Ambiguous processed CTD station identity: {station_id}")
            profiles[station_id] = profile
            inventory.append(
                {
                    "section_key": section_key,
                    "section": section_label(section_key),
                    "ctd_station_id": station_id,
                    "ctd_station_number": station_number,
                    "station_distance_km": station_km,
                    "processed_track_longitude_deg_e": track_lon,
                    "processed_track_latitude_deg_n": track_lat,
                    "ctd_bottom_depth_m": station_bottom,
                    "ctd_hydrography_minimum_depth_m": np.min(depth[finite]),
                    "ctd_hydrography_maximum_depth_m": np.max(depth[finite]),
                    "ctd_sigma0_minimum_kg_m3": np.min(sigma0[finite]),
                    "ctd_sigma0_maximum_kg_m3": np.max(sigma0[finite]),
                    "ctd_sigma0_27_8_interface_depth_m": interface,
                    "hydrography_source_file": path.name,
                }
            )
    return profiles, pd.DataFrame.from_records(inventory)


def _n2_profile(profile: CTDStationProfile, latitude_deg_n: float) -> tuple[np.ndarray, np.ndarray]:
    finite = (
        np.isfinite(profile.depth_m)
        & np.isfinite(profile.absolute_salinity_g_kg)
        & np.isfinite(profile.conservative_temperature_deg_c)
    )
    indices = np.flatnonzero(finite)
    pressure_parts: list[np.ndarray] = []
    n2_parts: list[np.ndarray] = []
    if indices.size < 2:
        return np.array([]), np.array([])
    boundaries = np.flatnonzero(np.diff(indices) > 1) + 1
    for run in np.split(indices, boundaries):
        if run.size < 2:
            continue
        pressure = gsw.p_from_z(-profile.depth_m[run], latitude_deg_n)
        n2, pressure_mid = gsw.Nsquared(
            profile.absolute_salinity_g_kg[run],
            profile.conservative_temperature_deg_c[run],
            pressure,
            latitude_deg_n,
        )
        pressure_parts.append(np.asarray(pressure_mid, dtype=float))
        n2_parts.append(np.asarray(n2, dtype=float))
    if not pressure_parts:
        return np.array([]), np.array([])
    return np.concatenate(pressure_parts), np.concatenate(n2_parts)


def _flags(*values: str) -> str:
    return ";".join(dict.fromkeys(value for value in values if value))


def attach_vmp_to_ctd(
    bins: pd.DataFrame,
    stage3_summary: pd.DataFrame,
    metadata: pd.DataFrame,
    profiles: dict[str, CTDStationProfile],
    *,
    settings: Stage4Settings | None = None,
) -> pd.DataFrame:
    """Attach processed CTD properties to every spectral processing VMP estimate."""
    configured = load_stage4_settings() if settings is None else settings
    if metadata["vmp_profile_id"].duplicated().any():
        raise ValueError("VMP metadata must contain one row per profile ID")
    if stage3_summary["vmp_profile_id"].duplicated().any():
        raise ValueError("spectral processing summary must contain one row per profile ID")
    meta_index = metadata.set_index("vmp_profile_id")
    summary_index = stage3_summary.set_index("vmp_profile_id")
    records: list[pd.DataFrame] = []

    for profile_id, group in bins.groupby("vmp_profile_id", sort=False):
        if profile_id not in meta_index.index or profile_id not in summary_index.index:
            raise ValueError(f"Missing CTD association metadata for {profile_id}")
        meta = meta_index.loc[profile_id]
        stage3 = summary_index.loc[profile_id]
        station_id = str(meta["ctd_station_id"])
        if station_id not in profiles:
            raise ValueError(f"No unique processed CTD profile for {profile_id}: {station_id}")
        ctd = profiles[station_id]
        if str(meta["section_key"]) != ctd.section_key:
            raise ValueError(
                f"Section mismatch for {profile_id}: {meta['section_key']} != {ctd.section_key}"
            )

        latitude = float(meta["latitude_deg_n"])
        ctd_pressure = gsw.p_from_z(-ctd.depth_m, latitude)
        vmp_pressure = group["pressure_dbar"].to_numpy(dtype=float)
        vmp_depth = -gsw.z_from_p(vmp_pressure, latitude)
        salinity = interpolate_without_extrapolation(
            ctd_pressure,
            ctd.absolute_salinity_g_kg,
            vmp_pressure,
            maximum_bracket=configured.maximum_vertical_bracket_dbar,
        )
        temperature = interpolate_without_extrapolation(
            ctd_pressure,
            ctd.conservative_temperature_deg_c,
            vmp_pressure,
            maximum_bracket=configured.maximum_vertical_bracket_dbar,
        )
        sigma0 = interpolate_without_extrapolation(
            ctd_pressure,
            ctd.sigma0_kg_m3,
            vmp_pressure,
            maximum_bracket=configured.maximum_vertical_bracket_dbar,
        )
        n2_pressure, n2_values = _n2_profile(ctd, latitude)
        n2 = interpolate_without_extrapolation(
            n2_pressure,
            n2_values,
            vmp_pressure,
            maximum_bracket=configured.maximum_vertical_bracket_dbar,
        )
        hydrography_valid = np.isfinite(salinity) & np.isfinite(temperature) & np.isfinite(sigma0)
        stage3_usable = str(stage3["stage3_profile_status"]) != "unusable"
        stage3_included = group["included_in_stage3_product"].to_numpy(dtype=bool)
        included = stage3_included & stage3_usable & hydrography_valid
        density_class = np.full(group.shape[0], "outside_ctd_support", dtype=object)
        density_class[hydrography_valid & (sigma0 < configured.dense_threshold_kg_m3)] = (
            "upper_layer"
        )
        density_class[hydrography_valid & (sigma0 >= configured.dense_threshold_kg_m3)] = (
            "dense_layer"
        )

        output = group.copy()
        output["ctd_station_number"] = ctd.station_number
        output["ctd_station_distance_km"] = ctd.station_distance_km
        output["ctd_time_utc"] = meta["ctd_time_utc"]
        output["vmp_position_source"] = "paired_ctd_log_position"
        output["vmp_position_is_independent"] = False
        output["vmp_ctd_horizontal_separation_km"] = np.nan
        output["ctd_processed_track_longitude_deg_e"] = ctd.processed_track_longitude_deg_e
        output["ctd_processed_track_latitude_deg_n"] = ctd.processed_track_latitude_deg_n
        output["ctd_bottom_depth_processed_m"] = ctd.bottom_depth_m
        output["ctd_bottom_depth_log_m"] = meta["ctd_bottom_depth_m"]
        output["vmp_depth_teos10_m"] = vmp_depth
        output["height_above_ctd_bottom_m"] = ctd.bottom_depth_m - vmp_depth
        output["ctd_absolute_salinity_g_kg"] = salinity
        output["ctd_conservative_temperature_deg_c"] = temperature
        output["ctd_sigma0_kg_m3"] = sigma0
        output["ctd_n2_s_2"] = n2
        output["ctd_n2_positive_s_2"] = np.where(n2 > 0, n2, np.nan)
        output["ctd_density_class"] = density_class
        output["ctd_sigma0_threshold_kg_m3"] = configured.dense_threshold_kg_m3
        output["ctd_sigma0_27_8_interface_depth_m"] = ctd.interface_depth_m
        output["depth_minus_sigma0_27_8_interface_m"] = vmp_depth - ctd.interface_depth_m
        output["within_ctd_vertical_support"] = hydrography_valid
        output["vertical_extrapolation_used"] = False
        output["dissipation_source"] = "direct_vmp_measurement"
        output["stage3_profile_status"] = stage3["stage3_profile_status"]
        output["stage3_profile_reasons"] = stage3["stage3_profile_reasons"]
        output["stage4_qc_flags"] = [
            _flags(
                "stage3_profile_unusable" if not stage3_usable else "",
                "stage3_bin_excluded" if not stage3_ok else "",
                "outside_ctd_vertical_support" if not ctd_ok else "",
                "ctd_n2_unavailable" if not np.isfinite(n2_value) else "",
                "ctd_n2_nonpositive" if np.isfinite(n2_value) and n2_value <= 0 else "",
            )
            for stage3_ok, ctd_ok, n2_value in zip(
                stage3_included, hydrography_valid, n2, strict=True
            )
        ]
        output["included_in_stage4_product"] = included
        records.append(output)
    return pd.concat(records, ignore_index=True)


def summarize_stage4_profiles(matched: pd.DataFrame) -> pd.DataFrame:
    """Build one coverage and support record per VMP profile."""
    records: list[dict[str, Any]] = []
    for profile_id, group in matched.groupby("vmp_profile_id", sort=False):
        retained = group[group["included_in_stage4_product"]]
        stage3_status = str(group["stage3_profile_status"].iloc[0])
        status = "pass"
        reasons: list[str] = []
        if retained.empty or stage3_status == "unusable":
            status = "excluded"
            reasons.append("no_stage4_supported_dissipation")
        elif stage3_status == "review":
            status = "review"
            reasons.append("stage3_profile_review")
        interface = float(group["ctd_sigma0_27_8_interface_depth_m"].iloc[0])
        maximum_depth = (
            float(retained["vmp_depth_teos10_m"].max()) if not retained.empty else np.nan
        )
        reaches_interface = bool(
            np.isfinite(interface) and np.isfinite(maximum_depth) and maximum_depth >= interface
        )
        ctd_time = pd.to_datetime(group["ctd_time_utc"].iloc[0], utc=True)
        vmp_time = pd.to_datetime(group["time_utc"].iloc[0], utc=True)
        records.append(
            {
                "vmp_profile_id": profile_id,
                "vmp_event_id": group["vmp_event_id"].iloc[0],
                "section_key": group["section_key"].iloc[0],
                "ctd_station_id": group["ctd_station_id"].iloc[0],
                "ctd_station_number": group["ctd_station_number"].iloc[0],
                "latitude_deg_n": group["latitude_deg_n"].iloc[0],
                "longitude_deg_e": group["longitude_deg_e"].iloc[0],
                "ctd_time_utc": group["ctd_time_utc"].iloc[0],
                "first_vmp_estimate_time_utc": group["time_utc"].iloc[0],
                "ctd_to_first_vmp_estimate_hours": ((vmp_time - ctd_time).total_seconds() / 3600),
                "match_method": "explicit_station_identity",
                "ctd_match_is_unique": True,
                "vmp_position_source": group["vmp_position_source"].iloc[0],
                "vmp_ctd_horizontal_separation_km": np.nan,
                "stage3_profile_status": stage3_status,
                "stage4_profile_status": status,
                "stage4_profile_reasons": _flags(*reasons),
                "stage4_total_bin_count": len(group),
                "stage4_retained_bin_count": len(retained),
                "stage4_retained_bin_fraction": len(retained) / len(group),
                "vmp_minimum_supported_depth_m": (
                    retained["vmp_depth_teos10_m"].min() if not retained.empty else np.nan
                ),
                "vmp_maximum_supported_depth_m": maximum_depth,
                "ctd_bottom_depth_processed_m": group["ctd_bottom_depth_processed_m"].iloc[0],
                "minimum_bottom_clearance_m": (
                    retained["height_above_ctd_bottom_m"].min() if not retained.empty else np.nan
                ),
                "ctd_sigma0_27_8_interface_depth_m": interface,
                "vmp_reaches_sigma0_27_8_interface": reaches_interface,
                "retained_dense_bin_count": int(
                    retained["ctd_density_class"].eq("dense_layer").sum()
                ),
                "retained_n2_bin_count": int(retained["ctd_n2_s_2"].notna().sum()),
                "retained_positive_n2_bin_count": int(
                    retained["ctd_n2_positive_s_2"].notna().sum()
                ),
                "retained_sigma0_minimum_kg_m3": (
                    retained["ctd_sigma0_kg_m3"].min() if not retained.empty else np.nan
                ),
                "retained_sigma0_maximum_kg_m3": (
                    retained["ctd_sigma0_kg_m3"].max() if not retained.empty else np.nan
                ),
            }
        )
    return pd.DataFrame.from_records(records)


def build_stage4_coverage(
    matched: pd.DataFrame,
    profile_summary: pd.DataFrame,
    metadata: pd.DataFrame,
    ctd_inventory: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize direct VMP support by section and for the full survey."""
    records: list[dict[str, Any]] = []
    for section_key in (*SECTION_IDS, "ALL"):
        if section_key == "ALL":
            ctd = ctd_inventory
            meta = metadata[metadata["deployment_status"].eq("acquired")]
            profiles = profile_summary
            bins = matched[matched["included_in_stage4_product"]]
            label = "All sections"
        else:
            ctd = ctd_inventory[ctd_inventory["section_key"].eq(section_key)]
            meta = metadata[
                metadata["deployment_status"].eq("acquired")
                & metadata["section_key"].eq(section_key)
            ]
            profiles = profile_summary[profile_summary["section_key"].eq(section_key)]
            bins = matched[
                matched["section_key"].eq(section_key) & matched["included_in_stage4_product"]
            ]
            label = section_label(section_key)
        usable = profiles[profiles["stage4_profile_status"].ne("excluded")]
        reaches = usable[usable["vmp_reaches_sigma0_27_8_interface"]]
        records.append(
            {
                "section_key": section_key,
                "section": label,
                "planned_ctd_station_count": ctd["ctd_station_id"].nunique(),
                "acquired_vmp_profile_count": len(meta),
                "acquired_vmp_station_count": meta["ctd_station_id"].nunique(),
                "stage4_usable_vmp_profile_count": len(usable),
                "stage4_usable_vmp_station_count": usable["ctd_station_id"].nunique(),
                "stage4_retained_bin_count": len(bins),
                "stage4_ctd_station_coverage_fraction": (
                    usable["ctd_station_id"].nunique() / ctd["ctd_station_id"].nunique()
                    if len(ctd)
                    else np.nan
                ),
                "profiles_reaching_sigma0_27_8_interface": len(reaches),
                "stations_reaching_sigma0_27_8_interface": reaches["ctd_station_id"].nunique(),
                "retained_dense_bin_count": int(bins["ctd_density_class"].eq("dense_layer").sum()),
                "retained_dense_bin_fraction": (
                    bins["ctd_density_class"].eq("dense_layer").mean() if len(bins) else np.nan
                ),
                "minimum_supported_depth_m": (
                    bins["vmp_depth_teos10_m"].min() if len(bins) else np.nan
                ),
                "maximum_supported_depth_m": (
                    bins["vmp_depth_teos10_m"].max() if len(bins) else np.nan
                ),
                "minimum_bottom_clearance_m": (
                    bins["height_above_ctd_bottom_m"].min() if len(bins) else np.nan
                ),
            }
        )
    return pd.DataFrame.from_records(records)


def build_density_coverage(matched: pd.DataFrame) -> pd.DataFrame:
    """Count direct dissipation support by section and observed density class."""
    retained = matched[matched["included_in_stage4_product"]]
    records: list[dict[str, Any]] = []
    for section_key in SECTION_IDS:
        for density_class in ("upper_layer", "dense_layer"):
            group = retained[
                retained["section_key"].eq(section_key)
                & retained["ctd_density_class"].eq(density_class)
            ]
            records.append(
                {
                    "section_key": section_key,
                    "section": section_label(section_key),
                    "density_class": density_class,
                    "retained_bin_count": len(group),
                    "vmp_profile_count": group["vmp_profile_id"].nunique(),
                    "ctd_station_count": group["ctd_station_id"].nunique(),
                    "minimum_depth_m": (
                        group["vmp_depth_teos10_m"].min() if len(group) else np.nan
                    ),
                    "maximum_depth_m": (
                        group["vmp_depth_teos10_m"].max() if len(group) else np.nan
                    ),
                }
            )
    return pd.DataFrame.from_records(records)


def plot_stage4_overview(
    matched: pd.DataFrame,
    coverage: pd.DataFrame,
    ctd_inventory: pd.DataFrame,
) -> Figure:
    """Plot direct VMP vertical/density support and station coverage."""
    retained = matched[matched["included_in_stage4_product"]]
    figure, axes = plt.subplots(1, 3, figsize=(16, 6.5))
    station_axis, density_axis, coverage_axis = axes

    station_axis.scatter(
        ctd_inventory["ctd_station_number"],
        ctd_inventory["ctd_bottom_depth_m"],
        marker="_",
        s=90,
        color="0.65",
        label="CTD bottom",
    )
    log_epsilon = np.log10(retained["epsilon_qc_w_kg"])
    points = station_axis.scatter(
        retained["ctd_station_number"],
        retained["vmp_depth_teos10_m"],
        c=log_epsilon,
        s=8,
        cmap="viridis",
        vmin=-10,
        vmax=-7,
        alpha=0.75,
    )
    station_axis.invert_yaxis()
    station_axis.set_xlabel("CTD station number")
    station_axis.set_ylabel("Depth (m)")
    station_axis.set_title("Direct VMP support")
    station_axis.grid(color="0.9")
    station_axis.legend(fontsize=8)
    colorbar = figure.colorbar(points, ax=station_axis, pad=0.02)
    colorbar.set_label(r"log$_{10}$ $\epsilon$ (W kg$^{-1}$)")

    density_points = density_axis.scatter(
        retained["epsilon_qc_w_kg"],
        retained["ctd_sigma0_kg_m3"],
        c=retained["vmp_depth_teos10_m"],
        s=8,
        cmap="cividis_r",
        alpha=0.5,
    )
    density_axis.axhline(27.8, color="black", linewidth=1.2, label=r"$\sigma_0=27.8$")
    density_axis.set_xscale("log")
    density_axis.set_xlabel(r"QC-retained $\epsilon$ (W kg$^{-1}$)")
    density_axis.set_ylabel(r"Matched CTD $\sigma_0$ (kg m$^{-3}$)")
    density_axis.set_title("Hydrographic association")
    density_axis.grid(color="0.9", which="both")
    density_axis.legend(fontsize=8)
    density_colorbar = figure.colorbar(density_points, ax=density_axis, pad=0.02)
    density_colorbar.set_label("Depth (m)")

    section = coverage[coverage["section_key"].ne("ALL")]
    x = np.arange(len(section))
    width = 0.25
    coverage_axis.bar(
        x - width,
        section["planned_ctd_station_count"],
        width,
        label="CTD stations",
        color="0.75",
    )
    coverage_axis.bar(
        x,
        section["acquired_vmp_station_count"],
        width,
        label="VMP acquired",
        color="#74a9cf",
    )
    coverage_axis.bar(
        x + width,
        section["stage4_usable_vmp_station_count"],
        width,
        label="CTD association usable",
        color="#0570b0",
    )
    coverage_axis.set_xticks(x, section["section"], rotation=25, ha="right")
    coverage_axis.set_ylabel("Unique station count")
    coverage_axis.set_title("Section coverage")
    coverage_axis.grid(axis="y", color="0.9")
    coverage_axis.legend(fontsize=8)
    figure.suptitle("FAROX25 VMP–CTD CTD association association", fontsize=13)
    figure.tight_layout()
    return figure
