"""Direct VMP profile summaries and stratification-based diffusivity estimates."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import gsw
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm
from matplotlib.figure import Figure
from matplotlib.patches import Patch

from .config import load_config
from .sections import SECTION_IDS, section_label
from .vmp_ctd import CTDStationProfile

SAMPLED_SECTION_IDS = tuple(section for section in SECTION_IDS if section != "FSC_South")
REGION_IDS = ("all_sampled", "upper_layer", "pycnocline", "dense_layer", "near_bottom")
REGION_LABELS = {
    "all_sampled": "All sampled",
    "upper_layer": "Upper layer",
    "pycnocline": "Pycnocline",
    "dense_layer": "Dense layer",
    "near_bottom": "Near bottom",
}


@dataclass(frozen=True)
class MixingSettings:
    """Settings for direct-observation mixing summaries."""

    dense_threshold_kg_m3: float
    mixing_efficiency: float
    pycnocline_half_width_m: float
    near_bottom_height_m: float
    elevated_epsilon_threshold_w_kg: float
    minimum_bins_per_profile_region: int
    bootstrap_replicates: int
    bootstrap_random_seed: int
    ts_plot_salinity_min_g_kg: float = 35.0
    ts_plot_salinity_max_g_kg: float = 35.14
    ts_plot_temperature_min_deg_c: float = -1.0
    ts_plot_temperature_max_deg_c: float = 3.5
    ts_plot_vertical_bin_m: float = 25.0
    ts_plot_minimum_samples_per_bin: int = 3
    ts_plot_overflow_threshold_kg_m3: float = 27.8
    ts_plot_transition_width_kg_m3: float = 0.1


def load_mixing_settings() -> MixingSettings:
    """Load physical constants and the single set of region definitions."""
    observations = load_config("observations")["analysis"]
    mixing = load_config("vmp")["mixing"]
    return MixingSettings(
        dense_threshold_kg_m3=float(observations["sigma0_threshold_kg_m3"]),
        mixing_efficiency=float(observations["mixing_efficiency"]),
        pycnocline_half_width_m=float(mixing["pycnocline_half_width_m"]),
        near_bottom_height_m=float(mixing["near_bottom_height_m"]),
        elevated_epsilon_threshold_w_kg=float(mixing["elevated_epsilon_threshold_w_kg"]),
        minimum_bins_per_profile_region=int(mixing["minimum_bins_per_profile_region"]),
        bootstrap_replicates=int(mixing["bootstrap_replicates"]),
        bootstrap_random_seed=int(mixing["bootstrap_random_seed"]),
        ts_plot_salinity_min_g_kg=float(mixing["ts_plot_salinity_min_g_kg"]),
        ts_plot_salinity_max_g_kg=float(mixing["ts_plot_salinity_max_g_kg"]),
        ts_plot_temperature_min_deg_c=float(mixing["ts_plot_temperature_min_deg_c"]),
        ts_plot_temperature_max_deg_c=float(mixing["ts_plot_temperature_max_deg_c"]),
        ts_plot_vertical_bin_m=float(mixing["ts_plot_vertical_bin_m"]),
        ts_plot_minimum_samples_per_bin=int(mixing["ts_plot_minimum_samples_per_bin"]),
        ts_plot_overflow_threshold_kg_m3=float(mixing["ts_plot_overflow_threshold_kg_m3"]),
        ts_plot_transition_width_kg_m3=float(mixing["ts_plot_transition_width_kg_m3"]),
    )


def depth_point_weights(depth_m: np.ndarray) -> np.ndarray:
    """Return midpoint-cell thicknesses for ordered, unique profile samples."""
    depth = np.asarray(depth_m, dtype=float)
    weights = np.full(depth.shape, np.nan, dtype=float)
    finite = np.isfinite(depth)
    if np.count_nonzero(finite) < 2:
        return weights
    finite_indices = np.flatnonzero(finite)
    values = depth[finite_indices]
    order = np.argsort(values)
    sorted_indices = finite_indices[order]
    sorted_depth = values[order]
    if np.any(np.diff(sorted_depth) <= 0):
        raise ValueError("Profile depths must be unique to construct depth weights")
    sorted_weights = np.empty(sorted_depth.size, dtype=float)
    sorted_weights[0] = 0.5 * (sorted_depth[1] - sorted_depth[0])
    sorted_weights[-1] = 0.5 * (sorted_depth[-1] - sorted_depth[-2])
    if sorted_depth.size > 2:
        sorted_weights[1:-1] = 0.5 * (sorted_depth[2:] - sorted_depth[:-2])
    weights[sorted_indices] = sorted_weights
    return weights


def weighted_quantile(values: np.ndarray, weights: np.ndarray, quantile: float) -> float:
    """Calculate a finite positive-weight empirical quantile."""
    value = np.asarray(values, dtype=float)
    weight = np.asarray(weights, dtype=float)
    valid = np.isfinite(value) & np.isfinite(weight) & (weight > 0)
    if not np.any(valid):
        return np.nan
    value = value[valid]
    weight = weight[valid]
    order = np.argsort(value)
    value = value[order]
    weight = weight[order]
    probability = (np.cumsum(weight) - 0.5 * weight) / np.sum(weight)
    return float(np.interp(quantile, probability, value, left=value[0], right=value[-1]))


def _weighted_mean(values: np.ndarray, weights: np.ndarray) -> float:
    valid = np.isfinite(values) & np.isfinite(weights) & (weights > 0)
    if not np.any(valid):
        return np.nan
    return float(np.average(values[valid], weights=weights[valid]))


def _weighted_geometric_mean(values: np.ndarray, weights: np.ndarray) -> float:
    valid = np.isfinite(values) & np.isfinite(weights) & (weights > 0) & (values > 0)
    if not np.any(valid):
        return np.nan
    return float(np.exp(np.average(np.log(values[valid]), weights=weights[valid])))


def _region_mask(group: pd.DataFrame, region: str, settings: MixingSettings) -> np.ndarray:
    sigma0 = group["ctd_sigma0_kg_m3"].to_numpy(dtype=float)
    depth_from_interface = group["depth_minus_sigma0_27_8_interface_m"].to_numpy(dtype=float)
    bottom_clearance = group["height_above_ctd_bottom_m"].to_numpy(dtype=float)
    if region == "all_sampled":
        return np.ones(len(group), dtype=bool)
    if region == "upper_layer":
        return sigma0 < settings.dense_threshold_kg_m3
    if region == "pycnocline":
        return np.abs(depth_from_interface) <= settings.pycnocline_half_width_m
    if region == "dense_layer":
        return sigma0 >= settings.dense_threshold_kg_m3
    if region == "near_bottom":
        return (bottom_clearance >= 0) & (bottom_clearance <= settings.near_bottom_height_m)
    raise KeyError(f"Unknown VMP vertical region: {region}")


def summarize_profiles(
    matched: pd.DataFrame, *, settings: MixingSettings | None = None
) -> pd.DataFrame:
    """Summarize direct epsilon and N2 by complete profile and physical region."""
    configured = load_mixing_settings() if settings is None else settings
    retained = matched[matched["included_in_stage4_product"]].copy()
    records: list[dict[str, Any]] = []
    for profile_id, complete in retained.groupby("vmp_profile_id", sort=False):
        complete = complete.sort_values("vmp_depth_teos10_m")
        depth = complete["vmp_depth_teos10_m"].to_numpy(dtype=float)
        weights = depth_point_weights(depth)
        for region in REGION_IDS:
            mask = _region_mask(complete, region, configured)
            group = complete.loc[mask]
            region_weights = weights[mask]
            epsilon = group["epsilon_qc_w_kg"].to_numpy(dtype=float)
            n2 = group["ctd_n2_s_2"].to_numpy(dtype=float)
            coupled = np.isfinite(epsilon) & np.isfinite(n2) & (epsilon > 0) & (n2 > 0)
            supported = int(np.count_nonzero(coupled)) >= configured.minimum_bins_per_profile_region
            epsilon_mean = _weighted_mean(epsilon[coupled], region_weights[coupled])
            n2_mean = _weighted_mean(n2[coupled], region_weights[coupled])
            diffusivity = (
                configured.mixing_efficiency * epsilon_mean / n2_mean
                if supported and np.isfinite(n2_mean) and n2_mean > 0
                else np.nan
            )
            valid_epsilon = np.isfinite(epsilon) & (epsilon > 0)
            records.append(
                {
                    "vmp_profile_id": profile_id,
                    "vmp_event_id": complete["vmp_event_id"].iloc[0],
                    "section_key": complete["section_key"].iloc[0],
                    "section": section_label(str(complete["section_key"].iloc[0])),
                    "ctd_station_id": complete["ctd_station_id"].iloc[0],
                    "ctd_station_number": complete["ctd_station_number"].iloc[0],
                    "stage3_profile_status": complete["stage3_profile_status"].iloc[0],
                    "region": region,
                    "region_label": REGION_LABELS[region],
                    "region_definition": _region_definition(region, configured),
                    "profile_region_supported": supported,
                    "retained_bin_count": len(group),
                    "coupled_epsilon_positive_n2_bin_count": int(np.count_nonzero(coupled)),
                    "depth_support_m": float(np.nansum(region_weights[valid_epsilon])),
                    "minimum_depth_m": float(group["vmp_depth_teos10_m"].min())
                    if len(group)
                    else np.nan,
                    "maximum_depth_m": float(group["vmp_depth_teos10_m"].max())
                    if len(group)
                    else np.nan,
                    "epsilon_depth_weighted_mean_w_kg": epsilon_mean,
                    "epsilon_depth_weighted_geometric_mean_w_kg": (
                        _weighted_geometric_mean(epsilon, region_weights)
                    ),
                    "epsilon_depth_weighted_median_w_kg": weighted_quantile(
                        epsilon, region_weights, 0.5
                    ),
                    "epsilon_depth_weighted_p10_w_kg": weighted_quantile(
                        epsilon, region_weights, 0.1
                    ),
                    "epsilon_depth_weighted_p90_w_kg": weighted_quantile(
                        epsilon, region_weights, 0.9
                    ),
                    "epsilon_minimum_w_kg": float(np.nanmin(epsilon[valid_epsilon]))
                    if np.any(valid_epsilon)
                    else np.nan,
                    "epsilon_maximum_w_kg": float(np.nanmax(epsilon[valid_epsilon]))
                    if np.any(valid_epsilon)
                    else np.nan,
                    "elevated_epsilon_threshold_w_kg": (configured.elevated_epsilon_threshold_w_kg),
                    "elevated_epsilon_depth_fraction": _weighted_mean(
                        (epsilon >= configured.elevated_epsilon_threshold_w_kg).astype(float),
                        region_weights,
                    ),
                    "positive_n2_depth_weighted_mean_s_2": n2_mean,
                    "representative_k_rho_m2_s": diffusivity,
                    "mixing_efficiency": configured.mixing_efficiency,
                    "diffusivity_method": "gamma_times_ratio_of_depth_weighted_means",
                    "dissipation_source": "direct_vmp_measurement",
                }
            )
    return pd.DataFrame.from_records(records)


def _region_definition(region: str, settings: MixingSettings) -> str:
    if region == "all_sampled":
        return "all retained VMP depths"
    if region == "upper_layer":
        return f"sigma0 < {settings.dense_threshold_kg_m3:g} kg m-3"
    if region == "pycnocline":
        return f"within {settings.pycnocline_half_width_m:g} m of sigma0 interface"
    if region == "dense_layer":
        return f"sigma0 >= {settings.dense_threshold_kg_m3:g} kg m-3"
    return f"within {settings.near_bottom_height_m:g} m of CTD bottom"


def summarize_stations(profile_summary: pd.DataFrame) -> pd.DataFrame:
    """Combine repeated profiles before any station receives spatial weight."""
    supported = profile_summary[profile_summary["profile_region_supported"]]
    keys = ["section_key", "section", "ctd_station_id", "ctd_station_number", "region"]
    records: list[dict[str, Any]] = []
    for identity, group in supported.groupby(keys, sort=False):
        epsilon = float(group["epsilon_depth_weighted_mean_w_kg"].mean())
        n2 = float(group["positive_n2_depth_weighted_mean_s_2"].mean())
        gamma = float(group["mixing_efficiency"].iloc[0])
        records.append(
            dict(
                zip(keys, identity, strict=True),
                region_label=REGION_LABELS[str(identity[-1])],
                vmp_profile_count=len(group),
                epsilon_equal_profile_mean_w_kg=epsilon,
                positive_n2_equal_profile_mean_s_2=n2,
                representative_k_rho_m2_s=gamma * epsilon / n2,
                elevated_epsilon_equal_profile_fraction=float(
                    group["elevated_epsilon_depth_fraction"].mean()
                ),
                mixing_efficiency=gamma,
                station_weighting="equal_profiles_within_station",
                dissipation_source="direct_vmp_measurement",
            )
        )
    return pd.DataFrame.from_records(records)


def _ratio_of_means(group: pd.DataFrame) -> tuple[float, float, float]:
    epsilon = float(group["epsilon_equal_profile_mean_w_kg"].mean())
    n2 = float(group["positive_n2_equal_profile_mean_s_2"].mean())
    gamma = float(group["mixing_efficiency"].iloc[0])
    return epsilon, n2, gamma * epsilon / n2


def _bootstrap_fixed_sections(
    station_summary: pd.DataFrame,
    section_keys: list[str],
    region: str,
    settings: MixingSettings,
    *,
    seed_offset: int,
) -> np.ndarray:
    groups = [
        station_summary[
            station_summary["section_key"].eq(section) & station_summary["region"].eq(region)
        ]
        for section in section_keys
    ]
    groups = [group for group in groups if not group.empty]
    if not groups:
        return np.empty((0, 3))
    rng = np.random.default_rng(settings.bootstrap_random_seed + seed_offset)
    section_epsilon: list[np.ndarray] = []
    section_n2: list[np.ndarray] = []
    for group in groups:
        epsilon = group["epsilon_equal_profile_mean_w_kg"].to_numpy(dtype=float)
        n2 = group["positive_n2_equal_profile_mean_s_2"].to_numpy(dtype=float)
        positions = rng.integers(
            0,
            len(group),
            size=(settings.bootstrap_replicates, len(group)),
        )
        section_epsilon.append(epsilon[positions].mean(axis=1))
        section_n2.append(n2[positions].mean(axis=1))
    epsilon_draws = np.mean(section_epsilon, axis=0)
    n2_draws = np.mean(section_n2, axis=0)
    gamma = float(groups[0]["mixing_efficiency"].iloc[0])
    draws = np.column_stack([epsilon_draws, n2_draws, gamma * epsilon_draws / n2_draws])
    return draws


def _confidence_interval(draws: np.ndarray, column: int) -> tuple[float, float]:
    if draws.size == 0:
        return np.nan, np.nan
    low, high = np.quantile(draws[:, column], [0.025, 0.975])
    return float(low), float(high)


def summarize_sections(
    station_summary: pd.DataFrame, *, settings: MixingSettings | None = None
) -> pd.DataFrame:
    """Build equal-station estimates and station-resampling intervals."""
    configured = load_mixing_settings() if settings is None else settings
    records: list[dict[str, Any]] = []
    for offset, ((section_key, region), group) in enumerate(
        station_summary.groupby(["section_key", "region"], sort=False)
    ):
        epsilon, n2, diffusivity = _ratio_of_means(group)
        draws = _bootstrap_fixed_sections(
            station_summary, [str(section_key)], str(region), configured, seed_offset=offset
        )
        epsilon_ci = _confidence_interval(draws, 0)
        n2_ci = _confidence_interval(draws, 1)
        diffusivity_ci = _confidence_interval(draws, 2)
        records.append(
            {
                "section_key": section_key,
                "section": section_label(str(section_key)),
                "region": region,
                "region_label": REGION_LABELS[str(region)],
                "station_count": len(group),
                "vmp_profile_count": int(group["vmp_profile_count"].sum()),
                "epsilon_equal_station_mean_w_kg": epsilon,
                "epsilon_ci95_low_w_kg": epsilon_ci[0],
                "epsilon_ci95_high_w_kg": epsilon_ci[1],
                "positive_n2_equal_station_mean_s_2": n2,
                "positive_n2_ci95_low_s_2": n2_ci[0],
                "positive_n2_ci95_high_s_2": n2_ci[1],
                "representative_k_rho_m2_s": diffusivity,
                "representative_k_rho_ci95_low_m2_s": diffusivity_ci[0],
                "representative_k_rho_ci95_high_m2_s": diffusivity_ci[1],
                "mixing_efficiency": group["mixing_efficiency"].iloc[0],
                "spatial_weighting": "equal_stations_within_section",
                "uncertainty_method": "station_bootstrap_95_percentile_interval",
                "dissipation_source": "direct_vmp_measurement",
            }
        )
    return pd.DataFrame.from_records(records)


def summarize_sampled_region(
    station_summary: pd.DataFrame, *, settings: MixingSettings | None = None
) -> pd.DataFrame:
    """Combine the three sampled sections with equal section weight."""
    configured = load_mixing_settings() if settings is None else settings
    records: list[dict[str, Any]] = []
    for offset, region in enumerate(REGION_IDS, start=100):
        available = [
            section
            for section in SAMPLED_SECTION_IDS
            if np.any(
                station_summary["section_key"].eq(section) & station_summary["region"].eq(region)
            )
        ]
        sections = []
        for section in available:
            group = station_summary[
                station_summary["section_key"].eq(section) & station_summary["region"].eq(region)
            ]
            sections.append(_ratio_of_means(group))
        if not sections:
            continue
        epsilon = float(np.mean([value[0] for value in sections]))
        n2 = float(np.mean([value[1] for value in sections]))
        gamma = configured.mixing_efficiency
        draws = _bootstrap_fixed_sections(
            station_summary, available, region, configured, seed_offset=offset
        )
        epsilon_ci = _confidence_interval(draws, 0)
        n2_ci = _confidence_interval(draws, 1)
        diffusivity_ci = _confidence_interval(draws, 2)
        records.append(
            {
                "region": region,
                "region_label": REGION_LABELS[region],
                "sampled_sections": ";".join(available),
                "section_count": len(available),
                "station_count": int(
                    station_summary[
                        station_summary["section_key"].isin(available)
                        & station_summary["region"].eq(region)
                    ]["ctd_station_id"].nunique()
                ),
                "epsilon_equal_section_mean_w_kg": epsilon,
                "epsilon_ci95_low_w_kg": epsilon_ci[0],
                "epsilon_ci95_high_w_kg": epsilon_ci[1],
                "positive_n2_equal_section_mean_s_2": n2,
                "positive_n2_ci95_low_s_2": n2_ci[0],
                "positive_n2_ci95_high_s_2": n2_ci[1],
                "representative_k_rho_m2_s": gamma * epsilon / n2,
                "representative_k_rho_ci95_low_m2_s": diffusivity_ci[0],
                "representative_k_rho_ci95_high_m2_s": diffusivity_ci[1],
                "mixing_efficiency": gamma,
                "spatial_weighting": "equal_stations_then_equal_sampled_sections",
                "unsampled_section": "FSC_South",
                "scope": "sampled_sections_only_not_a_volume_weighted_domain_estimate",
                "dissipation_source": "direct_vmp_measurement",
            }
        )
    return pd.DataFrame.from_records(records)


def compare_with_bulk_requirement(
    station_summary: pd.DataFrame,
    bulk_requirement: pd.DataFrame,
    *,
    settings: MixingSettings | None = None,
) -> pd.DataFrame:
    """Compare observed pycnocline mixing with zero-storage bulk requirements."""
    configured = load_mixing_settings() if settings is None else settings
    sampled = station_summary[station_summary["region"].eq("pycnocline")]
    records: list[dict[str, Any]] = []
    for offset, row in bulk_requirement.reset_index(drop=True).iterrows():
        if bool(row["is_total"]):
            requested = list(SAMPLED_SECTION_IDS)
            explicitly_missing = ["FSC_South"]
            status = "all_three_sampled_sections_south_missing"
        else:
            requested = [str(row["up"]), str(row["dn"])]
            explicitly_missing = []
            status = "both_reach_boundaries_sampled"
        available = [section for section in requested if sampled["section_key"].eq(section).any()]
        missing = explicitly_missing + [
            section for section in requested if section not in available
        ]
        if missing and not bool(row["is_total"]):
            status = "one_reach_boundary_sampled"
        section_values = []
        for section in available:
            section_values.append(_ratio_of_means(sampled[sampled["section_key"].eq(section)]))
        if section_values:
            epsilon = float(np.mean([value[0] for value in section_values]))
            n2 = float(np.mean([value[1] for value in section_values]))
            diffusivity = configured.mixing_efficiency * epsilon / n2
            draws = _bootstrap_fixed_sections(
                sampled,
                available,
                "pycnocline",
                configured,
                seed_offset=(102 if bool(row["is_total"]) else 200 + offset),
            )
        else:
            epsilon = n2 = diffusivity = np.nan
            draws = np.empty((0, 3))
            status = "no_reach_boundary_sampled"
        epsilon_ci = _confidence_interval(draws, 0)
        diffusivity_ci = _confidence_interval(draws, 2)
        required_epsilon = float(row["eps"])
        required_diffusivity = float(row["K"])
        records.append(
            {
                "reach": row["label"],
                "is_total_reach": bool(row["is_total"]),
                "observed_sections_used": ";".join(available),
                "missing_sections": ";".join(missing),
                "comparison_status": status,
                "observed_station_count": int(
                    sampled[sampled["section_key"].isin(available)]["ctd_station_id"].nunique()
                ),
                "observed_pycnocline_epsilon_w_kg": epsilon,
                "observed_pycnocline_epsilon_ci95_low_w_kg": epsilon_ci[0],
                "observed_pycnocline_epsilon_ci95_high_w_kg": epsilon_ci[1],
                "observed_pycnocline_positive_n2_s_2": n2,
                "observed_pycnocline_k_rho_m2_s": diffusivity,
                "observed_pycnocline_k_rho_ci95_low_m2_s": diffusivity_ci[0],
                "observed_pycnocline_k_rho_ci95_high_m2_s": diffusivity_ci[1],
                "zero_storage_required_epsilon_w_kg": required_epsilon,
                "zero_storage_required_k_rho_m2_s": required_diffusivity,
                "observed_to_required_epsilon_ratio": epsilon / required_epsilon,
                "observed_to_required_k_rho_ratio": diffusivity / required_diffusivity,
                "required_to_observed_k_rho_factor": required_diffusivity / diffusivity,
                "interpretation": (
                    "direct sampled-section mixing versus uncertain zero-storage bulk "
                    "transformation requirement"
                ),
            }
        )
    return pd.DataFrame.from_records(records)


def summarize_ts_mixing_bins(
    matched: pd.DataFrame, *, settings: MixingSettings | None = None
) -> pd.DataFrame:
    """Average direct VMP values into station-level depth bins for T-S curves."""
    configured = load_mixing_settings() if settings is None else settings
    retained = matched[matched["included_in_stage4_product"]].copy()
    profile_records: list[dict[str, Any]] = []
    for profile_id, profile in retained.groupby("vmp_profile_id", sort=False):
        profile = profile.sort_values("vmp_depth_teos10_m").copy()
        depth = profile["vmp_depth_teos10_m"].to_numpy(dtype=float)
        profile["_depth_weight_m"] = depth_point_weights(depth)
        profile["_ts_depth_bin"] = np.floor(depth / configured.ts_plot_vertical_bin_m).astype(int)
        for depth_bin, group in profile.groupby("_ts_depth_bin", sort=True):
            weights = group["_depth_weight_m"].to_numpy(dtype=float)
            epsilon = group["epsilon_qc_w_kg"].to_numpy(dtype=float)
            n2 = group["ctd_n2_s_2"].to_numpy(dtype=float)
            coupled = np.isfinite(epsilon) & np.isfinite(n2) & (epsilon > 0) & (n2 > 0)
            if np.count_nonzero(coupled) < configured.ts_plot_minimum_samples_per_bin:
                continue
            profile_records.append(
                {
                    "vmp_profile_id": profile_id,
                    "section_key": group["section_key"].iloc[0],
                    "ctd_station_id": group["ctd_station_id"].iloc[0],
                    "ctd_station_number": group["ctd_station_number"].iloc[0],
                    "depth_bin_index": int(depth_bin),
                    "depth_bin_center_m": (
                        (float(depth_bin) + 0.5) * configured.ts_plot_vertical_bin_m
                    ),
                    "sample_count": int(np.count_nonzero(coupled)),
                    "absolute_salinity_g_kg": _weighted_mean(
                        group["ctd_absolute_salinity_g_kg"].to_numpy(dtype=float),
                        weights,
                    ),
                    "conservative_temperature_deg_c": _weighted_mean(
                        group["ctd_conservative_temperature_deg_c"].to_numpy(dtype=float),
                        weights,
                    ),
                    "sigma0_kg_m3": _weighted_mean(
                        group["ctd_sigma0_kg_m3"].to_numpy(dtype=float), weights
                    ),
                    "epsilon_depth_weighted_mean_w_kg": _weighted_mean(
                        epsilon[coupled], weights[coupled]
                    ),
                    "positive_n2_depth_weighted_mean_s_2": _weighted_mean(
                        n2[coupled], weights[coupled]
                    ),
                }
            )
    profile_bins = pd.DataFrame.from_records(profile_records)
    if profile_bins.empty:
        return profile_bins

    station_records: list[dict[str, Any]] = []
    keys = [
        "section_key",
        "ctd_station_id",
        "ctd_station_number",
        "depth_bin_index",
        "depth_bin_center_m",
    ]
    for identity, group in profile_bins.groupby(keys, sort=False):
        epsilon = float(group["epsilon_depth_weighted_mean_w_kg"].mean())
        n2 = float(group["positive_n2_depth_weighted_mean_s_2"].mean())
        station_records.append(
            dict(
                zip(keys, identity, strict=True),
                section=section_label(str(identity[0])),
                vmp_profile_count=len(group),
                direct_sample_count=int(group["sample_count"].sum()),
                absolute_salinity_g_kg=float(group["absolute_salinity_g_kg"].mean()),
                conservative_temperature_deg_c=float(
                    group["conservative_temperature_deg_c"].mean()
                ),
                sigma0_kg_m3=float(group["sigma0_kg_m3"].mean()),
                epsilon_equal_profile_mean_w_kg=epsilon,
                positive_n2_equal_profile_mean_s_2=n2,
                representative_k_rho_m2_s=(configured.mixing_efficiency * epsilon / n2),
                vertical_bin_width_m=configured.ts_plot_vertical_bin_m,
                mixing_efficiency=configured.mixing_efficiency,
                averaging_method=(
                    "depth_weighted_within_profile_then_equal_profiles_within_station"
                ),
                dissipation_source="direct_vmp_measurement",
            )
        )
    return pd.DataFrame.from_records(station_records)


def _epsilon_colormap() -> mpl.colors.Colormap:
    """Return a high-contrast sequential map with intuitive warm high values."""
    colors = (
        "#313695",
        "#2468b4",
        "#1fa3c4",
        "#38c878",
        "#f2d338",
        "#f68b1f",
        "#bd2433",
    )
    colormap = mpl.colors.LinearSegmentedColormap.from_list("farox_epsilon_contrast", colors)
    return colormap.with_extremes(under="#27206f", over="#8e1535")


def plot_epsilon_ts_bulk_comparison(
    ts_bins: pd.DataFrame,
    ctd_profiles: dict[str, CTDStationProfile],
    comparison: pd.DataFrame,
    *,
    settings: MixingSettings | None = None,
) -> Figure:
    """Show direct epsilon in T-S space and against bulk requirements."""
    configured = load_mixing_settings() if settings is None else settings
    figure, (ts_axis, comparison_axis) = plt.subplots(
        1,
        2,
        figsize=(15.5, 7.8),
        gridspec_kw={"width_ratios": (1.35, 1.0), "wspace": 0.2},
    )
    epsilon_cmap = _epsilon_colormap()
    epsilon_norm = LogNorm(3e-10, 3e-8)
    salinity_limits = (
        configured.ts_plot_salinity_min_g_kg,
        configured.ts_plot_salinity_max_g_kg,
    )
    temperature_limits = (
        configured.ts_plot_temperature_min_deg_c,
        configured.ts_plot_temperature_max_deg_c,
    )
    salinity_grid, temperature_grid = np.meshgrid(
        np.linspace(*salinity_limits, 300),
        np.linspace(*temperature_limits, 300),
    )
    sigma_grid = gsw.sigma0(salinity_grid, temperature_grid)

    overflow_threshold_kg_m3 = configured.ts_plot_overflow_threshold_kg_m3
    transition_threshold_kg_m3 = (
        overflow_threshold_kg_m3 - configured.ts_plot_transition_width_kg_m3
    )
    maximum_sigma = float(np.nanmax(sigma_grid))
    ts_axis.contourf(
        salinity_grid,
        temperature_grid,
        sigma_grid,
        levels=[
            transition_threshold_kg_m3,
            overflow_threshold_kg_m3,
            maximum_sigma + 0.01,
        ],
        colors=("#f3ead2", "#dce5e8"),
        alpha=0.72,
        zorder=0,
    )
    minor_levels = np.arange(27.65, 28.16, 0.1)
    major_levels = np.arange(27.6, 28.21, 0.1)
    ts_axis.contour(
        salinity_grid,
        temperature_grid,
        sigma_grid,
        levels=minor_levels,
        colors="0.84",
        linewidths=0.45,
        zorder=1,
    )
    major = ts_axis.contour(
        salinity_grid,
        temperature_grid,
        sigma_grid,
        levels=major_levels,
        colors="0.68",
        linewidths=0.65,
        zorder=1,
    )
    ts_axis.clabel(major, fmt="%.1f", fontsize=9, inline=True)
    ts_axis.contour(
        salinity_grid,
        temperature_grid,
        sigma_grid,
        levels=[overflow_threshold_kg_m3],
        colors="0.2",
        linewidths=1.25,
        zorder=1,
    )
    for profile in ctd_profiles.values():
        finite = np.isfinite(profile.absolute_salinity_g_kg) & np.isfinite(
            profile.conservative_temperature_deg_c
        )
        ts_axis.plot(
            profile.absolute_salinity_g_kg[finite],
            profile.conservative_temperature_deg_c[finite],
            color="black",
            linewidth=0.5,
            alpha=0.2,
            zorder=2,
        )
    epsilon_column = "epsilon_equal_profile_mean_w_kg"
    direct = ts_bins.loc[
        np.isfinite(ts_bins["absolute_salinity_g_kg"])
        & np.isfinite(ts_bins["conservative_temperature_deg_c"])
        & np.isfinite(ts_bins[epsilon_column])
        & (ts_bins[epsilon_column] > 0)
    ].sort_values(epsilon_column)
    ts_axis.scatter(
        direct["absolute_salinity_g_kg"],
        direct["conservative_temperature_deg_c"],
        c=direct[epsilon_column],
        cmap=epsilon_cmap,
        norm=epsilon_norm,
        marker="s",
        s=46,
        alpha=0.58,
        edgecolors="none",
        linewidths=0,
        rasterized=True,
        zorder=4,
    )
    ts_axis.set_xlim(*salinity_limits)
    ts_axis.set_ylim(*temperature_limits)
    ts_axis.grid(color="0.93", linewidth=0.5)
    ts_axis.tick_params(direction="out", top=True, labelsize=11)
    ts_axis.set_title(r"a  Dissipation in T–S space", fontsize=13, fontweight="bold", loc="left")
    ts_axis.set_xlabel(r"$S_A$ (g kg$^{-1}$)", fontsize=12)
    ts_axis.set_ylabel(r"$\Theta$ (°C)", fontsize=12)
    ts_axis.legend(
        handles=(
            Patch(
                facecolor="#f3ead2",
                edgecolor="none",
                alpha=0.72,
                label=(
                    rf"Transition: ${transition_threshold_kg_m3:.1f} \leq "
                    rf"\sigma_0 < {overflow_threshold_kg_m3:.1f}$"
                ),
            ),
            Patch(
                facecolor="#dce5e8",
                edgecolor="none",
                alpha=0.72,
                label=(
                    rf"Overflow water: $\sigma_0 \geq "
                    rf"{overflow_threshold_kg_m3:.1f}$"
                ),
            ),
        ),
        loc="lower right",
        fontsize=9.5,
        framealpha=0.9,
    )

    colorbar_axis = figure.add_axes((0.075, 0.105, 0.47, 0.028))
    scalar = mpl.cm.ScalarMappable(norm=epsilon_norm, cmap=epsilon_cmap)
    colorbar = figure.colorbar(scalar, cax=colorbar_axis, orientation="horizontal", extend="both")
    colorbar.set_label(r"Direct 25 m mean $\epsilon$ (W kg$^{-1}$)", fontsize=11)
    colorbar.ax.tick_params(labelsize=10)

    positions = np.arange(len(comparison))
    observed = comparison["observed_pycnocline_epsilon_w_kg"].to_numpy(dtype=float)
    observed_low = comparison["observed_pycnocline_epsilon_ci95_low_w_kg"].to_numpy(dtype=float)
    observed_high = comparison["observed_pycnocline_epsilon_ci95_high_w_kg"].to_numpy(dtype=float)
    required = comparison["zero_storage_required_epsilon_w_kg"].to_numpy(dtype=float)
    mean_observed = float(np.nanmean(observed))
    mean_required = float(np.nanmean(required))
    comparison_axis.axhline(
        mean_observed,
        color="#2166ac",
        linewidth=1.8,
        linestyle="--",
        label="Mean direct ε",
        zorder=2,
    )
    comparison_axis.axhline(
        mean_required,
        color="#bd2433",
        linewidth=1.8,
        linestyle="--",
        label="Mean zero-storage requirement",
        zorder=2,
    )
    comparison_axis.errorbar(
        positions - 0.06,
        observed,
        yerr=np.vstack([observed - observed_low, observed_high - observed]),
        fmt="o",
        color="#2166ac",
        markerfacecolor="#2ca9c2",
        markeredgecolor="white",
        markeredgewidth=0.8,
        markersize=8,
        capsize=3,
        label="Direct pycnocline ε",
        zorder=4,
    )
    comparison_axis.scatter(
        positions + 0.06,
        required,
        marker="D",
        s=65,
        color="#bd2433",
        edgecolor="white",
        linewidth=0.8,
        label="Nominal zero-storage requirement",
        zorder=4,
    )
    labels = []
    for reach in comparison["reach"]:
        label = str(reach).replace("FSC ", "").replace("Nolsø–Flugga", "NF").replace("→", "–")
        labels.append(label)
    comparison_axis.set_xticks(positions, labels, rotation=18, ha="right")
    comparison_axis.tick_params(labelsize=10.5)
    comparison_axis.set_yscale("log")
    comparison_axis.set_ylim(8e-10, 3e-6)
    comparison_axis.set_ylabel(r"$\epsilon$ (W kg$^{-1}$)", fontsize=12)
    comparison_axis.set_title(
        "b  Direct versus required dissipation",
        fontsize=13,
        fontweight="bold",
        loc="left",
    )
    comparison_axis.grid(axis="y", color="0.88", which="both", linewidth=0.6)
    comparison_axis.legend(fontsize=9, loc="upper center", ncol=2)

    figure.subplots_adjust(left=0.065, right=0.98, bottom=0.2, top=0.96)
    return figure


def plot_profile_inspection(
    matched: pd.DataFrame,
    ctd_profiles: dict[str, CTDStationProfile],
    *,
    settings: MixingSettings | None = None,
) -> Figure:
    """Show every retained VMP profile beside its matched density and N2."""
    configured = load_mixing_settings() if settings is None else settings
    retained = matched[matched["included_in_stage4_product"]]
    sections = [
        section for section in SAMPLED_SECTION_IDS if retained["section_key"].eq(section).any()
    ]
    figure, axes = plt.subplots(len(sections), 4, figsize=(15.5, 13), sharey="row", squeeze=False)
    station_numbers = retained["ctd_station_number"].to_numpy(dtype=float)
    norm = mpl.colors.Normalize(np.nanmin(station_numbers), np.nanmax(station_numbers))
    cmap = mpl.colormaps["turbo"]
    for row, section in enumerate(sections):
        section_data = retained[retained["section_key"].eq(section)]
        station_ids = section_data["ctd_station_id"].drop_duplicates()
        for station_id in station_ids:
            profile = ctd_profiles[str(station_id)]
            color = cmap(norm(profile.station_number))
            axes[row, 0].plot(
                profile.sigma0_kg_m3, profile.depth_m, color=color, alpha=0.75, linewidth=0.9
            )
        for profile_id, group in section_data.groupby("vmp_profile_id", sort=False):
            group = group.sort_values("vmp_depth_teos10_m")
            number = float(group["ctd_station_number"].iloc[0])
            color = cmap(norm(number))
            linestyle = "--" if str(group["stage3_profile_status"].iloc[0]) == "review" else "-"
            depth = group["vmp_depth_teos10_m"].to_numpy(dtype=float)
            n2 = group["ctd_n2_positive_s_2"].to_numpy(dtype=float)
            epsilon = group["epsilon_qc_w_kg"].to_numpy(dtype=float)
            local_k = configured.mixing_efficiency * epsilon / n2
            axes[row, 1].plot(n2, depth, color=color, linestyle=linestyle, linewidth=0.9)
            axes[row, 2].plot(epsilon, depth, color=color, linestyle=linestyle, linewidth=0.9)
            axes[row, 3].plot(local_k, depth, color=color, linestyle=linestyle, linewidth=0.9)
        axes[row, 0].axvline(
            configured.dense_threshold_kg_m3, color="black", linewidth=1.2, zorder=0
        )
        axes[row, 0].set_ylabel(f"{section_label(section)}\nDepth (m)")
        for column in range(4):
            axes[row, column].invert_yaxis()
            axes[row, column].grid(color="0.9", which="both", linewidth=0.6)
        for column in (1, 2, 3):
            axes[row, column].set_xscale("log")
    axes[0, 0].set_title(r"Matched CTD $\sigma_0$")
    axes[0, 1].set_title(r"Matched CTD $N^2$")
    axes[0, 2].set_title(r"Direct VMP $\epsilon$")
    axes[0, 3].set_title(r"Local $K_\rho=0.2\epsilon/N^2$")
    axes[-1, 0].set_xlabel(r"$\sigma_0$ (kg m$^{-3}$)")
    axes[-1, 1].set_xlabel(r"$N^2$ (s$^{-2}$)")
    axes[-1, 2].set_xlabel(r"$\epsilon$ (W kg$^{-1}$)")
    axes[-1, 3].set_xlabel(r"Diagnostic $K_\rho$ (m$^2$ s$^{-1}$)")
    scalar = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
    colorbar_axis = figure.add_axes((0.91, 0.19, 0.015, 0.62))
    colorbar = figure.colorbar(scalar, cax=colorbar_axis)
    colorbar.set_label("CTD station number")
    figure.suptitle(
        "FAROX25 direct VMP profiles and matched hydrography\n"
        "Dashed profiles carry a spectral processing review flag; "
        "pointwise diffusivity is diagnostic",
        fontsize=13,
    )
    figure.subplots_adjust(left=0.08, right=0.88, bottom=0.07, top=0.91, wspace=0.2, hspace=0.15)
    return figure


def plot_mixing_summary(
    station_summary: pd.DataFrame,
    section_summary: pd.DataFrame,
    sampled_summary: pd.DataFrame,
    comparison: pd.DataFrame,
) -> Figure:
    """Plot station variability, robust K estimates, and bulk requirements."""
    figure, axes = plt.subplots(1, 3, figsize=(17, 5.8))
    regions = list(REGION_IDS)
    x = np.arange(len(regions), dtype=float)
    section_colors = {"FSC_North": "#2166ac", "FSC_NF": "#1b9e77", "FSC_Center": "#d95f02"}
    section_offsets = {
        section: offset
        for section, offset in zip(SAMPLED_SECTION_IDS, (-0.22, 0, 0.22), strict=True)
    }
    rng = np.random.default_rng(42)
    for section in SAMPLED_SECTION_IDS:
        color = section_colors[section]
        for region_index, region in enumerate(regions):
            station = station_summary[
                station_summary["section_key"].eq(section) & station_summary["region"].eq(region)
            ]
            if station.empty:
                continue
            jitter = rng.uniform(-0.045, 0.045, len(station))
            axes[0].scatter(
                region_index + section_offsets[section] + jitter,
                station["epsilon_equal_profile_mean_w_kg"],
                color=color,
                s=20,
                alpha=0.55,
                edgecolor="none",
            )
        aggregate = section_summary[section_summary["section_key"].eq(section)].set_index("region")
        valid_regions = [region for region in regions if region in aggregate.index]
        positions = np.array([regions.index(region) for region in valid_regions], dtype=float)
        axes[0].scatter(
            positions + section_offsets[section],
            aggregate.loc[valid_regions, "epsilon_equal_station_mean_w_kg"],
            color=color,
            marker="D",
            s=48,
            label=section_label(section),
            edgecolor="black",
            linewidth=0.35,
            zorder=4,
        )
    axes[0].axhline(1e-8, color="0.35", linestyle=":", linewidth=1, label="Patch indicator")
    axes[0].set_yscale("log")
    axes[0].set_ylabel(r"Depth-mean $\epsilon$ (W kg$^{-1}$)")
    axes[0].set_title("a  Direct station profiles")
    axes[0].legend(fontsize=7, loc="upper left")

    sampled_indexed = sampled_summary.set_index("region")
    for section in SAMPLED_SECTION_IDS:
        aggregate = section_summary[section_summary["section_key"].eq(section)].set_index("region")
        valid_regions = [region for region in regions if region in aggregate.index]
        positions = np.array([regions.index(region) for region in valid_regions], dtype=float)
        axes[1].scatter(
            positions + section_offsets[section],
            aggregate.loc[valid_regions, "representative_k_rho_m2_s"],
            color=section_colors[section],
            s=34,
            alpha=0.85,
        )
    y = sampled_indexed.loc[regions, "representative_k_rho_m2_s"].to_numpy()
    low = sampled_indexed.loc[regions, "representative_k_rho_ci95_low_m2_s"].to_numpy()
    high = sampled_indexed.loc[regions, "representative_k_rho_ci95_high_m2_s"].to_numpy()
    axes[1].errorbar(
        x,
        y,
        yerr=np.vstack([y - low, high - y]),
        fmt="D",
        markersize=6,
        color="black",
        capsize=3,
        label="Equal-section estimate",
        zorder=5,
    )
    axes[1].set_yscale("log")
    axes[1].set_ylabel(r"Representative $K_\rho$ (m$^2$ s$^{-1}$)")
    axes[1].set_title("b  Ratio of averaged ε and N²")
    axes[1].legend(fontsize=8)

    reach_x = np.arange(len(comparison))
    observed = comparison["observed_pycnocline_k_rho_m2_s"].to_numpy()
    observed_low = comparison["observed_pycnocline_k_rho_ci95_low_m2_s"].to_numpy()
    observed_high = comparison["observed_pycnocline_k_rho_ci95_high_m2_s"].to_numpy()
    required = comparison["zero_storage_required_k_rho_m2_s"].to_numpy()
    axes[2].errorbar(
        reach_x - 0.08,
        observed,
        yerr=np.vstack([observed - observed_low, observed_high - observed]),
        fmt="o",
        color="#2166ac",
        capsize=3,
        label="Direct VMP pycnocline",
    )
    axes[2].scatter(
        reach_x + 0.08,
        required,
        marker="s",
        color="#b2182b",
        label="Zero-storage requirement",
    )
    for index, factor in enumerate(comparison["required_to_observed_k_rho_factor"]):
        axes[2].text(
            index,
            np.sqrt(observed[index] * required[index]),
            f"×{factor:.0f}",
            ha="center",
            fontsize=8,
        )
    axes[2].set_yscale("log")
    axes[2].set_xticks(
        reach_x,
        ["South–Central*", "Central–NF", "NF–North", "Full reach*"],
        rotation=20,
        ha="right",
    )
    axes[2].set_ylabel(r"$K_\rho$ (m$^2$ s$^{-1}$)")
    axes[2].set_title("c  Mixing is below bulk requirement")
    axes[2].legend(fontsize=8)
    axes[2].text(
        0.01,
        0.01,
        "*FSC South has no VMP; comparison uses sampled sections only",
        transform=axes[2].transAxes,
        fontsize=7,
        va="bottom",
    )
    for axis in axes:
        axis.grid(color="0.9", which="both", linewidth=0.6)
    for axis in axes[:2]:
        axis.set_xticks(x, [REGION_LABELS[region] for region in regions], rotation=25, ha="right")
    figure.suptitle(
        "Observed mixing is locally elevated but too weak for substantial "
        "channel-scale transformation",
        fontsize=13,
    )
    figure.tight_layout()
    return figure
