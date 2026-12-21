from __future__ import annotations

import numpy as np
import pandas as pd

from farox25_analysis.vmp_mixing import (
    MixingSettings,
    depth_point_weights,
    summarize_profiles,
    summarize_stations,
    summarize_ts_mixing_bins,
)


def _settings() -> MixingSettings:
    return MixingSettings(
        dense_threshold_kg_m3=27.8,
        mixing_efficiency=0.2,
        pycnocline_half_width_m=50.0,
        near_bottom_height_m=100.0,
        elevated_epsilon_threshold_w_kg=1e-8,
        minimum_bins_per_profile_region=2,
        bootstrap_replicates=20,
        bootstrap_random_seed=1,
    )


def test_depth_point_weights_represent_midpoint_cells() -> None:
    weights = depth_point_weights(np.array([0.0, 10.0, 30.0]))
    np.testing.assert_allclose(weights, [5.0, 15.0, 10.0])
    assert weights.sum() == 30.0


def _matched_profile(profile_id: str, epsilon: float) -> pd.DataFrame:
    depth = np.array([10.0, 20.0, 40.0])
    return pd.DataFrame(
        {
            "vmp_profile_id": profile_id,
            "vmp_event_id": profile_id.split("_")[0],
            "section_key": "FSC_North",
            "ctd_station_id": "STA003",
            "ctd_station_number": 3,
            "stage3_profile_status": "pass",
            "included_in_stage4_product": True,
            "vmp_depth_teos10_m": depth,
            "epsilon_qc_w_kg": [epsilon, epsilon, epsilon],
            "ctd_n2_s_2": [1e-5, 1e-5, 1e-5],
            "ctd_absolute_salinity_g_kg": [35.10, 35.08, 35.05],
            "ctd_conservative_temperature_deg_c": [3.0, 2.0, 1.0],
            "ctd_sigma0_kg_m3": [27.7, 27.8, 27.9],
            "depth_minus_sigma0_27_8_interface_m": [-10.0, 0.0, 20.0],
            "height_above_ctd_bottom_m": [120.0, 110.0, 90.0],
        }
    )


def test_profile_diffusivity_uses_ratio_of_depth_means() -> None:
    profile = summarize_profiles(_matched_profile("VMP003_01", 2e-9), settings=_settings())
    all_depths = profile.set_index("region").loc["all_sampled"]

    assert bool(all_depths["profile_region_supported"])
    np.testing.assert_allclose(all_depths["epsilon_depth_weighted_mean_w_kg"], 2e-9)
    np.testing.assert_allclose(all_depths["representative_k_rho_m2_s"], 4e-5)


def test_repeated_profiles_do_not_double_weight_a_station() -> None:
    profiles = pd.concat(
        [
            summarize_profiles(_matched_profile("VMP003_01", 1e-9), settings=_settings()),
            summarize_profiles(_matched_profile("VMP003_02", 3e-9), settings=_settings()),
        ],
        ignore_index=True,
    )
    station = summarize_stations(profiles).set_index("region").loc["all_sampled"]

    assert station["vmp_profile_count"] == 2
    np.testing.assert_allclose(station["epsilon_equal_profile_mean_w_kg"], 2e-9)
    np.testing.assert_allclose(station["representative_k_rho_m2_s"], 4e-5)


def test_ts_bins_combine_repeated_profiles_before_plotting() -> None:
    first = _matched_profile("VMP003_01", 1e-9)
    second = _matched_profile("VMP003_02", 3e-9)
    settings = MixingSettings(
        dense_threshold_kg_m3=27.8,
        mixing_efficiency=0.2,
        pycnocline_half_width_m=50.0,
        near_bottom_height_m=100.0,
        elevated_epsilon_threshold_w_kg=1e-8,
        minimum_bins_per_profile_region=2,
        bootstrap_replicates=20,
        bootstrap_random_seed=1,
        ts_plot_vertical_bin_m=50.0,
        ts_plot_minimum_samples_per_bin=2,
    )
    bins = summarize_ts_mixing_bins(
        pd.concat([first, second], ignore_index=True), settings=settings
    )

    assert len(bins) == 1
    assert bins.loc[0, "vmp_profile_count"] == 2
    np.testing.assert_allclose(bins.loc[0, "epsilon_equal_profile_mean_w_kg"], 2e-9)
    np.testing.assert_allclose(bins.loc[0, "representative_k_rho_m2_s"], 4e-5)
