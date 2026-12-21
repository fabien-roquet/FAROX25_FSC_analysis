from __future__ import annotations

import gsw
import numpy as np
import pandas as pd
import pytest

from farox25_analysis.vmp_ctd import (
    CTDStationProfile,
    Stage4Settings,
    attach_vmp_to_ctd,
    interpolate_without_extrapolation,
)


def _settings() -> Stage4Settings:
    return Stage4Settings(
        dense_threshold_kg_m3=27.8,
        maximum_horizontal_bracket_km=4.1,
        maximum_vertical_bracket_dbar=25.0,
        minimum_valid_ctd_levels=3,
    )


def test_interpolation_does_not_extrapolate_or_bridge_large_gaps() -> None:
    result = interpolate_without_extrapolation(
        np.array([0.0, 10.0, 50.0]),
        np.array([0.0, 10.0, 50.0]),
        np.array([-1.0, 5.0, 20.0, 50.0, 51.0]),
        maximum_bracket=20.0,
    )

    np.testing.assert_allclose(result[[1, 3]], [5.0, 50.0])
    assert np.isnan(result[[0, 2, 4]]).all()


def _stage4_inputs() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    latitude = 61.0
    pressures = gsw.p_from_z(np.array([-15.0, -60.0]), latitude)
    bins = pd.DataFrame(
        {
            "vmp_profile_id": ["VMP001", "VMP001"],
            "vmp_event_id": ["VMP001", "VMP001"],
            "section_key": ["FSC_North", "FSC_North"],
            "ctd_station_id": ["STA001", "STA001"],
            "latitude_deg_n": [latitude, latitude],
            "longitude_deg_e": [-1.0, -1.0],
            "pressure_dbar": pressures,
            "time_utc": ["2025-07-04T12:00:00Z", "2025-07-04T12:00:04Z"],
            "epsilon_qc_w_kg": [1e-9, 2e-9],
            "included_in_stage3_product": [True, True],
        }
    )
    summary = pd.DataFrame(
        {
            "vmp_profile_id": ["VMP001"],
            "stage3_profile_status": ["pass"],
            "stage3_profile_reasons": [""],
        }
    )
    metadata = pd.DataFrame(
        {
            "vmp_profile_id": ["VMP001"],
            "ctd_station_id": ["STA001"],
            "section_key": ["FSC_North"],
            "latitude_deg_n": [latitude],
            "longitude_deg_e": [-1.0],
            "ctd_time_utc": ["2025-07-04T11:00:00Z"],
            "ctd_bottom_depth_m": [40.0],
        }
    )
    profiles = {
        "STA001": CTDStationProfile(
            section_key="FSC_North",
            station_id="STA001",
            station_number=1,
            station_distance_km=0.0,
            processed_track_longitude_deg_e=-1.0,
            processed_track_latitude_deg_n=latitude,
            bottom_depth_m=40.0,
            depth_m=np.array([0.0, 10.0, 20.0, 30.0]),
            absolute_salinity_g_kg=np.array([35.0, 35.05, 35.1, 35.15]),
            conservative_temperature_deg_c=np.array([10.0, 9.0, 8.0, 7.0]),
            sigma0_kg_m3=np.array([27.0, 27.5, 27.9, 28.0]),
            interface_depth_m=17.5,
        )
    }
    return bins, summary, metadata, profiles


def test_attach_vmp_to_ctd_preserves_support_without_extrapolation() -> None:
    bins, summary, metadata, profiles = _stage4_inputs()

    matched = attach_vmp_to_ctd(
        bins,
        summary,
        metadata,
        profiles,
        settings=_settings(),
    )

    assert bool(matched.loc[0, "included_in_stage4_product"])
    assert not bool(matched.loc[1, "included_in_stage4_product"])
    assert matched.loc[0, "ctd_density_class"] == "upper_layer"
    assert matched.loc[1, "ctd_density_class"] == "outside_ctd_support"
    assert not bool(matched["vertical_extrapolation_used"].any())
    assert matched["dissipation_source"].eq("direct_vmp_measurement").all()


def test_attach_vmp_to_ctd_rejects_ambiguous_profile_metadata() -> None:
    bins, summary, metadata, profiles = _stage4_inputs()
    metadata = pd.concat([metadata, metadata], ignore_index=True)

    with pytest.raises(ValueError, match="one row per profile"):
        attach_vmp_to_ctd(
            bins,
            summary,
            metadata,
            profiles,
            settings=_settings(),
        )
