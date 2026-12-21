from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import savemat

from farox25_analysis.vmp import read_odas_mat, select_downcast
from farox25_analysis.vmp_dissipation import (
    cross_spectral_matrices,
    kinematic_viscosity_seawater,
    load_dissipation_settings,
    nasmyth_spectrum,
    probe_sensitivity,
)
from farox25_analysis.vmp_qc import VMPQCThresholds, summarize_profiles


def _write_test_profile(path: Path) -> None:
    pressure = np.concatenate([np.linspace(0, 100, 101), np.linspace(100, 0, 101)])
    n_slow = pressure.size
    n_fast = 4 * n_slow
    savemat(
        path,
        {
            "fs_fast": 256.0,
            "fs_slow": 64.0,
            "date": "2025-07-04",
            "time": "13:45:53.278",
            "t_slow": np.arange(n_slow) / 64.0,
            "P_slow": pressure,
            "speed_slow": np.full(n_slow, 0.7),
            "W_slow": np.concatenate([np.full(101, 0.7), np.full(101, -0.7)]),
            "Incl_X": np.full(n_slow, 1.5),
            "Incl_Y": np.full(n_slow, 90.0),
            "t_fast": np.arange(n_fast) / 256.0,
            "sh1": np.linspace(-1, 1, n_fast),
            "sh2": np.linspace(1, -1, n_fast),
            "Ax": np.zeros(n_fast),
            "Ay": np.zeros(n_fast),
            "P_fast": np.linspace(0, 120, n_fast),
            "speed_fast": np.full(n_fast, 0.7),
            "temperature_fast": np.linspace(10, 5, n_fast),
        },
    )


def _thresholds() -> VMPQCThresholds:
    return VMPQCThresholds(
        surface_exclusion_dbar=10.0,
        turnaround_exclusion_dbar=2.0,
        minimum_profile_span_dbar=50.0,
        minimum_fall_speed_m_s=0.4,
        maximum_fall_speed_m_s=1.2,
        minimum_speed_in_range_fraction=0.8,
        maximum_abs_pitch_deg=10.0,
        minimum_pitch_in_range_fraction=0.9,
        minimum_finite_core_fraction=0.99,
        minimum_nondecreasing_pressure_fraction=0.95,
        pressure_reversal_tolerance_dbar=0.05,
        partial_water_column_fraction=0.75,
    )


def test_read_odas_mat_and_select_downcast(tmp_path: Path) -> None:
    path = tmp_path / "vmp001.mat"
    _write_test_profile(path)

    profile = read_odas_mat(path, include_fast=True)
    selection = select_downcast(
        profile,
        surface_exclusion_dbar=10.0,
        turnaround_exclusion_dbar=2.0,
    )

    assert profile.fs_slow_hz == 64.0
    assert profile.shear1 is not None
    assert profile.shear1.size == 4 * profile.pressure_dbar.size
    assert profile.fast_pressure_dbar is not None
    assert profile.fast_temperature_deg_c is not None
    assert profile.start_time_utc.isoformat() == "2025-07-04T13:45:53.278000+00:00"
    assert profile.pressure_dbar[selection.start_index] == 10.0
    assert selection.maximum_pressure_dbar == 100.0
    assert np.all(np.diff(profile.pressure_dbar[selection.sample_slice]) >= 0)


def test_select_downcast_skips_interrupted_test_drop(tmp_path: Path) -> None:
    path = tmp_path / "vmp001.mat"
    _write_test_profile(path)
    profile = read_odas_mat(path)
    pressure = np.concatenate(
        [
            np.linspace(0, 20, 21),
            np.linspace(20, 0, 21),
            np.linspace(0, 100, 101),
            np.linspace(100, 0, 101),
        ]
    )
    profile = profile.__class__(
        **{
            **profile.__dict__,
            "slow_time_s": np.arange(pressure.size) / profile.fs_slow_hz,
            "pressure_dbar": pressure,
            "fall_speed_m_s": np.full(pressure.size, 0.7),
            "vertical_velocity_m_s": np.r_[
                np.full(21, 0.7),
                np.full(21, -0.7),
                np.full(101, 0.7),
                np.full(101, -0.7),
            ],
            "pitch_deg": np.full(pressure.size, 1.5),
            "roll_deg": np.full(pressure.size, 90.0),
        }
    )

    selection = select_downcast(
        profile,
        surface_exclusion_dbar=10.0,
        turnaround_exclusion_dbar=2.0,
    )

    assert selection.start_index == 52
    assert profile.pressure_dbar[selection.start_index] == 10.0
    assert np.all(np.diff(profile.pressure_dbar[selection.sample_slice]) >= 0)


def test_profile_summary_preserves_missing_mat_and_partial_coverage(tmp_path: Path) -> None:
    _write_test_profile(tmp_path / "vmp001.mat")
    metadata = pd.DataFrame(
        [
            {
                "vmp_profile_id": "VMP001",
                "vmp_event_id": "VMP001",
                "section_key": "FSC_North",
                "ctd_station_id": "STA001",
                "latitude_deg_n": 61.0,
                "longitude_deg_e": -1.0,
                "ctd_time_utc": "2025-07-04T13:00:00Z",
                "vmp_log_time_utc": "2025-07-04T13:45:00Z",
                "mat_start_time_utc": "2025-07-04T13:45:53Z",
                "ctd_bottom_depth_m": 200.0,
                "vmp_target_depth_m": 100.0,
                "deployment_status": "acquired",
                "mat_file": "vmp001.mat",
                "vmp_log_notes": "",
                "inventory_note": "",
                "source_log_row": 1,
            },
            {
                "vmp_profile_id": "VMP002",
                "vmp_event_id": "VMP002",
                "section_key": "FSC_North",
                "ctd_station_id": "STA002",
                "latitude_deg_n": 61.1,
                "longitude_deg_e": -1.1,
                "ctd_time_utc": "2025-07-04T14:00:00Z",
                "vmp_log_time_utc": "2025-07-04T14:30:00Z",
                "mat_start_time_utc": np.nan,
                "ctd_bottom_depth_m": 300.0,
                "vmp_target_depth_m": 250.0,
                "deployment_status": "acquired",
                "mat_file": np.nan,
                "vmp_log_notes": "",
                "inventory_note": "converted .mat missing",
                "source_log_row": 2,
            },
        ]
    )

    table, loaded = summarize_profiles(metadata, directory=tmp_path, thresholds=_thresholds())

    first = table.set_index("vmp_profile_id").loc["VMP001"]
    second = table.set_index("vmp_profile_id").loc["VMP002"]
    assert first["qc_status"] == "pass"
    assert first["coverage_flags"] == "partial_water_column"
    assert bool(first["eligible_for_epsilon_processing"])
    assert second["qc_status"] == "missing_mat"
    assert not bool(second["eligible_for_epsilon_processing"])
    assert set(loaded) == {"VMP001"}


def test_probe_calibration_interpolates_and_clamps() -> None:
    calibration = load_dissipation_settings().sh1
    temperatures = np.array([0.0, 5.0, 9.9, 14.8, 20.0])
    sensitivity = probe_sensitivity(temperatures, calibration)

    assert sensitivity[0] == sensitivity[1] == 0.0637
    assert sensitivity[-1] == sensitivity[-2] == 0.0698
    assert np.isclose(sensitivity[2], (0.0637 + 0.0698) / 2)


def test_nasmyth_spectrum_and_viscosity_are_physical() -> None:
    viscosity = kinematic_viscosity_seawater(8.0)
    spectrum = nasmyth_spectrum(1e-7, viscosity, np.array([0.0, 1.0, 10.0, 100.0]))

    assert 1e-6 < viscosity < 2e-6
    assert spectrum[0] == 0
    assert np.all(spectrum[1:] > 0)


def test_goodman_cleaning_removes_coherent_acceleration() -> None:
    rng = np.random.default_rng(42)
    acceleration = rng.normal(size=(4096, 2))
    independent = 0.05 * rng.normal(size=(4096, 2))
    shear = independent + acceleration @ np.array([[2.0, -0.4], [0.3, 1.5]])

    _, raw, cleaned = cross_spectral_matrices(
        shear,
        acceleration,
        sampling_hz=256.0,
        fft_length=512,
        goodman=True,
    )

    assert np.all(np.isfinite(cleaned))
    assert np.sum(cleaned[:, 0]) < 0.1 * np.sum(raw[:, 0])
    assert np.sum(cleaned[:, 1]) < 0.1 * np.sum(raw[:, 1])
