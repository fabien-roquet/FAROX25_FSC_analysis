from __future__ import annotations

import numpy as np

from farox25_analysis.ssh_uncertainty import (
    covariance_aware_window_tendency,
    fixed_section_block_bootstrap,
    integrated_volume_draws,
)


def test_linear_trend_weights_recover_a_daily_slope() -> None:
    time = np.arange("2025-07-01", "2025-07-06", dtype="datetime64[D]")
    seconds = np.arange(len(time)) * 86400.0
    volume = 3.0e12 + 2.5e5 * seconds
    covariance = np.diag(np.full(len(time), 4.0e18))

    tendency, uncertainty, weights = covariance_aware_window_tendency(time, volume, covariance)

    assert np.isclose(tendency, 2.5e5)
    assert np.isclose(weights.sum(), 0.0)
    assert uncertainty > 0


def test_common_offset_uncertainty_cancels_from_window_tendency() -> None:
    time = np.arange("2025-07-01", "2025-07-06", dtype="datetime64[D]")
    volume = np.arange(len(time), dtype=float)
    common_sigma = 7.0
    covariance = np.full((len(time), len(time)), common_sigma**2)

    _, uncertainty, _ = covariance_aware_window_tendency(time, volume, covariance)

    assert uncertainty < 1e-12


def test_fixed_section_block_bootstrap_is_deterministic_and_finite() -> None:
    sections = {
        "north": (np.linspace(-0.2, 0.0, 8), np.linspace(300.0, 500.0, 8)),
        "south": (np.linspace(0.0, 0.2, 7), np.linspace(500.0, 700.0, 7)),
    }
    first = fixed_section_block_bootstrap(sections, replicates=40, block_size=3, random_seed=25)
    second = fixed_section_block_bootstrap(sections, replicates=40, block_size=3, random_seed=25)

    assert first.shape == (40, 2)
    assert np.isfinite(first).all()
    assert np.array_equal(first, second)
    assert np.all(first[:, 1] > 0)


def test_integrated_volume_draws_respects_water_column() -> None:
    eta = np.array([0.0, 0.1])
    water_depth = np.array([100.0, 200.0])
    cell_area = np.array([2.0, 3.0])
    coefficients = np.array(
        [
            [50.0, 100.0],  # interfaces 50 and 60 m
            [150.0, 1000.0],  # both interfaces outside their water columns
        ]
    )

    volume = integrated_volume_draws(eta, water_depth, cell_area, coefficients, batch_size=1)

    assert np.allclose(volume, [50.0 * 2.0 + 140.0 * 3.0, 0.0])
