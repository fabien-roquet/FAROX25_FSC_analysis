from __future__ import annotations

import numpy as np

from farox25_analysis.section_comparison import (
    interface_depth,
    interpolate_section,
    paired_metrics,
)


def test_interpolate_section_uses_common_grid_without_extrapolation() -> None:
    values = np.array([[0.0, 2.0], [10.0, 12.0]])
    result = interpolate_section(
        values,
        source_depth_m=[0.0, 10.0],
        source_distance_km=[0.0, 2.0],
        target_depth_m=[-1.0, 5.0, 11.0],
        target_distance_km=[-1.0, 1.0, 3.0],
    )
    assert result[1, 1] == 6.0
    assert np.isnan(result[0]).all()
    assert np.isnan(result[2]).all()
    assert np.isnan(result[:, 0]).all()
    assert np.isnan(result[:, 2]).all()


def test_interpolate_section_does_not_bridge_internal_masked_gap() -> None:
    values = np.array([[0.0, 1.0, np.nan, 3.0, 4.0], [5.0, 6.0, np.nan, 8.0, 9.0]])
    result = interpolate_section(
        values,
        source_depth_m=[0.0, 10.0],
        source_distance_km=[0.0, 1.0, 2.0, 3.0, 4.0],
        target_depth_m=[5.0],
        target_distance_km=[0.5, 2.0, 3.5],
    )
    np.testing.assert_allclose(result[:, [0, 2]], [[3.0, 6.0]])
    assert np.isnan(result[0, 1])


def test_interface_depth_interpolates_first_threshold_crossing() -> None:
    sigma0 = np.array([[27.5, 27.9], [27.7, 28.0], [27.9, 28.1]])
    result = interface_depth(sigma0, [0.0, 100.0, 200.0], 27.8)
    np.testing.assert_allclose(result, [150.0, 0.0])


def test_paired_metrics_apply_joint_finite_mask() -> None:
    metrics = paired_metrics([2.0, 4.0, np.nan], [1.0, 3.0, 99.0])
    assert metrics["bias"] == 1.0
    assert metrics["rmse"] == 1.0
    assert metrics["sample_size"] == 2
    assert np.isnan(metrics["correlation"])
