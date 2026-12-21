import numpy as np
import pandas as pd
import pytest

from farox25_analysis.mixed_layer import (
    density_mixed_layer_depth,
    screen_vmp_below_mixed_layer,
    windows_below_mixed_layer,
)


def test_first_density_crossing_uses_the_10m_reference():
    # A shallow surface cap must not become the 10 m reference, and a later
    # density inversion must not cause a deeper crossing to be selected.
    depth = [0, 10, 20, 30, 40, 50]
    density = [26.8, 27.0, 27.02, 27.04, 27.01, 27.10]
    np.testing.assert_allclose(density_mixed_layer_depth(depth, density), 25.0)


def test_missing_reference_or_unresolved_crossing_is_not_extrapolated():
    assert np.isnan(density_mixed_layer_depth([20, 30, 40], [27.0, 27.1, 27.2]))
    assert np.isnan(density_mixed_layer_depth([0, 10, 20], [26.99, 27.0, 27.01]))


def test_density_crossing_cannot_bridge_missing_vertical_support():
    depth = [0, 10, 20, 30, 40, 50, 60]
    density = [26.99, 27.0, 27.01, np.nan, np.nan, np.nan, 27.05]
    assert np.isnan(density_mixed_layer_depth(depth, density))


def test_window_center_below_mld_does_not_make_an_overlapping_window_valid():
    # The second window's center is below 13.1 m, but its shallow edge is not.
    result = windows_below_mixed_layer([9.9, 12.6, 15.2], [15.2, 18.0, 20.7], 13.1)
    np.testing.assert_array_equal(result, [False, False, True])
    assert not bool(windows_below_mixed_layer(15.0, 20.0, np.nan))


def test_interior_screen_keeps_measurements_and_prior_qc():
    matched = pd.DataFrame(
        {
            "ctd_station_id": ["A", "A", "A", "B"],
            "spectral_window_minimum_depth_m": [12.6, 15.2, 20.0, 20.0],
            "spectral_window_maximum_depth_m": [18.0, 20.7, 25.0, 25.0],
            "included_in_stage4_product": [True, True, False, True],
            "epsilon_qc_w_kg": [1e-6, 2e-9, np.nan, 3e-9],
        }
    )
    inventory = pd.DataFrame(
        {"ctd_station_id": ["A", "B"], "mixed_layer_depth_m": [13.1, np.nan]}
    )
    result = screen_vmp_below_mixed_layer(matched, inventory)
    assert result.included_in_stage4_product.tolist() == [False, True, False, False]
    assert result.included_before_mixed_layer_screen.tolist() == [True, True, False, True]
    pd.testing.assert_series_equal(result.epsilon_qc_w_kg, matched.epsilon_qc_w_kg)
    assert result.mixed_layer_screen_flag.iloc[-1] == "unresolved_ctd_mld"
    broken = matched.copy()
    broken.loc[0, "spectral_window_minimum_depth_m"] = np.nan
    with pytest.raises(ValueError, match="Missing full-window"):
        screen_vmp_below_mixed_layer(broken, inventory)
