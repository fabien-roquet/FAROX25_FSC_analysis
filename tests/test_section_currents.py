import numpy as np
import pytest
import xarray as xr

from farox25_analysis.section_currents import (
    eastward_key_component,
    left_normals,
    upper_layer_velocity_at_casts,
)


def test_west_to_east_section_positive_velocity_points_north():
    east, north = left_normals(np.array([-5.0, -4.0, -3.0]), np.full(3, 61.2))
    np.testing.assert_allclose(east, 0)
    np.testing.assert_allclose(north, 1)
    np.testing.assert_allclose(np.hypot(east, north), 1)


def test_upper_layer_mean_uses_supported_levels_and_converts_units():
    ds = xr.Dataset(
        {
            "absgvel": (
                ("depth", "distance"),
                [[10.0, 30.0, 50.0], [30.0, np.nan, 70.0], [1000.0, 1000.0, 1000.0]],
            )
        },
        coords={"depth": [0.0, 100.0, 110.0], "distance": [0.0, 10.0, 20.0]},
    )
    with pytest.warns(RuntimeWarning, match="Mean of empty slice"):
        actual = upper_layer_velocity_at_casts(ds, np.array([-1.0, 5.0, 10.0, 21.0]))
    # Missing interior values are interpolated within finite track support,
    # preserving the original operator; stations outside support stay missing.
    np.testing.assert_allclose(actual[1:3], [0.3, 0.4])
    assert np.isnan(actual[[0, 3]]).all()


def test_velocity_reference_key_matches_displayed_eastward_vector():
    latitude = 61.2
    component = eastward_key_component(0.2, latitude)
    # On the fixed equirectangular aspect, east/north display lengths agree.
    np.testing.assert_allclose(component * np.cos(np.deg2rad(latitude)), 0.2)
    assert component > 0.4  # the old uncorrected 0.2 key was too short
