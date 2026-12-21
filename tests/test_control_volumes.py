import numpy as np
import xarray as xr
from shapely.geometry import Polygon

from farox25_analysis.control_volumes import (
    mask_boundary_differences,
    model_vertices,
    polygon_between_sections,
)


def section(latitude, reverse=False):
    longitude = np.linspace(-4, -1, 10)
    if reverse:
        longitude = longitude[::-1]
    return xr.Dataset(
        coords={
            "distance": np.linspace(0, 100, 10),
            "lon": ("distance", longitude),
            "lat": ("distance", np.full(10, latitude)),
        },
        attrs={"stations": np.array([10.0, 90.0])},
    )


def test_reversed_section_uses_nearest_endpoint_pairing():
    lon, lat = polygon_between_sections(section(62), section(61, reverse=True), 50)
    polygon = Polygon(np.column_stack([lon, lat]))
    assert polygon.is_valid
    np.testing.assert_allclose(polygon.area, 2.4)
    np.testing.assert_array_equal([lon[0], lat[0]], [lon[-1], lat[-1]])


def test_boundary_flux_indicator_matches_discrete_divergence():
    mask = np.zeros((8, 9), bool)
    mask[2:6, 3:7] = True
    mask[3, 3] = False  # include a nonrectangular step
    dx, dy = mask_boundary_differences(mask)
    random = np.random.default_rng(5)
    u, v = random.normal(size=mask.shape), random.normal(size=mask.shape)
    u[:, -1], v[-1, :] = 0, 0
    divergence = u - np.roll(u, 1, axis=1) + v - np.roll(v, 1, axis=0)
    np.testing.assert_allclose(np.sum(u * dx + v * dy), -np.sum(divergence[mask]))
    assert np.isin(dx, [-1, 0, 1]).all() and np.isin(dy, [-1, 0, 1]).all()


def test_model_polygon_uses_the_explicit_non_self_crossing_order():
    config = {
        "control_volume": {
            "A": [1, 1],
            "B": [0, 1],
            "C": [1, 0],
            "D": [0, 0],
        }
    }
    points = model_vertices(config, closed=True)
    np.testing.assert_array_equal(points, [[1, 1], [0, 1], [0, 0], [1, 0], [1, 1]])
    assert Polygon(points).is_valid and Polygon(points).area == 1
