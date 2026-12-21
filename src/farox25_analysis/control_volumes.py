"""Shared footprints for observation, model and DUACS control volumes.

The observed three-reach union and model/historical-DUACS quadrilateral are
separate domains. These helpers retain the existing sampling, endpoint pairing,
area quadrature and native C-grid mask operators; they do not change caches.
"""

from __future__ import annotations

import numpy as np
from matplotlib.path import Path as PolygonPath

from .config import load_config
from .sections import SECTION_IDS, reach_label

OBSERVED_DOMAIN = "observed_station_reach_union"
MODEL_DOMAIN = "model_historical_duacs_quadrilateral"
MODEL_EDGE_NAMES = ("AB", "CD", "AC", "BD")


def station_span_coordinates(dataset, npts=400):
    """Sample the original section polyline between its first and last casts."""
    if "lon" not in dataset.coords or "lat" not in dataset.coords:
        raise ValueError("Section geometry requires longitude and latitude coordinates")
    x = np.asarray(dataset["distance"].values, float)
    longitude = np.asarray(dataset["lon"].values, float)
    latitude = np.asarray(dataset["lat"].values, float)
    stations = dataset.attrs.get("stations")
    if stations is not None and np.size(stations):
        stations = np.asarray(stations, float)
        stations = stations[np.isfinite(stations)]
    if stations is not None and np.size(stations):
        minimum, maximum = np.nanmin(stations), np.nanmax(stations)
    else:
        minimum, maximum = np.nanmin(x), np.nanmax(x)
    distance = np.linspace(minimum, maximum, npts)
    lon = np.interp(distance, x, longitude)
    lat = np.interp(distance, x, latitude)
    finite = np.isfinite(lon) & np.isfinite(lat)
    return lon[finite], lat[finite]


def local_xy_km(longitude, latitude, lon0=None, lat0=None):
    """Original local projection used for the reported footprint areas."""
    longitude, latitude = np.asarray(longitude, float), np.asarray(latitude, float)
    if lon0 is None:
        lon0 = float(np.nanmean(longitude))
    if lat0 is None:
        lat0 = float(np.nanmean(latitude))
    x = (longitude - lon0) * (111.32 * np.cos(np.radians(lat0)))
    y = (latitude - lat0) * 110.54
    return x, y


def polygon_area_km2(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    if x.size < 3:
        return 0.0
    return 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def polygon_between_sections(upstream, downstream, npts=400):
    """Original nearest-endpoint pairing, with both measured transect curves."""
    lon_up, lat_up = station_span_coordinates(upstream, npts)
    lon_down, lat_down = station_span_coordinates(downstream, npts)
    a, b = np.array([lon_up[0], lat_up[0]]), np.array([lon_up[-1], lat_up[-1]])
    c, d = np.array([lon_down[0], lat_down[0]]), np.array([lon_down[-1], lat_down[-1]])

    def distance(first, second):
        latitude = np.radians(0.5 * (first[1] + second[1]))
        dx = (second[0] - first[0]) * 111.32 * np.cos(latitude)
        dy = (second[1] - first[1]) * 110.54
        return np.hypot(dx, dy)

    if distance(a, d) + distance(b, c) < distance(a, c) + distance(b, d):
        lon_down, lat_down = lon_down[::-1], lat_down[::-1]
    longitude = np.concatenate([lon_down, lon_up[::-1], [lon_down[0]]])
    latitude = np.concatenate([lat_down, lat_up[::-1], [lat_down[0]]])
    return longitude, latitude


def observed_reaches(datasets, sections=SECTION_IDS, npts=500):
    """The three named observed footprints, with preserved geometric areas."""
    result = []
    for index, (up, down) in enumerate(zip(sections[:-1], sections[1:], strict=True), 1):
        lon, lat = polygon_between_sections(datasets[up], datasets[down], npts)
        x, y = local_xy_km(lon, lat)
        result.append(
            {
                "domain_id": OBSERVED_DOMAIN,
                "reach_id": f"R{index}",
                "upstream_section_id": up,
                "downstream_section_id": down,
                "name": f"{up} → {down}",
                "display_name": reach_label(up, down),
                "lon": lon,
                "lat": lat,
                "A_m2": polygon_area_km2(x, y) * 1e6,
            }
        )
    return result


def lateral_segments(datasets, sections=SECTION_IDS):
    """West/east endpoint connectors; these are geographical cuts, not walls."""
    tracks = {}
    for section in sections:
        lon, lat = station_span_coordinates(datasets[section], 500)
        track = np.column_stack([lon, lat])
        if track[0, 0] > track[-1, 0]:
            track = track[::-1]
        tracks[section] = track
    result = []
    for index, (up, down) in enumerate(zip(sections[:-1], sections[1:], strict=True), 1):
        for side, endpoint in (("west", 0), ("east", -1)):
            result.append(
                {
                    "reach_id": f"R{index}",
                    "side": side,
                    "upstream_section_id": up,
                    "downstream_section_id": down,
                    "coordinates": np.vstack([tracks[up][endpoint], tracks[down][endpoint]]),
                }
            )
    return result


def model_vertices(config=None, *, closed=False):
    """Configured A–B–D–C quadrilateral, shared by model and historical ADT."""
    config = load_config("enatl") if config is None else config
    points = config["control_volume"]
    result = np.asarray([points[key] for key in "ABDC"], float)
    return np.vstack([result, result[0]]) if closed else result


def polygon_mask(lon2d, lat2d, poly_lon, poly_lat):
    """Preserved native-cell-center point-in-polygon operator."""
    ring = np.column_stack([np.asarray(poly_lon, float), np.asarray(poly_lat, float)])
    return (
        PolygonPath(ring)
        .contains_points(np.column_stack([lon2d.ravel(), lat2d.ravel()]))
        .reshape(lon2d.shape)
    )


def center_latitude_cell_areas(lon2d, lat2d, R=6371000.0):
    """Original cruise-volume area quadrature; retain its numerical behavior."""
    longitude, latitude = np.deg2rad(lon2d.astype(float)), np.deg2rad(lat2d.astype(float))
    dlon = np.abs(np.gradient(longitude, axis=1))
    dlat = np.abs(np.gradient(latitude, axis=0))
    return R**2 * np.cos(latitude) * dlon * dlat


def bounded_spherical_cell_areas(longitude, latitude):
    """Original historical-DUACS cell-bound area quadrature."""
    longitude_edges = np.empty(longitude.size + 1)
    longitude_edges[1:-1] = 0.5 * (longitude[:-1] + longitude[1:])
    longitude_edges[0] = longitude[0] - 0.5 * (longitude[1] - longitude[0])
    longitude_edges[-1] = longitude[-1] + 0.5 * (longitude[-1] - longitude[-2])
    latitude_edges = np.empty(latitude.size + 1)
    latitude_edges[1:-1] = 0.5 * (latitude[:-1] + latitude[1:])
    latitude_edges[0] = latitude[0] - 0.5 * (latitude[1] - latitude[0])
    latitude_edges[-1] = latitude[-1] + 0.5 * (latitude[-1] - latitude[-2])
    longitude_width = np.deg2rad(np.diff(longitude_edges))[None, :]
    latitude_factor = np.diff(np.sin(np.deg2rad(latitude_edges)))[:, None]
    return 6_371_000.0**2 * longitude_width * latitude_factor


def mask_boundary_differences(mask):
    """C-grid face indicators: positive sign points into selected T cells."""
    dx, dy = np.zeros_like(mask, dtype=np.float32), np.zeros_like(mask, dtype=np.float32)
    dx[:, :-1] = mask[:, 1:].astype(np.float32) - mask[:, :-1].astype(np.float32)
    dy[:-1, :] = mask[1:, :].astype(np.float32) - mask[:-1, :].astype(np.float32)
    return dx, dy


def point_segment_dist_sq(px, py, x1, y1, x2, y2, lat_ref):
    """Preserved nearest-segment metric for assigning budget edge labels."""
    scale = np.cos(np.radians(lat_ref))
    px, py = px * scale, py
    x1, y1, x2, y2 = x1 * scale, y1, x2 * scale, y2
    dx, dy = x2 - x1, y2 - y1
    length = dx * dx + dy * dy
    t = np.clip(((px - x1) * dx + (py - y1) * dy) / length, 0.0, 1.0)
    return (px - (x1 + t * dx)) ** 2 + (py - (y1 + t * dy)) ** 2


def model_edge_assignment(longitude, latitude, config=None):
    """Assign T-cell indices to AB/CD/AC/BD exactly as in the cached budget."""
    config = load_config("enatl") if config is None else config
    points = config["control_volume"]
    latitude_reference = float(np.mean(model_vertices(config)[:, 1]))
    distances = np.stack(
        [
            point_segment_dist_sq(
                longitude, latitude, *points[name[0]], *points[name[1]], latitude_reference
            )
            for name in MODEL_EDGE_NAMES
        ],
        axis=-1,
    )
    return np.argmin(distances, axis=-1)
