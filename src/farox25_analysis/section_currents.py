"""Section-normal velocity sampling and geographic arrow calibration."""

import numpy as np


def left_normals(longitude, latitude):
    latitude_radians = np.deg2rad(latitude)
    east = np.gradient(np.deg2rad(longitude)) * np.cos(latitude_radians)
    north = np.gradient(np.deg2rad(latitude))
    magnitude = np.hypot(east, north)
    return -north / magnitude, east / magnitude


def upper_layer_velocity_at_casts(dataset, stations, maximum_depth_m=100.0):
    """Original valid-level mean, interpolated at native casts; cm/s to m/s."""
    depth = np.asarray(dataset["depth"].values, float)
    distance = np.asarray(dataset["distance"].values, float)
    upper = (depth >= 0) & (depth <= maximum_depth_m)
    velocity = np.asarray(dataset["absgvel"].values[upper], float)
    cast_profiles = []
    for row in velocity:
        finite = np.isfinite(distance) & np.isfinite(row)
        if np.count_nonzero(finite) < 2:
            cast_profiles.append(np.full(stations.shape, np.nan))
            continue
        cast_profiles.append(
            np.interp(stations, distance[finite], row[finite], left=np.nan, right=np.nan)
        )
    cast_profiles = np.vstack(cast_profiles)
    return np.nanmean(cast_profiles, axis=0) / 100.0


def eastward_key_component(speed_m_s, reference_latitude=61.2):
    """Apply the arrows' longitude correction to an eastward reference key."""
    return speed_m_s / np.cos(np.deg2rad(reference_latitude))
