"""Reusable gridded-section transport helpers."""

from __future__ import annotations

import numpy as np


def velocity_m_s(data_array):
    """Return a velocity data array as a NumPy array in m s-1."""
    velocity = np.asarray(data_array.values, float)
    units = str(data_array.attrs.get("units", "")).lower()
    if "cm" in units:
        return velocity / 100.0
    if "mm" in units:
        return velocity / 1000.0
    if "m/s" in units or "m s" in units:
        return velocity
    percentile = np.nanpercentile(np.abs(velocity), 99) if np.isfinite(velocity).any() else 0.0
    return velocity / 100.0 if percentile > 3.0 else velocity


def bottom_along_distance(dataset, distance_km):
    """Interpolate the handed-over bottom profile to section distances."""
    regdist = dataset.attrs.get("regdist")
    regbat = dataset.attrs.get("regbat")
    if regdist is None or regbat is None or np.size(regdist) == 0 or np.size(regbat) == 0:
        return np.full_like(distance_km, np.nan)
    return np.interp(distance_km, np.asarray(regdist, float), np.asarray(regbat, float))


def section_distance_limits(dataset, *, use_bathymetry_overlap=True):
    """Return the valid cross-section distance limits in kilometres."""
    distance = dataset["distance"].values
    finite_columns = np.any(np.isfinite(dataset["sigma"].values), axis=0)
    if finite_columns.any():
        minimum, maximum = distance[finite_columns].min(), distance[finite_columns].max()
    else:
        minimum, maximum = distance.min(), distance.max()
    if use_bathymetry_overlap:
        regdist = dataset.attrs.get("regdist")
        regbat = dataset.attrs.get("regbat")
        if regdist is not None and regbat is not None and np.size(regdist) and np.size(regbat):
            minimum = max(minimum, np.nanmin(regdist))
            maximum = min(maximum, np.nanmax(regdist))
    return float(minimum), float(maximum)


def section_cell_areas(distance_km, depth_m):
    """Return rectangular section-cell areas in square metres."""
    dx_m = np.gradient(distance_km) * 1000.0
    dz_m = np.abs(np.gradient(depth_m))
    return dz_m[:, None] * dx_m[None, :]
