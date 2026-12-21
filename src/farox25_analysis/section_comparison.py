"""Common-grid helpers for model--observation section comparisons."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray


def _interpolate_contiguous(
    source: NDArray[np.float64],
    values: NDArray[np.float64],
    target: NDArray[np.float64],
) -> NDArray[np.float64]:
    """Interpolate finite runs without bridging internal missing-value gaps."""
    output = np.full(target.shape, np.nan)
    valid_indices = np.flatnonzero(np.isfinite(source) & np.isfinite(values))
    if valid_indices.size < 2:
        return output
    run_starts = np.r_[0, np.flatnonzero(np.diff(valid_indices) > 1) + 1]
    run_ends = np.r_[run_starts[1:], valid_indices.size]
    for start, end in zip(run_starts, run_ends, strict=True):
        run = valid_indices[start:end]
        if run.size < 2:
            continue
        inside = (target >= source[run[0]]) & (target <= source[run[-1]])
        output[inside] = np.interp(target[inside], source[run], values[run])
    return output


def interpolate_section(
    values: ArrayLike,
    source_depth_m: ArrayLike,
    source_distance_km: ArrayLike,
    target_depth_m: ArrayLike,
    target_distance_km: ArrayLike,
) -> NDArray[np.float64]:
    """Linearly interpolate a section while preserving gaps and bottom masks.

    Interpolation is applied first along distance and then along depth. Each
    one-dimensional profile requires two finite source points; extrapolation is
    never performed.
    """
    field = np.asarray(values, dtype=float)
    source_z = np.asarray(source_depth_m, dtype=float)
    source_x = np.asarray(source_distance_km, dtype=float)
    target_z = np.asarray(target_depth_m, dtype=float)
    target_x = np.asarray(target_distance_km, dtype=float)
    if field.shape != (source_z.size, source_x.size):
        raise ValueError(
            f"Expected values shape {(source_z.size, source_x.size)}, got {field.shape}."
        )

    z_order = np.argsort(source_z)
    x_order = np.argsort(source_x)
    source_z = source_z[z_order]
    source_x = source_x[x_order]
    field = field[np.ix_(z_order, x_order)]
    horizontal = np.full((source_z.size, target_x.size), np.nan)
    for level, row in enumerate(field):
        horizontal[level] = _interpolate_contiguous(source_x, row, target_x)

    output = np.full((target_z.size, target_x.size), np.nan)
    for column in range(target_x.size):
        profile = horizontal[:, column]
        output[:, column] = _interpolate_contiguous(source_z, profile, target_z)
    return output


def paired_metrics(model: ArrayLike, observation: ArrayLike) -> dict[str, float | int]:
    """Return bias, RMSE, correlation, and sample count on a joint finite mask."""
    model_values = np.asarray(model, dtype=float)
    observed_values = np.asarray(observation, dtype=float)
    if model_values.shape != observed_values.shape:
        raise ValueError("Model and observation arrays must have the same shape.")
    valid = np.isfinite(model_values) & np.isfinite(observed_values)
    sample_size = int(np.count_nonzero(valid))
    if sample_size == 0:
        return {"bias": np.nan, "rmse": np.nan, "correlation": np.nan, "sample_size": 0}
    difference = model_values[valid] - observed_values[valid]
    correlation = np.nan
    if sample_size >= 3:
        model_std = np.std(model_values[valid])
        observed_std = np.std(observed_values[valid])
        if model_std > 0 and observed_std > 0:
            correlation = float(np.corrcoef(model_values[valid], observed_values[valid])[0, 1])
    return {
        "bias": float(np.mean(difference)),
        "rmse": float(np.sqrt(np.mean(difference**2))),
        "correlation": correlation,
        "sample_size": sample_size,
    }


def interface_depth(sigma0: ArrayLike, depth_m: ArrayLike, threshold: float) -> NDArray[np.float64]:
    """Find the first downward threshold crossing in each section column."""
    density = np.asarray(sigma0, dtype=float)
    depth = np.asarray(depth_m, dtype=float)
    if density.shape[0] != depth.size:
        raise ValueError("The leading density dimension must match depth_m.")
    output = np.full(density.shape[1], np.nan)
    for column in range(density.shape[1]):
        profile = density[:, column]
        valid = np.isfinite(profile) & np.isfinite(depth)
        profile = profile[valid]
        profile_depth = depth[valid]
        crossings = np.flatnonzero(profile >= threshold)
        if not crossings.size:
            continue
        index = int(crossings[0])
        if index == 0:
            output[column] = max(0.0, profile_depth[0])
            continue
        density_pair = profile[index - 1 : index + 1]
        depth_pair = profile_depth[index - 1 : index + 1]
        if density_pair[1] == density_pair[0]:
            output[column] = depth_pair[1]
        else:
            fraction = (threshold - density_pair[0]) / (density_pair[1] - density_pair[0])
            output[column] = depth_pair[0] + fraction * (depth_pair[1] - depth_pair[0])
    return output


def distribution_summary(values: ArrayLike) -> dict[str, float | int]:
    """Summarize a finite one-dimensional model distribution."""
    finite = np.asarray(values, dtype=float)
    finite = finite[np.isfinite(finite)]
    if not finite.size:
        return {
            "mean": np.nan,
            "median": np.nan,
            "standard_deviation": np.nan,
            "p10": np.nan,
            "p90": np.nan,
            "sample_size": 0,
        }
    return {
        "mean": float(np.mean(finite)),
        "median": float(np.median(finite)),
        "standard_deviation": float(np.std(finite)),
        "p10": float(np.percentile(finite, 10)),
        "p90": float(np.percentile(finite, 90)),
        "sample_size": int(finite.size),
    }
