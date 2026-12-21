"""Uncertainty helpers for the observed SSH--interface storage proxy."""

from __future__ import annotations

from collections.abc import Mapping

import numpy as np


def fit_linear_relation(predictor: np.ndarray, response: np.ndarray) -> tuple[float, float]:
    """Return intercept and slope for ``response = intercept + slope * predictor``."""
    x = np.asarray(predictor, dtype=float)
    y = np.asarray(response, dtype=float)
    valid = np.isfinite(x) & np.isfinite(y)
    if np.count_nonzero(valid) < 3 or np.nanstd(x[valid]) == 0:
        raise ValueError("At least three finite predictor/response pairs are required.")
    slope, intercept = np.polyfit(x[valid], y[valid], 1)
    return float(intercept), float(slope)


def fixed_section_block_bootstrap(
    section_samples: Mapping[str, tuple[np.ndarray, np.ndarray]],
    *,
    replicates: int,
    block_size: int,
    random_seed: int,
) -> np.ndarray:
    """Bootstrap a linear relation using moving cast blocks within fixed sections.

    Every replicate retains all named sections. Within each section, contiguous
    non-circular blocks of native casts are sampled with replacement until the
    original section sample size is recovered. The returned columns are
    ``intercept`` and ``slope``.
    """
    if replicates < 2:
        raise ValueError("replicates must be at least two")
    if block_size < 1:
        raise ValueError("block_size must be positive")

    prepared: list[tuple[np.ndarray, np.ndarray]] = []
    for predictor, response in section_samples.values():
        x = np.asarray(predictor, dtype=float)
        y = np.asarray(response, dtype=float)
        valid = np.isfinite(x) & np.isfinite(y)
        x = x[valid]
        y = y[valid]
        if len(x) < block_size:
            raise ValueError("Every section must contain at least one complete block.")
        prepared.append((x, y))
    if not prepared:
        raise ValueError("At least one section is required.")

    rng = np.random.default_rng(random_seed)
    coefficients = np.empty((replicates, 2), dtype=float)
    for replicate in range(replicates):
        sampled_x = []
        sampled_y = []
        for x, y in prepared:
            n = len(x)
            block_count = int(np.ceil(n / block_size))
            starts = rng.integers(0, n - block_size + 1, size=block_count)
            indices = np.concatenate([np.arange(start, start + block_size) for start in starts])[:n]
            sampled_x.append(x[indices])
            sampled_y.append(y[indices])
        coefficients[replicate] = fit_linear_relation(
            np.concatenate(sampled_x), np.concatenate(sampled_y)
        )
    return coefficients


def integrated_volume_draws(
    eta: np.ndarray,
    water_depth: np.ndarray,
    cell_area: np.ndarray,
    coefficients: np.ndarray,
    *,
    batch_size: int = 500,
) -> np.ndarray:
    """Integrate dense-layer volume for an ensemble of linear proxy fits.

    ``coefficients`` must contain ``intercept`` and ``slope`` columns for
    ``interface_depth = intercept + slope * eta``.  A draw contributes only
    where its inferred interface lies within the local water column, matching
    the nominal proxy calculation.
    """
    eta = np.asarray(eta, dtype=float)
    water_depth = np.asarray(water_depth, dtype=float)
    cell_area = np.asarray(cell_area, dtype=float)
    coefficients = np.asarray(coefficients, dtype=float)
    if eta.shape != water_depth.shape or eta.shape != cell_area.shape:
        raise ValueError("eta, water_depth, and cell_area must have matching shapes")
    if coefficients.ndim != 2 or coefficients.shape[1] != 2:
        raise ValueError("coefficients must have shape (draw, 2)")
    if batch_size < 1:
        raise ValueError("batch_size must be positive")

    result = np.empty(coefficients.shape[0], dtype=float)
    for start in range(0, len(coefficients), batch_size):
        stop = min(start + batch_size, len(coefficients))
        intercept = coefficients[start:stop, 0, None]
        slope = coefficients[start:stop, 1, None]
        interface = intercept + slope * eta[None, :]
        valid = (interface >= 0.0) & (interface <= water_depth[None, :])
        thickness = np.where(valid, water_depth[None, :] - interface, 0.0)
        result[start:stop] = np.sum(thickness * cell_area[None, :], axis=1)
    return result


def linear_trend_weights(time: np.ndarray) -> np.ndarray:
    """Return OLS weights mapping values at *time* to a slope per second."""
    time_ns = np.asarray(time, dtype="datetime64[ns]").astype(np.int64)
    seconds = (time_ns - time_ns[0]) * 1e-9
    centered = seconds - np.mean(seconds)
    denominator = np.sum(centered**2)
    if len(seconds) < 2 or denominator <= 0:
        raise ValueError("At least two distinct times are required for a trend.")
    return centered / denominator


def covariance_aware_window_tendency(
    time: np.ndarray,
    volume: np.ndarray,
    covariance: np.ndarray,
) -> tuple[float, float, np.ndarray]:
    """Return linear window tendency and its full-covariance standard error."""
    values = np.asarray(volume, dtype=float)
    covariance = np.asarray(covariance, dtype=float)
    if covariance.shape != (len(values), len(values)):
        raise ValueError("covariance shape must match the volume time dimension")
    weights = linear_trend_weights(time)
    tendency = float(weights @ values)
    variance = float(weights @ covariance @ weights)
    return tendency, float(np.sqrt(max(variance, 0.0))), weights
