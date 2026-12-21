"""Validated density-threshold configuration for eNATL60 diagnostics."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np
from numpy.typing import NDArray


def model_thresholds(config: Mapping[str, Any]) -> NDArray[np.float64]:
    """Return the single calibrated threshold evaluated by heavy processors."""
    analysis = config["analysis"]
    threshold = float(analysis["model_equivalent_sigma0_threshold_kg_m3"])
    if not np.isfinite(threshold):
        raise ValueError("The eNATL60 density threshold must be finite.")
    return np.asarray([threshold], dtype=float)


def model_equivalent_threshold(config: Mapping[str, Any]) -> float:
    """Return the hydrographically calibrated eNATL60 density threshold."""
    model_thresholds(config)
    return float(config["analysis"]["model_equivalent_sigma0_threshold_kg_m3"])


def calibration_candidates(config: Mapping[str, Any]) -> NDArray[np.float64]:
    """Return the inclusive hydrographic calibration scan coordinate."""
    calibration = config["density_threshold_calibration"]
    minimum = float(calibration["candidate_min_kg_m3"])
    maximum = float(calibration["candidate_max_kg_m3"])
    step = float(calibration["candidate_step_kg_m3"])
    if not np.isfinite([minimum, maximum, step]).all() or step <= 0 or maximum < minimum:
        raise ValueError("Invalid density-threshold calibration range.")
    count = int(np.floor((maximum - minimum) / step + 0.5))
    candidates = minimum + step * np.arange(count + 1, dtype=float)
    if candidates[-1] < maximum - 1e-9:
        candidates = np.append(candidates, maximum)
    return np.round(candidates, 10)
