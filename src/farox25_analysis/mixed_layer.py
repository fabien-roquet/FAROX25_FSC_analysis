"""Density-based mixed-layer depths and complete-window interior-mixing screen."""

from __future__ import annotations

import numpy as np
import pandas as pd
from numpy.typing import ArrayLike

from .config import load_config

MIXING_DEPTH_SCOPE = "complete_spectral_windows_below_density_MLD"


def density_mixed_layer_depth(
    depth_m: ArrayLike,
    sigma0_kg_m3: ArrayLike,
    *,
    reference_depth_m: float = 10.0,
    density_increment_kg_m3: float = 0.03,
    maximum_bracket_m: float = 25.0,
) -> float:
    """First positive density-threshold crossing below a bounded reference.

    The default is the 0.03 kg/m3 increase from 10 m used by de Boyer
    Montegut et al. (2004), DOI 10.1029/2004JC002378. Both the reference and
    crossing use linear interpolation, without extrapolation or interpolation
    across a vertical gap wider than ``maximum_bracket_m``. Unresolved MLDs
    return NaN rather than assigning the deepest available level.
    """
    depth = np.asarray(depth_m, dtype=float).reshape(-1)
    sigma = np.asarray(sigma0_kg_m3, dtype=float).reshape(-1)
    if depth.shape != sigma.shape:
        raise ValueError("Density and depth must have the same shape")
    if density_increment_kg_m3 <= 0 or maximum_bracket_m <= 0:
        raise ValueError("Density increment and maximum bracket must be positive")
    finite = np.isfinite(depth) & np.isfinite(sigma)
    depth, sigma = depth[finite], sigma[finite]
    order = np.argsort(depth)
    depth, sigma = depth[order], sigma[order]
    if depth.size < 2 or np.any(np.diff(depth) <= 0):
        return float("nan")
    if reference_depth_m < depth[0] or reference_depth_m > depth[-1]:
        return float("nan")
    upper = int(np.searchsorted(depth, reference_depth_m))
    if depth[upper] == reference_depth_m:
        reference = sigma[upper]
    else:
        if upper == 0 or depth[upper] - depth[upper - 1] > maximum_bracket_m:
            return float("nan")
        reference = np.interp(
            reference_depth_m, depth[upper - 1 : upper + 1], sigma[upper - 1 : upper + 1]
        )
    target = reference + density_increment_kg_m3
    for index in range(max(upper, 1), depth.size):
        if depth[index] < reference_depth_m or sigma[index] < target:
            continue
        lower_depth = max(depth[index - 1], reference_depth_m)
        lower_sigma = reference if depth[index - 1] < reference_depth_m else sigma[index - 1]
        if depth[index] - lower_depth > maximum_bracket_m:
            return float("nan")
        fraction = (target - lower_sigma) / (sigma[index] - lower_sigma)
        return float(lower_depth + fraction * (depth[index] - lower_depth))
    return float("nan")


def windows_below_mixed_layer(
    minimum_depth_m: ArrayLike, maximum_depth_m: ArrayLike, mixed_layer_depth_m: ArrayLike
) -> np.ndarray:
    """Require the complete spectral window to be below a resolved MLD."""
    lower = np.asarray(minimum_depth_m, dtype=float)
    upper = np.asarray(maximum_depth_m, dtype=float)
    mld = np.asarray(mixed_layer_depth_m, dtype=float)
    return (
        np.isfinite(lower)
        & np.isfinite(upper)
        & np.isfinite(mld)
        & (lower > mld)
        & (upper >= lower)
    )


def mixed_layer_inventory(profiles: dict) -> pd.DataFrame:
    """Diagnose each paired CTD's MLD without using dissipation values."""
    settings = load_config("vmp")["mixed_layer"]
    records = []
    for station_id, profile in profiles.items():
        records.append(
            {
                "ctd_station_id": station_id,
                "section_key": profile.section_key,
                "mixed_layer_depth_m": density_mixed_layer_depth(
                    profile.depth_m, profile.sigma0_kg_m3, **settings
                ),
                **settings,
                "method_doi": "10.1029/2004JC002378",
            }
        )
    return pd.DataFrame.from_records(records)


def screen_vmp_below_mixed_layer(matched: pd.DataFrame, inventory: pd.DataFrame) -> pd.DataFrame:
    """Preserve all estimates/QC, restricting the analysis inclusion flag only.

    Native full-window depth bounds are compact spectral processing inputs. Missing bounds
    on a previously supported estimate indicate an incomplete data bundle and
    must fail the build, rather than silently dropping a station. Unresolved
    CTD MLDs are explicitly excluded; epsilon magnitude never enters this mask.
    """
    columns = ["spectral_window_minimum_depth_m", "spectral_window_maximum_depth_m"]
    if not set(columns).issubset(matched.columns):
        raise ValueError(
            "VMP inputs lack full spectral-window depth bounds; rebuild spectral processing."
        )
    if inventory.ctd_station_id.duplicated().any():
        raise ValueError("Mixed-layer inventory must contain unique CTD station IDs")
    result = matched.copy()
    before = result.included_in_stage4_product.astype(bool)
    if not np.isfinite(result.loc[before, columns]).all().all():
        raise ValueError("Missing full-window depth bounds on QC-supported VMP estimates")
    if (result.loc[before, columns[1]] < result.loc[before, columns[0]]).any():
        raise ValueError("Reversed spectral-window depth bounds")
    result["mixed_layer_depth_m"] = result.ctd_station_id.map(
        inventory.set_index("ctd_station_id").mixed_layer_depth_m
    )
    result["included_before_mixed_layer_screen"] = before
    result["complete_window_below_mixed_layer"] = windows_below_mixed_layer(
        result[columns[0]], result[columns[1]], result.mixed_layer_depth_m
    )
    result["included_in_stage4_product"] = before & result.complete_window_below_mixed_layer
    result["mixing_depth_scope"] = MIXING_DEPTH_SCOPE
    result["mixed_layer_screen_flag"] = np.select(
        [
            result.mixed_layer_depth_m.isna(),
            ~np.isfinite(result[columns]).all(axis=1),
            ~result.complete_window_below_mixed_layer,
        ],
        ["unresolved_ctd_mld", "window_support_unavailable", "window_not_wholly_below_mld"],
        default="complete_window_below_mld",
    )
    return result
