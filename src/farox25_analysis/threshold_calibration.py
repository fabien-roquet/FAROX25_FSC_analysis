"""Hydrography-only calibration of an eNATL60 dense-water threshold."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np
import pandas as pd

from .section_comparison import interface_depth, paired_metrics


def _finite_median(values: np.ndarray) -> float:
    finite = np.asarray(values, dtype=float)
    finite = finite[np.isfinite(finite)]
    return float(np.median(finite)) if finite.size else np.nan


def _finite_mean(values: np.ndarray) -> float:
    finite = np.asarray(values, dtype=float)
    finite = finite[np.isfinite(finite)]
    return float(np.mean(finite)) if finite.size else np.nan


def _field_at_interface(
    sigma0: np.ndarray, depth_m: np.ndarray, interface_m: np.ndarray
) -> np.ndarray:
    """Interpolate density at an interface without bridging vertical gaps."""
    density = np.asarray(sigma0, dtype=float)
    depth = np.asarray(depth_m, dtype=float)
    target = np.asarray(interface_m, dtype=float)
    output = np.full(target.shape, np.nan)
    for column, target_depth in enumerate(target):
        if not np.isfinite(target_depth):
            continue
        profile = density[:, column]
        valid = np.isfinite(profile) & np.isfinite(depth)
        valid_indices = np.flatnonzero(valid)
        if valid_indices.size < 2:
            continue
        upper_position = int(np.searchsorted(depth[valid_indices], target_depth))
        if upper_position == 0 or upper_position == valid_indices.size:
            continue
        lower_index = int(valid_indices[upper_position - 1])
        upper_index = int(valid_indices[upper_position])
        if upper_index != lower_index + 1:
            continue
        lower_depth = depth[lower_index]
        upper_depth = depth[upper_index]
        fraction = (target_depth - lower_depth) / (upper_depth - lower_depth)
        output[column] = profile[lower_index] + fraction * (
            profile[upper_index] - profile[lower_index]
        )
    return output


def build_calibration_table(
    sections: Sequence[Mapping[str, Any]],
    depth_m: np.ndarray,
    candidates: np.ndarray,
    *,
    observed_threshold: float,
    selected_model_threshold: float,
    periods: Sequence[str] = ("annual", "july"),
) -> pd.DataFrame:
    """Evaluate model interfaces against the observed interface for each candidate.

    Each section mapping must contain ``section_id``, ``section``,
    ``observed_sigma0`` and one ``<period>_sigma0`` array per requested period.
    Transport and budget quantities are intentionally absent from this API.
    """
    depth = np.asarray(depth_m, dtype=float)
    candidate_values = np.asarray(candidates, dtype=float)
    records: list[dict[str, Any]] = []

    for period in periods:
        prepared = []
        for section in sections:
            observed_sigma0 = np.asarray(section["observed_sigma0"], dtype=float)
            model_sigma0 = np.asarray(section[f"{period}_sigma0"], dtype=float)
            if observed_sigma0.shape != model_sigma0.shape:
                raise ValueError("Model and observed density fields must share a common grid.")
            observed_interface = interface_depth(observed_sigma0, depth, observed_threshold)
            model_density_at_observed_interface = _field_at_interface(
                model_sigma0, depth, observed_interface
            )
            prepared.append(
                {
                    **section,
                    "observed_interface": observed_interface,
                    "model_sigma0": model_sigma0,
                    "model_density_at_observed_interface": (model_density_at_observed_interface),
                }
            )

        for candidate in candidate_values:
            candidate = float(candidate)
            model_interfaces = []
            observed_interfaces = []
            section_median_biases = []
            section_records = []
            for section in prepared:
                observed_interface = section["observed_interface"]
                model_interface = interface_depth(section["model_sigma0"], depth, candidate)
                metrics = paired_metrics(model_interface, observed_interface)
                observed_median = _finite_median(observed_interface)
                model_median = _finite_median(model_interface)
                median_bias = model_median - observed_median
                section_median_biases.append(median_bias)
                observed_coverage = float(np.mean(np.isfinite(observed_interface)))
                model_coverage = float(np.mean(np.isfinite(model_interface)))
                record = {
                    "model_period": period,
                    "scope": "section",
                    "section_id": section["section_id"],
                    "section": section["section"],
                    "observed_sigma0_threshold_kg_m3": observed_threshold,
                    "model_sigma0_threshold_kg_m3": candidate,
                    "is_selected_model_threshold": bool(
                        np.isclose(candidate, selected_model_threshold)
                    ),
                    "observed_interface_depth_median_m": observed_median,
                    "model_interface_depth_median_m": model_median,
                    "section_median_interface_bias_m": median_bias,
                    "mean_absolute_section_median_bias_m": abs(median_bias),
                    "interface_depth_bias_m": metrics["bias"],
                    "interface_depth_rmse_m": metrics["rmse"],
                    "interface_depth_correlation": metrics["correlation"],
                    "paired_column_count": metrics["sample_size"],
                    "observed_interface_column_fraction": observed_coverage,
                    "model_interface_column_fraction": model_coverage,
                    "model_minus_observed_column_fraction": (model_coverage - observed_coverage),
                    "model_sigma0_at_observed_interface_median_kg_m3": _finite_median(
                        section["model_density_at_observed_interface"]
                    ),
                }
                records.append(record)
                section_records.append(record)
                model_interfaces.append(model_interface)
                observed_interfaces.append(observed_interface)

            pooled_model = np.concatenate(model_interfaces)
            pooled_observed = np.concatenate(observed_interfaces)
            pooled_metrics = paired_metrics(pooled_model, pooled_observed)
            pooled_observed_coverage = float(np.mean(np.isfinite(pooled_observed)))
            pooled_model_coverage = float(np.mean(np.isfinite(pooled_model)))
            density_at_interface = np.concatenate(
                [section["model_density_at_observed_interface"] for section in prepared]
            )
            records.append(
                {
                    "model_period": period,
                    "scope": "pooled",
                    "section_id": "ALL",
                    "section": "All exact FAROX25 sections",
                    "observed_sigma0_threshold_kg_m3": observed_threshold,
                    "model_sigma0_threshold_kg_m3": candidate,
                    "is_selected_model_threshold": bool(
                        np.isclose(candidate, selected_model_threshold)
                    ),
                    "observed_interface_depth_median_m": _finite_median(pooled_observed),
                    "model_interface_depth_median_m": _finite_median(pooled_model),
                    "section_median_interface_bias_m": np.nan,
                    "mean_absolute_section_median_bias_m": _finite_mean(
                        np.abs(section_median_biases)
                    ),
                    "interface_depth_bias_m": pooled_metrics["bias"],
                    "interface_depth_rmse_m": pooled_metrics["rmse"],
                    "interface_depth_correlation": pooled_metrics["correlation"],
                    "paired_column_count": pooled_metrics["sample_size"],
                    "observed_interface_column_fraction": pooled_observed_coverage,
                    "model_interface_column_fraction": pooled_model_coverage,
                    "model_minus_observed_column_fraction": (
                        pooled_model_coverage - pooled_observed_coverage
                    ),
                    "model_sigma0_at_observed_interface_median_kg_m3": _finite_median(
                        density_at_interface
                    ),
                }
            )

    table = pd.DataFrame.from_records(records)
    table["is_period_minimum_pooled_rmse"] = False
    pooled = table[table["scope"] == "pooled"]
    for period in periods:
        period_rows = pooled[pooled["model_period"] == period]
        if period_rows["interface_depth_rmse_m"].notna().any():
            optimum_index = period_rows["interface_depth_rmse_m"].idxmin()
            optimum = float(table.loc[optimum_index, "model_sigma0_threshold_kg_m3"])
            table.loc[
                (table["model_period"] == period)
                & np.isclose(table["model_sigma0_threshold_kg_m3"], optimum),
                "is_period_minimum_pooled_rmse",
            ] = True
    return table


def calibration_recommendation(
    calibration: pd.DataFrame,
    *,
    selection_period: str,
    selected_model_threshold: float,
    selection_metric: str,
    selection_rule: str,
) -> pd.DataFrame:
    """Summarize the hydrographic optimum and the configured operational value."""
    if selection_metric != "pooled_interface_depth_rmse_m":
        raise ValueError(f"Unsupported calibration selection metric: {selection_metric}")
    rows = calibration[
        (calibration["scope"] == "pooled") & (calibration["model_period"] == selection_period)
    ]
    if rows.empty or not rows["interface_depth_rmse_m"].notna().any():
        raise ValueError("No finite pooled calibration result is available.")
    optimum = rows.loc[rows["interface_depth_rmse_m"].idxmin()]
    return pd.DataFrame(
        [
            {
                "selection_period": selection_period,
                "selection_metric": selection_metric,
                "hydrographic_optimum_sigma0_kg_m3": optimum["model_sigma0_threshold_kg_m3"],
                "hydrographic_optimum_interface_rmse_m": optimum["interface_depth_rmse_m"],
                "selected_model_sigma0_kg_m3": selected_model_threshold,
                "selection_rule": selection_rule,
                "uses_transport_or_budget_for_calibration": False,
            }
        ]
    )
