from __future__ import annotations

import numpy as np

from farox25_analysis.threshold_calibration import (
    build_calibration_table,
    calibration_recommendation,
)


def test_hydrographic_calibration_recovers_known_density_offset() -> None:
    depth = np.asarray([0.0, 100.0, 200.0])
    observed = np.asarray(
        [
            [27.5, 27.5],
            [27.7, 27.7],
            [27.9, 27.9],
        ]
    )
    model = observed - 0.1
    table = build_calibration_table(
        [
            {
                "section_id": "synthetic",
                "section": "Synthetic section",
                "observed_sigma0": observed,
                "annual_sigma0": model,
                "july_sigma0": model,
            }
        ],
        depth,
        np.asarray([27.65, 27.70, 27.75, 27.80]),
        observed_threshold=27.8,
        selected_model_threshold=27.7,
    )
    annual_pooled = table[(table["model_period"] == "annual") & (table["scope"] == "pooled")]
    optimum = annual_pooled.loc[annual_pooled["interface_depth_rmse_m"].idxmin()]
    assert optimum["model_sigma0_threshold_kg_m3"] == 27.7
    assert optimum["interface_depth_rmse_m"] == 0.0
    assert bool(optimum["is_period_minimum_pooled_rmse"])
    assert bool(optimum["is_selected_model_threshold"])
    assert optimum["model_sigma0_at_observed_interface_median_kg_m3"] == 27.7

    recommendation = calibration_recommendation(
        table,
        selection_period="annual",
        selected_model_threshold=27.7,
        selection_metric="pooled_interface_depth_rmse_m",
        selection_rule="synthetic test",
    ).iloc[0]
    assert recommendation["hydrographic_optimum_sigma0_kg_m3"] == 27.7
    assert not bool(recommendation["uses_transport_or_budget_for_calibration"])
