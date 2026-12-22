"""Export the rounded non-VMP numbers used by the manuscript."""

from pathlib import Path

import pandas as pd

from farox25_analysis.paths import table_path
from farox25_analysis.tables import save_table


regression = regression_summary.iloc[0]
budget_by_area = df_budget.set_index("area")
total_budget = budget_by_area.loc["Total"]

statistics = {
    "ssh_regression_intercept_m": float(regression["intercept_m"]),
    "ssh_regression_slope_m_per_m": float(regression["slope_m_per_m"]),
    "ssh_regression_pearson_r": float(regression["pearson_r"]),
    "ssh_regression_r_squared": float(regression["r_squared"]),
    "ssh_regression_rmse_m": float(regression["rmse_m"]),
    "ssh_regression_native_cast_count": float(regression["sample_size"]),
    "ssh_regression_bootstrap_block_size_casts": float(
        regression["bootstrap_block_size_casts"]
    ),
    "ssh_regression_bootstrap_replicates": float(
        regression["bootstrap_replicates"]
    ),
    "ssh_regression_bootstrap_slope_standard_deviation_m_per_m": float(
        regression["slope_standard_deviation_m_per_m"]
    ),
    "ssh_regression_depth_change_per_cm_m": float(regression["slope_m_per_m"])
    / 100.0,
    "observed_total_volume_tendency_Sv": float(total_budget["dVdt_window_Sv"]),
    "observed_total_volume_tendency_uncertainty_Sv": float(
        total_budget["dVdt_window_1sigma_Sv"]
    ),
    "observed_total_volume_tendency_adt_uncertainty_Sv": float(
        total_budget["dVdt_window_adt_1sigma_Sv"]
    ),
    "observed_total_volume_tendency_calibration_uncertainty_Sv": float(
        total_budget["dVdt_window_calibration_1sigma_Sv"]
    ),
    "observed_total_budget_residual_Sv": float(total_budget["Q_residual_Sv"]),
    "observed_total_budget_residual_uncertainty_Sv": float(
        total_budget["Q_residual_sigma_Sv"]
    ),
}

synthesis_statistics = pd.DataFrame(
    [{"statistic": name, "value": value} for name, value in statistics.items()]
)
save_table(synthesis_statistics, "synthesis_manuscript_statistics")
