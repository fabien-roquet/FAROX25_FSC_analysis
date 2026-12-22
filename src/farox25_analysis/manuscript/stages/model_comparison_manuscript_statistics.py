"""Export Model comparison comparison statistics and manuscript LaTeX macros."""

from pathlib import Path

import numpy as np
import pandas as pd

from farox25_analysis.config import load_config
from farox25_analysis.paths import table_path
from farox25_analysis.tables import save_table


annual_fields = model_comparison_field_metrics[model_comparison_field_metrics["model_period"] == "annual"]
annual_interface = model_comparison_interface_comparison[
    model_comparison_interface_comparison["model_period"] == "annual"
]
july_interface = model_comparison_interface_comparison[model_comparison_interface_comparison["model_period"] == "july"]
annual_transport = model_comparison_transport_comparison[
    (model_comparison_transport_comparison["model_period"] == "annual")
    & (model_comparison_transport_comparison["layer"] == "dense")
    & (model_comparison_transport_comparison["component"] == "net_transport_sv")
]
july_transport = model_comparison_transport_comparison[
    (model_comparison_transport_comparison["model_period"] == "july")
    & (model_comparison_transport_comparison["layer"] == "dense")
    & (model_comparison_transport_comparison["component"] == "net_transport_sv")
]
threshold_observed = model_comparison_threshold_assessment[
    model_comparison_threshold_assessment["source"] == "FAROX25 July 2025"
]
threshold_model = model_comparison_threshold_assessment[
    model_comparison_threshold_assessment["source"] == "eNATL60 annual"
]
model_comparison_observed_threshold = float(
    load_config("observations")["analysis"]["sigma0_threshold_kg_m3"]
)
model_comparison_model_threshold = float(
    enatl_exact_sections["model_equivalent_sigma0_threshold_kg_m3"]
)


def _field(variable, column):
    return annual_fields.loc[annual_fields["variable"] == variable, column]


def _inside_count(table):
    inside = (table["observed_value"] >= table["model_p10"]) & (
        table["observed_value"] <= table["model_p90"]
    )
    return int(inside.sum())


def _one_row(table, **criteria):
    selected = table
    for column, value in criteria.items():
        if isinstance(value, float):
            selected = selected[np.isclose(selected[column], value)]
        else:
            selected = selected[selected[column] == value]
    if len(selected) != 1:
        raise ValueError(f"Expected one row for {criteria}; found {len(selected)}.")
    return selected.iloc[0]


calibrated_interface = _one_row(
    density_threshold_calibration,
    scope="pooled",
    model_period="annual",
    model_sigma0_threshold_kg_m3=model_comparison_model_threshold,
)
recommendation = density_threshold_recommendation.iloc[0]


statistics = {
    "observed_sigma0_threshold_kg_m3": model_comparison_observed_threshold,
    "model_equivalent_sigma0_threshold_kg_m3": model_comparison_model_threshold,
    "hydrographic_optimum_sigma0_kg_m3": recommendation["hydrographic_optimum_sigma0_kg_m3"],
    "model_equivalent_annual_pooled_interface_bias_m": calibrated_interface[
        "interface_depth_bias_m"
    ],
    "model_equivalent_annual_pooled_interface_rmse_m": calibrated_interface[
        "interface_depth_rmse_m"
    ],
    "annual_temperature_correlation_minimum": _field("temperature", "correlation").min(),
    "annual_temperature_correlation_maximum": _field("temperature", "correlation").max(),
    "annual_salinity_correlation_minimum": _field("salinity", "correlation").min(),
    "annual_salinity_correlation_maximum": _field("salinity", "correlation").max(),
    "annual_sigma0_correlation_minimum": _field("sigma0", "correlation").min(),
    "annual_sigma0_correlation_maximum": _field("sigma0", "correlation").max(),
    "annual_sigma0_bias_minimum_kg_m3": _field("sigma0", "bias").min(),
    "annual_sigma0_bias_maximum_kg_m3": _field("sigma0", "bias").max(),
    "annual_velocity_correlation_minimum": _field("normal_velocity", "correlation").min(),
    "annual_velocity_correlation_maximum": _field("normal_velocity", "correlation").max(),
    "annual_velocity_rmse_minimum_cm_s": _field("normal_velocity", "rmse").min(),
    "annual_velocity_rmse_maximum_cm_s": _field("normal_velocity", "rmse").max(),
    "annual_interface_bias_minimum_m": annual_interface["interface_depth_bias_m"].min(),
    "annual_interface_bias_maximum_m": annual_interface["interface_depth_bias_m"].max(),
    "july_interface_bias_minimum_m": july_interface["interface_depth_bias_m"].min(),
    "july_interface_bias_maximum_m": july_interface["interface_depth_bias_m"].max(),
    "observed_interface_column_fraction_minimum": threshold_observed[
        "interface_column_fraction"
    ].min(),
    "observed_interface_column_fraction_maximum": threshold_observed[
        "interface_column_fraction"
    ].max(),
    "model_interface_column_fraction_minimum": threshold_model["interface_column_fraction"].min(),
    "model_interface_column_fraction_maximum": threshold_model["interface_column_fraction"].max(),
    "annual_dense_net_transport_std_minimum_Sv": annual_transport["model_standard_deviation"].min(),
    "annual_dense_net_transport_std_maximum_Sv": annual_transport["model_standard_deviation"].max(),
    "july_dense_net_transport_std_minimum_Sv": july_transport["model_standard_deviation"].min(),
    "july_dense_net_transport_std_maximum_Sv": july_transport["model_standard_deviation"].max(),
    "observed_net_inside_annual_p10_p90_count": _inside_count(annual_transport),
    "observed_net_inside_july_p10_p90_count": _inside_count(july_transport),
}

model_comparison_statistics = pd.DataFrame(
    [{"statistic": name, "value": value} for name, value in statistics.items()]
)
save_table(model_comparison_statistics, "model_comparison_manuscript_statistics")
