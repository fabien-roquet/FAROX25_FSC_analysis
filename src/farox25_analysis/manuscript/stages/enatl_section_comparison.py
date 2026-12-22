"""Build Model comparison model--observation comparison tables from the expanded cache."""

import numpy as np
import pandas as pd

from farox25_analysis.config import load_config
from farox25_analysis.section_comparison import (
    distribution_summary,
    interface_depth,
    interpolate_section,
    paired_metrics,
)
from farox25_analysis.tables import save_table
from farox25_analysis.transport import velocity_m_s


observed_threshold = float(load_config("observations")["analysis"]["sigma0_threshold_kg_m3"])
model_threshold = float(enatl_exact_sections["model_equivalent_sigma0_threshold_kg_m3"])
native_depth = np.asarray(enatl_exact_sections["native_depth_m"], float)
common_depth = np.asarray(enatl_exact_sections["comparison_depth_m"], float)
dates = pd.to_datetime(enatl_exact_sections["dates"])
july_months = set(enatl_exact_sections["metadata"]["july_months"])
july_day_mask = np.asarray(dates.month.isin(july_months), bool)

field_records = []
interface_records = []
threshold_records = []
transport_records = []
daily_records = []
comparison_fields = {}

field_definitions = (
    ("temperature", "theta", "temperature", 1.0, r"degree_C"),
    ("salinity", "sal", "salinity", 1.0, r"g_kg-1"),
    ("sigma0", "sigma", "sigma0", 1.0, r"kg_m-3"),
    ("normal_velocity", "absgvel", "velocity", 100.0, r"cm_s-1"),
)

observed_transport = transport_components.set_index("section_id")
for section_id in section_order:
    observed = combined_datasets[section_id]
    model = enatl_exact_sections_by_id[section_id]
    observed_row = observed_transport.loc[section_id]
    model_distance = np.asarray(model["distance_km"], float)
    observed_distance = np.asarray(observed["distance"].values, float)
    stations = np.asarray(observed.attrs.get("stations", []), float)
    if stations.size:
        observed_mask = (observed_distance >= np.nanmin(stations)) & (
            observed_distance <= np.nanmax(stations)
        )
    else:
        observed_mask = np.isfinite(observed_distance)
    observed_distance = observed_distance[observed_mask]
    observed_distance = observed_distance - np.nanmin(observed_distance)
    observed_depth = np.asarray(observed["depth"].values, float)
    section_fields = {"distance_km": model_distance, "depth_m": common_depth}

    for display_name, observed_name, model_name, model_scale, units in field_definitions:
        if observed_name == "absgvel":
            observed_values = velocity_m_s(observed[observed_name])[:, observed_mask] * 100.0
        else:
            observed_values = np.asarray(observed[observed_name].values[:, observed_mask], float)
        observed_common = interpolate_section(
            observed_values,
            observed_depth,
            observed_distance,
            common_depth,
            model_distance,
        )
        section_fields[f"observed_{display_name}"] = observed_common
        for period in ("annual", "july"):
            model_values = np.asarray(model[f"{period}_{model_name}_mean"], float) * model_scale
            model_common = interpolate_section(
                model_values,
                native_depth,
                model_distance,
                common_depth,
                model_distance,
            )
            section_fields[f"{period}_{display_name}"] = model_common
            metrics = paired_metrics(model_common, observed_common)
            field_records.append(
                {
                    "section_id": section_id,
                    "section": section_label(section_id),
                    "model_period": period,
                    "variable": display_name,
                    "units": units,
                    **metrics,
                }
            )

    observed_interface = interface_depth(
        section_fields["observed_sigma0"], common_depth, observed_threshold
    )
    section_fields["observed_interface_depth_m"] = observed_interface
    observed_sigma = section_fields["observed_sigma0"]
    finite_observed_sigma = observed_sigma[np.isfinite(observed_sigma)]
    threshold_records.append(
        {
            "section_id": section_id,
            "section": section_label(section_id),
            "source": "FAROX25 July 2025",
            "sigma0_threshold_kg_m3": observed_threshold,
            "interface_column_fraction": np.mean(np.isfinite(observed_interface)),
            "interface_depth_median_m": np.nanmedian(observed_interface),
            "sigma0_p05_kg_m3": np.nanpercentile(finite_observed_sigma, 5),
            "sigma0_p95_kg_m3": np.nanpercentile(finite_observed_sigma, 95),
        }
    )
    for period in ("annual", "july"):
        model_interface = interface_depth(
            section_fields[f"{period}_sigma0"], common_depth, model_threshold
        )
        section_fields[f"{period}_interface_depth_m"] = model_interface
        metrics = paired_metrics(model_interface, observed_interface)
        interface_records.append(
            {
                "section_id": section_id,
                "section": section_label(section_id),
                "model_period": period,
                "observed_sigma0_threshold_kg_m3": observed_threshold,
                "model_sigma0_threshold_kg_m3": model_threshold,
                "observed_interface_depth_median_m": np.nanmedian(observed_interface),
                "model_interface_depth_median_m": np.nanmedian(model_interface),
                **{
                    "interface_depth_bias_m": metrics["bias"],
                    "interface_depth_rmse_m": metrics["rmse"],
                    "interface_depth_correlation": metrics["correlation"],
                    "sample_size": metrics["sample_size"],
                },
            }
        )
        finite_model_sigma = section_fields[f"{period}_sigma0"]
        finite_model_sigma = finite_model_sigma[np.isfinite(finite_model_sigma)]
        threshold_records.append(
            {
                "section_id": section_id,
                "section": section_label(section_id),
                "source": f"eNATL60 {period}",
                "sigma0_threshold_kg_m3": model_threshold,
                "interface_column_fraction": np.mean(np.isfinite(model_interface)),
                "interface_depth_median_m": np.nanmedian(model_interface),
                "sigma0_p05_kg_m3": np.nanpercentile(finite_model_sigma, 5),
                "sigma0_p95_kg_m3": np.nanpercentile(finite_model_sigma, 95),
            }
        )

    comparison_fields[section_id] = section_fields

    for layer in ("dense", "light"):
        observed_values = {
            "positive_transport_sv": observed_row[f"{layer}_northward_Sv"],
            "negative_transport_sv": observed_row[f"{layer}_southward_Sv"],
            "net_transport_sv": observed_row[f"{layer}_net_Sv"],
            "unidirectionality": observed_row[f"{layer}_unidirectionality"],
        }
        observed_uncertainties = {
            "positive_transport_sv": observed_row[f"{layer}_northward_uncertainty_Sv"],
            "negative_transport_sv": observed_row[f"{layer}_southward_uncertainty_Sv"],
            "net_transport_sv": observed_row[f"{layer}_net_uncertainty_Sv"],
            "unidirectionality": np.nan,
        }
        for component in observed_values:
            model_daily = np.asarray(model[f"daily_{layer}_{component}"], float)
            for period, period_mask in (
                ("annual", np.ones(dates.size, dtype=bool)),
                ("july", july_day_mask),
            ):
                transport_records.append(
                    {
                        "section_id": section_id,
                        "section": section_label(section_id),
                        "layer": layer,
                        "component": component,
                        "model_period": period,
                        "observed_sigma0_threshold_kg_m3": observed_threshold,
                        "model_sigma0_threshold_kg_m3": model_threshold,
                        "observed_value": observed_values[component],
                        "observed_uncertainty": observed_uncertainties[component],
                        **{
                            f"model_{key}": value
                            for key, value in distribution_summary(model_daily[period_mask]).items()
                        },
                    }
                )

    for day_index, model_date in enumerate(dates):
        daily_records.append(
            {
                "date": model_date,
                "section_id": section_id,
                "section": section_label(section_id),
                "model_sigma0_threshold_kg_m3": model_threshold,
                "dense_positive_transport_Sv": model["daily_dense_positive_transport_sv"][
                    day_index
                ],
                "dense_negative_transport_Sv": model["daily_dense_negative_transport_sv"][
                    day_index
                ],
                "dense_net_transport_Sv": model["daily_dense_net_transport_sv"][day_index],
                "dense_unidirectionality": model["daily_dense_unidirectionality"][day_index],
                "light_positive_transport_Sv": model["daily_light_positive_transport_sv"][
                    day_index
                ],
                "light_negative_transport_Sv": model["daily_light_negative_transport_sv"][
                    day_index
                ],
                "light_net_transport_Sv": model["daily_light_net_transport_sv"][day_index],
                "light_unidirectionality": model["daily_light_unidirectionality"][day_index],
                "interface_depth_median_m": np.nanmedian(
                    model["daily_interface_depth_m"][day_index]
                ),
                "dense_layer_thickness_median_m": np.nanmedian(
                    model["daily_dense_layer_thickness_m"][day_index]
                ),
            }
        )

model_comparison_field_metrics = pd.DataFrame.from_records(field_records)
model_comparison_interface_comparison = pd.DataFrame.from_records(interface_records)
model_comparison_threshold_assessment = pd.DataFrame.from_records(threshold_records)
model_comparison_transport_comparison = pd.DataFrame.from_records(transport_records)
model_comparison_model_daily_sections = pd.DataFrame.from_records(daily_records)

save_table(model_comparison_field_metrics, "model_comparison_model_observation_field_metrics")
save_table(model_comparison_interface_comparison, "model_comparison_interface_comparison")
save_table(model_comparison_threshold_assessment, "model_comparison_density_threshold_assessment")
save_table(model_comparison_transport_comparison, "model_comparison_transport_distribution_comparison")
save_table(model_comparison_model_daily_sections, "model_comparison_model_daily_section_diagnostics")
