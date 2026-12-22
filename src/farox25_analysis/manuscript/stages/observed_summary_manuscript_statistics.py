"""Export Observation statistics as CSV and LaTeX macros from generated tables."""

from pathlib import Path

import numpy as np
import pandas as pd

from farox25_analysis.paths import table_path
from farox25_analysis.tables import save_table


observed = transport_components.set_index("section_id")
obs_north = observed.loc["FSC_North"]
obs_south = observed.loc["FSC_South"]

north_dense_magnitude = abs(float(obs_north["dense_net_Sv"]))
south_dense_magnitude = abs(float(obs_south["dense_net_Sv"]))
dense_convergence = north_dense_magnitude - south_dense_magnitude
dense_convergence_uncertainty = float(
    obs_north["dense_net_uncertainty_Sv"]
    + obs_south["dense_net_uncertainty_Sv"]
)
dense_decrease_percent = 100.0 * dense_convergence / north_dense_magnitude
light_net_min = float(observed["light_net_Sv"].min())
light_net_max = float(observed["light_net_Sv"].max())

# Figure 10 uses only the exact FAROX25 section geometries. The former 40-bin
# slab diagnostics use different spatial operators and are retained as
# supporting tables, not as manuscript section-comparison statistics.
exact_sections_by_id = {
    section["section_id"]: section for section in enatl_exact_sections["sections"]
}
model_upstream = exact_sections_by_id["FSC_North"]
model_downstream = exact_sections_by_id["FSC_South"]
u_upstream = float(
    np.nanmedian(model_upstream["daily_dense_unidirectionality"])
)
u_downstream = float(
    np.nanmedian(model_downstream["daily_dense_unidirectionality"])
)
thickness_upstream = float(
    np.nanmedian(
        np.nanmedian(model_upstream["daily_dense_layer_thickness_m"], axis=1)
    )
)
thickness_downstream = float(
    np.nanmedian(
        np.nanmedian(model_downstream["daily_dense_layer_thickness_m"], axis=1)
    )
)
thickness_decrease_percent = 100.0 * (
    thickness_upstream - thickness_downstream
) / thickness_upstream

inflow = np.asarray(T_AB + T_AC + T_BD, float)
outflow = np.asarray(T_CD, float)
budget_valid = np.isfinite(Qnet) & np.isfinite(dVdt) & np.isfinite(Residual)

statistics = {
    "observed_dense_transport_north_magnitude_Sv": north_dense_magnitude,
    "observed_dense_transport_north_uncertainty_Sv": float(
        obs_north["dense_net_uncertainty_Sv"]
    ),
    "observed_dense_transport_south_magnitude_Sv": south_dense_magnitude,
    "observed_dense_transport_south_uncertainty_Sv": float(
        obs_south["dense_net_uncertainty_Sv"]
    ),
    "observed_dense_transport_convergence_Sv": dense_convergence,
    "observed_dense_transport_convergence_uncertainty_Sv": (
        dense_convergence_uncertainty
    ),
    "observed_dense_transport_decrease_percent": dense_decrease_percent,
    "observed_light_net_transport_minimum_Sv": light_net_min,
    "observed_light_net_transport_maximum_Sv": light_net_max,
    "observed_light_unidirectionality_minimum": float(
        observed["light_unidirectionality"].min()
    ),
    "observed_light_unidirectionality_maximum": float(
        observed["light_unidirectionality"].max()
    ),
    "observed_dense_unidirectionality_minimum": float(
        observed["dense_unidirectionality"].min()
    ),
    "observed_dense_unidirectionality_maximum": float(
        observed["dense_unidirectionality"].max()
    ),
    "model_unidirectionality_upstream_median": u_upstream,
    "model_unidirectionality_downstream_median": u_downstream,
    "model_dense_layer_thickness_decrease_percent": thickness_decrease_percent,
    "model_dense_volume_median_km3": float(np.nanmedian(V) / 1e9),
    "model_inflow_mean_Sv": float(np.nanmean(inflow)),
    "model_inflow_standard_deviation_Sv": float(np.nanstd(inflow)),
    "model_inflow_minimum_Sv": float(np.nanmin(inflow)),
    "model_inflow_maximum_Sv": float(np.nanmax(inflow)),
    "model_outflow_mean_Sv": float(np.nanmean(outflow)),
    "model_outflow_standard_deviation_Sv": float(np.nanstd(outflow)),
    "model_net_boundary_flux_mean_Sv": float(np.nanmean(Qnet[budget_valid])),
    "model_volume_tendency_mean_Sv": float(np.nanmean(dVdt[budget_valid])),
    "model_budget_residual_mean_Sv": float(np.nanmean(Residual[budget_valid])),
    "model_budget_residual_standard_deviation_Sv": float(
        np.nanstd(Residual[budget_valid])
    ),
}

observed_summary_statistics = pd.DataFrame(
    [{"statistic": key, "value": value} for key, value in statistics.items()]
)
save_table(observed_summary_statistics, "observed_summary_manuscript_statistics")
