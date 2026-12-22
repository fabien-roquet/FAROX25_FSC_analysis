"""Export rounded true-model and DUACS proxy diagnostics for manuscript use."""

from pathlib import Path

import numpy as np
import pandas as pd

from farox25_analysis.paths import table_path
from farox25_analysis.tables import save_table

if not duacs_proxy_available:
    print("Analysis statistics pending the historical DUACS input.")
else:
    scale_metrics = duacs_proxy_temporal_scale_validation.set_index("window_days")
    daily = scale_metrics.loc[1]
    duacs_volume = duacs_proxy_daily["duacs_dense_volume_km3"].to_numpy(float)
    duacs_volume_uncertainty = duacs_proxy_daily[
        "duacs_dense_volume_uncertainty_km3"
    ].to_numpy(float)
    duacs_volume_adt_uncertainty = duacs_proxy_daily[
        "duacs_dense_volume_adt_mapping_uncertainty_km3"
    ].to_numpy(float)
    duacs_volume_calibration_uncertainty = duacs_proxy_daily[
        "duacs_dense_volume_calibration_uncertainty_km3"
    ].to_numpy(float)
    duacs_volume_structural_scatter = duacs_proxy_daily[
        "duacs_dense_volume_structural_prediction_scatter_km3"
    ].to_numpy(float)
    duacs_tendency = duacs_proxy_daily["duacs_volume_tendency_Sv"].to_numpy(float)
    duacs_tendency_uncertainty = duacs_proxy_daily[
        "duacs_volume_tendency_uncertainty_Sv"
    ].to_numpy(float)
    duacs_tendency_adt_uncertainty = duacs_proxy_daily[
        "duacs_volume_tendency_adt_mapping_uncertainty_Sv"
    ].to_numpy(float)
    duacs_tendency_calibration_uncertainty = duacs_proxy_daily[
        "duacs_volume_tendency_calibration_uncertainty_Sv"
    ].to_numpy(float)
    duacs_bottom_clip = duacs_proxy_daily[
        "interface_clipped_at_bottom_area_fraction"
    ].to_numpy(float)

    statistics = {
        "duacs_daily_volume_correlation": float(daily["volume_correlation"]),
        "duacs_daily_volume_standard_deviation_ratio": float(
            daily["volume_standard_deviation_ratio"]
        ),
        "duacs_daily_tendency_correlation": float(daily["tendency_correlation"]),
        "duacs_daily_tendency_rmse_Sv": float(daily["tendency_rmse_Sv"]),
        "duacs_daily_tendency_standard_deviation_ratio": float(
            daily["tendency_standard_deviation_ratio"]
        ),
        "duacs_volume_mean_km3": float(np.nanmean(duacs_volume)),
        "duacs_volume_standard_deviation_km3": float(np.nanstd(duacs_volume)),
        "duacs_volume_mean_uncertainty_km3": float(
            np.nanmean(duacs_volume_uncertainty)
        ),
        "duacs_volume_mean_adt_mapping_uncertainty_km3": float(
            np.nanmean(duacs_volume_adt_uncertainty)
        ),
        "duacs_volume_mean_calibration_uncertainty_km3": float(
            np.nanmean(duacs_volume_calibration_uncertainty)
        ),
        "duacs_volume_mean_structural_prediction_scatter_km3": float(
            np.nanmean(duacs_volume_structural_scatter)
        ),
        "duacs_tendency_standard_deviation_Sv": float(np.nanstd(duacs_tendency)),
        "duacs_tendency_mean_uncertainty_Sv": float(
            np.nanmean(duacs_tendency_uncertainty)
        ),
        "duacs_tendency_mean_adt_mapping_uncertainty_Sv": float(
            np.nanmean(duacs_tendency_adt_uncertainty)
        ),
        "duacs_tendency_mean_calibration_uncertainty_Sv": float(
            np.nanmean(duacs_tendency_calibration_uncertainty)
        ),
        "duacs_mean_bottom_clip_fraction": float(np.nanmean(duacs_bottom_clip)),
    }
    storage_proxy_statistics = pd.DataFrame(
        [{"statistic": name, "value": value} for name, value in statistics.items()]
    )
    save_table(storage_proxy_statistics, "storage_proxy_manuscript_statistics")
