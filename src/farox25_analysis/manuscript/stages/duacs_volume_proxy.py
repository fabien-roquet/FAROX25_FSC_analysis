"""Calculate the FAROX25 depth/volume proxy on the native historical DUACS grid."""

import numpy as np
import pandas as pd
import xarray as xr

from farox25_analysis.config import load_config
from farox25_analysis.control_volumes import (
    bounded_spherical_cell_areas, model_vertices, polygon_mask,
)
from farox25_analysis.paths import data_path, table_path
from farox25_analysis.ssh_uncertainty import integrated_volume_draws
from farox25_analysis.tables import save_table

duacs_proxy_available = False
observation_config = load_config("observations")
historical_adt_path = data_path(observation_config["data"]["adt_multiyear_2009_2010"])
if not historical_adt_path.is_file():
    print(
        "Historical DUACS proxy pending. Run "
        "restore the historical ADT file from the released input bundle."
    )
else:
    regression_path = table_path(ENATL_CONFIG["ssh_proxy"]["observed_regression_table"])
    regression_row = pd.read_csv(regression_path).iloc[0]
    bootstrap_table = pd.read_csv(
        table_path("observed_ssh_pycnocline_block_bootstrap.csv")
    )
    bootstrap_coefficients_duacs = bootstrap_table[
        ["intercept_m", "slope_m_per_m"]
    ].to_numpy(float)
    if len(bootstrap_coefficients_duacs) < 2:
        raise ValueError("The SSH proxy requires at least two calibration draws.")
    adt_data = xr.open_dataset(historical_adt_path)
    longitude_name = "longitude" if "longitude" in adt_data.coords else "lon"
    latitude_name = "latitude" if "latitude" in adt_data.coords else "lat"
    longitude = np.asarray(adt_data[longitude_name].values, float)
    latitude = np.asarray(adt_data[latitude_name].values, float)
    longitude_grid, latitude_grid = np.meshgrid(longitude, latitude)
    vertices = model_vertices(ENATL_CONFIG)
    polygon = polygon_mask(longitude_grid, latitude_grid, vertices[:, 0], vertices[:, 1])
    cell_area = bounded_spherical_cell_areas(longitude, latitude)

    bathymetry = xr.open_dataset(data_path(observation_config["data"]["gebco_local"]))[
        "elevation"
    ]
    bathymetry_on_duacs = bathymetry.interp(
        lon=xr.DataArray(longitude, dims=longitude_name),
        lat=xr.DataArray(latitude, dims=latitude_name),
    )
    water_depth = -np.asarray(bathymetry_on_duacs.values, float)
    wet = polygon & np.isfinite(water_depth) & (water_depth > 0)

    expected_start = np.datetime64(ENATL_ANALYSIS["start_date"])
    expected_end = np.datetime64(ENATL_ANALYSIS["end_date"])
    adt = adt_data["adt"].sel(time=slice(expected_start, expected_end))
    if adt.sizes.get("time", 0) != len(all_dates):
        raise ValueError(
            f"{historical_adt_path} must contain {len(all_dates)} daily ADT fields from "
            f"{expected_start} through {expected_end}; found {adt.sizes.get('time', 0)}."
        )
    error = (
        adt_data["err_sla"].sel(time=slice(expected_start, expected_end))
        if "err_sla" in adt_data
        else xr.zeros_like(adt) * np.nan
    )
    intercept = float(regression_row["intercept_m"])
    slope = float(regression_row["slope_m_per_m"])
    regression_rmse = float(regression_row["rmse_m"])

    volume = np.full(adt.sizes["time"], np.nan)
    volume_adt_uncertainty = np.full_like(volume, np.nan)
    volume_calibration_uncertainty = np.full_like(volume, np.nan)
    volume_structural_scatter = np.full_like(volume, np.nan)
    volume_uncertainty = np.full_like(volume, np.nan)
    bootstrap_volume = np.full(
        (len(bootstrap_coefficients_duacs), adt.sizes["time"]),
        np.nan,
        dtype=float,
    )
    clipped_surface = np.full_like(volume, np.nan)
    clipped_bottom = np.full_like(volume, np.nan)
    for index in range(adt.sizes["time"]):
        adt_values = np.asarray(adt.isel(time=index).values, float)
        error_values = np.asarray(error.isel(time=index).values, float)
        interface = intercept + slope * adt_values
        selected = wet & np.isfinite(interface)
        if not np.any(selected):
            continue
        selected_area = cell_area[selected]
        dense_thickness = np.clip(
            water_depth[selected] - interface[selected],
            0.0,
            water_depth[selected],
        )
        volume[index] = np.sum(cell_area[selected] * dense_thickness)

        # The same calibration draw is used on every date. This retains the
        # strong temporal covariance that was lost when pointwise prediction
        # errors were previously redrawn independently for each daily value.
        domain = wet & np.isfinite(adt_values)
        draws = integrated_volume_draws(
            adt_values[domain],
            water_depth[domain],
            cell_area[domain],
            bootstrap_coefficients_duacs,
        )
        bootstrap_volume[:, index] = draws
        volume_calibration_uncertainty[index] = np.std(draws, ddof=1)

        # The supplied err_sla field has no spatial covariance. Retain the
        # native cells and propagate the formal term by root-sum-square, while
        # documenting that this is not a complete ADT uncertainty.
        selected_error = selected & np.isfinite(error_values)
        volume_adt_uncertainty[index] = np.sqrt(
            np.sum(
                (
                    np.abs(slope)
                    * error_values[selected_error]
                    * cell_area[selected_error]
                )
                ** 2
            )
        )

        # The regression RMSE is preserved as a conservative structural
        # scatter for absolute volume. It is not injected as fresh daily noise
        # into the storage tendency because its temporal covariance is unknown.
        volume_structural_scatter[index] = regression_rmse * np.sum(selected_area)
        volume_uncertainty[index] = np.sqrt(
            volume_adt_uncertainty[index] ** 2
            + volume_calibration_uncertainty[index] ** 2
            + volume_structural_scatter[index] ** 2
        )
        clipped_surface[index] = np.sum(selected_area[interface[selected] < 0]) / np.sum(
            selected_area
        )
        clipped_bottom[index] = np.sum(
            selected_area[interface[selected] > water_depth[selected]]
        ) / np.sum(selected_area)

    duacs_dvdt = np.full_like(volume, np.nan)
    duacs_dvdt[1:-1] = (volume[2:] - volume[:-2]) / (2.0 * DT * SV)
    bootstrap_dvdt = np.full_like(bootstrap_volume, np.nan)
    bootstrap_dvdt[:, 1:-1] = (
        bootstrap_volume[:, 2:] - bootstrap_volume[:, :-2]
    ) / (2.0 * DT * SV)
    duacs_dvdt_calibration_uncertainty = np.full_like(volume, np.nan)
    duacs_dvdt_calibration_uncertainty[1:-1] = np.std(
        bootstrap_dvdt[:, 1:-1], axis=0, ddof=1
    )
    duacs_dvdt_adt_uncertainty = np.full_like(volume, np.nan)
    duacs_dvdt_adt_uncertainty[1:-1] = np.sqrt(
        volume_adt_uncertainty[2:] ** 2
        + volume_adt_uncertainty[:-2] ** 2
    ) / (2.0 * DT * SV)
    duacs_dvdt_uncertainty = np.full_like(volume, np.nan)
    duacs_dvdt_uncertainty[1:-1] = np.hypot(
        duacs_dvdt_adt_uncertainty[1:-1],
        duacs_dvdt_calibration_uncertainty[1:-1],
    )
    duacs_dates = pd.to_datetime(adt["time"].values)
    duacs_proxy_daily = pd.DataFrame(
        {
            "date": duacs_dates,
            "duacs_dense_volume_km3": volume / 1e9,
            "duacs_dense_volume_uncertainty_km3": volume_uncertainty / 1e9,
            "duacs_dense_volume_adt_mapping_uncertainty_km3": (
                volume_adt_uncertainty / 1e9
            ),
            "duacs_dense_volume_calibration_uncertainty_km3": (
                volume_calibration_uncertainty / 1e9
            ),
            "duacs_dense_volume_structural_prediction_scatter_km3": (
                volume_structural_scatter / 1e9
            ),
            "duacs_volume_tendency_Sv": duacs_dvdt,
            "duacs_volume_tendency_uncertainty_Sv": duacs_dvdt_uncertainty,
            "duacs_volume_tendency_adt_mapping_uncertainty_Sv": (
                duacs_dvdt_adt_uncertainty
            ),
            "duacs_volume_tendency_calibration_uncertainty_Sv": (
                duacs_dvdt_calibration_uncertainty
            ),
            "interface_clipped_at_surface_area_fraction": clipped_surface,
            "interface_clipped_at_bottom_area_fraction": clipped_bottom,
        }
    )
    save_table(duacs_proxy_daily, "duacs_dense_volume_proxy_daily_2009_2010")

    comparison_rows = []
    for name, reference, estimate in (
        ("true_model_vs_duacs_dvdt", np.asarray(dVdt, float), duacs_dvdt),
    ):
        valid = np.isfinite(reference) & np.isfinite(estimate)
        difference = estimate[valid] - reference[valid]
        reference_std = float(np.std(reference[valid])) if np.any(valid) else np.nan
        estimate_std = float(np.std(estimate[valid])) if np.any(valid) else np.nan
        comparison_rows.append(
            {
                "comparison": name,
                "sample_size": int(np.count_nonzero(valid)),
                "correlation": (
                    float(np.corrcoef(reference[valid], estimate[valid])[0, 1])
                    if np.count_nonzero(valid) > 2
                    else np.nan
                ),
                "rmse_Sv": (
                    float(np.sqrt(np.mean(difference**2)))
                    if np.any(valid)
                    else np.nan
                ),
                "bias_Sv": float(np.mean(difference)) if np.any(valid) else np.nan,
                "reference_standard_deviation_Sv": reference_std,
                "estimate_standard_deviation_Sv": estimate_std,
                "standard_deviation_ratio": estimate_std / reference_std,
                "sign_agreement_fraction": (
                    float(np.mean(np.sign(reference[valid]) == np.sign(estimate[valid])))
                    if np.any(valid)
                    else np.nan
                ),
            }
        )
    duacs_proxy_comparison = pd.DataFrame(comparison_rows)
    save_table(duacs_proxy_comparison, "duacs_model_volume_tendency_comparison")

    def _centered_tendency(volume_values):
        tendency = np.full_like(volume_values, np.nan, dtype=float)
        tendency[1:-1] = (
            volume_values[2:] - volume_values[:-2]
        ) / (2.0 * DT * SV)
        return tendency

    def _paired_metrics(reference, estimate):
        valid = np.isfinite(reference) & np.isfinite(estimate)
        reference_valid = reference[valid]
        estimate_valid = estimate[valid]
        difference = estimate_valid - reference_valid
        reference_std = float(np.std(reference_valid))
        estimate_std = float(np.std(estimate_valid))
        return {
            "sample_size": int(np.count_nonzero(valid)),
            "correlation": float(np.corrcoef(reference_valid, estimate_valid)[0, 1]),
            "rmse": float(np.sqrt(np.mean(difference**2))),
            "reference_standard_deviation": reference_std,
            "estimate_standard_deviation": estimate_std,
            "standard_deviation_ratio": estimate_std / reference_std,
            "sign_agreement_fraction": float(
                np.mean(np.sign(reference_valid) == np.sign(estimate_valid))
            ),
        }

    true_volume = np.asarray(V, float)
    temporal_scale_rows = []
    for window_days in (1, 7, 31, 91):
        if window_days == 1:
            true_filtered = true_volume
            duacs_filtered = volume
        else:
            true_filtered = (
                pd.Series(true_volume)
                .rolling(window_days, center=True, min_periods=window_days)
                .mean()
                .to_numpy()
            )
            duacs_filtered = (
                pd.Series(volume)
                .rolling(window_days, center=True, min_periods=window_days)
                .mean()
                .to_numpy()
            )
        true_anomaly = true_filtered - np.nanmean(true_filtered)
        duacs_anomaly = duacs_filtered - np.nanmean(duacs_filtered)
        volume_metrics = _paired_metrics(
            true_anomaly / 1e9,
            duacs_anomaly / 1e9,
        )
        tendency_metrics = _paired_metrics(
            _centered_tendency(true_filtered),
            _centered_tendency(duacs_filtered),
        )
        temporal_scale_rows.append(
            {
                "window_days": window_days,
                "status": (
                    "native_authoritative" if window_days == 1 else "sensitivity_only"
                ),
                "volume_sample_size": volume_metrics["sample_size"],
                "volume_correlation": volume_metrics["correlation"],
                "volume_anomaly_rmse_km3": volume_metrics["rmse"],
                "volume_true_standard_deviation_km3": volume_metrics[
                    "reference_standard_deviation"
                ],
                "volume_duacs_standard_deviation_km3": volume_metrics[
                    "estimate_standard_deviation"
                ],
                "volume_standard_deviation_ratio": volume_metrics[
                    "standard_deviation_ratio"
                ],
                "tendency_sample_size": tendency_metrics["sample_size"],
                "tendency_correlation": tendency_metrics["correlation"],
                "tendency_rmse_Sv": tendency_metrics["rmse"],
                "tendency_true_standard_deviation_Sv": tendency_metrics[
                    "reference_standard_deviation"
                ],
                "tendency_duacs_standard_deviation_Sv": tendency_metrics[
                    "estimate_standard_deviation"
                ],
                "tendency_standard_deviation_ratio": tendency_metrics[
                    "standard_deviation_ratio"
                ],
                "tendency_sign_agreement_fraction": tendency_metrics[
                    "sign_agreement_fraction"
                ],
            }
        )
    duacs_proxy_temporal_scale_validation = pd.DataFrame(temporal_scale_rows)
    save_table(
        duacs_proxy_temporal_scale_validation,
        "duacs_true_model_temporal_scale_validation",
    )

    duacs_proxy_metadata = pd.DataFrame(
        [
            {
                "product_id": "SEALEVEL_GLO_PHY_L4_MY_008_047",
                "dataset_id": (
                    "cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D"
                ),
                "product_version": adt_data.attrs.get("product_version", ""),
                "software_version": adt_data.attrs.get("software_version", ""),
                "processing_level": adt_data.attrs.get("processing_level", ""),
                "institution": adt_data.attrs.get("institution", ""),
                "input_path": str(historical_adt_path),
                "time_start": str(duacs_dates[0]),
                "time_end": str(duacs_dates[-1]),
                "time_count": int(adt.sizes["time"]),
                "longitude_count": int(longitude.size),
                "latitude_count": int(latitude.size),
                "longitude_spacing_degrees": float(np.median(np.diff(longitude))),
                "latitude_spacing_degrees": float(np.median(np.diff(latitude))),
                "adt_units": adt_data["adt"].attrs.get("units", ""),
                "adt_standard_name": adt_data["adt"].attrs.get("standard_name", ""),
                "err_sla_interpretation": (
                    "Formal SLA mapping error used as the available satellite "
                    "mapping-error term; not a complete ADT uncertainty"
                ),
                "calibration_uncertainty_method": (
                    "fixed-section moving native-cast block bootstrap; one "
                    "coefficient draw applied coherently to all dates"
                ),
                "tendency_uncertainty_method": (
                    "centered difference of coherent calibration draws plus "
                    "endpoint RSS of formal DUACS mapping error"
                ),
                "structural_scatter_tendency_treatment": (
                    "pointwise regression RMSE retained for absolute-volume "
                    "context but excluded from tendency because its temporal "
                    "covariance is not identified by the cruise"
                ),
                "doi": "10.48670/moi-00148",
            }
        ]
    )
    save_table(duacs_proxy_metadata, "duacs_volume_proxy_metadata")
    duacs_proxy_available = True
    bathymetry.close()
    adt_data.close()
