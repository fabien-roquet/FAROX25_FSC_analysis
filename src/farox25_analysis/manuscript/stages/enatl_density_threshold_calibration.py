"""Calibrate the model-equivalent threshold from exact-section hydrography."""

import numpy as np

from farox25_analysis.config import load_config
from farox25_analysis.density_thresholds import (
    calibration_candidates,
    model_equivalent_threshold,
)
from farox25_analysis.section_comparison import interpolate_section
from farox25_analysis.tables import save_table
from farox25_analysis.threshold_calibration import (
    build_calibration_table,
    calibration_recommendation,
)


enatl_config = load_config("enatl")
observation_config = load_config("observations")
observed_threshold = float(
    observation_config["analysis"]["sigma0_threshold_kg_m3"]
)
model_equivalent = model_equivalent_threshold(enatl_config)
native_depth = np.asarray(enatl_exact_sections["native_depth_m"], float)
common_depth = np.asarray(enatl_exact_sections["comparison_depth_m"], float)

calibration_sections = []
for section_id in section_order:
    observed = combined_datasets[section_id]
    model = enatl_exact_sections_by_id[section_id]
    model_distance = np.asarray(model["distance_km"], float)
    observed_distance = np.asarray(observed["distance"].values, float)
    stations = np.asarray(observed.attrs.get("stations", []), float)
    if stations.size:
        observed_mask = (
            (observed_distance >= np.nanmin(stations))
            & (observed_distance <= np.nanmax(stations))
        )
    else:
        observed_mask = np.isfinite(observed_distance)
    observed_distance = observed_distance[observed_mask]
    observed_distance = observed_distance - np.nanmin(observed_distance)
    observed_depth = np.asarray(observed["depth"].values, float)
    observed_sigma0 = interpolate_section(
        np.asarray(observed["sigma"].values[:, observed_mask], float),
        observed_depth,
        observed_distance,
        common_depth,
        model_distance,
    )
    section = {
        "section_id": section_id,
        "section": section_label(section_id),
        "observed_sigma0": observed_sigma0,
    }
    for period in ("annual", "july"):
        section[f"{period}_sigma0"] = interpolate_section(
            np.asarray(model[f"{period}_sigma0_mean"], float),
            native_depth,
            model_distance,
            common_depth,
            model_distance,
        )
    calibration_sections.append(section)

density_threshold_calibration = build_calibration_table(
    calibration_sections,
    common_depth,
    calibration_candidates(enatl_config),
    observed_threshold=observed_threshold,
    selected_model_threshold=model_equivalent,
)
calibration_config = enatl_config["density_threshold_calibration"]
density_threshold_recommendation = calibration_recommendation(
    density_threshold_calibration,
    selection_period=calibration_config["selection_period"],
    selected_model_threshold=model_equivalent,
    selection_metric=calibration_config["selection_metric"],
    selection_rule=calibration_config["selection_rule"],
)

save_table(
    density_threshold_calibration,
    "enatl60_density_threshold_calibration",
)
save_table(
    density_threshold_recommendation,
    "enatl60_density_threshold_recommendation",
)
