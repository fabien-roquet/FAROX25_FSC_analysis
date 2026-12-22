"""Helpers for deterministic analysis-table exports."""

from __future__ import annotations

import os
from pathlib import Path

import pandas as pd

from farox25_analysis.paths import diagnostics_enabled, table_path

# Sources used by the manuscript-number audit, plus three table interfaces
# read by subsequent calculation stages. All other exports are optional.
REQUIRED_CALCULATION_TABLES = frozenset(
    {
        "enatl60_budget_temporal_discretization_diagnostics.csv",
        "observed_bulk_mixing_zero_storage.csv",
        "observed_transport_components.csv",
        "observed_volume_budget.csv",
        "observed_summary_manuscript_statistics.csv",
        "section_diagnostics_manuscript_statistics.csv",
        "model_comparison_interface_comparison.csv",
        "model_comparison_manuscript_statistics.csv",
        "model_comparison_model_observation_field_metrics.csv",
        "model_comparison_transport_distribution_comparison.csv",
        "storage_proxy_manuscript_statistics.csv",
        "synthesis_manuscript_statistics.csv",
        "vmp_ctd_coverage_summary.csv",
        "vmp_sampled_region_mixing.csv",
        "vmp_ctd_matched_bins.csv",
        "vmp_mixed_layer_depth_by_station.csv",
        "farox25_vmp_cast_locations_figure02.csv",
        "observed_ssh_pycnocline_regression.csv",
        "observed_ssh_pycnocline_block_bootstrap.csv",
    }
)


def save_table(table: pd.DataFrame, name: str, *, index: bool = False) -> Path:
    """Write a dataframe as an internal calculation CSV.

    Existing files are replaced so downstream manuscript scripts always read
    the latest analysis results from a stable path. Final manuscript tables
    are exported separately by the report workflow.
    """
    filename = name if Path(name).suffix else f"{name}.csv"
    path = table_path(filename)
    if (
        os.environ.get("FAROX_BUILD_TARGET")
        and filename not in REQUIRED_CALCULATION_TABLES
        and not diagnostics_enabled()
    ):
        return path
    table.to_csv(path, index=index)
    print(f"Saved table: {path}")
    return path
