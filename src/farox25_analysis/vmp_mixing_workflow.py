"""Reproducible VMP summary, table, and figure workflow."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

from farox25_analysis.mixed_layer import MIXING_DEPTH_SCOPE
from farox25_analysis.paths import baseline_v4_enabled, table_path
from farox25_analysis.plotting import save_figure
from farox25_analysis.tables import save_table
from farox25_analysis.vmp_ctd import load_ctd_station_profiles
from farox25_analysis.vmp_mixing import (
    compare_with_bulk_requirement,
    plot_epsilon_ts_bulk_comparison,
    summarize_profiles,
    summarize_sampled_region,
    summarize_sections,
    summarize_stations,
    summarize_ts_mixing_bins,
)


def _read_table(path: Path, label: str, prerequisite: str) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(f"Missing {label}: {path}. Run `{prerequisite}` first.")
    return pd.read_csv(path)


def build_vmp_mixing_products(
    *,
    matched_bins_path: Path | None = None,
    bulk_requirement_path: Path | None = None,
) -> dict[str, dict[str, Path]]:
    """Write the direct VMP tables and figures used for manuscript Figure 6."""
    matched_path = (
        table_path("vmp_ctd_matched_bins.csv") if matched_bins_path is None else matched_bins_path
    )
    requirement_path = (
        table_path("observed_bulk_mixing_zero_storage.csv")
        if bulk_requirement_path is None
        else bulk_requirement_path
    )
    matched = _read_table(
        matched_path,
        "Stage 4 VMP–CTD matched bins",
        "uv run python scripts/process_vmp_ctd_matchup.py",
    )
    bulk_requirement = _read_table(
        requirement_path,
        "zero-storage bulk-mixing requirement",
        "uv run farox-fsc fig06",
    )

    profile_summary = summarize_profiles(matched)
    station_summary = summarize_stations(profile_summary)
    section_summary = summarize_sections(station_summary)
    sampled_summary = summarize_sampled_region(station_summary)
    comparison = compare_with_bulk_requirement(station_summary, bulk_requirement)
    ts_bins = summarize_ts_mixing_bins(matched)

    if not baseline_v4_enabled():
        for frame in (
            profile_summary, station_summary, section_summary, sampled_summary, comparison, ts_bins
        ):
            frame["mixing_depth_scope"] = MIXING_DEPTH_SCOPE

    table_paths = {
        "profiles": save_table(profile_summary, "vmp_profile_region_mixing"),
        "stations": save_table(station_summary, "vmp_station_region_mixing"),
        "sections": save_table(section_summary, "vmp_section_region_mixing"),
        "sampled_region": save_table(sampled_summary, "vmp_sampled_region_mixing"),
        "bulk_comparison": save_table(comparison, "vmp_mixing_requirement_comparison"),
        "ts_bins": save_table(ts_bins, "vmp_ts_mixing_bins"),
    }

    ctd_profiles, _ = load_ctd_station_profiles()
    ts_figure = plot_epsilon_ts_bulk_comparison(ts_bins, ctd_profiles, comparison)
    manuscript_panel_path = save_figure("vmp_epsilon_ts_bulk_comparison", ts_figure)
    plt.close(ts_figure)

    all_sampled = sampled_summary.set_index("region").loc["all_sampled"]
    near_bottom = sampled_summary.set_index("region").loc["near_bottom"]
    print(
        "Sampled-section representative K_rho: "
        f"{all_sampled['representative_k_rho_m2_s']:.3e} m2 s-1 "
        f"({'all depths' if baseline_v4_enabled() else 'below the mixed layer'}), "
        f"{near_bottom['representative_k_rho_m2_s']:.3e} m2 s-1 (near bottom)."
    )
    factors = comparison["required_to_observed_k_rho_factor"]
    print(
        "Zero-storage bulk K_rho requirements exceed direct pycnocline estimates by "
        f"factors {factors.min():.0f}–{factors.max():.0f}."
    )
    print("Scope: FSC North, Nolsø–Flugga, and FSC Central; FSC South was not sampled.")
    return {
        "tables": table_paths,
        "figures": {
            "manuscript_panel": manuscript_panel_path,
        },
    }
