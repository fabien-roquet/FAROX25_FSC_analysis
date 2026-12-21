"""Run Stage 4: attach QC-retained VMP dissipation to matched CTD hydrography."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from farox25_analysis.mixed_layer import mixed_layer_inventory, screen_vmp_below_mixed_layer
from farox25_analysis.paths import baseline_v4_enabled, released_input_path
from farox25_analysis.plotting import save_figure
from farox25_analysis.tables import save_table
from farox25_analysis.vmp import load_vmp_metadata
from farox25_analysis.vmp_ctd import (
    attach_vmp_to_ctd,
    build_density_coverage,
    build_stage4_coverage,
    load_ctd_station_profiles,
    plot_stage4_overview,
    summarize_stage4_profiles,
)


def _existing_table(path: Path, label: str) -> pd.DataFrame:
    if not path.is_file():
        raise SystemExit(
            f"Missing {label}: {path}. Run `uv run python scripts/process_vmp_epsilon.py` first."
        )
    return pd.read_csv(path)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--bins",
        type=Path,
        default=released_input_path("data/intermediate/VMP/vmp_dissipation_bins.csv"),
        help="override the Stage 3 bin table",
    )
    parser.add_argument(
        "--profile-summary",
        type=Path,
        default=released_input_path("data/intermediate/VMP/vmp_dissipation_profile_summary.csv"),
        help="override the Stage 3 profile summary",
    )
    args = parser.parse_args()

    bins = _existing_table(args.bins, "Stage 3 dissipation bins")
    stage3_summary = _existing_table(args.profile_summary, "Stage 3 profile summary")
    metadata = load_vmp_metadata()
    ctd_profiles, ctd_inventory = load_ctd_station_profiles()
    matched = attach_vmp_to_ctd(bins, stage3_summary, metadata, ctd_profiles)
    if not baseline_v4_enabled():
        mld = mixed_layer_inventory(ctd_profiles)
        matched = screen_vmp_below_mixed_layer(matched, mld)
        save_table(mld, "vmp_mixed_layer_depth_by_station")
    profile_summary = summarize_stage4_profiles(matched)
    coverage = build_stage4_coverage(matched, profile_summary, metadata, ctd_inventory)
    density_coverage = build_density_coverage(matched)

    save_table(ctd_inventory, "vmp_ctd_station_inventory")
    save_table(matched, "vmp_ctd_matched_bins")
    save_table(profile_summary, "vmp_ctd_matchup_summary")
    save_table(coverage, "vmp_ctd_coverage_summary")
    save_table(density_coverage, "vmp_ctd_density_coverage")
    figure = plot_stage4_overview(matched, coverage, ctd_inventory)
    save_figure("vmp_ctd_stage4_overview", figure)
    plt.close(figure)

    counts = profile_summary["stage4_profile_status"].value_counts().to_dict()
    print("Stage 4 profile status counts:", counts)
    overall = coverage[coverage["section_key"].eq("ALL")].iloc[0]
    print(
        "Stage 4 station coverage: "
        f"{int(overall['stage4_usable_vmp_station_count'])}/"
        f"{int(overall['planned_ctd_station_count'])} CTD stations"
    )


if __name__ == "__main__":
    main()
