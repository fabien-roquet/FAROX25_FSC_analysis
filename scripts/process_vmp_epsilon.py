"""Run spectral processing VMP shear-probe dissipation processing from converted MAT files."""

from __future__ import annotations

import argparse

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from farox25_analysis.config import load_config
from farox25_analysis.paths import vmp_data_dir
from farox25_analysis.plotting import save_figure
from farox25_analysis.tables import save_table
from farox25_analysis.vmp import load_vmp_metadata
from farox25_analysis.vmp_dissipation import (
    estimate_profile_dissipation,
    load_dissipation_settings,
    plot_dissipation_overview,
    plot_profile_dissipation,
    summarize_dissipation_profiles,
)
from farox25_analysis.vmp_qc import load_qc_thresholds, summarize_profiles


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--profile",
        action="append",
        dest="profiles",
        help="process one profile ID; repeat for several (default: all available profiles)",
    )
    parser.add_argument(
        "--diagnostic-profile",
        action="append",
        dest="diagnostic_profiles",
        help="write a detailed diagnostic for this profile; repeat for several",
    )
    parser.add_argument(
        "--no-detailed-diagnostics",
        action="store_true",
        help="write only the spectral processing tables and overview",
    )
    args = parser.parse_args()

    directory = vmp_data_dir()
    metadata = load_vmp_metadata()
    qc_table, loaded = summarize_profiles(
        metadata,
        directory=directory,
        thresholds=load_qc_thresholds(),
    )
    requested = args.profiles or list(loaded)
    unknown = sorted(set(requested) - set(loaded))
    if unknown:
        raise SystemExit("Profiles unavailable for spectral processing: " + ", ".join(unknown))

    settings = load_dissipation_settings()
    products: list[pd.DataFrame] = []
    indexed_qc = qc_table.set_index("vmp_profile_id")
    for profile_id in requested:
        profile, selection = loaded[profile_id]
        print(f"Processing spectral processing dissipation: {profile_id}")
        profile_metadata = indexed_qc.loc[profile_id].copy()
        profile_metadata["vmp_profile_id"] = profile_id
        products.append(
            estimate_profile_dissipation(
                profile_metadata,
                profile,
                selection,
                settings=settings,
            )
        )
    bins = pd.concat(products, ignore_index=True)
    summary = summarize_dissipation_profiles(bins, settings)
    save_table(bins, "vmp_dissipation_bins")
    save_table(summary, "vmp_dissipation_profile_summary")

    overview = plot_dissipation_overview(bins)
    save_figure("vmp_dissipation_stage3_overview", overview)
    plt.close(overview)

    configured = load_config("vmp")["outputs"]["detailed_profiles"]
    diagnostic_profiles = args.diagnostic_profiles or configured
    if args.no_detailed_diagnostics:
        diagnostic_profiles = []
    for profile_id in diagnostic_profiles:
        if profile_id not in set(bins["vmp_profile_id"]):
            continue
        figure = plot_profile_dissipation(profile_id, bins)
        save_figure(f"vmp_dissipation_stage3_{profile_id.lower()}", figure)
        plt.close(figure)

    counts = summary["stage3_profile_status"].value_counts().to_dict()
    print(f"spectral processing profile status counts: {counts}")
    print(f"Calibration status: {settings.calibration_status}")


if __name__ == "__main__":
    main()
