"""Build the lightweight VMP inventory and kinematic profile-QC products."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from farox25_analysis.config import load_config
from farox25_analysis.paths import vmp_data_dir
from farox25_analysis.plotting import save_figure
from farox25_analysis.tables import save_table
from farox25_analysis.vmp import load_vmp_metadata
from farox25_analysis.vmp_qc import (
    load_qc_thresholds,
    plot_profile_diagnostic,
    plot_qc_overview,
    summarize_profiles,
)


def print_preflight(directory: Path) -> bool:
    """Print VMP input coverage and return whether a partial run is possible."""
    metadata = load_vmp_metadata()
    acquired = metadata[metadata["deployment_status"].eq("acquired")]
    expected = set(acquired["mat_file"].dropna().astype(str))
    missing_metadata = acquired[acquired["mat_file"].isna()]["vmp_profile_id"].tolist()
    available = {path.name for path in directory.glob("vmp*.mat")} if directory.is_dir() else set()
    absent = sorted(expected - available)

    print(f"VMP input directory: {directory}")
    print(f"Acquired profile rows: {len(acquired)}")
    print(f"Converted MAT files named in metadata: {len(expected)}")
    print(f"Converted MAT files present: {len(expected & available)}")
    if missing_metadata:
        print("Acquired profiles without a supplied MAT filename: " + ", ".join(missing_metadata))
    if absent:
        print("Named MAT files absent from the input directory: " + ", ".join(absent))
    extras = sorted(available - expected)
    if extras:
        print("Additional MAT files not referenced by metadata: " + ", ".join(extras))
    ready = directory.is_dir() and bool(expected & available)
    print("Partial kinematic QC QC can run." if ready else "No readable VMP input set was found.")
    return ready


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--data-dir",
        type=Path,
        help="override configs/vmp.toml and FAROX_VMP_DATA_DIR for this run",
    )
    parser.add_argument(
        "--preflight",
        action="store_true",
        help="report input coverage without loading profile arrays",
    )
    parser.add_argument(
        "--diagnostic-profile",
        action="append",
        dest="diagnostic_profiles",
        help="profile ID for a detailed diagnostic; repeat for several profiles",
    )
    parser.add_argument(
        "--no-detailed-diagnostics",
        action="store_true",
        help="write only the QC table and survey overview",
    )
    args = parser.parse_args()

    directory = args.data_dir.expanduser().resolve() if args.data_dir else vmp_data_dir()
    if args.preflight:
        if not print_preflight(directory):
            raise SystemExit(1)
        return

    if not print_preflight(directory):
        raise SystemExit(1)

    metadata = load_vmp_metadata()
    thresholds = load_qc_thresholds()
    table, loaded = summarize_profiles(metadata, directory=directory, thresholds=thresholds)
    save_table(table, "vmp_profile_qc")

    overview = plot_qc_overview(table, thresholds)
    save_figure("vmp_profile_qc_overview", overview)
    plt.close(overview)

    configured = load_config("vmp")["outputs"]["detailed_profiles"]
    diagnostic_profiles = args.diagnostic_profiles or configured
    if args.no_detailed_diagnostics:
        diagnostic_profiles = []
    for profile_id in diagnostic_profiles:
        if profile_id not in loaded:
            print(f"Skipped detailed diagnostic for unavailable profile: {profile_id}")
            continue
        profile, selection = loaded[profile_id]
        record = table.loc[table["vmp_profile_id"].eq(profile_id)].iloc[0]
        figure = plot_profile_diagnostic(
            profile_id,
            profile,
            selection,
            record,
            thresholds,
        )
        save_figure(f"vmp_profile_qc_{profile_id.lower()}", figure)
        plt.close(figure)

    status_counts = table["qc_status"].value_counts().to_dict()
    print(f"VMP QC status counts: {status_counts}")
    review = table.loc[table["qc_status"].eq("review"), "vmp_profile_id"].tolist()
    if review:
        print("Profiles requiring review: " + ", ".join(review))
    missing = table.loc[table["qc_status"].eq("missing_mat"), "vmp_profile_id"].tolist()
    if missing:
        print("Converted MAT files still required: " + ", ".join(missing))


if __name__ == "__main__":
    main()
