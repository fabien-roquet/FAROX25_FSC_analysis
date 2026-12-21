"""Assess newly supplied MAT recordings without replacing manuscript-v4 inputs.

Example:
    uv run python scripts/assess_vmp_additions.py --data-dir /path/to/p_and_mat_files

Only the additions and one baseline control recording undergo spectral
processing. Existing recordings reuse the frozen dissipation bins. All
assessment products are written below the selected diagnostic output folder.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from unittest.mock import patch

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy.io import loadmat

from farox25_analysis.paths import artifact_dir, data_path, project_root, released_input_path
from farox25_analysis.report import evaluate
from farox25_analysis.reproduce import input_manifest_path, validate_inputs
from farox25_analysis.vmp import load_vmp_metadata, read_odas_mat
from farox25_analysis.vmp_ctd import (
    attach_vmp_to_ctd,
    build_density_coverage,
    build_stage4_coverage,
    load_ctd_station_profiles,
    summarize_stage4_profiles,
)
from farox25_analysis.vmp_dissipation import (
    estimate_profile_dissipation,
    load_dissipation_settings,
    plot_profile_dissipation,
    summarize_dissipation_profiles,
)
from farox25_analysis.vmp_mixing import (
    compare_with_bulk_requirement,
    plot_epsilon_ts_bulk_comparison,
    summarize_profiles,
    summarize_sampled_region,
    summarize_sections,
    summarize_stations,
    summarize_ts_mixing_bins,
)
from farox25_analysis.vmp_qc import load_qc_thresholds
from farox25_analysis.vmp_qc import summarize_profiles as summarize_qc


def sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_table(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False)


def products(
    bins: pd.DataFrame,
    summary: pd.DataFrame,
    metadata: pd.DataFrame,
    ctd: dict,
    ctd_inventory: pd.DataFrame,
    bulk: pd.DataFrame,
    destination: Path,
) -> dict[str, pd.DataFrame]:
    matched = attach_vmp_to_ctd(bins, summary, metadata, ctd)
    matched_summary = summarize_stage4_profiles(matched)
    profiles = summarize_profiles(matched)
    stations = summarize_stations(profiles)
    result = {
        "vmp_ctd_matched_bins": matched,
        "vmp_ctd_matchup_summary": matched_summary,
        "vmp_ctd_coverage_summary": build_stage4_coverage(
            matched, matched_summary, metadata, ctd_inventory
        ),
        "vmp_ctd_density_coverage": build_density_coverage(matched),
        "vmp_profile_region_mixing": profiles,
        "vmp_station_region_mixing": stations,
        "vmp_section_region_mixing": summarize_sections(stations),
        "vmp_sampled_region_mixing": summarize_sampled_region(stations),
        "vmp_mixing_requirement_comparison": compare_with_bulk_requirement(stations, bulk),
        "vmp_ts_mixing_bins": summarize_ts_mixing_bins(matched),
    }
    for name, frame in result.items():
        write_table(frame, destination / "tables" / f"{name}.csv")
    figure = plot_epsilon_ts_bulk_comparison(
        result["vmp_ts_mixing_bins"], ctd, result["vmp_mixing_requirement_comparison"]
    )
    (destination / "figures").mkdir(parents=True, exist_ok=True)
    figure.savefig(destination / "figures/fig06_bulk_mixing.png", dpi=300, bbox_inches="tight")
    plt.close(figure)
    return result


def compare_tables(
    before: pd.DataFrame, after: pd.DataFrame, keys: list[str], table: str
) -> pd.DataFrame:
    left, right = before.set_index(keys), after.set_index(keys)
    rows = []
    for identity in left.index.intersection(right.index):
        for field in left.select_dtypes(include="number").columns:
            if field not in right:
                continue
            old, new = float(left.loc[identity, field]), float(right.loc[identity, field])
            rows.append(
                {
                    "table": table,
                    "identity": str(identity),
                    "metric": field,
                    "baseline": old,
                    "candidate": new,
                    "difference": new - old,
                    "percent_change": 100 * (new - old) / old if old else np.nan,
                }
            )
    return pd.DataFrame(rows)


def inspect_added_profiles(matched: pd.DataFrame, ctd: dict, ids: list[str], path: Path) -> None:
    figure, axes = plt.subplots(len(ids), 2, figsize=(10, 3.4 * len(ids)), squeeze=False)
    for row, profile_id in enumerate(ids):
        group = matched[matched.vmp_profile_id.eq(profile_id)].sort_values("vmp_depth_teos10_m")
        retained = group[group.included_in_stage4_product]
        station = ctd[str(group.ctd_station_id.iloc[0])]
        density, epsilon = axes[row]
        density.plot(station.sigma0_kg_m3, station.depth_m, color="0.4", lw=1)
        density.scatter(
            retained.ctd_sigma0_kg_m3, retained.vmp_depth_teos10_m, s=10, color="#0072b2"
        )
        density.axvline(27.8, color="black", ls="--", lw=1)
        density.set_xlabel(r"CTD $\sigma_0$ (kg m$^{-3}$)")
        density.set_ylabel("Depth (m)")
        density.set_title(f"{profile_id} / {station.station_id}")
        epsilon.plot(
            group.epsilon_combined_w_kg,
            group.vmp_depth_teos10_m,
            color="0.8",
            lw=1,
            label="Before kinematic screening",
        )
        epsilon.plot(
            retained.epsilon_qc_w_kg,
            retained.vmp_depth_teos10_m,
            color="#0072b2",
            lw=1.2,
            label="Retained",
        )
        epsilon.set_xscale("log")
        epsilon.set_xlabel(r"$\epsilon$ (W kg$^{-1}$)")
        epsilon.set_title("Direct dissipation on CTD-supported depths")
        epsilon.legend(frameon=False, fontsize=8)
        for axis in axes[row]:
            axis.set_ylim(float(station.bottom_depth_m) + 15, 0)
            axis.grid(alpha=0.25)
    figure.tight_layout()
    figure.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(figure)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--profile", action="append", dest="profiles")
    parser.add_argument("--control-profile", default="VMP002")
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--force-processing", action="store_true")
    args = parser.parse_args()
    root = project_root()
    source = args.data_dir.expanduser().resolve()
    output = (
        args.output_dir.expanduser().resolve()
        if args.output_dir
        else root / "outputs/diagnostics/vmp_additions_2026-11-09"
    )
    output.mkdir(parents=True, exist_ok=True)
    validate_inputs()
    ids = args.profiles or ["VMP001", "VMP019", "VMP038"]
    baseline_metadata = load_vmp_metadata()
    metadata = baseline_metadata.copy()
    baseline_bins = pd.read_csv(
        released_input_path("data/intermediate/VMP/vmp_dissipation_bins.csv")
    )
    baseline_summary = pd.read_csv(
        released_input_path("data/intermediate/VMP/vmp_dissipation_profile_summary.csv")
    )
    if set(ids) & set(baseline_summary.vmp_profile_id):
        raise ValueError("Additions must not replace a recording already in the frozen inputs.")
    for profile_id in ids:
        selected = metadata.vmp_profile_id.eq(profile_id)
        if (
            selected.sum() != 1
            or not metadata.loc[selected, "deployment_status"].eq("acquired").all()
        ):
            raise ValueError(f"No unique acquired metadata entry for {profile_id}")
        filename = profile_id.lower() + ".mat"
        profile = read_odas_mat(source / filename, include_fast=True)
        metadata.loc[selected, "mat_file"] = filename
        metadata.loc[selected, "mat_start_time_utc"] = profile.start_time_utc.isoformat()
        metadata.loc[selected, "mat_max_pressure_dbar"] = float(np.nanmax(profile.pressure_dbar))
        metadata.loc[selected, "inventory_note"] = "MAT conversion supplied 2026-11-09; assessment"
    write_table(metadata, output / "candidate/tables/vmp_ctd_matchup.csv")

    processing_ids = ids + [args.control_profile]
    records = []
    control_setup = str(
        loadmat(
            source / (args.control_profile.lower() + ".mat"),
            variable_names=["setupfilestr"],
            simplify_cells=True,
        )["setupfilestr"]
    )
    for profile_id in processing_ids:
        path = source / (profile_id.lower() + ".mat")
        embedded = loadmat(
            path, variable_names=["setupfilestr", "odas_version"], simplify_cells=True
        )
        if str(embedded["setupfilestr"]) != control_setup:
            raise ValueError(f"Embedded conversion setup differs from control: {path}")
        records.append(
            {
                "vmp_profile_id": profile_id,
                "mat_file": path.name,
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
                "odas_version": float(embedded["odas_version"]),
                "setup_sha256": hashlib.sha256(control_setup.encode()).hexdigest(),
            }
        )
    fingerprints = {
        "recordings": records,
        "vmp_config_sha256": sha256(root / "configs/vmp.toml"),
        "processing_source_sha256": {
            name: sha256(root / "src/farox25_analysis" / name)
            for name in ("vmp.py", "vmp_qc.py", "vmp_dissipation.py")
        },
        "metadata_sha256": sha256(data_path("VMP/vmp_ctd_matchup.csv")),
    }
    signature = hashlib.sha256(json.dumps(fingerprints, sort_keys=True).encode()).hexdigest()
    processing_dir = output / "processing"
    processing_dir.mkdir(exist_ok=True)
    signature_file = processing_dir / "signature.json"
    cached = (
        not args.force_processing
        and signature_file.is_file()
        and json.loads(signature_file.read_text()).get("signature") == signature
    )
    if cached:
        print("Reusing checksummed spectral-processing assessment cache.", flush=True)
        bins = pd.read_csv(processing_dir / "vmp_dissipation_bins.csv")
    else:
        qc, loaded = summarize_qc(
            metadata[metadata.vmp_profile_id.isin(processing_ids)],
            directory=source,
            thresholds=load_qc_thresholds(),
        )
        write_table(qc, processing_dir / "vmp_profile_qc.csv")
        indexed = qc.set_index("vmp_profile_id", drop=False)
        chunks = []
        for profile_id in processing_ids:
            profile, selection = loaded[profile_id]
            print(f"Spectral processing: {profile_id}", flush=True)
            chunks.append(
                estimate_profile_dissipation(
                    indexed.loc[profile_id],
                    profile,
                    selection,
                    settings=load_dissipation_settings(),
                )
            )
        bins = pd.concat(chunks, ignore_index=True)
        write_table(bins, processing_dir / "vmp_dissipation_bins.csv")
        signature_file.write_text(json.dumps({"signature": signature}, indent=2) + "\n")

    control = bins[bins.vmp_profile_id.eq(args.control_profile)].set_index("bin_number")
    frozen_control = baseline_bins[baseline_bins.vmp_profile_id.eq(args.control_profile)].set_index(
        "bin_number"
    )
    np.testing.assert_array_equal(control.index, frozen_control.index)
    for field in ["epsilon_qc_w_kg", "epsilon_combined_w_kg", "pressure_dbar"]:
        np.testing.assert_allclose(
            control[field], frozen_control[field], rtol=1e-10, atol=0, equal_nan=True
        )
    np.testing.assert_array_equal(
        control.included_in_stage3_product, frozen_control.included_in_stage3_product
    )
    print("Control recording reproduces the frozen spectra-derived estimates.", flush=True)
    additions = bins[bins.vmp_profile_id.isin(ids)].copy()
    added_summary = summarize_dissipation_profiles(additions)
    write_table(added_summary, processing_dir / "vmp_dissipation_profile_summary.csv")
    candidate_bins = pd.concat([baseline_bins, additions], ignore_index=True)
    candidate_summary = pd.concat([baseline_summary, added_summary], ignore_index=True)
    # Keep the original inventory order, as in a complete upstream run. A
    # fixed Monte Carlo seed also needs a fixed ordering of resampled stations.
    recording_order = {name: rank for rank, name in enumerate(metadata.vmp_profile_id)}
    candidate_bins = (
        candidate_bins.assign(_recording_order=candidate_bins.vmp_profile_id.map(recording_order))
        .sort_values(["_recording_order", "bin_number"], kind="stable")
        .drop(columns="_recording_order")
        .reset_index(drop=True)
    )
    candidate_summary = (
        candidate_summary.assign(
            _recording_order=candidate_summary.vmp_profile_id.map(recording_order)
        )
        .sort_values("_recording_order", kind="stable")
        .drop(columns="_recording_order")
        .reset_index(drop=True)
    )
    write_table(candidate_bins, output / "candidate/tables/vmp_dissipation_bins.csv")
    write_table(candidate_summary, output / "candidate/tables/vmp_dissipation_profile_summary.csv")
    work = artifact_dir() / ".work/tables"
    bulk = pd.read_csv(work / "observed_bulk_mixing_zero_storage.csv")
    ctd, ctd_inventory = load_ctd_station_profiles()
    print("Recomputing baseline CTD association, station bootstrap and Figure 6.", flush=True)
    before = products(
        baseline_bins,
        baseline_summary,
        baseline_metadata,
        ctd,
        ctd_inventory,
        bulk,
        output / "baseline",
    )
    expected = pd.read_csv(work / "vmp_sampled_region_mixing.csv")
    numeric = expected.select_dtypes(include="number").columns
    np.testing.assert_allclose(
        before["vmp_sampled_region_mixing"][numeric],
        expected[numeric],
        rtol=1e-10,
        atol=0,
        equal_nan=True,
    )
    print("Baseline mixing estimates and bootstrap intervals match v4.", flush=True)
    print("Recomputing candidate summaries and Figure 6 with the additions.", flush=True)
    after = products(
        candidate_bins, candidate_summary, metadata, ctd, ctd_inventory, bulk, output / "candidate"
    )
    changes = []
    for name, keys in [
        ("vmp_ctd_coverage_summary", ["section_key"]),
        ("vmp_sampled_region_mixing", ["region"]),
        ("vmp_section_region_mixing", ["section_key", "region"]),
        ("vmp_mixing_requirement_comparison", ["reach"]),
    ]:
        changes.append(compare_tables(before[name], after[name], keys, name))
    write_table(pd.concat(changes, ignore_index=True), output / "comparison.csv")
    added_matched = after["vmp_ctd_matched_bins"]
    added_matched = added_matched[added_matched.vmp_profile_id.isin(ids)]
    assessment = after["vmp_ctd_matchup_summary"]
    assessment = assessment[assessment.vmp_profile_id.isin(ids)].copy()
    for profile_id in ids:
        group = added_matched[added_matched.vmp_profile_id.eq(profile_id)]
        accepted = group[group.included_in_stage4_product]
        assessment.loc[assessment.vmp_profile_id.eq(profile_id), "pycnocline_band_bin_count"] = (
            accepted.depth_minus_sigma0_27_8_interface_m.abs().le(50).sum()
        )
    write_table(assessment, output / "added_profile_assessment.csv")
    checks = json.loads((root / "reference/number_checks.json").read_text())
    check_rows = []

    def candidate_table_path(filename: str) -> Path:
        candidate = output / "candidate/tables" / filename
        return candidate if candidate.is_file() else work / filename

    for check in checks:
        baseline_value = evaluate(check["source"])
        with patch("farox25_analysis.report.table_path", candidate_table_path):
            candidate_value = evaluate(check["source"])
        baseline_display = format(baseline_value, check["format"])
        candidate_display = format(candidate_value, check["format"])
        if baseline_display != check["expected"]:
            raise ValueError(f"Baseline manuscript number already differs: {check['id']}")
        check_rows.append(
            {
                "quantity": check["id"],
                "manuscript_location": check["location"],
                "baseline_value": baseline_value,
                "candidate_value": candidate_value,
                "baseline_display": baseline_display,
                "candidate_display": candidate_display,
                "display_changed": baseline_display != candidate_display,
            }
        )
    number_comparison = pd.DataFrame(check_rows)
    write_table(number_comparison, output / "manuscript_number_comparison.csv")
    write_table(
        number_comparison[number_comparison.display_changed],
        output / "manuscript_numbers_requiring_revision.csv",
    )
    diagnostic_dir = output / "figures"
    diagnostic_dir.mkdir(exist_ok=True)
    inspect_added_profiles(added_matched, ctd, ids, diagnostic_dir / "new_profiles_ctd_epsilon.png")
    for profile_id in ids:
        figure = plot_profile_dissipation(profile_id, additions)
        figure.savefig(diagnostic_dir / f"spectra_summary_{profile_id.lower()}.png", dpi=180)
        plt.close(figure)
    input_inventory = pd.read_csv(data_path("VMP/converted_profile_inventory.csv"))
    additions_inventory = pd.DataFrame(records)
    additions_inventory = additions_inventory[additions_inventory.vmp_profile_id.isin(ids)]
    write_table(
        pd.concat(
            [input_inventory, additions_inventory[input_inventory.columns]], ignore_index=True
        ),
        output / "candidate/tables/converted_profile_inventory.csv",
    )
    figure_arrays = {}
    for name, path in {
        "baseline": output / "baseline/figures/fig06_bulk_mixing.png",
        "candidate": output / "candidate/figures/fig06_bulk_mixing.png",
        "v4": root / "reference/figures/fig06_bulk_mixing.png",
    }.items():
        with Image.open(path) as picture:
            figure_arrays[name] = np.asarray(picture.convert("RGBA"))
    figure_comparison = {
        "baseline_matches_v4": np.array_equal(figure_arrays["baseline"], figure_arrays["v4"]),
        "candidate_matches_baseline": np.array_equal(
            figure_arrays["baseline"], figure_arrays["candidate"]
        ),
    }
    fingerprints.update(
        signature=signature,
        added_profiles=ids,
        control_profile=args.control_profile,
        baseline_control_reproduced=True,
        baseline_mixing_reproduced=True,
        candidate_recordings=len(candidate_summary),
        frozen_input_manifest_sha256=sha256(input_manifest_path()),
        bulk_requirement_sha256=sha256(
            work / "observed_bulk_mixing_zero_storage.csv"
        ),
        script_sha256=sha256(Path(__file__)),
        manuscript_check_count=len(number_comparison),
        manuscript_displayed_numbers_changed=int(number_comparison.display_changed.sum()),
        figure06_pixel_comparison=figure_comparison,
    )
    (output / "provenance.json").write_text(json.dumps(fingerprints, indent=2) + "\n")
    print(f"Assessment complete: {output}", flush=True)
    print(assessment.to_string(index=False), flush=True)
    print(after["vmp_sampled_region_mixing"].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
