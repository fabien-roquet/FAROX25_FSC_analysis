"""Compare original and expanded VMP samples using only complete sub-MLD windows.

Run assess_vmp_additions.py first. This assessment reads native fast pressure
and time channels to recover the full support of each existing spectral
estimate; it never reruns spectra or modifies the frozen manuscript inputs.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import gsw
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy.io import loadmat

from farox25_analysis.config import load_config
from farox25_analysis.mixed_layer import density_mixed_layer_depth, windows_below_mixed_layer
from farox25_analysis.paths import artifact_dir, project_root, released_input_path
from farox25_analysis.reproduce import validate_inputs
from farox25_analysis.vmp import load_vmp_metadata
from farox25_analysis.vmp_ctd import (
    build_stage4_coverage,
    load_ctd_station_profiles,
    summarize_stage4_profiles,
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


def save(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False)


def summarise(matched, metadata, ctd, inventory, bulk, directory):
    profiles = summarize_profiles(matched)
    stations = summarize_stations(profiles)
    result = {
        "vmp_profile_region_mixing": profiles,
        "vmp_station_region_mixing": stations,
        "vmp_section_region_mixing": summarize_sections(stations),
        "vmp_sampled_region_mixing": summarize_sampled_region(stations),
        "vmp_mixing_requirement_comparison": compare_with_bulk_requirement(stations, bulk),
        "vmp_ts_mixing_bins": summarize_ts_mixing_bins(matched),
        "vmp_ctd_coverage_summary": build_stage4_coverage(
            matched, summarize_stage4_profiles(matched), metadata, inventory
        ),
    }
    for name, frame in result.items():
        frame = frame.copy()
        frame["mixing_depth_scope"] = "complete_spectral_windows_below_density_MLD"
        save(frame, directory / "tables" / f"{name}.csv")
    figure = plot_epsilon_ts_bulk_comparison(
        result["vmp_ts_mixing_bins"], ctd, result["vmp_mixing_requirement_comparison"]
    )
    (directory / "figures").mkdir(parents=True, exist_ok=True)
    path = directory / "figures/fig06_bulk_mixing.png"
    figure.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(figure)
    return result


def plot_shallow_window_screen(matched, ctd, path):
    group = matched[
        matched.vmp_profile_id.eq("VMP019")
        & matched.included_before_mixed_layer_screen
        & matched.vmp_depth_teos10_m.le(60)
    ]
    if group.empty:
        return
    station = ctd[str(group.ctd_station_id.iloc[0])]
    mld = float(group.mixed_layer_depth_m.iloc[0])
    figure, (density_axis, epsilon_axis) = plt.subplots(1, 2, figsize=(10, 5), sharey=True)
    density_axis.plot(station.sigma0_kg_m3, station.depth_m, "o-", color="0.3", ms=4)
    finite = np.isfinite(station.sigma0_kg_m3) & (station.depth_m <= 60)
    limits = station.sigma0_kg_m3[finite]
    density_axis.set_xlim(limits.min() - 0.01, limits.max() + 0.01)
    density_axis.set_xlabel(r"CTD $\sigma_0$ (kg m$^{-3}$)")
    density_axis.set_ylabel("Depth (m)")
    density_axis.set_title("VMP019 paired CTD, 10 m vertical grid")
    for accepted, color, label in [
        (False, "#d55e00", "Window overlaps the mixed layer"),
        (True, "#0072b2", "Complete window below the mixed layer"),
    ]:
        selected = group[group.included_in_stage4_product.eq(accepted)]
        depth = selected.vmp_depth_teos10_m.to_numpy()
        epsilon_axis.errorbar(
            selected.epsilon_qc_w_kg,
            depth,
            yerr=np.vstack(
                [
                    depth - selected.spectral_window_minimum_depth_m,
                    selected.spectral_window_maximum_depth_m - depth,
                ]
            ),
            fmt="o",
            color=color,
            markersize=4,
            capsize=3,
            label=label,
        )
    epsilon_axis.set_xscale("log")
    epsilon_axis.set_xlabel(r"Direct $\epsilon$ (W kg$^{-1}$)")
    epsilon_axis.set_title("Vertical bars: full 8 s pressure support")
    epsilon_axis.legend(frameon=False, fontsize=8, loc="lower right")
    for axis in (density_axis, epsilon_axis):
        axis.axhspan(0, mld, color="0.9", zorder=0)
        axis.axhline(mld, color="black", ls="--", lw=1)
        axis.set_ylim(60, 0)
        axis.grid(alpha=0.2)
    figure.tight_layout()
    figure.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(figure)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--additions-dir", type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--reference-depth-m", type=float, default=10.0)
    parser.add_argument("--density-increment-kg-m3", type=float, default=0.03)
    args = parser.parse_args()
    root = project_root()
    validate_inputs()
    source = args.data_dir.resolve()
    additions = args.additions_dir or root / "outputs/diagnostics/vmp_additions_2026-11-09"
    output = args.output_dir or root / "outputs/diagnostics/vmp_below_mixed_layer_2026-11-09"
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    matched = pd.read_csv(additions / "candidate/tables/vmp_ctd_matched_bins.csv")
    metadata = pd.read_csv(additions / "candidate/tables/vmp_ctd_matchup.csv")
    converted = pd.read_csv(additions / "candidate/tables/converted_profile_inventory.csv")
    ctd, inventory = load_ctd_station_profiles()
    mld_rows = [
        {
            "ctd_station_id": name,
            "section_key": profile.section_key,
            "mixed_layer_depth_m": density_mixed_layer_depth(
                profile.depth_m,
                profile.sigma0_kg_m3,
                reference_depth_m=args.reference_depth_m,
                density_increment_kg_m3=args.density_increment_kg_m3,
            ),
            "reference_depth_m": args.reference_depth_m,
            "density_increment_kg_m3": args.density_increment_kg_m3,
            "profile_source": "supplied_processed_CTD_10m_grid",
        }
        for name, profile in ctd.items()
    ]
    mld = pd.DataFrame(mld_rows)
    save(mld, output / "mixed_layer_depth_by_station.csv")
    mld_by_station = mld.set_index("ctd_station_id").mixed_layer_depth_m
    matched["mixed_layer_depth_m"] = matched.ctd_station_id.map(mld_by_station)
    matched["spectral_window_minimum_depth_m"] = np.nan
    matched["spectral_window_maximum_depth_m"] = np.nan
    checks = []
    native_metadata = metadata.set_index("vmp_profile_id")
    expected_sizes = converted.set_index("mat_file").bytes
    seconds = float(load_config("vmp")["dissipation"]["estimate_length_seconds"])
    for profile_id, group in matched.groupby("vmp_profile_id", sort=False):
        if not group.included_in_stage4_product.any():
            continue
        filename = str(native_metadata.loc[profile_id, "mat_file"])
        path = source / filename
        if path.stat().st_size != int(expected_sizes.loc[filename]):
            raise ValueError(f"MAT recording size differs from assessed inventory: {path}")
        print(f"Recovering full spectral-window support: {profile_id}", flush=True)
        raw = loadmat(path, variable_names=["t_fast", "P_fast", "fs_fast"], simplify_cells=True)
        time = np.asarray(raw["t_fast"], float).reshape(-1)
        pressure = np.asarray(raw["P_fast"], float).reshape(-1)
        frequency = float(raw["fs_fast"])
        count = int(round(seconds * frequency))
        latitude = float(group.latitude_deg_n.iloc[0])
        maximum_error = 0.0
        for index, row in group.iterrows():
            start = round((row.elapsed_time_s - time[0]) * frequency - (count - 1) / 2)
            if start < 0 or start + count > time.size:
                raise ValueError(f"Spectral-window indices exceed raw support: {profile_id}")
            interval = pressure[start : start + count]
            error = abs(float(interval.mean()) - row.pressure_dbar)
            maximum_error = max(maximum_error, error)
            if not np.isfinite(interval).all() or error > 1e-7:
                raise ValueError(f"Cannot reproduce original pressure window: {profile_id}")
            matched.loc[index, "spectral_window_minimum_depth_m"] = -gsw.z_from_p(
                interval.min(), latitude
            )
            matched.loc[index, "spectral_window_maximum_depth_m"] = -gsw.z_from_p(
                interval.max(), latitude
            )
        checks.append(
            {
                "vmp_profile_id": profile_id,
                "window_count": len(group),
                "maximum_mean_pressure_reconstruction_error_dbar": maximum_error,
                "fast_pressure_sha256": hashlib.sha256(pressure.tobytes()).hexdigest(),
                "fast_time_sha256": hashlib.sha256(time.tobytes()).hexdigest(),
            }
        )
    save(pd.DataFrame(checks), output / "window_reconstruction_checks.csv")
    matched["included_before_mixed_layer_screen"] = matched.included_in_stage4_product
    matched["complete_window_below_mixed_layer"] = windows_below_mixed_layer(
        matched.spectral_window_minimum_depth_m,
        matched.spectral_window_maximum_depth_m,
        matched.mixed_layer_depth_m,
    )
    matched["included_in_stage4_product"] &= matched.complete_window_below_mixed_layer
    save(matched, output / "matched_bins_with_mixed_layer_screen.csv")
    plot_shallow_window_screen(matched, ctd, output / "vmp019_mixed_layer_window_screen.png")
    baseline_ids = set(
        pd.read_csv(
            released_input_path("data/intermediate/VMP/vmp_dissipation_profile_summary.csv")
        ).vmp_profile_id
    )
    bulk = pd.read_csv(artifact_dir() / ".work/tables/observed_bulk_mixing_zero_storage.csv")
    summaries = []
    all_results = {}
    for name, subset, meta in [
        (
            "baseline_below_mld",
            matched[matched.vmp_profile_id.isin(baseline_ids)],
            load_vmp_metadata(),
        ),
        ("expanded_below_mld", matched, metadata),
    ]:
        print(f"Computing station summaries and bootstrap intervals: {name}", flush=True)
        result = summarise(subset, meta, ctd, inventory, bulk, output / name)
        all_results[name] = result
        frame = result["vmp_sampled_region_mixing"].copy()
        frame.insert(0, "sample", name)
        summaries.append(frame)
    for name, directory in [("baseline_unmasked", "baseline"), ("expanded_unmasked", "candidate")]:
        frame = pd.read_csv(additions / directory / "tables/vmp_sampled_region_mixing.csv")
        frame.insert(0, "sample", name)
        summaries.append(frame)
    combined = pd.concat(summaries, ignore_index=True)
    save(combined, output / "summary_comparison.csv")
    old = all_results["baseline_below_mld"]["vmp_sampled_region_mixing"].set_index("region")
    new = all_results["expanded_below_mld"]["vmp_sampled_region_mixing"].set_index("region")
    changes = []
    for region in old.index:
        for column in old.select_dtypes(include="number").columns:
            before, after = float(old.loc[region, column]), float(new.loc[region, column])
            changes.append(
                {
                    "region": region,
                    "metric": column,
                    "baseline_below_mld": before,
                    "expanded_below_mld": after,
                    "percent_change": 100 * (after - before) / before if before else np.nan,
                }
            )
    save(pd.DataFrame(changes), output / "addition_effect_below_mixed_layer.csv")
    profile_summary = summarize_stage4_profiles(matched)
    save(profile_summary, output / "profile_coverage_below_mixed_layer.csv")
    with Image.open(root / "reference/figures/fig06_bulk_mixing.png") as picture:
        reference = np.asarray(picture.convert("RGBA"))
    with Image.open(output / "expanded_below_mld/figures/fig06_bulk_mixing.png") as picture:
        candidate = np.asarray(picture.convert("RGBA"))
    provenance = {
        "reference_depth_m": args.reference_depth_m,
        "density_increment_kg_m3": args.density_increment_kg_m3,
        "mld_method_doi": "10.1029/2004JC002378",
        "support_rule": "minimum native depth of entire spectral window > CTD MLD",
        "resolved_ctd_mld_count": int(mld.mixed_layer_depth_m.notna().sum()),
        "ctd_station_count": len(mld),
        "figure06_identical_to_v4": np.array_equal(reference, candidate),
        "spectra_recomputed": False,
        "candidate_matched_input_sha256": hashlib.sha256(
            (additions / "candidate/tables/vmp_ctd_matched_bins.csv").read_bytes()
        ).hexdigest(),
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "mixed_layer_source_sha256": hashlib.sha256(
            (root / "src/farox25_analysis/mixed_layer.py").read_bytes()
        ).hexdigest(),
    }
    (output / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(combined.to_string(index=False), flush=True)
    print(f"Assessment complete: {output}", flush=True)


if __name__ == "__main__":
    main()
