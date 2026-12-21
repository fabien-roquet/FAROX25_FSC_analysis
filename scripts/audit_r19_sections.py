"""Read-only R19 geometry audit; optional isolated seabed/label candidates.

Never calls annual processing, edits stages or replaces production products.
"""

import argparse
import hashlib
import json
import os
import shutil

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from scipy.interpolate import interp1d

from farox25_analysis.enatl_sections import load_cache
from farox25_analysis.manuscript.registry import OBS_SETUP
from farox25_analysis.manuscript.runner import run_stages, stage_path
from farox25_analysis.paths import project_root
from farox25_analysis.section_plotting import (
    observed_section_grid,
    station_geometry,
    station_numbers,
)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def protected_files(root):
    paths = [
        root / item["path"]
        for item in json.loads((root / "reference/inputs.json").read_text())["files"]
    ]
    for folder in ("outputs/figures", "outputs/tables"):
        paths.extend((root / folder).glob("*"))
    paths.append(root.parent / "FAROX25_FSC_v4/FAROX25_FSC_manuscript.tex")
    paths.extend((root / "src/farox25_analysis").rglob("*.py"))
    return {str(path): digest(path) for path in paths if path.is_file()}


def mask_summary(field, depth, bottom):
    wet_display = depth[:, None] <= bottom[None, :]
    deepest = np.max(np.where(np.isfinite(field) & wet_display, depth[:, None], -np.inf), axis=0)
    gap = bottom - deepest
    gap = gap[np.isfinite(gap)]
    return {
        "finite_nodes_below_display_bottom_before_plot_mask": int(
            np.sum(np.isfinite(field) & ~wet_display)
        ),
        "missing_nodes_above_display_bottom": int(np.sum(~np.isfinite(field) & wet_display)),
        "median_bottom_minus_deepest_finite_node_m": float(np.median(gap)),
        "maximum_bottom_minus_deepest_finite_node_m": float(np.max(gap)),
    }


def candidate(stage, ns, target, output, model=False, layout_update=False):
    """Run an in-memory presentation variant; leave the source stage intact."""
    output.mkdir(parents=True, exist_ok=True)
    legacy = project_root() / "reference/v4/stages" / f"{stage}.py"
    source = (legacy if legacy.is_file() else stage_path(stage)).read_text()
    seabed = '                color="white",' if model else '            color="white",'
    assert source.count(seabed) == 1
    source = source.replace(seabed, seabed.replace('"white"', '"0.85"'))
    if layout_update:
        source = source.replace('color="0.85",', 'color="0.88", hatch="/",')
        source = source.replace("sharey=True", "sharey=False")
        source = source.replace("save_all_figures(", "r19_save(")
        if model:
            source = source.replace("                1750.0,", "                r19_limits[row],")
            source = source.replace(
                "            image = axis.pcolormesh(",
                '            cmap = r19_lighten(cmap) if variable != "velocity" else cmap\n'
                '            image = axis.pcolormesh(',
            )
        else:
            source = source.replace("            max_depth,", "            r19_limits[row],")
            source = source.replace(
                "        contour = axis.contourf(",
                '        cmap = r19_lighten(cmap) if variable != "absgvel" else cmap\n'
                '        contour = axis.contourf(',
            )
    anchor = (
        '                axis.set_xlabel("Distance from western end (km)", fontsize=11)'
        if model
        else '            axis.set_xlabel("Distance from western end (km)", fontsize=11)'
    )
    assert source.count(anchor) == 1
    indent = "                " if model else "            "
    x = "distance" if model else "x"
    extra = f"""
{indent}for label, position, align in (
{indent}    ("Faroe", float({x}[0]) + 2, "left"),
{indent}    ("Shetland", float({x}[-1]) - 2, "right"),
{indent}):
{indent}    axis.text(position, 0.04, label,
{indent}              transform=axis.get_xaxis_transform(),
{indent}              ha=align, va="bottom", fontsize=10,
{indent}              color="0.15", zorder=12)
"""
    source = source.replace(anchor, anchor + extra)
    panel = (
        "enatl60_farox_exact_section_annual_means.png"
        if model
        else "observed_synoptic_hydrography_velocity_sections.png"
    )
    os.environ["FAROX_OUTPUT_DIR"] = str(output)
    os.environ["FAROX_BUILD_TARGET"] = target
    os.environ["FAROX_BUILD_PANEL"] = panel
    variant = dict(ns)

    def lighten(cmap):
        rgba = cmap(np.linspace(0, 1, 256))
        rgba[:, :3] = 0.70 * rgba[:, :3] + 0.30
        return ListedColormap(rgba)

    def save_layout(name):
        from farox25_analysis.plotting import save_all_figures

        figure = plt.gcf()
        figure.set_layout_engine(None)
        figure.set_size_inches(13.5, 13.8)
        axes = figure.axes[:12]
        limits = ns["r19_limits"]
        scale = (0.94 - 0.16 - 3 * 0.045) / sum(limits)
        top = 0.94
        model_sections = ns["enatl_exact_sections"]["sections"]
        for row, (section_id, maximum) in enumerate(zip(ns["section_order"], limits)):
            height = scale * maximum
            stations, longitude, _ = station_geometry(ns["combined_datasets"][section_id])
            numbers = station_numbers(ns["combined_datasets"][section_id])
            if model:
                section = model_sections[row]
                stations = interp1d(
                    section["longitude"],
                    section["distance_km"],
                    bounds_error=False,
                    fill_value="extrapolate",
                )(longitude)
            for column in range(3):
                axis = axes[row * 3 + column]
                axis.set_position([0.09 + column * 0.301, top - height, 0.28, height])
                axis.set_ylim(maximum, 0)
                axis.set_yticks(np.arange(0, maximum + 1, 200))
                axis.set_xlim(0, 173)
                axis.tick_params(labelleft=column == 0)
                if row == 0:
                    axis.set_title(axis.get_title(), pad=24)
                for position, number in zip(stations, numbers):
                    axis.text(
                        position,
                        1.018,
                        str(number),
                        fontsize=7,
                        transform=axis.get_xaxis_transform(),
                        ha="center",
                        va="bottom",
                        clip_on=False,
                    )
            top -= height + 0.045
        for column, axis in enumerate(figure.axes[12:]):
            axis.set_position([0.09 + column * 0.301, 0.065, 0.28, 0.018])
        figure.canvas.draw()
        pixels_per_100m = [
            abs(axis.transData.transform((0, 100))[1] - axis.transData.transform((0, 0))[1])
            for axis in axes
        ]
        np.testing.assert_allclose(pixels_per_100m, pixels_per_100m[0], rtol=1e-10)
        (output / f"{target}_layout_checks.json").write_text(
            json.dumps(
                {
                    "row_maximum_depth_m": limits,
                    "pixels_per_100m": pixels_per_100m,
                    "figure_size_inches": [13.5, 13.8],
                    "model_cast_positions": (
                        "longitude mapped to model distance; endpoint extrapolation"
                    ),
                },
                indent=2,
            )
            + "\n"
        )
        return save_all_figures(name)

    variant.update(r19_save=save_layout, r19_lighten=lighten)
    with plt.rc_context({"hatch.linewidth": 0.35}):
        exec(compile(source, f"<R19 candidate: {stage}>", "exec"), variant, variant)
    destination = (
        output
        / "figures"
        / ("fig09_model_crosssections.png" if model else "fig03_observed_velocity.png")
    )
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(output / ".work/figures" / panel, destination)
    (output / f"{target}_candidate_stage.py.txt").write_text(source)
    return str(destination)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", action="store_true")
    parser.add_argument("--layout-update", action="store_true")
    args = parser.parse_args()
    root = project_root()
    before = protected_files(root)
    output = root / "outputs/diagnostics/r19_sections_2026-11-13"
    output.mkdir(parents=True, exist_ok=True)
    os.environ["FAROX_OUTPUT_DIR"] = str(output / "prerequisites")
    os.environ["FAROX_BUILD_TARGET"] = "r19_audit"
    os.environ["FAROX_DIAGNOSTICS"] = "0"
    os.environ.pop("FAROX_BUILD_PANEL", None)
    ns = run_stages(OBS_SETUP)
    cache = load_cache()
    rows = []
    for name, ds in ns["combined_datasets"].items():
        x, depth, fields, bottom = observed_section_grid(ds, ("theta", "sal", "sigma", "absgvel"))
        for variable, field in fields.items():
            rows.append(
                {
                    "figure": 3,
                    "section": name,
                    "variable": variable,
                    "x_end_km": x[-1],
                    "plot_columns": len(x),
                    "vertical_nodes": len(depth),
                    "minimum_bottom_m": bottom.min(),
                    "maximum_bottom_m": bottom.max(),
                    **mask_summary(field, depth, bottom),
                }
            )
        np.savez(output / f"{name}_observed_display_geometry.npz", x=x, depth=depth, bottom=bottom)
    for section in cache["sections"]:
        name = section["section_id"]
        depth, bottom = cache["native_depth_m"], section["bathymetry_m"]
        thickness = section["native_cell_thickness_m"]
        np.testing.assert_array_equal(np.nansum(thickness, axis=0), bottom)
        for variable in ("temperature", "salinity", "velocity", "sigma0"):
            field = section[f"annual_{variable}_mean"]
            rows.append(
                {
                    "figure": 9,
                    "section": name,
                    "variable": variable,
                    "x_end_km": section["distance_km"][-1],
                    "plot_columns": len(bottom),
                    "vertical_nodes": len(depth),
                    "minimum_bottom_m": bottom.min(),
                    "maximum_bottom_m": bottom.max(),
                    "all_missing_thickness_columns": int(
                        np.sum(~np.isfinite(thickness).any(axis=0))
                    ),
                    "missing_nodes_above_bottom_within_1700m_frame": int(
                        np.sum(
                            ~np.isfinite(field)
                            & (depth[:, None] <= bottom[None, :])
                            & (depth[:, None] <= 1700)
                        )
                    ),
                    **mask_summary(field, depth, bottom),
                }
            )
    pd.DataFrame(rows).to_csv(output / "display_geometry_and_masks.csv", index=False)
    inputs = {p: h for p, h in before.items() if "/data/" in p}
    result = {
        "script_sha256": digest(root / "scripts/audit_r19_sections.py"),
        "reference_manuscript": "FAROX25_FSC_v4/FAROX25_FSC_manuscript.tex",
        "exact_section_cache": str(cache["path"]),
        "model_metadata": cache["metadata"],
        "input_sha256": inputs,
        "annual_processing_run": False,
        "candidates": [],
    }
    if args.candidates:
        # Existing lightweight feature calculations only, isolated from production.
        ns = run_stages(("observations_phase3_diagnostics",), initial=ns)
        folder = root / (
            "outputs/candidates/r19_layout" if args.layout_update else "outputs/candidates/r19"
        )
        ns["enatl_exact_sections"] = cache
        ns["r19_limits"] = [
            float(
                100
                * np.ceil(
                    max(
                        section["bathymetry_m"].max(),
                        observed_section_grid(
                            ns["combined_datasets"][section["section_id"]],
                            ("theta", "sal", "sigma", "absgvel"),
                        )[3].max(),
                    )
                    / 100
                )
            )
            for section in cache["sections"]
        ]
        result["candidates"].append(
            candidate(
                "observations_plot_synoptic_sections",
                ns,
                "fig03",
                folder,
                layout_update=args.layout_update,
            )
        )
        ns["enatl_exact_sections"] = cache
        result["candidates"].append(
            candidate(
                "enatl_plot_exact_sections",
                ns,
                "fig09",
                folder,
                model=True,
                layout_update=args.layout_update,
            )
        )
    after = protected_files(root)
    assert before == after, "Protected production/scientific files changed"
    result["protected_files_unchanged"] = True
    result["protected_file_count"] = len(before)
    (output / "provenance.json").write_text(json.dumps(result, indent=2) + "\n")
    plt.close("all")
    print(output)
    print(
        pd.DataFrame(rows)
        .groupby(["figure", "section"])[
            [
                "missing_nodes_above_display_bottom",
                "finite_nodes_below_display_bottom_before_plot_mask",
            ]
        ]
        .sum()
        .to_string()
    )


if __name__ == "__main__":
    main()
