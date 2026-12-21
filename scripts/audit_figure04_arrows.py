"""Check Figure 4 cast vectors, support, sign and reference-arrow scaling."""

import json
import os

import matplotlib

matplotlib.use("Agg")
import numpy as np
import pandas as pd

from farox25_analysis.manuscript.registry import FIGURE_TARGETS
from farox25_analysis.manuscript.runner import run_stages
from farox25_analysis.paths import artifact_dir


def main():
    output = artifact_dir() / "diagnostics/a7_a10_figure_updates_2026-11-13"
    output.mkdir(parents=True, exist_ok=True)
    os.environ["FAROX_OUTPUT_DIR"] = str(output / "prerequisites")
    os.environ["FAROX_BUILD_TARGET"] = "fig04"
    os.environ["FAROX_DIAGNOSTICS"] = "0"
    # Suppress rendering: inspect the actual production artists/data directly.
    os.environ.pop("FAROX_BUILD_PANEL", None)
    ns = run_stages(FIGURE_TARGETS["fig04"].stages)
    table = pd.DataFrame(ns["arrow_rows"])
    np.testing.assert_allclose(np.hypot(table.normal_east, table.normal_north), 1)
    np.testing.assert_allclose(
        table.east_velocity_m_s**2 + table.north_velocity_m_s**2,
        table.section_normal_velocity_m_s**2,
    )
    for name, part in table.groupby("section_id"):
        assert np.all(np.diff(part.longitude) > 0), name
        assert (part.normal_north > 0).all(), name
        assert len(part) == len(ns["combined_datasets"][name].attrs["stations"])
    key_component = float(ns["velocity_key"].U)
    np.testing.assert_allclose(key_component * np.cos(np.deg2rad(61.2)), 0.2)
    # Re-evaluate the former implementation independently: no velocity change.
    for name, part in table.groupby("section_id", sort=False):
        ds = ns["combined_datasets"][name]
        rows = ds.absgvel.values[(ds.depth.values >= 0) & (ds.depth.values <= 100)]
        sampled = []
        for row in rows:
            valid = np.isfinite(row) & np.isfinite(ds.distance.values)
            sampled.append(
                np.interp(
                    part.distance_from_west_km,
                    ds.distance.values[valid],
                    row[valid],
                    left=np.nan,
                    right=np.nan,
                )
                if valid.sum() >= 2
                else np.full(len(part), np.nan)
            )
        np.testing.assert_array_equal(
            np.nanmean(sampled, axis=0) / 100, part.section_normal_velocity_m_s.to_numpy()
        )
        support = np.isfinite(sampled)
        depths = ds.depth.values[(ds.depth.values >= 0) & (ds.depth.values <= 100)]
        table.loc[part.index, "valid_upper_layer_level_count"] = support.sum(axis=0)
        table.loc[part.index, "shallowest_supported_depth_m"] = np.min(
            np.where(support, depths[:, None], np.inf), axis=0
        )
        table.loc[part.index, "deepest_supported_depth_m"] = np.max(
            np.where(support, depths[:, None], -np.inf), axis=0
        )
    table.to_csv(output / "figure04_cast_vectors.csv", index=False)
    summary = {
        "cast_count": len(table),
        "finite_vector_count": int(np.isfinite(table.section_normal_velocity_m_s).sum()),
        "section_cast_counts": table.groupby("section_id").size().to_dict(),
        "minimum_valid_levels_per_cast": int(table.valid_upper_layer_level_count.min()),
        "maximum_valid_levels_per_cast": int(table.valid_upper_layer_level_count.max()),
        "normal_orientation": "left of west-to-east track; positive has northward component",
        "averaging": "mean valid interpolated levels from 0 to 100 m, cm/s divided by 100",
        "not_full_horizontal_velocity": True,
        "arrow_velocity_values_unchanged": True,
        "reference_speed_m_s": 0.2,
        "key_eastward_component": key_component,
        "reference_latitude_degrees_north": 61.2,
        "old_key_length_multiplicative_correction": key_component / 0.2,
    }
    (output / "figure04_arrow_checks.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
