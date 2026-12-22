"""Kinematic and coverage quality control for ODAS-converted VMP profiles."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from .config import load_config
from .vmp import (
    DowncastSelection,
    VMPProfile,
    read_odas_mat,
    resolve_vmp_profile_path,
    select_downcast,
)


@dataclass(frozen=True)
class VMPQCThresholds:
    """Configuration controlling kinematic QC profile review flags."""

    surface_exclusion_dbar: float
    turnaround_exclusion_dbar: float
    minimum_profile_span_dbar: float
    minimum_fall_speed_m_s: float
    maximum_fall_speed_m_s: float
    minimum_speed_in_range_fraction: float
    maximum_abs_pitch_deg: float
    minimum_pitch_in_range_fraction: float
    minimum_finite_core_fraction: float
    minimum_nondecreasing_pressure_fraction: float
    pressure_reversal_tolerance_dbar: float
    partial_water_column_fraction: float


def load_qc_thresholds() -> VMPQCThresholds:
    """Load profile-QC thresholds from ``configs/vmp.toml``."""
    values = load_config("vmp")["qc"]
    return VMPQCThresholds(**values)


def _finite_float(value: object) -> float:
    if pd.isna(value):
        return float("nan")
    return float(value)


def _semicolon(values: list[str]) -> str:
    return ";".join(dict.fromkeys(values))


def _operational_flags(row: pd.Series) -> list[str]:
    text = " ".join(
        str(row.get(name, ""))
        for name in ("vmp_log_notes", "inventory_note")
        if not pd.isna(row.get(name, np.nan))
    ).lower()
    flags: list[str] = []
    if row["vmp_profile_id"] != row["vmp_event_id"] or "split recording" in text:
        flags.append("split_recording")
    if "winch" in text or "cable stopped" in text:
        flags.append("winch_interruption")
    if "hit the bottom" in text:
        flags.append("bottom_contact")
    if "t1 probe broken" in text or "t2633" in text:
        flags.append("thermistor_replacement")
    if "standalone epsilon figure absent" in text:
        flags.append("prior_epsilon_figure_absent")
    return flags


def _time_offset_minutes(ctd_time: object, vmp_time: object) -> float:
    if pd.isna(ctd_time) or pd.isna(vmp_time):
        return float("nan")
    ctd = pd.to_datetime(ctd_time, utc=True)
    vmp = pd.to_datetime(vmp_time, utc=True)
    return float((vmp - ctd).total_seconds() / 60.0)


def _base_record(row: pd.Series, path: Path | None) -> dict[str, Any]:
    preferred_time = row.get("mat_start_time_utc")
    if pd.isna(preferred_time):
        preferred_time = row.get("vmp_log_time_utc")
    return {
        "vmp_profile_id": row["vmp_profile_id"],
        "vmp_event_id": row["vmp_event_id"],
        "section_key": row.get("section_key"),
        "ctd_station_id": row.get("ctd_station_id"),
        "latitude_deg_n": row.get("latitude_deg_n"),
        "longitude_deg_e": row.get("longitude_deg_e"),
        "ctd_time_utc": row.get("ctd_time_utc"),
        "vmp_start_time_utc": preferred_time,
        "ctd_to_vmp_start_minutes": _time_offset_minutes(row.get("ctd_time_utc"), preferred_time),
        "ctd_bottom_depth_m": row.get("ctd_bottom_depth_m"),
        "vmp_target_depth_m": row.get("vmp_target_depth_m"),
        "deployment_status": row["deployment_status"],
        "mat_file": row.get("mat_file"),
        "mat_path": str(path) if path is not None else "",
        "mat_file_exists": bool(path is not None and path.is_file()),
        "source_log_row": row.get("source_log_row"),
        "operational_flags": _semicolon(_operational_flags(row)),
    }


def summarize_profile(
    row: pd.Series,
    *,
    directory: Path,
    thresholds: VMPQCThresholds,
) -> tuple[dict[str, Any], VMPProfile | None, DowncastSelection | None]:
    """Summarize one metadata row and return its loaded profile when available."""
    path = resolve_vmp_profile_path(row.get("mat_file"), directory)
    record = _base_record(row, path)
    empty_metrics: dict[str, Any] = {
        "fs_slow_hz": np.nan,
        "fs_fast_hz": np.nan,
        "slow_sample_count": np.nan,
        "downcast_sample_count": np.nan,
        "downcast_start_elapsed_s": np.nan,
        "downcast_stop_elapsed_s": np.nan,
        "downcast_duration_s": np.nan,
        "downcast_pressure_span_dbar": np.nan,
        "maximum_pressure_dbar": np.nan,
        "bottom_clearance_m_approx": np.nan,
        "sampled_water_column_fraction": np.nan,
        "target_completion_fraction": np.nan,
        "fall_speed_median_m_s": np.nan,
        "fall_speed_p05_m_s": np.nan,
        "fall_speed_p95_m_s": np.nan,
        "fall_speed_in_range_fraction": np.nan,
        "abs_pitch_median_deg": np.nan,
        "abs_pitch_p95_deg": np.nan,
        "pitch_in_range_fraction": np.nan,
        "finite_core_fraction": np.nan,
        "nondecreasing_pressure_fraction": np.nan,
        "kinematic_qc_flags": "",
        "coverage_flags": "",
        "qc_status": "",
        "eligible_for_epsilon_processing": False,
    }
    record.update(empty_metrics)

    if row["deployment_status"] != "acquired":
        record["qc_status"] = "not_acquired"
        record["kinematic_qc_flags"] = row["deployment_status"]
        return record, None, None
    if path is None or not path.is_file():
        record["qc_status"] = "missing_mat"
        record["kinematic_qc_flags"] = "missing_mat"
        return record, None, None

    try:
        profile = read_odas_mat(path)
        selection = select_downcast(
            profile,
            surface_exclusion_dbar=thresholds.surface_exclusion_dbar,
            turnaround_exclusion_dbar=thresholds.turnaround_exclusion_dbar,
        )
    except (OSError, ValueError) as error:
        record["qc_status"] = "unreadable_mat"
        record["kinematic_qc_flags"] = f"unreadable_mat:{error}"
        return record, None, None

    interval = selection.sample_slice
    pressure = profile.pressure_dbar[interval]
    speed = profile.fall_speed_m_s[interval]
    pitch = profile.pitch_deg[interval]
    elapsed = profile.slow_time_s[interval]
    core_finite = np.isfinite(pressure) & np.isfinite(speed) & np.isfinite(pitch)
    finite_fraction = float(np.mean(core_finite))
    valid_speed = np.isfinite(speed)
    valid_pitch = np.isfinite(pitch)
    speed_in_range = (
        (speed >= thresholds.minimum_fall_speed_m_s)
        & (speed <= thresholds.maximum_fall_speed_m_s)
        & valid_speed
    )
    pitch_in_range = (np.abs(pitch) <= thresholds.maximum_abs_pitch_deg) & valid_pitch
    pressure_step = np.diff(pressure)
    nondecreasing = pressure_step >= -thresholds.pressure_reversal_tolerance_dbar

    maximum_pressure = selection.maximum_pressure_dbar
    bottom_depth = _finite_float(row.get("ctd_bottom_depth_m"))
    target_depth = _finite_float(row.get("vmp_target_depth_m"))
    water_column_fraction = maximum_pressure / bottom_depth if bottom_depth > 0 else np.nan
    target_fraction = maximum_pressure / target_depth if target_depth > 0 else np.nan

    kinematic_flags: list[str] = []
    span = float(np.nanmax(pressure) - np.nanmin(pressure))
    speed_median = float(np.nanmedian(speed))
    speed_fraction = float(np.mean(speed_in_range[valid_speed])) if valid_speed.any() else 0.0
    pitch_fraction = float(np.mean(pitch_in_range[valid_pitch])) if valid_pitch.any() else 0.0
    nondecreasing_fraction = float(np.mean(nondecreasing)) if nondecreasing.size else 0.0
    if span < thresholds.minimum_profile_span_dbar:
        kinematic_flags.append("short_profile")
    if speed_median < thresholds.minimum_fall_speed_m_s:
        kinematic_flags.append("slow_fall_speed")
    if speed_median > thresholds.maximum_fall_speed_m_s:
        kinematic_flags.append("fast_fall_speed")
    if speed_fraction < thresholds.minimum_speed_in_range_fraction:
        kinematic_flags.append("variable_fall_speed")
    if pitch_fraction < thresholds.minimum_pitch_in_range_fraction:
        kinematic_flags.append("excessive_pitch")
    if finite_fraction < thresholds.minimum_finite_core_fraction:
        kinematic_flags.append("missing_core_samples")
    if nondecreasing_fraction < thresholds.minimum_nondecreasing_pressure_fraction:
        kinematic_flags.append("pressure_reversals")

    coverage_flags: list[str] = []
    if np.isfinite(water_column_fraction) and (
        water_column_fraction < thresholds.partial_water_column_fraction
    ):
        coverage_flags.append("partial_water_column")

    review_operations = {"split_recording", "winch_interruption", "bottom_contact"}
    operation_flags = set(record["operational_flags"].split(";")) - {""}
    requires_review = bool(kinematic_flags or review_operations & operation_flags)
    record.update(
        {
            "vmp_start_time_utc": profile.start_time_utc.isoformat().replace("+00:00", "Z"),
            "ctd_to_vmp_start_minutes": _time_offset_minutes(
                row.get("ctd_time_utc"), profile.start_time_utc
            ),
            "fs_slow_hz": profile.fs_slow_hz,
            "fs_fast_hz": profile.fs_fast_hz,
            "slow_sample_count": profile.slow_time_s.size,
            "downcast_sample_count": pressure.size,
            "downcast_start_elapsed_s": float(elapsed[0]),
            "downcast_stop_elapsed_s": float(elapsed[-1]),
            "downcast_duration_s": float(elapsed[-1] - elapsed[0]),
            "downcast_pressure_span_dbar": span,
            "maximum_pressure_dbar": maximum_pressure,
            "bottom_clearance_m_approx": bottom_depth - maximum_pressure,
            "sampled_water_column_fraction": water_column_fraction,
            "target_completion_fraction": target_fraction,
            "fall_speed_median_m_s": speed_median,
            "fall_speed_p05_m_s": float(np.nanpercentile(speed, 5)),
            "fall_speed_p95_m_s": float(np.nanpercentile(speed, 95)),
            "fall_speed_in_range_fraction": speed_fraction,
            "abs_pitch_median_deg": float(np.nanmedian(np.abs(pitch))),
            "abs_pitch_p95_deg": float(np.nanpercentile(np.abs(pitch), 95)),
            "pitch_in_range_fraction": pitch_fraction,
            "finite_core_fraction": finite_fraction,
            "nondecreasing_pressure_fraction": nondecreasing_fraction,
            "kinematic_qc_flags": _semicolon(kinematic_flags),
            "coverage_flags": _semicolon(coverage_flags),
            "qc_status": "review" if requires_review else "pass",
            "eligible_for_epsilon_processing": True,
        }
    )
    return record, profile, selection


def summarize_profiles(
    metadata: pd.DataFrame,
    *,
    directory: Path,
    thresholds: VMPQCThresholds | None = None,
) -> tuple[pd.DataFrame, dict[str, tuple[VMPProfile, DowncastSelection]]]:
    """Build the kinematic QC QC table and retain loaded profiles for diagnostics."""
    configured = load_qc_thresholds() if thresholds is None else thresholds
    records: list[dict[str, Any]] = []
    loaded: dict[str, tuple[VMPProfile, DowncastSelection]] = {}
    for _, row in metadata.iterrows():
        record, profile, selection = summarize_profile(
            row,
            directory=directory,
            thresholds=configured,
        )
        records.append(record)
        if profile is not None and selection is not None:
            loaded[str(row["vmp_profile_id"])] = (profile, selection)
    return pd.DataFrame.from_records(records), loaded


def plot_qc_overview(table: pd.DataFrame, thresholds: VMPQCThresholds) -> Figure:
    """Plot survey coverage, descent speed, and kinematic pass fractions."""
    acquired = table[table["deployment_status"].eq("acquired")].reset_index(drop=True)
    x = np.arange(len(acquired))
    status_colors = acquired["qc_status"].map(
        {"pass": "#2878b5", "review": "#df8f44", "missing_mat": "#b8b8b8"}
    )

    figure, axes = plt.subplots(3, 1, figsize=(15, 10), sharex=True)
    coverage, speed, fractions = axes

    coverage.vlines(
        x,
        acquired["maximum_pressure_dbar"],
        acquired["ctd_bottom_depth_m"],
        color="0.82",
        linewidth=2,
        label="Unsampled water column",
    )
    coverage.scatter(
        x,
        acquired["ctd_bottom_depth_m"],
        marker="_",
        s=110,
        color="0.25",
        label="Paired CTD bottom depth",
    )
    coverage.scatter(
        x,
        acquired["maximum_pressure_dbar"],
        s=34,
        c=status_colors,
        edgecolor="white",
        linewidth=0.4,
        label="VMP maximum pressure",
        zorder=3,
    )
    coverage.invert_yaxis()
    coverage.set_ylabel("Pressure / depth (dbar or m)")
    coverage.set_title("VMP sampling coverage and kinematic QC kinematic QC")
    depth_legend = coverage.legend(loc="upper left", ncol=3, fontsize=8)
    coverage.add_artist(depth_legend)
    status_handles = [
        Line2D([], [], marker="o", linestyle="none", color="#2878b5", label="Pass"),
        Line2D([], [], marker="o", linestyle="none", color="#df8f44", label="Review"),
        Line2D([], [], marker="o", linestyle="none", color="#b8b8b8", label="Missing MAT"),
    ]
    coverage.legend(
        handles=status_handles, title="kinematic QC status", loc="upper right", fontsize=8
    )

    valid_speed = acquired["fall_speed_median_m_s"].notna()
    xs = x[valid_speed]
    medians = acquired.loc[valid_speed, "fall_speed_median_m_s"].to_numpy()
    lower = medians - acquired.loc[valid_speed, "fall_speed_p05_m_s"].to_numpy()
    upper = acquired.loc[valid_speed, "fall_speed_p95_m_s"].to_numpy() - medians
    speed.axhspan(
        thresholds.minimum_fall_speed_m_s,
        thresholds.maximum_fall_speed_m_s,
        color="#d8ead2",
        alpha=0.6,
        label="Configured review range",
    )
    speed.errorbar(
        xs,
        medians,
        yerr=np.vstack([lower, upper]),
        fmt="none",
        ecolor="0.45",
        elinewidth=1,
        capsize=2,
    )
    speed.scatter(
        xs,
        medians,
        s=30,
        c=status_colors[valid_speed],
        edgecolor="white",
        linewidth=0.4,
        zorder=3,
    )
    speed.set_ylabel("Fall speed (m s$^{-1}$)")
    speed.legend(loc="upper left", fontsize=8)

    fractions.plot(
        x,
        100 * acquired["fall_speed_in_range_fraction"],
        "o-",
        color="#2878b5",
        markersize=4,
        label="Fall-speed samples in range",
    )
    fractions.plot(
        x,
        100 * acquired["pitch_in_range_fraction"],
        "s-",
        color="#59a14f",
        markersize=4,
        label="Pitch samples in range",
    )
    fractions.axhline(100 * thresholds.minimum_speed_in_range_fraction, color="0.5", ls="--")
    fractions.set_ylim(0, 103)
    fractions.set_ylabel("Samples passing check (%)")
    fractions.legend(loc="lower left", fontsize=8)
    fractions.grid(axis="y", color="0.9")
    fractions.set_xticks(x)
    fractions.set_xticklabels(acquired["vmp_profile_id"], rotation=90, fontsize=8)
    fractions.set_xlabel("VMP profile")

    figure.tight_layout()
    return figure


def plot_profile_diagnostic(
    profile_id: str,
    profile: VMPProfile,
    selection: DowncastSelection,
    record: pd.Series,
    thresholds: VMPQCThresholds,
) -> Figure:
    """Plot pressure, fall speed, and pitch for one selected profile."""
    interval = selection.sample_slice
    pressure = profile.pressure_dbar[interval]
    figure, axes = plt.subplots(1, 3, figsize=(11, 6), sharey=True)
    timeline, speed, pitch = axes

    timeline.plot(profile.slow_time_s / 60, profile.pressure_dbar, color="0.75", lw=0.8)
    timeline.plot(
        profile.slow_time_s[interval] / 60,
        pressure,
        color="#2878b5",
        lw=1.2,
        label="Selected downcast",
    )
    timeline.set_xlabel("Elapsed time (min)")
    timeline.set_ylabel("Pressure (dbar)")
    timeline.legend(loc="lower right", fontsize=8)

    speed.axvspan(
        thresholds.minimum_fall_speed_m_s,
        thresholds.maximum_fall_speed_m_s,
        color="#d8ead2",
        alpha=0.6,
    )
    speed.plot(profile.fall_speed_m_s[interval], pressure, color="#2878b5", lw=0.8)
    speed.set_xlabel("Fall speed (m s$^{-1}$)")

    pitch.axvspan(
        -thresholds.maximum_abs_pitch_deg,
        thresholds.maximum_abs_pitch_deg,
        color="#d8ead2",
        alpha=0.6,
    )
    pitch.plot(profile.pitch_deg[interval], pressure, color="#df8f44", lw=0.8)
    pitch.set_xlabel("Pitch (degrees)")

    timeline.invert_yaxis()
    for axis in axes:
        axis.grid(color="0.9")
    flags = ", ".join(
        value
        for value in (
            str(record.get("kinematic_qc_flags", "")),
            str(record.get("operational_flags", "")),
            str(record.get("coverage_flags", "")),
        )
        if value and value != "nan"
    )
    subtitle = flags.replace(";", ", ") if flags else "no kinematic QC review flags"
    figure.suptitle(f"{profile_id}: {record['qc_status']} — {subtitle}", fontsize=11)
    figure.tight_layout()
    return figure
