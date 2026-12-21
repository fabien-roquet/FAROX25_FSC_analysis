"""Exact-section model comparisons and daily control-volume inventory."""

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from farox25_analysis.config import load_config


PERCENTILE_LOW = 10
PERCENTILE_HIGH = 90
OBSERVED_SIGMA_THRESH = float(load_config("observations")["analysis"]["sigma0_threshold_kg_m3"])


def _summary(values):
    values = np.asarray(values, float)
    return (
        float(np.nanmedian(values)),
        float(np.nanpercentile(values, PERCENTILE_LOW)),
        float(np.nanpercentile(values, PERCENTILE_HIGH)),
    )


def _section_axis_positions():
    upstream = 0.5 * (np.asarray(A, float) + np.asarray(B, float))
    downstream = 0.5 * (np.asarray(C, float) + np.asarray(D, float))
    latitude = 0.5 * (upstream[1] + downstream[1])
    scale = np.asarray([111.32 * np.cos(np.deg2rad(latitude)), 111.32])
    axis_vector = (downstream - upstream) * scale
    axis_unit = axis_vector / np.hypot(*axis_vector)
    positions = []
    for section in enatl_exact_sections["sections"]:
        centroid = np.asarray([np.nanmean(section["longitude"]), np.nanmean(section["latitude"])])
        positions.append(float(np.dot((centroid - upstream) * scale, axis_unit)))
    return np.asarray(positions)


def _observed_dense_thickness(section_id):
    dataset = combined_datasets[section_id]
    distance = np.asarray(dataset["distance"].values, float)
    stations = np.asarray(dataset.attrs.get("stations", []), float)
    if stations.size:
        keep = (distance >= np.nanmin(stations)) & (distance <= np.nanmax(stations))
    else:
        keep = np.isfinite(distance)
    sigma0 = np.asarray(dataset["sigma"].values[:, keep], float)
    depth = np.asarray(dataset["depth"].values, float)
    cell_height = np.abs(np.gradient(depth))[:, None]
    valid_column = np.any(np.isfinite(sigma0), axis=0)
    thickness = np.nansum(np.where(sigma0 >= OBSERVED_SIGMA_THRESH, cell_height, np.nan), axis=0)
    thickness[~valid_column] = np.nan
    return float(np.nanmedian(thickness))


def _model_errorbar(
    axis, x, median, low, high, *, color, label=None, marker="o"
):
    """Plot an annual daily distribution at the four exact section locations."""
    return axis.errorbar(
        x,
        median,
        yerr=np.vstack((median - low, high - median)),
        fmt=f"{marker}-",
        markersize=6,
        color=color,
        markeredgecolor="white",
        markeredgewidth=0.65,
        linewidth=2.1,
        capsize=4,
        zorder=5,
        label=label,
    )


fig, axes = plt.subplots(2, 2, figsize=(14.8, 9.8))
ax_thickness, ax_transport, ax_u, ax_volume = axes.ravel()

section_positions = _section_axis_positions()
exact_sections = enatl_exact_sections["sections"]
section_ids = [section["section_id"] for section in exact_sections]
short_label_by_id = {
    "FSC_North": "FSC N",
    "FSC_NF": "N–F",
    "FSC_Center": "FSC C",
    "FSC_South": "FSC S",
}
section_short_labels = [short_label_by_id[section_id] for section_id in section_ids]
if not np.all(np.diff(section_positions) > 0):
    raise ValueError("Exact FAROX25 sections are not ordered downstream.")

thickness_summaries = np.asarray(
    [
        _summary(np.nanmedian(section["daily_dense_layer_thickness_m"], axis=1))
        for section in exact_sections
    ]
)
thickness_median, thickness_low, thickness_high = thickness_summaries.T
_model_errorbar(
    ax_thickness,
    section_positions,
    thickness_median,
    thickness_low,
    thickness_high,
    color="#006D6F",
    label="eNATL60 annual median and daily 10th–90th percentiles",
)
observed_thickness = np.asarray(
    [_observed_dense_thickness(section_id) for section_id in section_ids]
)
ax_thickness.scatter(
    section_positions,
    observed_thickness,
    marker="o",
    s=38,
    facecolor="white",
    edgecolor="#006D6F",
    linewidth=1.4,
    zorder=7,
    label="FAROX25 snapshot",
)
ax_thickness.set_ylabel("Dense-layer thickness (m)", fontsize=12)
ax_thickness.set_title("Exact-section dense-layer thickness", fontsize=13)
ax_thickness.legend(frameon=False, fontsize=9.5, loc="best")

transport_specs = (
    (
        "positive_transport_sv",
        "northward",
        "#D55E00",
        "Northward",
    ),
    (
        "negative_transport_sv",
        "southward",
        "#0072B2",
        "Southward",
    ),
    (
        "net_transport_sv",
        "net",
        "#222222",
        "Net",
    ),
)
observed_rows = transport_components.set_index("section_id").loc[section_ids]
component_offsets_km = (-5.0, 0.0, 5.0)
model_observation_offset_km = 1.3
for component_index, (
    exact_key,
    observed_key,
    color,
    label,
) in enumerate(transport_specs):
    summaries = np.asarray(
        [_summary(section[f"daily_dense_{exact_key}"]) for section in exact_sections]
    )
    median, low, high = summaries.T
    component_positions = section_positions + component_offsets_km[component_index]
    model_positions = component_positions - model_observation_offset_km
    observed_positions = component_positions + model_observation_offset_km
    _model_errorbar(
        ax_transport,
        model_positions,
        median,
        low,
        high,
        color=color,
    )
    observed_values = observed_rows[f"dense_{observed_key}_Sv"].to_numpy(float)
    observed_errors = observed_rows[f"dense_{observed_key}_uncertainty_Sv"].to_numpy(float)
    ax_transport.errorbar(
        observed_positions,
        observed_values,
        yerr=observed_errors,
        fmt="o",
        markersize=6,
        markerfacecolor="white",
        markeredgecolor=color,
        markeredgewidth=1.2,
        ecolor=color,
        capsize=3,
        linestyle="none",
        zorder=7,
    )
ax_transport.axhline(0, color="0.4", linewidth=0.8)
ax_transport.set_ylabel("Dense-layer transport (Sv)", fontsize=12)
ax_transport.set_title("Exact-section directional and net transport", fontsize=13)
transport_handles = [
    plt.Line2D([], [], color=color, linewidth=2.0, label=label)
    for _, _, color, label in transport_specs
]
transport_handles.extend(
    [
        plt.Line2D(
            [],
            [],
            marker="o",
            color="0.35",
            linestyle="-",
            label="eNATL60 annual median (10th–90th percentiles)",
        ),
        plt.Line2D(
            [],
            [],
            marker="o",
            markerfacecolor="white",
            markeredgecolor="0.35",
            color="none",
            linestyle="none",
            label="FAROX25",
        ),
    ]
)
ax_transport.legend(handles=transport_handles, frameon=False, fontsize=9, ncol=2)

u_summaries = np.asarray(
    [_summary(section["daily_dense_unidirectionality"]) for section in exact_sections]
)
u_median, u_low, u_high = u_summaries.T
_model_errorbar(
    ax_u,
    section_positions,
    u_median,
    u_low,
    u_high,
    color="#B57700",
    label="eNATL60 annual median and daily 10th–90th percentiles",
)
ax_u.scatter(
    section_positions,
    observed_rows["dense_unidirectionality"].to_numpy(float),
    marker="o",
    s=38,
    facecolor="white",
    edgecolor="#B57700",
    linewidth=1.4,
    zorder=7,
    label="FAROX25 snapshot",
)
ax_u.set_ylim(0, 1)
from farox25_analysis.paths import baseline_v4_enabled

if not baseline_v4_enabled():
    for index, (position, value) in enumerate(zip(
        section_positions, observed_rows["dense_unidirectionality"].to_numpy(float), strict=True
    )):
        last = index == len(section_positions) - 1
        below = index == 2
        ax_u.annotate(
            f"{value:.2f}", (position, value),
            xytext=(-8 if last else 8, -8 if below else 8), textcoords="offset points",
            ha="right" if last else "left", va="top" if below else "bottom", fontsize=10,
            color="0.15", zorder=9,
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.9, "pad": 0.8},
        )
ax_u.set_ylabel("Unidirectionality index, $U$", fontsize=12)
ax_u.set_title("Exact-section directional coherence", fontsize=13)
ax_u.text(
    0.99,
    0.04,
    "$U=0$: compensated   $U=1$: unidirectional",
    transform=ax_u.transAxes,
    ha="right",
    va="bottom",
    fontsize=9.5,
    color="0.35",
)
ax_u.legend(frameon=False, fontsize=9.5, loc="upper left")

for axis in (ax_thickness, ax_transport, ax_u):
    axis.set_xticks(
        section_positions,
        [
            f"{label}\n{position:.0f} km"
            for label, position in zip(section_short_labels, section_positions)
        ],
    )
    axis.set_xlim(section_positions[0] - 12, section_positions[-1] + 12)
    axis.set_xlabel("Exact FAROX25 section and downstream distance", fontsize=11.5)
    axis.tick_params(labelsize=10.5)

volume_dates = pd.to_datetime(cached_dates if "cached_dates" in globals() else all_dates)
dense_volume_km3 = np.asarray(V, float) / 1e9
ax_volume.plot(
    volume_dates,
    dense_volume_km3,
    color="#6A51A3",
    linewidth=1.3,
    alpha=0.85,
    label="True model daily volume",
)
if duacs_proxy_available:
    duacs_volume = duacs_proxy_daily["duacs_dense_volume_km3"].to_numpy(float)
    ax_volume.plot(
        duacs_dates,
        duacs_volume,
        color="#009E73",
        linewidth=1.3,
        alpha=0.85,
        label="DUACS-ADT daily proxy",
    )
ax_volume.set_ylabel("Dense-layer volume (km$^3$)", fontsize=12)
ax_volume.set_title("Daily true-model and DUACS-ADT control-volume inventory", fontsize=13)
ax_volume.xaxis.set_major_locator(mdates.MonthLocator(interval=2))
ax_volume.xaxis.set_major_formatter(mdates.DateFormatter("%b\n%Y"))
ax_volume.legend(frameon=False, fontsize=9.5, ncol=2)
ax_volume.tick_params(labelsize=10.5)

for label, axis in zip(("a", "b", "c", "d"), axes.ravel()):
    axis.text(
        -0.06,
        1.035,
        label,
        transform=axis.transAxes,
        ha="center",
        va="center",
        fontsize=16,
        fontweight="bold",
        clip_on=False,
    )
    axis.grid(alpha=0.25)

fig.suptitle(
    rf"eNATL60 $\sigma_0 \geq {SIGMA_THRESH:.3f}$ kg m$^{{-3}}$ and FAROX25 "
    rf"$\sigma_0 \geq {OBSERVED_SIGMA_THRESH:.1f}$ kg m$^{{-3}}$",
    fontsize=15,
)
fig.tight_layout(rect=(0, 0, 1, 0.955))
save_all_figures("enatl60_along_channel_diagnostics")
plt.show()
