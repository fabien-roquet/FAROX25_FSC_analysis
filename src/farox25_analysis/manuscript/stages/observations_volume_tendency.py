"""Standalone FAROX25 analysis stage."""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import pandas as pd
import matplotlib.dates as mdates

# ==========================================================
# TOGGLES: which uncertainty bands to plot?
# ==========================================================
SHOW_ALT_ERR_BAND      = False   # σ from altimetry-only
SHOW_CALIBRATION_ERR_BAND = False  # native-cast block-bootstrap calibration
SHOW_COMBINED_ERR_BAND = False   # sqrt(alt² + calibration²)

# Toggle whether to plot the total (union of all areas)
# (must be consistent with your volume code)
# SHOW_TOTAL_VOLUME should already exist; if not, define it:
try:
    SHOW_TOTAL_VOLUME
except NameError:
    SHOW_TOTAL_VOLUME = False

cruise_start = "2025-07-04"
cruise_end   = "2025-07-09"

cruise_start_dt = pd.to_datetime(cruise_start)
cruise_end_dt   = pd.to_datetime(cruise_end)

# ==========================================================
# 0) DEFINE SECTION START/END DATES (explicit)
# ==========================================================
section_start = {
    "FSC_North":  "2025-07-04",
    "FSC_NF":     "2025-07-06",
    "FSC_Center": "2025-07-07",
    "FSC_South":  "2025-07-08",
}

section_end = {
    "FSC_North":  "2025-07-05",
    "FSC_NF":     "2025-07-07",
    "FSC_Center": "2025-07-08",
    "FSC_South":  "2025-07-09",
}

# ==========================================================
# 0a) AREA SAMPLING WINDOWS (per your rule)
#      first day of upstream transect,
#      last day of downstream transect
# ==========================================================
area_sample_window = {}

for name in area_names:
    # name like "FSC_North → FSC_NF"
    up, dn = [s.strip() for s in name.split("→")]

    if up not in section_start or dn not in section_end:
        # fallback if something unexpected
        t0 = time_vec[0]
        t1 = time_vec[-1]
    else:
        t0 = pd.to_datetime(section_start[up])
        t1 = pd.to_datetime(section_end[dn])

    area_sample_window[name] = (t0, t1)

# ==========================================================
# 0b) PRETTY LABELS FOR AREAS
# ==========================================================
AREA_LABELS = {}
for name in area_names:
    up, dn = [s.strip() for s in name.split("→")]
    AREA_LABELS[name] = reach_label(up, dn)

# ==========================================================
# 1) PREP: allocate dV/dt arrays (m³/s)
# (requires point and bootstrap volume series plus ADT mapping uncertainty)
# ==========================================================
Nt = len(time_vec)

dVdt_area           = {name: np.full(Nt, np.nan) for name in area_names}
Sig_dVdt_alt_area   = {name: np.full(Nt, np.nan) for name in area_names}
Sig_dVdt_calibration_area = {name: np.full(Nt, np.nan) for name in area_names}
Sig_dVdt_tot_area   = {name: np.full(Nt, np.nan) for name in area_names}

dVdt_total          = np.full(Nt, np.nan)
Sig_dVdt_alt_total  = np.full(Nt, np.nan)
Sig_dVdt_calibration_total = np.full(Nt, np.nan)
Sig_dVdt_tot_total  = np.full(Nt, np.nan)

# ==========================================================
# 2) CENTRAL DIFFERENCES IN TIME + UNCERTAINTY PROPAGATION
# ==========================================================
for it in range(1, Nt-1):
    dt = (time_vec[it+1] - time_vec[it-1]).total_seconds()
    if dt <= 0:
        continue

    # ----- per area -----
    for name in area_names:
        Vp = V_area[name][it+1]
        Vm = V_area[name][it-1]
        if not np.isfinite(Vp) or not np.isfinite(Vm):
            continue

        # central derivative
        dVdt_area[name][it] = (Vp - Vm) / dt  # m³/s

        # alt-only uncertainty on dV/dt
        sig_alt_p = SigV_alt_area[name][it+1]
        sig_alt_m = SigV_alt_area[name][it-1]
        if np.isfinite(sig_alt_p) and np.isfinite(sig_alt_m):
            Sig_dVdt_alt_area[name][it] = np.sqrt(sig_alt_p**2 + sig_alt_m**2) / dt

        # Calibration uncertainty: preserve each bootstrap relation across
        # both dates rather than drawing independent pointwise RMSE errors.
        bootstrap_tendency = (
            V_bootstrap_area[name][:, it + 1]
            - V_bootstrap_area[name][:, it - 1]
        ) / dt
        if np.isfinite(bootstrap_tendency).any():
            Sig_dVdt_calibration_area[name][it] = np.nanstd(
                bootstrap_tendency, ddof=1
            )

        # combined
        if np.isfinite(Sig_dVdt_alt_area[name][it]) and np.isfinite(
            Sig_dVdt_calibration_area[name][it]
        ):
            Sig_dVdt_tot_area[name][it] = np.sqrt(
                Sig_dVdt_alt_area[name][it]**2 +
                Sig_dVdt_calibration_area[name][it]**2
            )

    # ----- total (union of all areas) -----
    if SHOW_TOTAL_VOLUME:
        Vp_tot = V_total[it+1]
        Vm_tot = V_total[it-1]
        if np.isfinite(Vp_tot) and np.isfinite(Vm_tot):
            dVdt_total[it] = (Vp_tot - Vm_tot) / dt

            sig_alt_p_tot  = SigV_alt_total[it+1]
            sig_alt_m_tot  = SigV_alt_total[it-1]
            if np.isfinite(sig_alt_p_tot) and np.isfinite(sig_alt_m_tot):
                Sig_dVdt_alt_total[it] = np.sqrt(sig_alt_p_tot**2 + sig_alt_m_tot**2) / dt
            bootstrap_tendency_total = (
                V_bootstrap_total[:, it + 1] - V_bootstrap_total[:, it - 1]
            ) / dt
            if np.isfinite(bootstrap_tendency_total).any():
                Sig_dVdt_calibration_total[it] = np.nanstd(
                    bootstrap_tendency_total, ddof=1
                )
            if np.isfinite(Sig_dVdt_alt_total[it]) and np.isfinite(
                Sig_dVdt_calibration_total[it]
            ):
                Sig_dVdt_tot_total[it] = np.sqrt(
                    Sig_dVdt_alt_total[it]**2 +
                    Sig_dVdt_calibration_total[it]**2
                )

# ==========================================================
# 3) CONVERT TO Sv (1 Sv = 1e6 m³/s)
# ==========================================================
scale_sv = 1e-6

dVdt_area_Sv       = {k: v * scale_sv for k, v in dVdt_area.items()}
Sig_alt_area_Sv    = {k: v * scale_sv for k, v in Sig_dVdt_alt_area.items()}
Sig_calibration_area_Sv = {
    k: v * scale_sv for k, v in Sig_dVdt_calibration_area.items()
}
Sig_tot_area_Sv    = {k: v * scale_sv for k, v in Sig_dVdt_tot_area.items()}

dVdt_total_Sv       = dVdt_total * scale_sv
Sig_alt_total_Sv    = Sig_dVdt_alt_total * scale_sv
Sig_calibration_total_Sv = Sig_dVdt_calibration_total * scale_sv
Sig_tot_total_Sv    = Sig_dVdt_tot_total * scale_sv

volume_tendency_timeseries = pd.DataFrame({"date": pd.to_datetime(time_vec)})
for name in area_names:
    key = name.lower().replace(" ", "_").replace("→", "_to_")
    volume_tendency_timeseries[f"{key}_dVdt_Sv"] = dVdt_area_Sv[name]
    volume_tendency_timeseries[f"{key}_adt_mapping_uncertainty_Sv"] = (
        Sig_alt_area_Sv[name]
    )
    volume_tendency_timeseries[f"{key}_calibration_uncertainty_Sv"] = (
        Sig_calibration_area_Sv[name]
    )
    volume_tendency_timeseries[f"{key}_combined_uncertainty_Sv"] = (
        Sig_tot_area_Sv[name]
    )
if SHOW_TOTAL_VOLUME:
    volume_tendency_timeseries["total_dVdt_Sv"] = dVdt_total_Sv
    volume_tendency_timeseries["total_adt_mapping_uncertainty_Sv"] = Sig_alt_total_Sv
    volume_tendency_timeseries["total_calibration_uncertainty_Sv"] = (
        Sig_calibration_total_Sv
    )
    volume_tendency_timeseries["total_combined_uncertainty_Sv"] = Sig_tot_total_Sv
save_table(volume_tendency_timeseries, "observed_dense_layer_volume_tendency_timeseries")

# ==========================================================
# 4) PLOT: dV/dt WITH UNCERTAINTY + START/END MARKERS
# ==========================================================
fig, ax = plt.subplots(figsize=(10, 5))

colors = ["C0", "C1", "C2", "C3"]

for i, name in enumerate(area_names):
    col   = colors[i % len(colors)]
    label = AREA_LABELS.get(name, name)   # North (A), Center (B), South (C)

    y    = dVdt_area_Sv[name]
    sigA = Sig_alt_area_Sv[name]
    sigR = Sig_calibration_area_Sv[name]
    sigT = Sig_tot_area_Sv[name]

    # central line
    ax.plot(time_vec, y, color=col, lw=2, label=label, zorder=3)

    # Calibration-only band (slightly darker, inner)
    if SHOW_CALIBRATION_ERR_BAND and np.isfinite(sigR).any():
        ax.fill_between(
            time_vec, y - sigR, y + sigR,
            color=col, alpha=0.12, linewidth=0, zorder=1
        )

    # Altimetry-only band
    if SHOW_ALT_ERR_BAND and np.isfinite(sigA).any():
        ax.fill_between(
            time_vec, y - sigA, y + sigA,
            color=col, alpha=0.18, linewidth=0, zorder=1
        )

    # Combined band (outer, lightest)
    if SHOW_COMBINED_ERR_BAND and np.isfinite(sigT).any():
        ax.fill_between(
            time_vec, y - sigT, y + sigT,
            color=col, alpha=0.15, linewidth=0, zorder=0
        )

    # ------- start / end markers for this area (using explicit windows) -------
    t0, t1 = area_sample_window.get(name, (time_vec[0], time_vec[-1]))
    i0 = int(np.argmin(np.abs(time_vec - t0)))
    i1 = int(np.argmin(np.abs(time_vec - t1)))

    if np.isfinite(y[i0]):
        ax.scatter(time_vec[i0], y[i0], s=40, color=col,
                   edgecolor="k", zorder=4)
    if np.isfinite(y[i1]):
        ax.scatter(time_vec[i1], y[i1], s=40, color=col,
                   edgecolor="k", zorder=4)

# ----- total (union) -----
if SHOW_TOTAL_VOLUME:
    y    = dVdt_total_Sv
    sigA = Sig_alt_total_Sv
    sigR = Sig_calibration_total_Sv
    sigT = Sig_tot_total_Sv

    ax.plot(time_vec, y, color="k", lw=2.5, label="Total (all areas)", zorder=4)

    if SHOW_CALIBRATION_ERR_BAND and np.isfinite(sigR).any():
        ax.fill_between(
            time_vec, y - sigR, y + sigR,
            color="k", alpha=0.15, linewidth=0, zorder=1
        )
    if SHOW_ALT_ERR_BAND and np.isfinite(sigA).any():
        ax.fill_between(
            time_vec, y - sigA, y + sigA,
            color="k", alpha=0.15, linewidth=0, zorder=1
        )
    if SHOW_COMBINED_ERR_BAND and np.isfinite(sigT).any():
        ax.fill_between(
            time_vec, y - sigT, y + sigT,
            color="k", alpha=0.15, linewidth=0, zorder=0
        )

ax.axhline(0, color="k", lw=0.8, alpha=0.7)

# highlight cruise window (grey band)
ax.axvspan(cruise_start_dt, cruise_end_dt, color="0.95", alpha=0.7, zorder=-1)

ax.set_xlabel("Date")
ax.set_ylabel(r"$\mathrm{d}V_{\mathrm{}}/\mathrm{d}t$ (Sv)")
#ax.set_title(r"$dV/dt$ of lower-layer volume per area" "\n" "Areas: North (A), Center (B), South (C)")
ax.grid(True, alpha=0.3)

# If you want to constrain:
ax.set_ylim(-1, 1)

# daily ticks with full date labels
ax.xaxis.set_major_locator(mdates.DayLocator(interval=1))
ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m-%d"))
ax.tick_params(axis='x', rotation=90)

handles1, labels1 = ax.get_legend_handles_labels()
ax.legend(handles1, labels1, frameon=False, ncol=1, loc="lower left")

fig.autofmt_xdate()
plt.tight_layout()
save_all_figures("observed_dense_layer_volume_tendency_timeseries")
plt.show()
