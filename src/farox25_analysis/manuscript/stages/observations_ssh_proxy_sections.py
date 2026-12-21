"""Standalone FAROX25 analysis stage."""

from farox25_analysis.paths import baseline_v4_enabled

import numpy as np
import matplotlib.pyplot as plt

# ==========================
# SETTINGS
# ==========================
sections       = ["FSC_North", "FSC_NF", "FSC_Center", "FSC_South"]
PYCN_ISOPYCNAL = HILIGHT_ISOPYCNAL   # e.g. 27.8

# ==========================
# HELPER: pycnocline depth
# ==========================
def pycnocline_depth_from_sigma(ds, target_sigma=27.8):
    x   = np.asarray(ds["distance"].values, float)
    z   = np.asarray(ds["depth"].values,    float)
    SIG = np.asarray(ds["sigma"].values,    float)   # (nz, nx)
    nx  = SIG.shape[1]
    z_pyc = np.full(nx, np.nan, float)

    for j in range(nx):
        col_sig = SIG[:, j]
        m = np.isfinite(col_sig)
        if np.count_nonzero(m) < 2:
            continue
        sig_col = col_sig[m]
        z_col   = z[m]
        if not (np.nanmin(sig_col) <= target_sigma <= np.nanmax(sig_col)):
            continue
        order     = np.argsort(z_col)
        z_sorted  = z_col[order]
        sig_sorted = sig_col[order]
        diff      = sig_sorted - target_sigma
        idx_cross = np.where(np.diff(np.sign(diff)) != 0)[0]
        if idx_cross.size == 0:
            continue
        k  = idx_cross[0]
        z1, z2 = z_sorted[k], z_sorted[k + 1]
        s1, s2 = sig_sorted[k], sig_sorted[k + 1]
        if s2 != s1:
            z_pyc[j] = z1 + (target_sigma - s1) * (z2 - z1) / (s2 - s1)
    return x, z_pyc

# ==========================
# COMPUTE: geostrophic SSH (ADT-anchored) + ADT ± error
# ==========================
ssh_out      = {}
adt_on_dist  = {}   # ADT sampled onto section distance axis
adt_err_on_dist = {}

for sec in sections:
    ds  = combined_datasets[sec]
    xh  = _section_xh(ds, upsample=8)
    lon_line = np.interp(xh, ds["distance"].values, ds["lon"].values)
    lat_line = np.interp(xh, ds["distance"].values, ds["lat"].values)
    s_km_hi  = great_circle_steps(lon_line, lat_line) / 1000.0

    # --- ADT + error along the hi-res section line ---
    day = section_start_date.get(
        sec, str(np.array(sla_ds["time"].values)[0])[:10]
    )
    adt_line, err_line = adt_and_err_along_line(day, lat_line, lon_line)

    # --- geostrophic SSH anchored to the ADT mean ---
    ssh_out[sec] = ssh_from_section_geostrophy(
        ds,
        upsample=8,
        eta_ref_mean=np.nanmean(adt_line),
        collapse="shallowest",
        zavg_max=100.0,
    )

    # --- map ADT and error onto the original ds distance axis ---
    dist_km = np.asarray(ds["distance"].values, float)
    x_norm  = dist_km - dist_km[0]
    s_norm  = s_km_hi - s_km_hi[0]

    adt_on_dist[sec]     = np.interp(x_norm, s_norm, adt_line)
    adt_err_on_dist[sec] = np.interp(x_norm, s_norm, err_line)

# ==========================
# PLOT
# ==========================
n_sec = len(sections)
fig, axes = plt.subplots(
    nrows=n_sec, ncols=1,
    figsize=(10, 3.8 * n_sec),
    sharex=False
)
if not isinstance(axes, (list, np.ndarray)):
    axes = [axes]

for i, sec in enumerate(sections):
    ax  = axes[i]
    ds  = combined_datasets[sec]

    dist_km = np.asarray(ds["distance"].values, float)

    # --- map geostrophic SSH onto ds distance axis ---
    s_m    = np.asarray(ssh_out[sec]["s_m"], float)
    eta    = np.asarray(ssh_out[sec]["eta"], float)
    s_km   = s_m / 1000.0
    s_norm = s_km - s_km[0]
    x_norm = dist_km - dist_km[0]
    eta_on_x = np.interp(x_norm, s_norm, eta)

    # ---------- left axis: SSH ----------

    # ADT ± error shading
    adt  = adt_on_dist[sec]
    aerr = adt_err_on_dist[sec]

    ax.fill_between(
        dist_km,
        adt - aerr,
        adt + aerr,
        color="purple", alpha=0.15, linewidth=0,
        label="ADT ± err$_{SLA}$"
    )

    # ADT line (dotted)
    ln_adt, = ax.plot(
        dist_km, adt,
        color="purple", lw=1.6, ls=":",
        label="ADT (DUACS)"
    )

    # geostrophic SSH (solid)
    ln_ssh, = ax.plot(
        dist_km, eta_on_x,
        color="C0", lw=2.2,
        label="Geostrophic SSH"
    )

    ax.set_ylabel("SSH (m)", color="C0", fontsize=12)
    ax.tick_params(axis="both", labelsize=10.5)
    ax.tick_params(axis="y", labelcolor="C0")
    ax.grid(True, alpha=0.3)

    # ---------- right axis: pycnocline depth ----------
    x_pyc, z_pyc = pycnocline_depth_from_sigma(ds, target_sigma=PYCN_ISOPYCNAL)

    ax_pyc = ax.twinx()
    ln_pyc, = ax_pyc.plot(
        x_pyc, z_pyc,
        color="C1", lw=2.2,
        label=rf"Pycnocline depth ($\sigma_0={PYCN_ISOPYCNAL:.2f}$)"
    )
    ax_pyc.tick_params(axis="y", labelcolor="C1", labelsize=10.5)

    # ---------- title + legend ----------
    ax.set_title(
        section_label(sec),
        fontsize=13
    )

    # merge handles from both axes
    lines  = [ln_ssh, ln_adt, ln_pyc]
    labels = [l.get_label() for l in lines]
    # add the shading as a patch proxy
    from matplotlib.patches import Patch
    lines  = [ln_ssh,
               Patch(facecolor="purple", alpha=0.3, label="ADT ± err$_{SLA}$"),
               ln_adt,
               ln_pyc]
    labels = [l.get_label() for l in lines]
    if baseline_v4_enabled():
        ax.legend(lines, labels, frameon=False,
                  loc="upper left", fontsize=12)

    if i == n_sec - 1:
        ax.set_xlabel("Distance along section (km)", fontsize=12)

if not baseline_v4_enabled():
    fig.legend(lines, labels, loc="upper center", bbox_to_anchor=(0.5, 0.995),
               ncol=2, frameon=False, fontsize=11)

fig.text(
    0.965,
    0.5,
    "Pycnocline depth (m; deeper upward ↑)" if baseline_v4_enabled()
    else "Pycnocline depth (m)",
    color="C1",
    fontsize=12,
    rotation=270,
    va="center",
    ha="center",
)
plt.subplots_adjust(left=0.10, right=0.90,
                    top=0.96 if baseline_v4_enabled() else 0.93,
                    bottom=0.06, hspace=0.2)
save_all_figures("observed_ssh_altimetry_pycnocline_sections")
plt.show()
