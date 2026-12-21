"""Standalone FAROX25 analysis stage."""

DIRECTION         = "downstream"
SIG_THRESHOLD     = 27.8
UPSAMPLE_X        = 8
UPSAMPLE_Z        = 8
USE_BATHY_OVERLAP = True
PLOT_UNITS_MSV    = False

def transport_above_below_sigma(ds, sig_threshold=SIG_THRESHOLD,
                                up_x=UPSAMPLE_X, up_z=UPSAMPLE_Z,
                                dU_ms=VELOCITY_UNCERTAINTY_MS):
    """
    Returns Q_above, Q_below (Sv) and their 1-sigma uncertainties.

    Uncertainty model:
        sigma_Q = dU * A_layer / sqrt(N_stations)

    The adopted velocity uncertainty applies independently at each effective
    original station column, not at each interpolated cell, and coherently
    over depth within a column. N_stations is estimated from the number of
    valid horizontal columns on the original (non-upsampled) grid. The value
    is an analysis assumption read from ``configs/observations.toml``; this
    stage does not recreate an upstream LADCP or tidal-error budget.
    """
    x = np.asarray(ds["distance"].values, float)
    z = np.asarray(ds["depth"].values,    float)
    xmin, xmax = _section_x_limits(ds)

    nx_orig = max(5, x.size)
    nz_orig = max(5, z.size)
    nx = max(20, int(nx_orig * up_x))
    nz = max(20, int(nz_orig * up_z))

    xh = np.linspace(xmin, xmax, nx)
    zh = np.linspace(z.min(), z.max(), nz)

    # ---- upsampled grid for transport ----
    hi   = ds[["absgvel", "sigma"]].interp(distance=xh, depth=zh, method="linear")
    U    = _velocity_mps(hi["absgvel"])
    SIGi = np.asarray(hi["sigma"].values, float)

    bot = _bottom_along_x(ds, xh)
    ZH, _ = np.meshgrid(zh, xh, indexing="ij")
    mask_bottom = np.isfinite(bot) & (ZH > bot)
    U[mask_bottom]    = np.nan
    SIGi[mask_bottom] = np.nan

    A          = _cell_areas(xh, zh)        # m^2
    q_cells_Sv = (U * A) / 1e6

    mask_above = np.isfinite(q_cells_Sv) & (SIGi <  sig_threshold)
    mask_below = np.isfinite(q_cells_Sv) & (SIGi >= sig_threshold)

    Q_above = float(np.nansum(q_cells_Sv[mask_above]))
    Q_below = float(np.nansum(q_cells_Sv[mask_below]))

    # ---- total layer areas ----
    A_above_total = float(np.nansum(A[mask_above]))   # m^2
    A_below_total = float(np.nansum(A[mask_below]))   # m^2

    # ---- effective station count ----
    # Count original horizontal columns that contribute to each layer.
    # On the upsampled grid, every up_x columns correspond to one original station.
    # We identify which upsampled columns have ANY valid cell in each layer,
    # then divide by the upsample factor to get effective station count.
    n_cols_above = float(np.sum(np.any(mask_above, axis=0)))
    n_cols_below = float(np.sum(np.any(mask_below, axis=0)))
    N_eff_above  = max(1.0, n_cols_above / up_x)
    N_eff_below  = max(1.0, n_cols_below / up_x)

    # ---- uncertainty: dU * A / sqrt(N_stations) ----
    sigma_above = dU_ms * A_above_total / (np.sqrt(N_eff_above) * 1e6)
    sigma_below = dU_ms * A_below_total / (np.sqrt(N_eff_below) * 1e6)

    return Q_above, Q_below, sigma_above, sigma_below

# ============================================================
# Block 1 — Net transport per transect (two-layer bar chart)
# ============================================================
import numpy as np
import matplotlib.pyplot as plt

SIG_THRESHOLD = 27.8
UPSAMPLE_X    = 8
UPSAMPLE_Z    = 8

def plot_sigma_split_transport(section_order,
                               sig_threshold=SIG_THRESHOLD,
                               up_x=UPSAMPLE_X,
                               up_z=UPSAMPLE_Z,
                               title=None,
                               plot_units_mSv=False):

    Q_light  = []; Q_dense  = []
    sQ_light = []; sQ_dense = []

    for sec in section_order:
        ds = combined_datasets[sec]
        Qa, Qb, sQa, sQb = transport_above_below_sigma(
            ds, sig_threshold=sig_threshold, up_x=up_x, up_z=up_z
        )
        Q_light.append(Qa);   Q_dense.append(Qb)
        sQ_light.append(sQa); sQ_dense.append(sQb)

    Q_light  = np.asarray(Q_light,  float)
    Q_dense  = np.asarray(Q_dense,  float)
    sQ_light = np.asarray(sQ_light, float)
    sQ_dense = np.asarray(sQ_dense, float)

    factor      = 1e3   if plot_units_mSv else 1.0
    units_label = "mSv" if plot_units_mSv else "Sv"

    vals_light = Q_light  * factor;  err_light = sQ_light * factor
    vals_dense = Q_dense  * factor;  err_dense = sQ_dense * factor

    nS      = len(section_order)
    x       = np.arange(nS)
    width   = 0.30
    offsets = np.array([-0.5 * width, 0.5 * width])

    fig, ax = plt.subplots(figsize=(6, 6))

    color_light = "#5DE2E7"
    color_dense = "#7DDA58"
    error_kw    = dict(elinewidth=1.4, capsize=5, capthick=1.4, ecolor="0.2")

    ax.bar(x + offsets[0], vals_light, width=width,
           color=color_light, edgecolor="none",
           label=rf"$\sigma_0 < {sig_threshold:.1f}$ kg m$^{{-3}}$",
           yerr=err_light, error_kw=error_kw)

    ax.bar(x + offsets[1], vals_dense, width=width,
           color=color_dense, edgecolor="none",
           label=rf"$\sigma_0 \geq {sig_threshold:.1f}$ kg m$^{{-3}}$",
           yerr=err_dense, error_kw=error_kw)

    # value + uncertainty labels above/below bars
    all_vals = np.r_[vals_light, vals_dense]
    all_err  = np.r_[err_light,  err_dense]
    ymax = np.nanmax(np.abs(all_vals) + all_err) if np.isfinite(all_vals).any() else 1.0
    dy   = 0.03 * max(ymax, 1e-6)

    for bx, by, be in zip(x + offsets[0], vals_light, err_light):
        if not np.isfinite(by): continue
        if plot_units_mSv:
            label = f"{by:+.1f} ± {be:.1f} {units_label}"
        else:
            label = f"{by:+.2f} ± {be:.2f} {units_label}"
        ax.text(bx,
                by + be + dy if by >= 0 else by - be - dy,
                label, ha="center",
                va="bottom" if by >= 0 else "top", fontsize=7)

    for bx, by, be in zip(x + offsets[1], vals_dense, err_dense):
        if not np.isfinite(by): continue
        if plot_units_mSv:
            label = f"{by:+.1f} ± {be:.1f} {units_label}"
        else:
            label = f"{by:+.2f} ± {be:.2f} {units_label}"
        ax.text(bx,
                by + be + dy if by >= 0 else by - be - dy,
                label, ha="center",
                va="bottom" if by >= 0 else "top", fontsize=7)

    ax.axhline(0, color="k", lw=1.0)
    ypad = 1.35
    ax.set_ylim(-ypad * ymax, ypad * ymax)
    ax.set_xlim(-0.5, nS - 0.5)
    ax.set_xticks(x); ax.set_xticklabels(section_labels(section_order))
    ax.set_ylabel(f"Transport ({units_label})", fontsize=14)
    ax.grid(axis="y", alpha=0.25)

    for k in range(nS - 1):
        ax.axvline(k + 0.5, color="0.7", linestyle=":", linewidth=1.0, zorder=0)

    axR = ax.twinx()
    axR.set_ylim(ax.get_ylim())
    axR.tick_params(axis="y", right=False, labelright=False)
    axR.spines["right"].set_visible(False)
    axR.set_ylabel(r"$<0$ southward/outflow     $>0$ northward/inflow",
                   rotation=90, labelpad=10, fontsize=12, color="0.3")

    ax.legend(frameon=False, ncol=2, loc="lower center",
              bbox_to_anchor=(0.5, -0.15), fontsize=11)

    if title:
        ax.set_title(title, fontsize=13)

    fig.tight_layout(rect=(0.03, 0.05, 0.97, 0.97))
    return fig, ax


fig_sigma, ax_sigma = plot_sigma_split_transport(
    section_order,
    sig_threshold=27.8,
    up_x=UPSAMPLE_X, up_z=UPSAMPLE_Z,
    title="Net transport per layer",
    plot_units_mSv=False
)

save_all_figures("observed_layer_transport_by_section")
plt.show()


# ============================================================
# Block 2 — Transport CHANGE between adjacent transects
# ============================================================
import numpy as np
import matplotlib.pyplot as plt



try:
    SECTIONS_BASE = list(section_order)
except NameError:
    SECTIONS_BASE = ["FSC_South", "FSC_Center", "FSC_NF", "FSC_North"]

ORDERED_SECTIONS = SECTIONS_BASE[::-1] if DIRECTION.lower() == "downstream" \
                   else SECTIONS_BASE[:]
DIR_NOTE = ("Downstream (North→South)" if DIRECTION.lower() == "downstream"
            else "Upstream (South→North)")

# --- compute per-transect transports + uncertainties ---
Q_above  = {}; Q_below  = {}
sQ_above = {}; sQ_below = {}

for sec in ORDERED_SECTIONS:
    ds = combined_datasets[sec]
    Qa, Qb, sQa, sQb = transport_above_below_sigma(
        ds, SIG_THRESHOLD, UPSAMPLE_X, UPSAMPLE_Z
    )
    Q_above[sec]  = Qa;  Q_below[sec]  = Qb
    sQ_above[sec] = sQa; sQ_below[sec] = sQb

# print per-transect values for reference
print(f"\nPer-transect transports  (σ0 threshold = {SIG_THRESHOLD}):")
print(f"{'Section':<18} {'Q_above (Sv)':>14} {'±':>3} {'Q_below (Sv)':>14} {'±':>3}")
print("-" * 60)
for sec in ORDERED_SECTIONS:
    print(f"{section_label(sec):<18} {Q_above[sec]:>+14.3f} ± {sQ_above[sec]:.3f}"
          f"   {Q_below[sec]:>+14.3f} ± {sQ_below[sec]:.3f}")

save_table(
    pd.DataFrame(
        [
            dict(
                section_id=sec,
                section=section_label(sec),
                light_layer_transport_Sv=Q_above[sec],
                light_layer_uncertainty_Sv=sQ_above[sec],
                dense_layer_transport_Sv=Q_below[sec],
                dense_layer_uncertainty_Sv=sQ_below[sec],
            )
            for sec in ORDERED_SECTIONS
        ]
    ),
    "observed_layer_transports",
)

# --- differences and propagated uncertainties ---
# For systematic errors that are independent between transects:
# sigma(Delta Q) = sigma_dn + sigma_up  (worst-case, linear addition)
# For independent random errors it would be RSS; here we use linear
# addition as conservative estimate for systematic errors.
reach_pairs = [(ORDERED_SECTIONS[i], ORDERED_SECTIONS[i+1])
               for i in range(len(ORDERED_SECTIONS) - 1)]
total_pair  = (ORDERED_SECTIONS[0], ORDERED_SECTIONS[-1])

reach_labels = []
dQ_above  = []; dQ_below  = []
sdQ_above = []; sdQ_below = []

for up, dn in reach_pairs:
    reach_labels.append(reach_label(up, dn, separator="→"))
    dQ_above.append(Q_above[dn] - Q_above[up])
    dQ_below.append(Q_below[dn] - Q_below[up])
    # systematic errors: add linearly (conservative)
    sdQ_above.append(sQ_above[dn] + sQ_above[up])
    sdQ_below.append(sQ_below[dn] + sQ_below[up])

reach_labels.append(f"{reach_label(*total_pair, separator='→')} (total)")
dQ_above.append(Q_above[total_pair[1]] - Q_above[total_pair[0]])
dQ_below.append(Q_below[total_pair[1]] - Q_below[total_pair[0]])
sdQ_above.append(sQ_above[total_pair[1]] + sQ_above[total_pair[0]])
sdQ_below.append(sQ_below[total_pair[1]] + sQ_below[total_pair[0]])

dQ_above  = np.asarray(dQ_above,  float)
dQ_below  = np.asarray(dQ_below,  float)
sdQ_above = np.asarray(sdQ_above, float)
sdQ_below = np.asarray(sdQ_below, float)

save_table(
    pd.DataFrame(
        {
            "reach": reach_labels,
            "light_layer_change_Sv": dQ_above,
            "light_layer_change_uncertainty_Sv": sdQ_above,
            "dense_layer_change_Sv": dQ_below,
            "dense_layer_change_uncertainty_Sv": sdQ_below,
        }
    ),
    "observed_layer_transport_changes",
)

# --- plot ---
def _maybe_mSv(arr):
    return (arr * 1e3, "mSv") if PLOT_UNITS_MSV else (arr, "Sv")

vals_above, unit_lbl = _maybe_mSv(dQ_above)
vals_below, _        = _maybe_mSv(dQ_below)
err_above,  _        = _maybe_mSv(sdQ_above)
err_below,  _        = _maybe_mSv(sdQ_below)

nR      = len(reach_labels)
x       = np.arange(nR)
width   = 0.40
offsets = np.array([-0.5 * width, 0.5 * width])

fig_w = max(10.0, 2.6 * nR)
fig, ax = plt.subplots(figsize=(fig_w, 8.5))

error_kw = dict(elinewidth=1.4, capsize=5, capthick=1.4, ecolor="0.2")

ax.bar(x + offsets[0], vals_above, width=width * 0.92,
       color="#1f77b4", edgecolor="none",
       label=rf"$\Delta Q$ ($\sigma_0 < {SIG_THRESHOLD:.1f}$ kg m$^{{-3}}$)",
       yerr=err_above, error_kw=error_kw)

ax.bar(x + offsets[1], vals_below, width=width * 0.92,
       color="#ff7f0e", edgecolor="none",
       label=rf"$\Delta Q$ ($\sigma_0 \geq {SIG_THRESHOLD:.1f}$ kg m$^{{-3}}$)",
       yerr=err_below, error_kw=error_kw)

all_vals = np.r_[vals_above, vals_below]
all_err  = np.r_[err_above,  err_below]
ymax = np.nanmax(np.abs(all_vals) + all_err) if np.isfinite(all_vals).any() else 1.0
dy   = 0.03 * max(ymax, 1e-6)

for bx, by, be in zip(x + offsets[0], vals_above, err_above):
    if not np.isfinite(by): continue
    label = f"{by:+.2f} ± {be:.2f} {unit_lbl}" if not PLOT_UNITS_MSV \
            else f"{by:+.1f} ± {be:.1f} {unit_lbl}"
    ax.text(bx, by + be + dy if by >= 0 else by - be - dy,
            label, ha="center",
            va="bottom" if by >= 0 else "top", fontsize=8.5)

for bx, by, be in zip(x + offsets[1], vals_below, err_below):
    if not np.isfinite(by): continue
    label = f"{by:+.2f} ± {be:.2f} {unit_lbl}" if not PLOT_UNITS_MSV \
            else f"{by:+.1f} ± {be:.1f} {unit_lbl}"
    ax.text(bx, by + be + dy if by >= 0 else by - be - dy,
            label, ha="center",
            va="bottom" if by >= 0 else "top", fontsize=7.5)

ax.axhline(0, color="k", lw=1.0)
ypad = 1.25
ax.set_ylim(-ypad * ymax, ypad * ymax)
ax.set_xlim(-0.5, nR - 0.5)
ax.set_xticks(x); ax.set_xticklabels(reach_labels, rotation=0)
ax.set_ylabel(rf"$\Delta$ Transport ({unit_lbl})", fontsize=12)
ax.set_title(
    f"Change in transport between adjacent transects — {DIR_NOTE}\n"
    rf"$\Delta Q$ = Q(downstream) $-$ Q(upstream),  "
    rf"split at $\sigma_0 = {SIG_THRESHOLD:.1f}$ kg m$^{{-3}}$",
    pad=10
)
ax.grid(axis="y", alpha=0.25)

for k in range(nR - 1):
    ax.axvline(k + 0.5, color="0.6", linestyle=":", linewidth=1.0, zorder=0)

axR = ax.twinx()
axR.set_ylim(ax.get_ylim())
axR.tick_params(axis="y", right=False, labelright=False)
axR.spines["right"].set_visible(False)
axR.set_ylabel(
    r"$\Delta Q < 0$: transport lost along reach   |   "
    r"$\Delta Q > 0$: transport gained along reach",
    rotation=90, labelpad=10, fontsize=10, color="0.3"
)



ax.legend(frameon=False, ncol=2, loc="lower center",
          bbox_to_anchor=(0.5, -0.12), fontsize=10)

fig.tight_layout(rect=(0.03, 0.05, 0.97, 0.90))

save_all_figures("observed_layer_transport_change_with_uncertainty")
plt.show()
