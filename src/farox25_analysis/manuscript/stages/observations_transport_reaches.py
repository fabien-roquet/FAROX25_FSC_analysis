"""Standalone FAROX25 analysis stage."""

import numpy as np
import matplotlib.pyplot as plt

# ================= User choices =================
DIRECTION     = "downstream"   # "downstream" or "upstream"
SIG_THRESHOLD = 27.8           # pycnocline (σ0) threshold
UPSAMPLE_X    = 8              # horizontal upsample factor for interpolation
UPSAMPLE_Z    = 8              # vertical   upsample factor for interpolation
USE_BATHY_OVERLAP = True       # restrict x-domain to overlap with regbat/regdist if available
PLOT_UNITS_MSV = False          # plot in mSv for readability

# ================= Section order (base: South→...→North) =================
try:
    SECTIONS_BASE = list(section_order)  # expected: ["FSC_South","FSC_Center","FSC_NF","FSC_North"]
except NameError:
    SECTIONS_BASE = ["FSC_South","FSC_Center","FSC_NF","FSC_North"]

# Build direction-specific order
if DIRECTION.lower() == "downstream":
    # North → NF → Center → South
    ORDERED_SECTIONS = SECTIONS_BASE[::-1]
    DIR_NOTE = "Downstream (North→South)"
elif DIRECTION.lower() == "upstream":
    # South → Center → NF → North
    ORDERED_SECTIONS = SECTIONS_BASE[:]
    DIR_NOTE = "Upstream (South→North)"
else:
    raise ValueError("DIRECTION must be 'downstream' or 'upstream'.")

# ================= Helpers (same semantics as your previous blocks) =================
def _velocity_mps(da):
    U = np.asarray(da.values, float)
    units = str(da.attrs.get("units","")).lower()
    if "cm" in units: return U/100.0
    if "mm" in units: return U/1000.0
    if "m/s" in units or "m s" in units: return U
    u99 = np.nanpercentile(np.abs(U), 99) if np.isfinite(U).any() else 0.0
    return U/100.0 if u99 > 3.0 else U

def _bottom_along_x(ds, xh):
    rd = ds.attrs.get("regdist", None)
    rb = ds.attrs.get("regbat",  None)
    if rd is None or rb is None or np.size(rd)==0 or np.size(rb)==0:
        return np.full_like(xh, np.nan)
    return np.interp(xh, np.asarray(rd, float), np.asarray(rb, float))

def _section_x_limits(ds):
    x = ds["distance"].values
    finite_cols = np.any(np.isfinite(ds["sigma"].values), axis=0)
    xmin, xmax = (x[finite_cols].min(), x[finite_cols].max()) if finite_cols.any() else (x.min(), x.max())
    if USE_BATHY_OVERLAP:
        rd = ds.attrs.get("regdist"); rb = ds.attrs.get("regbat")
        if rd is not None and rb is not None and np.size(rd) and np.size(rb):
            xmin = max(xmin, np.nanmin(rd))
            xmax = min(xmax, np.nanmax(rd))
    return float(xmin), float(xmax)

def _cell_areas(xh_km, zh_m):
    dx_m = np.gradient(xh_km) * 1000.0
    dz_m = np.abs(np.gradient(zh_m))
    return dz_m[:, None] * dx_m[None, :]   # m^2

def transport_above_below_sigma(ds, sig_threshold=SIG_THRESHOLD,
                                up_x=UPSAMPLE_X, up_z=UPSAMPLE_Z):
    """
    Compute transport (Sv) ABOVE and BELOW a σ0 threshold, bathymetry-masked.
      Returns: Q_above, Q_below (Sv)
    """
    # hi-res grid over valid x-range
    x = np.asarray(ds["distance"].values, float)
    z = np.asarray(ds["depth"].values,   float)
    xmin, xmax = _section_x_limits(ds)
    nx = max(20, int(x.size*up_x))
    nz = max(20, int(z.size*up_z))
    xh = np.linspace(xmin, xmax, nx)
    zh = np.linspace(z.min(), z.max(), nz)

    # interpolate fields
    hi   = ds[["absgvel","sigma"]].interp(distance=xh, depth=zh, method="linear")
    U    = _velocity_mps(hi["absgvel"])                 # m/s
    SIGi = np.asarray(hi["sigma"].values, float)

    # bathymetry mask (mask strictly below local bottom)
    bot = _bottom_along_x(ds, xh)
    ZH, XH = np.meshgrid(zh, xh, indexing="ij")
    mask_bottom = np.isfinite(bot) & (ZH > bot)
    U[mask_bottom]    = np.nan
    SIGi[mask_bottom] = np.nan

    # Sv per cell
    A = _cell_areas(xh, zh)              # m^2
    q_cells_Sv = (U * A) / 1e6           # Sv per cell

    # split above/below threshold
    Q_above = float(np.nansum(q_cells_Sv[SIGi <  sig_threshold]))
    Q_below = float(np.nansum(q_cells_Sv[SIGi >= sig_threshold]))
    return Q_above, Q_below

# ================= Compute per-transect ABOVE/BELOW transports =================
Q_above = {}
Q_below = {}
for sec in ORDERED_SECTIONS:
    ds = combined_datasets[sec]
    Qa, Qb = transport_above_below_sigma(ds, SIG_THRESHOLD, UPSAMPLE_X, UPSAMPLE_Z)
    Q_above[sec] = Qa
    Q_below[sec] = Qb

# ================= Build reaches in the chosen direction =================
reach_pairs = [(ORDERED_SECTIONS[i], ORDERED_SECTIONS[i+1]) for i in range(len(ORDERED_SECTIONS)-1)]
# Add "Total" (first→last in this direction)
total_pair = (ORDERED_SECTIONS[0], ORDERED_SECTIONS[-1])

# ================= Differences (always: downstream end − upstream end) =================
reach_labels = []
dQ_above = []
dQ_below = []

for up, dn in reach_pairs:
    reach_labels.append(reach_label(up, dn, separator="→"))
    dQ_above.append(Q_above[dn] - Q_above[up])
    dQ_below.append(Q_below[dn] - Q_below[up])

# Total
reach_labels.append(f"{reach_label(*total_pair, separator='→')} (total)")
dQ_above.append(Q_above[total_pair[1]] - Q_above[total_pair[0]])
dQ_below.append(Q_below[total_pair[1]] - Q_below[total_pair[0]])

dQ_above = np.asarray(dQ_above, float)
dQ_below = np.asarray(dQ_below, float)

# ================= Plot: grouped bars per reach (Δ above vs Δ below) =================
def _maybe_mSv(arr):
    return (arr * 1e3, "mSv") if PLOT_UNITS_MSV else (arr, "Sv")

vals_above, unit_lbl = _maybe_mSv(dQ_above)
vals_below, _        = _maybe_mSv(dQ_below)

nR = len(reach_labels)
x  = np.arange(nR)
group_width = 0.82
width = group_width / 2.0
offsets = np.array([-0.5*width, 0.5*width])

fig_w = max(10.0, 2.6 * nR)
fig_h = 8.5
fig, ax = plt.subplots(figsize=(fig_w, fig_h))

bars_above = ax.bar(x + offsets[0], vals_above, width=width*0.92,
                    color="#1f77b4", edgecolor="none", label=f"ΔQ (σ₀ < {SIG_THRESHOLD:.1f})")
bars_below = ax.bar(x + offsets[1], vals_below, width=width*0.92,
                    color="#ff7f0e", edgecolor="none", label=f"ΔQ (σ₀ ≥ {SIG_THRESHOLD:.1f})")

# labels on bars
all_vals = np.r_[vals_above, vals_below]
ymax = np.nanmax(np.abs(all_vals)) if np.isfinite(all_vals).any() else 1.0
dy = 0.03 * max(ymax, 1e-6)
fmt = (lambda v: f"{v:+.2f}") if PLOT_UNITS_MSV else (lambda v: f"{v:+.3f}")
for bx, by in zip(x + offsets[0], vals_above):
    if not np.isfinite(by): continue
    ax.text(bx, by + (dy if by >= 0 else -dy), fmt(by), ha="center",
            va="bottom" if by >= 0 else "top", fontsize=9)
for bx, by in zip(x + offsets[1], vals_below):
    if not np.isfinite(by): continue
    ax.text(bx, by + (dy if by >= 0 else -dy), fmt(by), ha="center",
            va="bottom" if by >= 0 else "top", fontsize=9)

# zero line, limits, ticks
ax.axhline(0, color="k", lw=1.0)
ypad = 1.18
ax.set_ylim(-ypad*ymax if ymax>0 else -1, ypad*ymax if ymax>0 else 1)
ax.set_xlim(-0.5, nR - 0.5)
ax.set_xticks(x)
ax.set_xticklabels(reach_labels, rotation=0)
ax.set_ylabel(f"Δ Transport ({unit_lbl})")
ax.set_title(
    f"Change in transport between adjacent transects — {DIR_NOTE}\n"
    f"ΔQ = Q(downstream end) − Q(upstream end), split by σ₀ = {SIG_THRESHOLD:.1f}",
    pad=10
)
ax.grid(axis="y", alpha=0.25)

# dotted separators between reach groups
for k in range(nR - 1):
    ax.axvline(k + 0.5, color="0.6", linestyle=":", linewidth=1.0, zorder=0, alpha=0.9)

# sign note on right
axR = ax.twinx()
axR.set_ylim(ax.get_ylim())
axR.tick_params(axis="y", right=False, labelright=False)
axR.spines["right"].set_visible(False)
axR.set_ylabel(r"$\Delta T =$ downstream − upstream  |  $<0$ = loss along direction  |  $>0$ = gain",
               rotation=90, labelpad=10, fontsize=10, color="0.3")

# legend
ax.legend(frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.12), fontsize=9)

fig.tight_layout(rect=(0.03, 0.05, 0.97, 0.9))
save_all_figures("observed_layer_transport_change_by_reach")
plt.show()
