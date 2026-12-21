"""Standalone FAROX25 analysis stage."""

TRANSPORT_UPSAMPLE = int(
    globals().get("TRANSPORT_UPSAMPLE", OBSERVATION_CONFIG["analysis"]["transport_upsample"])
)

from farox25_analysis.transport import (
    bottom_along_distance as _bottom_along_x,
    section_cell_areas as _cell_areas,
    section_distance_limits as _section_x_limits,
    velocity_m_s as _velocity_mps,
)

# ============================================================
# Four-component transport: light/dense × northward/southward
# ============================================================

def compute_four_component_transport(ds,
                                     sig_threshold=SIG_THRESHOLD,
                                     up_x=TRANSPORT_UPSAMPLE, up_z=TRANSPORT_UPSAMPLE,
                                     dU_ms=VELOCITY_UNCERTAINTY_MS):
    """
    Returns transport (Sv) split into 4 components + 1-sigma uncertainty.

    Components:
        Q_light_N  : σ0 < threshold,  northward (u > 0)
        Q_light_S  : σ0 < threshold,  southward (u < 0)
        Q_dense_N  : σ0 ≥ threshold,  northward (u > 0)
        Q_dense_S  : σ0 ≥ threshold,  southward (u < 0)

    Uncertainty: the adopted velocity uncertainty is coherent vertically in
    each effective station column and independent between station columns:
    sigma = dU * A_component / sqrt(N_eff) / 1e6.
    """
    x = np.asarray(ds["distance"].values, float)
    z = np.asarray(ds["depth"].values,    float)

    # x limits (reuse existing helper)
    xmin, xmax = _section_x_limits(ds)
    nx = max(20, int(x.size * up_x))
    nz = max(20, int(z.size * up_z))
    xh = np.linspace(xmin, xmax, nx)
    zh = np.linspace(z.min(), z.max(), nz)

    hi   = ds[["absgvel", "sigma"]].interp(distance=xh, depth=zh, method="linear")
    U    = _velocity_mps(hi["absgvel"])          # m/s, positive = northward
    SIGi = np.asarray(hi["sigma"].values, float)

    # bathymetry mask
    bot = _bottom_along_x(ds, xh)
    ZH, _ = np.meshgrid(zh, xh, indexing="ij")
    mask_bottom = np.isfinite(bot) & (ZH > bot)
    U[mask_bottom]    = np.nan
    SIGi[mask_bottom] = np.nan

    A          = _cell_areas(xh, zh)       # m^2
    q_Sv       = (U * A) / 1e6            # Sv per cell

    # 4 masks
    m_light_N = np.isfinite(q_Sv) & (SIGi <  sig_threshold) & (U >= 0)
    m_light_S = np.isfinite(q_Sv) & (SIGi <  sig_threshold) & (U <  0)
    m_dense_N = np.isfinite(q_Sv) & (SIGi >= sig_threshold) & (U >= 0)
    m_dense_S = np.isfinite(q_Sv) & (SIGi >= sig_threshold) & (U <  0)

    Q_light_N = float(np.nansum(q_Sv[m_light_N]))
    Q_light_S = float(np.nansum(q_Sv[m_light_S]))
    Q_dense_N = float(np.nansum(q_Sv[m_dense_N]))
    Q_dense_S = float(np.nansum(q_Sv[m_dense_S]))

    # N_eff per component
    def _neff(mask):
        n_cols = float(np.sum(np.any(mask, axis=0)))
        return max(1.0, n_cols / up_x)

    sQ_light_N = dU_ms * float(np.nansum(A[m_light_N])) / (np.sqrt(_neff(m_light_N)) * 1e6)
    sQ_light_S = dU_ms * float(np.nansum(A[m_light_S])) / (np.sqrt(_neff(m_light_S)) * 1e6)
    sQ_dense_N = dU_ms * float(np.nansum(A[m_dense_N])) / (np.sqrt(_neff(m_dense_N)) * 1e6)
    sQ_dense_S = dU_ms * float(np.nansum(A[m_dense_S])) / (np.sqrt(_neff(m_dense_S)) * 1e6)

    # Net-layer uncertainty uses the full contributing layer area and its
    # effective original station count. It is not inferred by treating the
    # positive and negative component errors as independent.
    m_light = m_light_N | m_light_S
    m_dense = m_dense_N | m_dense_S
    sQ_light_net = dU_ms * float(np.nansum(A[m_light])) / (
        np.sqrt(_neff(m_light)) * 1e6
    )
    sQ_dense_net = dU_ms * float(np.nansum(A[m_dense])) / (
        np.sqrt(_neff(m_dense)) * 1e6
    )

    return (Q_light_N, Q_light_S, Q_dense_N, Q_dense_S,
            sQ_light_N, sQ_light_S, sQ_dense_N, sQ_dense_S,
            sQ_light_net, sQ_dense_net)


# ---- compute for all sections ----
try:
    SECTIONS = list(section_order)
except NameError:
    SECTIONS = ["FSC_North", "FSC_NF", "FSC_Center", "FSC_South"]

SIG_THRESHOLD = 27.8

results = {}
for sec in SECTIONS:
    results[sec] = compute_four_component_transport(
        combined_datasets[sec], sig_threshold=SIG_THRESHOLD,
        up_x=TRANSPORT_UPSAMPLE, up_z=TRANSPORT_UPSAMPLE
    )

# ---- print table ----
print(f"\nFour-component volume transport  (σ0 threshold = {SIG_THRESHOLD} kg m⁻³)")
print(f"{'Section':<14} {'Light N (Sv)':>13} {'Light S (Sv)':>13} "
      f"{'Dense N (Sv)':>13} {'Dense S (Sv)':>13}")
print("-" * 58)
for sec in SECTIONS:
    Q_lN, Q_lS, Q_dN, Q_dS, sN, sS, sdN, sdS = results[sec][:8]
    print(f"{section_label(sec):<16}  {Q_lN:+.3f}±{sN:.3f}   {Q_lS:+.3f}±{sS:.3f}"
          f"   {Q_dN:+.3f}±{sdN:.3f}   {Q_dS:+.3f}±{sdS:.3f}")


transport_components = pd.DataFrame(
    [
        dict(
            section_id=sec,
            section=section_label(sec),
            light_northward_Sv=results[sec][0],
            light_southward_Sv=results[sec][1],
            dense_northward_Sv=results[sec][2],
            dense_southward_Sv=results[sec][3],
            light_net_Sv=results[sec][0] + results[sec][1],
            dense_net_Sv=results[sec][2] + results[sec][3],
            light_northward_uncertainty_Sv=results[sec][4],
            light_southward_uncertainty_Sv=results[sec][5],
            dense_northward_uncertainty_Sv=results[sec][6],
            dense_southward_uncertainty_Sv=results[sec][7],
            light_net_uncertainty_Sv=results[sec][8],
            dense_net_uncertainty_Sv=results[sec][9],
            light_unidirectionality=unidirectionality(results[sec][0], results[sec][1]),
            dense_unidirectionality=unidirectionality(results[sec][2], results[sec][3]),
        )
        for sec in SECTIONS
    ]
)
save_table(transport_components, "observed_transport_components")
save_table(transport_components, "observed_layer_transport_unidirectionality")

# ---- plot ----
import matplotlib.pyplot as plt
import numpy as np

fig, ax = plt.subplots(figsize=(10, 6))

nS      = len(SECTIONS)
x       = np.arange(nS)
w       = 0.18   # bar width
offsets = np.array([-1.5, -0.5, 0.5, 1.5]) * w

colors  = ["#4EA8DE",   # light northward
           "#1D6FA4",   # light southward
           "#7DDA58",   # dense northward
           "#2E8B00"]   # dense southward

labels  = [rf"Light layer ($\sigma_0<{SIG_THRESHOLD}$) northward",
           rf"Light layer ($\sigma_0<{SIG_THRESHOLD}$) southward",
           rf"Dense layer ($\sigma_0\geq{SIG_THRESHOLD}$) northward",
           rf"Dense layer ($\sigma_0\geq{SIG_THRESHOLD}$) southward"]

error_kw = dict(elinewidth=1.3, capsize=4, capthick=1.3, ecolor="0.25")

comp_data = [
    ([results[s][0] for s in SECTIONS], [results[s][4] for s in SECTIONS]),  # light N
    ([results[s][1] for s in SECTIONS], [results[s][5] for s in SECTIONS]),  # light S
    ([results[s][2] for s in SECTIONS], [results[s][6] for s in SECTIONS]),  # dense N
    ([results[s][3] for s in SECTIONS], [results[s][7] for s in SECTIONS]),  # dense S
]

all_vals = []
all_errs = []
for vals, errs in comp_data:
    all_vals.extend(vals); all_errs.extend(errs)
all_vals = np.array(all_vals); all_errs = np.array(all_errs)
ymax = np.nanmax(np.abs(all_vals) + all_errs)
dy   = 0.03 * ymax

for i, ((vals, errs), col, lbl) in enumerate(zip(comp_data, colors, labels)):
    vals = np.array(vals); errs = np.array(errs)
    bars = ax.bar(x + offsets[i], vals, width=w, color=col,
                  edgecolor="none", label=lbl,
                  yerr=errs, error_kw=error_kw)

    for bx, by, be in zip(x + offsets[i], vals, errs):
        if not np.isfinite(by): continue
        txt = f"{by:+.2f}\n±{be:.2f}"
        ax.text(bx,
                by + be + dy if by >= 0 else by - be - dy,
                txt, ha="center",
                va="bottom" if by >= 0 else "top",
                fontsize=7.5, color="0.2")

ax.axhline(0, color="k", lw=1.0)
ax.set_xticks(x)
ax.set_xticklabels(section_labels(SECTIONS), fontsize=11)
ax.set_ylabel("Volume transport (Sv)", fontsize=12)
ax.set_ylim(-1.30 * ymax, 1.30 * ymax)
ax.grid(axis="y", alpha=0.25)

for k in range(nS - 1):
    ax.axvline(k + 0.5, color="0.7", ls=":", lw=1.0, zorder=0)

ax.legend(frameon=False, fontsize=9, ncol=2,
          loc="lower center", bbox_to_anchor=(0.5, -0.22))

ax.text(0.99, 0.01,
        rf"$\delta U = {VELOCITY_UNCERTAINTY_MS*100:.1f}$ cm s$^{{-1}}$  "
        "(adopted per station column)",
        transform=ax.transAxes, ha="right", va="bottom",
        fontsize=8, color="0.45")

fig.tight_layout(rect=(0, 0.10, 1, 1))
#plt.savefig(figure_path("OBS_Transport_4component.png"), dpi=180, bbox_inches="tight")
save_all_figures("observed_transport_components_by_section")
plt.show()
