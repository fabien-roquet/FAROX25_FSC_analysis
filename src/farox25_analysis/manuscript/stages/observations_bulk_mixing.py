"""Standalone FAROX25 analysis stage."""

BULK_UPSAMPLE = int(OBSERVATION_CONFIG["analysis"]["bulk_vertical_upsample"])

import numpy as np
import pandas as pd

from farox25_analysis.tables import save_table

# ============================================================
# Physical constants
# ============================================================
g             = 9.81
rho0          = float(OBSERVATION_CONFIG["analysis"]["reference_density_kg_m3"])
SIG_THRESHOLD = float(OBSERVATION_CONFIG["analysis"]["sigma0_threshold_kg_m3"])
GAMMA         = float(OBSERVATION_CONFIG["analysis"]["mixing_efficiency"])

# Use the same ±50 m pycnocline band as the direct VMP summary. The associated
# bulk thickness is therefore exactly 100 m.
N2_WINDOW_M = 50.0
DELTA_H_M = 2.0 * N2_WINDOW_M

# ============================================================
# Approach: one internally consistent 100 m pycnocline layer
#
# PRIMARY diagnostic:
#   ε_bulk = |ΔQ| × Δb / (Γ × A_pyc)
#
#   Δb = <N²>_pyc × ΔH  [m s⁻²]
#   <N²>_pyc is averaged within ±50 m of the local 27.8 interface
#   and ΔH = 100 m. Thus the buoyancy contrast and the N² used below
#   describe exactly the same vertical interval.
#
# SECONDARY diagnostic:
#   K_ρ = Γ × ε_bulk / N²
# ============================================================


# ============================================================
# Stable N² from a depth window around the pycnocline
#
# For each column, the isopycnal crossing depth z_pyc is located.
# N²(z) is computed on the upsampled grid via forward differences.
# All N²(z) values within ±N2_WINDOW_M of that column's local crossing
# are averaged, after which the valid column values are averaged across
# the section.
#
# This gives a section-representative N² that:
#   - averages over many levels (stable, not resolution-dependent)
#   - is centred on the actual pycnocline depth
#   - is physically meaningful: the stratification that a
#     diapycnal flux at σ₀ = 27.8 must work against
#
# Defines both the buoyancy contrast and the diffusivity calculation.
# ============================================================
def compute_N2_window(ds, sig_threshold=SIG_THRESHOLD,
                      upsample=BULK_UPSAMPLE, window_m=N2_WINDOW_M):
    """
    Returns
    -------
    N2_mean : float   section-mean N² averaged over ±window_m
                      around each column's local pycnocline depth
    N2_std  : float   column-to-column std of the windowed N²
    z_pyc_median : float   median pycnocline depth across section
    N2_arr  : ndarray  per-column windowed N² (for diagnostics)
    z_pyc_arr : ndarray  per-column pycnocline depth
    """
    x   = np.asarray(ds["distance"].values, float)
    z   = np.asarray(ds["depth"].values,    float)
    SIG = np.asarray(ds["sigma"].values,    float)

    # upsample vertically for smooth N²(z) profile
    zh   = np.linspace(z.min(), z.max(), max(200, int(len(z) * upsample)))
    SIGh = np.full((len(zh), SIG.shape[1]), np.nan, float)
    for j in range(SIG.shape[1]):
        col = SIG[:, j]; m = np.isfinite(col)
        if np.count_nonzero(m) >= 2:
            SIGh[:, j] = np.interp(zh, z[m], col[m])

    # ── Step 1: locate pycnocline crossing per column ────────
    z_pyc_arr = np.full(SIGh.shape[1], np.nan)
    for j in range(SIGh.shape[1]):
        col_sig = SIGh[:, j]
        finite = np.isfinite(col_sig)
        if not np.any(finite) or not (
            np.min(col_sig[finite]) <= sig_threshold <= np.max(col_sig[finite])
        ):
            continue
        diff      = col_sig - sig_threshold
        idx_cross = np.where(np.diff(np.sign(diff)) != 0)[0]
        if idx_cross.size == 0:
            continue
        k = idx_cross[0]
        dz  = zh[k+1] - zh[k]
        dsg = col_sig[k+1] - col_sig[k]
        if dz > 0 and dsg > 0:
            z_pyc_arr[j] = zh[k] + (sig_threshold - col_sig[k]) * dz / dsg

    # section-median pycnocline depth — robust window centre
    z_pyc_median = float(np.nanmedian(z_pyc_arr))

    # ── Step 2: N²(z) profile for each column ───────────────
    # forward differences on the upsampled grid, only stable layers
    N2_arr = np.full(SIGh.shape[1], np.nan)
    for j in range(SIGh.shape[1]):
        col_sig = SIGh[:, j]
        if not np.any(np.isfinite(col_sig)):
            continue

        dsg_dz = np.full(len(zh), np.nan)
        dsg_dz[:-1] = np.diff(col_sig) / np.diff(zh)

        N2_z = (g / rho0) * np.where(dsg_dz > 0, dsg_dz, np.nan)

        if not np.isfinite(z_pyc_arr[j]):
            continue

        # Select the same 100 m-thick pycnocline layer used to define Δb.
        in_window = np.abs(zh - z_pyc_arr[j]) <= window_m
        N2_in_win = N2_z[in_window]
        finite     = np.isfinite(N2_in_win)

        if np.sum(finite) >= 2:
            N2_arr[j] = float(np.nanmean(N2_in_win[finite]))

    N2_finite = N2_arr[np.isfinite(N2_arr)]
    N2_mean   = float(np.nanmean(N2_finite)) if N2_finite.size else np.nan
    N2_std    = float(np.nanstd(N2_finite))  if N2_finite.size else np.nan

    return N2_mean, N2_std, z_pyc_median, N2_arr, z_pyc_arr


# ============================================================
# Function 3: Pycnocline lateral width
# ============================================================
def compute_pycnocline_width_m(ds, sig_threshold=SIG_THRESHOLD,
                                upsample=BULK_UPSAMPLE):
    x   = np.asarray(ds["distance"].values, float)
    z   = np.asarray(ds["depth"].values,    float)
    SIG = np.asarray(ds["sigma"].values,    float)

    zh   = np.linspace(z.min(), z.max(), max(60, int(len(z) * upsample)))
    SIGh = np.full((len(zh), SIG.shape[1]), np.nan)
    for j in range(SIG.shape[1]):
        col = SIG[:, j]; m = np.isfinite(col)
        if np.count_nonzero(m) >= 2:
            SIGh[:, j] = np.interp(zh, z[m], col[m])

    z_pyc = np.full(len(x), np.nan)
    for j in range(SIGh.shape[1]):
        col_sig = SIGh[:, j]
        finite = np.isfinite(col_sig)
        if not np.any(finite) or not (
            np.min(col_sig[finite]) <= sig_threshold <= np.max(col_sig[finite])
        ):
            continue
        diff      = col_sig - sig_threshold
        idx_cross = np.where(np.diff(np.sign(diff)) != 0)[0]
        if idx_cross.size == 0:
            continue
        k = idx_cross[0]
        z1, z2 = zh[k], zh[k+1]; s1, s2 = col_sig[k], col_sig[k+1]
        if s2 != s1:
            z_pyc[j] = z1 + (sig_threshold - s1)*(z2-z1)/(s2-s1)

    valid   = np.isfinite(z_pyc)
    x_valid = x[valid]
    W_m     = (x_valid[-1] - x_valid[0]) * 1e3 if x_valid.size >= 2 else np.nan
    return W_m


# ============================================================
# Function 4: Full section width from station endpoints
# ============================================================
def compute_full_section_width_m(ds):
    if "lon" not in ds.coords or "lat" not in ds.coords:
        return np.nan
    x   = np.asarray(ds["distance"].values, float)
    lon = np.asarray(ds["lon"].values, float)
    lat = np.asarray(ds["lat"].values, float)
    st  = ds.attrs.get("stations", None)
    if st is not None and np.size(st) >= 2:
        st   = np.asarray(st, float)
        x_lo = np.nanmin(st); x_hi = np.nanmax(st)
    else:
        x_lo = np.nanmin(x);  x_hi = np.nanmax(x)
    lon_lo = float(np.interp(x_lo, x, lon))
    lat_lo = float(np.interp(x_lo, x, lat))
    lon_hi = float(np.interp(x_hi, x, lon))
    lat_hi = float(np.interp(x_hi, x, lat))
    R    = 6371000.0
    dlat = np.deg2rad(lat_hi - lat_lo)
    dlon = np.deg2rad(lon_hi - lon_lo)
    latm = np.deg2rad(0.5*(lat_lo + lat_hi))
    return R * np.hypot(dlat, np.cos(latm)*dlon)


# ============================================================
# Function 5: Dense-layer transport per section
# ============================================================
def compute_section_transport_dense(ds, sig_threshold=SIG_THRESHOLD,
                                     up_x=BULK_UPSAMPLE, up_z=BULK_UPSAMPLE):
    _, Qb, _, sQb = transport_above_below_sigma(
        ds, sig_threshold=sig_threshold, up_x=up_x, up_z=up_z)
    return Qb, sQb


# ============================================================
# Bulk ε requirement from transport convergence and the 100 m Δb
#   ε = |ΔQ| × Δb / (Γ × A)
# ============================================================
def eps_bulk_from_dQ(dQ_m3s, db_val, A_m2):
    return abs(dQ_m3s) * db_val / (GAMMA * A_m2)


# ============================================================
# Function 7: Secondary K_ρ  (derived from ε and local N²)
#   K_ρ = Γ × ε / N²
# ============================================================
def krho_from_eps(eps, N2):
    return GAMMA * eps / N2


# ============================================================
# Function 8: Polygon area lookup
# ============================================================
def _get_area(up, dn):
    if (up, dn) in precomputed_areas:
        return precomputed_areas[(up, dn)]
    if (dn, up) in precomputed_areas:
        return precomputed_areas[(dn, up)]
    raise KeyError(f"No precomputed area for ({up}, {dn})")


# ============================================================
# Sanity check
# ============================================================
if "precomputed_areas" not in dir():
    raise RuntimeError(
        "precomputed_areas not found. "
        "Run the altimetry/polygon block first.")

print("Interface areas from polygon geometry:")
for k, v in precomputed_areas.items():
    print(f"  {k[0]} → {k[1]}: {v:.3e} m²  ({v/1e6:.1f} km²)")

# ============================================================
# Section ordering
# ============================================================
try:
    SECTIONS_DS = list(section_order)[::-1]   # North → South
except NameError:
    SECTIONS_DS = ["FSC_North", "FSC_NF", "FSC_Center", "FSC_South"]

# ============================================================
# Step 1: N² (±50 m window), transport, widths per section
# ============================================================
print(f"\nPer-section diagnostics  "
      f"(N² averaged over ±{N2_WINDOW_M:.0f} m window):\n")
sec_data = {}
for sec in SECTIONS_DS:
    ds = combined_datasets[sec]

    N2_mean, N2_std, z_pyc_med, N2_arr, z_pyc_arr = compute_N2_window(
        ds, SIG_THRESHOLD, upsample=BULK_UPSAMPLE, window_m=N2_WINDOW_M)

    Q_dense, sQ_dense = compute_section_transport_dense(ds)
    W_pyc_m           = compute_pycnocline_width_m(ds, SIG_THRESHOLD)
    W_full_m          = compute_full_section_width_m(ds)
    pyc_frac = (W_pyc_m / W_full_m
                if (np.isfinite(W_full_m) and W_full_m > 0) else np.nan)

    sec_data[sec] = dict(
        N2_mean   = N2_mean,
        N2_std    = N2_std,
        N2_arr    = N2_arr,
        z_pyc_med = z_pyc_med,
        Q_dense   = Q_dense,
        sQ_dense  = sQ_dense,
        W_pyc_m   = W_pyc_m,
        W_full_m  = W_full_m,
    )

    print(f"  {section_label(sec)}:")
    print(f"    Q_dense      = {Q_dense:+.3f} ± {sQ_dense:.3f} Sv")
    print(f"    z_pyc (med)  = {z_pyc_med:.1f} m  (median pycnocline depth)")
    print(f"    N² (±{N2_WINDOW_M:.0f} m)  = {N2_mean:.3e} ± {N2_std:.3e} s⁻²"
          f"  [defines both Δb and K_ρ]")
    print(f"    W_pyc        = {W_pyc_m/1e3:.1f} km  |  "
          f"W_full = {W_full_m/1e3:.1f} km  |  "
          f"Pyc fraction = {pyc_frac:.2f}")
    print()

# ============================================================
# Step 2: ε_bulk and K_ρ per pair
# ============================================================
adjacent_pairs = [(SECTIONS_DS[i], SECTIONS_DS[i+1])
                  for i in range(len(SECTIONS_DS)-1)]
total_pair     = (SECTIONS_DS[0], SECTIONS_DS[-1])
all_pairs      = adjacent_pairs + [total_pair]

hdr = (f"{'Pair':<30} {'|ΔQ|':>8} {'A_pyc':>9} "
       f"{'ε_bulk':>12} {'N²':>10} {'K_ρ':>12}")
print("\n" + "="*len(hdr))
print(hdr)
print(f"{'':30} {'(Sv)':>8} {'(km²)':>9} "
      f"{'(W kg⁻¹)':>12} {'(s⁻²)':>10} {'(m² s⁻¹)':>12}")
print("="*len(hdr))

pair_results = []
for (up, dn) in all_pairs:
    Q_up   = sec_data[up]["Q_dense"];  sQ_up = sec_data[up]["sQ_dense"]
    Q_dn   = sec_data[dn]["Q_dense"];  sQ_dn = sec_data[dn]["sQ_dense"]
    dQ_Sv  = Q_dn - Q_up
    sdQ_Sv = sQ_dn + sQ_up

    # pair-mean N² — average of the two bounding sections' window-N²
    N2_pair     = 0.5*(sec_data[up]["N2_mean"] + sec_data[dn]["N2_mean"])
    N2_pair_std = 0.5*(sec_data[up]["N2_std"]  + sec_data[dn]["N2_std"])
    db_pair = N2_pair * DELTA_H_M
    delta_sigma_equivalent = db_pair * rho0 / g

    W_pyc_mean  = 0.5*(sec_data[up]["W_pyc_m"]  + sec_data[dn]["W_pyc_m"])
    W_full_mean = 0.5*(sec_data[up]["W_full_m"] + sec_data[dn]["W_full_m"])

    try:
        A_polygon = _get_area(up, dn)
    except KeyError as e:
        print(f"  WARNING: {e} — skipping."); continue

    if np.isfinite(W_full_mean) and W_full_mean > 0:
        L_reach = A_polygon / W_full_mean
        A_pyc   = W_pyc_mean * L_reach
    else:
        L_reach = np.nan; A_pyc = np.nan

    if np.isnan(A_pyc) or A_pyc <= 0 or np.isnan(N2_pair) or N2_pair <= 0:
        eps = np.nan; seps = np.nan
        K   = np.nan; sK   = np.nan
    else:
        # Δb and Kρ use the same pair-mean N² over the same 100 m band.
        eps  = eps_bulk_from_dQ(abs(dQ_Sv)*1e6, db_pair, A_pyc)
        seps = eps * (sdQ_Sv / max(abs(dQ_Sv), 1e-6))
        K  = krho_from_eps(eps, N2_pair)
        sK = K * (sdQ_Sv / max(abs(dQ_Sv), 1e-6))

    is_total = (up == SECTIONS_DS[0] and dn == SECTIONS_DS[-1])

    pair_results.append(dict(
        label       = reach_label(up, dn, separator="→"),
        up=up, dn=dn,
        dQ_Sv       = dQ_Sv,
        sdQ_Sv      = sdQ_Sv,
        N2          = N2_pair,
        N2_std      = N2_pair_std,
        A_pyc       = A_pyc,
        A_polygon   = A_polygon,
        L_reach     = L_reach,
        W_pyc_km    = W_pyc_mean / 1e3,
        eps         = eps,
        seps        = seps,
        K           = K,
        sK          = sK,
        delta_b_m_s2 = db_pair,
        delta_H_m = DELTA_H_M,
        delta_sigma_equivalent_kg_m3 = delta_sigma_equivalent,
        delta_b_definition = "pair_mean_N2_times_delta_H",
        N2_window_half_width_m = N2_WINDOW_M,
        is_total    = is_total,
    ))

    print(f"{reach_label(up, dn, separator='→'):<30} {abs(dQ_Sv):>8.3f} "
          f"{A_pyc/1e6:>9.1f} "
          f"{eps:>12.3e} {N2_pair:>10.3e} {K:>12.3e}")

bulk_mixing_table = pd.DataFrame(pair_results)
save_table(bulk_mixing_table, "observed_bulk_mixing_zero_storage")

# ============================================================
# Step 3: requirement-only summary
# ============================================================
Q_north = abs(sec_data[SECTIONS_DS[-1]]["Q_dense"])
total_pr = next(pr for pr in pair_results if pr["is_total"])
dQ_obs   = abs(total_pr["dQ_Sv"])
eps_obs  = total_pr["eps"]
K_obs    = total_pr["K"]
print(f"\n{'='*70}")
print("  ZERO-STORAGE REQUIREMENT — total N→S control volume")
print(f"{'='*70}")
print(f"  Q_north                      = {Q_north:.3f} Sv")
print(f"  Observed |ΔQ|                = {dQ_obs:.3f} Sv"
      f"  ({dQ_obs/Q_north*100:.1f}% of Q_north)")
print(f"  ΔH (±{N2_WINDOW_M:.0f} m)                 = {DELTA_H_M:.0f} m")
print(f"  Δb = N²_win × ΔH             = {total_pr['delta_b_m_s2']:.4e} m s⁻²")
print(
    "  Equivalent Δσ₀ = ρ₀Δb/g     = "
    f"{total_pr['delta_sigma_equivalent_kg_m3']:.4f} kg m⁻³"
)
print(f"\n  PRIMARY  ε_bulk              = {eps_obs:.2e} W kg⁻¹")
print(f"\n  SECONDARY K_ρ_bulk           = {K_obs:.2e} m² s⁻¹")
print(f"  N²_win (pair mean, ±{N2_WINDOW_M:.0f} m)  = {total_pr['N2']:.3e} s⁻²")
