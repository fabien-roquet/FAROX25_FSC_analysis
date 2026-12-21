"""Standalone FAROX25 analysis stage."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
import xarray as xr
from matplotlib.lines import Line2D

from farox25_analysis.ssh_uncertainty import fixed_section_block_bootstrap

# ======== USER SETTINGS ========
USE_ANOMALIES = False   # if True: de-mean each transect before pooling
UPSAMPLE = 8            # internal interpolation only; regression uses real casts
COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"]  # per-transect colors in scatter
SSH_UNCERTAINTY_CONFIG = OBSERVATION_CONFIG["ssh_proxy_uncertainty"]
BOOTSTRAP_REPLICATES = int(SSH_UNCERTAINTY_CONFIG["bootstrap_replicates"])
BOOTSTRAP_RANDOM_SEED = int(SSH_UNCERTAINTY_CONFIG["bootstrap_random_seed"])
CAST_BLOCK_SIZE = int(SSH_UNCERTAINTY_CONFIG["cast_block_size"])
BLOCK_SIZE_SENSITIVITY = tuple(
    int(value) for value in SSH_UNCERTAINTY_CONFIG["block_size_sensitivity"]
)

# If not already defined from earlier cells:
try:
    sections = list(section_order)[:4]
except NameError:
    sections = ["FSC_North", "FSC_NF", "FSC_Center", "FSC_South"]

# ============================================================
#  Altimetry helpers (use same approach as ADT-comparison code)
# ============================================================
def _coord_name(mapping, options):
    for k in options:
        if k in mapping:
            return k
    raise KeyError(f"Missing coord among {options}")

def _normalize_lon_for_ds(lon_vals, ds_lon):
    lon_vals = np.asarray(lon_vals, float)
    lo, hi = float(np.nanmin(ds_lon)), float(np.nanmax(ds_lon))
    if lo >= 0 and np.any(lon_vals < 0):
        lon_vals = np.where(lon_vals < 0, lon_vals + 360.0, lon_vals)
    elif hi <= 180 and np.any(lon_vals > 180):
        lon_vals = np.where(lon_vals > 180, lon_vals - 360.0, lon_vals)
    return lon_vals

# altimetry dataset: prefer existing "sla", else open SLA_PATH
try:
    sla_da = sla
except NameError:
    try:
        SLA_PATH
    except NameError:
        raise RuntimeError("Please define either 'sla' (altimetry dataset) or 'SLA_PATH'.")
    sla_da = xr.open_dataset(SLA_PATH)

LAT = _coord_name(sla_da.coords, ["lat", "latitude"])
LON = _coord_name(sla_da.coords, ["lon", "longitude"])

def adt_along_line(date_str, lats, lons):
    """Sample ADT along a polyline on a given date (nearest in time)."""
    adt2d = sla_da["adt"].sel(time=np.datetime64(date_str), method="nearest")
    lons_use = _normalize_lon_for_ds(lons, sla_da[LON].values)
    return adt2d.interp(
        {
            LAT: xr.DataArray(lats, dims="p"),
            LON: xr.DataArray(lons_use, dims="p"),
        }
    ).values

# reference dates per section (as in your ADT-comparison script)
try:
    section_start_date
except NameError:
    first_day = str(np.array(sla_da["time"].values)[0])[:10]
    section_start_date = {s: first_day for s in sections}

# ============================================================
#  Hydro / geostrophic utilities
# ============================================================
def _section_xh(ds, upsample=UPSAMPLE):
    x = np.asarray(ds["distance"].values, float)
    xmin, xmax = float(np.nanmin(x)), float(np.nanmax(x))
    return np.linspace(xmin, xmax, max(60, int(len(x) * upsample)))

def _mask_below_bottom_interp(ds, xh, zh):
    rd = ds.attrs.get("regdist", None)
    rb = ds.attrs.get("regbat", None)
    if rd is None or rb is None or np.size(rd) == 0 or np.size(rb) == 0:
        return np.zeros((len(zh), len(xh)), bool)
    bottom = np.interp(xh, np.asarray(rd, float), np.asarray(rb, float))
    ZH, XH = np.meshgrid(zh, xh, indexing="ij")
    return ZH > bottom

def _pycnocline_depth_along_transect(ds, xh, zh, iso=27.8):
    hi = ds[["sigma"]].interp(distance=xh, depth=zh, method="linear")
    SIG = np.asarray(hi["sigma"].values, float)
    SIG[_mask_below_bottom_interp(ds, xh, zh)] = np.nan
    D = np.full(len(xh), np.nan, float)

    for j in range(len(xh)):
        col = SIG[:, j]
        m = np.isfinite(col)
        if np.count_nonzero(m) < 2:
            continue

        zc = zh
        diff = col - iso
        m2 = m[:-1] & m[1:]
        cross = m2 & (
            ((diff[:-1] <= 0) & (diff[1:] >= 0)) |
            ((diff[:-1] >= 0) & (diff[1:] <= 0))
        )
        idx = np.where(cross)[0]
        if idx.size == 0:
            continue

        cand = []
        for k in idx:
            s0, s1 = col[k], col[k + 1]
            z0, z1 = zc[k], zc[k + 1]
            if np.isfinite(s0) and np.isfinite(s1) and (s1 != s0):
                cand.append(z0 + (iso - s0) * (z1 - z0) / (s1 - s0))
        if cand:
            D[j] = np.nanmin(cand)

    return D  # m (+down)

# Geostrophic SSH helper
g = 9.81
Omega = 7.292115e-5
R_earth = 6371000.0

def coriolis(lat_deg):
    return 2 * Omega * np.sin(np.deg2rad(lat_deg))

def great_circle_steps(lon, lat):
    lam = np.deg2rad(lon)
    phi = np.deg2rad(lat)
    dlam = np.diff(lam)
    dphi = np.diff(phi)
    dx = R_earth * np.cos(0.5 * (phi[1:] + phi[:-1])) * dlam
    dy = R_earth * dphi
    return np.r_[0.0, np.cumsum(np.hypot(dx, dy))]  # m

def _vel_mps(da, force_cm_to_m=True):
    U = np.asarray(da.values, float)
    units = str(da.attrs.get("units", "")).lower()
    if force_cm_to_m or "cm" in units:
        U = U / 100.0
    return U

def _surface_1d(Unz, z, how="shallowest", zavg_max=100.0):
    nz, nx = Unz.shape
    u = np.full(nx, np.nan, float)

    if how == "shallowest":
        for j in range(nx):
            col = Unz[:, j]
            ii = np.where(np.isfinite(col))[0]
            if ii.size:
                u[j] = col[ii[0]]
    elif how == "avg0-100m":
        m = (z >= 0) & (z <= zavg_max)
        u = np.nanmean(Unz[m, :], axis=0) if np.any(m) else u
    else:
        raise ValueError("how must be 'shallowest' or 'avg0-100m'")

    return u

def geossh_along_section(ds, upsample=8, collapse="shallowest", zavg_max=100.0):
    xh = _section_xh(ds, upsample=upsample)
    lon_line = np.interp(xh, ds["distance"].values, ds["lon"].values)
    lat_line = np.interp(xh, ds["distance"].values, ds["lat"].values)
    z = np.asarray(ds["depth"].values, float)
    zh = np.linspace(z.min(), z.max(), max(60, int(len(z) * upsample)))
    hi = ds[["absgvel"]].interp(distance=xh, depth=zh, method="linear")
    Unz = _vel_mps(hi["absgvel"], force_cm_to_m=True)  # (z,x)
    u1d = _surface_1d(Unz, zh, how=collapse, zavg_max=zavg_max)
    s_m = great_circle_steps(lon_line, lat_line)
    f = coriolis(lat_line)
    d_eta_ds = (f / g) * u1d
    eta_rel = np.zeros_like(s_m)

    good = np.isfinite(d_eta_ds)
    if np.count_nonzero(good) >= 2:
        idx = np.where(good)[0]
        for a0, b0 in zip(idx[:-1], idx[1:]):
            eta_rel[b0] = eta_rel[a0] + 0.5 * (d_eta_ds[a0] + d_eta_ds[b0]) * (s_m[b0] - s_m[a0])

        mask = ~good
        if mask.any():
            eta_rel[mask] = np.interp(
                np.flatnonzero(mask),
                np.flatnonzero(~mask),
                eta_rel[~mask]
            )

    return xh, lon_line, lat_line, eta_rel  # SSH up to const

# ============================================================
#  Build pooled arrays (SSH vs pycnocline depth)
# ============================================================
all_eta = []
all_D = []
colors_by_point = []
native_cast_rows = []
section_cast_samples = {}

for i, sec in enumerate(sections):
    ds = combined_datasets[sec]

    # --- Geostrophic SSH anchored to ADT mean ---
    if "out" in globals() and sec in out and "eta" in out[sec]:
        eta_geo = np.asarray(out[sec]["eta"], float)
        xh = _section_xh(ds, upsample=UPSAMPLE)
        if eta_geo.size != xh.size:
            x0 = _section_xh(ds, upsample=len(eta_geo) / len(ds["distance"]))
            eta_geo = np.interp(xh, x0, eta_geo)
    else:
        xh, lon_line, lat_line, eta_rel = geossh_along_section(ds, upsample=UPSAMPLE)

        ref_day = section_start_date.get(
            sec,
            str(np.array(sla_da["time"].values)[0])[:10]
        )
        adt_line = adt_along_line(ref_day, lat_line, lon_line)
        eta_ref_mean = np.nanmean(adt_line)

        eta_geo = eta_rel - np.nanmean(eta_rel) + eta_ref_mean

    # Evaluate both quantities only at actual CTD casts. The dense internal
    # interpolation supports extraction but does not create regression samples.
    station_x = np.asarray(ds.attrs.get("stations", []), float)
    station_x = station_x[np.isfinite(station_x)]
    if station_x.size == 0:
        raise RuntimeError(f"{sec}: no native cast positions available for SSH regression.")

    z = ds["depth"].values
    zh = np.linspace(z.min(), z.max(), max(60, int(len(z) * UPSAMPLE)))
    D = _pycnocline_depth_along_transect(ds, station_x, zh, iso=27.8)
    eta_cast = np.interp(station_x, xh, eta_geo)

    m = np.isfinite(eta_cast) & np.isfinite(D)
    if np.count_nonzero(m) < 3:
        continue

    x = eta_cast[m]
    y = D[m]
    cast_distance = station_x[m]

    if USE_ANOMALIES:
        x = x - np.nanmean(x)
        y = y - np.nanmean(y)

    all_eta.append(x)
    all_D.append(y)
    colors_by_point.extend([COLORS[i % len(COLORS)]] * x.size)
    section_cast_samples[sec] = (x, y)
    native_cast_rows.extend(
        {
            "section_id": sec,
            "section": section_label(sec),
            "distance_km": distance,
            "geostrophic_ssh_m": eta,
            "interface_depth_m": depth,
        }
        for distance, eta, depth in zip(cast_distance, x, y, strict=True)
    )

# Flatten pooled arrays
if len(all_eta) == 0:
    raise RuntimeError("No valid SSH–pycnocline pairs found to pool.")

X_all = np.concatenate(all_eta)
Y_all = np.concatenate(all_D)
colors_by_point = np.array(colors_by_point)

# ============================================================
#  Fit one line: D = a + b * SSH
# ============================================================
X = sm.add_constant(X_all)
fit = sm.OLS(Y_all, X, missing="drop").fit()
a, b = float(fit.params[0]), float(fit.params[1])
yhat = fit.predict(X)
resid = Y_all - yhat
R = np.corrcoef(X_all, Y_all)[0, 1]
R2 = float(fit.rsquared)
RMSE = float(np.sqrt(np.nanmean(resid**2)))
N = int(np.count_nonzero(np.isfinite(X_all) & np.isfinite(Y_all)))

bootstrap_coefficients = fixed_section_block_bootstrap(
    section_cast_samples,
    replicates=BOOTSTRAP_REPLICATES,
    block_size=CAST_BLOCK_SIZE,
    random_seed=BOOTSTRAP_RANDOM_SEED,
)
bootstrap_intercept = bootstrap_coefficients[:, 0]
bootstrap_slope = bootstrap_coefficients[:, 1]
bootstrap_summary = {
    "intercept_standard_deviation_m": float(np.std(bootstrap_intercept, ddof=1)),
    "slope_standard_deviation_m_per_m": float(np.std(bootstrap_slope, ddof=1)),
    "intercept_slope_correlation": float(
        np.corrcoef(bootstrap_intercept, bootstrap_slope)[0, 1]
    ),
    "intercept_p16_m": float(np.quantile(bootstrap_intercept, 0.16)),
    "intercept_p84_m": float(np.quantile(bootstrap_intercept, 0.84)),
    "slope_p16_m_per_m": float(np.quantile(bootstrap_slope, 0.16)),
    "slope_p84_m_per_m": float(np.quantile(bootstrap_slope, 0.84)),
}
block_sensitivity_rows = []
for block_size in BLOCK_SIZE_SENSITIVITY:
    sensitivity_coefficients = (
        bootstrap_coefficients
        if block_size == CAST_BLOCK_SIZE
        else fixed_section_block_bootstrap(
            section_cast_samples,
            replicates=BOOTSTRAP_REPLICATES,
            block_size=block_size,
            random_seed=BOOTSTRAP_RANDOM_SEED,
        )
    )
    sensitivity_slope = sensitivity_coefficients[:, 1]
    block_sensitivity_rows.append(
        {
            "block_size_casts": block_size,
            "selected": block_size == CAST_BLOCK_SIZE,
            "replicates": BOOTSTRAP_REPLICATES,
            "slope_standard_deviation_m_per_m": np.std(
                sensitivity_slope, ddof=1
            ),
            "slope_p16_m_per_m": np.quantile(sensitivity_slope, 0.16),
            "slope_p84_m_per_m": np.quantile(sensitivity_slope, 0.84),
        }
    )

print(f"Pooled fit (all transects, {'anomalies' if USE_ANOMALIES else 'raw'}):")
print(f"  D = a + b * SSH  →  a = {a:+.3f} m,  b = {b:+.1f} m/m")
print(f"  Pearson r = {R:+.3f},  R² = {R2:.3f},  RMSE = {RMSE:.2f} m,  N = {N}")
print(
    "  fixed-section cast-block bootstrap: "
    f"sigma(b) = {bootstrap_summary['slope_standard_deviation_m_per_m']:.1f} m/m, "
    f"block = {CAST_BLOCK_SIZE} casts, replicates = {BOOTSTRAP_REPLICATES}"
)

regression_summary = pd.DataFrame(
    [
        dict(
            response="pycnocline_depth_m",
            predictor="geostrophic_ssh_m",
            anomalies=USE_ANOMALIES,
            intercept_m=a,
            intercept_standard_error_m=float(fit.bse[0]),
            slope_m_per_m=b,
            slope_standard_error_m_per_m=float(fit.bse[1]),
            predictor_mean_m=float(np.nanmean(X_all)),
            response_mean_m=float(np.nanmean(Y_all)),
            pearson_r=R,
            r_squared=R2,
            rmse_m=RMSE,
            sample_size=N,
            input_sampling="native_casts",
            bootstrap_method="fixed_section_moving_cast_blocks",
            bootstrap_block_size_casts=CAST_BLOCK_SIZE,
            bootstrap_replicates=BOOTSTRAP_REPLICATES,
            bootstrap_random_seed=BOOTSTRAP_RANDOM_SEED,
            **bootstrap_summary,
        )
    ]
)
save_table(regression_summary, "observed_ssh_pycnocline_regression")
save_table(pd.DataFrame(native_cast_rows), "observed_ssh_pycnocline_native_casts")
save_table(
    pd.DataFrame(
        {
            "replicate": np.arange(BOOTSTRAP_REPLICATES),
            "intercept_m": bootstrap_intercept,
            "slope_m_per_m": bootstrap_slope,
        }
    ),
    "observed_ssh_pycnocline_block_bootstrap",
)
save_table(
    pd.DataFrame(block_sensitivity_rows),
    "observed_ssh_pycnocline_block_sensitivity",
)

# ============================================================
#  Plot pooled scatter + single regression line
# ============================================================
fig, ax = plt.subplots(figsize=(7, 7))

# scatter, lightly transparent, colored by section
ax.scatter(X_all, Y_all, s=12, c=colors_by_point, alpha=0.25, edgecolors="none")

# regression line across data range
xx = np.linspace(np.nanmin(X_all), np.nanmax(X_all), 200)
yy = a + b * xx
ax.plot(xx, yy, "k-", lw=2.0, label=f"Fit: D = {a:+.1f} + {b:.0f}·SSH")

# cosmetics
ax.grid(True, alpha=0.3)
ax.set_xlabel("Geostrophic SSH (m)" + (" — anomalies" if USE_ANOMALIES else ""), fontsize=12)
ax.set_ylabel("Pycnocline depth σ₀=27.8 (m)" + (" — anomalies" if USE_ANOMALIES else ""), fontsize=12)

# manual legend for colors → section names
handles = [
    Line2D([0], [0], marker="o", color="none",
           markerfacecolor=COLORS[i % len(COLORS)],
           markersize=8, label=section_label(sections[i]))
    for i in range(len(sections))
]
handles.append(Line2D([0], [0], color="k", lw=2, label="Pooled fit"))

leg = ax.legend(handles=handles, frameon=False, ncol=1, loc="upper left", fontsize=12)

# statistics text below legend
stats_text = (
    f"r = {R:+.3f}\n"
    f"R² = {R2:.3f}\n"
    f"RMSE = {RMSE:.2f} m\n"
    f"a = {a:+.3f} m\n"
    f"b = {b:+.1f} m/m"
)

ax.text(
    0.7, 0.3, stats_text,
    transform=ax.transAxes,
    ha="left", va="top",
    fontsize=12,
    bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.8, edgecolor="0.7")
)

plt.tight_layout()
save_all_figures("observed_ssh_pycnocline_regression")
plt.show()
