"""Standalone FAROX25 analysis stage."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from farox25_analysis.ssh_uncertainty import integrated_volume_draws

# ==========================================================
# 0) BASIC SETTINGS & INPUTS
# ==========================================================
GEBCO_NC = data_path("Bathymetry/gebco_2025_n64.4788_s58.0627_w-10.2173_e0.3955.nc")

# Toggle whether to plot the total volume (union of all areas)
SHOW_TOTAL_VOLUME = True

# sections to define areas (adjacent transects)
try:
    SECTIONS = list(section_order)
except NameError:
    SECTIONS = ["FSC_South", "FSC_Center", "FSC_NF", "FSC_North"]

# Regression from pooled SSH–pycnocline fit: D = a + b·SSH
A_POOL    = float(a)
B_POOL    = float(b)
RMSE_POOL = float(RMSE)   # RMSE of D (m) from your pooled fit
print(f"[fit] D = a + b·SSH  with  a={A_POOL:+.3f} m,  b={B_POOL:+.1f} m/m,  RMSE={RMSE_POOL:.2f} m")

# Cruise time window: [min(section_start_date) - 7 d, max + 7 d]
if isinstance(section_start_date, dict):
    t_vals = pd.to_datetime(list(section_start_date.values()))
else:
    t_vals = pd.to_datetime(section_start_date)

t_cruise_min = t_vals.min()
t_cruise_max = t_vals.max()
t_start = t_cruise_min - pd.Timedelta(days=7)
t_end   = t_cruise_max + pd.Timedelta(days=7)
print(f"Time window for volumes: {t_start.date()} to {t_end.date()}")

# ==========================================================
# 1) HELPER FUNCTIONS
# ==========================================================
def _coord_name(mapping, options):
    for k in options:
        if k in mapping:
            return k
    raise KeyError(f"Missing coord among {options}")

def _normalize_lon_for_ds(lon_vals, ds_lon):
    """Put lon_vals into same range as ds_lon (0–360 or -180–180)."""
    lon_vals = np.asarray(lon_vals, float)
    lo, hi = float(np.nanmin(ds_lon)), float(np.nanmax(ds_lon))
    if lo >= 0 and np.any(lon_vals < 0):
        lon_vals = np.where(lon_vals < 0, lon_vals + 360.0, lon_vals)
    elif hi <= 180 and np.any(lon_vals > 180):
        lon_vals = np.where(lon_vals > 180, lon_vals - 360.0, lon_vals)
    return lon_vals

from farox25_analysis.control_volumes import (
    center_latitude_cell_areas as cell_areas_sphere,
    observed_reaches,
    polygon_mask,
)

# ==========================================================
# 2) BUILD POLYGONS & DOMAIN
# ==========================================================
polys = observed_reaches(combined_datasets, SECTIONS, npts=500)

all_lon = np.concatenate([p["lon"] for p in polys])
all_lat = np.concatenate([p["lat"] for p in polys])
PAD_DEG = 0.3
lon_min, lon_max = float(np.nanmin(all_lon))-PAD_DEG, float(np.nanmax(all_lon))+PAD_DEG
lat_min, lat_max = float(np.nanmin(all_lat))-PAD_DEG, float(np.nanmax(all_lat))+PAD_DEG

# ==========================================================
# 3) ALT + GEBCO ON COMMON GRID
# ==========================================================
# --- altimetry dataset ---
try:
    sla_da = sla
except NameError:
    sla_da = xr.open_dataset(SLA_PATH)

LAT_a = _coord_name(sla_da.coords, ["lat","latitude"])
LON_a = _coord_name(sla_da.coords, ["lon","longitude"])

lon_a_vals = sla_da[LON_a].values
if lon_a_vals.max() > 180:
    lon_a_new = ((lon_a_vals + 180) % 360) - 180
    sla_da = sla_da.assign_coords({LON_a: lon_a_new}).sortby(LON_a)

# restrict in space + time
adt0 = sla_da["adt"].isel(time=0)
lon1d_a = adt0[LON_a].values
lat1d_a = adt0[LAT_a].values

lon_slice_a = slice(lon_min, lon_max) if lon1d_a[0] < lon1d_a[-1] else slice(lon_max, lon_min)
lat_slice_a = slice(lat_min, lat_max) if lat1d_a[0] < lat1d_a[-1] else slice(lat_max, lat_min)

alt_sub = sla_da.sel(
    {LON_a: lon_slice_a, LAT_a: lat_slice_a, "time": slice(t_start, t_end)}
)
ETA_all = alt_sub["adt"].values         # (Nt, Ny, Nx)
ERR_all = alt_sub["err_sla"].values     # same shape
time_vec = pd.to_datetime(alt_sub["time"].values)

lon_sub = alt_sub[LON_a].values
lat_sub = alt_sub[LAT_a].values
Lon2d, Lat2d = np.meshgrid(lon_sub, lat_sub)

# --- GEBCO on this grid (depth positive down) ---
ds_b = xr.open_dataset(GEBCO_NC)
LON_b = ds_b["lon"].values
if LON_b.max() > 180:
    LON_b = ((LON_b + 180) % 360) - 180
    ds_b  = ds_b.assign_coords(lon=LON_b).sortby("lon")

sub_b = ds_b.sel(lon=slice(lon_min, lon_max), lat=slice(lat_min, lat_max))
elev_on_alt = sub_b["elevation"].interp(
    lat=xr.DataArray(lat_sub, dims=("lat",)),
    lon=xr.DataArray(lon_sub, dims=("lon",))
).values   # negative for ocean
Hmap = np.where(np.isfinite(elev_on_alt) & (elev_on_alt < 0.0),
                -elev_on_alt, np.nan)   # m, positive down

# --- cell areas on alt grid ---
A_cell = cell_areas_sphere(Lon2d, Lat2d)   # m²

# --- polygon masks on alt grid ---
area_names = [p["name"] for p in polys]
area_display_labels = {p["name"]: p["display_name"] for p in polys}
poly_masks = {p["name"]: polygon_mask(Lon2d, Lat2d, p["lon"], p["lat"]) for p in polys}
union_mask = np.any(np.stack(list(poly_masks.values()), axis=0), axis=0)

# ==========================================================
# 4) VOLUME TIME SERIES + SEPARATE UNCERTAINTIES
# ==========================================================
Nt, Ny, Nx = ETA_all.shape

V_area = {name: np.full(Nt, np.nan) for name in area_names}
Nboot = len(bootstrap_coefficients)
V_bootstrap_area = {
    name: np.full((Nboot, Nt), np.nan, dtype=float) for name in area_names
}

# three components per area
SigV_alt_area   = {name: np.full(Nt, np.nan) for name in area_names}
SigV_calibration_area = {name: np.full(Nt, np.nan) for name in area_names}
SigV_rmse_area  = {name: np.full(Nt, np.nan) for name in area_names}
SigV_tot_area   = {name: np.full(Nt, np.nan) for name in area_names}

# optional total
V_total = np.full(Nt, np.nan)
V_bootstrap_total = np.full((Nboot, Nt), np.nan, dtype=float)
SigV_alt_total  = np.full(Nt, np.nan)
SigV_calibration_total = np.full(Nt, np.nan)
SigV_rmse_total = np.full(Nt, np.nan)
SigV_tot_total  = np.full(Nt, np.nan)


for it in range(Nt):
    ETA = ETA_all[it, :, :]          # SSH (m)
    ERR = ERR_all[it, :, :]          # σ_SSH (m)

    # Pycnocline depth and components of its error
    D_est       = A_POOL + B_POOL * ETA          # m
    D_sigma_alt = np.abs(B_POOL) * ERR           # m (from altimetry only)

    # Valid where pyc in water column
    valid = (
        np.isfinite(D_est) &
        np.isfinite(Hmap) &
        (Hmap > 0.0) &
        (D_est >= 0.0) &
        (D_est <= Hmap)
    )

    # thickness (bottom - pycnocline)
    thickness = np.where(valid, Hmap - D_est, 0.0)  # m

    # ---- per-area volumes + uncertainties ----
    for name in area_names:
        maskA = valid & poly_masks[name]
        if not np.any(maskA):
            continue

        A_cells = A_cell[maskA]

        # Volume: V = Σ (thickness * A_cell)
        V = np.sum(thickness[maskA] * A_cells)  # m³

        # 1) Altimetry part: treat as uncorrelated between cells
        sigma_th_alt = D_sigma_alt[maskA]                          # m
        sigmaV_alt   = np.sqrt(np.sum((sigma_th_alt * A_cells) ** 2))  # m³

        # 2) Calibration part: the same native-cast block-bootstrap relation
        # is applied to every day, preserving its temporal covariance.
        domainA = (
            np.isfinite(ETA)
            & np.isfinite(Hmap)
            & (Hmap > 0.0)
            & poly_masks[name]
        )
        V_draws = integrated_volume_draws(
            ETA[domainA],
            Hmap[domainA],
            A_cell[domainA],
            bootstrap_coefficients,
        )
        sigmaV_calibration = np.std(V_draws, ddof=1)

        # 3) Pointwise structural prediction scatter. This remains useful for
        # absolute-volume context but is not treated as fresh daily noise in
        # the window tendency.
        A_area = np.sum(A_cells)                    # m²
        sigmaV_rmse = RMSE_POOL * A_area           # m³

        # 4) Conservative absolute-volume prediction uncertainty.
        sigmaV_tot = np.sqrt(sigmaV_alt**2 + sigmaV_rmse**2)

        V_area[name][it]        = V
        V_bootstrap_area[name][:, it] = V_draws
        SigV_alt_area[name][it] = sigmaV_alt
        SigV_calibration_area[name][it] = sigmaV_calibration
        SigV_rmse_area[name][it]= sigmaV_rmse
        SigV_tot_area[name][it] = sigmaV_tot

    # ---- total (union of all areas) ----
    if SHOW_TOTAL_VOLUME:
        mask_all = valid & union_mask
        if np.any(mask_all):
            A_cells_all = A_cell[mask_all]
            V_tot = np.sum(thickness[mask_all] * A_cells_all)

            # altimetry part
            sigma_th_alt_all = D_sigma_alt[mask_all]
            sigmaV_alt_all   = np.sqrt(np.sum((sigma_th_alt_all * A_cells_all) ** 2))

            domain_all = (
                np.isfinite(ETA)
                & np.isfinite(Hmap)
                & (Hmap > 0.0)
                & union_mask
            )
            V_draws_all = integrated_volume_draws(
                ETA[domain_all],
                Hmap[domain_all],
                A_cell[domain_all],
                bootstrap_coefficients,
            )
            sigmaV_calibration_all = np.std(V_draws_all, ddof=1)

            # RMSE part, correlated over union
            A_union = np.sum(A_cells_all)
            sigmaV_rmse_all = RMSE_POOL * A_union

            sigmaV_tot_all = np.sqrt(sigmaV_alt_all**2 + sigmaV_rmse_all**2)

            V_total[it]        = V_tot
            V_bootstrap_total[:, it] = V_draws_all
            SigV_alt_total[it] = sigmaV_alt_all
            SigV_calibration_total[it] = sigmaV_calibration_all
            SigV_rmse_total[it]= sigmaV_rmse_all
            SigV_tot_total[it] = sigmaV_tot_all

# convert to km³ for plotting
scale_vol = 1e-9
V_area_km3 = {k: v * scale_vol for k, v in V_area.items()}

SigV_alt_area_km3   = {k: s * scale_vol for k, s in SigV_alt_area.items()}
SigV_calibration_area_km3 = {
    k: s * scale_vol for k, s in SigV_calibration_area.items()
}
SigV_rmse_area_km3  = {k: s * scale_vol for k, s in SigV_rmse_area.items()}
SigV_tot_area_km3   = {k: s * scale_vol for k, s in SigV_tot_area.items()}

V_total_km3        = V_total * scale_vol
SigV_alt_total_km3 = SigV_alt_total * scale_vol
SigV_calibration_total_km3 = SigV_calibration_total * scale_vol
SigV_rmse_total_km3= SigV_rmse_total * scale_vol
SigV_tot_total_km3 = SigV_tot_total * scale_vol

volume_timeseries = pd.DataFrame({"date": pd.to_datetime(time_vec)})
for name in area_names:
    key = name.lower().replace(" ", "_").replace("→", "_to_")
    volume_timeseries[f"{key}_volume_km3"] = V_area_km3[name]
    volume_timeseries[f"{key}_adt_mapping_uncertainty_km3"] = (
        SigV_alt_area_km3[name]
    )
    volume_timeseries[f"{key}_calibration_uncertainty_km3"] = (
        SigV_calibration_area_km3[name]
    )
    volume_timeseries[f"{key}_structural_prediction_scatter_km3"] = (
        SigV_rmse_area_km3[name]
    )
    volume_timeseries[f"{key}_combined_uncertainty_km3"] = SigV_tot_area_km3[name]
if SHOW_TOTAL_VOLUME:
    volume_timeseries["total_volume_km3"] = V_total_km3
    volume_timeseries["total_adt_mapping_uncertainty_km3"] = SigV_alt_total_km3
    volume_timeseries["total_calibration_uncertainty_km3"] = (
        SigV_calibration_total_km3
    )
    volume_timeseries["total_structural_prediction_scatter_km3"] = (
        SigV_rmse_total_km3
    )
    volume_timeseries["total_combined_uncertainty_km3"] = SigV_tot_total_km3
save_table(volume_timeseries, "observed_dense_layer_volume_timeseries")

# ==========================================================
# 5) PLOT: VOLUME TIME SERIES + SEPARATE UNCERTAINTY BANDS
# ==========================================================
fig, ax = plt.subplots(figsize=(10, 5))

colors = ["C0", "C1", "C2", "C3"]

for i, name in enumerate(area_names):
    col = colors[i % len(colors)]
    Vt    = V_area_km3[name]
    sig_alt  = SigV_alt_area_km3[name]
    sig_rmse = SigV_rmse_area_km3[name]
    sig_tot  = SigV_tot_area_km3[name]

    # central line
    ax.plot(time_vec, Vt, color=col, lw=2, label=area_display_labels[name])

    # RMSE-only band (darkest, inner)
    ax.fill_between(time_vec, Vt - sig_rmse, Vt + sig_rmse,
                    color=col, alpha=0.25, linewidth=0)

    # Altimetry-only band (medium)
    ax.fill_between(time_vec, Vt - sig_alt, Vt + sig_alt,
                    color=col, alpha=0.16, linewidth=0)

    # Combined band (lightest, outer)
    ax.fill_between(time_vec, Vt - sig_tot, Vt + sig_tot,
                    color=col, alpha=0.08, linewidth=0)

if SHOW_TOTAL_VOLUME:
    Vt    = V_total_km3
    sig_alt  = SigV_alt_total_km3
    sig_rmse = SigV_rmse_total_km3
    sig_tot  = SigV_tot_total_km3

    ax.plot(time_vec, Vt, color="k", lw=2.5, label="Total (all areas)")
    ax.fill_between(time_vec, Vt - sig_rmse, Vt + sig_rmse,
                    color="k", alpha=0.25, linewidth=0)
    ax.fill_between(time_vec, Vt - sig_alt, Vt + sig_alt,
                    color="k", alpha=0.16, linewidth=0)
    ax.fill_between(time_vec, Vt - sig_tot, Vt + sig_tot,
                    color="k", alpha=0.08, linewidth=0)

ax.set_xlabel("Date")
ax.set_ylabel("Dense-layer volume (km³)")
ax.set_title(
    "Dense-layer volume per area and total\n"
    "(pyc from altimetry; separate uncertainty bands: alt, RMSE, combined)"
)
ax.grid(True, alpha=0.3)

# Legend: first for areas (lines) ...
handles1, labels1 = ax.get_legend_handles_labels()
leg1 = ax.legend(handles1, labels1, frameon=False, ncol=1, loc="center right")

# ... then add a second legend explaining the three bands
#patch_rmse = Patch(facecolor="k", alpha=0.25, label="RMSE-only band", edgecolor="none")
#patch_alt  = Patch(facecolor="k", alpha=0.16, label="Altimetry-only band", edgecolor="none")
#patch_tot  = Patch(facecolor="k", alpha=0.08, label="Combined (alt+RMSE)", edgecolor="none")
#leg2 = ax.legend(handles=[patch_rmse, patch_alt, patch_tot], frameon=False, loc="lower right", title="Uncertainty bands")
ax.add_artist(leg1)

fig.autofmt_xdate()
plt.tight_layout()
save_all_figures("observed_dense_layer_volume_timeseries")
plt.show()
