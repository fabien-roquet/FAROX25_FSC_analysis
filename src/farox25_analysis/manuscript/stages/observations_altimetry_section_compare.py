"""Standalone FAROX25 analysis stage."""

import numpy as np
import xarray as xr
import matplotlib.pyplot as plt

try:
    section_start_date
except NameError:
    section_start_date = {
        "FSC_North":  "2025-07-04",
        "FSC_NF":     "2025-07-06",
        "FSC_Center": "2025-07-07",
        "FSC_South":  "2025-07-08",
    }

# ================= geostrophic SSH from 1-D surface velocity =================
g = 9.81
Omega = 7.292115e-5
R = 6371000.0

def coriolis(lat_deg):
    return 2 * Omega * np.sin(np.deg2rad(lat_deg))

def great_circle_steps(lon, lat):
    lam = np.deg2rad(lon); phi = np.deg2rad(lat)
    dlam = np.diff(lam); dphi = np.diff(phi)
    dx = R * np.cos(0.5 * (phi[1:] + phi[:-1])) * dlam
    dy = R * dphi
    return np.r_[0.0, np.cumsum(np.hypot(dx, dy))]  # m

def _section_xh(ds, upsample=8):
    x = np.asarray(ds["distance"].values, float)
    xmin, xmax = float(np.nanmin(x)), float(np.nanmax(x))
    return np.linspace(xmin, xmax, max(60, int(len(x) * upsample)))

def _vel_mps(da, force_cm_to_m=True):
    U = np.asarray(da.values, float)
    units = str(da.attrs.get("units", "")).lower()
    if force_cm_to_m or "cm" in units:
        U = U / 100.0
    return U  # signed normal velocity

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
        if np.any(m):
            u[:] = np.nanmean(Unz[m, :], axis=0)
    else:
        raise ValueError("how must be 'shallowest' or 'avg0-100m'")
    return u

def ssh_from_section_geostrophy(ds, upsample=8, eta_ref_mean=None,
                                collapse="shallowest", zavg_max=100.0):
    # along-track lon/lat at high res
    xh = _section_xh(ds, upsample=upsample)
    lon_line = np.interp(xh, ds["distance"].values, ds["lon"].values)
    lat_line = np.interp(xh, ds["distance"].values, ds["lat"].values)

    # section to (z,x)
    z  = np.asarray(ds["depth"].values, float)
    zh = np.linspace(z.min(), z.max(), max(60, int(len(z) * upsample)))
    hi = ds[["absgvel"]].interp(distance=xh, depth=zh, method="linear")
    Unz = _vel_mps(hi["absgvel"], force_cm_to_m=True)  # (z,x)

    # collapse to 1-D surface proxy u(x)
    u1d = _surface_1d(Unz, zh, how=collapse, zavg_max=zavg_max)

    # integrate ∂η/∂s = (f/g) u
    s_m = great_circle_steps(lon_line, lat_line)
    f   = coriolis(lat_line)
    d_eta_ds = (f / g) * u1d
    eta_rel = np.zeros_like(s_m)
    good = np.isfinite(d_eta_ds)
    if np.count_nonzero(good) >= 2:
        idx = np.where(good)[0]
        for a, b in zip(idx[:-1], idx[1:]):
            eta_rel[b] = eta_rel[a] + 0.5 * (d_eta_ds[a] + d_eta_ds[b]) * (s_m[b] - s_m[a])
        mask = ~good
        if mask.any():
            eta_rel[mask] = np.interp(
                np.flatnonzero(mask),
                np.flatnonzero(~mask),
                eta_rel[~mask]
            )

    # anchor to given mean (e.g., ADT mean along the line)
    if eta_ref_mean is not None and np.isfinite(eta_ref_mean):
        eta = eta_rel - np.nanmean(eta_rel) + float(eta_ref_mean)
    else:
        eta = eta_rel
    return dict(s_m=s_m, lon=lon_line, lat=lat_line,
                eta=eta, eta_rel=eta_rel, u1d=u1d)

# ================= altimetry sampling (ADT + error) =================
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

sla_ds = xr.open_dataset(SLA_PATH)
LAT = _coord_name(sla_ds.coords, ["lat", "latitude"])
LON = _coord_name(sla_ds.coords, ["lon", "longitude"])

def adt_and_err_along_line(date_str, lats, lons):
    """
    Sample ADT and its standard error (err_sla) along a polyline on a given date.
    Returns (adt_line, err_line), both in meters, 1D arrays of length len(lats).
    """
    t_sel = np.datetime64(date_str)
    adt2d = sla_ds["adt"].sel(time=t_sel, method="nearest")
    err2d = sla_ds["err_sla"].sel(time=t_sel, method="nearest")  # std error [m]

    lons_use = _normalize_lon_for_ds(lons, sla_ds[LON].values)

    adt_line = adt2d.interp(
        {LAT: xr.DataArray(lats, dims="p"),
         LON: xr.DataArray(lons_use, dims="p")}
    ).values

    err_line = err2d.interp(
        {LAT: xr.DataArray(lats, dims="p"),
         LON: xr.DataArray(lons_use, dims="p")}
    ).values

    return adt_line, err_line

# ================= run for your 4 sections =================
sections = list(section_order)[:4]

out = {}
adt_lines = {}
adt_err_lines = {}
s_coords_km = {}

for sec in sections:
    ds = combined_datasets[sec]

    # along-track geometry
    xh = _section_xh(ds, upsample=8)
    lon_line = np.interp(xh, ds["distance"].values, ds["lon"].values)
    lat_line = np.interp(xh, ds["distance"].values, ds["lat"].values)
    s_km = great_circle_steps(lon_line, lat_line) / 1000.0
    s_coords_km[sec] = s_km

    # ADT and error along the section on its reference date
    day = section_start_date.get(sec, str(np.array(sla_ds["time"].values)[0])[:10])
    adt_line, err_line = adt_and_err_along_line(day, lat_line, lon_line)
    adt_lines[sec] = adt_line
    adt_err_lines[sec] = err_line

    # integrate geostrophic SSH and anchor to ADT mean
    out[sec] = ssh_from_section_geostrophy(
        ds, upsample=8,
        eta_ref_mean=np.nanmean(adt_line),
        collapse="shallowest", zavg_max=100.0
    )

# ======= color palette: fixed color per transect =======
COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"]

# ================= one figure per transect =================
for i, sec in enumerate(sections):
    s_km = s_coords_km[sec]
    col = COLORS[i % len(COLORS)]

    fig, ax = plt.subplots(figsize=(9.0, 4.5))

    # geostrophic SSH (solid)
    ax.plot(
        s_km,
        out[sec]["eta"],
        lw=2.0,
        color=col,
        label=f"{sec} geostrophic SSH"
    )

    # ADT + error "cloud"
    adt_line = adt_lines[sec]
    err_line = adt_err_lines[sec]

    ax.fill_between(
        s_km,
        adt_line - err_line,
        adt_line + err_line,
        color=col,
        alpha=0.15,
        linewidth=0,
        zorder=0,
        label=f"{section_label(sec)} ADT ± err_sla"
    )

    # ADT line (dotted) on top
    ax.plot(
        s_km,
        adt_line,
        lw=1.8,
        ls=":",
        color=col,
        label=f"{section_label(sec)} ADT"
    )

    ax.set_xlabel("Distance along section (km)")
    ax.set_ylabel("SSH (m)")
    ax.grid(True, alpha=0.3)
    ax.set_title(
        f"{section_label(sec)}: geostrophic SSH vs ADT\n"
        "Shaded band: ADT ± standard error (err_sla)"
    )
    ax.legend(frameon=False, loc="best")

    plt.tight_layout()
    save_all_figures(f"observed_geostrophic_ssh_vs_altimetry_{sec.lower()}")
    plt.show()
