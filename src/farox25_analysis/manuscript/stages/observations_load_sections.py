"""Standalone FAROX25 analysis stage."""

# Stable file identifiers map to the confirmed manuscript-facing names through
# farox25_analysis.sections. The source filenames are intentionally unchanged.

# === Define file paths (edit if your paths differ) ===
hydro_files = {
    "FSC_North":  data_path("ADCP_CTD_processed/Hydrography/FSC_North_07_2025_datagrid.mat"),
    "FSC_NF":     data_path("ADCP_CTD_processed/Hydrography/FSC_NF_07_2025_datagrid.mat"),
    "FSC_Center": data_path("ADCP_CTD_processed/Hydrography/FSC_Center_07_2025_datagrid.mat"),
    "FSC_South":  data_path("ADCP_CTD_processed/Hydrography/FSC_South_07_2025_datagrid.mat"),
}
absvel_files = {
    "FSC_North":  data_path("ADCP_CTD_processed/ABSGVEL/FSC_North_07_2025.mat"),
    "FSC_NF":     data_path("ADCP_CTD_processed/ABSGVEL/FSC_NF_07_2025.mat"),
    "FSC_Center": data_path("ADCP_CTD_processed/ABSGVEL/FSC_Center_07_2025.mat"),
    "FSC_South":  data_path("ADCP_CTD_processed/ABSGVEL/FSC_South_07_2025.mat"),
}
bathy_files = {
    "FSC_North":  data_path("ADCP_CTD_processed/BathymetryPositions/Bathymetry_FSC_North.mat"),
    "FSC_NF":     data_path("ADCP_CTD_processed/BathymetryPositions/Bathymetry_FSC_NF.mat"),
    "FSC_Center": data_path("ADCP_CTD_processed/BathymetryPositions/Bathymetry_FSC_Center.mat"),
    "FSC_South":  data_path("ADCP_CTD_processed/BathymetryPositions/Bathymetry_FSC_South.mat"),
}


section_order = list(SECTION_IDS)

# === GEBCO Bathymetry file ===
gebco_path = data_path("Bathymetry/gebco_2025_n64.4788_s58.0627_w-10.2173_e0.3955.nc")


# === ADT Altimetry SSh ===
SLA_PATH = data_path("ADT/cmems_obs-sl_glo_phy-ssh_nrt_allsat-l4-duacs-0.125deg_P1D_1764583802302.nc")  # NRT
sla_ds = xr.open_dataset(SLA_PATH)
sla = xr.open_dataset(SLA_PATH)

TOL = 1e-6  # tiny for numerical safety

def extract_station_distances(hydro):
    """Return station along-track distances from hydro['distp'], in km, sorted."""
    X = np.array(hydro["X"])
    x_ref = X[0, :].astype(float) if X.ndim == 2 else X.astype(float).ravel()
    st = np.array(hydro.get("distp", [])).squeeze()
    if st.size == 0:
        return None
    st = np.asarray(st, float).ravel()
    st = st[np.isfinite(st)]
    if st.size == 0:
        return None
    st.sort()
    xr = float(np.nanmax(x_ref) - np.nanmin(x_ref))
    sr = float(np.nanmax(st) - np.nanmin(st))
    if xr > 0 and sr > 10 * xr:      # meters → km
        st = st / 1000.0
    return st

combined_datasets = {}
for section in section_order:
    hydro = sio.loadmat(hydro_files[section], squeeze_me=True, struct_as_record=False)
    absv  = sio.loadmat(absvel_files[section], squeeze_me=True, struct_as_record=False)
    bathy = sio.loadmat(bathy_files[section], squeeze_me=True, struct_as_record=False)

    # Gridded axes (keep FULL span, no trimming)
    X = np.array(hydro["X"]); Y = np.array(hydro["Y"])
    if X.ndim == 2: X = X[0, :]
    if Y.ndim == 2: Y = Y[:, 0]
    X = X.astype(float); Y = Y.astype(float)

    # Stations → compute rebase offset from first real station
    st = extract_station_distances(hydro)
    if st is not None:
        x0 = float(np.nanmin(st))              # first real station position on original X axis
        stations_rebased = st - x0             # 0 … L
        X_plot = X - x0                        # shift entire grid so first station sits at 0
    else:
        x0 = float(np.nanmin(X))
        stations_rebased = None
        X_plot = X - x0

    # Fields (NO trimming)
    SAL   = np.array(hydro["SAL"])
    SIGMA = np.array(hydro["SIGMA"])
    THETA = np.array(hydro["THETA"])
    OXY   = np.array(hydro["OXY"])
    ABSGV = np.array(absv["ABSGVEL"])

    # Optional lon/lat along distance (1D) — keep full length, just shift x via coords
    lat1d = np.array(hydro.get("lat", [])).squeeze()
    lon1d = np.array(hydro.get("lon", [])).squeeze()
    if lat1d.ndim == 2: lat1d = lat1d[0, :]
    if lon1d.ndim == 2: lon1d = lon1d[0, :]

    # Local bathy: shift regdist by the SAME offset so mask stays aligned
    regdist = np.asarray(bathy.get("regdist", []), float).ravel()
    regbat  = np.asarray(bathy.get("regbat",  []), float).ravel()
    if regdist.size and regbat.size:
        regdist = regdist - x0

    # Build dataset (full columns; x rebased only)
    ds = xr.Dataset(
        data_vars=dict(
            sal     = (("depth","distance"), SAL),
            sigma   = (("depth","distance"), SIGMA),
            theta   = (("depth","distance"), THETA),
            oxy     = (("depth","distance"), OXY),
            absgvel = (("depth","distance"), ABSGV),
        ),
        coords=dict(
            depth    = ("depth",    Y),
            distance = ("distance", X_plot),   # first real station at 0 km
        ),
        attrs=dict(
            section    = section,
            section_label = section_label(section),
            regdist    = regdist,
            regbat     = regbat,
            regdistsep = np.asarray(bathy.get("regdistsep", []), float).ravel()
                          if "regdistsep" in bathy else None,
            stations   = stations_rebased,     # None or 0…L (km)
        )
    )
    if lat1d.size: ds = ds.assign_coords(lat=("distance", lat1d))
    if lon1d.size: ds = ds.assign_coords(lon=("distance", lon1d))

    combined_datasets[section] = ds

    if stations_rebased is not None:
        print(f"{section_label(section)}: stations n={stations_rebased.size}, span 0.00–{stations_rebased.max():.2f} km "
              f"(orig min={x0:.2f}, max={x0+stations_rebased.max():.2f})")
