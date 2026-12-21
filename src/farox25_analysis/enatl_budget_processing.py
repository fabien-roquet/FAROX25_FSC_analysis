"""Standalone eNATL60 analysis stage."""

# =====================================================================
# eNATL60 FAROE-SHETLAND OVERFLOW
# LEVEL-2 C-GRID CONSERVATIVE POLYGON BUDGET (TEOS-10 VERSION)
#
# CACHING:
#   * The control-volume and along-channel products have separate cache files.
#   * Cache filenames include a short hash of the relevant configuration
#     (polygon vertices, threshold, date range, EOS mode, N_BINS) so
#     any change to inputs automatically invalidates the cache.
#   * Use scripts/process_enatl60.py --force to replace existing caches.
# =====================================================================

import gc
import json
from datetime import date, timedelta

import numpy as np
import xarray as xr
from tqdm import tqdm

from farox25_analysis.config import load_config
from farox25_analysis.control_volumes import (
    mask_boundary_differences,
    model_edge_assignment,
    model_vertices,
    polygon_mask,
)
from farox25_analysis.density_thresholds import (
    model_equivalent_threshold,
    model_thresholds,
)
from farox25_analysis.enatl_sections import (
    DIAGNOSTIC_CACHE_SCHEMA_VERSION,
    diagnostic_cache_paths,
)
from farox25_analysis.paths import enatl_data_dir
from farox25_analysis.workflow import (
    enatl_force_recompute_enabled,
    require_enatl_processing,
)

# =====================================================================
# OPTIONAL GPU CONFIGURATION
# =====================================================================
USE_GPU = False

if USE_GPU:
    try:
        import cupy as cp
    except ImportError as exc:
        raise ImportError(
            "USE_GPU=True requires a compatible CuPy installation. "
            "Run `uv sync --extra gpu` for CUDA 12."
        ) from exc
    xp = cp
    GPU_AVAILABLE = True
    print("✓ CuPy GPU acceleration enabled")
else:
    xp = np
    GPU_AVAILABLE = False
    print("✓ Running on CPU")

# =====================================================================
# CONFIGURATION & PARAMETERS
# =====================================================================
DATA_PATH = enatl_data_dir()

ENATL_CONFIG = load_config("enatl")
ENATL_ANALYSIS = ENATL_CONFIG["analysis"]
START_DATE = date.fromisoformat(ENATL_ANALYSIS["start_date"])
END_DATE = date.fromisoformat(ENATL_ANALYSIS["end_date"])

MODEL_SIGMA_THRESHOLDS = model_thresholds(ENATL_CONFIG)
SIGMA_THRESH = model_equivalent_threshold(ENATL_CONFIG)
PRIMARY_THRESHOLD_INDEX = 0
N_THRESHOLDS = MODEL_SIGMA_THRESHOLDS.size
SV = 1e6  # Sverdrup conversion factor (m3/s)
DT = 86400.0  # Time step in seconds (1 day)

N_BINS = int(ENATL_ANALYSIS["downstream_bins"])
CACHE_SCHEMA_VERSION = DIAGNOSTIC_CACHE_SCHEMA_VERSION

# Only the explicit processing script can enable a forced recomputation.
FORCE_RECOMPUTE = enatl_force_recompute_enabled()

# --- EOS SWITCH ---
EOS_MODE = ENATL_ANALYSIS["equation_of_state"]

# =====================================================================
# CONTROL VOLUME GEOMETRY (POLYGON)
# =====================================================================
CONTROL_VOLUME = ENATL_CONFIG["control_volume"]
A = tuple(CONTROL_VOLUME["A"])
B = tuple(CONTROL_VOLUME["B"])
C = tuple(CONTROL_VOLUME["C"])
D = tuple(CONTROL_VOLUME["D"])

# Polygon traversal: A → B → D → C → A
vertices = model_vertices(ENATL_CONFIG)
poly_lon = vertices[:, 0].tolist()
poly_lat = vertices[:, 1].tolist()

# --- CONFIG-AWARE CACHE FILENAMES ---
MODEL_DIAGNOSTIC_CACHE_PATHS = diagnostic_cache_paths(ENATL_CONFIG)
BUDGET_CACHE_FILE = MODEL_DIAGNOSTIC_CACHE_PATHS["control_volume"]
ALONG_CHANNEL_CACHE_FILE = MODEL_DIAGNOSTIC_CACHE_PATHS["along_channel"]

print(f"  Control-volume cache: {BUDGET_CACHE_FILE.name}")
print(f"  Along-channel cache: {ALONG_CHANNEL_CACHE_FILE.name}")
print(f"  Calibrated eNATL60 sigma0 threshold: {SIGMA_THRESH:.3f} kg m-3")
print(f"  FORCE_RECOMPUTE = {FORCE_RECOMPUTE}")

# =====================================================================
# EOS SETUP
# =====================================================================
if EOS_MODE == "teos10":
    try:
        import gsw
    except ImportError:
        raise ImportError("TEOS-10 mode requires the `gsw` package. Install with: pip install gsw")

    def get_sigma0(T, S):
        """TEOS-10 sigma0 from Conservative Temperature and Absolute Salinity."""
        if GPU_AVAILABLE and isinstance(T, cp.ndarray):
            T_cpu = cp.asnumpy(T)
            S_cpu = cp.asnumpy(S)
            sig = gsw.sigma0(S_cpu, T_cpu)
            return cp.asarray(sig)
        return gsw.sigma0(S, T)

elif EOS_MODE == "eos80":

    def get_sigma0(T, S):
        """EOS-80 sigma0 from potential temperature and practical salinity."""
        rho_w = (
            999.842594
            + 6.793952e-2 * T
            - 9.095290e-3 * T**2
            + 1.001685e-4 * T**3
            - 1.120083e-6 * T**4
            + 6.536332e-9 * T**5
        )
        sigma0 = (
            rho_w
            + S
            * (0.824493 - 4.0899e-3 * T + 7.6438e-5 * T**2 - 8.2467e-7 * T**3 + 5.3875e-9 * T**4)
            + S**1.5 * (-5.72466e-3 + 1.0227e-4 * T - 1.6546e-6 * T**2)
            + 4.8314e-4 * S**2
            - 1000.0
        )
        return sigma0
else:
    raise ValueError(f"Unknown EOS_MODE: {EOS_MODE!r}. Use 'teos10' or 'eos80'.")

print(f"✓ EOS mode: {EOS_MODE}")


# =====================================================================
# UTILITY FUNCTIONS
# =====================================================================
def to_cpu(arr):
    if GPU_AVAILABLE and isinstance(arr, cp.ndarray):
        return cp.asnumpy(arr)
    return arr


def poly_mask(lon2d, lat2d, px, py):
    return polygon_mask(lon2d, lat2d, px, py)


def load_day(d):
    tag = f"y{d.year}m{d.month:02d}d{d.day:02d}"
    base = DATA_PATH / f"eNATL60FAROE-BLBT02_{tag}"
    dsU = xr.open_dataset(f"{base}.1d_U.nc")
    dsV = xr.open_dataset(f"{base}.1d_V.nc")
    dsT = xr.open_dataset(f"{base}.1d_T.nc")
    dsS = xr.open_dataset(f"{base}.1d_S.nc")
    return dsU, dsV, dsT, dsS


# =====================================================================
# DATE GRID (always built — small and needed everywhere)
# =====================================================================
all_dates = [START_DATE + timedelta(days=i) for i in range((END_DATE - START_DATE).days + 1)]
ndays = len(all_dates)

# =====================================================================
# DECIDE WHAT NEEDS COMPUTING
# =====================================================================
need_budget = FORCE_RECOMPUTE or not BUDGET_CACHE_FILE.exists()
need_along_channel = False  # Manuscript v4 uses exact sections only.
need_mesh = need_budget or need_along_channel
require_enatl_processing(
    [
        path
        for path, needed in (
            (BUDGET_CACHE_FILE, need_budget),
            (ALONG_CHANNEL_CACHE_FILE, need_along_channel),
        )
        if needed
    ],
    "budget and along-channel diagnostics",
)

if not need_budget:
    print("✓ Control-volume cache found — will load instead of recompute.")


# =====================================================================
# LOAD STATIC MESH & BUILD GEOMETRY (only if needed)
# =====================================================================
if need_mesh:
    print("\nLoading static mesh coordinates and metrics...")

    mesh_h = xr.open_dataset(DATA_PATH / "mesh_hgr_eNATL60FAROE_3.6.nc")
    mesh_z = xr.open_dataset(DATA_PATH / "mesh_zgr_eNATL60FAROE_3.6.nc")
    maskds = xr.open_dataset(DATA_PATH / "mask_eNATL60FAROE_3.6.nc")

    nav_lon = mesh_h.nav_lon.values
    nav_lat = mesh_h.nav_lat.values

    # --- SPATIAL BOUNDING BOX ---
    full_pm2d = poly_mask(nav_lon, nav_lat, poly_lon, poly_lat)
    valid_y, valid_x = np.where(full_pm2d)
    buffer = 5
    ymin, ymax = max(0, valid_y.min() - buffer), min(nav_lon.shape[0], valid_y.max() + buffer)
    xmin, xmax = max(0, valid_x.min() - buffer), min(nav_lon.shape[1], valid_x.max() + buffer)

    # --- 2D HORIZONTAL METRICS (ny, nx) ---
    e1t = np.squeeze(mesh_h.e1t.values)[ymin:ymax, xmin:xmax].astype(np.float32)
    e2t = np.squeeze(mesh_h.e2t.values)[ymin:ymax, xmin:xmax].astype(np.float32)
    e1u = np.squeeze(mesh_h.e1u.values)[ymin:ymax, xmin:xmax].astype(np.float32)
    e2u = np.squeeze(mesh_h.e2u.values)[ymin:ymax, xmin:xmax].astype(np.float32)
    e1v = np.squeeze(mesh_h.e1v.values)[ymin:ymax, xmin:xmax].astype(np.float32)
    e2v = np.squeeze(mesh_h.e2v.values)[ymin:ymax, xmin:xmax].astype(np.float32)

    # --- 3D VERTICAL METRICS (nz, ny, nx) ---
    e3t = np.squeeze(mesh_z.e3t_0.values)[:, ymin:ymax, xmin:xmax].astype(np.float32)
    e3u = np.squeeze(mesh_z.e3u_0.values)[:, ymin:ymax, xmin:xmax].astype(np.float32)
    e3v = np.squeeze(mesh_z.e3v_0.values)[:, ymin:ymax, xmin:xmax].astype(np.float32)

    tmask = np.squeeze(maskds.tmask.values)[:, ymin:ymax, xmin:xmax].astype(bool)
    umask = np.squeeze(maskds.umask.values)[:, ymin:ymax, xmin:xmax].astype(bool)
    vmask = np.squeeze(maskds.vmask.values)[:, ymin:ymax, xmin:xmax].astype(bool)

    cell_volume = (e1t * e2t)[np.newaxis, :, :] * e3t * tmask
    Au = e2u[np.newaxis, :, :] * e3u * umask
    Av = e1v[np.newaxis, :, :] * e3v * vmask

    nav_lon_c = nav_lon[ymin:ymax, xmin:xmax]
    nav_lat_c = nav_lat[ymin:ymax, xmin:xmax]
    pm2d = full_pm2d[ymin:ymax, xmin:xmax]
    pm3d = pm2d[np.newaxis, :, :] & tmask

    print(f"✓ Geometry ready. Volume Shape: {cell_volume.shape}")
    print(f"  Vertices: A={A}  B={B}  C={C}  D={D}")

# =====================================================================
# PHASE 1: VOLUME & SECTION FLUX ACCUMULATION
# =====================================================================
if need_budget:
    # --- MASK DIFFERENCES at i+1/2, j+1/2 ---
    dM_dx, dM_dy = mask_boundary_differences(pm2d)

    # Preserve the existing nearest-T-point edge partition used by the cache.
    edge_assignment = model_edge_assignment(nav_lon_c, nav_lat_c, ENATL_CONFIG)

    mask_AB_xp = xp.asarray(edge_assignment == 0)[xp.newaxis, :, :]
    mask_CD_xp = xp.asarray(edge_assignment == 1)[xp.newaxis, :, :]
    mask_AC_xp = xp.asarray(edge_assignment == 2)[xp.newaxis, :, :]
    mask_BD_xp = xp.asarray(edge_assignment == 3)[xp.newaxis, :, :]

    dM_dx_xp = xp.asarray(dM_dx)[xp.newaxis, :, :]
    dM_dy_xp = xp.asarray(dM_dy)[xp.newaxis, :, :]

    print(
        f"  Edge cells: AB={int((edge_assignment == 0).sum())}, "
        f"CD={int((edge_assignment == 1).sum())}, "
        f"AC={int((edge_assignment == 2).sum())}, "
        f"BD={int((edge_assignment == 3).sum())}"
    )

    # --- ALLOCATE ---
    threshold_day_shape = (N_THRESHOLDS, ndays)
    V = np.zeros(threshold_day_shape)
    Qnet = np.zeros(threshold_day_shape)
    T_AB = np.zeros(threshold_day_shape)
    T_CD = np.zeros(threshold_day_shape)
    T_AC = np.zeros(threshold_day_shape)
    T_BD = np.zeros(threshold_day_shape)

    print(f"\nPHASE 1: processing {ndays} days of model output...")

    for ti, d in enumerate(tqdm(all_dates)):
        dsU, dsV, dsT, dsS = load_day(d)

        def get_val(ds, varname):
            data = ds[varname]
            if data.ndim == 4:
                return np.squeeze(data[0, :, ymin:ymax, xmin:xmax].values).astype(np.float32)
            return data[:, ymin:ymax, xmin:xmax].values.astype(np.float32)

        U = get_val(dsU, "vozocrtx")
        Vv = get_val(dsV, "vomecrty")
        T = get_val(dsT, "votemper")
        S = get_val(dsS, "vosaline")

        if GPU_AVAILABLE:
            U, Vv, T, S = cp.asarray(U), cp.asarray(Vv), cp.asarray(T), cp.asarray(S)

        sigma0 = get_sigma0(T, S)
        sigma0_u = xp.zeros_like(sigma0)
        sigma0_u[:, :, :-1] = 0.5 * (sigma0[:, :, :-1] + sigma0[:, :, 1:])
        sigma0_v = xp.zeros_like(sigma0)
        sigma0_v[:, :-1, :] = 0.5 * (sigma0[:, :-1, :] + sigma0[:, 1:, :])
        Qx_velocity = (U * xp.asarray(Au)) * dM_dx_xp
        Qy_velocity = (Vv * xp.asarray(Av)) * dM_dy_xp

        for threshold_number, threshold in enumerate(MODEL_SIGMA_THRESHOLDS):
            dense_t = (sigma0 >= threshold) & xp.asarray(tmask)
            V[threshold_number, ti] = float(
                to_cpu(xp.sum(xp.asarray(cell_volume) * dense_t * xp.asarray(pm3d)))
            )
            Qx_base = Qx_velocity * (sigma0_u >= threshold)
            Qy_base = Qy_velocity * (sigma0_v >= threshold)
            boundary_flux = Qx_base + Qy_base

            T_AB[threshold_number, ti] = float(to_cpu(xp.sum(boundary_flux * mask_AB_xp))) / SV
            T_CD[threshold_number, ti] = float(to_cpu(xp.sum(boundary_flux * mask_CD_xp))) / SV
            T_AC[threshold_number, ti] = float(to_cpu(xp.sum(boundary_flux * mask_AC_xp))) / SV
            T_BD[threshold_number, ti] = float(to_cpu(xp.sum(boundary_flux * mask_BD_xp))) / SV
            Qnet[threshold_number, ti] = (
                T_AB[threshold_number, ti]
                + T_CD[threshold_number, ti]
                + T_AC[threshold_number, ti]
                + T_BD[threshold_number, ti]
            )

        for ds in [dsU, dsV, dsT, dsS]:
            ds.close()
        del (
            U,
            Vv,
            T,
            S,
            sigma0,
            sigma0_u,
            sigma0_v,
            Qx_velocity,
            Qy_velocity,
            Qx_base,
            Qy_base,
            boundary_flux,
        )
        gc.collect()
        if GPU_AVAILABLE:
            cp.get_default_memory_pool().free_all_blocks()

    # --- SANITY CHECK ---
    part_sum = T_AB + T_CD + T_AC + T_BD
    part_err = np.max(np.abs(part_sum - Qnet))
    print(f"\nEdge-partition closure: max |Σ T_edge - Qnet| = {part_err:.3e} Sv")
    if part_err > 1e-10:
        print("  ⚠  Partition has a hole or overlap — check edge_assignment.")

    # --- CENTERED DIFFERENCE BUDGET ---
    print("\nCalculating centered-difference budget metrics...")
    dVdt = np.full(threshold_day_shape, np.nan)
    Residual = np.full(threshold_day_shape, np.nan)
    dVdt[:, 1:-1] = (V[:, 2:] - V[:, :-2]) / (2 * DT * SV)
    Residual[:, 1:-1] = dVdt[:, 1:-1] - Qnet[:, 1:-1]

    # --- SAVE CACHE ---
    np.savez_compressed(
        BUDGET_CACHE_FILE,
        metadata_json=json.dumps(
            {
                "schema": "farox25.enatl_control_volume_budget",
                "schema_version": CACHE_SCHEMA_VERSION,
                "model_sigma0_thresholds_kg_m3": MODEL_SIGMA_THRESHOLDS.tolist(),
                "model_equivalent_sigma0_threshold_kg_m3": SIGMA_THRESH,
                "start_date": START_DATE.isoformat(),
                "end_date": END_DATE.isoformat(),
                "equation_of_state": EOS_MODE,
                "control_volume": {"A": A, "B": B, "C": C, "D": D},
            },
            sort_keys=True,
        ),
        model_sigma0_thresholds_kg_m3=MODEL_SIGMA_THRESHOLDS,
        V=V,
        Qnet=Qnet,
        dVdt=dVdt,
        Residual=Residual,
        T_AB=T_AB,
        T_CD=T_CD,
        T_AC=T_AC,
        T_BD=T_BD,
        dates=np.asarray([day.isoformat() for day in all_dates]),
    )
    print(f"✓ Control-volume cache saved to {BUDGET_CACHE_FILE}")

else:
    # --- LOAD FROM CACHE ---
    print(f"\nLoading control-volume budget from cache: {BUDGET_CACHE_FILE.name}")
    d = np.load(BUDGET_CACHE_FILE, allow_pickle=False)
    cached_thresholds = np.asarray(d["model_sigma0_thresholds_kg_m3"], float)
    if not np.array_equal(cached_thresholds, MODEL_SIGMA_THRESHOLDS):
        raise ValueError("Control-volume cache density threshold does not match configuration.")
    V = d["V"]
    Qnet = d["Qnet"]
    dVdt = d["dVdt"]
    Residual = d["Residual"]
    T_AB = d["T_AB"]
    T_CD = d["T_CD"]
    T_AC = d["T_AC"]
    T_BD = d["T_BD"]
    cached_dates = list(d["dates"].astype(str))
    if len(cached_dates) != ndays:
        print(f"  ⚠  Cache has {len(cached_dates)} days but config wants {ndays}.")
        print("     Set FORCE_RECOMPUTE = True or delete the cache file.")
    print(f"✓ Control-volume budget loaded ({V.shape[1]} days).")

V_by_threshold = V
Qnet_by_threshold = Qnet
dVdt_by_threshold = dVdt
Residual_by_threshold = Residual
T_AB_by_threshold = T_AB
T_CD_by_threshold = T_CD
T_AC_by_threshold = T_AC
T_BD_by_threshold = T_BD

# In-memory aliases select the sole calibrated model threshold from the
# length-one cache coordinate.
V = V_by_threshold[PRIMARY_THRESHOLD_INDEX]
Qnet = Qnet_by_threshold[PRIMARY_THRESHOLD_INDEX]
dVdt = dVdt_by_threshold[PRIMARY_THRESHOLD_INDEX]
Residual = Residual_by_threshold[PRIMARY_THRESHOLD_INDEX]
T_AB = T_AB_by_threshold[PRIMARY_THRESHOLD_INDEX]
T_CD = T_CD_by_threshold[PRIMARY_THRESHOLD_INDEX]
T_AC = T_AC_by_threshold[PRIMARY_THRESHOLD_INDEX]
T_BD = T_BD_by_threshold[PRIMARY_THRESHOLD_INDEX]


print("\nControl-volume budget ready.")
