"""Standalone FAROX25 analysis stage."""

# === Build station-span polygons, compute areas, and plot with simple bathymetry contours ===
import numpy as np
import matplotlib.pyplot as plt
import xarray as xr

# Use your project’s order (first→last). If section_order already exists, it will be used.
try:
    SECTIONS = list(section_order)
except NameError:
    SECTIONS = ["FSC_South","FSC_Center","FSC_NF","FSC_North"]

# --- Bathymetry source (GEBCO) and contour styling ---
GEBCO_NC = data_path("Bathymetry/gebco_2025_n64.4788_s58.0627_w-10.2173_e0.3955.nc")
BATHY_LEVELS = np.arange(-3000, 0, 200)     # every 200 m (negative depths)
BATHY_LW = 0.5
BATHY_COLOR = "0.5"
BATHY_ALPHA = 0.7
PAD_DEG = 0.3                                # pad map extent around polygons (deg)

from farox25_analysis.control_volumes import observed_reaches

# ----- build consecutive reach polygons & compute areas -----
observed_domain_reaches = observed_reaches(combined_datasets, SECTIONS, npts=500)
polys = [
    {"name": item["display_name"], "lon": item["lon"], "lat": item["lat"], "A_m2": item["A_m2"]}
    for item in observed_domain_reaches
]
precomputed_areas = {
    (item["upstream_section_id"], item["downstream_section_id"]): item["A_m2"]
    for item in observed_domain_reaches
}

# define FIRST→LAST total as sum of consecutive (no separate polygon)
first_last_key = (SECTIONS[0], SECTIONS[-1])
precomputed_areas[first_last_key] = float(np.sum([precomputed_areas[(SECTIONS[i], SECTIONS[i+1])]
                                                  for i in range(len(SECTIONS)-1)]))

# ----- compute plotting extent from polygons -----
all_lon = np.concatenate([p["lon"] for p in polys])
all_lat = np.concatenate([p["lat"] for p in polys])
lon_min, lon_max = float(np.nanmin(all_lon))-PAD_DEG, float(np.nanmax(all_lon))+PAD_DEG
lat_min, lat_max = float(np.nanmin(all_lat))-PAD_DEG, float(np.nanmax(all_lat))+PAD_DEG

# ----- load & subset GEBCO bathymetry -----
ds_b = xr.open_dataset(GEBCO_NC)
LON = ds_b["lon"].values
if LON.max() > 180:  # wrap to [-180, 180]
    LON = ((LON + 180) % 360) - 180
    ds_b = ds_b.assign_coords(lon=LON).sortby("lon")
sub = ds_b.sel(lon=slice(lon_min, lon_max), lat=slice(lat_min, lat_max))
Z = sub["elevation"].where(sub["elevation"] < 0)   # only depths (negative)
lon_b = sub["lon"].values; lat_b = sub["lat"].values

# ----- plot: bathy contours + polygons -----
plt.figure(figsize=(8.8, 6.5))
# bathy contours (simple lon/lat axes)
if np.isfinite(Z).any():
    cs = plt.contour(lon_b, lat_b, Z, levels=BATHY_LEVELS,
                     colors=BATHY_COLOR, linewidths=BATHY_LW, alpha=BATHY_ALPHA)
    plt.clabel(cs, cs.levels[::2], fmt="%d m", fontsize=7)

# polygons on top
for p in polys:
    plt.plot(p["lon"], p["lat"], lw=2.0, label=f"{p['name']}  (A={p['A_m2']/1e9:.2f}×10⁹ m²)")
plt.xlim(lon_min, lon_max); plt.ylim(lat_min, lat_max)
plt.xlabel("Longitude"); plt.ylabel("Latitude")
plt.title("Reach polygons over station spans with bathymetry (200 m contours)")
plt.grid(True, ls="--", alpha=0.35)
plt.legend(frameon=False, fontsize=9, loc="best")
plt.tight_layout()
save_all_figures("observed_control_volume_reaches")
plt.show()

control_volume_areas = pd.DataFrame(
    [
        {
            "upstream_section_id": up,
            "upstream_section": section_label(up),
            "downstream_section_id": dn,
            "downstream_section": section_label(dn),
            "area_m2": area,
        }
        for (up, dn), area in precomputed_areas.items()
    ]
)
save_table(control_volume_areas, "observed_control_volume_areas")

# ----- print areas -----
print("Areas between consecutive transects (m²):")
for (up, dn), A in precomputed_areas.items():
    if (up, dn) == first_last_key:
        continue
    print(f"  {reach_label(up, dn)}: {A:,.3e}")
print(f"\nTotal {reach_label(SECTIONS[0], SECTIONS[-1])} (sum of consecutive): "
      f"{precomputed_areas[first_last_key]:,.3e} m²")
