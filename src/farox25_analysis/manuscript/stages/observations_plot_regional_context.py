"""Standalone FAROX25 analysis stage."""


import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
import cmocean
import netCDF4
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from cartopy.mpl.gridliner import LONGITUDE_FORMATTER, LATITUDE_FORMATTER
from scipy.ndimage import gaussian_filter

from farox25_analysis.circulation import plot_figure01_circulation
from farox25_analysis.paths import baseline_v4_enabled
from farox25_analysis.map_style import bathymetry_style, style_depth_colorbar, map_land_color

# ── Output directory ──────────────────────────────────────────────────────────
ensure_artifact_dirs()

# ── 1. Load GEBCO data ────────────────────────────────────────────────────────
GEBCO_FILE = data_path("Bathymetry/gebco_2025_n69.866_s56.897_w-29.588_e2.716.nc")

ds   = netCDF4.Dataset(GEBCO_FILE)
lon  = ds.variables["lon"][:]
lat  = ds.variables["lat"][:]
elev = ds.variables["elevation"][:]      # positive up; negative = ocean
ds.close()

lon2d, lat2d = np.meshgrid(lon, lat)

# Depth = positive downward; land masked
depth        = np.where(elev < 0, -elev, np.nan)
depth_smooth = gaussian_filter(np.where(np.isnan(depth), 0, depth), sigma=1.5)
depth_smooth = np.where(np.isnan(depth), np.nan, depth_smooth)

# ── 2. Figure & projection ────────────────────────────────────────────────────
PROJ = ccrs.LambertConformal(
    central_longitude=-13, central_latitude=63,
    standard_parallels=(55, 70)
)
DATA_CRS = ccrs.PlateCarree()

fig = plt.figure(figsize=(7.2, 5.4), dpi=300)
ax  = fig.add_subplot(1, 1, 1, projection=PROJ)
ax.set_extent([-20, 0, 58.0, 65], crs=DATA_CRS)

# ── 3. Colormap ────────────────────────────────────────────────────────────────
cmap = cmocean.cm.ice_r
norm = plt.Normalize(vmin=0, vmax=4000)   # historical v4 presentation
if not baseline_v4_enabled():
    shared_style = bathymetry_style()
    cmap, norm = shared_style["cmap"], shared_style["norm"]

# ── 4. Filled bathymetry ──────────────────────────────────────────────────────
pcm = ax.pcolormesh(
    lon2d, lat2d, depth_smooth,
    cmap=cmap, norm=norm,
    transform=DATA_CRS,
    shading="auto",
    rasterized=True,
    zorder=1
)

# ── 5. Isobath contours ───────────────────────────────────────────────────────
CONTOUR_LEVELS = [50, 250, 500, 1000, 1500, 2000, 3000, 4000]
LABEL_LEVELS   = [500, 1000, 2000, 3000]

lws = [0.5 if lvl not in LABEL_LEVELS else 0.85 for lvl in CONTOUR_LEVELS]
cs  = ax.contour(
    lon2d, lat2d, depth_smooth,
    levels=CONTOUR_LEVELS,
    colors="white", linewidths=lws,
    linestyles="solid", alpha=0.6,
    transform=DATA_CRS, zorder=2
)
cl = ax.clabel(
    cs, levels=LABEL_LEVELS,
    fmt="%d m", fontsize=4 if baseline_v4_enabled() else 6,
    inline=True, inline_spacing=2,
    use_clabeltext=True, colors="white", zorder=3
)
for txt in cl:
    txt.set_path_effects([
        pe.Stroke(linewidth=1.8, foreground="black", alpha=0.55),
        pe.Normal()
    ])

# ── 6. Land & coastline ───────────────────────────────────────────────────────
ax.add_feature(cfeature.NaturalEarthFeature(
    "physical", "land", "10m",
    facecolor="#c9c5b8" if baseline_v4_enabled() else map_land_color(),
    edgecolor="none"), zorder=4)
ax.add_feature(cfeature.NaturalEarthFeature(
    "physical", "coastline", "10m",
    facecolor="none", edgecolor="#555555", linewidth=0.5), zorder=5)

# ── 7. Label helper ───────────────────────────────────────────────────────────
def label(ax, x, y, text,
          fontsize=10, style="normal", weight="normal",
          color="white", stroke_color="#1a1a2e", stroke_width=2.8,
          ha="center", va="center", rotation=0):
    return ax.text(
        x, y, text,
        fontsize=fontsize, fontstyle=style, fontweight=weight,
        color=color, ha=ha, va=va, rotation=rotation,
        transform=DATA_CRS, zorder=8,
        path_effects=[
            pe.Stroke(linewidth=stroke_width, foreground=stroke_color),
            pe.Normal()
        ]
    )

# ── 8. Geographic labels ──────────────────────────────────────────────────────

# — Ocean / sea names (italic) —
label(ax, -2,   64.5, "Norwegian\nSea",      fontsize=8, style="italic")
label(ax, -18 if baseline_v4_enabled() else -17.3, 60,
      "North Atlantic Ocean", fontsize=8, style="italic")
label(ax, -12,  58.7, "Rockall\nTrough",      fontsize=8, style="italic")

# — Ridge / channel labels (bold, cream) —
label(ax, -10,  63.4, "IFR",
      fontsize=8, weight="bold", color="#f0e8c8",
      stroke_color="#111", stroke_width=3.2, rotation=0)

label(ax, -3.8, 61.5, "FSC",
      fontsize=8, weight="bold", color="#f0e8c8",
      stroke_color="#111", stroke_width=3.2, rotation=0)

label(ax, -9,   61.5, "FBC",
      fontsize=8, weight="bold", color="#f0e8c8",
      stroke_color="#111", stroke_width=3)

label(ax, -8.1, 60.3, "WTR",
      fontsize=8, weight="semibold", color="#e8e0cc",
      stroke_color="#111", stroke_width=2.8, rotation=0)

# — Island / land labels (dark) —
label(ax, -18.5, 64.8, "ICELAND",
      fontsize=8, weight="bold",
      color="#3a3a3a", stroke_color="#c9c5b8", stroke_width=2.5)

label(ax, -6.89, 62.1, "Faroese" if baseline_v4_enabled() else "Faroe Islands",
      fontsize=8, weight="bold",
      color="#3a3a3a", stroke_color="#c9c5b8", stroke_width=2.5)

label(ax, -1.3,  60.5, "Shetland",
      fontsize=8, weight="bold",
      color="#3a3a3a", stroke_color="#c9c5b8", stroke_width=2.5)

# ── 10. Gridlines ─────────────────────────────────────────────────────────────
gl = ax.gridlines(
    draw_labels=True, linewidth=0.35,
    color="white", alpha=0.4, linestyle="--",
    x_inline=False, y_inline=False, crs=DATA_CRS
)
gl.xlocator     = mticker.FixedLocator(range(-30, 5, 5))
gl.ylocator     = mticker.FixedLocator(range(57, 71, 2))
gl.xformatter   = LONGITUDE_FORMATTER
gl.yformatter   = LATITUDE_FORMATTER
gl.xlabel_style = {"size": 9, "color": "#222222"}
gl.ylabel_style = {"size": 9, "color": "#222222"}
gl.top_labels   = False
gl.right_labels = False

# ── 11. Config-driven circulation schematic ──────────────────────────────────
plot_figure01_circulation(ax)

# ── 12. Colourbar ─────────────────────────────────────────────────────────────
cbar_ax = fig.add_axes([0.91, 0.13, 0.022, 0.70])
cbar    = fig.colorbar(pcm, cax=cbar_ax, orientation="vertical", extend="max")
cbar.set_label("Bathymetric depth (m)", fontsize=8, labelpad=9, color="#222222")
cbar.ax.yaxis.set_label_position("right")
cbar.ax.tick_params(labelsize=9.5, colors="#222222")
cbar.outline.set_edgecolor("#222222")
cbar.set_ticks([50, 250, 500, 1000, 1500, 2000, 3000, 4000])
cbar.ax.invert_yaxis()
if not baseline_v4_enabled():
    style_depth_colorbar(cbar)

# GEBCO attribution
ax.text(
    0.995, 0.012, "GEBCO 2025",
    transform=ax.transAxes,
    fontsize=7.5, color="white", ha="right", va="bottom", style="italic"  # ← changed
)

# ── 14. Save ──────────────────────────────────────────────────────────────────
fig.supxlabel("Longitude", fontsize=10, y=0.015)
fig.supylabel("Latitude", fontsize=10, x=0.015)
plt.tight_layout(rect=[0.025, 0.025, 0.88, 1])
save_all_figures("regional_bathymetry_circulation_context")
plt.show()
