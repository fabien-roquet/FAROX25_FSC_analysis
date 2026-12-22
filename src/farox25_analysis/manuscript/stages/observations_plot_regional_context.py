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
from farox25_analysis.map_style import bathymetry_style, style_depth_colorbar, map_land_color
ensure_artifact_dirs()
GEBCO_FILE = data_path('Bathymetry/gebco_2025_n69.866_s56.897_w-29.588_e2.716.nc')
ds = netCDF4.Dataset(GEBCO_FILE)
lon = ds.variables['lon'][:]
lat = ds.variables['lat'][:]
elev = ds.variables['elevation'][:]
ds.close()
lon2d, lat2d = np.meshgrid(lon, lat)
depth = np.where(elev < 0, -elev, np.nan)
depth_smooth = gaussian_filter(np.where(np.isnan(depth), 0, depth), sigma=1.5)
depth_smooth = np.where(np.isnan(depth), np.nan, depth_smooth)
PROJ = ccrs.LambertConformal(central_longitude=-13, central_latitude=63, standard_parallels=(55, 70))
DATA_CRS = ccrs.PlateCarree()
fig = plt.figure(figsize=(7.2, 5.4), dpi=300)
ax = fig.add_subplot(1, 1, 1, projection=PROJ)
ax.set_extent([-20, 0, 58.0, 65], crs=DATA_CRS)
cmap = cmocean.cm.ice_r
norm = plt.Normalize(vmin=0, vmax=4000)
shared_style = bathymetry_style()
cmap, norm = (shared_style['cmap'], shared_style['norm'])
pcm = ax.pcolormesh(lon2d, lat2d, depth_smooth, cmap=cmap, norm=norm, transform=DATA_CRS, shading='auto', rasterized=True, zorder=1)
CONTOUR_LEVELS = [50, 250, 500, 1000, 1500, 2000, 3000, 4000]
LABEL_LEVELS = [500, 1000, 2000, 3000]
lws = [0.5 if lvl not in LABEL_LEVELS else 0.85 for lvl in CONTOUR_LEVELS]
cs = ax.contour(lon2d, lat2d, depth_smooth, levels=CONTOUR_LEVELS, colors='white', linewidths=lws, linestyles='solid', alpha=0.6, transform=DATA_CRS, zorder=2)
cl = ax.clabel(cs, levels=LABEL_LEVELS, fmt='%d m', fontsize=6, inline=True, inline_spacing=2, use_clabeltext=True, colors='white', zorder=3)
for txt in cl:
    txt.set_path_effects([pe.Stroke(linewidth=1.8, foreground='black', alpha=0.55), pe.Normal()])
ax.add_feature(cfeature.NaturalEarthFeature('physical', 'land', '10m', facecolor=map_land_color(), edgecolor='none'), zorder=4)
ax.add_feature(cfeature.NaturalEarthFeature('physical', 'coastline', '10m', facecolor='none', edgecolor='#555555', linewidth=0.5), zorder=5)

def label(ax, x, y, text, fontsize=10, style='normal', weight='normal', color='white', stroke_color='#1a1a2e', stroke_width=2.8, ha='center', va='center', rotation=0):
    return ax.text(x, y, text, fontsize=fontsize, fontstyle=style, fontweight=weight, color=color, ha=ha, va=va, rotation=rotation, transform=DATA_CRS, zorder=8, path_effects=[pe.Stroke(linewidth=stroke_width, foreground=stroke_color), pe.Normal()])
label(ax, -2, 64.5, 'Norwegian\nSea', fontsize=8, style='italic')
label(ax, -17.3, 60, 'North Atlantic Ocean', fontsize=8, style='italic')
label(ax, -12, 58.7, 'Rockall\nTrough', fontsize=8, style='italic')
label(ax, -10, 63.4, 'IFR', fontsize=8, weight='bold', color='#f0e8c8', stroke_color='#111', stroke_width=3.2, rotation=0)
label(ax, -3.8, 61.5, 'FSC', fontsize=8, weight='bold', color='#f0e8c8', stroke_color='#111', stroke_width=3.2, rotation=0)
label(ax, -9, 61.5, 'FBC', fontsize=8, weight='bold', color='#f0e8c8', stroke_color='#111', stroke_width=3)
label(ax, -8.1, 60.3, 'WTR', fontsize=8, weight='semibold', color='#e8e0cc', stroke_color='#111', stroke_width=2.8, rotation=0)
label(ax, -18.5, 64.8, 'ICELAND', fontsize=8, weight='bold', color='#3a3a3a', stroke_color='#c9c5b8', stroke_width=2.5)
label(ax, -6.89, 62.1, 'Faroe Islands', fontsize=8, weight='bold', color='#3a3a3a', stroke_color='#c9c5b8', stroke_width=2.5)
label(ax, -1.3, 60.5, 'Shetland', fontsize=8, weight='bold', color='#3a3a3a', stroke_color='#c9c5b8', stroke_width=2.5)
gl = ax.gridlines(draw_labels=True, linewidth=0.35, color='white', alpha=0.4, linestyle='--', x_inline=False, y_inline=False, crs=DATA_CRS)
gl.xlocator = mticker.FixedLocator(range(-30, 5, 5))
gl.ylocator = mticker.FixedLocator(range(57, 71, 2))
gl.xformatter = LONGITUDE_FORMATTER
gl.yformatter = LATITUDE_FORMATTER
gl.xlabel_style = {'size': 9, 'color': '#222222'}
gl.ylabel_style = {'size': 9, 'color': '#222222'}
gl.top_labels = False
gl.right_labels = False
plot_figure01_circulation(ax)
cbar_ax = fig.add_axes([0.91, 0.13, 0.022, 0.7])
cbar = fig.colorbar(pcm, cax=cbar_ax, orientation='vertical', extend='max')
cbar.set_label('Bathymetric depth (m)', fontsize=8, labelpad=9, color='#222222')
cbar.ax.yaxis.set_label_position('right')
cbar.ax.tick_params(labelsize=9.5, colors='#222222')
cbar.outline.set_edgecolor('#222222')
cbar.set_ticks([50, 250, 500, 1000, 1500, 2000, 3000, 4000])
cbar.ax.invert_yaxis()
style_depth_colorbar(cbar)
ax.text(0.995, 0.012, 'GEBCO 2025', transform=ax.transAxes, fontsize=7.5, color='white', ha='right', va='bottom', style='italic')
fig.supxlabel('Longitude', fontsize=10, y=0.015)
fig.supylabel('Latitude', fontsize=10, x=0.015)
plt.tight_layout(rect=[0.025, 0.025, 0.88, 1])
# Align the complete colorbar (including its depth extension) with the map.
# Measure tick-label bounds before placing the shared longitude label.
fig.draw_without_rendering()
map_box = ax.get_position()
cbar_ax.set_position([map_box.x1 + 0.05, map_box.y0, 0.022, map_box.height])
renderer = fig.canvas.get_renderer()
bottom_labels = [artist for artist in gl.bottom_label_artists if artist.get_visible()]
label_bottom = min(
    fig.transFigure.inverted().transform(artist.get_window_extent(renderer).get_points())[0, 1]
    for artist in bottom_labels
)
fig._supxlabel.set_position((map_box.x0 + 0.5 * map_box.width, label_bottom - 0.012))
fig._supxlabel.set_verticalalignment('top')
save_all_figures('regional_bathymetry_circulation_context')
plt.show()
