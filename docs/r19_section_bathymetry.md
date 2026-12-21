# R19 — bathymetry, masks and side labels in Figures 3 and 9

**Adoption update, 13 November 2026:** the user approved the follow-up layout
candidates. Production Figures 3/9 and their reproducible recipes now generate
that rendering. Candidate-only statements below describe the earlier audit
phase. Manuscript/bibliography changes remain unapplied; use the consolidated
revision metadata and the Pickart citation placeholder for that handoff.

13 November 2026. **Investigation and separate candidates only.** Production
figures, stages, scientific inputs, diagnostics tables, references and model
caches were not modified. No annual processing ran.

The available manuscript is `FAROX25_FSC_v4/FAROX25_FSC_manuscript.tex`,
Figure 3 caption at line 167 and Figure 9 caption at line 267. No newer
Overleaf source/caption is present locally. The caption comparison below
therefore applies to this local reference, not an unseen revised manuscript.

## Findings

| Figure | Bottom source and exact code | Display interpolation / smoothing | Field boundary and white regions |
|---|---|---|---|
| **3: observed sections** | The four `BathymetryPositions/Bathymetry_FSC_*.mat` files listed below: `regdist`/`regbat`. Loaded by `observations_load_sections.py`; transformed by **`observed_section_grid()`**, `section_plotting.py:61`; drawn by **`observations_plot_synoptic_sections.py`**. The supplied README attributes updated profiles to **UFO 2025 multibeam**, not GEBCO or CTD cast termination depths. | Rebase `regdist` by the first CTD station distance; sort finite samples; linearly interpolate onto the plotting grid; apply a normalized **three-point running mean** and clip to the displayed data-depth range. Fields use linear xarray interpolation, **8× horizontal / 2× vertical sample counts**. | Fields are explicitly set to NaN where plotting depth exceeds **that same smoothed bottom**. The bottom line and node mask share a profile, but `contourf` terminates at valid cells/triangles rather than continuously at every bottom point. Production seabed is filled **white**, indistinguishable by color from missing data/outside-span space. Current plotted arrays have **no missing nodes above this profile**; outside-span white remains substantial for shorter rows. |
| **9: eNATL60** | Immediate input **`data/intermediate/enatl60/enatl60_farox_exact_sections_v4_d1034a5f940a.npz`**, section key **`bathymetry_m`**. **`process_cache()`**, `enatl_sections.py:833–834`, saves it as **`nansum(native_cell_thickness_m, axis=0)`**. **`plot_period()`**, `enatl_plot_exact_sections.py:39`, draws it. Upstream thickness is native **`e3t_0`**, masked using native **`tmask`**, sampled along observation-defined horizontal polylines. **No observational `regbat` or GEBCO bottom is imposed.** | Transects are resampled at **1 km**, including a final shorter interval. Curvilinear coordinates are inverted to fractional grid indices; **order-1/bilinear horizontal interpolation** samples native fields, thickness and wet mask. Native **300 reference T-depths (`gdept_1d`)** are retained for Figure 9. No running mean, vertical 10-m regrid or extra bottom smoothing is used in this figure. Lines join the sampled bottom points. | Daily fields are first masked by native `tmask`; sampled wet fraction must be **≥0.999**. Annual means additionally require **≥80% valid days**. The plot then explicitly masks depth centers deeper than cached `bathymetry_m`. Existing NaNs survive. `pcolormesh(shading="auto")` paints cells around centers, so the stepped colored edge need not coincide with the connected bottom line. White above that line can be unsupported model field samples, not seabed. White beyond a row's endpoint is outside the sampled transect. |

Code links: [observed loader](../src/farox25_analysis/manuscript/stages/observations_load_sections.py),
[observed display geometry](../src/farox25_analysis/section_plotting.py),
[Figure 3 stage](../src/farox25_analysis/manuscript/stages/observations_plot_synoptic_sections.py),
[model sampling/cache](../src/farox25_analysis/enatl_sections.py),
[Figure 9 stage](../src/farox25_analysis/manuscript/stages/enatl_plot_exact_sections.py).

### Exact supplied observation files

Paths below are relative to `data/raw/ADCP_CTD_processed/`:

| Section | Bottom profile | Hydrographic fields / track | Velocity field |
|---|---|---|---|
| FSC North | `BathymetryPositions/Bathymetry_FSC_North.mat` | `Hydrography/FSC_North_07_2025_datagrid.mat` | `ABSGVEL/FSC_North_07_2025.mat` |
| Nolsø–Flugga | `BathymetryPositions/Bathymetry_FSC_NF.mat` | `Hydrography/FSC_NF_07_2025_datagrid.mat` | `ABSGVEL/FSC_NF_07_2025.mat` |
| FSC Central | `BathymetryPositions/Bathymetry_FSC_Center.mat` | `Hydrography/FSC_Center_07_2025_datagrid.mat` | `ABSGVEL/FSC_Center_07_2025.mat` |
| FSC South | `BathymetryPositions/Bathymetry_FSC_South.mat` | `Hydrography/FSC_South_07_2025_datagrid.mat` | `ABSGVEL/FSC_South_07_2025.mat` |

The source note is [processed_hydrography_readme.txt](provenance/processed_hydrography_readme.txt),
especially its **26 September 2025 update**. This documents the supplied
product's multibeam ancestry; the original sonar processing is outside this
package. The same note warns that FSC Central was projected onto an updated
line at an angle, with departures from the previous line reaching 21 km.
Do not describe these coordinates as unmodified raw cast-navigation tracks.

The model cache's upstream static inputs are
`mesh_hgr_eNATL60FAROE_3.6.nc` (`nav_lon`, `nav_lat`),
`mesh_zgr_eNATL60FAROE_3.6.nc` (`e3t_0`, `gdept_1d`) and
`mask_eNATL60FAROE_3.6.nc` (`tmask`), configured in `configs/enatl.toml`.
Daily T/S/U/V fields from July 2009–June 2010 were sampled when the cache was
made; none were read for this investigation. The horizontal path comes from
the observation **Hydrography** files above, not their bathymetry arrays.

## Important distinctions and discrepancies

1. **Figure 9 is model-masked, but its line is a sampled effective wet-column
   depth, not an untouched native-grid bathymetric contour.** Thickness is
   excluded where the interpolated wet fraction is below 0.999 before summing.
   Thus the line incorporates conservative interpolation support and partial
   cells; it is not simply bilinear interpolation of a native bottom-depth
   map. No column in the current cache has wholly missing thickness or zero
   reconstructed depth. In another dataset, `nansum` of wholly missing
   thickness would give zero; that must not automatically be called land.
2. **Figure 9's water-column white gaps must remain white.** Per displayed
   variable, the cache has **160/162/128/108 missing depth–distance nodes**
   above the drawn bottom in North/NF/Central/South. Each has finite sampled
   wet thickness but **zero valid annual field samples**. These gaps are
   consistent with loss of field support near wet/dry interpolation stencils;
   their precise upstream cause cannot be uniquely recovered from the cache.
   The full-cache North count includes three nodes deeper than the figure's
   1700-m frame; within the frame the counts are **157/162/128/108** per field.
   They are not failed 80% tests on partially populated time series, nor
   evidence that all such locations are physically dry. Do not paint them
   gray, fill them by extrapolation, or infer a new shallower seabed from
   their colored-field boundary.
3. **Colored nodes and polygon edges need not coincide exactly.** For Figure 3,
   deepest finite nodes lie up to about 5 m above the smooth profile due to
   its interpolated vertical spacing. For Figure 9 that node-center separation
   can reach about 43 m, including nominal native-level and support effects.
   These are node-center distances, **not measurements of visible white-band
   widths**: raster cell edges extend beyond centers. No finite cached annual
   nodes below the displayed model bottom were found in this cache, although
   the plot retains its explicit extra mask. Density contours use cached
   sigma0 without that extra plot-time mask; currently no finite sigma0 nodes
   below the profile were found, and the seabed polygon overlays them anyway.
4. **Section extents differ slightly.** Figure 3 ends at 166.600, 172.900,
   131.700 and 110.200 km; cached Figure 9 paths end at 166.607, 169.997,
   129.997 and 109.972 km. Model geometry starts from gridded track points
   lying inside the station range and recomputes cumulative geographic
   distance. Figure 3 retains the supplied distance convention. Therefore
   “same transects” does not imply identical endpoint lengths or identical
   plot grids. Preserve these limits for R19; do not silently stretch paths
   or extend seabed across the white margin. Side labels denote geographic
   sides, not exact coastline intersections.

**Near-white is not always a gap:** the velocity colormap has a pale/near-white
center for valid weak flow. In Figure 3, where the audited above-bottom nodes
are all finite, such pale water-column patches must not be reclassified as
missing data. Read the numerical finite mask and colorbar, not pixel color.
The candidates preserve that colormap. Gray identifies only the defined
seabed; white uncolored gaps within the section and white margins beyond its
end are distinguished by the existing bottom/endpoint outlines and caption.

## Display geometry is not integration geometry

- Observed transports use **`bottom_along_distance()`** in
  [transport.py](../src/farox25_analysis/transport.py): direct linear
  interpolation of `regdist`/`regbat`, **without the display's three-point
  smoothing**, on the separately refined transport grid. The integration
  limits also follow its own finite-data/bathymetry overlap rule. Coloring
  the figure's seabed cannot change those areas or masks.
- Model exact-section transports use sampled native **cell thickness × point
  width** and daily density/velocity in `_daily_transport()`. They do not
  integrate raster colors or reconstruct areas from the connected bottom line.
- Model–observation field metrics use a **separate 10-m comparison grid and
  joint finite support** in `enatl_section_comparison.py`. That comparison
  mask is **not** the mask used to plot Figure 9.
- The model control-volume budget uses native T/U/V wet masks, metrics and
  partial cells in `enatl_budget_processing.py`. Observation/DUACS storage
  uses GEBCO interpolated to satellite cells in
  `observations_volume_timeseries.py`. Neither uses these display polygons.

## Caption review and proposed sentences

The local v4 captions **omit the bottom source and white-region meanings**;
they do not explicitly claim a wrong source. Figure 3 already says west/Faroe
to east/Shetland in prose, but the sides are not labeled on the artwork.
Figure 9 says only west to east. Describing either bottom generically as GEBCO,
both as observed bathymetry, or Figure 9 as unprocessed native bathymetry
would be misleading. Likewise, “white areas are seabed” would be incorrect.

Keep the existing captions' field, contour, velocity-sign and jet-star
descriptions. **After adopting the gray candidates**, add/replace only the
bottom/side sentences with:

**Figure 3:**

> Gray shading marks the seabed from the supplied section-bathymetry profiles,
> updated using UFO 2025 multibeam data, interpolated along each transect and
> lightly smoothed for display. Sections run from the Faroe side on the left
> to the Shetland side on the right; white space beyond each section endpoint
> lies outside the plotted section, while any unfilled water-column regions
> denote missing data.

**Figure 9:**

> Gray shading marks the sampled model bottom, reconstructed from retained
> native wet-cell thicknesses along the observation-defined transects, rather
> than the observed seabed. Sections run from the Faroe side on the left to
> the Shetland side on the right. White gaps above the model bottom indicate
> unavailable field samples; white space beyond a transect endpoint lies
> outside the sampled section.

For technical Methods/supporting information, optionally add:

> The model section bottom is the sum of horizontally interpolated native
> T-cell thicknesses satisfying the sampled wet-mask criterion; fields retain
> their native reference vertical levels and interpolation-related gaps.

No new Results numbers or scientific recalculations are required. The audit
numbers above explain rendering and should not become new physical results.

## Minimal action and R19 response

**Action:** adopt neutral gray (`0.85`) only below each existing supported
bottom profile, within that row's existing horizontal extent; put “Faroe”
and “Shetland” at the two ends of each bottom-row panel. Keep all fields,
NaNs, masks, contours, cast triangles, jet-core stars, axes, color scales and
row ordering unchanged. Keep model water-column gaps and outside-span margins
white. Do not substitute GEBCO or observed bathymetry into Figure 9.

**Status:** candidates prepared and inspected; production/Overleaf adoption
is pending. Suggested response **once those candidates are adopted**:

> We have shaded the seabed in neutral gray and added Faroe/Shetland side
> labels to the bottom row of Figures 3 and 9. The captions now distinguish
> the multibeam-derived observed section bathymetry from the sampled model
> wet-column bottom. Missing field support and space outside the transects
> remain unshaded. These presentation changes do not alter the data, masks
> or scientific calculations.

## Candidates and reproducibility

- [Figure 3 candidate](../outputs/candidates/r19/figures/fig03_observed_velocity.png)
- [Figure 9 candidate](../outputs/candidates/r19/figures/fig09_model_crosssections.png)

```bash
uv run python scripts/audit_r19_sections.py
uv run python scripts/audit_r19_sections.py --candidates
```

The first command writes only an audit under
`outputs/diagnostics/r19_sections_2026-11-13/`. The second additionally writes
isolated candidates under `outputs/candidates/r19/`. Candidate stage variants
are saved as text there; production stage files are not patched. The script
uses the existing compact model cache and protects production figures/tables,
source stages/helpers, frozen scientific inputs/references and the local
manuscript by before/after SHA-256 checks.

## Follow-up candidates: common physical depth scale

The later user-requested variant is saved separately in
`outputs/candidates/r19_layout/figures/`. It uses matched row limits of
1800/1400/1200/1100 m and proportional panel heights, so 100 m has the same
physical height everywhere in both figures. Shared figure dimensions/manual
panel positions enforce this; `fig03_layout_checks.json` and
`fig09_layout_checks.json` record the measured pixel spacing. Ticks remain
200 m apart. Small cast labels reference Figure 2; the model figure projects
observed cast positions onto its along-track distance coordinate, extending
only that coordinate mapping at endpoints, not the fields or seabed.

Light gray sparse hatching distinguishes seabed from valid weak-flow colors.
Temperature/salinity colormaps and their colorbars are blended with 30% white;
velocity colors and all numerical limits remain unchanged. The frame spans
0–173 km in both figures; no scientific section endpoint has been stretched.

```bash
uv run python scripts/audit_r19_sections.py --candidates --layout-update
```

Use **[Pickart / UFO 2025 multibeam bathymetry — citation to be confirmed]**
as a placeholder until Pickart supplies the preferred reference/credit.
Consolidated caption instructions are in `docs/revision_metadata.md`.
