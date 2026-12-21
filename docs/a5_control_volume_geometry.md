# A5: control-volume geometry and boundary audit

Completed **12 November 2026** against manuscript `FAROX25_FSC_v4` and the
released analysis inputs. **No manuscript files were edited. No annual model
processing was run, and neither model intermediate was changed.**

The adopted Figure 2 now shows the three observed reaches and their lateral
connectors. Their definitions, area calculations and masks share one module,
[control_volumes.py](../src/farox25_analysis/control_volumes.py). The model and
historical DUACS calculation retain their existing, distinct quadrilateral.
Before/after comparisons reproduce the original area arrays, masks, volume
time series and bootstrap draws exactly. A5 changes the Figure 2 artwork and
the documentation of the geometry, not any existing manuscript number.

## Observed reaches

Each transverse boundary follows the supplied section longitude/latitude
polyline between the first and last actual CTD casts. The existing operator
samples this line at 500 along-section locations. Adjacent sections are paired
by their nearest endpoints, and straight segments connect the endpoints on
each side. There is no extension to a coastline or depth contour.

| Figure 2 label | Bounding sections | Existing geometric footprint, km² | Native cruise ADT cells | Cruise ADT wet-cell area, km² |
|---|---|---:|---:|---:|
| R1 | FSC North → Nolsø–Flugga | 13,297.84 | 146 | 13,386.38 |
| R2 | Nolsø–Flugga → FSC Central | 10,352.01 | 113 | 10,548.06 |
| R3 | FSC Central → FSC South | 6,494.25 | 70 | 6,612.21 |
| Full North–South | Union of R1, R2 and R3 | 30,144.10 | 329 | 30,546.65 |

All three polygons are valid, their interiors do not overlap, and their union
equals the outer boundary constructed independently from the North/South
transects and lateral connectors. Native cruise ADT cell masks are disjoint.
Their same-date volume sums reproduce the union volume, including bootstrap
draws. The largest floating-point summation difference is **0.00390625 m³**,
against volumes of order 10¹³ m³.

This additivity concerns **the same calendar date and bootstrap draw**. The
published reach tendencies use different occupation windows. Their fitted
slopes and uncertainties need not sum to the fitted full-channel tendency;
the geometry check does not require changing Table 1 for that reason.

The geometric areas use the retained local planar projection, separately for
each reach; the full area is their sum. The satellite integrals use native
cell-center selection and spherical cell areas. The cruise operator uses
R² cos(latitude) dlongitude dlatitude; the historical operator uses spherical
cell bounds. A5 deliberately preserves both original quadratures. Their area
differences are grid representation/projection differences, rather than a
missing strip to be corrected by altering the integration footprint.

GEBCO is interpolated onto the native satellite grid. Dense thickness is
clipped to **0 ≤ H − D ≤ H**, where H is water depth and D is the inferred
interface depth. All 329 selected cruise cells have finite positive water
depth, but the area where the inferred interface lies inside the water column
is smaller and varies with date: **24,743.87–25,299.18 km²** across the current
cruise volume time series. Geometric footprint, wet-cell area and active
interface area are different quantities. None should replace the existing
bulk-mixing `A_pyc` estimate merely because it has a similar unit.

## Model and historical DUACS domain

The model budget uses **one** configured quadrilateral, ordered **A–B–D–C**:

| Vertex | Longitude, degrees east | Latitude, degrees north |
|---|---:|---:|
| A | −0.82 | 61.63 |
| B | −3.70 | 62.28 |
| D | −5.80 | 61.00 |
| C | −4.20 | 60.20 |

The source coordinates remain in `[control_volume]` of
[enatl.toml](../configs/enatl.toml); `model_vertices()` supplies them to the
model processing, cache loader, historical DUACS integration and audit.
AB and CD are its end boundaries, while AC and BD are lateral boundaries.
The end boundaries approximately span the northern and southern survey
limits, but **are not the exact measured section polylines**. Model transports
on exact FAROX sections are a separate diagnostic, not the same integrations
as these budget endcaps.

The historical DUACS integration selects **319** native wet cells, with area
**29,598.23 km²**. The native model selects **26,427** wet T cells, with area
**29,822.73 km²**. These use the same prescribed geographic quadrilateral but
different native grids, metrics and seabed representations. They are not
expected to have identical wet areas or constant volume offsets.

The observed union and model quadrilateral are also geographically distinct.
For a fair polygon comparison, projecting both at the same reference latitude
of 61.2°N gives areas of **30,226.20** and **29,769.29 km²**, with intersection
**27,908.74 km²**. Approximately **2,317.46 km²** of the observed union lies
outside the model polygon, while **1,860.55 km²** of the model polygon lies
outside the observed union. These common-projection diagnostic areas are not
replacement production areas. Preserve the domain distinction in Methods;
do not imply exact geographic coincidence in the model–observation comparison.

## Native model boundary and flux check

The geographic polygon selects native T-cell centers. Differences of this
binary mask identify the U/V faces of its actual stair-step C-grid boundary.
Fluxes use the existing native horizontal metrics, vertical levels, partial
cells and face-density selection. Boundary labels retain the existing
nearest-segment assignment at the corresponding T-cell indices. The audit
plots the native face segments separately from the ideal geographic line.
No smoothing, fractional-area remapping or altered edge assignment was adopted.

The static mesh check retains all **300 vertical levels** and verifies that
every cached dense volume is finite, nonnegative and bounded by the selected
wet-column capacity, **2.8265545 × 10¹³ m³**. A native one-day calculation on
**2 July 2009** independently reproduces the cached dense volume
**1.5915604246528 × 10¹³ m³** and all four boundary transports exactly.
All cached valid-day net transports also equal the sum of the four edges.
The unit test checks the discrete boundary/divergence identity on a
nonrectangular mask. These are geometry and implementation checks; they do
not establish physical closure of the density-class budget.

| Boundary | Annual mean dense transport, Sv; positive inward |
|---|---:|
| AB | +2.17936 |
| CD | −2.41947 |
| AC | 0.00000 |
| BD | +0.16499 |

These edge means use all 365 daily flux records; the existing manuscript
budget means use the 363 dates with all tendency terms available. Preserve
that distinction rather than replacing its printed net-budget mean.

In particular, **BD is not closed to dense-water exchange**. Its mean inward
flux is about 0.165 Sv. Zero dense-class transport on AC in this cached
period does not make that segment an impermeable wall. These model-side
results are not measurements of lateral exchange across the different
observed footprint. Retain both side terms in the model budget and describe
observational lateral exchange as unmeasured rather than negligible by
construction.

## Figure 2 and minimal manuscript instructions

The analysis output is
`outputs/figures/fig02_farox25_section_locations_occupations.png`. The six
black dashed connectors join observed transect endpoints; existing colored
transects provide the transverse boundaries. Labels R1–R3 identify the table
above. The full North–South volume is their union, not a fourth overlaid box.
The existing VMP availability markers are retained. The model quadrilateral
is shown on a separate diagnostic map to keep Figure 2 readable. Bathymetry
style changes remain under A6.

The external manuscript editor should make these limited changes:

1. Add the station-bounded reach definition to the observational volume
   Methods and define R1–R3 in the Figure 2 caption.
2. In the model-budget Results, replace “the three control volumes combined”
   by **“a single quadrilateral control volume”**. Distinguish it from the
   observed union and the exact-section model diagnostics. Retain all numbers.
3. The observed-budget equation currently includes `Q_lateral` explicitly,
   while its prose also puts lateral exchange inside `Q_res`. The analysis
   estimates only **R = dV/dt − (Q_north − Q_south)**. A minimal consistent
   equation is **dV/dt = Q_north − Q_south + R**, with lateral exchange,
   interface transformation and other unresolved contributions inside R.
   Use the existing residual symbol if desired. This clarifies the already
   calculated quantity; it does not partition or recompute that residual.
4. Avoid using topographic confinement or the drawn connectors as proof that
   lateral exchange vanishes. Do not turn the +0.165-Sv model-side transport
   into an observational correction. No new Results paragraph, table values,
   threshold or figure numbering is required.

The consolidated handoff is [revision_metadata.md](revision_metadata.md).

## Reproduce and inspect

From the package directory, using only distributed compact inputs:

```bash
uv run farox-fsc fig02
uv run python scripts/audit_control_volumes.py
```

Optionally add the read-only static-grid and **single-day** native check:

```bash
uv run python scripts/audit_control_volumes.py \
  --model-data-dir /media/disk3/share_disk3/eNATL60FAROE
```

The default native date is 2009-07-02; `--model-day` can select another
available date. Neither command executes the annual processing script or
writes model caches. An archive path is unnecessary for the compact audit.

Outputs are isolated in `outputs/diagnostics/a5_control_volumes_2026-11-12/`:

- `control_volume_domains.geojson`: named reach polygons, full union, model
  quadrilateral and six lateral segments, with geographic coordinates.
- `domain_areas_and_masks.csv`, `geometry_checks.json`: areas, masks,
  topology, overlap and volume-additivity checks.
- `observed_and_model_domains.png`: both domain definitions on one audit map.
- `model_boundary_fluxes.csv`: four cached annual boundary summaries.
- With the native archive: `native_cgrid_boundary.png`,
  `native_boundary_face_counts.csv` and `native_one_day_cache_check.csv`.
- `provenance.json`: script, geometry-module and cache hashes, selected
  native-field fingerprints and explicit no-annual-processing status.

Original v4 rendering remains available with
`uv run farox-fsc all --baseline-v4`; it omits the later Figure 2 overlays.
