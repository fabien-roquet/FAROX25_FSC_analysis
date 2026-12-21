# Revision metadata for the manuscript-editing agent

Updated: **13 November 2026**. Analysis revision:
`2026-11-13-r19-sections`. Baseline: `FAROX25_FSC_v4`.

This document records analysis changes for application to the manuscript
elsewhere. **No manuscript source or manuscript-folder figure has been edited.**
The v4 source SHA-256 remains
`af4c72e991876db329b9e2afe3c977e54a270689764b56f621e31a82e03cfc8c`.
The instructions below concern the completed VMP update and A2–A10 revisions.
A2/A3 clarify definitions and provenance. A4 supplies a short quantitative
check supporting the existing near-synoptic framing. Existing production
numbers and figures are unchanged by A2–A4. A5 adds observed-reach boundaries
to Figure 2 and clarifies the control volumes; numerical results are unchanged.
A6 harmonizes the bathymetry and label presentation of Figures 1 and 2 only.
A7–A10 update Figures 3, 4, 7 and 11; no analysis numbers change.
Other open A1–A12 tasks remain in `FAROX25_revision_tasks_2026-11-09.md` and the root
`FAROX25_action_plan.md`; they are not silently applied by this update.

## Required manuscript changes

| Location in v4 | Existing information | Required update |
|---|---|---|
| Methods, microstructure paragraph beginning “Turbulence was measured…” | 25 CTD stations | **28 CTD stations**, retaining the same three sampled sections and no FSC South VMP coverage |
| Results, paragraph beginning “The mixing analysis uses…” | 25 stations: 13 North, 9 Nolsø–Flugga, 3 Central | **28 stations: 14 North, 10 Nolsø–Flugga, 4 Central** |
| Methods, dissipation estimation and depth selection | QC and CTD association, no explicit mixed-layer exclusion | Add the independently diagnosed CTD mixed-layer depth and complete-window rule below. Apply this before region-specific mixing summaries. |
| Methods, processing software description | “using the ODAS processing library” | Clarify that the input is ODAS-converted MAT data and the analysis uses the included Python shear-spectrum implementation following the documented ODAS settings; the package does not execute or redistribute the proprietary ODAS library. |
| Figure 2 artwork | Previous converted-file inventory, without lateral connectors | Replace with the regenerated `outputs/figures/fig02_farox25_section_locations_occupations.png`. Three additional red squares occur at **STA001, STA019 and STA038**. Dashed lateral connectors and R1–R3 labels now define the observed reaches; see A5 below. |
| Figure 2 caption | Red squares described generically as VMP measurements | State that red squares identify **29 CTD stations with converted VMP recordings available**. Distinguish these from the **28 stations contributing usable dissipation**, because VMP039 fails the profile-level retained-estimate criterion. |
| Figure 6 caption | Dissipation at sampled CTD stations | If helpful for a self-contained caption, add that colored estimates use windows wholly below the CTD mixed layer. The figure and its main numerical comparison are unchanged. |
| Data availability / processed-data archive metadata | Frozen 27-recording input set | Identify the updated **30-conversion** inventory, compact dissipation windows and explicit full-window bounds, CTD matchup, mixed-layer definitions/flags and processing provenance. Keep original `.p` recordings as a distinct upstream data level. Do not invent a public DOI or claim publication has occurred. |

Suggested short Methods addition:

> To restrict the mixing analysis to below the surface mixed layer, we diagnose
> mixed-layer depth from the paired CTD profile as the first depth where
> potential-density anomaly exceeds its value at 10 m by 0.03 kg m−3. We retain
> an eight-second dissipation estimate only when its complete native-pressure
> window lies below this depth. The rule is applied uniformly to all profiles,
> independently of dissipation magnitude, before the region-specific averages.

Cite [de Boyer Montégut et al. (2004)](https://doi.org/10.1029/2004JC002378)
for the density criterion. References and crossing depths are interpolated
within bounded support, without extrapolation or crossing a vertical gap
larger than 25 m. An unresolved MLD cannot certify a below-MLD estimate.
All 62 CTD profiles in this dataset resolve MLD under this rule, approximately
**12–23 m**. The 10-m CTD grid limits its physical precision; interpolated
decimals are not metre-level accuracy. Existing station-bootstrap intervals
do not include MLD-definition or probe-calibration uncertainty. Keep these
limitations in Methods/supporting information; no lengthy new Results passage
is required.

## Counts and exclusions: keep recordings distinct from stations

| Quantity | Original v4 | Updated analysis |
|---|---:|---:|
| Converted MAT recordings available | 27 | **30** |
| Unique CTD stations represented by those recordings / Figure 2 markers | 26 | **29** |
| Retained dissipation recordings | 26 | **29** |
| Unique CTD stations with usable dissipation | 25 | **28** |
| FSC North / Nolsø–Flugga / FSC Central / FSC South usable stations | 13 / 9 / 3 / 0 | **14 / 10 / 4 / 0** |
| QC- and CTD-supported windows before mixed-layer screening | 5,224 | **5,422** |
| Complete windows retained below MLD | Not previously imposed | **5,352** |
| Stations reaching the 27.8 interface | 15 | **15** |
| Stations contributing to the ±50-m interface-band statistic | 16 | **16** |
| Stations contributing to dense-layer statistics | 14 | **14** |
| Stations contributing to the existing near-bottom statistic | 12 | **15** |

The two VMP003 recordings remain separate measurements at **one** station;
they are averaged within that station, which receives one station weight.
VMP008 remains a partial-depth profile. VMP039 remains archived and available
but is excluded from mixing: only four of its 145 windows pass the kinematic
checks, below the unchanged minimum of 20 supported windows per recording.
Do not describe five stations as discarded or missing. The newly available
VMP001, VMP019 and VMP038 all contribute below-MLD data. FSC Central's four
usable stations are VMP038, VMP048, VMP049 and VMP050.

The interface-crossing count (15) and interface-band contribution count (16)
answer different questions: reaching the interface is more restrictive than
sampling any of its ±50-m neighborhood. Retain this distinction.

## Main scientific numbers that must remain unchanged

These use the same existing interface-band population. Report the existing
manuscript precision; full-precision values are included for traceability.

| Quantity | Full-precision analysis value | Manuscript value |
|---|---:|---|
| Interface-band mean epsilon | 2.6607217793355994e-9 W kg−1 | **2.66 × 10−9 W kg−1** |
| Its 95% interval | 1.8653173965765227e-9 to 3.649918563162116e-9 | **1.87–3.65 × 10−9 W kg−1** |
| Interface-band representative K_rho | 2.0934499236775922e-5 m² s−1 | **2.09 × 10−5 m² s−1** |
| Its 95% interval | 1.5457662072273488e-5 to 2.702711204999404e-5 | **1.55–2.70 × 10−5 m² s−1** |
| Full-channel zero-storage epsilon requirement | 3.497274700989131e-7 W kg−1 | **3.50 × 10−7 W kg−1** |
| Required / observed interface-band epsilon | 131.44082662646622 | **131** |
| Maximum supported VMP depth | 972.848918717644 m | **973 m** |
| Minimum supported bottom clearance | 8.52840988888056 m | **8.5 m** |

The bulk N², buoyancy contrast, convergence, required diffusivity, both main
manuscript tables, all SSH/storage results and model diagnostics retain their
existing values. Figure 6 is pixel-identical to v4. The additions lie outside
its cold-water T–S viewport, and neither the additions nor the MLD screen
change the interface-band comparison in panel b. No figure renumbering is
needed. Abstract and conclusion numbers require no change from this update.

The source still supports the narrow comparison that the **sampled interface
mixing** is much weaker than the hypothetical zero-storage requirement.
Do not turn the broader below-MLD mean into a volume-weighted transformation
rate, infer unmeasured FSC South mixing, or strengthen the claim to universal
absence of local transformation.

## Additional statistics: optional supporting information

These are not replacements for the interface-band mean. Include them only
if useful for an existing sentence/table or a specific reviewer request.
Epsilon is in **10−9 W kg−1**; intervals are 95% station-bootstrap intervals.

| Region, with all windows wholly below MLD | Mean epsilon | 95% interval | Representative K_rho, m² s−1 | Stations |
|---|---:|---|---:|---:|
| All sampled below-MLD depths | **1.704914** | **1.495784–1.947925** | **1.870126e-5** | **28** |
| Light layer below MLD | **1.764389** | **1.552037–1.997473** | **1.703739e-5** | **28** |
| Dense layer | **1.835792** | **1.134700–2.744517** | **2.728956e-5** | **14** |
| Within 100 m of the local seabed | **3.018613** | **1.683735–4.550239** | **5.591463e-5** | **15** |

Depth averaging within recordings, equal recording weight within repeated
stations, equal station weight within sections and equal weight for the three
sampled sections are unchanged. K_rho is Gamma × mean(epsilon) / mean(positive
N²) on common support, rather than an average of pointwise ratios. Regions
overlap. They are sampled-section statistics, without domain-volume weighting.
The near-bottom group now includes three shallow, light-water stations; it
must not be relabeled as a deep-overflow-bottom estimate. A comparison of
unpaired regional means alone does not establish near-bottom enhancement.

On the **same below-MLD definition**, adding the three stations changes the
broader mean from **1.601096 to 1.704914 × 10−9 W kg−1**, or **+6.48%**.
The approximately **+39.55%** change in an unmasked all-depth audit is **not**
the interior-mixing statistic and should not be introduced into the manuscript
as evidence of stronger interior mixing.

VMP019's two high estimates have centers at 12.54 and 15.23 m, but their
complete pressure windows span approximately **9.91–15.16 m** and
**12.58–18.04 m**, both overlapping the diagnosed MLD of approximately 13 m.
They remain valid instrument-QC measurements in the archive and are excluded
from the interior statistic by window support. We cannot locate the energetic
contribution within each eight-second window. Do not say that the second
estimate was removed merely because its epsilon was high, or infer that all
its turbulence occurred above MLD. Filtering window centers alone would
retain a mixed-layer contribution.

## Reproducibility and machine-readable handoff

From the `FAROX25_FSC_analysis` directory:

```bash
uv run farox-fsc all
uv run farox-fsc all --baseline-v4
```

The default build uses the updated compact inputs and writes the normal
eleven figures and five manuscript-table/statistics files. The baseline build
uses the preserved v4 inputs, disables the later MLD screen and writes to
`outputs/baseline_v4/`. Neither needs optional MAT recordings or daily model
fields. Neither writes to manuscript directories.

- `outputs/checks/numbers.csv`: baseline v4 values, revised expectations,
  fresh values and audit status. Original v4 expectations are not overwritten.
- `outputs/checks/manuscript_revisions.csv`: the four changed displayed
  station counts. These four unique quantities occur in more than four prose
  locations because the total station count is repeated.
- `outputs/tables/manuscript_statistics.csv`: all fresh checked quantities,
  including the additional below-MLD statistics and coverage checks.
- `outputs/.work/tables/vmp_sampled_region_mixing.csv`: complete regional
  estimates and confidence limits.
- `outputs/.work/tables/vmp_mixed_layer_depth_by_station.csv`: independently
  recomputed CTD MLDs and criterion settings.
- `outputs/.work/tables/vmp_ctd_matched_bins.csv`: original estimates/QC,
  full-window bounds, prior inclusion, MLD and final inclusion flags.
- `outputs/.work/tables/farox25_vmp_cast_locations_figure02.csv`: the 29
  availability markers and associated recording IDs.
- `reference/analysis_revision.json`: explicit revised numerical/figure
  expectations and additional checks, separate from v4's original checks.
- `data/intermediate/VMP/processing_provenance.json`: new-recording controls,
  source hashes, original assessment provenance and native-window recovery.

Request `uv run farox-fsc fig06 --diagnostics` to expose the supporting
station/section/region tables under `outputs/diagnostics/tables/`. The earlier
impact assessments remain historical supporting evidence; this document
describes the **adopted production version** and supersedes their pending
adoption instructions.

## A2: thermodynamic definitions and density threshold

Completed on **12 November 2026**. Full evidence, source links, diagnostic
tables and limitations: [a2_teos10_consistency.md](a2_teos10_consistency.md).

Make only these limited manuscript changes if the definitions are not already
explicit in the version being edited:

| Location | Instruction |
|---|---|
| Hydrography Methods | State that the supplied gridded fields contain **Absolute Salinity and Conservative Temperature**, despite the legacy names `SAL` and `THETA`. Define sigma0 as potential-density anomaly referenced to **0 dbar**, in kg m−3 relative to 1000 kg m−3. |
| Model Methods | State that native BLBT02 temperature/salinity are interpreted as **CT/SA**, consistent with the provided TEOS-10 configuration and direct tracer output code, and that offline sigma0 is evaluated with GSW. |
| Annual model hydrography / threshold Methods | If specifying the averaging, say **mean of density calculated from each day's mean SA/CT**. Do not imply density was calculated from annual-mean SA/CT, or that sigma0 comes directly from an archived native-density variable. |
| Threshold explanation | Keep the observed **27.8** and model **27.675 kg m−3** definitions and the existing hydrographic calibration explanation. Do not describe the 0.125 offset as a TEOS-10 conversion, an SP-to-SA correction, or proof of an exactly uniform model density bias. |
| Model–observation mismatch wording | Where relevant, retain the different-year/state caveat. The audit does not isolate the physical cause of the remaining density difference. |

Possible concise model-methods wording:

> The BLBT02 configuration uses Absolute Salinity and Conservative
> Temperature. Potential-density anomaly referenced to 0 dbar is calculated
> with GSW for each day's mean tracer fields before forming annual statistics.

**No production figure, table, numerical claim or threshold changes are needed
for A2.** The approximately 0.09–0.15 kg m−3 density mismatch, 61.9-m pooled
calibration RMSE, all transports, storage estimates and VMP mixing results
retain their current manuscript values.

The following are audit/supporting-information results, not numbers to insert
into the main Results unless specifically needed:

- Recomputing observational sigma0 from the supplied gridded SA/CT changes
  section-mean density by +0.000525 to +0.001111 kg m−3. Local residuals are
  larger, up to 0.088624 kg m−3; do not imply pointwise identity.
- The recomputed-observation sensitivity still selects **27.675**, with
  pooled interface RMSE **61.9496 m**, versus **61.9321 m** in production.
  Typical mean interface displacements are −1.06 to −1.93 m; the largest
  localized displacement is 24.60 m. Supplied products are retained.
- Three native archive dates reproduce all 12 cached date/section interface
  fields exactly, including finite/missing support.
- Density of annual-mean T/S is a different operator and would select
  **27.705**. This is an **unadopted sensitivity**, not a new optimum for the
  current daily-density workflow. Do not update manuscript thresholds to it.
- Incorrectly applying SP-to-SA conversion again to native SA would raise
  spot-check section-mean density by **0.1311–0.1323 kg m−3**. That apparent
  removal of the density offset would be a processing error. No second tracer
  conversion is applied.

For complete archival lineage, the absent model extraction command/executed
run log and the MATLAB routine computing/gridding the supplied `SIGMA` remain
useful provenance to obtain. The available readmes, pinned source and numerical
sensitivity support the current analysis; they do not certify an unavailable
upstream routine. This limitation does not justify a speculative correction
or heavy rerun. The compact audit can be repeated with
`uv run python scripts/audit_thermodynamics.py`; the report describes the
optional three-date native-archive check.

## A3: boundary forcing and independence

Completed on **12 November 2026**. Source evidence and limits:
[a3_boundary_forcing_independence.md](a3_boundary_forcing_independence.md).

The inspected eNATL60 configuration has no enabled direct assimilation
increments. Daily **ocean** boundary conditions come from **GLORYS12 v1**,
which assimilates along-track satellite sea-level anomalies during the model
period; explicit tidal boundary forcing comes from **FES2014**. Consequently,
the model and satellite comparison has shared observational ancestry. The
strength of any resulting local error covariance has not been measured.

Apply these limited wording changes elsewhere:

| Location in v4 | Instruction |
|---|---|
| Model Methods, after introducing BLBT02 | Add the GLORYS12 ocean-boundary/FES2014 forcing description and distinguish no direct interior assimilation from indirectly inherited altimetric information. |
| Methods paragraph applying the SSH–interface relation to reprocessed DUACS, around source line 156 | Replace “independent estimate” with **“complementary estimate”**. Place the shared-boundary-information qualification here or in the preceding model description. |
| Interpretation of Figures 10b and 11d | Retain comparison of variability amplitudes/timescales; do not describe agreement as fully statistically independent validation or observational budget closure. One Methods qualification is sufficient unless stronger wording appears elsewhere. |
| Bibliography, if not already present | Cite Lellouche et al. (2021), *The Copernicus Global 1/12° Oceanic and Sea Ice GLORYS12 Reanalysis*, DOI **10.3389/feart.2021.698876**, together with the existing model-configuration reference. The bibliography has not been edited here. |

Suggested wording:

> Ocean lateral boundaries are supplied by daily GLORYS12 fields, with tidal
> forcing from FES2014. eNATL60 does not directly assimilate observations, but
> its GLORYS12 boundary conditions inherit satellite-altimetry information.
> The DUACS-based proxy therefore provides a complementary estimate of storage
> variability rather than a fully statistically independent validation.

**Keep the current figures, numbers and uncertainty estimates.** In particular,
the 0.52 volume-anomaly correlation, 6% volume-variability difference, tendency
standard deviations of 1.020/0.871 Sv, tendency correlation −0.087 and RMSE
1.398 Sv remain descriptive comparison statistics. Do not infer error
independence from weak daily correlation or introduce arbitrary uncertainty
inflation from the provenance link alone.

Do not say the exact vNov2024 L4 ADT file was assimilated into eNATL60.
GLORYS12 assimilates along-track SLA; the documented boundary path and the
later gridded ADT product are different data levels and processing vintages.
The forcing boundaries are those of the basin-scale model, not the FSC
control-volume faces. Exact historical boundary-file versions and their
local influence remain unquantified.

Keep unrelated uses of “independent” for station-error assumptions, shear
probe processing, or the absence of independent budget closure. No global
word replacement, new analysis, figure change or heavy rerun is required.

## A4: simple survey-time ADT check

Completed on **12 November 2026**, following the request to keep this simple.
The result supports the current **near-synoptic** framing. Retain Figure 4's
4–8 July mean ADT and the existing statement that the broad mesoscale
circulation remained coherent. No new core figure or expanded uncertainty
discussion is recommended.

| Same fixed survey footprint | Spatial ADT-pattern correlation | RMS ADT change | Mean ADT change |
|---|---:|---:|---:|
| 4–8 July, four elapsed days | **0.976458** | **1.262794 cm** | **−0.747538 cm** |
| 4–9 July, full configured occupation interval | **0.958890** | **1.452709 cm** | **−0.561960 cm** |

The spatial ADT range across this footprint stays near 20 cm. That domain
range is distinct from the existing 10–17 cm along individual sections; keep
the existing section-range statement unchanged.

At most, add one supporting sentence to the circulation Results or use it in
a reviewer response:

> The daily DUACS ADT pattern remained coherent during the survey: between
> 4 and 9 July, the spatial pattern correlation was 0.96 and the RMS ADT
> change was 1.5 cm over the fixed survey footprint.

For a clause referring specifically to Figure 4's four-day window, use
**4–8 July, r = 0.98 and RMS change = 1.3 cm** instead. Prefer the single
full-occupation sentence for the manuscript; do not add both sets of numbers
or call 4–9 July four elapsed days. These are descriptive spatial comparisons
at the DUACS-resolved scale, not a claim of identical instantaneous transports
or unchanged dense-water storage.

Traceability: **329 common native DUACS cells**, weighted by spherical cell
area, within the union of the station-bounded survey reaches; the same cells
are used on all six dates. Correlation compares spatial patterns after
spatial-mean removal, while RMS change includes the mean offset. No
independent-sample significance test or new error model is introduced.

Full report: [a4_survey_adt.md](a4_survey_adt.md).
Rerun: `uv run python scripts/audit_survey_adt.py`.
Full-precision tables and the supporting three-panel map are in
`outputs/diagnostics/a4_survey_adt_2026-11-12/`. These are supporting outputs,
with no manuscript-figure renumbering or production-table replacement.

## A5: control-volume definitions and Figure 2 boundaries

Completed **12 November 2026**. Detailed methods, audit outputs and rerun
commands: [a5_control_volume_geometry.md](a5_control_volume_geometry.md).
**All existing numbers, tables, model caches and other figures are unchanged
by A5.** No heavy model rerun is required. The following instructions are for
application elsewhere; the manuscript and its figure directory remain untouched.

| Location in v4 | Minimal change |
|---|---|
| Figure 2 artwork | Use the current analysis PNG, including the VMP update and dashed lateral connectors/R1–R3 labels. Keep the filename and figure number. |
| Figure 2 caption | Add: **“Dashed segments connect the station-bounded transect endpoints and define the lateral limits of the three observed reaches: R1, FSC North–Nolsø–Flugga; R2, Nolsø–Flugga–FSC Central; and R3, FSC Central–FSC South. The full North–South control volume is their union.”** Retain the VMP availability/usable-data distinction above. |
| Observational volume Methods | State that transverse boundaries follow the actual section polylines between their first/last CTD casts, with straight endpoint connectors on each side. These are geographic cuts, without extension to the coastline and without impermeability imposed. |
| Model volume Methods | Specify **one A–B–D–C quadrilateral**, shared geographically with the historical DUACS integration and represented on each dataset's native grid. It approximates the survey domain but is not the same as the observed station-span union. Model exact-section transports are separate from these budget-endcap integrations. |
| Model-budget Results, around source line 292 | Replace **“the mean dense-volume tendency for the three control volumes combined”** by **“the mean dense-volume tendency within the model control volume”**. Keep +0.001 Sv and all other reported numbers. |
| Observed-budget equation and its explanatory paragraph, around source lines 114–117 | Resolve the duplicate lateral term as below. Do not introduce a measured observational side transport or recalculate the residual. |

**Observed-budget notation:** the code computes the unresolved residual as
`R = dV/dt − ΔQ`, with `ΔQ = Q_north − Q_south`. The existing equation lists
`Q_lateral` separately while the paragraph also includes lateral exchange in
`Q_res`. The smallest consistent edit is

**dV/dt = Q_north − Q_south + Q_res**,

defining `Q_res` as the combined unresolved lateral exchange, interface
transformation, proxy-unrepresented change and observational error. Keep
the existing table/Figure 8 residual and its sign. If the editor prefers to
retain a separate lateral symbol in the formal equation, explicitly state
that only its **sum** with the other residual contributions is estimated;
do not describe those two terms as separately diagnosed.

Do not claim that the drawn lateral boundaries are closed walls or that
geometry establishes negligible exchange. The retained model BD boundary
has an annual mean inward dense transport of approximately **0.165 Sv**;
the AC dense transport is zero in this cache, which does not establish
impermeability. Both model side fluxes are already included in the budget.
The observed and model sides are different cuts, so this number is not an
observational correction. A brief qualification in Methods is sufficient;
no additional core Results paragraph is required for A5.

The model vertices, if needed in supporting Methods, are A=(−0.82,61.63),
B=(−3.70,62.28), D=(−5.80,61.00), C=(−4.20,60.20), in longitude/latitude.
Existing geometric footprint areas are approximately **13,298, 10,352 and
6,494 km²**, totaling **30,144 km²**. They are not the clipped active-interface
areas and must not replace the existing `A_pyc` in the bulk-mixing calculation.
These definitions can be added without inserting a new numerical area table.

The audit confirms valid, nonoverlapping polygons and disjoint ADT masks;
their union matches an independently constructed North–South outer boundary.
Same-date volume estimates and bootstrap draws add across reaches. This does
**not** require tendencies fitted over different occupation windows to add.
Native mesh and one-day checks reproduce the cached volume and four edge
transports exactly, preserving all 300 levels and partial cells. Both model
cache hashes are unchanged. The separate diagnostic map compares the observed
union with the model quadrilateral; it is not a new manuscript figure.

For machine-readable geometry and full-precision audit values, use
`outputs/diagnostics/a5_control_volumes_2026-11-12/`:
`control_volume_domains.geojson`, `domain_areas_and_masks.csv`,
`geometry_checks.json`, `model_boundary_fluxes.csv` and
`native_one_day_cache_check.csv`. The normal production figure is
`outputs/figures/fig02_farox25_section_locations_occupations.png`.

## A6: bathymetry and map-label presentation

Completed **13 November 2026**. Use the current analysis Figures **1 and 2**,
with the same filenames and numbering. Figure 2 includes both the A1 VMP
availability update and A5 reach boundaries. Do not substitute the earlier
A5 image after adopting A6.

- Both figures now use **cmocean.deep**, a linear **0–4000 m** scale, identical
  ticks and a **Depth (m)** colorbar, with shallow water at the top. The same
  depth now has the same color in both figures. Figure 2 previously ended
  at 2000 m. This is a color-scale change, not changed water depths.
- Figure 1 current labels are larger, upright and boxed in white, retaining
  the red/black pathway colors. Water masses **MNAW and NAW** are italic in
  pale cream rounded boxes. Their locations and all sixteen arrow paths,
  directions and line styles are unchanged.
- Figure 1 replaces “Faroese” with **“Faroe Islands”**, moves the North
  Atlantic Ocean label fully inside the frame and enlarges isobath labels.
  Figure 2 retains its geographic, cast and control-volume labels.

For the external editor, only replace the two figure files. Optionally add
to Figure 1's caption: **“Current names are upright; water-mass labels are
italic.”** Retain the existing red/black arrow explanation and all acronym
expansions. A separate scale explanation is unnecessary unless useful for
cross-referencing the maps. No Methods, Results, numerical table, threshold,
uncertainty or scientific interpretation changes are needed for A6.

The existing display-only smoothing in Figure 1 and unsmoothed Figure 2
bathymetry are retained. Scientific integrations do not read the new shared
presentation configuration. All numerical data and model caches are unchanged.
Details and rerun commands: [a6_bathymetric_maps.md](a6_bathymetric_maps.md).
A7–A10 are now completed below. A11's scientific claim review and A12's
publication preparation remain outstanding.

## A7–A10: section markers, ADT arrows and labels

Completed **13 November 2026**. Use the latest analysis images for Figures
**3, 4, 7 and 11**, with existing filenames and numbering. These changes
add to A1–A6 above; do not restore older map or section images. The manuscript
and its figure directory have not been edited.

| Task / location | External manuscript instruction |
|---|---|
| A7, Figure 3 artwork/caption | Replace the image; add **“Triangles along the top indicate CTD cast positions.”** The positions are actual casts (18 North, 18 Nolsø–Flugga, 14 Central, 12 South), not interpolated grid columns. No station numbers or new VMP encoding. |
| A8, Figure 4 artwork | Replace the image with labels offset from the arrows and the corrected 0.2 m/s key. The ADT field and all measured arrow velocities remain unchanged. |
| A8, Figure 4 caption / any associated arrow description | Describe arrows as **“mean valid 0–100 m section-normal absolute geostrophic velocity at each CTD cast, projected onto the local section normal.”** They are not complete measured horizontal surface-current vectors. Keep the one-arrow-per-cast and five-day ADT-mean definitions. |
| A9, Figure 11c artwork | Replace the image. The existing observed markers now carry **0.37, 0.60, 0.45 and 0.53**, in downstream order. These are already calculated results; no new Results sentence or additional panel is needed. |
| A10, Figure 7 artwork | Replace the image. The right-hand label is now **Pycnocline depth (m)**; a single shared legend is outside the panels. Larger depth values still appear higher in all four panels. If needed for clarity, add **“Depth values increase upward on the right axes”** to the caption. |

**Figure 4 scale correction:** the old reference arrow did not include the
longitude/cos(latitude) conversion already used for the cast vectors. The
new key is calibrated at **61.2°N** and is **2.075749608 times longer**, still
denoting **0.2 m/s**. This factor corrects only the reference artwork. **Do not
multiply velocities, transport estimates or uncertainties by it.** All cast
velocity values/directions and actual arrow lengths are unchanged. At most,
note the corrected reference arrow in a revision response; no main-text
numerical correction follows from it. If there are speed estimates read
manually from the old figure, replace those using the exported cast data.

The real-input audit finds **62 finite cast vectors**, with 18/18/14/12 in
downstream order. The scalar average uses available finite gridded levels
between 0 and 100 m after the existing horizontal interpolation, converted
from cm/s to m/s. There is no extrapolation beyond finite support; existing
internal-gap interpolation is retained. Positive velocity is left of a
west-to-east transect and has a northward component. Do not infer an
along-section current from these projected vectors.

All numerical result tables, SSH regression/storage values, uncertainties,
thresholds and VMP statistics are unchanged. No model-SSH proxy has been
restored, no additional smoothing or heavy processing has been introduced,
and no new core figure or renumbering is needed. A11 remains the appropriate
place to review physical claims about flow structure, mixing and closure.

Methods and rerun instructions: [a7_a10_figure_updates.md](a7_a10_figure_updates.md).
Audit products: `outputs/diagnostics/a7_a10_figure_updates_2026-11-13/`, including
`figure04_cast_vectors.csv`, `figure04_arrow_checks.json` and
`figure03_07_artist_checks.json`. The vector CSV provides support counts and
depth bounds for any station-specific query; avoid filling unmeasured vector
components or depths with zeros.

## R19: section seabed and Faroe/Shetland labels — investigation only

Completed **13 November 2026** as an audit and **separate candidate figures**.
Production revision `2026-11-13-a7-a10-figures`, production images, science
inputs/calculations and all manuscript files remain unchanged. Do not treat
the candidates as adopted production references.

Full findings table, exact inputs/functions, replacement caption sentences
and a short reviewer response are in
[r19_section_bathymetry.md](r19_section_bathymetry.md).

- **Figure 3:** bottom from the supplied `regdist`/`regbat` section MAT files,
  documented as updated with **UFO 2025 multibeam**; linear interpolation and
  a three-point display smoothing. It is not GEBCO or cast-end depths.
- **Figure 9:** bottom reconstructed from sampled native model wet-cell
  thicknesses, with native `tmask` and conservative wet-stencil support.
  The horizontal path is observation-defined, but **observational bathymetry
  is not imposed on model fields**. It is an effective sampled model bottom,
  not an untouched raw native-grid bottom-depth contour.
- Preserve the model's near-bottom missing-field gaps. Some nodes above the
  drawn bottom have finite model thickness but zero valid field samples;
  these must not be painted gray or filled. Near-white valid weak velocity
  is also distinct from missing data. Space beyond section endpoints is
  unplotted, not an extension of the seabed.
- Prepared candidates change only the existing seabed fill to neutral gray
  and add “Faroe”/“Shetland” labels on the bottom row. All field values,
  masks, contours, cast triangles, jet stars, axes, scales and ordering
  remain as in the current recipes.

Candidate images are under `outputs/candidates/r19/figures/`; production
figures were not overwritten. Adopt them elsewhere only with the report's
caption sentences, which distinguish the two bottom sources. The inspected
captions are those in the available local v4 source; a newer Overleaf caption
was not available for comparison. No Results numbers need changing for R19.

### R19 follow-up: matched section heights and improved contrast

Prepared a further **candidate-only** variant under
`outputs/candidates/r19_layout/figures/`. Production figures remain unchanged.
Rerun with `uv run python scripts/audit_r19_sections.py --candidates --layout-update`.

- Both figures share row limits **1800/1400/1200/1100 m**, North to South,
  and row heights proportional to these depths. A 100-m interval has exactly
  the same physical height in every panel of both figures. Depth ticks retain
  a common **200-m** interval. The figures share fixed dimensions and panel
  placement, rather than independently autosizing their axes.
- Small cast numbers above each section match Figure 2's numbering and
  occupation direction. Figure 3 retains its cast triangles. Figure 9's
  numbers locate the observed casts along the model transect using longitude
  interpolation, with linear endpoint extrapolation where a cast is slightly
  outside the cached path. These labels are observational reference positions,
  not additional model samples. Both display frames span 0–173 km; original
  field endpoints and white outside-span margins remain intact.
- Seabed is light neutral gray with sparse thin diagonal hatching, confined
  below the existing bottom profile. Missing model-water samples remain
  white. Temperature/salinity palettes are blended with **30% white**, including
  their colorbars. Values, contour levels and numerical color limits are
  unchanged; the velocity palette is unchanged.

Suggested additional caption clauses after adopting these candidates:
**“Depth limits vary between rows, with a uniform vertical distance per
100 m in both figures. Cast numbers correspond to Figure 2.”** For Figure 9,
clarify that these are reference positions of the observational casts.
Describe the seabed as **gray hatched shading** in the earlier R19 sentences.

For the observed bathymetry citation, insert the explicit placeholder:
**[Pickart / UFO 2025 multibeam bathymetry — citation to be confirmed]**.
Ask Pickart for the preferred dataset/cruise reference, credit wording and
any archive/access conditions. No DOI, bibliographic record or public-data
license has been invented. This placeholder supplements the existing supplied
README provenance; it does not replace it. No manuscript or bibliography
file has been modified.

### R19 adoption — approved 13 November 2026

The user approved the updated layout candidates. **Figures 3 and 9 are now
adopted in `outputs/figures/`**, including shared section heights/depth scales,
cast numbers, lighter temperature/salinity colors, gray hatched seabed and
Faroe/Shetland labels. Earlier candidate-only/pending statements above record
the investigation history and are superseded by this adoption for artwork.
Manuscript and bibliography edits remain for the external writing agent.

Use the production images, retain the Pickart citation placeholder and apply
the R19 caption instructions above. No scientific result changes. Production
figure recipes now use `section_presentation.py`; normal `farox-fsc fig03`,
`fig09` and `all` regenerate the approved rendering. Original-v4 section
recipes are preserved under `reference/v4/stages/` and selected by
`--baseline-v4`. Previous references remain unchanged.


## Figure 1: retain IFSJ on the western side — 14 December 2026

The circulation schematic now removes the eastward crossing at the downstream
end of the IFSJ (`ppt_arrow_03`). The upstream route is retained; the final
segment continues south/southwest on the Faroe/western side and ends beside,
but distinct from, the red SFC arrowhead. Its new endpoint is 3.39°W, 61.61°N
(SFC: approximately 3.67°W, 61.76°N). This follows the coauthor's comment that
the 2025 survey did not show a transposition to the eastern side.

Reproduce with `uv run farox-fsc fig01`. Only the tail coordinates in
`configs/figure01_circulation.toml` change; all other paths, labels, colors,
background bathymetry and numerical diagnostics are retained. The previous
configuration and revision metadata are preserved under
`reference/revisions/2026-12-14-ifsj/`.

Replace the manuscript Figure 1 image with the new production
`outputs/figures/fig01_regional_context.png` in the external manuscript-editing
workflow. No new scientific numbers or caption changes are required by this
schematic correction. Manuscript files are not changed here. The earlier
submission audit's eleven-image identity check is a snapshot from before this
intentional Figure 1 update.


## Figure 3 star visibility — 14 December 2026

Enlarged the yellow jet-core stars in all four velocity panels (scatter area
72 to 160 points squared). Locations, color, outline and scientific fields
are unchanged. Reproduce with `uv run farox-fsc fig03`. The updated production
image is `outputs/figures/fig03_observed_velocity.png`; replace its manuscript
copy externally. No caption or numerical updates are needed.


## Figure 9 jet-core stars — 14 December 2026

Add yellow, black-edged stars matching Figure 3 to the four model velocity
panels. Each marks the most negative finite section-normal velocity in the
displayed annual-mean dense layer, using the model-equivalent density
threshold 27.675 kg m−3 and the existing below-bottom mask. This is the
jet core of the mean field, not the mean position of daily jet cores.
The same definition is applied to the optional July-mean rendering.

Suggested caption addition: “Yellow stars mark the strongest southward
velocity within the dense layer of each annual-mean section.”

Reproduce with `uv run farox-fsc fig09`. Scientific fields, contours and
numerical diagnostics are unchanged; no annual processing is needed.
Manuscript image replacement and caption editing remain external.


## Figure 9 cast triangles — 14 December 2026

Added small downward black triangles with white edges above all twelve
model-section panels, matching Figure 3. They use the existing projected CTD
positions, directly below the corresponding cast numbers; no fields or
section limits are extended. Reproduce with `uv run farox-fsc fig09`.

The earlier instruction to remove “Triangles” from the Figure 9 caption is
now superseded: “Triangles and cast numbers locate observed casts projected
onto the model transects and refer to Figure 2” correctly describes the new
figure. Retain the yellow jet-core star explanation from the preceding update.
No manuscript edits or scientific-result changes are made here.


## Provider bathymetry permission and revised manuscript — 14 December 2026

The current manuscript has a 189-word Plain Language Summary; the earlier
shortening request is resolved. All eleven manuscript images match current
production outputs. This supersedes the earlier snapshot warning about
missing updated figure copies. No manuscript file was edited in this work.

The provider authorizes inclusion of the four supplied multibeam section
profiles in the GitHub analysis package, rather than the FAROX-only data
repository. Git ignore exceptions now include precisely these profile files
and their attribution README, leaving the other CTD/LADCP products excluded.
Scientific inputs and their hashes are unchanged. This supersedes the pending
provider-credit/permission item for these files. It does not impose MIT or
CC BY licensing on the provider's data.

For the Figure 3 caption, add: “The bottom topography is from shipboard
multibeam data.” This is the provider's wording with singular agreement
corrected. No vessel name or further formal citation is requested. The
current revised caption does not yet include this sentence; apply externally.
The previous Pickart/UFO citation-placeholder instruction is superseded.
