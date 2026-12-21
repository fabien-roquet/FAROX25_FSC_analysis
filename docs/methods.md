# Reproduction scope and fixed scientific choices

The reference is manuscript `FAROX25_FSC_v4`, identified by its SHA-256 in
`reference/manuscript.json`. Only its eleven main figures and analysis-derived
numerical claims are production targets. The default build additionally uses
the explicit revision `2026-11-13-r19-sections`; the original checks and
inputs remain available through `--baseline-v4`. Changes for an external
manuscript-editing agent are listed in [revision_metadata.md](revision_metadata.md).
The manuscript source is not edited.

Figures 1 and 2 share a linear 0–4000 m `cmocean.deep` presentation and a
positive-down Depth (m) colorbar. The shared `configs/map_style.toml` applies
only to rendering; smoothing and scientific integration inputs/operators are
unchanged. Figure 1 uses upright current labels and italic water-mass labels.
See [the A6 map revision](a6_bathymetric_maps.md). Historical v4 map styles and
circulation configuration remain available through `--baseline-v4`.

A7–A10 add actual-cast markers to section plots, annotate the existing
observed U points, and simplify the SSH depth label/legend without changing
data or numeric axis orientation. Figure 4 arrows show valid-level mean
0–100 m section-normal ABSGVEL projected onto the local normal. Its eastward
0.2 m/s key now applies the same longitude correction at 61.2°N as the
geographic arrow convention; actual vector values are unchanged. See
[the figure-update audit](a7_a10_figure_updates.md).

The three observed reaches follow actual station-bounded transect polylines,
with straight lateral connectors between neighboring endpoints. Their union
defines the full observed North–South volume. The model budget and historical
DUACS proxy instead use one configured A–B–D–C quadrilateral; model budget
endcaps are distinct from exact-section model transport diagnostics.
[control_volumes.py](../src/farox25_analysis/control_volumes.py) supplies the
shared definitions to drawing, masks and integrations, retaining the original
cell-center selection and area quadratures. Lateral connectors are cuts,
not impermeable walls. See [the A5 audit](a5_control_volume_geometry.md) for
wet/active areas, native C-grid checks and the nonzero modeled side exchange.
A5 adds only Figure 2 boundary artwork; existing numerical results and caches
are unchanged. Historical v4 rendering skips these overlays.

Observed dense water uses sigma0 >= 27.8 kg m-3. The model uses its independent
hydrographic optimum, 27.675 kg m-3. The threshold scan is recalculated from
the retained exact-section daily density fields; it does not tune transports.
Native model vertical levels, partial-cell treatment, geographic rotation,
section sampling and daily variability are inherited unchanged.

The supplied observation `SAL`/`THETA` fields and native BLBT02 tracers are
interpreted as Absolute Salinity and Conservative Temperature. Model sigma0
is calculated with GSW from each day's mean SA/CT, then averaged across days.
The legacy cache description saying `potential_temperature` does not change
those operands and is preserved only for schema-v4 cache identity. The A2
[source/numerical audit](a2_teos10_consistency.md) documents this interpretation,
remaining upstream provenance limits and the unchanged threshold after
recomputing observational density from its gridded SA/CT.

Processed CTD/LADCP sections use the supplied approximately 2-km/10-m grid.
Transport uncertainty is 0.036 m s-1, coherent within station columns and
independent across stations. Interpolated columns do not create independent
casts. Section-difference uncertainties are added conservatively. The original
small differences between transport operators used for the bulk calculation
and the SSH budget are retained and exported at full precision.

Interpolation counts are explicit: 12x for the standalone directional
transports and bulk N², and 8x for SSH integration and the Figure 11 observed
transport markers, matching the supplied v4 figures. The earlier shared
namespace could accidentally let the SSH 8x setting alter later bulk or
transport-number calculations. The reproduction fixes those settings locally
and declares the Figure 11 override in the registry. Thus individual figure
recipes and the combined number recipe reproduce the same published quantities
independently of the preceding stage's incidental constants.

The bulk calculation uses delta_b = mean(N²) * 100 m. N² is averaged within
plus/minus 50 m of each local 27.8 interface, by valid column, section and then
the two bounding sections. Gamma = 0.2 and reference density = 1027 kg m-3.
This is the hypothetical zero-storage requirement for the observed convergence.

Direct VMP estimates are associated only with their logged CTD station. Mean
epsilon and positive N² use common depth support; K_rho = Gamma * mean(epsilon)
/ mean(N²). Repeated profiles are combined within stations, stations within
sections, and the three sampled sections receive equal weight. The fixed-seed
5000-replicate station bootstrap is recalculated. FSC South has no VMP data.
These are sampled-section statistics rather than a complete area-weighted
domain transformation rate. The calibration remains provisional, using the
supplied 2023 M2848/M2849 certificate sensitivities; the station-bootstrap
interval does not include probe-calibration uncertainty.

The current VMP collection contains 30 converted recordings at 29 stations;
29 recordings at 28 stations provide usable dissipation. Before region-specific
averages, the current build diagnoses MLD as the first CTD sigma0 increase of
0.03 kg m-3 relative to 10 m and requires every complete eight-second spectral
window to lie below it. The original native-pressure window bounds are stored
with the compact bins; pressure-to-depth conversion uses GSW at the logged
latitude. Reference and threshold crossings are interpolated without
extrapolation or gaps larger than 25 m. Missing MLD is explicitly excluded;
missing window bounds on otherwise supported data fail the build. The mask
does not use epsilon magnitude and retains original values and instrument QC.
All 28 usable stations remain, providing 5,352 interior windows. The existing
interface/dense populations and Figure 6 are unchanged. The default broader
mean is now explicitly below MLD, rather than an all-depth average. MLD's
10-m CTD resolution and definition uncertainty are not included in station
bootstrap intervals. See [de Boyer Montégut et al. (2004)](https://doi.org/10.1029/2004JC002378).

The SSH fit uses the 48 native casts with a resolved interface. Its calibration
uncertainty uses within-section moving blocks of three casts and 5000 draws
with fixed seed 2507. The same coefficients are carried coherently through
each volume time series; occupation-window slopes preserve temporal covariance.
Formal satellite mapping error is propagated separately. Structural regression
scatter is not redrawn independently at every date. These conditional tendency
intervals do not quantify interface variability unrelated to SSH.

Historical DUACS uses its native daily 0.125-degree grid, spherical cell areas,
and the original control polygon and bathymetry. No spatial upsampling or
temporal smoothing is introduced. The model-SSH proxy is outside the production
workflow. Observations are from July 2025; the free-running model comparison
uses July 2009–June 2010.

## Numbers that are inputs rather than derived results

The manuscript also contains instrument identifiers (SBE 911plus, VMP250,
300-kHz LADCP, LDEO IX.15), upstream editing accuracies (0.002 C and 0.003
salinity), cruise dates (2–15 July; study sections 4–9 July), model description
(1/60 degree; 300 vertical levels), plotting isobaths/contour levels, and values
quoted from literature (for example the approximately 840-m FBC sill and its
share of total overflow). Their authority is the supplied products, cruise
report, model documentation or cited publications. They are documented here
and in configuration rather than represented as estimates made by this code.

The five-day study span is reproducible from the configured first and last
occupation dates. Date ranges, thresholds, Gamma, bootstrap count, pycnocline
width and velocity uncertainty have explicit configuration checks in the
numerical audit. Published numerical precision, including different rounding
of the same quantity in text and tables, is retained in the reference checks.
