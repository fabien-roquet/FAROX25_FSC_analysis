# Scientific methods and numerical conventions

Figures 1–2 use consistent bathymetry colors and explicit CTD/station geometry.
The observed three-reach control volume follows station-bounded polylines with
straight lateral connectors. The model and model-year DUACS proxy use the
configured quadrilateral; it is a distinct domain with lateral exchange.
Figure 4 arrows show section-normal absolute geostrophic velocity averaged
over valid 0–100 m levels and projected onto the local normal. The reference
key uses the same geographic longitude scaling as the arrows.

Observed dense water uses sigma0 >= 27.8 kg m-3. The model uses its independent
hydrographic optimum, 27.675 kg m-3. The threshold scan is recalculated from
the retained exact-section daily density fields; it does not tune transports.
Native model vertical levels, partial-cell treatment, geographic rotation,
section sampling and daily variability are inherited unchanged.

The supplied observation `SAL`/`THETA` fields and native BLBT02 tracers are
interpreted as Absolute Salinity and Conservative Temperature. Model sigma0
is calculated with GSW from each day's mean SA/CT, then averaged across days.
The model metadata field named `potential_temperature` is a source-format
label; the documented operands are Absolute Salinity and Conservative
Temperature. Native model source provenance is retained in docs/provenance/.

Processed CTD/LADCP sections use the supplied approximately 2-km/10-m grid.
Transport uncertainty is 0.036 m s-1, coherent within station columns and
independent across stations. Interpolated columns do not create independent
casts. Section-difference uncertainties are added conservatively. The original
small differences between transport operators used for the bulk calculation
and the SSH budget are retained and exported at full precision.

Interpolation counts are explicit: 12x for the standalone directional
transports and bulk N², and 8x for SSH integration and the Figure 11 observed
transport markers. These settings are fixed explicitly in each recipe so
results are independent of execution order.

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
All 28 usable stations remain, providing 5,352 interior windows. The broader mean uses only complete windows below MLD. MLD's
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
