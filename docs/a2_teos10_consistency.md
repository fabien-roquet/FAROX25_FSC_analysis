# A2 — thermodynamic consistency of FAROX25 and eNATL60

Audit completed: **12 November 2026**. Baseline manuscript: `FAROX25_FSC_v4`;
current production revision: `2026-11-12-vmp-interior`.

**Retain the existing density calculation and thresholds.** The supplied
observation documentation identifies Absolute Salinity (SA) and Conservative
Temperature (CT). The pinned BLBT02 configuration specifies the same tracer
definitions, and its output code writes the native arrays directly. The
current model calculation `gsw.sigma0(SA, CT)` is appropriate. Selected native
archive days reproduce the cached interfaces exactly. Recomputing observational
density from the supplied gridded SA/CT leaves the selected model threshold
at **27.675 kg m−3**.

This audit adds diagnostic tables and provenance, with no changes to scientific
inputs, caches, production figures, statistics or manuscript files. Suggested
manuscript edits are in [revision_metadata.md](revision_metadata.md#a2-thermodynamic-definitions-and-density-threshold).
The original processed-observation starting point is retained; no raw CTD/LADCP
processing, heavy model processing or downloads are involved in the audit command.

## Evidence for tracer definitions

### Supplied observational products

The supplied processed-data readme explicitly defines:

| MATLAB variable | Documented meaning | Analysis use |
|---|---|---|
| `SAL` | Absolute Salinity | SA, g kg−1 |
| `THETA` | Conservative Temperature | CT, °C |
| `SIGMA` | Potential density | Supplied density anomaly used for the observed 27.8 interface |

The package consumes these products directly. The ambiguous variable name
`THETA` does not mean that a potential-to-Conservative-Temperature conversion
is needed. A copy of the supplied updated readme is retained as
[`provenance/processed_hydrography_readme.txt`](provenance/processed_hydrography_readme.txt).
Both the older handover readme and the updated version agree on SA and CT.
The updated readme also records the September 2025 bathymetry revision.

`SIGMA` is numerically consistent with density anomaly referenced to 0 dbar.
However, the upstream MATLAB source that generated/gridded `SIGMA` is not
present in the supplied processing materials inspected here. Consequently,
the exact upstream density routine and gridding order cannot be independently
certified. The numerical tests below assess the practical effect of this
remaining provenance limitation without replacing supplied data.

### BLBT02 and its output variables

The configuration supplied by the user was inspected at commit
[`2f3744b2d552b6bfe549cb32e4d2e7abb2f232ed`](https://github.com/meom-configurations/eNATL60-BLBT02/tree/2f3744b2d552b6bfe549cb32e4d2e7abb2f232ed).

- The [reference namelist](https://github.com/meom-configurations/eNATL60-BLBT02/blob/2f3744b2d552b6bfe549cb32e4d2e7abb2f232ed/namelists_xml/namelist_ref#L715-L721)
  sets `nn_eos=-1` and `ln_useCT=.true.`.
- The [configuration namelist](https://github.com/meom-configurations/eNATL60-BLBT02/blob/2f3744b2d552b6bfe549cb32e4d2e7abb2f232ed/namelists_xml/namelist_cfg)
  leaves `nameos` empty, inheriting those reference settings.
- The [EOS implementation](https://github.com/meom-configurations/eNATL60-BLBT02/blob/2f3744b2d552b6bfe549cb32e4d2e7abb2f232ed/CONFIG/eNATL60_LIM3/BLD/ppsrc/nemo/eosbn2.f90#L275-L276)
  identifies TEOS-10 inputs as CT and SA and checks that TEOS-10 is used with
  Conservative Temperature.
- The [output writer](https://github.com/meom-configurations/eNATL60-BLBT02/blob/2f3744b2d552b6bfe549cb32e4d2e7abb2f232ed/CONFIG/eNATL60_LIM3/BLD/ppsrc/nemo/diawri.f90#L256)
  passes the native temperature/salinity arrays directly to XIOS `toce/soce`.
  Its legacy writer also passes those arrays directly to `votemper/vosaline`
  (lines 692–693). No conversion to potential temperature or Practical
  Salinity occurs in those output calls.

The [generic XIOS field definitions](https://github.com/meom-configurations/eNATL60-BLBT02/blob/2f3744b2d552b6bfe549cb32e4d2e7abb2f232ed/namelists_xml/field_def_nemo-opa.xml#L25-L27)
still use potential-temperature/Practical-Salinity standard names. Those
generic labels are inherited metadata; the run's tracer definitions and
writer operands establish the physical interpretation.

The local cropped files are named `eNATL60FAROE-BLBT02_…1d_T.nc` and
`…1d_S.nc`, with variables `votemper` and `vosaline`. Their headers contain
only generic temperature/salinity names, units `degC` and `1e-3`, and no useful
processing history. A local extraction/download command was not found.
Their interpretation as SA/CT therefore follows the identified BLBT02 source
and archive provenance, rather than the standalone CF labels. Native-to-cache
checks establish consistency of the present files with the analysis, but
cannot independently reconstruct an absent upstream extraction history.
The supplied repository is source/configuration evidence; an executed run's
namelist or `ocean.output` log is not present locally.

Both model processors currently evaluate potential-density anomaly at 0 dbar
using [GSW sigma0](https://www.teos-10.org/pubs/gsw/html/gsw_sigma0.html), whose
required inputs are SA and CT. The VMP CTD association also passes SA/CT to
GSW for N². The model's internal polynomial EOS and offline GSW are TEOS-10
implementations; this does not mean their approximation formulas or temporal
operators are identical.

Source URLs, file hashes, inspected line numbers and normalized definitions
are recorded in
[`provenance/thermodynamic_sources.json`](provenance/thermodynamic_sources.json).
The schema-v4 cache's old phrase `potential_temperature` is a description
error. Its literal is retained only because it participates in cache identity;
the sidecar supplies the correct definition without renaming/recomputing caches.

## Numerical checks

All cell counts below describe diagnostic grid support, not independent
observational realizations. No confidence interval or significance estimate
is inferred from these grid counts.

### 1. Observational density recomputation

Compute `gsw.sigma0(SAL, THETA)` on each supplied grid and compare with `SIGMA`
on finite common support. Recomputed minus supplied density, in kg m−3:

| Section | Mean | RMS | 95th percentile absolute difference | Largest absolute difference |
|---|---:|---:|---:|---:|
| FSC North | +0.000525 | 0.002336 | 0.003396 | 0.041540 |
| Nolsø–Flugga | +0.001111 | 0.005978 | 0.004171 | 0.088624 |
| FSC Central | +0.000906 | 0.002457 | 0.006044 | 0.017754 |
| FSC South | +0.000685 | 0.001802 | 0.003332 | 0.018488 |

The section means are small relative to the approximately 0.09–0.15 kg m−3
model–observation density mismatch. The larger localized residuals must not be
hidden by quoting means alone. Nonlinear density and independently gridded
T/S/density can produce residuals, but the absent gridding routine prevents
assigning every residual to that mechanism with certainty.

On the same station-bounded comparison grids as the production analysis,
replacing supplied density with this recomputation changes the observed
27.8 interface as follows (recomputed minus supplied, metres):

| Section | Mean displacement | RMS displacement | Largest absolute displacement |
|---|---:|---:|---:|
| FSC North | −1.06 | 2.31 | 12.41 |
| Nolsø–Flugga | −1.93 | 4.34 | 24.60 |
| FSC Central | −1.11 | 1.91 | 7.41 |
| FSC South | −1.31 | 1.74 | 5.01 |

Two additional Nolsø–Flugga comparison-grid columns resolve an interface in
the recomputed variant (169 → 171); the table compares jointly resolved
columns. Those are interpolated columns, not two extra CTD casts. This is a
sensitivity calculation, not a replacement observation product.

### 2. Effect on density biases and threshold calibration

Repeat the original annual pooled interface-RMSE scan, preserving section
geometry, masks, model fields, observed 27.8 definition and candidate spacing
of 0.005 kg m−3:

| Variant | Selected optimum, kg m−3 | Pooled interface RMSE, m | Mean interface bias, m |
|---|---:|---:|---:|
| Production supplied observational density | **27.675** | **61.9321** | +0.0314 |
| Sensitivity: density recomputed from observed gridded SA/CT | **27.675** | **61.9496** | +0.8095 |

Model-minus-observation annual density biases on the production comparison
support also remain essentially unchanged:

| Section | Supplied observed density | Recomputed observed density |
|---|---:|---:|
| FSC North | −0.090456 | −0.090883 |
| Nolsø–Flugga | −0.097956 | −0.098387 |
| FSC Central | −0.148971 | −0.149579 |
| FSC South | −0.107278 | −0.107778 |

These comparisons support retaining both operational thresholds: observed
**27.8** and model **27.675 kg m−3**. The model threshold is an empirical
hydrographic correspondence, not an SP-to-SA conversion or a universal
correction to model density. Because model and observations sample different
years/states, avoid attributing the full mismatch solely to the model EOS or
describing it as an exactly known, spatially uniform density bias.

### 3. Temporal averaging is a separate choice

The existing annual density field is

`mean_over_days[gsw.sigma0(SA_daily_mean, CT_daily_mean)]`.

It is not density evaluated from annual-mean SA and CT. The latter minus the
former reflects nonlinear thermodynamics, not a tracer-unit inconsistency.
Expressed as the production mean-of-daily-density minus density-of-mean-T/S,
the section-mean differences are −0.00572, −0.00842, −0.00985 and
−0.01147 kg m−3 from North to South. Both variants are already stored in the
compact cache, and direct recomputation of the latter agrees within float32
rounding (maximum error below 2 × 10−6 kg m−3).

For illustration only, calibrating against **density of annual-mean T/S**
would select **27.705 kg m−3**, with RMSE 59.4492 m. That is a different annual
diagnostic operator; its smaller fit error is not evidence that the current
TEOS-10 calculation is wrong. Do not adopt it as an accuracy improvement or
mix its threshold with the existing daily-density transport/volume analysis.
Production retains the mean-of-daily-density method and 27.675 threshold.
Subdaily density-of-mean versus mean-density effects cannot be resolved from
the available daily T/S archive and are not quantified by this test.

### 4. Three-date native archive checks

Read T/S only for **1 July 2009, 1 January 2010 and 30 June 2010**. Reproduce
the original section crop, native T-cell mask, horizontal interpolation, full
native vertical levels and 27.675 interface calculation. **All 12
date/section comparisons match the stored daily interfaces exactly**, including
finite/missing support. No annual cache, velocity processing or transport
integration is rerun. A deterministic table also records **201 wet native-depth
section points** with SA, CT and sigma0 for inspection.

As a diagnostic of what an incorrect second conversion would do:

- Treating native SA as though it were SP and applying `SA_from_SP` again
  raises section-mean density by **0.1311–0.1323 kg m−3** in the spot checks.
  This is comparable with the observed density offset and could spuriously
  remove much of it. It is not a justified correction.
- Treating native CT as potential temperature and applying `CT_from_pt`
  again raises section-mean density by **0.00087–0.00187 kg m−3**.

Neither conversion is applied in production. The definitions and intended
use of these conversions are given by the primary
[SA-from-SP](https://www.teos-10.org/pubs/gsw/html/gsw_SA_from_SP.html) and
[CT-from-potential-temperature](https://www.teos-10.org/pubs/gsw/html/gsw_CT_from_pt.html)
documentation. The deliberately incorrect alternatives are magnitude checks,
not competing estimates selected for a better fit to the observations.

## Reproduce the audit

From the analysis-package directory, compact inputs alone are sufficient for
the observational, cached-density, bias and threshold checks:

```bash
uv run python scripts/audit_thermodynamics.py
```

Add the optional existing archive for the three-date native check:

```bash
uv run python scripts/audit_thermodynamics.py \
  --model-data-dir /media/disk3/share_disk3/eNATL60FAROE
```

Optional `--date YYYY-MM-DD` arguments select other individual days;
`--output-dir` changes the diagnostic destination. Default output:
`outputs/diagnostics/a2_thermodynamics_2026-11-12/`.

Files:

- `observed_density_consistency.csv`, `observed_interface_sensitivity.csv`;
- `model_observation_density_bias.csv`, `model_density_averaging.csv`;
- `cached_mean_ts_density_precision.csv`;
- `threshold_sensitivity_scan.csv`, `threshold_sensitivity_summary.csv`;
- optional `native_model_consistency.csv`, `native_model_spot_values.csv`,
  `native_model_headers.json`;
- `provenance.json`, recording source/cache hashes, definitions, native crop
  hashes and the exact dates inspected. Full native model files are not
  checksummed by this lightweight audit; their sizes/mtime and selected-crop
  array hashes are recorded explicitly.

Remaining archival provenance to obtain when available: the extraction command
or original output history for the cropped model files, and the MATLAB routine
that computed/gridded the supplied observational `SIGMA`. These limits are
recorded explicitly; there is no demonstrated thermodynamic inconsistency
warranting data replacement or a heavy rerun at this stage.
