# A3 — boundary forcing and model–altimetry independence

Completed: **12 November 2026**. Reference manuscript: `FAROX25_FSC_v4`.

**Describe the DUACS proxy as complementary to eNATL60, rather than fully
statistically independent.** The high-resolution simulation has no enabled
assimilation increments in the inspected configuration. Its ocean boundary
conditions nevertheless come from an assimilative reanalysis, GLORYS12.
This supplies an indirect route for altimetric information to enter eNATL60.

The comparison remains useful for variability amplitudes and dynamical
context. No analysis, figure, numerical value or uncertainty calculation is
changed by this evidence review. All manuscript instructions are recorded
in [revision_metadata.md](revision_metadata.md#a3-boundary-forcing-and-independence).
No manuscript files were edited.

## Evidence and its scope

| Question | Finding | Evidence |
|---|---|---|
| What supplies the ocean boundaries? | Daily GLORYS12 v1 ocean state | Pinned experiment setup; BLBT02 boundary-data settings use 24-hour ocean fields |
| Does the forcing include sea level? | The configuration reads SSH as well as temperature, salinity and currents at the open boundaries | `bn_ssh`, `bn_tem`, `bn_sal`, `bn_u3d`, `bn_v3d` in the BLBT02 namelist |
| Are tides separate? | Explicit boundary tidal forcing uses FES2014/FES2014b | Experiment description and tidal-file prefixes in the run configuration |
| Is direct assimilation enabled inside eNATL60? | Tracer, velocity and SSH increments, direct initialization and incremental analysis updating are all disabled in the reference namelist, with no configuration-group override | `ln_trainc`, `ln_dyninc`, `ln_sshinc`, `ln_asmdin`, `ln_asmiau` are false |
| Does GLORYS12 assimilate satellite sea level? | Yes: its published description assimilates reprocessed CMEMS along-track SLA, including the study's 2009–2010 period | Lellouche et al. (2021), with Pujol et al. (2016) as the altimetry source reference |
| Was the exact analysis ADT file prescribed to eNATL60? | No evidence of that; the documented pathway is GLORYS12 boundary fields, not assimilation of this L4 ADT file | The different product/processing levels and the local DUACS provenance |

The [experiment setup](https://github.com/ocean-next/eNATL60/blob/c2cdf3eade10280af43be0b73fcfbb3cb39013d8/02_experiment-setup.md)
is pinned at commit `c2cdf3eade10280af43be0b73fcfbb3cb39013d8`.
The [BLBT02 configuration](https://github.com/meom-configurations/eNATL60-BLBT02/tree/2f3744b2d552b6bfe549cb32e4d2e7abb2f232ed)
is the same pinned source used for A2. Specifically inspect
[boundary settings](https://github.com/meom-configurations/eNATL60-BLBT02/blob/2f3744b2d552b6bfe549cb32e4d2e7abb2f232ed/namelists_xml/namelist_cfg#L336-L384)
and the reference
[assimilation-increment switches](https://github.com/meom-configurations/eNATL60-BLBT02/blob/2f3744b2d552b6bfe549cb32e4d2e7abb2f232ed/namelists_xml/namelist_ref#L1247-L1254).
As in A2, this is archived source/configuration evidence; an executed-run
namelist/log and original boundary-file checksums are not available locally.

The assimilation history is supported by the primary
[GLORYS12 system paper](https://www.frontiersin.org/journals/earth-science/articles/10.3389/feart.2021.698876/full),
DOI **10.3389/feart.2021.698876**. Its original reanalysis period includes
2009–2010 and its seven-day assimilation cycle incorporates along-track
altimetry. The current
[Copernicus product description](https://data.marine.copernicus.eu/product/GLOBAL_MULTIYEAR_PHY_001_030/description)
corroborates this observational input, but is not proof of the precise vintage
of historical files supplied to BLBT02. Do not infer individual satellite
missions or reprocessing versions of those boundary files without their logs.

The setup summary's blanket description of daily sea-ice boundaries is less
specific than the namelist: northern ice entries are explicitly marked as
monthly GLORYS2V4. For the manuscript, specify **daily ocean** boundaries from
GLORYS12 and separate tidal forcing; avoid broadening that statement to every
boundary component. No sea-ice processing change is implied for this study.

Source URLs, hashes, disabled-switch checks and local DUACS attributes are
stored in
[`provenance/boundary_forcing_sources.json`](provenance/boundary_forcing_sources.json).

## Information pathway and interpretation

The relevant pathway is:

**Along-track satellite SLA → GLORYS12 assimilation → North Atlantic model
open-boundary state → eNATL60 interior dynamics → density-based volume.**

The DUACS pathway instead maps satellite altimetry into gridded ADT and
applies the FAROX25 SSH–interface relationship to infer dense-layer volume.
These are different calculations, but they have shared observational ancestry.
Calling both outputs entirely independent would therefore be stronger than
the available evidence supports.

The model's open boundaries belong to the **basin-scale eNATL60 domain**.
They are not the boundaries of the FSC analysis control volume or the
observed sections. This distinction matters: local model eddies and boundary
fluxes are dynamically generated, not prescribed point by point from DUACS
at the FSC transects.

The inference is that strict statistical independence should **not be
assumed**. Provenance alone does not measure the error covariance, identify
the fraction of the local signal inherited from the boundaries, or establish
the sign/size of correlated errors. We have not quantified those quantities.
It also does not imply local model and satellite events should be phase
locked. Small daily correlation does not establish independence, while
similar seasonal variability is not an independent validation by itself.

There is an additional methodological link already described in the analysis:
FAROX hydrography informs both the model-equivalent density threshold and
the observational SSH–interface calibration. The proxy relation is not fitted
to the model volume time series. Thus the comparison is not an algebraic
reproduction of the model, but neither is it a wholly unrelated pair of
calibrations.

## The actual DUACS file used here

The local historical input is
`data/raw/ADT/duacs_adt_2009-07-01_2010-06-30.nc`. Its actual time coordinate
covers July 2009–June 2010. It identifies itself as a delayed-time L4 SSALTO/
DUACS product, version **vNov2024**, software baseline
`8.0_MIOST_DT2024_baseline`.

This is distinct from the older reprocessed along-track observations
described as GLORYS12 assimilation inputs. Sharing source satellite records
does not mean the identical corrected observations, gridded product, MDT or
2024 processing version entered the model boundaries.

Some retained global coverage and platform attributes describe a later
source-product snapshot rather than this 2009–2010 subset. Use the actual
time coordinate for the analyzed period; the global platform list cannot
identify which individual satellites contribute in 2009. Exact mission/file
overlap remains unquantified. The input is preserved as supplied.

## Conservative manuscript handoff

1. In the model Methods, add a short statement that daily ocean lateral
   boundaries are supplied by GLORYS12 and tides by FES2014. Explain that
   eNATL60 has no direct interior assimilation in the inspected configuration,
   while GLORYS12 assimilates satellite altimetry. Cite the configuration and
   GLORYS12 system paper.
2. In the Methods paragraph applying the FAROX25 relation to historical ADT
   (v4 source around line 156), replace **“independent estimate”** with
   **“complementary estimate”**. Add the shared-information qualification
   there or in the preceding model description, without repeating a long
   caveat throughout the paper.
3. Keep Figures **10b and 11d** and all their reported metrics. Describe the
   result as similarity in variability magnitude and storage timescales.
   Avoid claiming statistically independent validation or budget closure.
4. Retain the descriptive statement that daily events are not reproduced in
   sequence. Do not argue that being free-running guarantees zero correlation.

Suggested compact wording for the external editing agent:

> Ocean lateral boundary conditions are supplied by daily GLORYS12 fields,
> with explicit tidal forcing from FES2014. eNATL60 does not directly
> assimilate observations, but its GLORYS12 boundary conditions inherit
> satellite-altimetry information. The DUACS-based proxy therefore provides
> a complementary estimate of storage variability rather than a fully
> statistically independent validation.

The phrase “independent between stations” in transport-error assumptions,
“processed independently” for shear probes, and “does not provide independent
closure” in the discussion concern different issues. **Do not perform a
global replacement of “independent”.**

The existing volume-anomaly correlation (0.52), volume-variability difference
(6%), tendency standard deviations (1.020 and 0.871 Sv), tendency correlation
(−0.087) and RMSE (1.398 Sv) do not change. These are comparison statistics,
not estimates of model–proxy error covariance.

No ad hoc uncertainty inflation or data correction is justified by this
provenance check. The present comparison does not combine the two curves as
independent observations in a weighted estimate. Any future formal combination
would need a defensible treatment of dependence, rather than assuming zero
covariance or choosing an arbitrary correction factor.

No heavy processing, new data download, figure regeneration or numerical
recalculation is required for A3. Remaining archival evidence to obtain when
available: executed-run settings and exact GLORYS12 boundary-file versions/
checksums. Quantifying boundary influence or error covariance would require
additional diagnostics/experiments and is not claimed by this source review.
