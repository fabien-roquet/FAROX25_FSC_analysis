# Data availability and distribution audit

Audit date: 28 October 2026. Reference analysis: manuscript v4.

**Production update, 12 November 2026:** the current compact inputs now adopt
all 30 MAT conversions and the full-window below-mixed-layer screen, retaining
29 recordings at 28 stations. Original v4 inputs are preserved separately in
`reference/v4/data/` and can be rebuilt with `--baseline-v4`. Figure 2 now marks
29 stations with converted data available; Figure 6/interface statistics are
unchanged. The dated sizes/counts below remain the original audit snapshot.
See [the current revision metadata](revision_metadata.md) for adopted counts,
new statistics and all manuscript-edit instructions. The external converted
MAT collection totals 4,070,342,376 bytes and remains optional and Git-ignored.

Update on 9 November: the external collection now includes the three missing
MAT conversions (30 files, 4.070 GB total). The separate additions assessment
retains 29 recordings at 28 stations, with unchanged interface statistics and
Figure 6. The inventory and counts below describe the frozen v4 snapshot;
they have not been silently replaced. The reusable assessment driver is
`scripts/assess_vmp_additions.py`, with results under
`outputs/diagnostics/vmp_additions_2026-11-09/`.

This audit checks local inputs, the release archive and remote catalogue
metadata. It does not download scientific data, replace inputs, rerun heavy
processing or change manuscript results. Size units below are decimal MB/GB.
The proposed smaller distribution and retrieval commands are not implemented
by this documentation update.

## Findings and recommended separation

The current manuscript reproduction inputs are available. The optional
converted VMP MAT recordings are absent from this compact folder but remain
available in the original analysis folder. Separate the public release into:

1. **Analysis software and small model intermediates.** Keep the existing
   native-grid budget and exact-section products; they avoid a heavy model
   rerun and total only 4.20 MB. Keep station metadata and input manifests with
   the software.
2. **A public processed cruise-data repository.** Deposit
   `ADCP_CTD_processed`, converted VMP MAT files, compact dissipation tables,
   VMP–CTD matchup metadata, processing settings and calibration provenance.
   Offer the small manuscript inputs separately from the optional full MAT
   recordings. Its persistent identifier has not yet been supplied.
3. **The original cruise-data archive.** Keep original instrument data,
   including VMP `.p` recordings, distinct from those processed products. Link
   this archive to the [FAROX25 cruise report](https://zenodo.org/records/23413167).
4. **External public products.** Retrieve pinned GEBCO, DUACS and map assets
   explicitly on request. Retain a way to obtain frozen minimal snapshots for
   exact v4 reproduction if upstream versions change.

The Zenodo record above currently lists only `cruise_report_FAROX25.pdf`
(10,264,197 bytes), DOI `10.5281/zenodo.23413167`. It is a cruise-report
reference, not currently a download location for either the processed inputs
or the original instrument archive. The proposed repositories should link to
the report without claiming their data are already deposited in that record.

## Local availability

| Input | Present in compact package | Other local availability | Size and role |
|---|---|---|---|
| Processed hydrography, ABSGVEL and bottom geometry | Yes, all 12 MAT files | Original analysis also retains them | 2.97 MB; required manuscript starting point |
| VMP matchup and converted-file inventory | Yes | Original log and provenance retained upstream | 8.89 kB; station identities, positions, times and file hashes |
| VMP dissipation bins and profile summary | Yes, two CSV files | Original processing outputs retained upstream | 4.08 MB; required compact VMP starting point |
| ODAS-converted VMP MAT recordings | No | All 27 inventoried files in `../../FAROX25-analysis/data/raw/VMP/profiles/` | 3.885 GB; optional spectrum/QC reprocessing |
| VMP conversion setup | No | `../../FAROX25-analysis/data/raw/VMP/instrument/setup.cfg` | Include with conversion/calibration provenance in the data deposition |
| GEBCO 2025 subsets | Yes, two NetCDF files | Original analysis retains the same subsets | 56.24 MB; maps and volume/interface geometry |
| DUACS ADT subsets | Yes, two NetCDF files | Original analysis retains the same subsets | 15.14 MB; cruise and historical windows |
| eNATL60 budget and exact sections | Yes, two NPZ files | Heavy source fields are an optional external input | 4.20 MB; manuscript model diagnostics without a heavy rerun |
| Natural Earth map assets | Yes, six shapefile components | Can be obtained separately through Cartopy | 13.82 MB; offline map rendering |

Paths in this document are relative to `docs/` where applicable.

### VMP files: omitted versus genuinely missing

The 27 files listed in
[`converted_profile_inventory.csv`](../data/raw/VMP/converted_profile_inventory.csv)
were checked against the original analysis directory: all exist, and all
recorded sizes and SHA-256 checksums matched. Their total size is
3,884,614,808 bytes. They were deliberately omitted from the compact release;
they have not been lost.

The matchup inventory has 36 records, including 30 acquired profile records.
Three acquired profiles lack supplied converted MAT files: **VMP001, VMP019
and VMP038**. These are pre-existing upstream gaps, not extraction failures.
They are not needed to reproduce the existing manuscript. Adding them later
would extend the dataset and require a scientific update rather than simply
repairing the v4 reproduction bundle.

A follow-up check of `2512_FAROX25/People/Jakob/p_and_mat_files` confirms that
all **30 original `.p` recordings are present**, including nonempty
`vmp001.p`, `vmp019.p` and `vmp038.p`. For those three, the missing inputs are
the **MAT conversions**, not the original measurements.

### Reconciling 30 recordings with 25 analyzed stations

| Stage | Recordings | Unique CTD stations in the matchup inventory |
|---|---:|---:|
| Original acquired `.p` files in the supplied collection | 30 | 29 |
| Available converted `.mat` files | 27 | 26 |
| Retained dissipation recordings with CTD support | 26 | 25 |

VMP003 has two recordings, `VMP003_01` and `VMP003_02`, at the same CTD station.
Both are retained; station-level summaries combine them so STA003 does not
receive twice the weight of other stations. Thus 30 recording entries do not
represent 30 distinct sampled CTD stations.

The reduction is: three missing MAT conversions take 30 recordings to 27;
VMP039's quality-control exclusion takes 27 to 26; counting the two VMP003
recordings as one station gives 25 stations. The matched product contains
5,224 retained dissipation estimates from these 26 recordings. All retained
estimates have CTD hydrographic support; matching removes no additional
recording. The manuscript v4 Methods and Results already describe the count
as **25 CTD stations**, which is the appropriate station-weighted sample size.

No source recordings were deleted. VMP039 and its rejected estimates remain
in the input and processing tables with their quality flags; exclusion is
from the mixing statistics, not from the archived source collection.

Keep both VMP003 recordings and partial-depth VMP008. VMP039 is available but
has only four kinematically supported dissipation bins, below the configured
minimum of 20, and contributes no retained manuscript mixing estimates.
Specifically, 141 of its 145 eight-second estimates fail the configured
fall-speed support criterion. The other seven profile-level review cases
remain eligible and contribute their accepted bins; a review label alone does
not remove a recording.

Terminology matters: `.mat` files are **ODAS-converted recordings**; the
original instrument recordings are `.p`. The manuscript workflow starts from
derived dissipation bins. Optional Python reprocessing starts from converted
MAT files and does not require redistributing proprietary ODAS software.
No Thorpe products are required.

The normal `farox-fsc preflight` checks the compact manuscript inputs. The
separate `scripts/process_vmp.py --preflight` checks readiness to reprocess
the converted recordings and currently reports their absence in this folder.
For local reprocessing, `FAROX_VMP_DATA_DIR` can point to the existing original
directory without copying 3.9 GB into the compact package.

For public distribution, provide two separately downloadable VMP levels:

- The 4.08-MB dissipation tables, matchup metadata and configuration for the
  standard manuscript reproduction.
- The 3.885-GB converted MAT collection and conversion/calibration provenance
  for independent shear-spectrum reprocessing.

Lossless compression or an analysis-ready channel subset could reduce the
second download. Many MAT channels are not read by the Python processor.
Retain the full converted recordings in the archive, and validate any smaller
derivative against them. Do not downsample shear, alter numerical precision or
change quality criteria to obtain a smaller bundle. The achievable compressed
size has not been measured in this audit.

## Why two ADT datasets are used

Both are daily DUACS all-satellite Level-4 products on a 0.125-degree grid.
They cover different years and use different processing streams.

| Property | Cruise product | Historical comparison product |
|---|---|---|
| Local filename | `cmems_obs-sl_glo_phy-ssh_nrt_allsat-l4-duacs-0.125deg_P1D_1764583802302.nc` | `duacs_adt_2009-07-01_2010-06-30.nc` |
| Product ID | `SEALEVEL_GLO_PHY_L4_NRT_008_046` | `SEALEVEL_GLO_PHY_L4_MY_008_047` |
| Dataset ID | `cmems_obs-sl_glo_phy-ssh_nrt_allsat-l4-duacs-0.125deg_P1D` | `cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D` |
| Dataset version | `202506` | `202411` |
| Processing | Near-real-time (NRT) | Multiyear, delayed-time reprocessing (MY) |
| Actual local time coordinates | 1 July 2024–1 December 2025, 519 days | 1 July 2009–30 June 2010, 365 days |
| Local grid | 41 latitudes × 66 longitudes | 20 latitudes × 44 longitudes |
| Stored variables | `adt`, `err_sla` | `adt`, `sla`, `err_sla` |
| Manuscript use | Figures 4, 7 and 8: survey context, SSH calibration and observed storage | Figures 10 and 11: model-year DUACS volume and tendency comparison |
| File size | 11.25 MB | 3.89 MB |

The code uses **ADT and its error field**, not SLA alone, to reconstruct
interface depth and volume. A variable named `sla` in some stage namespaces
is an opened dataset; that name does not mean the calculation uses the NetCDF
`sla` variable. The historical file's `sla` variable is unused and can be
excluded from a smaller input. Keep `err_sla`, which supports uncertainty
calculations even where uncertainty is not plotted.

The NRT/MY split is consistent with recent cruise observations versus a
historical model-year comparison. NRT and MY processing can differ; MY is
not an identical archive of former NRT values. Therefore replacing the 2025
NRT input with MY would be a separately validated analysis change, not merely
a file-size optimization. See the
[Copernicus explanation of NRT and MY products](https://help.marine.copernicus.eu/en/articles/4872705-differences-between-near-real-time-nrt-and-multiyear-my-products).

### What can be reduced without changing the retained scales

The existing cruise calculation explicitly selects **27 June–15 July 2025**,
inclusive: 19 days, spanning the configured section start dates plus seven
days on either side. Keep that full window for the current workflow rather
than only the five days displayed in Figure 4. At the existing spatial extent,
the two variables and coordinates occupy about **0.412 MB in memory**, before
NetCDF encoding, instead of the current 11.25-MB file. This is removal of unused
dates, with no change of grid, precision or time sampling.

For the historical product, retain all 365 daily fields and the existing
spatial footprint, requesting only `adt` and `err_sla`. Removing `sla` and
using lossless compression should reduce the file further; the resulting
NetCDF size is not yet measured. Use actual time coordinates: some global
coverage attributes in this existing file are inconsistent with its dates.

### Can the toolbox retrieve them on request?

**Yes.** Metadata-only checks with Copernicus Marine Toolbox 2.4.1 found these
dataset versions and coverage on the audit date:

- NRT `202506`: 1 July 2024–28 October 2026, covering the required cruise window.
- MY `202411`: 1 January 1993–15 May 2026, covering the model year and July 2025.

The [MY product service catalogue](https://data.marine.copernicus.eu/product/SEALEVEL_GLO_PHY_L4_MY_008_047/services)
also lists that current historical coverage and dataset identifier.

Thus a future workflow could use MY for both windows, if that scientific
revision is desired. It would still make two small requests for disjoint
periods, not download the continuous 2009–2025 archive. For unchanged v4
results, preserve the original NRT/MY choices.

The compact package declares an optional `download` dependency but **does not
yet implement a data-fetch command**. The older analysis has
`scripts/download_duacs_phase5.sh`; it only handles the historical period,
includes unused `sla` and does not pin the dataset version. Adapt its request
parameters into an explicit retrieval command for each window, specifying
dataset, version, variables, grid bounds and dates. The
[official subset CLI](https://toolbox-docs.marine.copernicus.eu/en/stable/command-line-interface.html)
supports these selections. Authentication should remain with the Toolbox,
outside the released code and data manifests.

Catalogue availability does not establish value-for-value equality with the
frozen local files. Validate fetched coordinates, masks, variables and values,
then all manuscript products, before adopting a replacement.

## Bathymetry retrieval and duplicate coverage

Both local bathymetry files are **GEBCO 2025 at 15 arc-seconds**, not different
bathymetric products. The larger overview fully contains the local grid.
The overlapping elevation values were checked and are identical. Coordinate
rounding differs by roughly 10^-14 degrees, so deriving the smaller grid still
needs a numerical/rendering validation before replacing the released input.

Keep one pinned regional GEBCO source and derive the local cache from it,
preserving native elevations and coordinates. This avoids distributing the
additional **7.88-MB local file**. Figure 1 smooths the broad field before
projection/clipping, so a tighter overview subset must retain the necessary
map and smoothing buffer.

**GEBCO retrieval should use a separate GEBCO/CEDA adapter**, exposed through
the analysis command if convenient. It is not the DUACS Copernicus Marine
request. The official [historical GEBCO catalogue](https://www.gebco.net/data-products/historical-data-sets)
provides the 2025 release and describes OPeNDAP subset access. Pin the 2025
release, DOI `10.5285/37c52e96-24ea-67ce-e063-7086abc05f29`, rather than silently
using the latest release or model bathymetry.

The [2025 NetCDF directory](https://data.ceda.ac.uk/bodc/gebco/global/gebco_2025/ice_surface_elevation/netcdf)
was verified, but the exact programmatic subset endpoint still needs to be
implemented and tested. Its full global files are about 4 GB zipped or 7 GB
uncompressed: do not download them merely to regenerate a regional subset.
If reliable server-side subsetting is unavailable, provide the small frozen
regional snapshot as a separate reproducibility asset.

## Distribution sizes and priorities

The release ZIP inspected before this documentation update was
**62,187,789 bytes (62.19 MB)**. Its input manifest covers 107.65 MB of unpacked
data and reference images. The ZIP contributions below refer to that baseline;
adding these documentation changes has negligible impact on the size estimates.

| Component | Unpacked MB | Contribution to current ZIP, MB | Proposed handling |
|---|---:|---:|---|
| GEBCO subsets | 56.24 | 30.96 | Retrieve one pinned overview; derive local subset |
| Natural Earth assets | 13.82 | 6.06 | Explicit Cartopy fetch/cache with recorded checksums |
| ADT | 15.14 | 6.03 | Retrieve two minimal windows; keep frozen fallback snapshots |
| Reference figure PNGs | 11.19 | 10.59 | Optional download; retain dimensions and decoded-pixel hashes in code |
| Processed ADCP/CTD | 2.97 | 2.96 | Small download from the public processed-data repository |
| VMP dissipation tables | 4.08 | 1.14 | Small download from the same repository |
| Model intermediates | 4.20 | 4.16 | Retain in the lightweight analysis bundle |

Excluding the external/repository inputs and optional reference PNGs from the
default archive, while retaining the model intermediates, would leave about
**4.4 MB compressed / 5.1 MB unpacked**, estimated from existing ZIP entries.
Pure code and metadata without model intermediates are below 1 MB unpacked.
These are proposed sizes, not rebuilt or validated release artifacts.

Moving files to downloads reduces the **software archive**, not automatically
the total data a fresh user must retrieve. Genuine savings come from removing
unused cruise dates, unused historical SLA, duplicated local bathymetry and
mandatory reference images. Making full VMP MAT recordings optional prevents
a manuscript-only user from needing a further 3.9-GB download.

## Implementation and acceptance checklist

- [x] Audit compact inputs, locate converted MAT recordings and verify the
  available MAT inventory against the original hashes.
- [x] Distinguish the cruise-report record, future processed-data deposition
  and original cruise instrument archive.
- [x] Identify both ADT products, their uses, live catalogue availability and
  the unused dates/variable.
- [ ] Supply the processed-data repository URL/DOI and the original instrument
  archive identifier when available; bind exact filenames, versions and hashes.
- [ ] Add explicit on-request retrieval for processed manuscript inputs,
  optional converted VMP recordings, DUACS, GEBCO and map assets. Keep normal
  figure generation offline; report missing inputs with the relevant command.
- [ ] Stage and validate a 19-day cruise ADT subset, historical ADT without
  `sla`, and a local bathymetry cache derived from the overview. Keep original
  snapshots available until validation passes.
- [ ] Separate the lightweight and offline release modes. Make reference
  images optional by verifying decoded RGBA hashes and dimensions; retain
  optional reference-image retrieval for visual difference inspection.
- [ ] Update preflight/input manifests for the separate asset groups. Current
  preflight requires all 39 frozen files, including PNG references; simply
  deleting files from the ZIP would break reproduction.
- [ ] Record both artifact SHA-256 and scientific-content identity for lossless
  NetCDF repacking. Preserve coordinate values, masks, units and relevant
  metadata; a new file encoding alone can change the artifact hash.
- [ ] From a clean installation, retrieve only the requested groups and confirm
  all 186 manuscript numerical checks and all 11 figure pixel comparisons.
  Test that optional MATs are needed only for VMP reprocessing and that no
  daily model archive or heavy processor is invoked by normal reproduction.

No change to eNATL60 resolution, density threshold, daily sampling or numerical
accuracy is needed for any recommended size reduction.
