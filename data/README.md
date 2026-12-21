# Input bundle and provenance

Original FAROX25 processed observations are distributed under
[CC BY 4.0](LICENSE.md). Third-party products retain their own terms;
[license scope and pending provider terms](../LICENSES.md) are listed separately.

`reference/inputs.json` records every compact input's relative path, size and
SHA-256. It also covers the v4/revised reference images and preserved historical
VMP inputs. `reference/manuscript.json`
identifies the reference version by content hash, without copying the manuscript
front matter. The package uses no authorship-order metadata.

The four multibeam-derived section profiles in
`data/raw/ADCP_CTD_processed/BathymetryPositions/` accompany the GitHub package
under provider permission and must not enter the FAROX-only data deposit.

The files under `data/raw/` are the supplied processed cruise products and
GEBCO/DUACS subsets. Original CTD/LADCP inversion and tidal correction are
upstream of this package. The `.mat` files used here are the final supplied
hydrography, ABSGVEL and bottom-position products.

The original VMP–CTD log inventory is retained, excluding an operational
personnel column that is unused by the analysis. All station identifiers,
positions, times, deployment notes and quality-related records are preserved.
`converted_profile_inventory.csv` records the **30** available converted MAT files
and their original hashes. Figure 2 uses this inventory, so availability is
independent of whether the optional large files are installed.

Those MAT files are deliberately excluded from the compact bundle. The complete
collection, including VMP001, VMP019 and VMP038 supplied on 9 November 2026,
is in the external source folder and totals **4,070,342,376 bytes**. It contains
30 recordings at 29 stations; both VMP003 recordings belong to STA003. VMP039
is archived but fails dissipation QC, leaving **29 usable recordings at 28
stations**: 14 North, 10 Nolsø–Flugga and four Central. Original `.p` recordings
are a distinct upstream data level. No source recording has been deleted.

On **12 November 2026**, the assessed additions and complete-window mixed-layer
screen were adopted for the default build. The compact bins retain every
Stage 3 estimate and its original QC, plus the native full-window minimum and
maximum depth. The normal workflow independently recomputes CTD MLDs and
retains only complete windows below MLD before mixing averages. It retains
5,352 of 5,422 QC- and CTD-supported estimates, at all 28 usable stations.
The interface-band result and Figure 6 are unchanged. Details, changed numbers
and manuscript instructions are in [revision metadata](../docs/revision_metadata.md).

`reference/v4/data/` preserves the previous four VMP files byte for byte;
`reference/v4/inputs.json` preserves their original manifest. Run
`uv run farox-fsc all --baseline-v4` to reproduce that earlier 25-station
version separately. Historical impact-assessment scripts can still be run
against it using `FAROX_BASELINE_V4=1` and
`FAROX_OUTPUT_DIR=outputs/baseline_v4` after building the baseline prerequisites.

`data/intermediate/VMP/` contains the two updated shear-bin processing outputs
and `processing_provenance.json`. Their origin is ODAS-converted MAT profiles,
with processing settings in `configs/vmp.toml`. No Thorpe calculation or
CTD-only estimate of epsilon is used. The two VMP003 records and partial-depth
VMP008 are retained. VMP039 is in the availability inventory but fails the
dissipation criteria and contributes no retained mixing estimates.

## Optional rebuilding of VMP dissipation

Obtain the converted files named and checksummed in the inventory and place
them in `data/raw/VMP/profiles/`, or set `FAROX_VMP_DATA_DIR` to their directory.
Then run:

```bash
uv run python scripts/process_vmp.py --preflight
uv run python scripts/process_vmp_epsilon.py --no-detailed-diagnostics
```

The rebuilt shear-bin tables are written to `outputs/.work/tables/`. Review them
against the released inputs before adopting a new snapshot in
`data/intermediate/VMP/` and updating its checksums. The normal reproduction
always uses the released snapshot. MATLAB/ODAS conversion is upstream of this
workflow; no proprietary ODAS library is redistributed.

## Optional rebuilding of model intermediates

Provide the original daily eNATL60FAROE-BLBT02 fields and mesh/mask files listed
in `configs/enatl.toml`. Set `FAROX_ENATL_DATA_DIR` to the archive directory.
The exact-section processor reports the expected files without reading the
model arrays:

```bash
uv run python scripts/process_enatl60.py --preflight
uv run python scripts/process_enatl60.py exact-sections
uv run python scripts/process_enatl60.py budget
```

Existing intermediates are reused. `--force` explicitly authorizes replacement.
Changing dates, threshold, geometry or the equation of state changes cache
identity. The production build never starts either heavy processor. The
published budget and exact-section caches are sufficient for all eleven figures.

## Data attribution and availability

- GEBCO: GEBCO 2025 Grid, DOI `10.5285/37c52e96-24ea-67ce-e063-7086abc05f29`;
  retain GEBCO attribution and disclaimer in public releases.
- Copernicus Marine: cruise DUACS NRT merged all-satellite ADT and daily
  reprocessed ADT for 2009-07-01 through 2010-06-30; product identifiers and
  spatial/time coordinates are preserved in the original NetCDF attributes.
  The manuscript cites product DOIs `10.48670/moi-00149` and `10.48670/moi-00148`.
- Natural Earth: the supplied 1:10-million land/coastline files are public-domain
  map context. They are stored locally to prevent runtime downloads.
- eNATL60: BLBT02 FAROE subset, TEOS-10 calculations, 365 daily fields and
  native-grid flux/volume intermediates, with cache metadata retained.
- Processed cruise observations and VMP products: `ADCP_CTD_processed`, the
  converted MAT recordings, compact dissipation tables, matchup metadata and
  processing/calibration provenance are intended for a separate public
  processed-data repository. Its URL/DOI remains to be supplied.
- Original FAROX instrument data, including VMP `.p` recordings, will be
  distributed separately with reference to the
  [FAROX25 cruise report](https://zenodo.org/records/23413167), DOI
  `10.5281/zenodo.23413167`. That record currently contains the report PDF;
  it does not currently host the processed inputs or original recordings.

No download is required or initiated by `farox-fsc all`. If only the code is
obtained from Git, restore the separately supplied data bundle before preflight.
On-request retrieval of public products is proposed, not yet implemented.
See the [data availability and distribution audit](../docs/data_availability_and_distribution.md)
for verified availability, the reason for two ADT products, and ways to reduce
the archive without reducing scientific resolution or precision.
