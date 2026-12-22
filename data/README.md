# Data installation and provenance

Download the released section-products and processed-VMP ZIPs separately and
extract only their `data/*` entries into the repository root, as shown in
[the installation instructions](../README.md#obtain-inputs). The observation record
is https://doi.org/10.5281/zenodo.25491148 . The cruise report is separate:
https://doi.org/10.5281/zenodo.23413167 . All original observation licenses are
CC BY 4.0; see LICENSE.md. The valid raw recordings/configurations and converted
VMP profiles are additional optional downloads, not normal build dependencies.

The processed section files omit embedded multibeam bottom vectors. The code
loads the separately supplied Git-tracked `BathymetryPositions/` profiles.
Every retained section array matches the supplied observation product. Only
the four FSC section pairs are required; the deposit also contains IFR/grid data.

The processed-VMP archive contains the compact dissipation-bin and profile tables,
recording inventory and CTD matchup metadata. Thirty converted recordings belong
to 29 stations; usable estimates come from 28 stations. Repeated, partial and
excluded recordings remain documented. The code recalculates complete-window
mixed-layer screening and all station/section means from these bins. Original
shear processing is optional, using the converted profiles and configs/vmp.toml.

## Bundled model and external inputs

The repository includes four independent ZIPs. No external-data download is
needed for normal reproduction once these archives are extracted.

| Archive | Contents | ZIP size | Extracted data location |
| --- | --- | --- | --- |
| `FAROX25_eNATL60_reproduction_v1.0.zip` | Two derived model archives: exact sections and control-volume diagnostics | 4.2 MB | `data/intermediate/enatl60/` |
| `FAROX25_DUACS_reproduction_v1.0.zip` | Two ADT NetCDF subsets: cruise-period NRT and July 2009–June 2010 delayed-time data | 6.0 MB | `data/raw/ADT/` |
| `FAROX25_GEBCO_reproduction_v1.0.zip` | Two GEBCO 2025 NetCDF bathymetry subsets: survey region and regional context | 31.0 MB | `data/raw/Bathymetry/` |
| `FAROX25_coastline_reproduction_v1.0.zip` | Natural Earth 1:10 million coastline and land `.shp`, `.shx`, `.dbf` components | 6.1 MB | `data/cartopy/shapefiles/natural_earth/physical/` |

From the repository root:

```bash
unzip -o data/FAROX25_eNATL60_reproduction_v1.0.zip 'data/*' -d .
unzip -o data/FAROX25_DUACS_reproduction_v1.0.zip 'data/*' -d .
unzip -o data/FAROX25_GEBCO_reproduction_v1.0.zip 'data/*' -d .
unzip -o data/FAROX25_coastline_reproduction_v1.0.zip 'data/*' -d .
```

Each ZIP has its own root-level README and checksum manifest. Extract only
`data/*` so these metadata files do not overwrite the repository README.
The ZIPs are tracked; extracted copies remain ignored by Git. The three
external-input archives contain no figures, observations or model data.
Scientific input files are preserved byte-for-byte, without regridding,
resampling or precision changes.

The DUACS subsets serve different periods: the near-real-time product covers
the 2025 survey, while the delayed-time product covers the 2009–2010 model year.
They are not interchangeable. The two GEBCO subsets cover different map extents;
their filenames give the bounding coordinates. The coastline archive includes
land polygons as well as coastline lines for offline Cartopy rendering.

These third-party inputs are not part of the FAROX observation DOI. Preserve
[Copernicus Marine](https://marine.copernicus.eu/) and
[GEBCO](https://www.gebco.net/) product identifiers, attribution and terms in
the source NetCDF metadata. Natural Earth data are
[public domain](https://www.naturalearthdata.com/about/terms-of-use/).
Additional provenance is in `docs/provenance/`. Frozen inputs allow offline
reproduction after dependencies and observations have been installed.

Reference figure images are not distributed in these archives. They are
optional local validation assets under `reference/figures/`: absent images
are explicitly reported as unavailable by image verification and do not block
scientific-input validation or numerical verification. Existing local reference
images are left untouched. Generated figures go to `outputs/figures/`.

For eNATL60, cite Brodeau, Le Sommer and Albert (2020),
[*Material describing the set-up and the assessment of NEMO-eNATL60 simulations*](https://doi.org/10.5281/zenodo.4032732)
(v1), and retain the [upstream repository link](https://github.com/ocean-next/eNATL60).
This reference describes the simulation; it is not the download location for
our derived inputs. See [model-data provenance](../docs/model_data.md).

The full native model archive is optional and is never read by figure generation.
Rebuilding model intermediates requires source daily fields plus native mesh/mask
and an explicit heavy-processing command; see scripts/process_enatl60.py.
File-format schema numbers in model caches describe their storage structure.

`reference/inputs.json` is the authoritative input manifest. Required arrays are
preserved at original precision; no lossy compression or sample thinning is used.
Unneeded optional files from larger downloads do not invalidate preflight.
