# Data

## Observations

The [FAROX25 dataset](https://doi.org/10.5281/zenodo.25491148) contains four
archives, each organized into one instrument/product folder:

| ZIP file | Contents |
| --- | --- |
| `FAROX25_CTD_v1.0.zip` | Original `.hex` and converted `.cnv` profiles from `SK2512_cnv`, sensor configurations and `SK2512_psa` settings |
| `FAROX25_LADCP_v1.0.zip` | Original LADCP recordings, acquisition command file, log and instructions |
| `FAROX25_ABSGVEL_v1.0.zip` | Final absolute-geostrophic-velocity sections and matching hydrographic grids |
| `FAROX25_VMP_v1.0.zip` | Raw `.p` and decoded `.mat` recordings, instrument setup, calibration certificates, dissipation estimates and CTD associations |

For figure reproduction, download the **ABSGVEL and VMP** ZIPs to a directory
outside the repository, then run from the analysis repository root:

```bash
uv run python scripts/install_observations.py /path/to/downloads
```

This installs only the twelve checksum-verified processed files required by the
analysis. It does not unpack the large raw/decoded recordings. To inspect those
recordings, unzip the relevant archive normally into a directory of your choice.
The VMP archive contains `raw/`, `decoded/`, `config/`, `calibration/`,
`metadata/` and `processed/` under one `VMP/` folder.

The ABSGVEL products provide partial reproducibility: they were prepared by
Stefanie using her processing scripts and detiding. This package starts from
the final products; it does not repeat the upstream calculation. Only final
section grids are distributed, without intermediate station inversions or
CTDforLADCP datasets. Cruise-specific LADCP inversion scripts and separate
calibration files were not found in the supplied LADCP or Stefanie folders;
available acquisition support is included.

The [cruise report](https://doi.org/10.5281/zenodo.23413167) describes the
Faroe–Shetland Channel and Iceland–Faroe Ridge survey.

## Inputs included with this repository

| ZIP file | Contents | Size |
| --- | --- | ---: |
| `FAROX25_eNATL60_reproduction_v1.0.zip` | Model sections and daily volume-budget diagnostics | 4.2 MB |
| `FAROX25_DUACS_reproduction_v1.0.zip` | ADT subsets for the July 2025 survey and the 2009–2010 model year | 6.0 MB |
| `FAROX25_GEBCO_reproduction_v1.0.zip` | Survey-region and wider-context bathymetry | 31.0 MB |
| `FAROX25_coastline_reproduction_v1.0.zip` | Natural Earth coastline and land polygons | 6.1 MB |

Extract from the repository root:

```bash
unzip -o data/FAROX25_eNATL60_reproduction_v1.0.zip 'data/*' -d .
unzip -o data/FAROX25_DUACS_reproduction_v1.0.zip 'data/*' -d .
unzip -o data/FAROX25_GEBCO_reproduction_v1.0.zip 'data/*' -d .
unzip -o data/FAROX25_coastline_reproduction_v1.0.zip 'data/*' -d .
uv run farox-fsc preflight
```

Use the `data/*` selection to avoid replacing the repository README with archive
metadata. The included model data are sufficient for normal reproduction;
annual model processing is not required. The four multibeam section-bottom
profiles and station-bottom metadata are supplied directly in
`raw/ADCP_CTD_processed/BathymetryPositions/`.

No figure images are included in these ZIPs. Figures and tables are generated
under `outputs/`. Pixel comparisons are optional; scientific-input and numerical
checks remain required.

## References and licenses

For eNATL60, cite Brodeau, Le Sommer and Albert (2020),
[doi:10.5281/zenodo.4032732](https://doi.org/10.5281/zenodo.4032732);
see the [simulation repository](https://github.com/ocean-next/eNATL60) and
[model-data documentation](../docs/model_data.md).
Original FAROX25 observations are CC BY 4.0. External data retain their source
terms; see [license scope](../LICENSES.md). File checksums are recorded in
`reference/inputs.json` at repository root.
