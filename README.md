# FAROX25 Faroe–Shetland Channel analysis

Reproduce the eleven figures, observed volume-budget table, supporting model
comparison table and numerical results for *Dense-Water Flow and Variability
in the Faroe–Shetland Channel*. All recipes run outside Jupyter. The package
starts from published processed observations and compact model intermediates.

## Install

Install Git and [uv](https://docs.astral.sh/uv/), then:

```bash
git clone https://github.com/fabien-roquet/FAROX25_FSC_analysis.git
cd FAROX25_FSC_analysis
uv python install 3.12
uv sync --frozen
```

## Obtain inputs

The repository includes these compressed reproduction inputs in `data/`:

- `FAROX25_eNATL60_reproduction_v1.0.zip`: compact exact-section and control-volume derived model data.
- `FAROX25_DUACS_reproduction_v1.0.zip`: cruise-period and model-year ADT subsets.
- `FAROX25_GEBCO_reproduction_v1.0.zip`: survey and regional bathymetry subsets.
- `FAROX25_coastline_reproduction_v1.0.zip`: Natural Earth coastline and land shapefiles.

From the repository root, extract only their data/reference directories:

```bash
unzip -o data/FAROX25_eNATL60_reproduction_v1.0.zip 'data/*' -d .
unzip -o data/FAROX25_DUACS_reproduction_v1.0.zip 'data/*' -d .
unzip -o data/FAROX25_GEBCO_reproduction_v1.0.zip 'data/*' -d .
unzip -o data/FAROX25_coastline_reproduction_v1.0.zip 'data/*' -d .
```

Selective extraction preserves this README: each ZIP also has its own root-level
README and manifest. Extracted copies are ignored by Git; the ZIPs are tracked.
No separate model/external-data download or annual model processing is required.

Download these two archives from the
[FAROX25 data record](https://doi.org/10.5281/zenodo.25491148):

- `FAROX25_ABSGVEL_v1.0.zip`: final section velocities and matching hydrographic grids.
- `FAROX25_VMP_v1.0.zip`: raw/decoded microstructure data and processed dissipation.

Save them outside the repository, then install only the compact figure inputs:

```bash
uv run python scripts/install_observations.py /path/to/downloads
```

The installer checks file hashes before installing the required processed
observations. It does not extract the large raw/decoded VMP recordings. Original
CTD profiles (`.hex` and `.cnv`) and raw LADCP recordings are available in the
other two observation archives; neither is needed for normal figure reproduction.

The supplied multibeam section-bottom profiles are included directly in Git
under provider permission. Model, external and multibeam inputs are separate
from the FAROX-only observational deposit. See [data installation and provenance](data/README.md).
`reference/inputs.json` specifies exact relative paths, sizes and SHA-256;
run `preflight` after installation to check release consistency.

## Reproduce

```bash
uv run farox-fsc preflight
uv run farox-fsc all
```

`preflight` verifies all required inputs. `all` generates Figures 1–11 and
numerical exports, then compares the numbers to the frozen results. It never invokes
annual model processing or reprocesses original instrument recordings.

```bash
uv run farox-fsc fig03     # one figure
uv run farox-fsc numbers   # numerical tables and results
uv run farox-fsc verify    # compare existing outputs
uv run pytest
```

Final images are in `outputs/figures/`; tables/statistics are in
`outputs/tables/`. The observed budget is the submitted table; the model
comparison is a supporting data table. `outputs/checks/numbers.csv` reports
216 numerical comparisons, `outputs/verification.json` reports numerical and
optional image checks, and `outputs/run_provenance.json` records the execution environment
and code/configuration hashes. Exact pixels can depend on fonts/platform;
numerical and rendering comparisons are reported separately. Reference PNGs are
not distributed in the data archives. If matching images are supplied in
`reference/figures/`, they are checked; otherwise the report explicitly marks
image comparisons as unavailable. Numerical checks remain required. Intermediate
calculation files are under `outputs/.work/`. Use `--diagnostics` to retain
additional scientific diagnostics.

## Methods and optional processing

Scientific definitions, averaging, uncertainty and geometry are documented in
[methods](docs/methods.md); operational parameters are in `configs/`. Optional
instrument/model processors are in `scripts/`; original instrument recordings
and settings are available from the observational dataset. Raw CTD conversion,
LADCP inversion and ODAS conversion are upstream operations and are not
performed by the normal analysis command. See [model data](docs/model_data.md)
for the contents and limits of the compact model archive.

## eNATL60 reference

For the simulation description and assessment, cite:

Brodeau, L., Le Sommer, J., & Albert, A. (2020). *ocean-next/eNATL60: Material
describing the set-up and the assessment of NEMO-eNATL60 simulations* (v1)
[Software]. Zenodo. [https://doi.org/10.5281/zenodo.4032732](https://doi.org/10.5281/zenodo.4032732).

See the [eNATL60 description repository](https://github.com/ocean-next/eNATL60)
and [model-data documentation](docs/model_data.md). This DOI identifies the
upstream description/assessment archive; the compact derived inputs used here
are distributed in this repository's `data/` ZIP, not at that DOI.

## Licenses

Original code: [MIT](LICENSE). Original FAROX observations: [CC BY 4.0](data/LICENSE.md).
Third-party observations/model data retain their own terms; see [license scope](LICENSES.md).
