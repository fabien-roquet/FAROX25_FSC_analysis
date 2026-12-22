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

Observational data DOI: **10.5281/zenodo.25491148**. Download and extract into
this repository root:

- `FAROX25_CTD_LADCP_v1.0.zip`: processed section products (the code uses the four FSC sections).
- `FAROX25_VMP_processed_v1.0.zip`: dissipation bins and station associations.
- `FAROX25_eNATL60_reproduction_v1.0.zip`: exact-section and control-volume derived model data.
- `FAROX25_external_reproduction_v1.0.zip`: frozen GEBCO/DUACS/Natural Earth inputs and figure validation assets.

The last two archives are separate from the FAROX-only observational deposit;
see [data sources and installation](data/README.md). Their public archive URLs
must be provided when released. They contain processed/frozen data, not the
full native annual model simulation. The supplied multibeam section-bottom
profiles are included in Git under provider permission and do not belong in
the FAROX-only observation deposit. Do not mix files from unmatched releases:
`reference/inputs.json` specifies exact relative paths, sizes and SHA-256.

## Reproduce

```bash
uv run farox-fsc preflight
uv run farox-fsc all
```

`preflight` verifies all required inputs. `all` generates Figures 1–11 and
numerical exports, then compares them to the frozen results. It never invokes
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
image checks, and `outputs/run_provenance.json` records the execution environment
and code/configuration hashes. Exact pixels can depend on fonts/platform;
numerical and rendering comparisons are reported separately. Intermediate
calculation files are under `outputs/.work/`. Use `--diagnostics` to retain
additional scientific diagnostics.

## Methods and optional processing

Scientific definitions, averaging, uncertainty and geometry are documented in
[methods](docs/methods.md); operational parameters are in `configs/`. Optional
instrument/model processors are in `scripts/`, with original acquisition and
converted-profile data available as separate downloads. Raw CTD conversion,
LADCP inversion and ODAS conversion are upstream operations and are not
performed by the normal analysis command. See [model data](docs/model_data.md)
for the contents and limits of the compact model archive.

## Licenses

Original code: [MIT](LICENSE). Original FAROX observations: [CC BY 4.0](data/LICENSE.md).
Third-party observations/model data retain their own terms; see [license scope](LICENSES.md).
Software and data attribution are collective and do not specify manuscript author order.
