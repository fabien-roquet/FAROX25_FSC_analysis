# FAROX25 FSC analysis

Reproducible figures and numerical results for **Dense-Water Flow and Variability
in the Faroe–Shetland Channel**, manuscript `FAROX25_FSC_v4`, with separately
documented analysis revisions. The current revision, `2026-12-14-figure-polish`,
adds three supplied VMP conversions and restricts mixing estimates to complete
windows below the CTD mixed layer. It also makes the observed control volumes
explicit on Figure 2 and harmonizes bathymetry/labels on Figures 1 and 2,
preserving all numerical results. Figures 3/4/7/11 additionally include the
A7–A10 cast markers, calibrated arrow key and clearer labels/legends.
Manuscript edits for another agent are in
[the revision metadata](docs/revision_metadata.md); the manuscript is not edited.

The December revision also removes the downstream IFSJ crossing in Figure 1,
ending its arrow beside SFC on the western side; numerical results are unchanged.

The folder is self-contained when accompanied by its data bundle. It does not
import the earlier analysis repository or require Jupyter. Project attribution
is collective; this software does not specify manuscript author order.

## Install from GitHub

Original code is licensed under [MIT](LICENSE); original observations are
licensed under [CC BY 4.0](data/LICENSE.md). Third-party inputs retain their
own terms; see [license scope and pending provider terms](LICENSES.md).

Install [Git](https://git-scm.com/downloads) and
[uv](https://docs.astral.sh/uv/getting-started/installation/), then run:

```bash
git clone https://github.com/fabien-roquet/FAROX25_FSC_analysis.git
cd FAROX25_FSC_analysis
uv python install 3.12
uv sync --frozen
```

This creates a local `.venv` and installs the project with the versions in
`uv.lock`. Run commands from the repository folder; no manual environment
activation is needed.

Git contains the code, configuration and input manifests. Obtain the matching
data bundle separately and restore `data/raw/`, `data/intermediate/`,
`data/cartopy/` and `reference/figures/` as described in
[the setup guide](docs/github_repository_setup.md#restore-the-inputs).
The future public processed-data repository link is still pending, and
automatic data retrieval is not yet implemented. The optional full VMP MAT
recordings and daily model archive are not required for normal reproduction.

## Reproduce the manuscript

After installation and restoring the inputs:

```bash
uv run farox-fsc preflight
uv run farox-fsc all
```

`all` starts with input SHA-256 checks, regenerates Figures 1–11 and the two
manuscript tables, exports the manuscript numbers, and compares the products
against the frozen v4 references plus explicit revised expectations. The
original v4 expectations remain visible in the audit. Each figure runs in an isolated process;
the numerical-table recipe has an explicit ordered list of prerequisites.
The expected runtime is minutes, without reading the daily model archive.

Outputs:

- `outputs/figures/`: only the 11 manuscript-numbered PNG files, ready to copy.
- `outputs/tables/`: only five files: each manuscript table in CSV and LaTeX
  form, plus `manuscript_statistics.csv` with all checked numerical values.
- `outputs/checks/numbers.csv`: numerical audit with v4 and current expectations.
- `outputs/checks/manuscript_revisions.csv`: changed values for manuscript edits elsewhere.
- `outputs/verification.json`: figure and numerical comparison results.
- `outputs/run_provenance.json`: configuration, code and environment hashes.

The tables are `table01_observed_volume_budget` and
`table02_model_observation_comparison`. Working tables required by later stages
and by numerical verification are kept privately in `outputs/.work/tables/`.
Other calculation-table exports and unused diagnostic image rendering are
suppressed by default. There is no second copy of the manuscript figures.

For individual products:

```bash
uv run farox-fsc fig06
uv run farox-fsc numbers
uv run farox-fsc verify
uv run pytest
```

To reproduce the original v4 figures and numbers instead:

```bash
uv run farox-fsc all --baseline-v4
```

This uses preserved inputs in `reference/v4/data/`, omits the later mixed-layer
screen and writes separately to `outputs/baseline_v4/`. The normal build uses
30 converted recordings at 29 stations, with 29 usable recordings at 28 stations.
Its Figure 2 shows availability at 29 stations, including the QC-excluded VMP039,
and the three observed control volumes with dashed lateral boundaries.
Figure 6 and the interface-band mixing result remain identical to v4.

The observed reach union and model/historical-DUACS quadrilateral are distinct
domains. Their definitions, masks, areas and boundary checks are documented in
[the A5 geometry report](docs/a5_control_volume_geometry.md). To reproduce that
audit without the daily model archive:

```bash
uv run python scripts/audit_control_volumes.py
```

To explicitly retain the supporting plots and tables:

```bash
uv run farox-fsc all --diagnostics
# Or request diagnostics for just one recipe:
uv run farox-fsc fig07 --diagnostics
```

These additional files go under `outputs/diagnostics/figures/` and
`outputs/diagnostics/tables/`. The normal manuscript output folders retain
their small, fixed set of products.

The Python entry point `uv run python scripts/reproduce.py all` is equivalent.
Set `FAROX_OUTPUT_DIR` to an absolute path to build into a fresh location.

## Inputs and processing boundaries

| Input | Location | Role |
|---|---|---|
| Processed CTD, absolute geostrophic velocity, bottom geometry | `data/raw/ADCP_CTD_processed/` | Starting point for hydrography, transports and cast profiles |
| GEBCO 2025 regional and local subsets | `data/raw/Bathymetry/` | Maps, interface area and SSH volume integration |
| Cruise and historical DUACS ADT | `data/raw/ADT/` | Cruise SSH comparison and July 2009–June 2010 volume proxy |
| VMP station metadata and converted-file inventory | `data/raw/VMP/` | Positions, CTD matchup and Figure 2 availability markers |
| QC shear-bin dissipation and profile summary | `data/intermediate/VMP/` | Compact starting point for the VMP analysis |
| Native-grid budget and exact-section model intermediates | `data/intermediate/enatl60/` | Preserve the original resolution and daily diagnostics |
| Natural Earth coastline and land | `data/cartopy/` | Offline Figure 1 rendering |

The VMP input consists of individual direct dissipation estimates, not a frozen
plot or a regional average. The build recomputes the CTD association, density
and N², CTD mixed-layer depths, full-window inclusion masks, depth/station/section
summaries, bootstrap intervals, T–S bins and bulk comparison. Native spectral-window
depth bounds are retained in the compact input, so normal builds never need
the optional **4.070-GB** converted VMP MAT collection or original daily model
fields are excluded from the compact bundle. Their processing routines are
included, with instructions in [data/README.md](data/README.md).

The model cache contains native-grid fluxes/volumes and daily exact-section
fields. No model coarsening, altered threshold, filtering or substitute SSH
proxy is introduced. Obsolete 40-section slab diagnostics, model-SSH experiments,
notebooks, historical manuscript revisions and unused appendix figures are
excluded from the production recipes.

## Figure recipes

| Target | Content |
|---|---|
| `fig01` | Bathymetry and georeferenced circulation annotations |
| `fig02` | Actual CTD casts, occupations and converted VMP availability |
| `fig03` | Observed temperature, salinity and absolute geostrophic velocity |
| `fig04` | Mean 4–8 July 2025 ADT and one upper-100-m vector per cast |
| `fig05` | Light/dense directional and net transports |
| `fig06` | Direct epsilon in T–S space and the zero-storage requirement |
| `fig07` | SSH, ADT and interface depth (deeper upward) |
| `fig08` | Observed transport convergence versus covariance-aware storage tendency |
| `fig09` | Annual model hydrography and velocity on the four observed sections |
| `fig10` | Native model volume budget and daily DUACS tendency |
| `fig11` | Exact-section model distributions, observations and daily volume |

`src/farox25_analysis/manuscript/registry.py` gives the precise stage list for
each figure and the numerical-table recipe. The numerical methods inherited
from the original calculations are retained in separately named stage files;
the runner supplies their explicit shared namespace. This preserves numerical
behavior while removing notebook execution.

## Numerical verification

For the A2 audit of SA/CT definitions, density consistency and threshold
sensitivity, see [the thermodynamic report](docs/a2_teos10_consistency.md).
`uv run python scripts/audit_thermodynamics.py` repeats the compact-input
checks without changing production results; optional three-date native checks
are described there. The current 27.675 model threshold remains unchanged.

The [A3 boundary-forcing review](docs/a3_boundary_forcing_independence.md)
documents why the model–DUACS comparison is complementary: the model inherits
altimetric information through GLORYS12 boundaries. Its wording/citation
handoff is in the revision metadata; production figures and numbers are unchanged.

The [simple A4 survey-time ADT check](docs/a4_survey_adt.md) supports the
near-synoptic framing. Rerun its fixed-footprint map comparison with
`uv run python scripts/audit_survey_adt.py`; its supporting outputs stay under
`outputs/diagnostics/` and do not replace Figure 4.

`reference/number_checks.json` records analysis-derived quantities printed in
v4, with their manuscript location, displayed precision and source CSV fields.
Verification recomputes values from generated tables; expected manuscript
values never enter the calculations. See `outputs/checks/numbers.csv`.
The two manuscript tables are exported separately as LaTeX rows.

Instrument model numbers, literature-derived values, dates and prescribed
constants are documented as input/method metadata rather than claimed as
independently estimated results. See [docs/methods.md](docs/methods.md).
Any mismatch is reported explicitly. PNG verification compares decoded pixels
against the supplied v4 artwork and the explicitly declared revised Figure 2;
the audit separately shows differences from v4. Rendering changes can be distinguished from
numerical changes using the separate reports.

## Distribution

For creating and publishing the GitHub repository, see
[repository setup and installation instructions](docs/github_repository_setup.md).

```bash
uv run farox-fsc release
```

This creates `dist/FAROX25_FSC_analysis.zip` containing source, pinned dependency
lock, tests, compact inputs, reference figures and provenance. It excludes
virtual environments, generated outputs, optional raw model/VMP archives,
credentials and symlinks. The archive can be unpacked independently of this
workspace. Its inputs are also Git-ignored to keep data separate from code.

The [data availability and distribution audit](docs/data_availability_and_distribution.md)
describes separating the planned public processed cruise-data repository from
original instrument data, retrieving external products on request, and reducing
unused/duplicate inputs. The current archive still contains its offline data
snapshots; the proposed smaller archive and retrieval commands are not yet
implemented.

The original code is licensed under MIT (`LICENSE`) and original FAROX25
observations under CC BY 4.0 (`data/LICENSE.md`), as confirmed on 14 December
2026. Persistent archive identifiers and some provider-specific terms remain
to be completed before publication. GEBCO, Copernicus Marine, Natural Earth
and model products retain their own terms; see `LICENSES.md`. The supplied multibeam section profiles accompany the GitHub code under
provider permission and are excluded from the FAROX-only data deposit.
