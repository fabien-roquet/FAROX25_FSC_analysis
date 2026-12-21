# GitHub repository setup and installation

Use `FAROX25_FSC_analysis` as the repository name and this package directory
as its root. Keep the original analysis repository separate. The intended GitHub owner is `fabien-roquet`. Attribution in this package is collective and does not specify
manuscript author order.

## Create the repository

1. At [github.com/new](https://github.com/new), create
   `FAROX25_FSC_analysis`. Suggested description: "Reproducible analysis,
   figures and statistics for the FAROX25 Faroe–Shetland Channel study."
2. Choose the intended visibility. Original code is licensed under MIT and
   original observations under CC BY 4.0, confirmed on 14 December 2026.
   Review `LICENSES.md` for third-party scope and pending provider terms
   before publishing a complete data bundle. The four provider-approved
   multibeam section profiles and their README are explicitly included in Git;
   other processed observations remain excluded. Do not copy these profiles
   into the FAROX-only data deposit.
3. Leave GitHub's initialization options for a README, `.gitignore` and license
   unselected: this local package already supplies those files.
4. Authenticate Git with GitHub using your usual HTTPS credentials or SSH
   setup. Then initialize and review the local commit:

```bash
cd /media/disk3/share_disk3/FAROX_eNATL/FAROX25_FSC_analysis
git init -b main
git add .
git status --short
git diff --cached --stat
```

The initial commit should contain source, scripts, tests, configuration,
documentation, `pyproject.toml`, `uv.lock`, reference JSON manifests and the
two small VMP metadata CSVs, plus the four provider-approved multibeam section
profiles and their attribution README. The supplied `.gitignore` excludes observation
and model data, VMP recordings, Cartopy assets, reference PNGs, generated
outputs, release ZIPs, virtual environments and local `.env` files.
Retain `.gitattributes`: it preserves the original bytes and line endings of
the checksum-verified data CSVs. Keep bulk data outside Git; do not force-add the
ignored input directories.

After reviewing the staged files:

```bash
git commit -m "Add standalone FAROX25 FSC manuscript analysis"
git remote add origin https://github.com/fabien-roquet/FAROX25_FSC_analysis.git
git push -u origin main
```

These steps follow GitHub's
[existing-code import instructions](https://docs.github.com/en/migrations/importing-source-code/using-the-command-line-to-import-source-code/adding-locally-hosted-code-to-github).
They are commands for the maintainer to run; writing this guide does not create
or publish a repository.

## Install the software

Install Git and [uv](https://docs.astral.sh/uv/getting-started/installation/).
For Linux/macOS, the official uv installer is:

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh
```

Open a new terminal if needed so `uv` is on the command search path. Then:

```bash
git clone https://github.com/fabien-roquet/FAROX25_FSC_analysis.git
cd FAROX25_FSC_analysis
uv python install 3.12
uv sync --frozen
uv run farox-fsc --help
```

`uv sync --frozen` installs the local project and dependencies into `.venv`
using the committed lockfile. No manual environment activation is needed.
See [uv's locking and syncing documentation](https://docs.astral.sh/uv/concepts/projects/sync/).
Use this repository checkout for reproduction: the input manifests, stage
recipes and configurations are part of the workflow, so a Python wheel alone
is not the complete analysis distribution.

## Restore the inputs

A Git clone does not contain the bulk inputs. The public processed-data
repository identifier and automatic retrieval commands are still pending.
Until they are available, obtain the matching offline archive from the
maintainer: `dist/FAROX25_FSC_analysis.zip`.
The locally generated archive includes the compact inputs and reference
figures, but excludes the optional large VMP/model source archives.

From the cloned repository folder, with the folder named exactly
`FAROX25_FSC_analysis`, restore only the data and reference-image portions:

```bash
unzip -n /absolute/path/to/FAROX25_FSC_analysis.zip \
  'FAROX25_FSC_analysis/data/*' \
  'FAROX25_FSC_analysis/reference/figures/*' \
  'FAROX25_FSC_analysis/reference/v4/data/*' \
  -d ..
```

Replace the archive path with its actual location. This leaves existing files
intact and extracts no source code over the clone. The archive must match the
code version and `reference/inputs.json`; preflight checks every input hash.
With a file manager, the equivalent is to extract the archive elsewhere and
copy its data, reference-image and `reference/v4/data/` folders into the clone.

The restored layout includes:

```text
data/
  raw/ADCP_CTD_processed/
  raw/ADT/
  raw/Bathymetry/
  raw/VMP/                    # station metadata and converted-file inventory
  intermediate/VMP/           # compact dissipation tables
  intermediate/enatl60/       # budget and exact-section intermediates
  cartopy/                    # offline map assets
reference/figures/            # current pixel-verification references
reference/v4/data/            # preserved inputs for the original v4 build
```

The processed ADCP/CTD and VMP deposition will be separate from the original
instrument archive associated with the
[cruise report](https://zenodo.org/records/23413167). That report record is not
currently the input-data download location. See
[data/README.md](../data/README.md) and the
[distribution audit](data_availability_and_distribution.md) for availability
and the planned smaller download groups.

## Generate and check the manuscript products

With the software installed and inputs restored:

```bash
uv run farox-fsc preflight
uv run farox-fsc all
```

The current preflight checks 58 released files, including the preserved v4
VMP inputs. `all` generates the eleven
manuscript figures, two manuscript tables in CSV/LaTeX, and manuscript
statistics. It checks 216 quantities (186 original manuscript quantities plus
30 revision checks), with four explicitly revised station counts, and compares
figure pixels against v4 plus the revised Figure 2 reference. The audit retains
the original v4 values. `uv run farox-fsc all --baseline-v4` separately
reproduces the original 186 checks and eleven v4 figures. Neither build reruns the heavy eNATL60 or VMP
shear-spectrum processors.

Results go to `outputs/figures/`, `outputs/tables/` and `outputs/checks/`.
The overall comparison is `outputs/verification.json`.

Useful individual commands:

```bash
uv run farox-fsc fig06
uv run farox-fsc numbers
uv run farox-fsc verify
uv run pytest
```

## Publish a matching release

Once the repository, code license and input-data locations are ready, add the
actual repository owner and data identifiers to the README and data
documentation. Keep the README's owner placeholder until that URL is known.
For a release, commit the final documentation and tag the matching code:

```bash
git tag -a v0.1.0 -m "Manuscript v4 reproduction package"
git push origin v0.1.0
uv run farox-fsc release
```

Create a GitHub Release from that tag and, if a full offline option is desired,
attach `dist/FAROX25_FSC_analysis.zip` as a release asset. Keep the ZIP out of
Git history. Link the public processed-data repository separately; do not add
the 3.9-GB VMP collection to the software archive.

For future versions, use a new tag and a matching data/input manifest. The
lightweight archive and automatic external-product retrieval described in the
audit remain separate implementation tasks.
