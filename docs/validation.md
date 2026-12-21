# Validation records

## Publication preparation — 14 December 2026

Original code is now licensed under MIT and original observations under
CC BY 4.0, as confirmed by the project owner. Third-party terms are separate;
see `LICENSES.md`. The historical statement below that a project license
remained unselected is superseded. No scientific input, calculation, figure
or table is changed by the license decision. The 58-entry input preflight
passes. Existing release ZIPs predate these notices and require rebuilding
before publication; no new public release has been made.

## Approved R19 production figures — 13 November 2026

Revision `2026-11-13-r19-sections` adopts Figures 3/9 from the reviewed
layout candidates. Fresh standalone production renders match both candidates
pixel for pixel. The shared helper verifies constant physical depth spacing.
All other previously validated production images are retained.

All eleven current image comparisons and **216 freshly regenerated numerical
checks** pass. The two changed section recipes also reproduce their original
v4 images through the preserved stages; baseline verification passes all
eleven original comparisons and 186 original number checks. **51 tests**,
Ruff and the offline lock check pass. No annual processing was run.
The current manifest has 58 inputs/references, adding two approved images
and two preserved section recipes. Output folders retain eleven images and
five table/statistics files. Manuscript and scientific inputs are unchanged.

## A7–A10 figure updates — 13 November 2026

Revision `2026-11-13-a7-a10-figures` adds new versioned references for
Figures 3/4/7/11 after candidate rendering and visual review. Earlier
references are retained.

- The complete current build passes **216 numerical checks** and all eleven
  current figure comparisons. The four declared v4 station-count revisions
  remain the only numerical differences from v4; A7–A10 change no numbers.
- The complete original-v4 build passes **186 numerical checks** and all
  eleven original pixel comparisons, including the legacy arrow key/layout.
- **51 tests pass** and Ruff passes. Three added tests cover normal direction,
  upper-layer support/units and geographic reference-key scaling.
- Artist checks verify exact actual-cast positions on all twelve Figure 3
  panels (18/18/14/12 per row), and that larger depth values appear higher
  in all four Figure 7 panels. One shared legend sits outside the curves.
- Figure 4's real-input audit verifies 62 finite vectors, each with eleven
  supported interpolated levels, west-to-east tracks, unit normals and the
  corrected key. Sampling reproduces the former velocity values exactly.
- All prior scientific inputs and the manuscript SHA-256 are unchanged.
  No heavy processing or model-cache writes occurred. Standard outputs
  remain eleven figures and five table/statistics files.

Current verification/environment records use the usual
`reference/validated_revision_run.json` and
`reference/validated_revision_environment.json`. A6 records are retained in
`reference/revisions/2026-11-13-a6-maps/`; baseline verification with the new
code is in `reference/revisions/2026-11-13-a7-a10-figures/`. The current
manifest covers **54 files**, adding four image references to A6's fifty.
Audit tables and artist checks are under
`outputs/diagnostics/a7_a10_figure_updates_2026-11-13/`.
See [a7_a10_figure_updates.md](a7_a10_figure_updates.md).

## A6 map presentation — 13 November 2026

Current revision: `2026-11-13-a6-maps`. Figures 1/2 were rendered into a
separate candidate folder and visually reviewed before adopting versioned
references. The original v4, VMP-only and A5 references are retained.

- The full current build passes all **216 numerical checks** and eleven
  current figure comparisons. Only Figures 1 and 2 have new A6 artwork;
  no numerical result changes relative to A5.
- The full `--baseline-v4` build passes all **186 original numerical checks**
  and eleven original pixel comparisons. Its original circulation config is
  now preserved explicitly under `reference/v4/configs/`.
- **48 tests pass** and Ruff passes. All sixteen circulation paths/directions/
  styles and seven circulation-label coordinates match the preserved original.
- Every prior scientific-input record/hash and the manuscript hash are
  unchanged. No heavy processing or model-cache writes occurred.
- The current preflight covers **50 files**: the preceding 47 plus two
  revised image references and the preserved original circulation config.
  Standard outputs remain eleven figures and five table/statistics files.

The current run/environment records remain at
`reference/validated_revision_run.json` and
`reference/validated_revision_environment.json`; the preceding A5 records are
preserved in `reference/revisions/2026-11-12-vmp-geometry/`. The original-v4
validation with A6 code is saved in `reference/revisions/2026-11-13-a6-maps/`.
Details: [a6_bathymetric_maps.md](a6_bathymetric_maps.md).

## A5 geometry revision — 12 November 2026

The current revision is `2026-11-12-vmp-geometry`. Shared geometry helpers
retain the original endpoint pairing, masks, native metrics and quadratures.
Before/after comparisons give exactly identical observed area/mask/bathymetry
arrays, daily reach/union volumes and historical DUACS volume/bootstrap arrays.
Only Figure 2 changes, adding dashed lateral connectors and R1–R3 labels.

- The complete current build passes **216 numerical checks** and all eleven
  current figure references. Its four declared differences from v4 remain
  the A1 station counts; A5 introduces no numerical change.
- The complete `--baseline-v4` build passes all **186 original checks** and
  reproduces all eleven original figures pixel for pixel.
- **48 tests pass**, including reversed section endpoints, the explicit
  A–B–D–C vertex order and a discrete C-grid boundary/divergence identity.
  Ruff and `uv lock --check --offline` pass. Shapely is now an explicit
  dependency; its already locked version and all other versions are unchanged.
- The audit confirms valid/nonoverlapping reach polygons, an independently
  verified full outer boundary, exact plotted/integrated lateral connectors,
  disjoint ADT masks, and additive same-date/bootstrap volumes.
- Static native wet cells, metrics and all 300 vertical levels are retained.
  A one-day native check reproduces the cached dense volume and four boundary
  transports exactly; every annual cached volume is bounded by the wet-column
  capacity. All valid-day edge sums equal cached net transport.
- Both model-cache SHA-256 values and the manuscript SHA-256 are unchanged;
  the original analysis repository remains clean. No annual processing ran.

Current verification/environment records are
`reference/validated_revision_run.json` and
`reference/validated_revision_environment.json`. The preceding VMP-only
revision and its records are preserved in
`reference/revisions/2026-11-12-vmp-interior/`; the corresponding original-v4
check with A5 code is in `reference/revisions/2026-11-12-vmp-geometry/`.
Original v4 references and the earlier VMP-only Figure 2 reference are retained.
The current manifest checks **47 files**, adding the new geometry figure
reference without replacing either historical image.

Audit methods and commands: [a5_control_volume_geometry.md](a5_control_volume_geometry.md).
Audit evidence is under `outputs/diagnostics/a5_control_volumes_2026-11-12/`.
The usual output inventory remains eleven figures and five manuscript-facing
table/statistics files. The release excludes outputs and native MAT/model
archives. Manuscript instructions remain in [revision_metadata.md](revision_metadata.md).

## Adopted VMP revision — 12 November 2026

At its adoption, revision `2026-11-12-vmp-interior` used 30 converted
recordings, 28 usable stations and a uniform complete-window screen below the
paired CTD mixed layer. No manuscript files were edited.

- `farox-fsc all`: **216 checks pass** (186 original manuscript quantities plus
  30 additional revision checks). Four displayed station counts differ from
  v4 as explicitly declared; all other original quantities retain their values.
- All eleven figures match their current references. **Only Figure 2 differs
  from v4**, adding availability at STA001, STA019 and STA038. Figure 6 remains
  pixel-identical to v4, including both panels.
- `farox-fsc all --baseline-v4`: all **186 original numerical checks** and
  **eleven original figure pixel comparisons** pass. Historical VMP input
  bytes and their original manifest are preserved separately.
- **45 tests pass**, including the full-window mixed-layer screen and an
  audit test that accepts only declared count revisions while rejecting an
  unexpected change. Ruff passes.
- Main output folders retain eleven figures and five manuscript-facing
  table/statistics files. Two additional required internal tables retain
  CTD MLDs and Figure 2's marker inventory.

Results and provenance were stored separately under `outputs/` and
`outputs/baseline_v4/`; preserved validation records for this preceding revision
are now in `reference/revisions/2026-11-12-vmp-interior/`.
The original October record
below and `reference/validated_run.json` are not overwritten.

For the external manuscript-editing agent, use
[revision_metadata.md](revision_metadata.md) and the machine-readable
`outputs/checks/manuscript_revisions.csv`. The updated build does not execute
VMP spectra or heavy eNATL60 processing, download products, or access any
manuscript directory for writing.

## A2 thermodynamic audit — 12 November 2026

The later A2 audit is recorded separately in
[a2_teos10_consistency.md](a2_teos10_consistency.md). On 12 November it passed
the native T/S-to-cache interface checks for three dates/four sections and
the compact-only run with the native archive deliberately unavailable.
All 45 tests and Ruff pass; regenerated production numbers still pass 216
checks and all eleven current figure comparisons pass. A2 changes no
scientific input, model cache, figure, threshold or manuscript source.
Its source hashes and numerical outputs are under
`outputs/diagnostics/a2_thermodynamics_2026-11-12/`.

## Original v4 reproduction — 28 October 2026

The standalone archive was unpacked under a fresh temporary directory. A new
Python 3.12 environment was installed from `uv.lock` with `uv sync --offline
--frozen`, using cached distribution wheels. The entire `farox-fsc all` workflow
then ran from that directory, with no symlink to the earlier analysis repository
and without a daily model archive or converted VMP MAT files.

Results:

- All eleven regenerated figures have exactly the same decoded RGBA pixels as
  the figure files in manuscript `FAROX25_FSC_v4`.
- All 186 numerical checks match the manuscript's displayed precision. These
  include every cell in its two result tables, the transport/SSH/model/VMP
  results in the text, and prescribed parameters checked against configuration.
- All 39 tests pass. The tests cover the numerical
  utilities, model-cache guards, uncertainty propagation, VMP weighting and
  a number-audit check that deliberately changes a calculated value, and the
  default/optional output-export policy.
- The source passes Ruff checks and the dependency lock passes `uv lock --check`.
- The original analysis repository and the manuscript source were unchanged.

The numerical audit compares freshly generated CSV fields with independently
transcribed expected values; it does not populate calculations from expected
manuscript results. Source inputs and reference figures have SHA-256 checksums.
The VMP–CTD association and bootstrap calculations are rebuilt from compact
shear-bin inputs. Heavy model processing and VMP shear-spectrum processing were
not rerun as part of this validation.

`reference/validated_run.json` records the result. The accompanying
`reference/validated_environment.json` records the package versions,
configuration hashes, Python source hashes and elapsed runtime. New runs write
their own records under `outputs/`.

An execution-order dependence inherited from the original shared stage
namespace was identified during extraction: SSH interpolation could overwrite
the setting used later for transport and bulk N². Production settings are now
explicit, preserving the numerical operators that produced the v4 figure
files. See `docs/methods.md` for those settings and the Figure 11 override.

Pixel equality was tested on this Linux environment with the locked package
versions. Another operating system or font stack may produce rendering
differences; figure and numerical reports are separate so those differences
remain visible. Literature values and instrument specifications are documented
as external inputs, rather than treated as newly estimated quantities.

Before public distribution, assign the code/cruise-data license and persistent
dataset identifiers as described in `LICENSE` and `data/README.md`.

## Minimal output layout

The default build writes eleven final PNG files under `outputs/figures/` and
five manuscript-facing files under `outputs/tables/`: the two tables in CSV
and LaTeX form plus the consolidated statistics CSV. The numerical audit is
under `outputs/checks/`. Duplicate panel copies are moved into their final
filenames, rather than retained alongside them.

Only the 17 calculation tables required by subsequent stages or by the number
audit are saved in `outputs/.work/tables/`. Other table exports and diagnostic
image rendering require `--diagnostics`, which exposes supporting products in
`outputs/diagnostics/`. Legacy phase-by-phase LaTeX macro inventories are no
longer generated. A fresh full build validates both the manuscript agreement
and this restricted default output inventory.
