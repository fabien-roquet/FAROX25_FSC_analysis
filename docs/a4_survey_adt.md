# A4 — a simple check of circulation persistence during the survey

Completed: **12 November 2026**. **The daily DUACS fields support retaining
the near-synoptic description of the broad mesoscale setting.** The ADT
pattern changes modestly over four days and remains coherent through the
final occupation day. No expanded uncertainty analysis or manuscript-figure
replacement is needed.

| Comparison, same survey footprint throughout | Spatial ADT-pattern correlation | RMS ADT change | Mean ADT change |
|---|---:|---:|---:|
| **4 → 8 July 2025**, four elapsed days, matching Figure 4's averaging window | **0.976** | **1.26 cm** | **−0.75 cm** |
| **4 → 9 July 2025**, five elapsed days, including the last configured occupation day | **0.959** | **1.45 cm** | **−0.56 cm** |

The spatial ADT range across this footprint stays near **20 cm**. Thus the
endpoint changes are modest against the existing spatial structure. This
20-cm domain range is distinct from the existing **10–17 cm along individual
sections** and should not replace that manuscript value.

## What was checked

Use the existing local cruise DUACS product on its native daily 0.125° grid.
The fixed footprint joins the station-bounded section tracks into the three
adjacent reach polygons, taking their union. There are **329 native cells**
with finite ADT on every day from 4 through 9 July. Every comparison uses
those same cells, weighted by spherical cell area. No date-specific footprint,
interpolation to a finer analysis grid or temporal filtering is used.

For each day, compare its ADT field with 4 July. The spatial correlation
compares the fields after subtracting their respective spatial means. The
reported RMS change uses the **unadjusted ADT difference**, including its
mean offset. Consequently, the pattern statistic does not conceal mean sea
level changes relevant to storage. These are descriptive map statistics;
no significance test or independence assumption for the gridded cells is used.

The check concerns the broad surface geostrophic setting resolved by DUACS.
It supports circulation-pattern persistence without requiring unchanged
instantaneous transports or dense-water storage. The existing discussion
already makes that distinction; a longer cautionary passage is unnecessary.

The footprint is only for this map comparison. It does not redefine any
production control volume or resolve the separate A5 geometry task.

## Outputs and rerun command

```bash
uv run python scripts/audit_survey_adt.py
```

Outputs under `outputs/diagnostics/a4_survey_adt_2026-11-12/`:

- `survey_adt_2025_07_04_08.png`: 4 July, 8 July and their difference, with
  identical ADT colors/contours in the first two panels. The third panel uses
  a separate symmetric change scale. This is a supporting diagnostic.
- `endpoint_summary.csv`: the two comparisons above at full precision.
- `daily_adt_comparison.csv`: the six daily comparisons with the first day.
- `survey_footprint_native_cells.csv`: cell coordinates, areas and daily ADT.
- `provenance.json`: input/script hashes, footprint and date definitions.

All inputs are local. No model processing or data download is required.
The eleven production figures, main result tables and manuscript sources
remain unchanged.

## Minimal manuscript handoff

Keep the current **near-synoptic** framing and the 4–8 July mean ADT figure.
If a quantitative supporting clause is wanted in the Results, one sentence
for the full occupation interval is enough:

> The daily DUACS ADT pattern remained coherent during the survey: between
> 4 and 9 July, the spatial pattern correlation was 0.96 and the RMS ADT
> change was 1.5 cm over the fixed survey footprint.

For a statement specifically about the four-day interval or Figure 4, use
**4–8 July, r = 0.98 and RMS change = 1.3 cm** instead. Do not describe 4–9 July
as four elapsed days. Avoid adding both sets of numbers to the main text;
the full-occupation sentence is sufficient to support the existing claim.

No new core figure, renumbering, transport correction or uncertainty expansion
is recommended. The existing statement that the broad circulation remained
coherent is supported by this check.
