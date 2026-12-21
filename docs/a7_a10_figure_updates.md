# A7–A10 figure updates

13 November 2026; revision `2026-11-13-a7-a10-figures`.
No manuscript edits, numerical result changes or heavy processing.

| Task | Figure | Adopted change |
|---|---|---|
| A7 | 3 | Actual-cast top markers on all twelve panels, without station numbers. |
| A8 | 4 | Labels clear of vectors, colored leader lines, corrected reference-arrow calibration. |
| A9 | 11c | Observed U labels 0.37, 0.60, 0.45 and 0.53, generated from the marker data. |
| A10 | 7 | Short depth label and shared legend above all four panels; screen direction preserved. |

Candidates were rendered in `outputs/candidates/a7-a10/` before adopting
separate versioned references. Original-v4 and earlier revision references
are retained. `--baseline-v4` retains the old presentation. No renumbering.

## Actual casts and screen coordinates

Figure 3 uses the processed `stations` metadata, rebased to the westernmost
cast consistently with the fields. North/Nolsø–Flugga/Central/South have
**18/18/14/12** positions, repeated across their three panels. The markers use
data x coordinates and axes-relative y=1. They do not denote interpolated
grid columns or VMP status and do not change depth bounds.

Figure 7's right-hand label is exactly **Pycnocline depth (m)**. Larger positive
depth values appear higher on the page: a direct transform check puts 500 m
above 400 m in all four panels. No sign reversal or data-axis inversion was
introduced. The repeated legends overlapped curves; one shared legend now
sits above the panels. Curves, shading and numeric ranges are unchanged.
Artist checks are in `figure03_07_artist_checks.json` under the audit folder
below.

## Arrow definitions and scale correction

Figure 4 retains five daily native-grid DUACS fields, averaged over 4–8 July
2025, and one arrow at each of **62** CTD casts. ABSGVEL levels are interpolated
at actual cast distances within their finite horizontal support, without
extrapolation. Internal gaps may be bridged, preserving the original operator.
The arithmetic mean uses available finite levels in **0–100 m**; missing
values are not replaced by zero. Inputs in cm/s are divided by 100 for m/s.

Tracks run west to east. The left-hand unit normal has a positive northward
component; positive signed ABSGVEL points that way and negative values point
oppositely. These are **section-normal upper-ocean velocity components**,
not measurements of a full two-component surface current. All 62 current
cast means are finite; the exported audit includes valid-level counts and
shallowest/deepest supported levels at every cast.

Actual arrows retain division of their eastward component by cos(local
latitude). The former reference key omitted this conversion. At the map's
reference latitude **61.2°N**, its corrected quiver component is
**0.2/cos(61.2°) = 0.4151499215**, still labeled **0.2 m/s**. Its displayed
length increases by **2.075749608**. The same quiver object, scale and units
are used for vectors and key. Actual vector values, directions and lengths
are unchanged. Do not rescale manuscript velocities or transports.

[section_currents.py](../src/farox25_analysis/section_currents.py) centralizes
the unchanged sampling/normal operators and corrected key conversion. Tests
cover sign, valid-level averaging, units, missing support and key calibration.
The real-input audit verifies exact sampling equivalence, cast counts, track
ordering, unit normals and reference-key scaling:

```bash
uv run python scripts/audit_figure04_arrows.py
```

Outputs: `outputs/diagnostics/a7_a10_figure_updates_2026-11-13/`, including
`figure04_cast_vectors.csv` and `figure04_arrow_checks.json`.

## Observed unidirectionality

Figure 11c annotates the same `observed_rows` that supply the open circles,
including that recipe's existing interpolation settings. Labels are formatted
to two decimals, not transcribed constants. Model medians/percentile bars,
observations and all other panels retain their existing values.

The external writing agent should use [revision_metadata.md](revision_metadata.md),
particularly the Figure 4 caption definition. A11 and A12 remain outstanding.
