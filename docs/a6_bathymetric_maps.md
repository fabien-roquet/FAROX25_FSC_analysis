# A6: consistent bathymetric maps

13 November 2026. Figure-generation changes only; the manuscript is untouched.

Figures 1 and 2 now use the same `cmocean.deep` colormap and linear 0–4000 m
depth normalization. Both colorbars read **Depth (m)**, with ticks at 0, 500,
1000, 2000, 3000 and 4000 m, shallow water at the top and deeper water below.
An extension marks values beyond 4000 m. Figure 2 previously saturated at
2000 m; sharing the regional scale makes equal colors mean equal depths.
Both maps use the same neutral land color.

Presentation settings live in [map_style.toml](../configs/map_style.toml),
applied by [map_style.py](../src/farox25_analysis/map_style.py). These settings
are never used by a scientific integration. Figure 1 retains its existing
display-only smoothing, while Figure 2 retains its original unsmoothed
bathymetry. Their different geographic scales still warrant different isobath
selections; shared colors do not imply a shared bathymetric resolution.

Figure 1's seven circulation labels are enlarged from 5.65 to 7 pt. Current
names use upright bold text on white boxes with borders matching the existing
red/black pathway coding. Water masses MNAW and NAW use italic text on pale
cream rounded boxes. This distinguishes currents and water masses without
relying only on color. All sixteen arrow paths, their directions and line
styles are unchanged. Geographic labels retain their separate existing
typography. “Faroese” is replaced by “Faroe Islands”; the North Atlantic Ocean
label is moved inside the map; isobath labels increase from 4 to 6 pt.

Figure 2 retains its actual-cast markers, VMP availability squares and A5
reach labels/lateral connectors. No station count, area, volume, transport,
mixing statistic, threshold or model cache changes.

## External manuscript handoff

Use the regenerated `fig01_regional_context.png` and
`fig02_farox25_section_locations_occupations.png` from `outputs/figures/`.
Keep their numbers and existing scientific descriptions. Optionally add to
Figure 1's caption: “Current names are upright; water-mass labels are italic.”
The existing acronym expansions and red/black arrow explanation remain valid.
Mention the shared depth scale only if needed; no numerical prose correction
is required. Consolidated instructions are in
[revision_metadata.md](revision_metadata.md).

## Reproduction and historical preservation

```bash
uv run farox-fsc fig01
uv run farox-fsc fig02
```

Candidate plots were built under `outputs/candidates/a6/` for inspection before
adoption. Original v4 and preceding revision image references are retained.
The original circulation configuration is preserved in
`reference/v4/configs/figure01_circulation.toml`; `--baseline-v4` loads it and
uses the historical map styles to preserve the original rendering.
