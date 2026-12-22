# Section bottom profiles

These four supplied section-bottom profiles are required for Figure 3 and
the observational analysis. They derive from shipboard multibeam bathymetry,
not the GEBCO grid used for the regional maps.

On 14 December 2026 the project owner relayed the provider's permission to
include these profiles in the GitHub analysis package for reproducibility,
and the instruction to exclude them from the FAROX-only data repository.
The requested caption acknowledgment, with grammatical correction, is:

> The bottom topography is from shipboard multibeam data.

No vessel name or additional formal citation was requested. The files are
included under that provider permission; the software's MIT license and the
original FAROX observations' CC BY 4.0 license do not relicense these profiles.
File identities/checksums remain in `reference/inputs.json` at package root.
Scientific values and analysis paths have not changed.

`station_bottom_support.csv` preserves the supplied four-section per-station
bottom support values at their original precision. The VMP/CTD association
uses these values when the separate observation release omits the embedded
`bot` array. The zero-based station index retains the supplied array order;
no new interpolation or depth estimate is introduced. This bottom-support
metadata accompanies the provider-permitted bathymetry in the code package,
not the FAROX-only observational deposit.
