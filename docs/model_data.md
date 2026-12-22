# Compact eNATL60 reproduction data

Two compressed NumPy archives (about **4.2 MB uncompressed as files**) contain
all model inputs used by the normal figure and numerical workflows:

- **Exact-section data:** positions, normals, quadrature widths, sampled native
  bottom/vertical geometry, annual and July field moments and density fields,
  daily section diagnostics and calibrated dense-layer transport arrays.
- **Control-volume data:** daily native-grid dense volume and boundary transports,
  time coordinates and control-volume metadata for July 2009–June 2010.

The code recomputes calibration comparisons, daily storage tendencies, budget
summaries, section transport distributions and Figures 9–11 from these values.
The model threshold is sigma0=27.675 kg/m³; observed dense water uses 27.8.
Archives keep native precision, existing sampling and partial-cell integration
results. This release adds no spatial/temporal smoothing or downsampling. Input
hashes are in reference/inputs.json and metadata are embedded without pickle.

These are **derived model products**, not a general-purpose three-dimensional
model subset. They support the documented figures, not arbitrary new transects,
thresholds or reprocessing of native hourly tides. New scientific selections
may require the original daily archive and explicit heavy processing.

## Distribution and upstream reference

The two derived files are included in Git inside
[`data/FAROX25_eNATL60_reproduction_v1.0.zip`](../data/FAROX25_eNATL60_reproduction_v1.0.zip).
Extract its `data/*` entries into the repository root following
[the installation instructions](../README.md#obtain-inputs). They are separate
from the FAROX-only observational deposit; no full annual model download is
needed to reproduce the figures and statistics.

Cite the simulation description and assessment as:

Brodeau, L., Le Sommer, J., & Albert, A. (2020). *ocean-next/eNATL60: Material
describing the set-up and the assessment of NEMO-eNATL60 simulations* (v1)
[Software]. Zenodo. [https://doi.org/10.5281/zenodo.4032732](https://doi.org/10.5281/zenodo.4032732).

The associated [ocean-next/eNATL60 repository](https://github.com/ocean-next/eNATL60)
describes the simulations. The run-specific configuration is eNATL60 FAROE
BLBT02; see [eNATL60-BLBT02](https://github.com/meom-configurations/eNATL60-BLBT02).
The DOI archives the upstream description/assessment material, not the native
simulation output or this project's derived NumPy files.

The upstream description/assessment archive is licensed CC BY 4.0. That
license statement does not by itself establish the redistribution terms of
native simulation outputs. Model data retain their applicable source terms;
the original-observation CC BY license and analysis-code MIT license do not
automatically relicense model inputs. Preserve source attribution and provenance
when redistributing the bundled derived products.
