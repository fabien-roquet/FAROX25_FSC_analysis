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

Model configuration/source provenance: eNATL60 FAROE BLBT02; see
https://github.com/meom-configurations/eNATL60-BLBT02 . Data attribution and
applicable model-subset redistribution terms must accompany the eventual
model-data record. The original observation CC BY license and code MIT license
do not automatically relicense model inputs. This derived-data ZIP is prepared
locally for review, separately from the FAROX observation-only deposit.
