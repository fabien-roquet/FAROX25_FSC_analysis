# License scope

The project owner's publication choices, confirmed on 14 December 2026, are:

| Component | License |
| --- | --- |
| Original analysis code and associated software documentation | MIT, in `LICENSE` |
| Original FAROX25 processed observations and derived observational data | CC BY 4.0, in `data/LICENSE.md` |
| Third-party data, dependencies and any separately licensed material | Their original terms; see source attribution and provenance |
| Supplied shipboard multibeam-derived section bathymetry | Provider authorized inclusion in the GitHub analysis package; acknowledge shipboard multibeam in Figure 3. Exclude from the FAROX-only data deposit. No MIT or CC BY 4.0 relicensing is implied. |
| eNATL60 description/assessment archive | CC BY 4.0; Brodeau, Le Sommer & Albert (2020), [doi:10.5281/zenodo.4032732](https://doi.org/10.5281/zenodo.4032732) |
| Bundled eNATL60 derived model intermediates | Retain applicable model-source terms and attribution; the documentation archive license does not by itself establish native-output licensing. Not covered by the original-observation grant. |

The software license does not apply to the scientific input datasets.
For component archives, declare the applicable licenses and
provide a file-to-license mapping; do not label every uploaded file MIT or
CC BY 4.0 indiscriminately. The data-source licenses must be declared in each archived component.

The model and external reproduction ZIPs are included in the repository's
`data/` directory. Bundling them with MIT-licensed code does not change their
licenses. See [model provenance and citation](docs/model_data.md) and
[data installation](data/README.md).
