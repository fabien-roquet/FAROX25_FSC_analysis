# Data installation and provenance

Extract the released section-products and processed-VMP ZIPs into the repository
root. Their internal paths already begin with `data/`. The observation record
is https://doi.org/10.5281/zenodo.25491148 . The cruise report is separate:
https://doi.org/10.5281/zenodo.23413167 . All original observation licenses are
CC BY 4.0; see LICENSE.md. The valid raw recordings/configurations and converted
VMP profiles are additional optional downloads, not normal build dependencies.

The processed section files omit embedded multibeam bottom vectors. The code
loads the separately supplied Git-tracked `BathymetryPositions/` profiles.
Every retained section array matches the supplied observation product. Only
the four FSC section pairs are required; the deposit also contains IFR/grid data.

The processed-VMP archive contains the compact dissipation-bin and profile tables,
recording inventory and CTD matchup metadata. Thirty converted recordings belong
to 29 stations; usable estimates come from 28 stations. Repeated, partial and
excluded recordings remain documented. The code recalculates complete-window
mixed-layer screening and all station/section means from these bins. Original
shear processing is optional, using the converted profiles and configs/vmp.toml.

Extract the separately preserved `FAROX25_eNATL60_reproduction_v1.0.zip` and
`FAROX25_external_reproduction_v1.0.zip` into the repository root as well.
The model ZIP contains two compressed NumPy archives under
`data/intermediate/enatl60/`. The external ZIP contains GEBCO/DUACS subsets,
Natural Earth assets and the reference figure images needed by pixel verification.
Their public identifiers are pending; do not treat the observation DOI as the
location of these third-party data. Source product identifiers/terms are retained
in their metadata and docs/provenance/. No automatic external-data download is
currently provided. Frozen inputs allow offline reproduction after installation.

The full native model archive is optional and is never read by figure generation.
Rebuilding model intermediates requires source daily fields plus native mesh/mask
and an explicit heavy-processing command; see scripts/process_enatl60.py.
File-format schema numbers in model caches describe their storage structure.

`reference/inputs.json` is the authoritative input manifest. Required arrays are
preserved at original precision; no lossy compression or sample thinning is used.
Unneeded optional files from larger downloads do not invalidate preflight.
