import hashlib
import json
from zipfile import ZipFile

import pytest

from farox25_analysis.install_data import install_observations


def test_installer_selects_only_verified_analysis_inputs(tmp_path):
    root = tmp_path / "project"
    (root / "reference").mkdir(parents=True)
    downloads = tmp_path / "downloads"
    downloads.mkdir()
    files = [
        (
            "data/raw/ADCP_CTD_processed/ABSGVEL/section.mat",
            "FAROX25_ABSGVEL_v1.0.zip",
            "ABSGVEL/velocity/section.mat",
            b"final section",
        ),
        (
            "data/intermediate/VMP/vmp_dissipation_bins.csv",
            "FAROX25_VMP_v1.0.zip",
            "VMP/processed/vmp_dissipation_bins.csv",
            b"accepted dissipation",
        ),
    ]
    manifest = []
    for destination, archive_name, member, payload in files:
        with ZipFile(downloads / archive_name, "w") as archive:
            archive.writestr(member, payload)
            archive.writestr("VMP/decoded/large.mat", b"not an analysis dependency")
        manifest.append(
            {
                "path": destination,
                "bytes": len(payload),
                "sha256": hashlib.sha256(payload).hexdigest(),
            }
        )
    (root / "reference/inputs.json").write_text(json.dumps({"files": manifest}))
    installed = install_observations(downloads, root)
    assert set(installed) == {row[0] for row in files}
    for destination, _, _, payload in files:
        assert (root / destination).read_bytes() == payload
    assert not list(root.rglob("large.mat"))

    # A bad download must not partially replace an otherwise valid installation.
    with ZipFile(downloads / "FAROX25_VMP_v1.0.zip", "w") as archive:
        archive.writestr(files[1][2], b"damaged")
    first_file = root / files[0][0]
    first_file.write_bytes(b"existing local copy")
    with pytest.raises(ValueError, match="checksum/size differs"):
        install_observations(downloads, root)
    assert first_file.read_bytes() == b"existing local copy"
