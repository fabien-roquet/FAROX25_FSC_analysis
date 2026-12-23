"""Install the compact observation inputs from the two publication archives."""

from __future__ import annotations

import argparse
import hashlib
import json
from contextlib import ExitStack
from pathlib import Path
from zipfile import ZipFile

from .paths import project_root

# Archive folders are organized for data users. Existing analysis paths remain fixed.
INPUT_FOLDERS = {
    "data/raw/ADCP_CTD_processed/Hydrography/": (
        "FAROX25_ABSGVEL_v1.0.zip",
        "ABSGVEL/hydrography/",
    ),
    "data/raw/ADCP_CTD_processed/ABSGVEL/": ("FAROX25_ABSGVEL_v1.0.zip", "ABSGVEL/velocity/"),
    "data/raw/VMP/": ("FAROX25_VMP_v1.0.zip", "VMP/metadata/"),
    "data/intermediate/VMP/": ("FAROX25_VMP_v1.0.zip", "VMP/processed/"),
}


def install_observations(download_directory: Path, root: Path | None = None) -> list[str]:
    """Check every selected file before writing; never unpack raw/decoded profiles."""
    root = root or project_root()
    manifest = json.loads((root / "reference/inputs.json").read_text())
    selected = []
    for record in manifest["files"]:
        for prefix, (archive_name, folder) in INPUT_FOLDERS.items():
            if record["path"].startswith(prefix):
                selected.append((record, archive_name, folder + record["path"][len(prefix) :]))
                break
    if not selected:
        raise ValueError("The input manifest lists no processed-observation inputs.")
    payloads = []
    with ExitStack() as stack:
        archives = {
            name: stack.enter_context(ZipFile(download_directory / name))
            for name in sorted({name for _, name, _ in selected})
        }
        for record, archive_name, member in selected:
            data = archives[archive_name].read(member)
            if len(data) != record["bytes"] or hashlib.sha256(data).hexdigest() != record["sha256"]:
                raise ValueError(f"Input checksum/size differs: {archive_name}: {member}")
            payloads.append((record["path"], data))
    for relative, data in payloads:
        path = root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    return [relative for relative, _ in payloads]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("downloads", type=Path, help="Folder containing the ABSGVEL and VMP ZIPs")
    args = parser.parse_args()
    installed = install_observations(args.downloads.expanduser().resolve())
    print(f"Installed {len(installed)} checksum-verified processed-observation files.")
    print("Raw and decoded instrument recordings were not extracted.")
    print("Next: uv run farox-fsc preflight")


if __name__ == "__main__":
    main()
