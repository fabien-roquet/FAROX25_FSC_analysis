"""Build and audit the eleven figures and numerical results in the study."""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

from .paths import (
    artifact_dir,
    diagnostics_enabled,
    project_root,
    released_input_path,
)


def input_manifest_path() -> Path:
    return project_root() / "reference/inputs.json"


def validate_inputs() -> dict:
    """Check the immutable release inputs before any analysis starts."""
    manifest = json.loads(input_manifest_path().read_text())
    failures = []
    checked_files = 0
    checked_bytes = 0
    optional_missing = []
    for record in manifest["files"]:
        path = released_input_path(record["path"])
        if not path.is_file():
            if record.get("optional", False):
                optional_missing.append(record["path"])
                continue
            failures.append(f"missing: {record['path']}")
            continue
        checked_files += 1
        checked_bytes += path.stat().st_size
        with path.open("rb") as stream:
            actual = hashlib.file_digest(stream, "sha256").hexdigest()
        if actual != record["sha256"]:
            failures.append(f"checksum differs: {record['path']}")
    if failures:
        raise RuntimeError("Input validation failed:\n" + "\n".join(failures))
    return {
        "input_files": checked_files,
        "input_bytes": checked_bytes,
        "optional_missing": optional_missing,
    }


def build(target: str) -> None:
    """Run one independent recipe, preserving the original numerical operators."""
    import matplotlib

    matplotlib.use("Agg")
    from .manuscript.registry import FIGURE_TARGETS, NUMBER_STAGES
    from .manuscript.runner import run_stages

    os.environ["FAROX_BUILD_TARGET"] = target
    if target == "numbers":
        os.environ.pop("FAROX_BUILD_PANEL", None)
        run_stages(NUMBER_STAGES)
        from .report import write_number_audit

        write_number_audit()
        export_diagnostics()
        return
    recipe = FIGURE_TARGETS[target]
    os.environ["FAROX_BUILD_PANEL"] = recipe.panel
    parameters = (
        {"TRANSPORT_UPSAMPLE": recipe.transport_upsample}
        if recipe.transport_upsample is not None
        else None
    )
    run_stages(recipe.stages, initial=parameters)
    from .paths import figure_path, manuscript_figure_path

    source = figure_path(recipe.panel)
    if not source.is_file():
        raise FileNotFoundError(f"The {target} recipe did not generate {source.name}.")
    output = manuscript_figure_path(recipe.filename)
    shutil.move(str(source), output)
    print(f"Saved manuscript figure: {output}")
    export_diagnostics()


def export_diagnostics() -> None:
    """Expose supporting calculation tables only when explicitly requested."""
    if diagnostics_enabled():
        source = artifact_dir() / ".work" / "tables"
        if source.is_dir():
            shutil.copytree(source, artifact_dir() / "diagnostics" / "tables", dirs_exist_ok=True)


def verify_figures() -> list[dict]:
    """Compare decoded RGBA pixels; PNG compression metadata is irrelevant."""
    import numpy as np
    from PIL import Image

    from .manuscript.registry import FIGURE_TARGETS

    rows = []
    for key, recipe in FIGURE_TARGETS.items():
        reference = project_root() / "reference/figures" / recipe.filename
        generated = artifact_dir() / "figures" / recipe.filename
        if not generated.is_file():
            rows.append({"figure": key, "filename": recipe.filename, "status": "missing"})
            continue
        if not reference.is_file():
            rows.append(
                {"figure": key, "filename": recipe.filename, "status": "reference_unavailable"}
            )
            continue
        with Image.open(reference) as image:
            expected = np.asarray(image.convert("RGBA"))
        with Image.open(generated) as image:
            actual = np.asarray(image.convert("RGBA"))
        same_shape = expected.shape == actual.shape
        equal = same_shape and np.array_equal(expected, actual)
        rows.append(
            {
                "figure": key,
                "filename": recipe.filename,
                "status": "identical_pixels" if equal else "rendering_difference",
                "reference": str(reference.relative_to(project_root())),
                "reference_shape": list(expected.shape),
                "generated_shape": list(actual.shape),
                "different_pixel_fraction": (
                    float(np.mean(np.any(expected != actual, axis=2))) if same_shape else None
                ),
            }
        )
    return rows


def verify() -> dict:
    """Write an explicit audit and fail when the released targets differ."""
    from .report import write_number_audit

    audit = write_number_audit()
    figures = verify_figures()
    report = {
        "study": "FAROX25 Faroe-Shetland Channel",
        "numbers": audit,
        "figures": figures,
        "image_verification_complete": all(row["status"] == "identical_pixels" for row in figures),
        "ok": audit["mismatch_count"] == 0
        and all(row["status"] in {"identical_pixels", "reference_unavailable"} for row in figures),
    }
    output = artifact_dir() / "verification.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2) + "\n")
    print(f"Audit: {output}")
    print(f"Numbers: {audit['check_count']} checked, {audit['mismatch_count']} differ.")
    for row in figures:
        print(f"{row['figure']}: {row['status']}")
    return report


def write_provenance(started: float) -> None:
    dependencies = ("numpy", "scipy", "pandas", "matplotlib", "xarray", "gsw", "cartopy")
    provenance = {
        "study": "FAROX25 Faroe-Shetland Channel",
        "python": platform.python_version(),
        "platform": platform.platform(),
        "packages": {name: importlib.metadata.version(name) for name in dependencies},
        "elapsed_seconds": time.monotonic() - started,
        "configuration_sha256": {
            path.name: hashlib.sha256(path.read_bytes()).hexdigest()
            for path in sorted((project_root() / "configs").glob("*.toml"))
        },
        "input_manifest_sha256": hashlib.sha256(input_manifest_path().read_bytes()).hexdigest(),
        "source_sha256": {
            str(path.relative_to(project_root())): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in sorted((project_root() / "src").rglob("*.py"))
        },
    }
    (artifact_dir() / "run_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")


def release_archive(destination: Path | None = None) -> Path:
    """Archive software, bundled input ZIPs and supplied bottom metadata."""
    root = project_root()
    destination = destination or root / "dist/FAROX25_FSC_analysis_v1.0.zip"
    destination.parent.mkdir(parents=True, exist_ok=True)
    excluded = {".git", ".venv", "__pycache__", ".pytest_cache", ".ruff_cache", "outputs", "dist"}
    with ZipFile(destination, "w", ZIP_DEFLATED) as archive:
        for path in sorted(root.rglob("*")):
            relative = path.relative_to(root)
            if (
                any(part in excluded for part in relative.parts)
                or path.is_symlink()
                or not path.is_file()
            ):
                continue
            if path.name.startswith(".env") or path.name == ".DS_Store":
                continue
            if (
                relative.parts[0] == "data"
                and "BathymetryPositions" not in relative.parts
                and relative.as_posix()
                not in {
                    "data/README.md",
                    "data/LICENSE.md",
                    "data/FAROX25_eNATL60_reproduction_v1.0.zip",
                    "data/FAROX25_DUACS_reproduction_v1.0.zip",
                    "data/FAROX25_GEBCO_reproduction_v1.0.zip",
                    "data/FAROX25_coastline_reproduction_v1.0.zip",
                }
            ):
                continue
            if relative.parts[:2] == ("reference", "figures"):
                continue
            archive.write(path, relative)
    print(destination)
    return destination


def main() -> None:
    from .manuscript.registry import FIGURE_TARGETS

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "target",
        nargs="?",
        default="all",
        choices=("all", "numbers", "verify", "preflight", "release", *FIGURE_TARGETS),
    )
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument(
        "--diagnostics",
        action="store_true",
        help="Also export supporting figures and calculation tables under outputs/diagnostics.",
    )
    args = parser.parse_args()
    os.environ["FAROX_DIAGNOSTICS"] = "1" if args.diagnostics else "0"
    started = time.monotonic()
    if args.target == "release":
        validate_inputs()
        release_archive()
        return
    if args.target == "preflight":
        print(json.dumps(validate_inputs(), indent=2))
        return
    if args.target == "verify":
        raise SystemExit(0 if verify()["ok"] else 1)
    if not args.worker:
        validate_inputs()
    if args.target == "all":
        for target in (*FIGURE_TARGETS, "numbers"):
            print(f"Building {target}", flush=True)
            subprocess.run(
                [sys.executable, "-m", __name__, target, "--worker"]
                + (["--diagnostics"] if args.diagnostics else []),
                check=True,
                env={**os.environ, "MPLBACKEND": "Agg"},
            )
        write_provenance(started)
        raise SystemExit(0 if verify()["ok"] else 1)
    build(args.target)


if __name__ == "__main__":
    main()
