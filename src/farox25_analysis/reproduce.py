"""Build and audit the eleven figures and numerical results in manuscript v4."""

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
    baseline_v4_enabled,
    diagnostics_enabled,
    project_root,
    released_input_path,
)
from .revision import analysis_revision


def input_manifest_path() -> Path:
    name = "reference/v4/inputs.json" if baseline_v4_enabled() else "reference/inputs.json"
    return project_root() / name


def validate_inputs() -> dict:
    """Check the immutable release inputs before any analysis starts."""
    manifest = json.loads(input_manifest_path().read_text())
    failures = []
    for record in manifest["files"]:
        path = released_input_path(record["path"])
        if not path.is_file():
            failures.append(f"missing: {record['path']}")
            continue
        with path.open("rb") as stream:
            actual = hashlib.file_digest(stream, "sha256").hexdigest()
        if actual != record["sha256"]:
            failures.append(f"checksum differs: {record['path']}")
    if failures:
        raise RuntimeError("Input validation failed:\n" + "\n".join(failures))
    return {"input_files": len(manifest["files"]), "input_bytes": manifest["total_bytes"]}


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

    overrides = analysis_revision().get("figure_reference_overrides", {})
    if set(overrides) - set(FIGURE_TARGETS):
        raise ValueError("Unknown figure in analysis revision")
    rows = []
    for key, recipe in FIGURE_TARGETS.items():
        reference = project_root() / "reference/figures" / recipe.filename
        generated = artifact_dir() / "figures" / recipe.filename
        if not generated.is_file():
            rows.append({"figure": key, "filename": recipe.filename, "status": "missing"})
            continue
        with Image.open(reference) as image:
            v4_pixels = np.asarray(image.convert("RGBA"))
        if key in overrides:
            reference = project_root() / overrides[key]
            with Image.open(reference) as image:
                expected = np.asarray(image.convert("RGBA"))
        else:
            expected = v4_pixels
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
                "v4_status": (
                    "identical_pixels" if np.array_equal(v4_pixels, actual)
                    else "rendering_difference"
                ),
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
        "manuscript": "FAROX25_FSC_v4",
        "analysis_revision": analysis_revision().get("id"),
        "numbers": audit,
        "figures": figures,
        "ok": audit["mismatch_count"] == 0
        and all(row["status"] == "identical_pixels" for row in figures),
    }
    output = artifact_dir() / "verification.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2) + "\n")
    print(f"Audit: {output}")
    print(f"Numbers: {audit['check_count']} checked, {audit['mismatch_count']} differ.")
    print(f"Changes relative to v4: {audit['v4_difference_count']} numerical values.")
    for row in figures:
        print(f"{row['figure']}: {row['status']}")
    return report


def write_provenance(started: float) -> None:
    dependencies = ("numpy", "scipy", "pandas", "matplotlib", "xarray", "gsw", "cartopy")
    provenance = {
        "manuscript": json.loads((project_root() / "reference/manuscript.json").read_text()),
        "analysis_revision": analysis_revision(),
        "baseline_v4": baseline_v4_enabled(),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "packages": {name: importlib.metadata.version(name) for name in dependencies},
        "elapsed_seconds": time.monotonic() - started,
        "configuration_sha256": {
            path.name: hashlib.sha256(path.read_bytes()).hexdigest()
            for path in sorted((project_root() / "configs").glob("*.toml"))
        },
        "input_manifest_sha256": hashlib.sha256(
            input_manifest_path().read_bytes()
        ).hexdigest(),
        "source_sha256": {
            str(path.relative_to(project_root())): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in sorted((project_root() / "src").rglob("*.py"))
        },
    }
    (artifact_dir() / "run_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")


def release_archive(destination: Path | None = None) -> Path:
    """Package code, verified inputs and references without environments or outputs."""
    root = project_root()
    destination = destination or root / "dist/FAROX25_FSC_analysis.zip"
    destination.parent.mkdir(parents=True, exist_ok=True)
    excluded = {".git", ".venv", "__pycache__", ".pytest_cache", ".ruff_cache", "outputs", "dist"}
    released_inputs = {
        record["path"]
        for record in json.loads((root / "reference/inputs.json").read_text())["files"]
    }
    with ZipFile(destination, "w", ZIP_DEFLATED) as archive:
        for path in sorted(root.rglob("*")):
            relative = path.relative_to(root)
            if (
                any(part in excluded for part in relative.parts)
                or path.is_symlink()
                or not path.is_file()
                or path.name == ".DS_Store"
                or path.name.startswith(".env")
            ):
                continue
            if relative.parts[0] == "data" and (
                relative.as_posix() not in released_inputs and path.suffix != ".md"
            ):
                continue
            archive.write(path, Path(root.name) / relative)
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
        "--baseline-v4", action="store_true",
        help="Rebuild the preserved original v4 inputs/methods in a separate output folder.",
    )
    parser.add_argument(
        "--diagnostics",
        action="store_true",
        help="Also export supporting figures and calculation tables under outputs/diagnostics.",
    )
    args = parser.parse_args()
    if args.baseline_v4:
        if args.target == "release":
            parser.error("release packages the current revision and its preserved v4 inputs")
        os.environ["FAROX_BASELINE_V4"] = "1"
        os.environ.setdefault("FAROX_OUTPUT_DIR", "outputs/baseline_v4")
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
