from __future__ import annotations

import json

import pandas as pd
import pytest

from farox25_analysis.paths import table_path
from farox25_analysis.report import evaluate, write_number_audit
from farox25_analysis.reproduce import validate_inputs, verify_figures


def test_released_inputs_are_intact() -> None:
    report = validate_inputs()
    assert report["input_files"] > 0


def test_missing_or_modified_input_is_rejected(tmp_path, monkeypatch) -> None:
    monkeypatch.setenv("FAROX_PROJECT_ROOT", str(tmp_path))
    reference = tmp_path / "reference"
    reference.mkdir()
    (reference / "inputs.json").write_text(
        json.dumps({"files": [{"path": "measurement.csv", "sha256": "invalid"}], "total_bytes": 1})
    )
    with pytest.raises(RuntimeError, match="missing: measurement.csv"):
        validate_inputs()
    (tmp_path / "measurement.csv").write_text("changed")
    with pytest.raises(RuntimeError, match="checksum differs"):
        validate_inputs()


def test_optional_reference_can_be_absent_but_must_match_if_present(tmp_path, monkeypatch) -> None:
    monkeypatch.setenv("FAROX_PROJECT_ROOT", str(tmp_path))
    reference = tmp_path / "reference"
    reference.mkdir()
    image = reference / "figures/example.png"
    (reference / "inputs.json").write_text(
        json.dumps(
            {
                "files": [
                    {"path": "reference/figures/example.png", "sha256": "invalid", "optional": True}
                ]
            }
        )
    )
    report = validate_inputs()
    assert report["input_files"] == 0
    assert report["optional_missing"] == ["reference/figures/example.png"]
    image.parent.mkdir()
    image.write_bytes(b"incorrect reference")
    with pytest.raises(RuntimeError, match="checksum differs"):
        validate_inputs()


def test_missing_reference_is_distinguished_from_missing_output(tmp_path, monkeypatch) -> None:
    from farox25_analysis.manuscript.registry import FIGURE_TARGETS
    from farox25_analysis.paths import artifact_dir

    monkeypatch.setenv("FAROX_PROJECT_ROOT", str(tmp_path))
    monkeypatch.delenv("FAROX_OUTPUT_DIR", raising=False)
    figures = artifact_dir() / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    first = next(iter(FIGURE_TARGETS.values()))
    (figures / first.filename).write_bytes(b"not opened without a reference")
    rows = verify_figures()
    assert rows[0]["status"] == "reference_unavailable"
    assert all(row["status"] == "missing" for row in rows[1:])


def test_numeric_audit_uses_regenerated_values_and_declared_rounding(tmp_path, monkeypatch) -> None:
    monkeypatch.setenv("FAROX_PROJECT_ROOT", str(tmp_path))
    monkeypatch.delenv("FAROX_OUTPUT_DIR", raising=False)
    reference = tmp_path / "reference"
    reference.mkdir()
    output = table_path("calculated.csv").parent
    pd.DataFrame({"region": ["north", "south"], "value": [0.82404, 0.3]}).to_csv(
        output / "calculated.csv", index=False
    )
    selector = {"table": "calculated.csv", "column": "value", "where": {"region": "north"}}
    (reference / "number_checks.json").write_text(
        json.dumps(
            [
                {
                    "id": "convergence",
                    "source": selector,
                    "location": "Results",
                    "expected": "0.82",
                    "format": ".2f",
                }
            ]
        )
    )
    assert write_number_audit()["mismatch_count"] == 0
    pd.DataFrame({"region": ["north"], "value": [0.9]}).to_csv(
        output / "calculated.csv", index=False
    )
    assert write_number_audit()["mismatch_count"] == 1
    assert evaluate({"ratio": [selector, selector], "offset": -1, "scale": 100}) == 0


def test_ambiguous_number_selector_is_rejected(tmp_path, monkeypatch) -> None:
    monkeypatch.setenv("FAROX_OUTPUT_DIR", str(tmp_path))
    pd.DataFrame({"value": [1, 2]}).to_csv(table_path("values.csv"), index=False)
    with pytest.raises(ValueError, match="Expected one row"):
        evaluate({"table": "values.csv", "column": "value"})
