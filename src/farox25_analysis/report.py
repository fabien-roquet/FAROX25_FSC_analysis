"""Audit fresh calculations against v4 and separately declared analysis revisions."""

from __future__ import annotations

import json
import math
from datetime import date
from typing import Any

import numpy as np
import pandas as pd

from .config import load_config
from .paths import artifact_dir, manuscript_table_path, project_root, table_path
from .revision import analysis_revision


def write_manuscript_tables() -> None:
    """Export only the two tables appearing in v4, with full-precision CSVs."""
    budget_path = table_path("observed_volume_budget.csv")
    if budget_path.is_file():
        budget = pd.read_csv(budget_path)
        labels = {
            "FSC_North → FSC_NF": "Northern reach",
            "FSC_NF → FSC_Center": "Central reach",
            "FSC_Center → FSC_South": "Southern reach",
            "Total": "FSC North–FSC South",
        }
        columns = {
            "Qbox_Sv": "transport_convergence_Sv",
            "deltaQ_sigma_Sv": "transport_convergence_1sigma_Sv",
            "dVdt_window_Sv": "storage_tendency_Sv",
            "dVdt_window_1sigma_Sv": "storage_tendency_1sigma_Sv",
            "Q_residual_Sv": "residual_Sv",
            "Q_residual_sigma_Sv": "residual_1sigma_Sv",
        }
        budget = budget.set_index("area").loc[list(labels), list(columns)]
        budget.insert(0, "control_volume", list(labels.values()))
        budget.rename(columns=columns).to_csv(
            manuscript_table_path("table01_observed_volume_budget.csv"), index=False
        )
        lines = []
        for _, row in budget.iterrows():
            label = row["control_volume"].replace("–", "--")
            lines.append(
                f"{label} & ${row['Qbox_Sv']:+.2f}\\pm{row['deltaQ_sigma_Sv']:.2f}$ & "
                f"${row['dVdt_window_Sv']:+.2f}\\pm{row['dVdt_window_1sigma_Sv']:.2f}$ & "
                f"${row['Q_residual_Sv']:+.2f}\\pm{row['Q_residual_sigma_Sv']:.2f}$ \\\\"
            )
        manuscript_table_path("table01_observed_volume_budget.tex").write_text(
            "\n".join([*lines, r"\bottomrule"]) + "\n"
        )

    metrics_path = table_path("phase4_model_observation_field_metrics.csv")
    interfaces_path = table_path("phase4_interface_comparison.csv")
    transport_path = table_path("phase4_transport_distribution_comparison.csv")
    if all(path.is_file() for path in (metrics_path, interfaces_path, transport_path)):
        metrics = pd.read_csv(metrics_path)
        annual = metrics.loc[metrics["model_period"].eq("annual")]
        density = annual.loc[annual["variable"].eq("sigma0")].set_index("section_id")
        velocity = annual.loc[annual["variable"].eq("normal_velocity")].set_index("section_id")
        interfaces = pd.read_csv(interfaces_path)
        interfaces = interfaces.loc[interfaces["model_period"].eq("annual")].set_index("section_id")
        transports = pd.read_csv(transport_path)
        transports = transports.loc[
            transports["layer"].eq("dense") & transports["component"].eq("net_transport_sv")
        ].set_index(["section_id", "model_period"])
        rows = []
        for section_id, interface in interfaces.iterrows():
            row = {
                "section": interface["section"],
                "density_bias_kg_m3": density.loc[section_id, "bias"],
                "observed_interface_depth_m": interface["observed_interface_depth_median_m"],
                "model_interface_depth_m": interface["model_interface_depth_median_m"],
                "velocity_correlation": velocity.loc[section_id, "correlation"],
                "velocity_rmse_cm_s": velocity.loc[section_id, "rmse"],
                "observed_dense_transport_Sv": transports.loc[
                    (section_id, "annual"), "observed_value"
                ],
            }
            for period in ("annual", "july"):
                for summary in ("median", "p10", "p90"):
                    row[f"model_{period}_transport_{summary}_Sv"] = transports.loc[
                        (section_id, period), f"model_{summary}"
                    ]
            rows.append(row)
        pd.DataFrame(rows).to_csv(
            manuscript_table_path("table02_model_observation_comparison.csv"), index=False
        )
        lines = []
        for row in rows:
            lines.append(
                f"{row['section']} & {row['density_bias_kg_m3']:+.2f} & "
                f"{row['observed_interface_depth_m']:.0f}/{row['model_interface_depth_m']:.0f} & "
                f"{row['velocity_correlation']:.2f} & {row['velocity_rmse_cm_s']:.1f} & "
                f"{row['observed_dense_transport_Sv']:+.2f} & "
                f"{row['model_annual_transport_median_Sv']:+.2f} "
                f"[{row['model_annual_transport_p10_Sv']:+.2f}, "
                f"{row['model_annual_transport_p90_Sv']:+.2f}] & "
                f"{row['model_july_transport_median_Sv']:+.2f} "
                f"[{row['model_july_transport_p10_Sv']:+.2f}, "
                f"{row['model_july_transport_p90_Sv']:+.2f}] \\\\"
            )
        manuscript_table_path("table02_model_observation_comparison.tex").write_text(
            "\n".join([*lines, r"\bottomrule"]) + "\n"
        )


def evaluate(spec: dict[str, Any]) -> float:
    """Evaluate a declared CSV/config selector without evaluating Python text."""
    if "ratio" in spec:
        numerator, denominator = spec["ratio"]
        value = evaluate(numerator) / evaluate(denominator)
    elif "difference" in spec:
        left, right = spec["difference"]
        value = evaluate(left) - evaluate(right)
    elif "config" in spec:
        value = load_config(spec["config"])
        for key in spec["keys"]:
            value = value[key]
        value = float(value)
    elif "occupation_span" in spec:
        dates = load_config("observations")["cruise"]["section_dates"]
        value = (
            max(date.fromisoformat(day) for days in dates.values() for day in days)
            - min(date.fromisoformat(day) for days in dates.values() for day in days)
        ).days
    else:
        frame = pd.read_csv(table_path(spec["table"]))
        for column, expected in spec.get("where", {}).items():
            frame = frame.loc[frame[column].eq(expected)]
        operation = spec.get("operation", "single")
        if operation == "row_count":
            value = len(frame)
        elif operation == "correlation":
            columns = spec["columns"]
            values = frame[columns].dropna().to_numpy(float)
            value = float(np.corrcoef(values.T)[0, 1])
        else:
            values = pd.to_numeric(frame[spec["column"]], errors="raise")
            if operation == "single":
                if len(values) != 1:
                    raise ValueError(f"Expected one row; got {len(values)} for {spec}")
                value = float(values.iloc[0])
            elif operation in ("min", "max", "mean", "sum", "median"):
                value = float(getattr(values, operation)())
            else:
                raise ValueError(f"Unsupported reduction: {operation}")
    value = float(value)
    if spec.get("absolute", False):
        value = abs(value)
    return (value + float(spec.get("offset", 0))) * float(spec.get("scale", 1))


def write_number_audit() -> dict:
    checks = json.loads((project_root() / "reference/number_checks.json").read_text())
    v4_count = len(checks)
    revision = analysis_revision()
    overrides = revision.get("number_expectation_overrides", {})
    unknown = set(overrides) - {check["id"] for check in checks}
    if unknown:
        raise ValueError(f"Revision overrides unknown quantities: {sorted(unknown)}")
    checks += revision.get("additional_number_checks", [])
    if len({check["id"] for check in checks}) != len(checks):
        raise ValueError("Numerical checks must have unique IDs")
    rows = []
    for index, check in enumerate(checks):
        v4_value = check["expected"] if index < v4_count else ""
        expected = overrides.get(check["id"], check["expected"])
        error = ""
        try:
            value = evaluate(check["source"])
            rendered = format(value, check["format"])
            equal = math.isfinite(value) and rendered == expected
        except (KeyError, ValueError, FileNotFoundError, ZeroDivisionError) as exc:
            value, rendered, equal, error = float("nan"), "", False, str(exc)
        rows.append(
            {
                "quantity": check["id"],
                "manuscript_location": check["location"],
                "value": value,
                "display_value": rendered,
                "v4_value": v4_value,
                "expected_value": expected,
                "status": "match" if equal else "mismatch",
                "v4_status": (
                    "not_in_v4" if index >= v4_count
                    else "match" if rendered == v4_value and not error else "changed"
                ),
                "source": json.dumps(check["source"], sort_keys=True),
                "error": error,
            }
        )
    audit = pd.DataFrame.from_records(rows)
    checks_dir = artifact_dir() / "checks"
    checks_dir.mkdir(parents=True, exist_ok=True)
    audit.to_csv(checks_dir / "numbers.csv", index=False)
    revisions = audit.loc[audit.v4_status.eq("changed")]
    revisions.to_csv(checks_dir / "manuscript_revisions.csv", index=False)
    audit[["quantity", "value", "display_value", "manuscript_location", "source"]].to_csv(
        manuscript_table_path("manuscript_statistics.csv"), index=False
    )
    write_manuscript_tables()
    failures = audit.loc[
        audit["status"].eq("mismatch"), ["quantity", "value", "display_value", "v4_value", "error"]
    ]
    if not failures.empty:
        print(failures.to_string(index=False))
    return {
        "check_count": len(rows),
        "v4_check_count": v4_count,
        "v4_difference_count": len(revisions),
        "analysis_revision": revision.get("id"),
        "mismatch_count": len(failures),
        "mismatches": failures.to_dict("records"),
    }
