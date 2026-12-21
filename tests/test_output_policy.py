from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from farox25_analysis.paths import manuscript_figure_path, table_path
from farox25_analysis.plotting import save_figure
from farox25_analysis.report import write_manuscript_tables
from farox25_analysis.tables import save_table


def test_default_build_does_not_render_or_write_diagnostic_figures(tmp_path, monkeypatch) -> None:
    monkeypatch.setenv("FAROX_OUTPUT_DIR", str(tmp_path))
    monkeypatch.setenv("FAROX_BUILD_TARGET", "fig01")
    monkeypatch.setenv("FAROX_BUILD_PANEL", "panel.png")
    monkeypatch.setenv("FAROX_DIAGNOSTICS", "0")
    figure = plt.figure()
    calls = []
    monkeypatch.setattr(figure, "savefig", lambda *args, **kwargs: calls.append(args))
    save_figure("unused_diagnostic", figure)
    assert calls == []
    assert not (tmp_path / "diagnostics").exists()
    save_figure("panel", figure)
    assert len(calls) == 1
    assert calls[0][0] == tmp_path / ".work/figures/panel.png"
    assert manuscript_figure_path("fig01.png") == tmp_path / "figures/fig01.png"
    plt.close(figure)


def test_diagnostic_figures_require_explicit_opt_in(tmp_path, monkeypatch) -> None:
    monkeypatch.setenv("FAROX_OUTPUT_DIR", str(tmp_path))
    monkeypatch.setenv("FAROX_BUILD_TARGET", "numbers")
    monkeypatch.delenv("FAROX_BUILD_PANEL", raising=False)
    monkeypatch.setenv("FAROX_DIAGNOSTICS", "1")
    figure = plt.figure()
    path = save_figure("diagnostic", figure, dpi=30)
    assert path == tmp_path / "diagnostics/figures/diagnostic.png"
    assert path.is_file()
    plt.close(figure)


def test_calculation_tables_are_limited_to_required_dependencies(tmp_path, monkeypatch) -> None:
    monkeypatch.setenv("FAROX_OUTPUT_DIR", str(tmp_path))
    monkeypatch.setenv("FAROX_BUILD_TARGET", "numbers")
    monkeypatch.setenv("FAROX_DIAGNOSTICS", "0")
    values = pd.DataFrame({"value": [1]})
    assert not save_table(values, "unused_diagnostic").exists()
    assert save_table(values, "observed_volume_budget").is_file()
    monkeypatch.setenv("FAROX_DIAGNOSTICS", "1")
    assert save_table(values, "unused_diagnostic").is_file()


def test_final_budget_table_contains_only_manuscript_rows_and_columns(
    tmp_path, monkeypatch
) -> None:
    monkeypatch.setenv("FAROX_OUTPUT_DIR", str(tmp_path))
    source = pd.DataFrame(
        {
            "area": [
                "FSC_North → FSC_NF",
                "FSC_NF → FSC_Center",
                "FSC_Center → FSC_South",
                "Total",
            ],
            "Qbox_Sv": [0.42, 0.12, 0.29, 0.82],
            "deltaQ_sigma_Sv": [0.81, 0.57, 0.37, 0.61],
            "dVdt_window_Sv": [0.28, 0.11, -0.11, 0.44],
            "dVdt_window_1sigma_Sv": [0.08, 0.08, 0.08, 0.09],
            "Q_residual_Sv": [-0.14, -0.01, -0.39, -0.38],
            "Q_residual_sigma_Sv": [0.81, 0.57, 0.38, 0.62],
            "internal_only": [1, 2, 3, 4],
        }
    )
    source.to_csv(table_path("observed_volume_budget.csv"), index=False)
    write_manuscript_tables()
    output = tmp_path / "tables"
    assert {path.name for path in output.iterdir()} == {
        "table01_observed_volume_budget.csv",
        "table01_observed_volume_budget.tex",
    }
    result = pd.read_csv(output / "table01_observed_volume_budget.csv")
    assert result.shape == (4, 7)
    assert "internal_only" not in result
    assert result.iloc[-1]["storage_tendency_Sv"] == 0.44
