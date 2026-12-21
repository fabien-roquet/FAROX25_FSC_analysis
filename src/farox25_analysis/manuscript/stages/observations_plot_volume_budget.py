"""Plot the FAROX25 observational dense-water volume budget.

This stage consumes ``df_budget`` from ``observations_volume_budget``.  The
upstream table stores the signed section-to-section transport difference in
``deltaQ_Sv`` (negative for the observed downstream dense-water loss).  Here
we plot its negative, ``Qbox_Sv``, so positive values denote convergence, as
in the manuscript budget equation

    dV/dt = Delta Q + Q_res.
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

from farox25_analysis.paths import diagnostics_enabled, figure_path
from farox25_analysis.plotting import save_figure
from farox25_analysis.tables import save_table

required_columns = {
    "area",
    "Qbox_Sv",
    "deltaQ_sigma_Sv",
    "dVdt_window_Sv",
    "dVdt_window_1sigma_Sv",
    "dVdt_window_adt_1sigma_Sv",
    "dVdt_window_calibration_1sigma_Sv",
    "dVdt_method",
    "Q_residual_Sv",
    "Q_residual_sigma_Sv",
}
missing_columns = required_columns.difference(df_budget.columns)
if missing_columns:
    raise KeyError(
        "observed_volume_budget is missing Figure 8 inputs: "
        + ", ".join(sorted(missing_columns))
    )

area_order = [
    "FSC_North → FSC_NF",
    "FSC_NF → FSC_Center",
    "FSC_Center → FSC_South",
    "Total",
]
area_labels = {
    "FSC_North → FSC_NF": "FSC North–Nolsø–Flugga",
    "FSC_NF → FSC_Center": "Nolsø–Flugga–FSC Central",
    "FSC_Center → FSC_South": "FSC Central–FSC South",
    "Total": "FSC North–FSC South",
}

source = df_budget.set_index("area").reindex(area_order)
if source.index.has_duplicates or source[list(required_columns - {"area"})].isna().any().any():
    raise ValueError("Figure 8 requires one complete observational budget row per control volume.")

figure08_budget = pd.DataFrame(
    {
        "control_volume_id": area_order,
        "control_volume": [area_labels[name] for name in area_order],
        "transport_convergence_Sv": source["Qbox_Sv"].to_numpy(float),
        "transport_convergence_1sigma_Sv": source["deltaQ_sigma_Sv"].to_numpy(float),
        "ssh_storage_tendency_Sv": source["dVdt_window_Sv"].to_numpy(float),
        "ssh_storage_tendency_1sigma_Sv": source[
            "dVdt_window_1sigma_Sv"
        ].to_numpy(float),
        "ssh_storage_tendency_adt_1sigma_Sv": source[
            "dVdt_window_adt_1sigma_Sv"
        ].to_numpy(float),
        "ssh_storage_tendency_calibration_1sigma_Sv": source[
            "dVdt_window_calibration_1sigma_Sv"
        ].to_numpy(float),
    }
)
figure08_budget["budget_residual_Sv"] = source["Q_residual_Sv"].to_numpy(float)
figure08_budget["budget_residual_1sigma_Sv"] = source[
    "Q_residual_sigma_Sv"
].to_numpy(float)
figure08_budget["storage_tendency_method"] = source["dVdt_method"].to_numpy()
figure08_budget["regression_sampling"] = "native_casts"
figure08_budget["bootstrap_block_size_casts"] = CAST_BLOCK_SIZE
figure08_budget["bootstrap_replicates"] = BOOTSTRAP_REPLICATES
if not np.allclose(
    figure08_budget["budget_residual_Sv"],
    figure08_budget["ssh_storage_tendency_Sv"]
    - figure08_budget["transport_convergence_Sv"],
):
    raise ValueError("Figure 8 residual is inconsistent with dV/dt - convergence.")
save_table(figure08_budget, "observed_volume_budget_figure08")

# Geographic order from north to south, with extra spacing before the complete
# North–South control volume.
y = np.array([3.2, 2.2, 1.2, -0.2])
y_offset = 0.10
convergence_color = "#0072B2"  # Okabe–Ito blue
storage_color = "#D55E00"      # Okabe–Ito vermillion

fig, ax = plt.subplots(figsize=(8.4, 4.5), dpi=300)

for index, row in figure08_budget.iterrows():
    is_total = row["control_volume_id"] == "Total"
    marker_size = 7.5 if is_total else 6.5
    error_lw = 1.65 if is_total else 1.35
    cap_size = 3.5
    yc = y[index] + y_offset
    ys = y[index] - y_offset

    # A quiet connector exposes the nominal residual without presenting it as
    # an independently observed third term.
    ax.plot(
        [row["transport_convergence_Sv"], row["ssh_storage_tendency_Sv"]],
        [yc, ys],
        color="0.68",
        linewidth=1.0 if is_total else 0.8,
        zorder=1,
    )
    ax.errorbar(
        row["transport_convergence_Sv"],
        yc,
        xerr=row["transport_convergence_1sigma_Sv"],
        fmt="o",
        markersize=marker_size,
        markerfacecolor=convergence_color,
        markeredgecolor="white",
        markeredgewidth=0.65,
        color=convergence_color,
        elinewidth=error_lw,
        capsize=cap_size,
        capthick=error_lw,
        zorder=3,
    )
    ax.errorbar(
        row["ssh_storage_tendency_Sv"],
        ys,
        xerr=row["ssh_storage_tendency_1sigma_Sv"],
        fmt="D",
        markersize=marker_size,
        markerfacecolor=storage_color,
        markeredgecolor="white",
        markeredgewidth=0.65,
        color=storage_color,
        elinewidth=error_lw,
        capsize=cap_size,
        capthick=error_lw,
        zorder=2,
    )

ax.axvline(0.0, color="0.2", linewidth=0.8, zorder=0)
ax.axhline(0.50, color="0.75", linewidth=0.8, zorder=0)
ax.set_xlim(-0.6, 1.6)
ax.set_ylim(-0.75, 3.75)
ax.set_xticks(np.arange(-0.5, 1.6, 0.5))
ax.set_yticks(y)
ax.set_yticklabels(figure08_budget["control_volume"])
ax.set_xlabel("Volume transport or tendency (Sv)")
ax.tick_params(axis="y", length=0, pad=8)
ax.grid(axis="x", color="0.88", linewidth=0.65)
ax.set_axisbelow(True)
ax.spines[["top", "right", "left"]].set_visible(False)
ax.spines["bottom"].set_color("0.35")
ax.get_yticklabels()[-1].set_fontweight("bold")

legend_handles = [
    Line2D(
        [0], [0], marker="o", linestyle="none", markersize=7,
        markerfacecolor=convergence_color, markeredgecolor="white",
        color=convergence_color, label="Observed transport convergence",
    ),
    Line2D(
        [0], [0], marker="D", linestyle="none", markersize=7,
        markerfacecolor=storage_color, markeredgecolor="white",
        color=storage_color, label="SSH-derived storage tendency",
    ),
]
ax.legend(
    handles=legend_handles,
    loc="lower center",
    bbox_to_anchor=(0.5, 1.015),
    ncol=2,
    frameon=False,
    columnspacing=2.0,
    handletextpad=0.55,
)

fig.subplots_adjust(left=0.31, right=0.98, bottom=0.16, top=0.86)
if diagnostics_enabled():
    pdf_path = figure_path("observed_dense_water_volume_budget.pdf")
    fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.03)
    print(f"Saved figure: {pdf_path}")
save_figure("observed_dense_water_volume_budget", fig)
plt.close(fig)
