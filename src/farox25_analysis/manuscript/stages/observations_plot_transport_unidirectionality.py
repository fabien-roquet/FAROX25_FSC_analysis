"""Plot northward, southward, and net transport for the two density layers."""

import matplotlib.pyplot as plt
import numpy as np


section_names = transport_components["section"].tolist()
x = np.arange(len(transport_components))
direction_colors = {
    "northward": "#D55E00",
    "southward": "#0072B2",
    "net": "#333333",
}
direction_labels = {
    "northward": "Northward",
    "southward": "Southward",
    "net": "Net",
}


def _plot_layer_transport(axis, layer, title):
    width = 0.24
    offsets = {"northward": -width, "southward": 0.0, "net": width}
    for direction in ("northward", "southward", "net"):
        values = transport_components[f"{layer}_{direction}_Sv"].to_numpy(float)
        errors = transport_components[f"{layer}_{direction}_uncertainty_Sv"].to_numpy(float)
        bars = axis.bar(
            x + offsets[direction],
            values,
            width=width * 0.9,
            color=direction_colors[direction],
            label=direction_labels[direction],
            yerr=errors,
            error_kw={
                "elinewidth": 1.0,
                "capsize": 3,
                "capthick": 1.0,
                "ecolor": "0.2",
            },
            zorder=3,
        )
        if direction == "net":
            axis.bar_label(
                bars,
                labels=[f"{value:+.2f}" for value in values],
                padding=5,
                fontsize=8,
                color=direction_colors[direction],
            )
    axis.axhline(0, color="0.15", linewidth=0.9)
    axis.set_xticks(x, section_names)
    axis.set_ylabel("Volume transport (Sv)")
    axis.set_title(title, loc="left", fontweight="bold")
    axis.grid(axis="y", alpha=0.25, zorder=0)
    axis.set_axisbelow(True)


figure, axes = plt.subplots(2, 1, figsize=(9.2, 9.4), sharex=True, constrained_layout=True)
_plot_layer_transport(
    axes[0],
    "light",
    rf"(a) Light layer ($\sigma_0 < {SIG_THRESHOLD:.1f}$ kg m$^{{-3}}$)",
)
_plot_layer_transport(
    axes[1],
    "dense",
    rf"(b) Dense layer ($\sigma_0 \geq {SIG_THRESHOLD:.1f}$ kg m$^{{-3}}$)",
)
axes[1].tick_params(axis="x", labelrotation=12)
axes[0].legend(loc="upper right", ncol=3, frameon=False, fontsize=9)
save_all_figures("observed_directional_layer_transport")
plt.close(figure)
