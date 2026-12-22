"""Plot the cached eNATL60 dense-layer boundary flux and storage tendency."""

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from farox25_analysis.plotting import save_all_figures


time = pd.to_datetime(all_dates)
inflow = np.asarray(T_AB + T_AC + T_BD, float)
outflow = np.asarray(T_CD, float)
net_flux = np.asarray(Qnet, float)
volume_tendency = np.asarray(dVdt, float)
valid = np.isfinite(net_flux) & np.isfinite(volume_tendency)
correlation = float(np.corrcoef(net_flux[valid], volume_tendency[valid])[0, 1])

proxy_panel_available = duacs_proxy_available
if proxy_panel_available:
    figure, (axis, proxy_axis) = plt.subplots(
        2,
        1,
        figsize=(13.5, 9.0),
        sharex=True,
        constrained_layout=True,
    )
else:
    figure, axis = plt.subplots(figsize=(13.5, 5.6), constrained_layout=True)
    proxy_axis = None
axis.plot(
    time,
    inflow,
    color="#56b4e9",
    linewidth=0.65,
    alpha=0.65,
    label=rf"Combined inflow (mean {np.nanmean(inflow):+.2f} Sv)",
)
axis.plot(
    time,
    outflow,
    color="#e69f00",
    linewidth=0.65,
    alpha=0.65,
    label=rf"Downstream outflow (mean {np.nanmean(outflow):+.2f} Sv)",
)
axis.plot(
    time,
    net_flux,
    color="#222222",
    linewidth=1.0,
    label=rf"$Q_{{\rm net}}$ (mean {np.nanmean(net_flux[valid]):+.3f} Sv)",
)
axis.plot(
    time,
    volume_tendency,
    color="#d55e00",
    linewidth=1.15,
    linestyle="--",
    label=(
        rf"$\mathrm{{d}}V/\mathrm{{d}}t$ "
        rf"(mean {np.nanmean(volume_tendency[valid]):+.3f} Sv)"
    ),
)
axis.axhline(0, color="0.45", linewidth=0.8, linestyle="--")
axis.set_ylabel("Dense-layer transport or storage tendency (Sv)")
if proxy_axis is None:
    axis.set_xlabel("Date")
axis.set_title(
    rf"eNATL60 dense-layer budget ($\sigma_0 \geq {SIGMA_THRESH:.3f}$ kg m$^{{-3}}$)",
    loc="left",
    fontsize=13,
    fontweight="bold",
)
axis.legend(loc="upper right", ncols=2, framealpha=0.95, fontsize=9)
axis.grid(alpha=0.25, linestyle=":")
axis.xaxis.set_major_locator(mdates.MonthLocator(interval=2))
axis.xaxis.set_major_formatter(mdates.DateFormatter("%b\n%Y"))
axis.text(
    0.01,
    0.035,
    rf"Boundary flux is positive into the polygon; "
    rf"corr($Q_{{\rm net}}$, $\mathrm{{d}}V/\mathrm{{d}}t$) = {correlation:.2f}",
    transform=axis.transAxes,
    color="0.25",
    fontsize=9,
    bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.78},
)
axis.text(
    -0.035,
    1.025,
    "a",
    transform=axis.transAxes,
    ha="center",
    va="center",
    fontsize=14,
    fontweight="bold",
    clip_on=False,
)

if proxy_axis is not None:
    duacs_tendency = duacs_proxy_daily["duacs_volume_tendency_Sv"].to_numpy(float)
    proxy_axis.plot(
        time,
        volume_tendency,
        color="#d55e00",
        linewidth=0.9,
        alpha=0.85,
        label=r"True model daily $\mathrm{d}V/\mathrm{d}t$",
    )
    proxy_axis.plot(
        duacs_dates,
        duacs_tendency,
        color="#009e73",
        linewidth=0.9,
        alpha=0.85,
        label=r"DUACS-ADT daily proxy $\mathrm{d}V/\mathrm{d}t$",
    )
    proxy_axis.axhline(0, color="0.45", linewidth=0.8, linestyle="--")
    proxy_axis.set_ylabel("Storage tendency (Sv)")
    proxy_axis.set_xlabel("Date")
    proxy_axis.set_title(
        "Daily true-model and DUACS-ADT dense-volume tendency",
        loc="left",
    )
    proxy_axis.legend(loc="upper right", frameon=False, ncol=2, fontsize=8.5)
    proxy_axis.grid(alpha=0.25, linestyle=":")
    proxy_axis.xaxis.set_major_locator(mdates.MonthLocator(interval=2))
    proxy_axis.xaxis.set_major_formatter(mdates.DateFormatter("%b\n%Y"))
    proxy_axis.text(
        -0.035,
        1.025,
        "b",
        transform=proxy_axis.transAxes,
        ha="center",
        va="center",
        fontsize=14,
        fontweight="bold",
        clip_on=False,
    )

# Keep two-month labels and mark every intervening calendar month on both panels.
for time_axis in (axis, proxy_axis):
    if time_axis is not None:
        time_axis.xaxis.set_minor_locator(mdates.MonthLocator())
        time_axis.tick_params(axis="x", which="minor", length=3.5, width=0.7)
        time_axis.grid(axis="x", which="minor", alpha=0.12, linestyle=":")

save_all_figures("enatl60_dense_layer_budget_timeseries")
plt.close(figure)
