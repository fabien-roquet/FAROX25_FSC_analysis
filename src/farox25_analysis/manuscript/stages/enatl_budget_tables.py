"""Export eNATL60 dense-layer budget tables from the calibrated cache."""

import numpy as np
import pandas as pd

from farox25_analysis.tables import save_table


# --- Summary statistics ---
def stats(x):
    return {
        "mean": np.nanmean(x),
        "std": np.nanstd(x),
        "min": np.nanmin(x),
        "max": np.nanmax(x),
        "median": np.nanmedian(x),
        "n": int(np.sum(~np.isnan(x))),
    }


budget_valid = np.isfinite(Qnet) & np.isfinite(dVdt) & np.isfinite(Residual)
qnet_budget = np.where(budget_valid, Qnet, np.nan)
dvdt_budget = np.where(budget_valid, dVdt, np.nan)
residual_budget = np.where(budget_valid, Residual, np.nan)

rows = {
    "T_AB  (NE end-cap)": stats(T_AB),
    "T_BD  (NW flank)": stats(T_BD),
    "T_CD  (SW end-cap)": stats(T_CD),
    "T_AC  (SE flank)": stats(T_AC),
    "Q_net   (Σ edges)": stats(qnet_budget),
    "dV/dt  (centered)": stats(dvdt_budget),
    "Q_resid (dV/dt - Qnet)": stats(residual_budget),
}

df = pd.DataFrame(rows).T
df = df[["mean", "std", "median", "min", "max", "n"]]
save_table(df.rename_axis("diagnostic").reset_index(), "enatl60_budget_summary")
save_table(
    pd.DataFrame(
        {
            "date": pd.to_datetime(all_dates),
            "dense_volume_m3": V,
            "inflow_Sv": T_AB + T_AC + T_BD,
            "outflow_Sv": T_CD,
            "net_boundary_flux_Sv": Qnet,
            "volume_tendency_Sv": dVdt,
            "budget_residual_Sv": Residual,
        }
    ),
    "enatl60_budget_daily",
)

# A centered difference of daily-mean volume and a daily-mean boundary flux do
# not have identical temporal response. Keep the native daily calculation as
# the primary result, and quantify two explicitly labelled collocation
# sensitivities without replacing or smoothing the cached model fields.
qnet_three_day = np.full_like(Qnet, np.nan)
qnet_three_day[1:-1] = (Qnet[:-2] + Qnet[1:-1] + Qnet[2:]) / 3.0
qnet_trapezoidal = np.full_like(Qnet, np.nan)
qnet_trapezoidal[1:-1] = (Qnet[:-2] + 2.0 * Qnet[1:-1] + Qnet[2:]) / 4.0


def _collocation_diagnostic(name, flux, description):
    valid = np.isfinite(dVdt) & np.isfinite(flux)
    difference = dVdt[valid] - flux[valid]
    return {
        "scheme": name,
        "description": description,
        "sample_size": int(np.count_nonzero(valid)),
        "qnet_standard_deviation_Sv": float(np.std(flux[valid])),
        "dvdt_standard_deviation_Sv": float(np.std(dVdt[valid])),
        "residual_mean_Sv": float(np.mean(difference)),
        "residual_standard_deviation_Sv": float(np.std(difference)),
        "residual_rmse_Sv": float(np.sqrt(np.mean(difference**2))),
        "qnet_dvdt_correlation": float(np.corrcoef(flux[valid], dVdt[valid])[0, 1]),
    }


budget_discretization_diagnostics = pd.DataFrame(
    [
        _collocation_diagnostic(
            "native_daily",
            Qnet,
            "Unfiltered daily-mean Qnet compared with centered two-day dV/dt",
        ),
        _collocation_diagnostic(
            "centered_three_day_mean",
            qnet_three_day,
            "Three-day boxcar sensitivity for temporal collocation only",
        ),
        _collocation_diagnostic(
            "centered_trapezoidal",
            qnet_trapezoidal,
            "1/4, 1/2, 1/4 sensitivity matching the centered derivative response",
        ),
    ]
)
save_table(
    budget_discretization_diagnostics,
    "enatl60_budget_temporal_discretization_diagnostics",
)

# --- Format and print table ---
fmt = {c: "{:+.4f}".format for c in ["mean", "std", "median", "min", "max"]}
fmt["n"] = "{:.0f}".format

print("\n" + "=" * 78)
print(
    f"  TRANSPORT SUMMARY  ({START_DATE.isoformat()} → {END_DATE.isoformat()}; "
    f"calibrated sigma0 >= {SIGMA_THRESH:.3f} kg m-3)"
)
print(f"  Sign convention: positive = INTO polygon (native C-grid signed)")
print(f"  Units: Sv (1 Sv = 1e6 m^3/s)")
print("=" * 78)
print(df.to_string(formatters=fmt))
print("=" * 78)

# --- Closure check ---
edge_sum_mean = np.nanmean((T_AB + T_BD + T_CD + T_AC)[budget_valid])
qnet_mean = np.nanmean(qnet_budget)
print(
    f"\n  Closure check: mean(Σ T_edge) = {edge_sum_mean:+.6f} Sv  |  "
    f"mean(Q_net) = {qnet_mean:+.6f} Sv  |  "
    f"diff = {edge_sum_mean - qnet_mean:+.2e} Sv"
)

resid_mean = np.nanmean(residual_budget)
print(
    f"  Budget residual: mean(dV/dt - Q_net) = {resid_mean:+.6f} Sv  "
    f"(unresolved model budget term)"
)


