"""Compute the FAROX25 observational dense-water volume budget."""

import numpy as np
import pandas as pd

from farox25_analysis.ssh_uncertainty import covariance_aware_window_tendency

# One linear tendency is estimated over each occupation window. The covariance
# combines temporally coherent native-cast block-bootstrap calibration draws
# with the diagonal DUACS formal mapping-error contribution.
window_dVdt_mean = {}
window_dVdt_sigma = {}
window_dVdt_alt_sigma = {}
window_dVdt_calibration_sigma = {}
window_dVdt_p16 = {}
window_dVdt_p84 = {}
window_sample_count = {}
all_names_incl_total = list(area_names) + ["Total"]

t0_tot = min(t for t, _ in area_sample_window.values())
t1_tot = max(t for _, t in area_sample_window.values())

for name in all_names_incl_total:
    if name == "Total":
        t0, t1 = t0_tot, t1_tot
        volume = V_total
        bootstrap_volume = V_bootstrap_total
        alt_sigma = SigV_alt_total
    else:
        t0, t1 = area_sample_window[name]
        volume = V_area[name]
        bootstrap_volume = V_bootstrap_area[name]
        alt_sigma = SigV_alt_area[name]

    mask_time = (time_vec >= t0) & (time_vec <= t1)
    valid = mask_time & np.isfinite(volume) & np.isfinite(alt_sigma)
    if np.count_nonzero(valid) < 2:
        for output in (
            window_dVdt_mean,
            window_dVdt_sigma,
            window_dVdt_alt_sigma,
            window_dVdt_calibration_sigma,
            window_dVdt_p16,
            window_dVdt_p84,
        ):
            output[name] = np.nan
        window_sample_count[name] = int(np.count_nonzero(valid))
        continue

    window_time = time_vec[valid]
    window_volume = volume[valid]
    window_bootstrap = bootstrap_volume[:, valid]
    calibration_covariance = np.cov(window_bootstrap, rowvar=False, ddof=1)
    alt_covariance = np.diag(alt_sigma[valid] ** 2)
    total_covariance = calibration_covariance + alt_covariance
    tendency, tendency_sigma, tendency_weights = covariance_aware_window_tendency(
        window_time, window_volume, total_covariance
    )
    bootstrap_tendencies = window_bootstrap @ tendency_weights

    window_dVdt_mean[name] = tendency
    window_dVdt_sigma[name] = tendency_sigma
    window_dVdt_alt_sigma[name] = np.sqrt(
        tendency_weights @ alt_covariance @ tendency_weights
    )
    window_dVdt_calibration_sigma[name] = np.sqrt(
        tendency_weights @ calibration_covariance @ tendency_weights
    )
    window_dVdt_p16[name] = np.quantile(bootstrap_tendencies, 0.16)
    window_dVdt_p84[name] = np.quantile(bootstrap_tendencies, 0.84)
    window_sample_count[name] = int(np.count_nonzero(valid))


# Signed section differences and the manuscript-facing positive convergence.
try:
    Q_below
    sQ_below
except NameError:
    Q_above = {}
    Q_below = {}
    sQ_above = {}
    sQ_below = {}
    for section in section_order:
        ds = combined_datasets[section]
        Qa, Qb, sQa, sQb = transport_above_below_sigma(
            ds,
            sig_threshold=SIG_THRESHOLD,
            up_x=UPSAMPLE_X,
            up_z=UPSAMPLE_Z,
        )
        Q_above[section] = Qa
        Q_below[section] = Qb
        sQ_above[section] = sQa
        sQ_below[section] = sQb

deltaQ_Sv = {}
deltaQ_m3s = {}
deltaQ_sigma_Sv = {}
deltaQ_sigma_m3s = {}
Qbox_Sv = {}
Qbox_m3s = {}

for name in area_names:
    upstream, downstream = [section.strip() for section in name.split("→")]
    signed_difference_Sv = Q_below[upstream] - Q_below[downstream]
    # The section errors are treated as systematic and added linearly.
    uncertainty_Sv = sQ_below[upstream] + sQ_below[downstream]

    deltaQ_Sv[name] = signed_difference_Sv
    deltaQ_m3s[name] = signed_difference_Sv * 1e6
    deltaQ_sigma_Sv[name] = uncertainty_Sv
    deltaQ_sigma_m3s[name] = uncertainty_Sv * 1e6
    Qbox_Sv[name] = -signed_difference_Sv
    Qbox_m3s[name] = -signed_difference_Sv * 1e6

SEC_NORTH = "FSC_North"
SEC_SOUTH = "FSC_South"
signed_total_Sv = Q_below[SEC_NORTH] - Q_below[SEC_SOUTH]
total_uncertainty_Sv = sQ_below[SEC_NORTH] + sQ_below[SEC_SOUTH]
deltaQ_Sv["Total"] = signed_total_Sv
deltaQ_m3s["Total"] = signed_total_Sv * 1e6
deltaQ_sigma_Sv["Total"] = total_uncertainty_Sv
deltaQ_sigma_m3s["Total"] = total_uncertainty_Sv * 1e6
Qbox_Sv["Total"] = -signed_total_Sv
Qbox_m3s["Total"] = -signed_total_Sv * 1e6

print(
    f"Transport check: FSC North = {Q_below[SEC_NORTH]:+.3f} Sv | "
    f"FSC South = {Q_below[SEC_SOUTH]:+.3f} Sv | "
    f"convergence = {Qbox_Sv['Total']:+.3f} ± {total_uncertainty_Sv:.3f} Sv"
)


# Unresolved residual: Q_res = dV/dt - convergence. It is not interpreted as
# a directly measured diapycnal transformation or mixing rate.
Q_residual_m3s = {}
Q_residual_Sv = {}
Q_residual_sigma_m3s = {}
Q_residual_sigma_Sv = {}

for name in all_names_incl_total:
    storage = window_dVdt_mean.get(name, np.nan)
    storage_sigma = window_dVdt_sigma.get(name, np.nan)
    signed_difference = deltaQ_m3s.get(name, np.nan)
    transport_sigma = deltaQ_sigma_m3s.get(name, np.nan)

    if not (np.isfinite(storage) and np.isfinite(signed_difference)):
        Q_residual_m3s[name] = np.nan
        Q_residual_Sv[name] = np.nan
        Q_residual_sigma_m3s[name] = np.nan
        Q_residual_sigma_Sv[name] = np.nan
        continue

    residual = storage + signed_difference
    residual_sigma = np.hypot(storage_sigma, transport_sigma)
    Q_residual_m3s[name] = residual
    Q_residual_Sv[name] = residual * 1e-6
    Q_residual_sigma_m3s[name] = residual_sigma
    Q_residual_sigma_Sv[name] = residual_sigma * 1e-6


rows = []
for name in all_names_incl_total:
    label = (
        f"{reach_label(SEC_NORTH, SEC_SOUTH)} (total)"
        if name == "Total"
        else AREA_LABELS.get(name, name)
        if "AREA_LABELS" in globals()
        else name
    )
    t0, t1 = (t0_tot, t1_tot) if name == "Total" else area_sample_window[name]
    rows.append(
        {
            "area": name,
            "label": label,
            "t_start": t0,
            "t_end": t1,
            "dVdt_window_m3s": window_dVdt_mean.get(name, np.nan),
            "dVdt_window_1sigma_m3s": window_dVdt_sigma.get(name, np.nan),
            "dVdt_window_adt_1sigma_m3s": window_dVdt_alt_sigma.get(name, np.nan),
            "dVdt_window_calibration_1sigma_m3s": (
                window_dVdt_calibration_sigma.get(name, np.nan)
            ),
            "dVdt_window_calibration_p16_m3s": window_dVdt_p16.get(name, np.nan),
            "dVdt_window_calibration_p84_m3s": window_dVdt_p84.get(name, np.nan),
            "dVdt_window_daily_samples": window_sample_count.get(name, 0),
            "dVdt_method": "linear_window_tendency_full_covariance",
            # Retained as the signed section-transport difference for provenance.
            "deltaQ_Sv": deltaQ_Sv.get(name, np.nan),
            "deltaQ_sigma_Sv": deltaQ_sigma_Sv.get(name, np.nan),
            "deltaQ_m3s": deltaQ_m3s.get(name, np.nan),
            # Positive manuscript-facing transport convergence.
            "Qbox_Sv": Qbox_Sv.get(name, np.nan),
            "Qbox_m3s": Qbox_m3s.get(name, np.nan),
            "Q_residual_m3s": Q_residual_m3s.get(name, np.nan),
            "Q_residual_Sv": Q_residual_Sv.get(name, np.nan),
            "Q_residual_sigma_m3s": Q_residual_sigma_m3s.get(name, np.nan),
            "Q_residual_sigma_Sv": Q_residual_sigma_Sv.get(name, np.nan),
        }
    )

df_budget = pd.DataFrame(rows)
for column in (
    "dVdt_window_m3s",
    "dVdt_window_1sigma_m3s",
    "dVdt_window_adt_1sigma_m3s",
    "dVdt_window_calibration_1sigma_m3s",
    "dVdt_window_calibration_p16_m3s",
    "dVdt_window_calibration_p84_m3s",
):
    df_budget[column.replace("_m3s", "_Sv")] = df_budget[column] * 1e-6
save_table(df_budget, "observed_volume_budget")
