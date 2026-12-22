"""spectral processing shear-probe dissipation estimates from ODAS-converted VMP files.

The spectral implementation follows the Rockland ODAS 4.5.1 defaults used by
the supplied ``quick_look`` workflow: 2 s FFTs, 8 s estimates with 50% overlap,
despiking, 0.4 Hz high-pass filtering, Goodman coherent-noise removal, the
Macoun--Lueck spatial-response correction, and Nasmyth missing-variance
correction. It starts from converted physical channels and never reads ``.p``
files or calculates Thorpe-scale dissipation.
"""

from __future__ import annotations

from dataclasses import dataclass
from datetime import timedelta
from typing import Any

import gsw
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from numpy.typing import NDArray
from scipy import signal

from .config import load_config
from .vmp import DowncastSelection, VMPProfile, read_odas_mat

FloatArray = NDArray[np.float64]
ComplexArray = NDArray[np.complex128]


@dataclass(frozen=True)
class ProbeCalibration:
    """Temperature-dependent sensitivity from one shear-probe certificate."""

    serial: str
    cold_temperature_deg_c: float
    cold_sensitivity_v_per_m2_s2: float
    warm_temperature_deg_c: float
    warm_sensitivity_v_per_m2_s2: float


@dataclass(frozen=True)
class DissipationSettings:
    """Numerical, calibration, and bin-QC settings for spectral processing."""

    fft_length_seconds: float
    estimate_length_seconds: float
    estimate_overlap_seconds: float
    highpass_hz: float
    anti_alias_hz: float
    fit_to_inertial_subrange_threshold_w_kg: float
    maximum_integration_wavenumber_cpm: float
    goodman_coherent_noise_removal: bool
    despike_threshold: float
    despike_smoothing_hz: float
    despike_replacement_seconds: float
    probe_ratio_limit: float
    minimum_retained_bins_per_profile: int
    converted_sensitivity_v_per_m2_s2: float
    calibration_temperature_source: str
    calibration_method: str
    calibration_status: str
    sh1: ProbeCalibration
    sh2: ProbeCalibration
    minimum_fall_speed_m_s: float
    maximum_fall_speed_m_s: float
    minimum_speed_in_range_fraction: float
    maximum_abs_pitch_deg: float
    minimum_pitch_in_range_fraction: float


@dataclass(frozen=True)
class SpectralEstimate:
    """One dissipation estimate and its ODAS-style spectral diagnostics."""

    epsilon_w_kg: float
    maximum_wavenumber_cpm: float
    method: str
    mean_absolute_log10_deviation: float
    figure_of_merit: float
    degrees_of_freedom: float


def load_dissipation_settings() -> DissipationSettings:
    """Load spectral processing settings and the two probe calibrations."""
    config = load_config("vmp")
    values = config["dissipation"]
    calibration = values["calibration"]
    qc = config["qc"]
    return DissipationSettings(
        **{key: value for key, value in values.items() if key != "calibration"},
        converted_sensitivity_v_per_m2_s2=calibration["converted_sensitivity_v_per_m2_s2"],
        calibration_temperature_source=calibration["temperature_source"],
        calibration_method=calibration["method"],
        calibration_status=calibration["status"],
        sh1=ProbeCalibration(**calibration["sh1"]),
        sh2=ProbeCalibration(**calibration["sh2"]),
        minimum_fall_speed_m_s=qc["minimum_fall_speed_m_s"],
        maximum_fall_speed_m_s=qc["maximum_fall_speed_m_s"],
        minimum_speed_in_range_fraction=qc["minimum_speed_in_range_fraction"],
        maximum_abs_pitch_deg=qc["maximum_abs_pitch_deg"],
        minimum_pitch_in_range_fraction=qc["minimum_pitch_in_range_fraction"],
    )


def probe_sensitivity(temperature_deg_c: FloatArray, calibration: ProbeCalibration) -> FloatArray:
    """Interpolate sensitivity in temperature and clamp to the certified range."""
    temperature = np.asarray(temperature_deg_c, dtype=float)
    clipped = np.clip(
        temperature,
        calibration.cold_temperature_deg_c,
        calibration.warm_temperature_deg_c,
    )
    fraction = (clipped - calibration.cold_temperature_deg_c) / (
        calibration.warm_temperature_deg_c - calibration.cold_temperature_deg_c
    )
    return calibration.cold_sensitivity_v_per_m2_s2 + fraction * (
        calibration.warm_sensitivity_v_per_m2_s2 - calibration.cold_sensitivity_v_per_m2_s2
    )


def kinematic_viscosity_seawater(temperature_deg_c: float) -> float:
    """Return the ODAS ``visc35`` approximation in square metres per second."""
    coefficients = np.array(
        [-1.131311019739306e-11, 1.199552027472192e-9, -5.864346822839289e-8, 1.828297985908266e-6]
    )
    return float(np.polyval(coefficients, temperature_deg_c))


def nasmyth_spectrum(
    epsilon_w_kg: float, viscosity_m2_s: float, wavenumber_cpm: FloatArray
) -> FloatArray:
    """Evaluate the modified Nasmyth shear spectrum used by ODAS 4.5.1."""
    wavenumber = np.asarray(wavenumber_cpm, dtype=float)
    if epsilon_w_kg <= 0 or viscosity_m2_s <= 0:
        return np.full_like(wavenumber, np.nan)
    kolmogorov_wavenumber = (epsilon_w_kg / viscosity_m2_s**3) ** 0.25
    scaled = wavenumber / kolmogorov_wavenumber
    g2 = 8.05 * np.cbrt(scaled) / (1 + (20.6 * scaled) ** 3.715)
    return epsilon_w_kg**0.75 * viscosity_m2_s**-0.25 * g2


def _despike_signal(
    values: FloatArray,
    *,
    sampling_hz: float,
    threshold: float,
    smoothing_hz: float,
    replacement_seconds: float,
) -> tuple[FloatArray, float]:
    """Apply the iterative ODAS despiking logic and return replacement fraction."""
    original = np.asarray(values, dtype=float)
    cleaned = original.copy()
    n_remove = max(1, round(replacement_seconds * sampling_hz))
    half_before = n_remove / 2
    padding = min(cleaned.size, 2 * int(sampling_hz / smoothing_hz))
    high_b, high_a = signal.butter(1, 0.5 / (sampling_hz / 2), btype="highpass")
    low_b, low_a = signal.butter(1, smoothing_hz / (sampling_hz / 2), btype="lowpass")

    for _ in range(10):
        padded = np.concatenate([cleaned[:padding][::-1], cleaned, cleaned[-padding:][::-1]])
        rectified = np.abs(signal.filtfilt(high_b, high_a, padded))
        local_scale = signal.filtfilt(low_b, low_a, rectified)
        with np.errstate(divide="ignore", invalid="ignore"):
            spikes = np.flatnonzero(rectified / local_scale > threshold)
        spikes = spikes[(spikes >= padding) & (spikes < padding + cleaned.size)]
        if spikes.size == 0:
            break
        spikes = spikes - padding
        good = np.ones(cleaned.size, dtype=bool)
        for spike in spikes:
            start = max(0, int(round(spike - half_before)))
            stop = min(cleaned.size - 1, int(round(spike + n_remove)))
            good[start : stop + 1] = False
        transitions = np.diff(np.concatenate([[True], good, [True]]).astype(int))
        starts = np.flatnonzero(transitions == -1)
        stops = np.flatnonzero(transitions == 1) - 1
        neighbourhood = max(1, round(sampling_hz / (4 * smoothing_hz)))
        for start, stop in zip(starts, stops, strict=True):
            before = cleaned[max(0, start - neighbourhood) : start]
            after = cleaned[stop + 1 : min(cleaned.size, stop + 1 + neighbourhood)]
            support = np.concatenate([before[np.isfinite(before)], after[np.isfinite(after)]])
            cleaned[start : stop + 1] = np.mean(support) if support.size else 0.0

    changed = ~np.isclose(cleaned, original, equal_nan=True)
    return cleaned, float(np.mean(changed))


def _zero_phase_highpass(values: FloatArray, sampling_hz: float, cutoff_hz: float) -> FloatArray:
    """Match the forward/reverse one-pole filter used by ODAS quick_look."""
    b, a = signal.butter(1, cutoff_hz / (sampling_hz / 2), btype="highpass")
    filtered = signal.lfilter(b, a, values, axis=0)
    filtered = signal.lfilter(b, a, filtered[::-1], axis=0)[::-1]
    return np.asarray(filtered, dtype=float)


def cross_spectral_matrices(
    shear: FloatArray,
    acceleration: FloatArray,
    *,
    sampling_hz: float,
    fft_length: int,
    goodman: bool,
) -> tuple[FloatArray, FloatArray, FloatArray]:
    """Return frequency, raw shear spectra, and Goodman-cleaned spectra."""
    n_samples = shear.shape[0]
    increment = fft_length // 2
    starts = np.arange(0, n_samples - fft_length + 1, increment)
    if starts.size < 2:
        raise ValueError("A dissipation window must contain at least two FFT segments")

    n_frequency = fft_length // 2 + 1
    n_shear = shear.shape[1]
    n_acceleration = acceleration.shape[1]
    uu = np.zeros((n_frequency, n_shear, n_shear), dtype=complex)
    aa = np.zeros((n_frequency, n_acceleration, n_acceleration), dtype=complex)
    ua = np.zeros((n_frequency, n_shear, n_acceleration), dtype=complex)
    window = 1 + np.cos(np.pi * (-1 + 2 * np.arange(fft_length) / fft_length))
    window = window / np.sqrt(np.mean(window**2))

    for start in starts:
        stop = start + fft_length
        shear_segment = signal.detrend(shear[start:stop], axis=0, type="linear") * window[:, None]
        acceleration_segment = (
            signal.detrend(acceleration[start:stop], axis=0, type="linear") * window[:, None]
        )
        shear_fft = np.fft.rfft(shear_segment, axis=0)
        acceleration_fft = np.fft.rfft(acceleration_segment, axis=0)
        uu += np.einsum("fi,fj->fij", np.conjugate(shear_fft), shear_fft)
        aa += np.einsum("fi,fj->fij", np.conjugate(acceleration_fft), acceleration_fft)
        ua += np.einsum("fi,fj->fij", np.conjugate(shear_fft), acceleration_fft)

    normalization = starts.size * fft_length * sampling_hz / 2
    uu /= normalization
    aa /= normalization
    ua /= normalization
    uu[[0, -1]] /= 2
    aa[[0, -1]] /= 2
    ua[[0, -1]] /= 2

    cleaned = uu.copy()
    if goodman:
        inverse_acceleration = np.linalg.pinv(aa, hermitian=True)
        coherent = np.einsum(
            "fij,fjk,fkl->fil",
            ua,
            inverse_acceleration,
            np.swapaxes(np.conjugate(ua), 1, 2),
        )
        cleaned = uu - coherent
        correction = 1 / (1 - 1.02 * n_acceleration / starts.size)
        cleaned *= correction

    frequency = np.arange(n_frequency, dtype=float) * sampling_hz / fft_length
    raw_diagonal = np.real(np.diagonal(uu, axis1=1, axis2=2))
    clean_diagonal = np.real(np.diagonal(cleaned, axis1=1, axis2=2))
    return frequency, raw_diagonal, clean_diagonal


def _inertial_subrange_fit(
    wavenumber: FloatArray,
    spectrum: FloatArray,
    epsilon: float,
    viscosity: float,
    maximum_wavenumber: float,
) -> tuple[float, float, NDArray[np.int64]]:
    upper = min(0.02 * (epsilon / viscosity**3) ** 0.25, maximum_wavenumber)
    fit = np.flatnonzero((wavenumber <= upper) & (wavenumber > 0) & (spectrum > 0))
    if fit.size < 3:
        return epsilon, float(wavenumber[fit[-1]]) if fit.size else np.nan, fit
    for _ in range(3):
        model = nasmyth_spectrum(epsilon, viscosity, wavenumber[fit])
        error = np.mean(np.log10(spectrum[fit] / model))
        epsilon *= 10 ** (1.5 * error)

    model = nasmyth_spectrum(epsilon, viscosity, wavenumber[fit])
    errors = np.log10(spectrum[fit] / model)
    flyers = np.flatnonzero(np.abs(errors) > 0.5)
    maximum_removed = int(np.ceil(0.2 * fit.size))
    if flyers.size:
        worst = flyers[np.argsort(errors[flyers])[::-1][:maximum_removed]]
        fit = np.delete(fit, worst)
    if fit.size < 2:
        return epsilon, np.nan, fit
    for _ in range(2):
        model = nasmyth_spectrum(epsilon, viscosity, wavenumber[fit])
        error = np.mean(np.log10(spectrum[fit] / model))
        epsilon *= 10 ** (1.5 * error)
    return epsilon, float(wavenumber[fit[-1]]), fit


def estimate_epsilon_from_spectrum(
    wavenumber_cpm: FloatArray,
    spectrum_per_s2_per_cpm: FloatArray,
    *,
    viscosity_m2_s: float,
    anti_alias_wavenumber_cpm: float,
    inertial_threshold_w_kg: float,
    maximum_wavenumber_cpm: float,
    degrees_of_freedom_spectrum: float,
    estimate_sample_count: int,
) -> SpectralEstimate:
    """Apply the ODAS variance/inertial-range estimator to one shear spectrum."""
    k = np.asarray(wavenumber_cpm, dtype=float)
    spectrum = np.asarray(spectrum_per_s2_per_cpm, dtype=float)
    finite = np.isfinite(k) & np.isfinite(spectrum)
    if finite.sum() < 4 or viscosity_m2_s <= 0:
        return SpectralEstimate(*(np.nan, np.nan, "invalid", np.nan, np.nan, np.nan))
    spectrum = np.where(spectrum > 0, spectrum, np.nan)
    initial = np.flatnonzero((k <= 10) & np.isfinite(spectrum))
    if initial.size < 3:
        initial = np.flatnonzero(np.isfinite(spectrum))[:3]
    if initial.size < 3:
        return SpectralEstimate(*(np.nan, np.nan, "invalid", np.nan, np.nan, np.nan))
    epsilon_10 = 7.5 * viscosity_m2_s * np.trapezoid(spectrum[initial], k[initial])
    if not np.isfinite(epsilon_10) or epsilon_10 <= 0:
        return SpectralEstimate(*(np.nan, np.nan, "invalid", np.nan, np.nan, np.nan))
    epsilon = epsilon_10 * np.sqrt(1 + 1.0774e9 * epsilon_10)

    if epsilon >= inertial_threshold_w_kg:
        epsilon, k_max, used = _inertial_subrange_fit(
            k,
            spectrum,
            epsilon,
            viscosity_m2_s,
            min(anti_alias_wavenumber_cpm, maximum_wavenumber_cpm),
        )
        method = "inertial_subrange"
    else:
        dimensionless = k * (viscosity_m2_s**3 / epsilon) ** 0.25
        if np.count_nonzero(dimensionless <= 0.02) >= 20:
            epsilon, _, _ = _inertial_subrange_fit(
                k,
                spectrum,
                epsilon,
                viscosity_m2_s,
                min(anti_alias_wavenumber_cpm, maximum_wavenumber_cpm),
            )
        k95 = 0.1205 * (epsilon / viscosity_m2_s**3) ** 0.25
        upper = min(anti_alias_wavenumber_cpm, k95, maximum_wavenumber_cpm)
        valid = np.flatnonzero((k <= upper) & (k > 0) & np.isfinite(spectrum))
        spectral_minimum = k95
        if valid.size > 5:
            coefficients = np.polyfit(np.log10(k[valid]), np.log10(spectrum[valid]), 3)
            first = np.polyder(coefficients)
            second = np.polyder(first)
            roots = np.roots(first)
            minima = sorted(
                root.real
                for root in roots
                if abs(root.imag) < 1e-10
                and np.polyval(second, root.real) > 0
                and root.real >= np.log10(10)
                and root.real <= np.log10(maximum_wavenumber_cpm)
            )
            if minima:
                spectral_minimum = 10 ** minima[0]
        integration_limit = np.clip(
            min(spectral_minimum, k95, anti_alias_wavenumber_cpm),
            7,
            maximum_wavenumber_cpm,
        )
        used = np.flatnonzero((k <= integration_limit) & np.isfinite(spectrum))
        if used.size < 3:
            used = np.flatnonzero(np.isfinite(spectrum))[:3]
        epsilon_resolved = 7.5 * viscosity_m2_s * np.trapezoid(spectrum[used], k[used])
        epsilon = epsilon_resolved
        for _ in range(100):
            x_limit = (k[used[-1]] * (viscosity_m2_s**3 / epsilon) ** 0.25) ** (4 / 3)
            resolved_fraction = np.tanh(48 * x_limit) - 2.9 * x_limit * np.exp(-22.3 * x_limit)
            updated = epsilon_resolved / resolved_fraction
            if abs(updated / epsilon - 1) < 0.02:
                epsilon = updated
                break
            epsilon = updated
        if used.size > 2 and k[1] > 0:
            low_model = nasmyth_spectrum(epsilon, viscosity_m2_s, k[1:3])[0]
            epsilon += 0.25 * 7.5 * viscosity_m2_s * k[1] * low_model
        k_max = float(k[used[-1]])
        method = "variance"

    if not np.isfinite(epsilon) or epsilon <= 0 or used.size < 2:
        return SpectralEstimate(*(np.nan, np.nan, "invalid", np.nan, np.nan, np.nan))
    model = nasmyth_spectrum(epsilon, viscosity_m2_s, k[used])
    compare = (used > 0) & np.isfinite(spectrum[used]) & (model > 0)
    deviation = float(np.mean(np.abs(np.log10(spectrum[used][compare] / model[compare]))))
    figure_of_merit = deviation * np.sqrt(degrees_of_freedom_spectrum)
    degrees_of_freedom = estimate_sample_count * used.size / k.size
    return SpectralEstimate(
        epsilon,
        k_max,
        method,
        deviation,
        figure_of_merit,
        degrees_of_freedom,
    )


def _required_fast(profile: VMPProfile, name: str) -> FloatArray:
    value = getattr(profile, name)
    if value is None:
        raise ValueError(f"{profile.path}: spectral processing requires fast channel {name}")
    return value


def _join_flags(flags: list[str]) -> str:
    return ";".join(dict.fromkeys(flags))


def estimate_profile_dissipation(
    metadata: pd.Series,
    profile: VMPProfile,
    selection: DowncastSelection,
    *,
    settings: DissipationSettings | None = None,
) -> pd.DataFrame:
    """Calculate overlapping pressure-binned epsilon estimates for one profile."""
    configured = load_dissipation_settings() if settings is None else settings
    fast = read_odas_mat(profile.path, include_fast=True)
    time = _required_fast(fast, "fast_time_s")
    pressure = _required_fast(fast, "fast_pressure_dbar")
    speed = _required_fast(fast, "fast_speed_m_s")
    temperature = _required_fast(fast, "fast_temperature_deg_c")
    shear = np.column_stack([_required_fast(fast, "shear1"), _required_fast(fast, "shear2")])
    acceleration = np.column_stack(
        [_required_fast(fast, "acceleration_x"), _required_fast(fast, "acceleration_y")]
    )

    start_time = profile.slow_time_s[selection.start_index]
    stop_time = profile.slow_time_s[selection.stop_index - 1]
    selected = (time >= start_time) & (time <= stop_time)
    time = time[selected]
    pressure = pressure[selected]
    speed = speed[selected]
    temperature = temperature[selected]
    shear = shear[selected]
    acceleration = acceleration[selected]
    pitch = np.interp(time, profile.slow_time_s, profile.pitch_deg)

    sensitivity1 = probe_sensitivity(temperature, configured.sh1)
    sensitivity2 = probe_sensitivity(temperature, configured.sh2)
    shear[:, 0] *= configured.converted_sensitivity_v_per_m2_s2 / sensitivity1
    shear[:, 1] *= configured.converted_sensitivity_v_per_m2_s2 / sensitivity2

    despike_fractions: list[float] = []
    for column in range(shear.shape[1]):
        shear[:, column], fraction = _despike_signal(
            shear[:, column],
            sampling_hz=fast.fs_fast_hz,
            threshold=configured.despike_threshold,
            smoothing_hz=configured.despike_smoothing_hz,
            replacement_seconds=configured.despike_replacement_seconds,
        )
        despike_fractions.append(fraction)
    for column in range(acceleration.shape[1]):
        acceleration[:, column], _ = _despike_signal(
            acceleration[:, column],
            sampling_hz=fast.fs_fast_hz,
            threshold=configured.despike_threshold,
            smoothing_hz=configured.despike_smoothing_hz,
            replacement_seconds=configured.despike_replacement_seconds,
        )
    shear = _zero_phase_highpass(shear, fast.fs_fast_hz, configured.highpass_hz)

    fft_length = round(configured.fft_length_seconds * fast.fs_fast_hz)
    estimate_length = round(configured.estimate_length_seconds * fast.fs_fast_hz)
    estimate_overlap = round(configured.estimate_overlap_seconds * fast.fs_fast_hz)
    step = estimate_length - estimate_overlap
    starts = np.arange(0, time.size - estimate_length + 1, step)
    degrees_of_freedom_spectrum = 1.9 * (2 * (estimate_length // fft_length) - 1)
    records: list[dict[str, Any]] = []

    for bin_number, start in enumerate(starts):
        stop = start + estimate_length
        interval = slice(start, stop)
        mean_speed = float(np.mean(np.abs(speed[interval])))
        mean_temperature = float(np.mean(temperature[interval]))
        viscosity = kinematic_viscosity_seawater(mean_temperature)
        frequency, raw_spectra, clean_spectra = cross_spectral_matrices(
            shear[interval],
            acceleration[interval],
            sampling_hz=fast.fs_fast_hz,
            fft_length=fft_length,
            goodman=configured.goodman_coherent_noise_removal,
        )
        wavenumber = frequency / mean_speed
        correction = np.ones_like(wavenumber)
        response = wavenumber <= configured.maximum_integration_wavenumber_cpm
        correction[response] = 1 + (wavenumber[response] / 48) ** 2
        raw_spectra = raw_spectra * mean_speed * correction[:, None]
        clean_spectra = clean_spectra * mean_speed * correction[:, None]
        anti_alias = 0.9 * configured.anti_alias_hz / mean_speed

        estimates = [
            estimate_epsilon_from_spectrum(
                wavenumber,
                clean_spectra[:, probe],
                viscosity_m2_s=viscosity,
                anti_alias_wavenumber_cpm=anti_alias,
                inertial_threshold_w_kg=(configured.fit_to_inertial_subrange_threshold_w_kg),
                maximum_wavenumber_cpm=configured.maximum_integration_wavenumber_cpm,
                degrees_of_freedom_spectrum=degrees_of_freedom_spectrum,
                estimate_sample_count=estimate_length,
            )
            for probe in range(2)
        ]
        uncleaned = [
            estimate_epsilon_from_spectrum(
                wavenumber,
                raw_spectra[:, probe],
                viscosity_m2_s=viscosity,
                anti_alias_wavenumber_cpm=anti_alias,
                inertial_threshold_w_kg=(configured.fit_to_inertial_subrange_threshold_w_kg),
                maximum_wavenumber_cpm=configured.maximum_integration_wavenumber_cpm,
                degrees_of_freedom_spectrum=degrees_of_freedom_spectrum,
                estimate_sample_count=estimate_length,
            ).epsilon_w_kg
            for probe in range(2)
        ]
        epsilon = np.array([item.epsilon_w_kg for item in estimates])
        ratio = epsilon[0] / epsilon[1] if np.all(np.isfinite(epsilon)) else np.nan
        accepted = np.isfinite(epsilon)
        flags: list[str] = []
        if np.isfinite(ratio) and ratio > configured.probe_ratio_limit:
            accepted[0] = False
            flags.append("sh1_high_relative_to_sh2")
        elif np.isfinite(ratio) and ratio < 1 / configured.probe_ratio_limit:
            accepted[1] = False
            flags.append("sh2_high_relative_to_sh1")
        if not accepted.any():
            flags.append("no_finite_probe_estimate")

        speeds = np.abs(speed[interval])
        speed_fraction = float(
            np.mean(
                (speeds >= configured.minimum_fall_speed_m_s)
                & (speeds <= configured.maximum_fall_speed_m_s)
            )
        )
        pitches = np.abs(pitch[interval])
        pitch_fraction = float(np.mean(pitches <= configured.maximum_abs_pitch_deg))
        speed_ok = speed_fraction >= configured.minimum_speed_in_range_fraction
        pitch_ok = pitch_fraction >= configured.minimum_pitch_in_range_fraction
        if not speed_ok:
            flags.append("fall_speed_review")
        if not pitch_ok:
            flags.append("pitch_review")
        if str(metadata.get("qc_status", "pass")) == "review":
            flags.append("profile_stage2_review")

        combined = float(np.mean(epsilon[accepted])) if accepted.any() else np.nan
        included = bool(np.isfinite(combined) and speed_ok and pitch_ok)
        qc_epsilon = combined if included else np.nan
        mean_elapsed = float(np.mean(time[interval]))
        timestamp = profile.start_time_utc + timedelta(seconds=mean_elapsed)
        mean_pressure = float(np.mean(pressure[interval]))
        bottom_depth = float(metadata.get("ctd_bottom_depth_m", np.nan))
        records.append(
            {
                "vmp_profile_id": metadata["vmp_profile_id"],
                "vmp_event_id": metadata["vmp_event_id"],
                "section_key": metadata.get("section_key"),
                "ctd_station_id": metadata.get("ctd_station_id"),
                "latitude_deg_n": metadata.get("latitude_deg_n"),
                "longitude_deg_e": metadata.get("longitude_deg_e"),
                "bin_number": bin_number,
                "time_utc": timestamp.isoformat().replace("+00:00", "Z"),
                "elapsed_time_s": mean_elapsed,
                "pressure_dbar": mean_pressure,
                "spectral_window_minimum_depth_m": float(
                    -gsw.z_from_p(np.min(pressure[interval]), float(metadata["latitude_deg_n"]))
                ),
                "spectral_window_maximum_depth_m": float(
                    -gsw.z_from_p(np.max(pressure[interval]), float(metadata["latitude_deg_n"]))
                ),
                "depth_m_approx": mean_pressure,
                "ctd_bottom_depth_m": bottom_depth,
                "bottom_clearance_m_approx": bottom_depth - mean_pressure,
                "temperature_odas_deg_c": mean_temperature,
                "fall_speed_mean_m_s": mean_speed,
                "fall_speed_in_range_fraction": speed_fraction,
                "abs_pitch_p95_deg": float(np.percentile(pitches, 95)),
                "pitch_in_range_fraction": pitch_fraction,
                "kinematic_viscosity_m2_s": viscosity,
                "epsilon_sh1_w_kg": epsilon[0],
                "epsilon_sh2_w_kg": epsilon[1],
                "epsilon_combined_w_kg": combined,
                "epsilon_qc_w_kg": qc_epsilon,
                "epsilon_sh1_uncleaned_w_kg": uncleaned[0],
                "epsilon_sh2_uncleaned_w_kg": uncleaned[1],
                "epsilon_probe_ratio_sh1_over_sh2": ratio,
                "accepted_probes": ";".join(
                    probe for probe, use in zip(("sh1", "sh2"), accepted, strict=True) if use
                ),
                "sh1_method": estimates[0].method,
                "sh2_method": estimates[1].method,
                "sh1_kmax_cpm": estimates[0].maximum_wavenumber_cpm,
                "sh2_kmax_cpm": estimates[1].maximum_wavenumber_cpm,
                "sh1_figure_of_merit": estimates[0].figure_of_merit,
                "sh2_figure_of_merit": estimates[1].figure_of_merit,
                "sh1_degrees_of_freedom": estimates[0].degrees_of_freedom,
                "sh2_degrees_of_freedom": estimates[1].degrees_of_freedom,
                "sh1_sensitivity_v_per_m2_s2": float(np.mean(sensitivity1[interval])),
                "sh2_sensitivity_v_per_m2_s2": float(np.mean(sensitivity2[interval])),
                "sh1_despiked_fraction": despike_fractions[0],
                "sh2_despiked_fraction": despike_fractions[1],
                "calibration_status": configured.calibration_status,
                "stage2_profile_qc_status": metadata.get("qc_status", ""),
                "stage3_qc_flags": _join_flags(flags),
                "stage3_qc_status": "review" if flags else "pass",
                "included_in_stage3_product": included,
            }
        )
    return pd.DataFrame.from_records(records)


def summarize_dissipation_profiles(
    bins: pd.DataFrame, settings: DissipationSettings | None = None
) -> pd.DataFrame:
    """Summarize epsilon by complete profile without point-count weighting."""
    configured = load_dissipation_settings() if settings is None else settings
    records: list[dict[str, Any]] = []
    for profile_id, group in bins.groupby("vmp_profile_id", sort=False):
        epsilon = group["epsilon_qc_w_kg"].to_numpy(dtype=float)
        finite = epsilon[np.isfinite(epsilon) & (epsilon > 0)]
        stage2_status = str(group["stage2_profile_qc_status"].iloc[0])
        disagreement = group["stage3_qc_flags"].str.contains("relative_to").mean()
        review = group["stage3_qc_status"].eq("review").mean()
        excluded = 1 - group["included_in_stage3_product"].mean()
        status = "pass"
        profile_reasons: list[str] = []
        if finite.size < configured.minimum_retained_bins_per_profile:
            status = "unusable"
            profile_reasons.append("insufficient_kinematically_supported_bins")
        else:
            if stage2_status == "review":
                profile_reasons.append("stage2_profile_review")
            if disagreement > 0.2:
                profile_reasons.append("high_probe_disagreement_fraction")
            if excluded > 0.2:
                profile_reasons.append("high_excluded_bin_fraction")
        if status != "unusable" and profile_reasons:
            status = "review"
        first = group.iloc[0]
        record: dict[str, Any] = {
            "vmp_profile_id": profile_id,
            "vmp_event_id": first["vmp_event_id"],
            "section_key": first["section_key"],
            "ctd_station_id": first["ctd_station_id"],
            "latitude_deg_n": first["latitude_deg_n"],
            "longitude_deg_e": first["longitude_deg_e"],
            "ctd_bottom_depth_m": first["ctd_bottom_depth_m"],
            "maximum_bin_pressure_dbar": group["pressure_dbar"].max(),
            "bin_count": len(group),
            "finite_epsilon_bin_count": finite.size,
            "excluded_bin_fraction": excluded,
            "review_bin_fraction": review,
            "probe_disagreement_bin_fraction": disagreement,
            "stage2_profile_qc_status": stage2_status,
            "stage3_profile_status": status,
            "stage3_profile_reasons": _join_flags(profile_reasons),
            "minimum_required_retained_bins": (configured.minimum_retained_bins_per_profile),
            "calibration_status": first["calibration_status"],
        }
        for label, value in (
            ("epsilon_arithmetic_mean_w_kg", np.mean(finite) if finite.size else np.nan),
            (
                "epsilon_geometric_mean_w_kg",
                np.exp(np.mean(np.log(finite))) if finite.size else np.nan,
            ),
            ("epsilon_median_w_kg", np.median(finite) if finite.size else np.nan),
            ("epsilon_p05_w_kg", np.percentile(finite, 5) if finite.size else np.nan),
            ("epsilon_p25_w_kg", np.percentile(finite, 25) if finite.size else np.nan),
            ("epsilon_p75_w_kg", np.percentile(finite, 75) if finite.size else np.nan),
            ("epsilon_p95_w_kg", np.percentile(finite, 95) if finite.size else np.nan),
            ("epsilon_minimum_w_kg", np.min(finite) if finite.size else np.nan),
            ("epsilon_maximum_w_kg", np.max(finite) if finite.size else np.nan),
        ):
            record[label] = value
        records.append(record)
    return pd.DataFrame.from_records(records)


def plot_dissipation_overview(bins: pd.DataFrame) -> Figure:
    """Plot all spectral processing profiles and probe agreement without spatial inference."""
    figure, axes = plt.subplots(1, 2, figsize=(12, 7))
    profiles, agreement = axes
    colors = {
        "FSC_North": "#2878b5",
        "FSC_NF": "#df8f44",
        "FSC_Center": "#59a14f",
        "FSC_South": "#b279a2",
    }
    labelled: set[str] = set()
    for profile_id, group in bins.groupby("vmp_profile_id", sort=False):
        section = str(group["section_key"].iloc[0])
        label = section.replace("_", " ") if section not in labelled else None
        labelled.add(section)
        profiles.plot(
            group["epsilon_qc_w_kg"],
            group["pressure_dbar"],
            color=colors.get(section, "0.5"),
            alpha=0.7,
            linewidth=0.8,
            label=label,
        )
        if profile_id in {"VMP003_01", "VMP003_02", "VMP008", "VMP039"}:
            valid = group["epsilon_qc_w_kg"].notna()
            if valid.any():
                row = group.loc[valid].iloc[len(group.loc[valid]) // 2]
                profiles.text(
                    row["epsilon_qc_w_kg"],
                    row["pressure_dbar"],
                    profile_id.replace("VMP", ""),
                    fontsize=7,
                )
    profiles.set_xscale("log")
    profiles.invert_yaxis()
    profiles.set_xlabel(r"Combined $\epsilon$ (W kg$^{-1}$)")
    profiles.set_ylabel("Pressure (dbar)")
    profiles.set_title("Retained spectral processing profile estimates")
    profiles.grid(color="0.9", which="both")
    profiles.legend(fontsize=8)

    valid = bins["included_in_stage3_product"] & bins[
        ["epsilon_sh1_w_kg", "epsilon_sh2_w_kg"]
    ].notna().all(axis=1)
    agreement.scatter(
        bins.loc[valid, "epsilon_sh1_w_kg"],
        bins.loc[valid, "epsilon_sh2_w_kg"],
        s=7,
        alpha=0.25,
        color="#2878b5",
    )
    limits = [1e-11, 1e-4]
    agreement.plot(limits, limits, color="0.2", linewidth=1)
    agreement.plot(limits, np.array(limits) * 2.5, color="0.5", linestyle="--")
    agreement.plot(limits, np.array(limits) / 2.5, color="0.5", linestyle="--")
    agreement.set(xscale="log", yscale="log", xlim=limits, ylim=limits)
    agreement.set_xlabel(r"$\epsilon_{sh1}$ (W kg$^{-1}$)")
    agreement.set_ylabel(r"$\epsilon_{sh2}$ (W kg$^{-1}$)")
    agreement.set_title("Independent-probe agreement")
    agreement.grid(color="0.9", which="both")
    figure.tight_layout()
    return figure


def plot_profile_dissipation(profile_id: str, bins: pd.DataFrame) -> Figure:
    """Plot epsilon, probe ratio, and kinematics for one profile."""
    subset = bins[bins["vmp_profile_id"].eq(profile_id)].sort_values("pressure_dbar")
    if subset.empty:
        raise ValueError(f"No spectral processing estimates for {profile_id}")
    figure, axes = plt.subplots(1, 3, figsize=(11, 7), sharey=True)
    epsilon_axis, ratio_axis, speed_axis = axes
    epsilon_axis.plot(subset["epsilon_sh1_w_kg"], subset["pressure_dbar"], label="sh1")
    epsilon_axis.plot(subset["epsilon_sh2_w_kg"], subset["pressure_dbar"], label="sh2")
    epsilon_axis.plot(
        subset["epsilon_qc_w_kg"],
        subset["pressure_dbar"],
        color="black",
        linewidth=1.4,
        label="QC-retained mean",
    )
    epsilon_axis.set_xscale("log")
    epsilon_axis.set_xlabel(r"$\epsilon$ (W kg$^{-1}$)")
    epsilon_axis.set_ylabel("Pressure (dbar)")
    epsilon_axis.legend(fontsize=8)

    ratio_axis.plot(
        subset["epsilon_probe_ratio_sh1_over_sh2"],
        subset["pressure_dbar"],
        color="#7f3c8d",
    )
    ratio_axis.axvspan(1 / 2.5, 2.5, color="0.9")
    ratio_axis.axvline(1, color="0.3", linewidth=0.8)
    ratio_axis.set_xscale("log")
    ratio_axis.set_xlabel(r"$\epsilon_{sh1}/\epsilon_{sh2}$")

    speed_axis.plot(subset["fall_speed_mean_m_s"], subset["pressure_dbar"], color="#2878b5")
    speed_axis.axvspan(0.4, 1.2, color="0.9")
    speed_axis.set_xlabel("Fall speed (m s$^{-1}$)")
    epsilon_axis.invert_yaxis()
    for axis in axes:
        axis.grid(color="0.9", which="both")
    figure.suptitle(
        f"{profile_id}: provisional ODAS-equivalent spectral processing dissipation",
        fontsize=11,
    )
    figure.tight_layout()
    return figure
