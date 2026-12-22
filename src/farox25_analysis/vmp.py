"""Read ODAS-converted VMP profiles and identify their downcast intervals."""

from __future__ import annotations

from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio
from numpy.typing import NDArray

from .config import load_config
from .paths import data_path, vmp_data_dir

FloatArray = NDArray[np.float64]

_SLOW_VARIABLES = (
    "fs_fast",
    "fs_slow",
    "date",
    "time",
    "t_slow",
    "P_slow",
    "speed_slow",
    "W_slow",
    "Incl_X",
    "Incl_Y",
)
_FAST_VARIABLES = (
    "t_fast",
    "sh1",
    "sh2",
    "Ax",
    "Ay",
    "P_fast",
    "speed_fast",
    "temperature_fast",
)


@dataclass(frozen=True)
class VMPProfile:
    """The profile and kinematic channels required before epsilon processing."""

    path: Path
    date: str
    time: str
    fs_slow_hz: float
    fs_fast_hz: float
    slow_time_s: FloatArray
    pressure_dbar: FloatArray
    fall_speed_m_s: FloatArray
    vertical_velocity_m_s: FloatArray
    pitch_deg: FloatArray
    roll_deg: FloatArray
    fast_time_s: FloatArray | None = None
    shear1: FloatArray | None = None
    shear2: FloatArray | None = None
    acceleration_x: FloatArray | None = None
    acceleration_y: FloatArray | None = None
    fast_pressure_dbar: FloatArray | None = None
    fast_speed_m_s: FloatArray | None = None
    fast_temperature_deg_c: FloatArray | None = None

    @property
    def start_time_utc(self) -> datetime:
        """Return the ODAS file start time as a timezone-aware UTC datetime."""
        value = datetime.fromisoformat(f"{self.date}T{self.time}")
        return value.replace(tzinfo=UTC)


@dataclass(frozen=True)
class DowncastSelection:
    """Half-open slow-sample interval selected as the free-falling downcast."""

    start_index: int
    stop_index: int
    maximum_pressure_index: int
    maximum_pressure_dbar: float

    @property
    def sample_slice(self) -> slice:
        return slice(self.start_index, self.stop_index)


def _one_dimensional(values: object, name: str) -> FloatArray:
    array = np.asarray(values, dtype=float).reshape(-1)
    if array.size == 0:
        raise ValueError(f"ODAS variable {name} is empty")
    return array


def read_odas_mat(path: str | Path, *, include_fast: bool = False) -> VMPProfile:
    """Read the analysis channels from one ODAS-converted MATLAB file.

    The supplied files are MATLAB v5 files produced by ``odas_p2mat``. Fast
    shear and accelerometer channels are optional because kinematic QC kinematic QC
    only needs the much smaller slow-channel arrays.
    """
    source = Path(path)
    variables = (*_SLOW_VARIABLES, *_FAST_VARIABLES) if include_fast else _SLOW_VARIABLES
    raw = sio.loadmat(source, variable_names=variables, simplify_cells=True)
    missing = [name for name in _SLOW_VARIABLES if name not in raw]
    if missing:
        raise ValueError(f"{source}: missing required ODAS variables: {', '.join(missing)}")

    slow_time = _one_dimensional(raw["t_slow"], "t_slow")
    slow_channels = {
        "pressure_dbar": _one_dimensional(raw["P_slow"], "P_slow"),
        "fall_speed_m_s": _one_dimensional(raw["speed_slow"], "speed_slow"),
        "vertical_velocity_m_s": _one_dimensional(raw["W_slow"], "W_slow"),
        "pitch_deg": _one_dimensional(raw["Incl_X"], "Incl_X"),
        "roll_deg": _one_dimensional(raw["Incl_Y"], "Incl_Y"),
    }
    wrong_length = [name for name, values in slow_channels.items() if values.size != slow_time.size]
    if wrong_length:
        raise ValueError(f"{source}: slow channels do not match t_slow: {', '.join(wrong_length)}")

    fast: dict[str, FloatArray | None] = {
        "fast_time_s": None,
        "shear1": None,
        "shear2": None,
        "acceleration_x": None,
        "acceleration_y": None,
    }
    if include_fast:
        missing_fast = [name for name in _FAST_VARIABLES if name not in raw]
        if missing_fast:
            raise ValueError(
                f"{source}: missing requested fast variables: {', '.join(missing_fast)}"
            )
        fast_time = _one_dimensional(raw["t_fast"], "t_fast")
        mapped = {
            "shear1": _one_dimensional(raw["sh1"], "sh1"),
            "shear2": _one_dimensional(raw["sh2"], "sh2"),
            "acceleration_x": _one_dimensional(raw["Ax"], "Ax"),
            "acceleration_y": _one_dimensional(raw["Ay"], "Ay"),
            "fast_pressure_dbar": _one_dimensional(raw["P_fast"], "P_fast"),
            "fast_speed_m_s": _one_dimensional(raw["speed_fast"], "speed_fast"),
            "fast_temperature_deg_c": _one_dimensional(raw["temperature_fast"], "temperature_fast"),
        }
        wrong_fast_length = [
            name for name, values in mapped.items() if values.size != fast_time.size
        ]
        if wrong_fast_length:
            raise ValueError(
                f"{source}: fast channels do not match t_fast: {', '.join(wrong_fast_length)}"
            )
        fast = {"fast_time_s": fast_time, **mapped}

    return VMPProfile(
        path=source,
        date=str(raw["date"]),
        time=str(raw["time"]),
        fs_slow_hz=float(np.asarray(raw["fs_slow"]).squeeze()),
        fs_fast_hz=float(np.asarray(raw["fs_fast"]).squeeze()),
        slow_time_s=slow_time,
        **slow_channels,
        **fast,
    )


def select_downcast(
    profile: VMPProfile,
    *,
    surface_exclusion_dbar: float,
    turnaround_exclusion_dbar: float,
) -> DowncastSelection:
    """Select the final sustained descent toward maximum pressure.

    Launches can contain one or more shallow test drops before the actual cast.
    The selection therefore starts at the last upward crossing of the surface
    threshold before maximum pressure. It ends on first reaching the configured
    pressure below the turnaround. Stalls within that final descent remain in
    the selection so that the QC metrics can detect them rather than silently
    removing them.
    """
    pressure = profile.pressure_dbar
    finite = np.flatnonzero(np.isfinite(pressure))
    if finite.size == 0:
        raise ValueError(f"{profile.path}: pressure contains no finite samples")

    maximum_index = int(finite[np.argmax(pressure[finite])])
    maximum_pressure = float(pressure[maximum_index])
    above_surface_threshold = np.isfinite(pressure[: maximum_index + 1]) & (
        pressure[: maximum_index + 1] >= surface_exclusion_dbar
    )
    crossings = np.flatnonzero(
        above_surface_threshold & np.concatenate(([True], ~above_surface_threshold[:-1]))
    )
    if crossings.size == 0:
        raise ValueError(
            f"{profile.path}: profile never reaches the {surface_exclusion_dbar:g} dbar "
            "surface-exclusion threshold"
        )
    start = int(crossings[-1])

    target_pressure = maximum_pressure - turnaround_exclusion_dbar
    ends = np.flatnonzero(pressure[start : maximum_index + 1] >= target_pressure)
    stop = start + int(ends[0]) if ends.size else maximum_index + 1
    if stop <= start:
        stop = maximum_index + 1

    return DowncastSelection(
        start_index=start,
        stop_index=stop,
        maximum_pressure_index=maximum_index,
        maximum_pressure_dbar=maximum_pressure,
    )


def load_vmp_metadata() -> pd.DataFrame:
    """Load the normalized VMP event/profile inventory bundled with the project."""
    config = load_config("vmp")
    path = data_path(*Path(config["data"]["metadata"]).parts)
    metadata = pd.read_csv(path)
    required = {
        "vmp_profile_id",
        "vmp_event_id",
        "ctd_station_id",
        "deployment_status",
        "p_file",
        "mat_file",
    }
    missing = required - set(metadata.columns)
    if missing:
        raise ValueError(f"{path}: missing columns: {', '.join(sorted(missing))}")
    if metadata["vmp_profile_id"].duplicated().any():
        raise ValueError(f"{path}: vmp_profile_id must be unique")
    return metadata


def converted_vmp_station_inventory() -> pd.DataFrame:
    """One record per CTD cast with a converted VMP file in the release.

    This describes availability, including a profile that later fails QC;
    installing the optional MAT archive does not change the map markers.
    """
    metadata = load_vmp_metadata()
    inventory = pd.read_csv(data_path("VMP/converted_profile_inventory.csv"))
    available = metadata.loc[metadata.mat_file.isin(inventory.mat_file)].copy()
    available["ctd_station_number"] = available.ctd_station_id.str.extract(
        r"(\d+)", expand=False
    ).astype(int)
    return (
        available.groupby(
            [
                "section_key",
                "ctd_station_id",
                "ctd_station_number",
                "latitude_deg_n",
                "longitude_deg_e",
            ],
            as_index=False,
            dropna=False,
        )
        .agg(
            vmp_profile_count=("vmp_profile_id", "nunique"),
            vmp_profile_ids=("vmp_profile_id", lambda values: ";".join(sorted(set(values)))),
        )
        .sort_values(["section_key", "ctd_station_number"])
        .reset_index(drop=True)
    )


def resolve_vmp_profile_path(mat_file: object, directory: Path | None = None) -> Path | None:
    """Resolve a metadata MAT filename, preserving missing-file information."""
    if pd.isna(mat_file) or not str(mat_file).strip():
        return None
    root = vmp_data_dir() if directory is None else Path(directory)
    return root / str(mat_file)
