from farox25_analysis.config import load_config
from farox25_analysis.density_thresholds import (
    calibration_candidates,
    model_equivalent_threshold,
    model_thresholds,
)
from farox25_analysis.sections import SECTION_IDS, reach_label, section_label


def test_observation_config() -> None:
    config = load_config("observations")
    assert config["analysis"]["sigma0_threshold_kg_m3"] == 27.8
    assert len(config["cruise"]["sections"]) == 4
    assert tuple(config["cruise"]["sections"]) == SECTION_IDS
    assert section_label("FSC_North") == "FSC North"
    assert section_label("FSC_NF") == "Nolsø–Flugga"
    assert section_label("FSC_Center") == "FSC Central"
    assert section_label("FSC_South") == "FSC South"
    assert reach_label("FSC_North", "FSC_South") == "FSC North → FSC South"


def test_enatl_config() -> None:
    config = load_config("enatl")
    assert config["analysis"]["start_date"] == "2009-07-01"
    assert model_equivalent_threshold(config) == 27.675
    assert model_thresholds(config).tolist() == [27.675]
    assert calibration_candidates(config)[[0, -1]].tolist() == [27.55, 27.85]
    assert set(config["control_volume"]) == {"A", "B", "C", "D"}
    assert config["data"]["path"] == "data/enatl60"


def test_vmp_config() -> None:
    config = load_config("vmp")
    assert config["data"]["path"] == "data/raw/VMP/profiles"
    assert config["data"]["metadata"] == "VMP/vmp_ctd_matchup.csv"
    assert config["qc"]["minimum_fall_speed_m_s"] == 0.4
    assert config["qc"]["partial_water_column_fraction"] == 0.75
    assert config["dissipation"]["estimate_length_seconds"] == 8.0
    assert config["dissipation"]["minimum_retained_bins_per_profile"] == 20
    assert config["dissipation"]["calibration"]["sh1"]["serial"] == "M2848"
    assert config["dissipation"]["calibration"]["sh2"]["serial"] == "M2849"
    assert config["ctd_matchup"]["maximum_horizontal_bracket_km"] == 4.1
    assert config["ctd_matchup"]["maximum_vertical_bracket_dbar"] == 25.0
