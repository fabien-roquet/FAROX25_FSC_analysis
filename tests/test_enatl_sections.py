from __future__ import annotations

import json
from copy import deepcopy

import numpy as np
import pytest

from farox25_analysis.config import load_config
from farox25_analysis.enatl_sections import (
    SectionGeometry,
    cache_metadata,
    diagnostic_cache_paths,
    exact_sections_cache_path,
    load_cache,
    process_cache,
)
from farox25_analysis.workflow import ENATL_ALLOW_COMPUTE_ENV


def test_model_comparison_processor_requires_explicit_heavy_opt_in(monkeypatch) -> None:
    monkeypatch.delenv(ENATL_ALLOW_COMPUTE_ENV, raising=False)
    with pytest.raises(RuntimeError, match="Heavy eNATL60 processing is disabled"):
        process_cache()


def test_exact_section_cache_loader_does_not_require_pickle(tmp_path) -> None:
    path = tmp_path / "synthetic_exact_sections.npz"
    metadata = {
        "schema": "farox25.enatl_exact_sections",
        "schema_version": 4,
        "model_equivalent_sigma0_threshold_kg_m3": 27.675,
    }
    thresholds = np.asarray([27.675])
    np.savez_compressed(
        path,
        metadata_json=json.dumps(metadata),
        dates=np.asarray(["2009-07-01"]),
        model_sigma0_thresholds_kg_m3=thresholds,
        native_depth_m=np.asarray([1.0, 10.0]),
        comparison_depth_m=np.asarray([0.0, 10.0]),
        section_count=np.asarray(1),
        s0_section_id="FSC_North",
        s0_label="FSC North",
        s0_distance_km=np.asarray([0.0, 1.0]),
        s0_daily_dense_net_transport_sv_by_threshold=np.asarray([[1.2]]),
    )
    loaded = load_cache(path)
    assert loaded["metadata"] == metadata
    assert loaded["sections"][0]["section_id"] == "FSC_North"
    np.testing.assert_array_equal(loaded["dates"], ["2009-07-01"])
    np.testing.assert_array_equal(loaded["sections"][0]["daily_dense_net_transport_sv"], [1.2])


def test_exact_section_cache_identity_includes_calibrated_threshold() -> None:
    geometry = SectionGeometry(
        section_id="synthetic",
        label="Synthetic",
        source_distance_km=np.asarray([0.0, 1.0]),
        source_longitude=np.asarray([-2.0, -1.0]),
        source_latitude=np.asarray([61.0, 61.0]),
        distance_km=np.asarray([0.0, 1.0]),
        longitude=np.asarray([-2.0, -1.0]),
        latitude=np.asarray([61.0, 61.0]),
        normal_east=np.asarray([0.0, 0.0]),
        normal_north=np.asarray([1.0, 1.0]),
        width_m=np.asarray([500.0, 500.0]),
    )
    config = load_config("enatl")
    metadata = cache_metadata(config, [geometry])
    assert metadata["schema_version"] == 4
    assert metadata["model_sigma0_thresholds_kg_m3"] == [27.675]
    base_path = exact_sections_cache_path(config, [geometry])
    base_diagnostics = diagnostic_cache_paths(config)
    assert base_diagnostics["control_volume"].name.startswith(
        "enatl60_control_volume_budget_schema4_teos10_"
    )
    assert base_diagnostics["along_channel"].name.startswith(
        "enatl60_along_channel_schema4_teos10_"
    )

    changed = deepcopy(config)
    changed["analysis"]["model_equivalent_sigma0_threshold_kg_m3"] = 27.68
    assert exact_sections_cache_path(changed, [geometry]) != base_path
    assert diagnostic_cache_paths(changed) != base_diagnostics
