from __future__ import annotations

import numpy as np

from farox25_analysis.metrics import unidirectionality


def test_unidirectionality_limits() -> None:
    assert unidirectionality(2.0, 0.0) == 1.0
    assert unidirectionality(0.0, -2.0) == 1.0
    assert unidirectionality(2.0, -2.0) == 0.0
    assert np.isnan(unidirectionality(0.0, 0.0))


def test_unidirectionality_is_computed_elementwise_before_averaging() -> None:
    positive = np.array([3.0, 1.0])
    negative = np.array([-1.0, -3.0])
    result = unidirectionality(positive, negative)
    np.testing.assert_allclose(result, [0.5, 0.5])
    assert np.nanmean(result) == 0.5


def test_unidirectionality_matches_transformed_recirculation_index() -> None:
    positive = np.array([4.0, 1.0, 5.0])
    negative = np.array([-1.0, -4.0, -5.0])
    recirculation = np.minimum(positive, np.abs(negative)) / np.maximum(positive, np.abs(negative))
    expected = (1.0 - recirculation) / (1.0 + recirculation)
    np.testing.assert_allclose(unidirectionality(positive, negative), expected)
