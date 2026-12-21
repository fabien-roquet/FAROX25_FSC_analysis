"""Shared diagnostic definitions used by observations and eNATL60."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray


def unidirectionality(
    positive_transport: ArrayLike, negative_transport: ArrayLike
) -> NDArray[np.floating] | float:
    """Return the unidirectionality index for opposing signed transports.

    The definition is ``U = abs(T+ + T-) / (T+ + abs(T-))``. It is evaluated
    before temporal averaging: 1 denotes fully unidirectional flow and 0
    denotes exactly compensated opposing transports. Locations with no gross
    transport are returned as NaN.
    """
    positive = np.maximum(np.asarray(positive_transport, dtype=float), 0.0)
    negative_magnitude = np.maximum(
        np.abs(np.minimum(np.asarray(negative_transport, dtype=float), 0.0)), 0.0
    )
    gross = positive + negative_magnitude
    result = np.full(np.broadcast_shapes(positive.shape, negative_magnitude.shape), np.nan)
    np.divide(
        np.abs(positive - negative_magnitude),
        gross,
        out=result,
        where=gross > 0,
    )
    if result.ndim == 0:
        return float(result)
    return result
