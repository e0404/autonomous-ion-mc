"""LET-5 capability hook (V3-009 S6b; used by the S7 evidence run): the dose-averaged LET depth
curve of all transported species of an ion + nuclear pencil result.  Not a clinical claim."""

from __future__ import annotations

from typing import Any

import numpy as np
from numpy.typing import NDArray


def let_d_depth_curve(result: Any, quantity: str = "let_d", grid: int = 0) -> NDArray[np.float64]:
    """Mean ``let_d`` (keV/um, water) along the depth (last) axis of the scoring grid, averaged
    over the lateral voxels with a positive value (NaN for a depth bin without one)."""
    mean = np.asarray(result.grids[grid].quantities[quantity].mean, dtype=np.float64)
    flat = mean.reshape(-1, mean.shape[-1])
    with np.errstate(invalid="ignore"):
        return np.asarray(np.nanmean(np.where(flat > 0.0, flat, np.nan), axis=0))
