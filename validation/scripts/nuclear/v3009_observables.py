"""V3-009 evidence observables: pure functions of arrays (no TOPAS input, no transport import).

Planes relative to R80_T are applied in S8b from the recorded 2 mm grid; here the functions only
take the depth axis, the IDD / fluence curves and (for planes) an R80 value.  Not a clinical claim.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

F64 = NDArray[np.float64]
TAIL_BINS_CM = tuple(
    range(1, 11)
)  # tail bins R80 + 1 ... 10 cm (bin k = [R80 + k - 1, R80 + k) cm)
PLANE_FRACTIONS = (0.25, 0.5, 0.75, 0.95)  # of R80_T (BUILD-Z planes)


def centres(n: int, pitch_mm: float) -> F64:
    return (np.arange(n) + 0.5) * pitch_mm


def idd(energy_mev: F64) -> F64:
    """Depth-energy curve [MeV/primary per bin]: sum over the lateral axes of ``[nx, ny, nz]``."""
    a = np.asarray(energy_mev, dtype=np.float64)
    return np.asarray(a.reshape(-1, a.shape[-1]).sum(axis=0))


def distal_depth(z_mm: F64, y: F64, level: float) -> float:
    """Depth beyond the peak where ``y`` falls to ``level * max`` (linear interpolation; NaN if
    it never does)."""
    y = np.asarray(y, dtype=np.float64)
    ip = int(np.argmax(y))
    target = level * y[ip]
    for i in range(ip, y.size - 1):
        if y[i] >= target > y[i + 1]:
            t = (y[i] - target) / (y[i] - y[i + 1])
            return float(z_mm[i] + t * (z_mm[i + 1] - z_mm[i]))
    return float("nan")


def r80_r20(z_mm: F64, y: F64) -> tuple[float, float, float]:
    """``(R80, R20, R20 - R80)`` [mm] of a depth curve."""
    r80, r20 = distal_depth(z_mm, y, 0.8), distal_depth(z_mm, y, 0.2)
    return r80, r20, r20 - r80


def tail_fractions(z_mm: F64, y: F64, r80_mm: float) -> list[float]:
    """Fraction of the total of ``y`` in the tail bins R80 + (k-1) ... R80 + k cm, k = 1..10."""
    tot = float(np.sum(y))
    out = []
    for k in TAIL_BINS_CM:
        sel = (z_mm >= r80_mm + 10.0 * (k - 1)) & (z_mm < r80_mm + 10.0 * k)
        out.append(float(np.sum(y[sel])) / tot if tot > 0.0 else float("nan"))
    return out


def survival(flu_primary: F64, n_entrance: int = 3) -> F64:
    """``S(x)``: a fluence curve over its mean in the first ``n_entrance`` planes."""
    f = np.asarray(flu_primary, dtype=np.float64)
    return f / float(np.mean(f[:n_entrance]))


def plane_index(r80_mm: float, frac: float, pitch_mm: float, n: int) -> int:
    """Index of the plane (bin centre) nearest to ``frac * r80_mm``."""
    return int(np.clip(round(frac * r80_mm / pitch_mm - 0.5), 0, n - 1))


def plane_values(curve: F64, r80_mm: float, pitch_mm: float,
                 fractions: tuple[float, ...] = PLANE_FRACTIONS) -> list[float]:  # fmt: skip
    c = np.asarray(curve, dtype=np.float64)
    return [float(c[plane_index(r80_mm, f, pitch_mm, c.size)]) for f in fractions]


def lateral_second_moment(fluence_xyz: F64, x_mm: F64, y_mm: F64) -> F64:
    """Per-depth ``sum f (x^2 + y^2) / sum f`` [mm^2] of a fluence array ``[nx, ny, nz]`` about
    the beam axis (NaN where the fluence is zero)."""
    f = np.asarray(fluence_xyz, dtype=np.float64)
    r2 = x_mm[:, None] ** 2 + y_mm[None, :] ** 2
    num = np.einsum("xyz,xy->z", f, r2)
    den = f.sum(axis=(0, 1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.asarray(np.where(den > 0.0, num / den, np.nan))


def nanstd_ddof1(x: F64) -> float:
    """Sample standard deviation (ddof = 1) of the finite entries; NaN for fewer than two (no
    numpy warning).  Equal to ``np.nanstd(x, ddof=1)`` wherever that is defined."""
    v = np.asarray(x, dtype=np.float64)
    v = v[~np.isnan(v)]
    if v.size < 2:
        return float("nan")
    return float(np.std(v, ddof=1))


def nan_sem(x: F64) -> tuple[float, int]:
    """``(SEM, n_valid)`` of a per-batch derived quantity: the sample standard deviation of the
    finite values over ``sqrt(n_valid)`` (never the total batch count); NaN for ``n_valid < 2``."""
    v = np.asarray(x, dtype=np.float64)
    v = v[~np.isnan(v)]
    if v.size < 2:
        return float("nan"), int(v.size)
    return float(np.std(v, ddof=1) / np.sqrt(v.size)), int(v.size)


def batch_n_valid(rows: F64) -> NDArray[np.int64]:
    """Finite batch values per entry over the leading (batch) axis."""
    return np.asarray((~np.isnan(np.asarray(rows, dtype=np.float64))).sum(axis=0), dtype=np.int64)


def batch_se(rows: F64) -> F64:
    """Standard error of the mean over the leading (batch) axis: ``std(ddof=1) / sqrt(n_valid)`` of
    the finite values per entry, NaN where ``n_valid < 2`` (``batch_n_valid`` reports the count)."""
    r = np.asarray(rows, dtype=np.float64)
    valid = ~np.isnan(r)
    if valid.all():
        if r.shape[0] < 2:
            return np.full(r.shape[1:], np.nan)
        return np.asarray(r.std(axis=0, ddof=1) / np.sqrt(r.shape[0]))
    n = valid.sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.where(n > 0, np.nansum(r, axis=0) / np.where(n > 0, n, 1), np.nan)
        dev2 = np.where(valid, (r - mean) ** 2, 0.0)
        var = dev2.sum(axis=0) / np.where(n > 1, n - 1, 1)
        se = np.sqrt(var) / np.sqrt(np.where(n > 0, n, 1))
    return np.asarray(np.where(n > 1, se, np.nan))
