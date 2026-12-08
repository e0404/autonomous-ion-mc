"""V3-009 S7a: observables on synthetic arrays with known answers.  Not a clinical claim."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

spec = importlib.util.spec_from_file_location(
    "_v3009_obs",
    Path(__file__).resolve().parents[2] / "validation/scripts/nuclear/v3009_observables.py",
)
assert spec is not None and spec.loader is not None
OBS = importlib.util.module_from_spec(spec)
spec.loader.exec_module(OBS)


def test_r80_r20_linear_falloff_and_tail() -> None:
    z = OBS.centres(400, 1.0)
    y = np.where(z < 100.0, 1.0, np.clip(1.0 - (z - 100.0) / 20.0, 0.0, 1.0))
    r80, r20, w = OBS.r80_r20(z, y)
    assert abs(r80 - 104.0) < 1e-9 and abs(r20 - 116.0) < 1e-9 and abs(w - 12.0) < 1e-9
    t = OBS.tail_fractions(z, np.ones(400), 100.0)
    assert len(t) == 10 and abs(sum(t) - 100.0 / 400.0) < 1e-12 and t[0] == 0.025
    assert np.isnan(OBS.distal_depth(z, np.ones(400), 0.8))


def test_survival_planes_and_moments() -> None:
    f = np.exp(-np.arange(200) / 100.0)
    s = OBS.survival(f)
    assert abs(float(np.mean(s[:3])) - 1.0) < 1e-12
    v = OBS.plane_values(f, 200.0, 2.0)
    assert np.allclose(v, [f[OBS.plane_index(200.0, q, 2.0, 200)] for q in OBS.PLANE_FRACTIONS])
    x = OBS.centres(20, 5.0) - 50.0
    fl = np.zeros((20, 20, 2))
    fl[:, :, 0] = 1.0
    m2 = OBS.lateral_second_moment(fl, x, x)
    assert abs(m2[0] - 2.0 * float(np.mean(x**2))) < 1e-9 and np.isnan(m2[1])
    rows = np.array([[1.0, 2.0], [3.0, 4.0]])
    assert np.allclose(OBS.batch_se(rows), [1.0, 1.0])
    e = np.arange(24.0).reshape(2, 3, 4)
    assert np.array_equal(OBS.idd(e), e.sum(axis=(0, 1)))


def test_nan_guards_emit_no_warnings() -> None:
    import warnings

    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("error")
        assert np.isnan(OBS.nanstd_ddof1(np.array([np.nan, np.nan, np.nan])))  # all-NaN row
        assert np.isnan(OBS.nanstd_ddof1(np.array([1.0, np.nan])))  # a single sample
        assert np.isnan(OBS.nanstd_ddof1(np.array([])))
        assert np.isnan(OBS.batch_se(np.array([[1.0, 2.0]]))).all()  # one batch
    assert rec == []
    x = np.array([1.0, 2.0, np.nan, 4.0])
    assert OBS.nanstd_ddof1(x) == float(np.nanstd(x, ddof=1))  # values unchanged


def test_sem_uses_the_number_of_valid_batches() -> None:
    nan = float("nan")
    sem, n = OBS.nan_sem(np.array([1.0, 3.0, nan, nan]))
    assert (sem, n) == (1.0, 2)  # std 1.414 / sqrt(2), not / sqrt(4)
    sem, n = OBS.nan_sem(np.array([5.0, nan, nan]))
    assert np.isnan(sem) and n == 1
    x = np.array([1.0, 2.0, 4.0, 8.0])
    assert OBS.nan_sem(x) == (float(np.std(x, ddof=1) / 2.0), 4)  # all finite: unchanged
    rows = np.array([[1.0, 5.0, 2.0], [3.0, nan, 4.0], [nan, nan, 6.0], [nan, nan, 8.0]])
    se = OBS.batch_se(rows)
    assert se[0] == 1.0 and np.isnan(se[1]) and se[2] == float(np.std([2, 4, 6, 8], ddof=1) / 2.0)
    assert list(OBS.batch_n_valid(rows)) == [2, 1, 4]
    full = np.array([[1.0, 2.0], [3.0, 5.0], [4.0, 9.0]])
    assert np.array_equal(OBS.batch_se(full), full.std(axis=0, ddof=1) / np.sqrt(3))
