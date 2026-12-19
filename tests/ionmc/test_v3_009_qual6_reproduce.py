"""Unit tests for the QUAL-6 reproduction record helper (D3(a) input; synthetic data only)."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

_SRC = Path(__file__).resolve().parents[2] / "validation/scripts/nuclear/v3009_qual6_reproduce.py"
_spec = importlib.util.spec_from_file_location("v3009_qual6_reproduce", _SRC)
assert _spec is not None and _spec.loader is not None
mod = importlib.util.module_from_spec(_spec)
sys.modules["v3009_qual6_reproduce"] = mod
_spec.loader.exec_module(mod)


def test_identical_records_have_zero_deviation() -> None:
    rec = {"verdict": "FAIL", "n_pass": 3, "cases": [{"ours_mb": 1.5, "pass_10pct": False}]}
    dev, where = mod.max_abs_relative_deviation(dict(rec), dict(rec))
    assert dev == 0.0 and where.startswith("/")


def test_numeric_deviation_is_relative_and_located() -> None:
    a = {"cases": [{"ours_mb": 100.0, "rel_diff": -0.5}], "n_pass": 3}
    b = {"cases": [{"ours_mb": 100.0 + 2e-7, "rel_diff": -0.5}], "n_pass": 3}
    dev, where = mod.max_abs_relative_deviation(a, b)
    assert where == "/cases[0]/ours_mb" and abs(dev - 2e-9) < 1e-15


def test_skip_keys_and_string_mismatch() -> None:
    a = {"computed_at_head": "x", "verdict": "FAIL", "v": 1.0}
    b = {"computed_at_head": "y", "verdict": "FAIL", "v": 1.0}
    assert mod.max_abs_relative_deviation(a, b)[0] == 0.0
    with pytest.raises(ValueError):
        mod.max_abs_relative_deviation({"verdict": "FAIL", "v": 1.0}, {"verdict": "PASS", "v": 1.0})
    with pytest.raises(ValueError):
        mod.max_abs_relative_deviation({"v": 1.0}, {"v": 1.0, "w": 2.0})
