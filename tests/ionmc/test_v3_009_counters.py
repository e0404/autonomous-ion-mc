"""V3-009 S4: the CONS-5 counters summary of an ion + nuclear run.  Not a clinical claim."""

from __future__ import annotations

import copy
import importlib.util
import math
import sys
from pathlib import Path
from typing import Any

import pytest

from ionmc import config as cfg
from ionmc.transport.run import CONS5_BOUNDS, CONS5_EXACT_ZERO, counters_summary, run_transport


def _load() -> Any:
    if "v3009_world" in sys.modules:
        return sys.modules["v3009_world"]
    p = Path(__file__).resolve().parent / "_v3_009_world.py"
    spec = importlib.util.spec_from_file_location("v3009_world", p)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_world"] = mod
    spec.loader.exec_module(mod)
    return mod


W = _load()


@pytest.fixture(scope="module")
def world() -> Any:
    return W.World3b()


@pytest.fixture
def raw(world: Any, monkeypatch: pytest.MonkeyPatch) -> Any:
    world.patch(monkeypatch)
    eff = cfg.validate(W.make_config("carbon12", n=16, e_per_u=200.0))
    return run_transport(eff)


def test_summary_is_finite_and_within_bounds(raw: Any) -> None:
    s = counters_summary(raw, 16)
    assert s["n_histories"] == 16 and s["bounds"] == {
        **CONS5_BOUNDS,
        "exact_zero": list(CONS5_EXACT_ZERO),
    }
    assert all(math.isfinite(v) and v >= 0 for v in s["fractions"].values())
    assert set(CONS5_BOUNDS) <= set(s["fractions"])
    assert CONS5_EXACT_ZERO == ("queue_overflow", "genealogy_overflow")
    assert all(s["counts"][k] == 0 for k in CONS5_EXACT_ZERO)
    assert s["within_bounds"] is True and s["violations"] == []
    assert counters_summary(type("R", (), {"raw": raw})(), 16) == s  # accepts a wrapper


def test_forced_counter_names_the_offending_key(raw: Any) -> None:
    bad = copy.deepcopy(raw)
    bad.counters["partition_failure"] = 5
    s = counters_summary(bad, 16)
    assert not s["within_bounds"] and s["violations"] == ["partition_failure"]
    bad = copy.deepcopy(raw)
    bad.tallies["fragment_above_domain_energy"] = 1e-3 * bad.tallies["initial"]
    assert counters_summary(bad, 16)["violations"] == ["fragment_above_domain_energy_fraction"]


def test_zero_histories_raises(raw: Any) -> None:
    with pytest.raises(ValueError, match="n_histories"):
        counters_summary(raw, 0)


@pytest.mark.parametrize("name", ["queue_overflow", "genealogy_overflow"])
def test_exact_zero_counters_are_violations(raw: Any, name: str) -> None:
    bad = copy.deepcopy(raw)
    bad.counters[name] = 1
    s = counters_summary(bad, 16)
    assert not s["within_bounds"] and s["violations"] == [name] and s["counts"][name] == 1
