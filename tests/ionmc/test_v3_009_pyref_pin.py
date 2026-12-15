"""V3-009 B1.0 (plan A-8 row PY-REF): the ion + nuclear Python reference reproduces the pinned
bit-exact digests of ``tests/ionmc/data/v3_009_pyref_pin.json`` (generated before the
result-neutral event refactor).  A mismatch names the first differing output component.
Fixtures only, no physics results.  Not a clinical claim."""

from __future__ import annotations

import importlib.util
import json
import os
import sys
from pathlib import Path
from typing import Any

import pytest


def _load() -> Any:
    if "v3009_pyref_pin" in sys.modules:
        return sys.modules["v3009_pyref_pin"]
    p = Path(__file__).resolve().parent / "_v3_009_pyref_pin.py"
    spec = importlib.util.spec_from_file_location("v3009_pyref_pin", p)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_pyref_pin"] = mod
    spec.loader.exec_module(mod)
    return mod


P = _load()
PIN = json.loads(P.PIN_JSON.read_text())

# the counter each control must move (a pin that did not exercise its path would be vacuous)
EXERCISES = {
    "P6": "fragment_above_domain",
    "P7": "partition_failure",
    "P8": "generation_cap_overflow",
}


@pytest.fixture(scope="module")
def world() -> Any:
    return P.world_module().World3b()


def _check(name: str, world: Any) -> None:
    ref = PIN["configs"][name]
    digest, comps, counters = P.compute(name, world)
    if name in EXERCISES:
        assert counters[EXERCISES[name]] > 0, f"{name} no longer exercises {EXERCISES[name]}"
    if digest != ref["digest"]:
        first = P.first_difference(comps, ref["components"])
        pytest.fail(
            f"PY-REF pin mismatch in {name} ({ref['describe']}): first differing component "
            f"{first!r}; digest {digest} != pinned {ref['digest']}"
        )


@pytest.mark.parametrize("name", [f"P{i}" for i in range(1, 9)])
def test_pyref_pin(name: str, world: Any) -> None:
    _check(name, world)


@pytest.mark.skipif(
    os.environ.get("IONMC_LV_TIER") != "1", reason="LV tier: campaign C 250 MeV/u, real table"
)
def test_pyref_pin_p9_campaign_main(world: Any) -> None:
    # LV tier: the campaign pin is required evidence (plan A-8 row PY-REF); a missing table
    # FAILS the test instead of skipping it (review REVIEW-729a1c07: no skipped gate evidence).
    try:
        _check("P9", world)
    except P.TableUnavailable as exc:
        pytest.fail(f"P9 requires the campaign-2 table in IONMC_CACHE_DIR: {exc}")


def test_pin_file_is_complete_and_annotated() -> None:
    assert PIN["note"] == P.NOTE and "be55995a" in PIN["note"]
    assert len(PIN["generated_at_src_tree"]) == 40
    assert PIN["numpy"] and PIN["python"]
    assert list(PIN["configs"]) == list(P.CONFIGS)  # no extra, no missing configuration
    for name, rec in PIN["configs"].items():
        n, seed = P.CONFIGS[name][1], P.CONFIGS[name][2]
        assert rec["n"] == n and rec["seed"] == seed and len(rec["digest"]) == 64, name
        assert P.stream_digest(rec["components"]) == rec["digest"], name
    assert PIN["configs"]["P9"]["seed"] == 20901801
