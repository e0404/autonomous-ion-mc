"""V3-009 B1.0 (plan A-8 row PY-REF): the ion + nuclear Python reference reproduces the pinned
bit-exact digests of ``tests/ionmc/data/v3_009_pyref_pin.json`` (generated before the
result-neutral event refactor).  A mismatch names the first differing output component.
Fixtures only, no physics results.  Not a clinical claim."""

from __future__ import annotations

import importlib.util
import json
import os
import sys
import warnings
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


LV = os.environ.get("IONMC_LV_TIER") == "1"


def _host_bound() -> bool:
    """True if this platform is the one the pin was recorded on; a mismatch is a skip (CI) or a
    FAIL (LV tier): the pin is host-bound, the snapshot A/B test gates every platform."""
    rec = json.loads(P.HOST_JSON.read_text())["fingerprint"]
    return bool(rec == P.fingerprint())


def _check(name: str, world: Any) -> None:
    ref = PIN["configs"][name]
    bound = _host_bound()
    if not bound and LV:
        pytest.fail(
            f"host-bound PY-REF pin: fingerprint mismatch in the LV tier: {P.fingerprint()}"
        )
    digest, comps, counters = P.compute(name, world)
    if name in EXERCISES:
        assert counters[EXERCISES[name]] > 0, f"{name} no longer exercises {EXERCISES[name]}"
    if digest != ref["digest"]:
        diff = P.all_differences(comps, ref["components"])
        if not bound:
            warnings.warn(
                f"host-bound PY-REF pin {name} ({ref['describe']}): differing components {diff}; "
                f"fingerprint {P.fingerprint()}",
                stacklevel=2,
            )
            pytest.skip(
                "host-bound PY-REF pin: fingerprint mismatch; the snapshot A/B test is the gate "
                "on this platform"
            )
        pytest.fail(
            f"PY-REF pin mismatch in {name} ({ref['describe']}): first differing component "
            f"{diff[0] if diff else '<none>'!r}; all {diff}; digest {digest} != pinned "
            f"{ref['digest']}"
        )


@pytest.mark.parametrize("name", [f"P{i}" for i in range(1, 9)])
def test_pyref_pin(name: str, world: Any) -> None:
    _check(name, world)


@pytest.mark.skipif(not LV, reason="LV tier: campaign C 250 MeV/u, real table")
def test_pyref_pin_p9_campaign_main(world: Any) -> None:
    # LV tier: the campaign pin is required evidence (plan A-8 row PY-REF); a missing table
    # FAILS the test instead of skipping it (review REVIEW-729a1c07: no skipped gate evidence).
    try:
        _check("P9", world)
    except P.TableUnavailable as exc:
        pytest.fail(f"P9 requires the campaign-2 table in IONMC_CACHE_DIR: {exc}")


def _ab(name: str, world: Any) -> None:
    from ionmc.transport import reference as live

    assert P.snapshot_sha256() == P.SNAPSHOT_SHA256, "the frozen pre-refactor snapshot changed"
    snap = P.load_snapshot_reference()
    assert snap is not live._Reference
    d_live, c_live, _ = P.compute_with(live._Reference, name, world)
    d_snap, c_snap, _ = P.compute_with(snap, name, world)
    diff = P.all_differences(c_live, c_snap)
    assert not diff and d_live == d_snap, (
        f"refactor differs from the pre-B1 snapshot in {name}: components {diff}"
    )


@pytest.mark.parametrize("name", [f"P{i}" for i in range(1, 9)])
def test_refactor_matches_pre_b1_snapshot(name: str, world: Any) -> None:
    """Platform-independent PY-REF gate: the live reference equals the frozen pre-refactor
    reference (git 27a426e4) on the same machine, bit for bit."""
    _ab(name, world)


@pytest.mark.skipif(not LV, reason="LV tier: campaign C 250 MeV/u, real table")
def test_refactor_matches_pre_b1_snapshot_p9(world: Any) -> None:
    try:
        _ab("P9", world)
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
