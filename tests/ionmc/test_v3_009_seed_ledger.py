"""V3-009 S7a: the seed ledger obeys the plan section C rules and equals the driver's plan.
Pure python (no transport).  Not a clinical claim."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

from ionmc import nuclear_controls as _NC

DRV_CONTROLS = _NC.CONTROLS
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
LEDGER = ROOT / "validation/results/nuclear/v3-009/seed-ledger.json"


def _mod(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


FAM = _mod("_v3009_fam", HERE / "test_v3_009_seed_families.py")
DRV = _mod("_v3009_drv", ROOT / "validation/scripts/nuclear/v3009_driver.py")


def _campaign(n: int):
    """Context manager: the driver in campaign ``n`` (the committed ledger / rehearsal-plan file
    are the campaign-1 records until the campaign-2 entries are merged in)."""
    import contextlib

    @contextlib.contextmanager
    def cm():
        old = DRV.CAMPAIGN
        DRV.CAMPAIGN = n
        try:
            yield
        finally:
            DRV.CAMPAIGN = old

    return cm()


def _entries() -> list[dict]:
    return json.loads(LEDGER.read_text())["entries"]


def test_ledger_rules_and_windows() -> None:
    seeds = [e["seed"] for e in _entries()]
    assert len(seeds) == len(set(seeds))
    for e in _entries():
        if e["r"] is not None:
            assert e["seed"] == FAM.FRAG9_BASE + 100 * e["r"] + e["k"]
            assert e["seed"] in FAM.frag9_seeds()
        else:
            assert e["seed"] in FAM.REHEARSAL
        assert e["status"] in ("planned", "consumed")
    consumed = {e["seed"] for e in _entries() if e["status"] == "consumed"}
    planned = set()
    for c in (1, 2):
        with _campaign(c):
            planned |= {p["seed"] for p in DRV.shard_plan()}
            planned |= {p["seed"] for p in DRV.rehearsal_plan()}
    # (after ledger-bind the planned seeds of verified runs are consumed as well)
    assert consumed - planned == {20905001, 20905002, 20905003, *DRV.SMOKE_CONSUMED}


def test_ledger_equals_driver_plan() -> None:
    assert DRV.BASE == FAM.FRAG9_BASE and DRV.REHEARSAL_BASE > 20905003
    # the committed ledger = the consumed campaign-1 entries, then (once merged by the ``ledger``
    # subcommand) the planned campaign-2 entries; each part equals its campaign's plan
    with _campaign(1):
        plan1 = [p["seed"] for p in DRV.shard_plan()]
        want = DRV.ledger()["entries"]
    with _campaign(2):
        plan2 = [p["seed"] for p in DRV.shard_plan()]
        want2 = DRV.merged_ledger({"entries": want})["entries"]
    planned = [e["seed"] for e in _entries() if e["r"] is not None]
    assert planned[: len(plan1)] == plan1
    assert planned[len(plan1) :] in ([], plan2)
    want = want if len(planned) == len(plan1) else want2
    # ledger-bind adds status "consumed", run_id and provenance fields to the planned entries;
    # everything else (seed, r, k, unit, shard, purpose) is the driver's plan
    core = ("seed", "r", "k", "unit", "shard", "purpose")
    got = json.loads(LEDGER.read_text())["entries"]
    assert len(got) == len(want)
    assert [{k: e[k] for k in core} for e in got] == [{k: e[k] for k in core} for e in want]
    for g, w in zip(got, want, strict=True):
        assert g["status"] in ("planned", "consumed") and w["status"] in ("planned", "consumed")
        if w["status"] == "consumed":
            assert g["status"] == "consumed"


def test_frozen_shard_rule() -> None:
    with _campaign(1):  # (campaign 2 uses rows 21-32: see test_v3_009_driver)
        plan = DRV.shard_plan()
    main = [p for p in plan if p["unit"].startswith("case") and p["r"] == 1]
    assert [p["k"] for p in main if p["unit"] == "case3"] == [20, 21]
    assert all(p["n"] == 1500 for p in main) and len(main) == 14
    held = [p for p in plan if p["r"] == 2]
    assert [p["seed"] for p in held][:2] == [20900200, 20900201] and len(held) == 6
    assert [p["n"] for p in plan if p["unit"] == "att-C"] == [2000, 2000]
    assert [p["n"] for p in plan if p["unit"] == "case12"] == [5000, 5000]
    for unit, r, n, sh in (("buildz-C", 10, 1000, 1), ("tdfulln-O", 11, 1500, 2),
                           ("thinctl-He", 12, 1000, 1), ("att-O", 3, 2000, 2)):  # fmt: skip
        rows = [p for p in plan if p["unit"] == unit]
        assert len(rows) == sh and all(p["r"] == r and p["n"] == n for p in rows), unit
    assert {p["control"] for p in plan if p["unit"].startswith("tdfulln")} == {"none"}
    assert not any(p["nuclear"] for p in plan if p["unit"].startswith("tdfulln"))
    assert all(p["control"] in ("none", *DRV_CONTROLS) for p in plan)


def test_rehearsal_plan_file_equals_driver() -> None:
    doc = json.loads((ROOT / "validation/results/nuclear/v3-009/rehearsal-plan.json").read_text())
    with _campaign(1):  # the committed file is the campaign-1 rehearsal plan
        assert doc["units"] == json.loads(json.dumps(DRV.rehearsal_plan()))
