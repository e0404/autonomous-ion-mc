"""V3-009 S7a: the driver's frozen case/shard/seed plan (pure python).  The shard/combine
subcommands are not implemented yet.  Not a clinical claim."""

from __future__ import annotations

import importlib.util
from pathlib import Path

from ionmc import nuclear_controls as NC

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location(
    "_v3009_driver", ROOT / "validation/scripts/nuclear/v3009_driver.py"
)
assert spec is not None and spec.loader is not None
DRV = importlib.util.module_from_spec(spec)
spec.loader.exec_module(DRV)


def test_cases_are_the_frozen_table() -> None:
    assert [DRV.CASES[i] for i in range(1, 8)] == [
        ("He", 120.0), ("He", 220.0), ("C", 200.0), ("C", 400.0),
        ("O", 150.0), ("O", 300.0), ("O", 400.0),
    ]  # fmt: skip
    assert [DRV.CASES[i] for i in (8, 9, 10)] == [("He", 180.0), ("C", 300.0), ("O", 250.0)]
    assert [DRV.CASES[i] for i in (11, 12, 13)] == [("He", 220.0), ("C", 400.0), ("O", 400.0)]


def test_plan_seeds_unique_and_in_family() -> None:
    plan = DRV.shard_plan()
    seeds = [p["seed"] for p in plan]
    assert len(seeds) == len(set(seeds))
    assert all(20900000 <= s <= 20904999 for s in seeds)
    assert all(p["control"] in NC.CONTROLS for p in plan)
    assert {p["control"] for p in plan if p["unit"].startswith("case")} == {"none"}


# --- shard / combine / summarise on the synthetic table (tiny, MS off) ----------------------------
import importlib.util as _ilu  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402

import numpy as np  # noqa: E402
import pytest  # noqa: E402

SHA = "a" * 40


def _world() -> object:
    if "v3009_world" in sys.modules:
        return sys.modules["v3009_world"]
    p = Path(__file__).resolve().parent / "_v3_009_world.py"
    sp = _ilu.spec_from_file_location("v3009_world", p)
    assert sp is not None and sp.loader is not None
    mod = _ilu.module_from_spec(sp)
    sys.modules["v3009_world"] = mod
    sp.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def shards(tmp_path_factory: pytest.TempPathFactory):
    W = _world()
    mp = pytest.MonkeyPatch()
    W.get_world().patch(mp)  # type: ignore[attr-defined]
    tmp = tmp_path_factory.mktemp("cache")
    mp.setattr(DRV, "CACHE", tmp)
    mp.setattr(DRV, "git_state", lambda: (SHA, False))  # a clean tree at a fixed HEAD
    out: dict = {"files": [], "W": W, "extra": {"multiple_scattering": False}, "plans": []}
    for s in range(2):
        p = {**DRV.rehearsal_plan()[0], "unit": "case3", "control": "none", "ion": "C",
             "e_per_u": 200.0, "shard": s, "seed": 20905004 + s, "n": 4, "batches": 2}  # fmt: skip
        rec, part = DRV.run_shard(p, W.TABLE_ID, out["extra"], f"RUN-{s}")  # type: ignore[attr-defined]
        out["files"].append(DRV.write_partial(rec, part, True))
        out["plans"].append(p)
    yield out
    mp.undo()


def _combine(shards: dict, loaded: list, **kw: object) -> dict:
    """combine with the fixture's own plan as the expected plan (the synthetic shards are not
    entries of the frozen plan)."""
    kw.setdefault("planned", lambda u, r: shards["plans"])
    return DRV.combine(loaded, True, **kw)  # type: ignore[arg-type]


def _comb(shards: dict) -> dict:
    return _combine(shards, [DRV.load_partial(f) for f in shards["files"]])


def test_combine_exact_integers_ratios_and_summary(shards: dict) -> None:
    from ionmc import results
    from ionmc.config import validate

    W = shards["W"]
    loaded = [DRV.load_partial(f) for f in shards["files"]]
    c1, c2 = _comb(shards), _comb(shards)
    assert np.array_equal(c1["arrays"]["idd__batch_energy"], c2["arrays"]["idd__batch_energy"])
    res = c1["result"]
    acc = res.channel_raw.acc
    assert acc.dtype == np.int64
    for j, (_, part) in enumerate(loaded):  # integer accumulators: the shard rows, bitwise
        assert np.array_equal(acc[2 * j : 2 * j + 2], part.channel_acc)
    shard_nums = []
    for (_rec, part), p in zip(loaded, shards["plans"], strict=True):
        eff = validate(DRV.build_config(p, 4, 2, p["seed"], W.TABLE_ID, shards["extra"]))
        shard_nums.append(results._quantity_batches(DRV._finish(eff, [part])))
    qb = results._quantity_batches(res)
    for key, (num, den) in qb.items():
        assert np.array_equal(num, np.concatenate([d[key][0] for d in shard_nums], axis=0)), key
        if den is not None:
            assert np.array_equal(den, np.concatenate([d[key][1] for d in shard_nums], axis=0))
    assert c1["meta"]["combine_rule"] == "exact-int-concat-v1"
    assert c1["meta"]["run_ids"] == ["RUN-0", "RUN-1"]
    assert len(c1["meta"]["input_partial_digests"]) == 2
    sm = DRV.summarise(c1)
    assert sm["effective_control"] == "none" and sm["n"] == 8
    assert sm["seeds"] == [20905004, 20905005] and sm["run_ids"] == ["RUN-0", "RUN-1"]
    cs = sm["counters_summary"]
    assert len(cs["per_shard"]) == 2 and cs["combined"]["n_histories"] == 8
    assert len(sm["let_d_depth_curve_kev_um"]) == 400
    assert set(sm["fluence_per_z_2mm"]) == {str(z) for z in range(1, 7)}
    json.dumps(sm, default=float)


def test_lineage_and_plan_mismatches_refused(shards: dict, monkeypatch: pytest.MonkeyPatch) -> None:
    loaded = [DRV.load_partial(f) for f in shards["files"]]
    r0, r1 = loaded[0][0], loaded[1][0]

    def with1(**kw: object) -> list:
        return [loaded[0], ({**r1, **kw}, loaded[1][1])]

    cases = {
        "k": with1(sig=[["N", 0, "1.0", 0, 1]]),
        "plan": with1(plan={**r1["plan"], "e_per_u": 300.0}),
        "table": with1(table_id="other-table"),
        "effective config": with1(eff_digest="0" * 64),
        "physics_extra": with1(physics_extra={"multiple_scattering": True}),
        "code": with1(code_sha="0" * 40),
    }
    for what, bad in cases.items():
        with pytest.raises(SystemExit, match="refused"):
            _combine(shards, bad)
        assert what
    with pytest.raises(SystemExit, match="seed"):  # wrong seed for the shard slot
        _combine(shards, with1(plan={**r1["plan"], "seed": r1["plan"]["seed"] + 7}))
    with pytest.raises(SystemExit, match="control"):
        _combine(shards, with1(effective_control="sigma_r_x1p10"))
    with pytest.raises(SystemExit, match="complete planned set"):  # a prefix / missing shard
        _combine(shards, loaded[:1])
    with pytest.raises(SystemExit, match="differs from the plan in"):  # altered N
        _combine(shards, with1(plan={**r1["plan"], "n": r1["plan"]["n"] * 2}))
    with pytest.raises(SystemExit, match="differs from the plan in"):  # altered flag
        _combine(shards, with1(plan={**r1["plan"], "thin": True}))
    with monkeypatch.context() as mc:  # the code doing the assembly changed
        mc.setattr(DRV, "git_state", lambda: ("b" * 40, False))
        with pytest.raises(SystemExit, match="code sha"):
            _combine(shards, loaded)
    with monkeypatch.context() as mc:  # dirty current tree
        mc.setattr(DRV, "git_state", lambda: (SHA, True))
        with pytest.raises(SystemExit, match="dirty"):
            _combine(shards, loaded)
    with pytest.raises(SystemExit, match="complete planned set|plan"):  # the frozen plan is default
        DRV.combine(loaded, True)
    assert r0["table_id"] == shards["W"].TABLE_ID and len(r0["eff_digest"]) == 64  # type: ignore[attr-defined]


def test_tampered_partial_refused(shards: dict) -> None:
    f = shards["files"][0]
    meta = json.loads(f.read_text())
    meta["n"] = 999
    bad = f.with_name("bad-s0.json")
    bad.write_text(json.dumps(meta))
    with pytest.raises(SystemExit, match="tampered"):
        DRV.load_partial(bad)
    pkl = f.parent / meta["pkl"]
    (f.parent / "tam.pkl").write_bytes(pkl.read_bytes() + b"x")
    meta2 = json.loads(f.read_text())
    meta2["pkl"] = "tam.pkl"
    (f.parent / "tam-s0.json").write_text(json.dumps(meta2))
    with pytest.raises(SystemExit, match="tampered"):
        DRV.load_partial(f.parent / "tam-s0.json")


def test_project_and_rehearsal_plan() -> None:
    rp = DRV.rehearsal_plan()
    assert rp[0]["seed"] == 20905006 and len({p["seed"] for p in rp}) == len(rp)
    assert not {p["seed"] for p in rp} & set(DRV.SMOKE_CONSUMED)
    assert all(
        p["n"] == (100 if p["unit"] in ("case11", "case12", "case13") else 30) for p in rp[:-1]
    )
    units = {p["unit"] for p in DRV.shard_plan() if p["unit"] != "prof1"}
    rate = [{"unit": u, "throughput_hist_per_s": 1.0} for u in units]
    pr = DRV.project(rate, 16.0)
    assert pr["missing"] == []
    assert pr["hours_with_extra_controls"] > pr["hours_without_extra_controls"]


def _mf(shards: dict, *a: object, **kw: object) -> dict:
    kw.setdefault("table_request", shards["W"].TABLE_ID)
    kw.setdefault("physics_extra", shards["extra"])
    return DRV.make_manifest(True, *a, **kw)  # type: ignore[arg-type]


def _seal_setup(shards: dict, tmp: Path) -> tuple[list, Path, Path]:
    """Plan = the two synthetic shards + a PROF-1 entry; summary and prof1.json in ``out``."""
    d = shards["files"][0].parent
    out = tmp / "out"
    out.mkdir()
    prof = {**shards["plans"][0], "unit": "prof1", "shard": 0, "seed": 20905999, "n": 50}
    plan = [*shards["plans"], prof]
    sm = DRV.summarise(_comb(shards))
    (out / "summary-case3.json").write_text(json.dumps(sm, default=float))
    rec0 = DRV.load_partial(shards["files"][0])[0]
    from ionmc.config import validate

    eff = validate(DRV.build_config(prof, prof["n"], prof["batches"], prof["seed"],
                                    shards["W"].TABLE_ID, shards["extra"]))  # fmt: skip
    rec = {**rec0, "plan": prof, "eff_digest": DRV.eff_digest(eff)}  # its own 25 histories / batch
    doc = DRV.prof1_record(rec, [], 1.0, {})
    (out / "prof1.json").write_text(json.dumps(doc))
    return plan, d, out


def test_manifest_fail_closed(
    shards: dict, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    plan, d, out = _seal_setup(shards, tmp_path)
    man = _mf(shards, plan, d, out)
    assert man["code_sha"] == SHA and man["table_id"] == shards["W"].TABLE_ID  # type: ignore[attr-defined]
    assert man["seeds"] == [20905004, 20905005, 20905999]
    assert {"summary-case3.json", "prof1.json", "case3-s0.json", "case3-s1.pkl"} <= set(
        man["digests"]
    )
    with pytest.raises(SystemExit, match="missing partial"):  # a planned shard without a partial
        _mf(shards, [*plan[:2], {**plan[0], "shard": 2, "seed": 20905998}, plan[2]], d, out)
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(SystemExit, match="missing summary"):
        _mf(shards, plan, d, empty)
    (empty / "summary-case3.json").write_text((out / "summary-case3.json").read_text())
    with pytest.raises(SystemExit, match="prof1"):
        _mf(shards, plan, d, empty)
    stale = json.loads((out / "summary-case3.json").read_text())
    stale["input_partial_digests"]["case3-s0.pkl"] = "0" * 64
    (out / "summary-case3.json").write_text(json.dumps(stale))
    with pytest.raises(SystemExit, match="stale"):
        _mf(shards, plan, d, out)
    (out / "summary-case3.json").write_text(json.dumps(DRV.summarise(_comb(shards)), default=float))
    with monkeypatch.context() as mc:
        mc.setattr(DRV, "git_state", lambda: (SHA, True))
        with pytest.raises(SystemExit, match="dirty"):
            _mf(shards, plan, d, out)
    f = d / "case3-s1.json"  # tampered partial record: the digest check refuses it
    keep = f.read_text()
    meta = json.loads(keep)
    meta["table_id"] = "forged"
    f.write_text(json.dumps(meta))
    with pytest.raises(SystemExit, match="tampered"):
        _mf(shards, plan, d, out)
    f.write_text(keep)
    assert _mf(shards, plan, d, out)["seeds"] == man["seeds"]


def test_prof1_bound_to_plan_and_code(shards: dict, tmp_path: Path,
                                      monkeypatch: pytest.MonkeyPatch) -> None:  # fmt: skip
    plan, d, out = _seal_setup(shards, tmp_path)
    _mf(shards, plan, d, out)
    good = json.loads((out / "prof1.json").read_text())

    def put(**kw: object) -> None:
        (out / "prof1.json").write_text(json.dumps({**good, **kw}))

    for what, kw in {
        "wrong N": {"n": 4, "plan": {**good["plan"], "n": 4}},
        "plan mismatch": {"plan": {**good["plan"], "ion": "O"}},
        "stale code": {"code_sha": "c" * 40},
        "dirty run": {"dirty": True},
        "other table": {"table_id": "other"},
        "no digest": {"eff_digest": ""},
        "wrong seed": {"seed": 1},
        "wrong digest": {"eff_digest": "f" * 64},
        "no-ms prof1": {"physics_extra": {"multiple_scattering": True}},
        "null run id": {"run_id": None},
        "run id type": {"run_id": 7},
        "table request": {"table_request": "another-table"},
    }.items():
        put(**kw)
        with pytest.raises(SystemExit, match="prof1.json"):
            _mf(shards, plan, d, out)
        assert what
    (out / "prof1.json").write_text(json.dumps({k: v for k, v in good.items() if k != "run_id"}))
    with pytest.raises(SystemExit, match="prof1.json"):
        _mf(shards, plan, d, out)


def test_prof1_cli_refuses_other_n_and_dirty(monkeypatch: pytest.MonkeyPatch) -> None:
    with pytest.raises(SystemExit, match="planned n"):
        DRV.main(["prof1", "--rehearsal", "--n", "4"])
    monkeypatch.setattr(DRV, "git_state", lambda: (SHA, True))
    with pytest.raises(SystemExit, match="dirty"):
        DRV.main(["prof1", "--rehearsal"])


def test_rehearsal_step_order_and_file() -> None:
    steps = DRV.REHEARSAL_STEPS
    pos = {k: next(i for i, t in enumerate(steps) if t.startswith(k)) for k in
           ("shard", "combine", "prof1", "manifest", "project")}  # fmt: skip
    assert pos["shard"] < pos["combine"] < pos["manifest"]
    assert pos["prof1"] < pos["manifest"]
    doc = json.loads((ROOT / "validation/results/nuclear/v3-009/rehearsal-plan.json").read_text())
    assert doc["steps"] == list(steps)


def test_manifest_recomputes_physics_and_table(shards: dict, tmp_path: Path) -> None:
    plan, d, out = _seal_setup(shards, tmp_path)
    with pytest.raises(SystemExit, match="recomputed"):  # the plan expects the default physics
        _mf(shards, plan, d, out, physics_extra={})
    with pytest.raises(SystemExit, match="recomputed"):  # and the planned table
        _mf(shards, plan, d, out, table_request="not-the-planned-table")
    assert _mf(shards, plan, d, out)["run_ids"]["prof1"] == "RUN-0"
