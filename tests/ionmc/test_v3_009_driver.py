"""V3-009 S7a: the driver's frozen case/shard/seed plan (pure python).  The shard/combine
subcommands are not implemented yet.  Not a clinical claim."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest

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
import sys  # noqa: E402

import numpy as np  # noqa: E402

SHA = "a" * 40
EXTRA = {"multiple_scattering": False}
WRONG_EXTRA = {
    "multiple_scattering": False,
    "straggling": False,
}  # loadable, but not the frozen one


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


def _plans() -> list:
    return [
        {**DRV.rehearsal_plan()[0], "unit": "case3", "control": "none", "ion": "C",
         "e_per_u": 200.0, "shard": s, "seed": 20905004 + s, "n": 4, "batches": 2}
        for s in range(2)
    ]  # fmt: skip


@pytest.fixture(scope="module")
def shards(tmp_path_factory: pytest.TempPathFactory):
    """Two tiny shards of a synthetic unit (frozen constants patched to the synthetic table) and
    a consistently wrong set (loadable but unplanned physics)."""
    W = _world()
    mp = pytest.MonkeyPatch()
    W.get_world().patch(mp)  # type: ignore[attr-defined]
    mp.setattr(DRV, "EVIDENCE_TABLE_ID", W.TABLE_ID)  # type: ignore[attr-defined]
    mp.setattr(DRV, "EVIDENCE_PHYSICS_EXTRA", EXTRA)
    mp.setattr(DRV, "A7_FROZEN_CAP", 6)  # synthetic: the engine cap (candidate 6)
    mp.setattr(DRV, "A7_FROZEN_SRC_TREE", DRV.git_src_tree())  # synthetic: the current tree
    # the probe-summary binding is pinned in test_v3_009_capprobe (synthetic table: other digest)
    mp.setattr(DRV, "require_a7_probe_binding", lambda *a, **k: None)
    mp.setattr(DRV, "git_state", lambda: (SHA, False))  # a clean tree at a fixed HEAD
    mp.setattr(DRV, "_git_status", lambda untracked: [])  # (the real checks: see the seal tests)
    mp.setattr(DRV, "HOST_ENV_APPLIED_BEFORE_NUMPY", True)  # (the fresh-process test proves it)
    mp.setattr(DRV, "THREAD_PROBE", dict(DRV.FROZEN_THREAD_PROBE))  # (fresh-process test below)
    for k, v in DRV.HOST_ENV.items():  # the frozen host environment (restored by mp.undo())
        mp.setenv(k, str(DRV.ROOT / v) if k == "IONMC_CACHE_DIR" else v)
    out: dict = {"W": W, "plans": _plans()}
    for tag, kw in (("good", {}), ("wrong", {"_unplanned_physics": WRONG_EXTRA})):
        stage = tmp_path_factory.mktemp(f"stage-{tag}")
        out[tag] = [
            DRV.write_partial(*DRV.run_shard(p, **kw), True, stage) for p in out["plans"]
        ]  # fmt: skip
    out["files"] = out["good"]
    yield out
    mp.undo()


RUNS = {0: "RUN-t", 1: "RUN-t"}


def _combine(shards: dict, loaded: list, **kw: object) -> dict:
    kw.setdefault("planned", lambda u, r: shards["plans"])
    kw.setdefault("run_ids", RUNS)
    return DRV.combine(loaded, True, **kw)  # type: ignore[arg-type]


def _comb(shards: dict) -> dict:
    return _combine(shards, [DRV.load_partial(f) for f in shards["good"]])


def test_combine_exact_integers_ratios_and_summary(shards: dict) -> None:
    from ionmc import results
    from ionmc.config import validate

    loaded = [DRV.load_partial(f) for f in shards["good"]]
    c1, c2 = _comb(shards), _comb(shards)
    assert np.array_equal(c1["arrays"]["idd__batch_energy"], c2["arrays"]["idd__batch_energy"])
    res = c1["result"]
    acc = res.channel_raw.acc
    assert acc.dtype == np.int64
    for j, (_, part) in enumerate(loaded):  # integer accumulators: the shard rows, bitwise
        assert np.array_equal(acc[2 * j : 2 * j + 2], part.channel_acc)
    shard_nums = []
    for (_rec, part), p in zip(loaded, shards["plans"], strict=True):
        eff = validate(DRV.build_config(p, 4, 2, p["seed"], DRV.EVIDENCE_TABLE_ID, EXTRA))
        shard_nums.append(results._quantity_batches(DRV._finish(eff, [part])))
    qb = results._quantity_batches(res)
    for key, (num, den) in qb.items():
        assert np.array_equal(num, np.concatenate([d[key][0] for d in shard_nums], axis=0)), key
        if den is not None:
            assert np.array_equal(den, np.concatenate([d[key][1] for d in shard_nums], axis=0))
    assert c1["meta"]["combine_rule"] == "exact-int-concat-v1"
    assert c1["meta"]["run_ids"] == ["RUN-t", "RUN-t"]
    assert len(c1["meta"]["input_partial_digests"]) == 2
    sm = DRV.summarise(c1)
    assert sm["effective_control"] == "none" and sm["n"] == 8
    assert sm["seeds"] == [20905004, 20905005] and sm["run_ids"] == ["RUN-t", "RUN-t"]
    cs = sm["counters_summary"]
    assert len(cs["per_shard"]) == 2 and cs["combined"]["n_histories"] == 8
    assert len(sm["let_d_depth_curve_kev_um"]) == 400
    assert set(sm["fluence_per_z_2mm"]) == {str(z) for z in range(1, 7)}
    json.dumps(sm, default=float)


def test_lineage_plan_and_frozen_config_mismatches_refused(
    shards: dict, monkeypatch: pytest.MonkeyPatch
) -> None:
    loaded = [DRV.load_partial(f) for f in shards["good"]]
    r1 = loaded[1][0]

    def with1(**kw: object) -> list:
        return [loaded[0], ({**r1, **kw}, loaded[1][1])]

    cases = {
        "k": with1(sig=[["N", 0, "1.0", 0, 1]]),
        "plan": with1(plan={**r1["plan"], "e_per_u": 300.0}),
        "table": with1(table_id="other-table"),
        "effective config": with1(eff_digest="0" * 64),
        "physics_extra": with1(physics_extra={"multiple_scattering": True}),
        "table request": with1(table_request="another-table"),
        "code": with1(code_sha="0" * 40),
        "host env": with1(host_env={**DRV.HOST_ENV, "IONMC_SINGLE_PROCESS": "0"}),
        "numpy first": with1(host_env_before_numpy=False),
        "threads": with1(thread_probe={**DRV.FROZEN_THREAD_PROBE, "threads": 8}),
        "no probe": with1(thread_probe=None),
        "other method": with1(thread_probe={**DRV.FROZEN_THREAD_PROBE, "method": "other"}),
        "other shape": with1(thread_probe={**DRV.FROZEN_THREAD_PROBE, "blas_shape": [8, 8]}),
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
        _combine(shards, loaded[:1], run_ids={0: "RUN-t"})
    with pytest.raises(SystemExit, match="differs from the plan in"):  # altered N
        _combine(shards, with1(plan={**r1["plan"], "n": r1["plan"]["n"] * 2}))
    with pytest.raises(SystemExit, match="differs from the plan in"):  # altered flag
        _combine(shards, with1(plan={**r1["plan"], "thin": True}))
    for ids in (None, {0: "RUN-t"}, {0: "RUN-t", 1: ""}):  # not bound to signed host runs
        with pytest.raises(SystemExit, match="signed host runs"):
            _combine(shards, loaded, run_ids=ids)
    with monkeypatch.context() as mc:  # the code doing the assembly changed
        mc.setattr(DRV, "git_state", lambda: ("b" * 40, False))
        with pytest.raises(SystemExit, match="not an ancestor"):
            _combine(shards, loaded)
    with monkeypatch.context() as mc:  # dirty current tree
        mc.setattr(DRV, "git_state", lambda: (SHA, True))
        with pytest.raises(SystemExit, match="not clean"):
            _combine(shards, loaded)
    with pytest.raises(SystemExit, match="complete planned set|plan"):  # the frozen plan is default
        DRV.combine(loaded, True, run_ids=RUNS)
    # a consistently wrong set (loadable table, unplanned physics) is refused
    with pytest.raises(SystemExit, match="frozen evidence configuration"):
        _combine(shards, [DRV.load_partial(f) for f in shards["wrong"]])
    with monkeypatch.context() as mc:  # ... and so is the good set under another frozen table
        mc.setattr(DRV, "EVIDENCE_TABLE_ID", "some-other-table")
        with pytest.raises(SystemExit, match="frozen evidence configuration"):
            _combine(shards, loaded)


def test_tampered_partial_refused(shards: dict) -> None:
    f = shards["good"][0]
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
    assert rp[0]["seed"] == DRV.REHEARSAL2_BASE == 20905100
    assert len({p["seed"] for p in rp}) == len(rp)
    assert not {p["seed"] for p in rp} & set(DRV.SMOKE_CONSUMED)
    thin = ("case11", "case12", "case13", "case19", "case20", "case21")
    assert all(p["n"] == (100 if p["unit"] in thin else 30) for p in rp[:-1])
    units = {p["unit"] for p in DRV.shard_plan() if p["unit"] != "prof1"}
    rate = [{"unit": u, "throughput_hist_per_s": 1.0} for u in units]
    pr = DRV.project(rate, 16.0)
    assert pr["missing"] == []
    assert pr["hours_with_extra_controls"] > pr["hours_without_extra_controls"]


def _grade_module() -> object:
    """The grader module, loaded by path."""
    g_spec = importlib.util.spec_from_file_location(
        "_v3009_grade_for_cons5", ROOT / "validation/scripts/nuclear/v3009_grade.py"
    )
    assert g_spec is not None and g_spec.loader is not None
    g = importlib.util.module_from_spec(g_spec)
    g_spec.loader.exec_module(g)
    return g


def test_cons5_frozen_constants_match_the_grader_and_the_engine() -> None:
    from ionmc.transport import run as R

    g = _grade_module()
    assert DRV.CONS5_FROZEN_BOUNDS == g.FROZEN_BOUNDS == R.CONS5_BOUNDS
    assert DRV.CONS5_FROZEN_EXACT_ZERO == g.FROZEN_EXACT_ZERO == R.CONS5_EXACT_ZERO
    assert {**DRV.CONS5_FROZEN_BOUNDS,
            "exact_zero": list(DRV.CONS5_FROZEN_EXACT_ZERO)} == g.FROZEN_STORED_BOUNDS  # fmt: skip


def _valid_counters_summary(n: int, **counts: int) -> dict:
    """A ``counters_summary()``-shaped ``{"combined": ...}`` for n histories (full schema)."""
    cnt = dict.fromkeys(DRV.CONS5_COUNT_KEYS, 0)
    cnt.update(counts)
    fr = {k: cnt[k] / n for k in DRV.CONS5_FRACTION_KEYS if k in cnt}
    fr["fragment_above_domain_energy_fraction"] = 0.0
    viol = [k for k, b in DRV.CONS5_FROZEN_BOUNDS.items() if fr[k] > b]
    viol += [k for k in DRV.CONS5_FROZEN_EXACT_ZERO if cnt[k] != 0]
    return {"combined": {
        "n_histories": n, "counts": cnt, "fractions": fr, "report_only": {},
        "bounds": {**DRV.CONS5_FROZEN_BOUNDS, "exact_zero": list(DRV.CONS5_FROZEN_EXACT_ZERO)},
        "violations": sorted(viol), "within_bounds": not viol}}  # fmt: skip


def test_project_reports_the_cons5_table() -> None:
    reh_n = {u: sum(p["n"] for p in DRV.rehearsal_plan() if p["unit"] == u)
             for u in {p["unit"] for p in DRV.rehearsal_plan()}}  # fmt: skip

    def comb(unit: str = "case1", **counts: int) -> dict:
        return _valid_counters_summary(reh_n[unit], **counts)["combined"]

    def summ(unit: str, c: dict | None, n: object = None) -> dict:
        d: dict = {"unit": unit, "n": reh_n[unit] if n is None else n, "throughput_hist_per_s": 1.0}
        if c is not None:
            d["counters_summary"] = {"combined": c}
        return d

    pr = DRV.project([summ("case1", comb()),
                      summ("case2", comb("case2", partition_failure=1, queue_overflow=1)),
                      summ("tdfulln-C", None)], 16.0)  # fmt: skip
    t = pr["cons5"]
    assert t["case1"]["within_bounds"] is True and t["case1"]["violations"] == {}
    assert t["case2"]["within_bounds"] is False and "error" not in t["case2"]
    assert t["case2"]["violations"] == {"partition_failure": 1 / reh_n["case2"],
                                        "queue_overflow": 1}  # fmt: skip
    assert t["tdfulln-C"] == {"n": reh_n["tdfulln-C"], "within_bounds": None, "nuclear_off": True}
    assert pr["cons5_all_within_bounds"] is False  # (i) incomplete: the other units are missing
    planned = {p["unit"]: p["nuclear"] for p in DRV.shard_plan() if p["unit"] != "prof1"}
    assert pr["cons5_missing"] == sorted(set(planned) - {"case1", "case2", "tdfulln-C"})

    def full(**over: dict) -> list[dict]:
        out = []
        for u, nuc in planned.items():
            out.append(over.get(u) or summ(u, comb(u) if nuc else None))
        return out

    ok = DRV.project(full(), 16.0)  # (ii) complete
    assert ok["cons5_all_within_bounds"] is True and ok["cons5_missing"] == []
    nuc_unit = next(u for u, nuc in planned.items() if nuc)
    no_cs = DRV.project(full(**{nuc_unit: summ(nuc_unit, None)}), 16.0)  # (iii)
    assert no_cs["cons5_all_within_bounds"] is False
    assert "no counters_summary" in no_cs["cons5"][nuc_unit]["error"]
    bad = comb(nuc_unit, partition_failure=1)
    bad["within_bounds"] = True  # (iv) the summary's own flag disagrees with the counters
    dis = DRV.project(full(**{nuc_unit: summ(nuc_unit, bad)}), 16.0)
    assert dis["cons5_all_within_bounds"] is False
    assert "disagrees" in dis["cons5"][nuc_unit]["error"]

    def malformed(edit: object) -> dict:
        c = comb(nuc_unit)
        edit(c)  # type: ignore[operator]
        return DRV.project(full(**{nuc_unit: summ(nuc_unit, c)}), 16.0)

    def drop_wb(c: dict) -> None:
        del c["within_bounds"]

    cases = {
        "foreign bounds": lambda c: c.update(bounds={"exact_zero": []}),
        "empty fractions": lambda c: c.update(fractions={}),
        "empty counts": lambda c: c.update(counts={}),
        "missing within_bounds": drop_wb,
        "non-bool within_bounds": lambda c: c.update(within_bounds=1),
        "nan fraction": lambda c: c["fractions"].update(partition_failure=float("nan")),
        "wrong n_histories": lambda c: c.update(n_histories=11),
        "inconsistent fraction": lambda c: c["fractions"].update(partition_failure=0.5),
        "negative count": lambda c: c["counts"].update(partition_failure=-1),
        "bool count": lambda c: c["counts"].update(partition_failure=False),
    }
    for name, edit in cases.items():
        res = malformed(edit)
        assert res["cons5"][nuc_unit]["within_bounds"] is False, name
        assert res["cons5"][nuc_unit]["error"], name
        assert res["cons5_all_within_bounds"] is False, name
    # (v) the summary's n: a float equal to the integer count, a bool, or a count that is neither
    # the planned rehearsal total is an error (REVIEW-03b14c05); the planned EVIDENCE total is
    # refused as well: project is a rehearsal-only gate (REVIEW-360fa12a)
    for name, n_bad in (("float n", float(reh_n[nuc_unit])), ("bool n", True),
                        ("unplanned n", reh_n[nuc_unit] + 1)):  # fmt: skip
        res = DRV.project(full(**{nuc_unit: summ(nuc_unit, comb(nuc_unit), n=n_bad)}), 16.0)
        assert res["cons5"][nuc_unit]["within_bounds"] is False, name
        assert "planned" in res["cons5"][nuc_unit]["error"], name
        assert res["cons5_all_within_bounds"] is False, name
    ev_n = sum(p["n"] for p in DRV.shard_plan() if p["unit"] == nuc_unit)
    ev = _valid_counters_summary(ev_n)["combined"]  # the planned evidence total is rejected
    res = DRV.project(full(**{nuc_unit: summ(nuc_unit, ev, n=ev_n)}), 16.0)
    assert res["cons5"][nuc_unit]["within_bounds"] is False
    assert "rehearsal" in res["cons5"][nuc_unit]["error"]
    assert res["cons5_all_within_bounds"] is False
    # (vi) a nuclear-off unit carrying counters is an error, not a silent None
    off_unit = next(u for u, nuc in planned.items() if not nuc)
    res = DRV.project(full(**{off_unit: summ(off_unit, comb(off_unit))}), 16.0)
    assert res["cons5"][off_unit]["within_bounds"] is False
    assert "nuclear-off" in res["cons5"][off_unit]["error"]
    assert res["cons5_all_within_bounds"] is False


def test_cli_has_no_table_physics_or_run_id_option() -> None:
    for argv in (["shard", "--unit", "case3", "--table-id", "x"],
                 ["shard", "--unit", "case3", "--no-ms"],
                 ["shard", "--unit", "case3", "--run-id", "RUN-1"],
                 ["manifest", "--table-id", "x"],
                 ["prof1", "--run-id", "RUN-1"]):  # fmt: skip
        with pytest.raises(SystemExit) as e:
            DRV.main(argv)
        assert e.value.code == 2, argv


# --- binding to signed host runs ------------------------------------------------------------------
def _prof(shards: dict) -> dict:
    from ionmc.config import validate

    prof = {**shards["plans"][0], "unit": "prof1", "shard": 0, "seed": 20905999, "n": 50}
    eff = validate(DRV.build_config(prof, 50, 2, prof["seed"], DRV.EVIDENCE_TABLE_ID, EXTRA))
    rec = {
        **DRV.load_partial(shards["good"][0])[0],
        "plan": prof,
        "eff_digest": DRV.eff_digest(eff),
    }
    return {"plan": prof, "doc": DRV.prof1_record(rec, [], 1.0, {})}


def _rid(entry: dict) -> str:
    return "RUN-prof1" if entry["unit"] == "prof1" else f"RUN-{entry['unit']}-s{entry['shard']}"


@pytest.fixture
def fake(shards: dict, tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """A fake worktree with one published, signed host run per planned artifact."""
    from infrastructure.experiment_v3 import attest

    key, other = attest.generate_keypair(), attest.generate_keypair()
    trust = json.dumps(
        {"host-runner": [{"key_id": key.key_id, "public_key": key.public_key.hex()}]}
    ).encode()  # the trust file AT HEAD (the worktree copy is never read)
    real = DRV._git_show
    heads: dict[str, bytes] = {DRV.TRUST_REL: trust}
    monkeypatch.setattr(DRV, "_git_show", lambda rel: heads[rel] if rel in heads else real(rel))
    monkeypatch.setattr(DRV, "ROOT", tmp_path)
    monkeypatch.setattr(DRV, "_git_blob", lambda sha, rel: "b" * 40)
    pr = _prof(shards)
    plan = [*shards["plans"], pr["plan"]]
    _, _, r2 = DRV._host_modules()

    def build(prof_doc: dict | None = None, sign: bool = True, dup: bool = False,
              argv_for: object = None, stage: list | None = None, summary: bool = True,
              signer: object = None, **over: object) -> Path:  # fmt: skip
        import shutil

        gen = tmp_path / "validation" / "generated"
        hr = tmp_path / ".ionmc-cache" / "host-run-records"
        shutil.rmtree(gen, ignore_errors=True)
        shutil.rmtree(hr, ignore_errors=True)
        hr.mkdir(parents=True)
        stage = stage if stage is not None else shards["good"]
        for e, entry in enumerate(plan):
            rids = [_rid(entry)] + (["RUN-dup"] if dup and e == 0 else [])
            for rid in rids:
                d = gen / rid / "v3009" / "rehearsal"
                d.mkdir(parents=True, exist_ok=True)
                if entry["unit"] == "prof1":
                    (d / "prof1.json").write_text(json.dumps(prof_doc or pr["doc"]))
                else:
                    f = stage[entry["shard"]]
                    shutil.copy(f, d / f.name)
                    shutil.copy(f.with_suffix(".pkl"), d / f.with_suffix(".pkl").name)
                digest, _ = r2.published_manifest(tmp_path, rid)
                argv = DRV.expected_argv(entry, True) if argv_for is None else argv_for(entry)
                rec = {"schema_version": 1, "run_id": rid, "task_id": "V3-009", "sha": SHA,
                       "sha_after": SHA, "succeeded": True, "exit_code": 0, "timed_out": False,
                       "dirty_before": False, "dirty_after": False,
                       "committed_state_unchanged": True,
                       "output_manifest_sha256": digest}  # fmt: skip
                if argv is not None:
                    rec["argv"] = argv
                rec.update(over)
                if sign:
                    rec = attest.sign_record(rec, signer or key, "host-runner")
                (hr / f"{rid}.json").write_text(json.dumps(rec))
        sm = tmp_path / "summaries"
        shutil.rmtree(sm, ignore_errors=True)
        sm.mkdir()
        if summary:
            loaded = [DRV.load_partial(f) for f in shards["good"]]
            ids = {0: _rid(plan[0]), 1: _rid(plan[1])}
            c = DRV.combine(loaded, True, planned=lambda u, r: shards["plans"], run_ids=ids)
            (sm / "summary-case3.json").write_text(json.dumps(DRV.summarise(c), default=float))
        return gen

    def ledger(mutate: object = None, disk: bytes | None = None, bound: bool = True) -> None:
        """Commit (HEAD) a ledger for the plan; ``bound=False`` leaves run_id None (pre-bind)."""
        ents = [{"seed": e["seed"], "unit": e["unit"], "shard": e["shard"], "status": "consumed",
                 "run_id": _rid(e) if bound else None} for e in plan]  # fmt: skip
        if mutate is not None:
            ents = mutate(ents)  # type: ignore[operator]
        doc = json.dumps({"entries": ents}, indent=1).encode()
        heads[DRV.LEDGER_REL] = doc
        f = tmp_path / DRV.LEDGER_REL
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_bytes(doc if disk is None else disk)

    ns = SimpleNamespace(build=build, plan=plan, tmp=tmp_path, pr=pr, key=key, other=other)
    ns.ledger = ledger
    ledger()  # the default: a bound ledger at HEAD
    return ns


def _cu(fake: object, **kw: object) -> dict:
    return DRV.combine_unit("case3", True, planned=lambda u, r: _plans(), **kw)  # type: ignore[arg-type]


def test_combine_unit_binds_to_signed_runs_and_refuses_otherwise(
    shards: dict, fake: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    fake.build()
    assert _cu(fake)["meta"]["run_ids"] == ["RUN-case3-s0", "RUN-case3-s1"]
    plan0 = fake.plan[0]
    cases = {
        "unsigned": {"sign": False},
        "untrusted key": {"signer": fake.other},
        "another task": {"task_id": "V3-X1"},
        "another sha": {"sha": "b" * 40, "sha_after": "b" * 40},
        "another run id": {"run_id": "RUN-Z"},
        "failed": {"succeeded": False},
        "timed out": {"timed_out": True},
        "dirty": {"dirty_after": True},
        "exit code": {"exit_code": 1},
        "sha after": {"sha_after": "c" * 40},
        "committed state": {"committed_state_unchanged": False},
        "missing argv": {"argv_for": lambda e: None},
        "alternative command": {"argv_for": lambda e: ["python", "evil.py"]},
        "extra option": {"argv_for": lambda e: [*DRV.expected_argv(e, True), "--n", "1"]},
        "evidence argv in rehearsal": {"argv_for": lambda e: DRV.expected_argv(e, False)},
        "wrong shard": {
            "argv_for": lambda e: DRV.expected_argv({**e, "shard": 1 - e["shard"]}, True)
        },
    }  # fmt: skip
    for what, kw in cases.items():
        fake.build(**kw)
        with pytest.raises(SystemExit, match="refused"):
            _cu(fake)
        assert what
    fake.build()
    (fake.tmp / ".ionmc-cache/host-run-records/RUN-case3-s0.json").unlink()
    with pytest.raises(SystemExit, match="no host-run record"):
        _cu(fake)
    fake.build()
    art = fake.tmp / "validation/generated/RUN-case3-s0/v3009/rehearsal/case3-s0.pkl"
    art.write_bytes(art.read_bytes() + b"x")  # tampered after publication
    with pytest.raises(SystemExit, match="refused"):
        _cu(fake)
    fake.build(dup=True)  # the same artifacts published by two runs
    with pytest.raises(SystemExit, match="ambiguous"):
        _cu(fake)
    fake.build()
    with monkeypatch.context() as mc:  # HEAD is not the signed sha
        mc.setattr(DRV, "git_state", lambda: ("d" * 40, False))
        with pytest.raises(SystemExit, match="refused"):
            _cu(fake)
    assert plan0


def test_verification_inputs_pinned_to_head(fake: object, monkeypatch: pytest.MonkeyPatch) -> None:
    assert {"infrastructure", "tests/ionmc", "src", "validation/scripts"} <= set(DRV.DIRTY_PATHS)
    fake.build()
    real = DRV._git_show
    for rel in DRV.VERIFIER_RELS:  # an edited verifier module
        with monkeypatch.context() as mc:
            mc.setattr(DRV, "_git_show", lambda r, rel=rel: b"edited" if r == rel else real(r))
            with pytest.raises(SystemExit, match="differs from its HEAD blob"):
                _cu(fake)
    # the worktree trust file is never read: appending a key on disk changes nothing
    (fake.tmp / "infrastructure/keys").mkdir(parents=True)
    (fake.tmp / DRV.TRUST_REL).write_text(
        json.dumps(
            {
                "host-runner": [
                    {"key_id": fake.other.key_id, "public_key": fake.other.public_key.hex()}
                ]
            }
        )
    )
    fake.build(signer=fake.other)
    with pytest.raises(SystemExit, match="unverified"):
        _cu(fake)


def test_real_head_pins_load() -> None:
    assert "host-runner" in DRV.pinned_trust()


def _mf(fake: object, **kw: object) -> dict:
    kw.setdefault("summaries", fake.tmp / "summaries")  # type: ignore[attr-defined]
    return DRV.make_manifest(True, fake.plan, **kw)  # type: ignore[attr-defined,arg-type]


def test_manifest_fail_closed(shards: dict, fake: object, monkeypatch: pytest.MonkeyPatch) -> None:
    fake.build()
    man = _mf(fake)
    assert man["code_sha"] == SHA and man["table_id"] == shards["W"].TABLE_ID  # type: ignore[attr-defined]
    assert man["seeds"] == [20905004, 20905005, 20905999]
    assert man["run_ids"] == {"case3-s0": "RUN-case3-s0", "case3-s1": "RUN-case3-s1",
                              "prof1": "RUN-prof1"}  # fmt: skip
    assert set(man["host_records"]) == set(man["run_ids"].values())
    assert "RUN-prof1/prof1.json" in man["digests"]
    assert "summary/summary-case3.json" in man["digests"]
    sm = fake.tmp / "summaries" / "summary-case3.json"
    good = sm.read_text()
    with pytest.raises(SystemExit, match="missing summary"):
        _mf(fake, summaries=fake.tmp / "nowhere")
    doc = json.loads(good)
    idd = list(doc["idd_mev_per_primary_1mm"])
    idd[10] *= 1.0001
    for what, new in {
        "altered observable": {**doc, "idd_mev_per_primary_1mm": idd},
        "valid false": {**doc, "valid": False},
        "field removed": {k: v for k, v in doc.items() if k != "r80_mm"},
        "stale digests": {**doc, "input_partial_digests": {"x.pkl": "0" * 64}},
    }.items():
        sm.write_text(json.dumps(new, default=float))
        with pytest.raises(SystemExit, match="refused"):
            _mf(fake)
        assert what
    sm.write_text(good)
    with monkeypatch.context() as mc:
        mc.setattr(DRV, "git_state", lambda: (SHA, True))
        with pytest.raises(SystemExit, match="not clean"):
            _mf(fake)
    bigger = [*fake.plan[:2], {**fake.plan[0], "shard": 2, "seed": 20905998}, fake.plan[2]]  # type: ignore[attr-defined]
    with pytest.raises(SystemExit, match="missing"):  # a planned shard without a published partial
        DRV.make_manifest(True, bigger, summaries=fake.tmp / "summaries")  # type: ignore[attr-defined]
    j = fake.tmp / "validation/generated/RUN-case3-s1/v3009/rehearsal/case3-s1.json"  # type: ignore[attr-defined]
    meta = json.loads(j.read_text())
    meta["table_id"] = "forged"
    j.write_text(json.dumps(meta))  # tampered after publication
    with pytest.raises(SystemExit, match="refused"):
        _mf(fake)


def test_manifest_consistently_wrong_set_refused(shards: dict, fake: object) -> None:
    """Partials internally consistent but produced with unplanned physics."""
    fake.build(stage=shards["wrong"], summary=False)  # type: ignore[attr-defined]
    with pytest.raises(SystemExit, match="frozen"):
        _mf(fake, summaries=fake.tmp)  # type: ignore[attr-defined]


def test_prof1_bound_to_plan_and_code(shards: dict, fake: object) -> None:
    good = fake.pr["doc"]  # type: ignore[attr-defined]
    for what, kw in {
        "wrong N": {"n": 4, "plan": {**good["plan"], "n": 4}},
        "plan mismatch": {"plan": {**good["plan"], "ion": "O"}},
        "stale code": {"code_sha": "c" * 40},
        "dirty run": {"dirty": True},
        "other table": {"table_id": "other"},
        "no digest": {"eff_digest": ""},
        "wrong digest": {"eff_digest": "f" * 64},
        "wrong seed": {"seed": 1},
        "physics": {"physics_extra": WRONG_EXTRA},
        "table request": {"table_request": "another-table"},
    }.items():
        fake.build(prof_doc={**good, **kw})  # type: ignore[attr-defined]
        with pytest.raises(SystemExit, match="refused"):
            _mf(fake)
        assert what
    fake.build(prof_doc={k: v for k, v in good.items() if k != "wall_s"})  # type: ignore[attr-defined]
    with pytest.raises(SystemExit, match="prof1.json"):
        _mf(fake)
    fake.build()  # type: ignore[attr-defined]
    assert _mf(fake)["run_ids"]["prof1"] == "RUN-prof1"


def test_prof1_cli_refuses_other_n_and_dirty(monkeypatch: pytest.MonkeyPatch) -> None:
    for k in DRV.HOST_ENV:  # recorded for restoration: main() sets them unconditionally
        monkeypatch.setenv(k, "x")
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


def test_main_applies_host_env_and_records_it(monkeypatch: pytest.MonkeyPatch) -> None:
    import os

    for k in DRV.HOST_ENV:
        monkeypatch.setenv(k, "wrong")
    monkeypatch.setattr(sys, "path", list(sys.path))
    with pytest.raises(SystemExit, match="planned n"):
        DRV.main(["prof1", "--rehearsal", "--n", "4"])  # refused after the bootstrap
    assert DRV.observed_host_env() == DRV.HOST_ENV
    assert os.environ["IONMC_CACHE_DIR"] == str(DRV.ROOT / ".ionmc-cache/ionmc-data")
    assert sys.path[0] == str(DRV.REPO_ROOT / "src")


def test_host_env_mismatch_refused_by_combine_and_manifest(
    shards: dict, fake: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    fake.build()  # type: ignore[attr-defined]
    bad = {**DRV.HOST_ENV, "IONMC_SINGLE_PROCESS": "0"}
    monkeypatch.setattr(DRV, "HOST_ENV", bad)
    with pytest.raises(SystemExit, match="host environment"):
        _cu(fake)
    with pytest.raises(SystemExit, match="refused"):
        _mf(fake)


def test_driver_imports_without_venv_activation() -> None:
    import os
    import subprocess

    r = subprocess.run(
        [sys.executable, DRV.DRIVER_REL, "--help"], cwd=DRV.REPO_ROOT,
        env={"PATH": os.environ["PATH"]}, capture_output=True, text=True, check=False,
    )  # fmt: skip
    assert r.returncode == 0 and "usage" in r.stdout, r.stderr


def test_ledger_bound_to_verified_runs(shards: dict, fake: object) -> None:
    import hashlib

    fake.build()  # type: ignore[attr-defined]
    man = _mf(fake)
    assert (
        man["ledger_sha256"]
        == hashlib.sha256(
            (fake.tmp / DRV.LEDGER_REL).read_bytes()  # type: ignore[attr-defined]
        ).hexdigest()
    )
    head = (fake.tmp / DRV.LEDGER_REL).read_bytes()  # type: ignore[attr-defined]
    fake.ledger(disk=head + b" ")  # type: ignore[attr-defined]  # on-disk ledger edited
    with pytest.raises(SystemExit, match="differs from HEAD"):
        _mf(fake)
    cases = {
        "run id": lambda e: [
            {**x, "run_id": "RUN-other"} if i == 0 else x for i, x in enumerate(e)
        ],
        "missing seed": lambda e: e[1:],
        "not consumed": lambda e: [
            {**x, "status": "planned"} if i == 1 else x for i, x in enumerate(e)
        ],
        "unbound": lambda e: [{**x, "run_id": None} for x in e],
        "prof1 run": lambda e: [{**x, "run_id": "RUN-x"} if x["unit"] == "prof1" else x for x in e],
    }
    for what, mut in cases.items():
        fake.ledger(mutate=mut)  # type: ignore[attr-defined]
        with pytest.raises(SystemExit, match="not consumed by the verified run"):
            _mf(fake)
        assert what


def test_ledger_bind_fills_run_ids_from_verified_records(shards: dict, fake: object) -> None:
    fake.build()  # type: ignore[attr-defined]
    fake.ledger(bound=False)  # type: ignore[attr-defined]
    with pytest.raises(SystemExit, match="not consumed by the verified run"):
        _mf(fake)  # unbound ledger: refused
    doc = DRV.ledger_bind(True, fake.plan, ledger_path=fake.tmp / DRV.LEDGER_REL)  # type: ignore[attr-defined]
    by = {e["seed"]: e for e in doc["entries"]}
    for p in fake.plan:  # type: ignore[attr-defined]
        e = by[p["seed"]]
        assert (
            e["status"] == "consumed"
            and e["run_id"] == _rid(p)
            and len(e["host_record_sha256"]) == 64
        )
    fake.build(sign=False)  # type: ignore[attr-defined]
    with pytest.raises(SystemExit, match="refused"):  # unsigned records bind nothing
        DRV.ledger_bind(True, fake.plan, ledger_path=fake.tmp / DRV.LEDGER_REL)  # type: ignore[attr-defined]
    assert any(t.startswith("ledger-bind") for t in DRV.REHEARSAL_STEPS)
    assert [i for i, t in enumerate(DRV.REHEARSAL_STEPS) if t.startswith("ledger-bind")][0] < [
        i for i, t in enumerate(DRV.REHEARSAL_STEPS) if t.startswith("manifest")
    ][0]


def test_fresh_process_applies_host_env_before_numpy() -> None:
    import os
    import subprocess

    r = subprocess.run(
        [sys.executable, DRV.DRIVER_REL, "env-probe", "shard"], cwd=DRV.REPO_ROOT,
        env={"PATH": os.environ["PATH"]}, capture_output=True, text=True, check=False,
    )  # fmt: skip
    assert r.returncode == 0, r.stderr
    out = json.loads(r.stdout.strip().splitlines()[-1])
    assert out["host_env_before_numpy"] is True
    assert out["env"]["IONMC_SINGLE_PROCESS"] == "1" and out["env"]["OMP_NUM_THREADS"] == "1"
    assert out["env"]["IONMC_CACHE_DIR"].endswith(DRV.HOST_ENV["IONMC_CACHE_DIR"])
    assert all(v is not None for v in out["env"].values())
    assert out["thread_probe"] == DRV.FROZEN_THREAD_PROBE  # method string, shape and 1 thread


def _seal(monkeypatch: pytest.MonkeyPatch, diff: object = (), ancestor: bool = True,
          dirty: bool = False, tracked: tuple = (), untracked: tuple = (),
          contract: object = ()) -> pytest.MonkeyPatch:  # fmt: skip
    """Model HEAD = T after evidence at S with monkeypatched git helpers."""
    m = monkeypatch
    m.setattr(DRV, "git_state", lambda: ("e" * 40, dirty))
    m.setattr(DRV, "_git_is_ancestor", lambda a, b: ancestor)
    m.setattr(DRV, "_git_status", lambda u: [*tracked, *(f"?? {x}" for x in untracked)] if u
              else list(tracked))  # fmt: skip
    m.setattr(DRV, "_git_diff_status",
              lambda a, b, paths=(): list(contract) if paths else list(diff))  # fmt: skip
    return m


R = DRV.RESULTS_REL


def test_seal_head_transition_evidence_mode(monkeypatch: pytest.MonkeyPatch) -> None:
    units = {"u1", "u2"}
    ok = [("M", [DRV.LEDGER_REL]), ("A", [f"{R}summary-u1.json"]), ("M", [f"{R}summary-u2.json"]),
          ("A", [f"{R}seal-manifest.json"]), ("A", [f"{R}prof1.json"])]  # fmt: skip
    with monkeypatch.context() as mc:
        _seal(mc, ok, untracked=("validation/generated/RUN-x/v3009/evidence/a.json",))
        assert DRV.check_seal_head("a" * 40, "seal", units, False) == "e" * 40
    bad = {
        "plan edit": [("M", [DRV.PLAN_REL])],
        "decision edit": [("M", [DRV.DECISION_REL])],
        "docs edit": [("M", ["docs/a.md"])],
        "readme edit": [("M", ["README.md"])],
        "code edit": [("M", ["src/ionmc/x.py"])],
        "test edit": [("M", ["tests/ionmc/test_v3_009_driver.py"])],
        "driver edit": [("M", ["validation/scripts/nuclear/v3009_driver.py"])],
        "unplanned summary": [("A", [f"{R}summary-other.json"])],
        "other results": [("M", ["validation/results/transport/x.json"])],
        "rename": [("R100", ["src/x.py", f"{R}summary-u1.json"])],
        "copy": [("C100", ["src/x.py", f"{R}summary-u1.json"])],
        "type change": [("T", [f"{R}summary-u1.json"])],
        "no-renames form": [("D", ["src/x.py"]), ("A", [f"{R}summary-u1.json"])],
    }
    for what, diff in bad.items():
        with monkeypatch.context() as mc:
            _seal(mc, diff)
            with pytest.raises(SystemExit, match="refused"):
                DRV.check_seal_head("a" * 40, "seal", units, False)
        assert what
    with monkeypatch.context() as mc:  # the contract paths must show NO change at all
        _seal(mc, ok, contract=[("M", ["validation/plans/x.md"])])
        with pytest.raises(SystemExit, match="refused"):
            DRV.check_seal_head("a" * 40, "seal", units, False)
    with monkeypatch.context() as mc:  # rehearsal mode: only the ledger is committed
        _seal(mc, [("A", [f"{R}summary-u1.json"])])
        with pytest.raises(SystemExit, match="refused"):
            DRV.check_seal_head("a" * 40, "seal", units, True)
        _seal(mc, [("M", [DRV.LEDGER_REL])])
        assert DRV.check_seal_head("a" * 40, "seal", units, True) == "e" * 40
    with monkeypatch.context() as mc:
        _seal(mc, ok, ancestor=False)
        with pytest.raises(SystemExit, match="not an ancestor"):
            DRV.check_seal_head("a" * 40, "seal", units, False)


def test_multi_unit_evidence_seal_allows_every_planned_summary(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    units = {"a", "b"}
    diff = [("M", [DRV.LEDGER_REL]), ("A", [f"{R}summary-a.json"]), ("A", [f"{R}summary-b.json"]),
            ("A", [f"{R}seal-manifest.json"])]  # fmt: skip
    with monkeypatch.context() as mc:
        _seal(mc, diff)
        assert DRV.check_seal_head("a" * 40, "seal", units, False) == "e" * 40
        # the check applied by combine() (units None / the whole plan) is the same one
        assert DRV.check_clean_head(
            [{"code_sha": "a" * 40, "plan": {"unit": "a"}}], "combine", False, units
        ) == "a" * 40  # fmt: skip
        _seal(mc, diff[:2])  # a planned summary missing from the diff is fine
        assert DRV.check_seal_head("a" * 40, "seal", units, False) == "e" * 40
        _seal(mc, [*diff, ("A", [f"{R}summary-c.json"])])  # an unplanned summary is not
        with pytest.raises(SystemExit, match="refused"):
            DRV.check_seal_head("a" * 40, "seal", units, False)
    # combine() of one unit must accept the other units' committed summaries
    plan_units = {p["unit"] for p in DRV.shard_plan()}
    some = sorted(plan_units - {"att-C"})[:3]
    with monkeypatch.context() as mc:
        _seal(mc, [("A", [f"{R}summary-{u}.json"]) for u in [*some, "att-C"]])
        assert DRV.check_clean_head(
            [{"code_sha": "a" * 40, "plan": {"unit": "att-C"}}], "combine", False
        ) == "a" * 40  # fmt: skip


def test_seal_requires_whole_tree_clean(monkeypatch: pytest.MonkeyPatch) -> None:
    cases = {
        "dirty plan file": {"tracked": (" M validation/plans/v3-009-acceptance.md",)},
        "dirty summary": {"tracked": (f" M {R}summary-u1.json",)},
        "untracked src": {"untracked": ("src/ionmc/new.py",)},
        "untracked results": {"untracked": (f"{R}summary-u1.json",)},
        "dirty code (git_state)": {"dirty": True},
    }
    for what, kw in cases.items():
        with monkeypatch.context() as mc:
            _seal(mc, **kw)
            with pytest.raises(SystemExit, match="not clean"):
                DRV.check_seal_head("e" * 40, "seal", {"u1"}, False)
        assert what
    with monkeypatch.context() as mc:  # published outputs under validation/generated/ are fine
        _seal(mc, untracked=("validation/generated/RUN-x/v3009/evidence/a.json",))
        assert DRV.check_seal_head("e" * 40, "seal", {"u1"}, False) == "e" * 40


def test_manifest_records_contract_blobs_and_seals_rehearsal_transition(
    fake: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    fake.build()  # type: ignore[attr-defined]
    man = _mf(fake)
    assert man["plan_blob"] == man["decision_blob"] == "b" * 40
    assert man["evidence_sha"] == man["seal_sha"] == SHA
    with monkeypatch.context() as mc:  # S -> T in rehearsal mode: only the ledger changed
        _seal(mc, [("M", [DRV.LEDGER_REL])])
        man = _mf(fake)
        assert man["evidence_sha"] == SHA and man["seal_sha"] == "e" * 40
        assert _cu(fake)["meta"]["run_ids"] == ["RUN-case3-s0", "RUN-case3-s1"]
    with monkeypatch.context() as mc:
        _seal(mc, [("M", [DRV.LEDGER_REL]), ("M", ["src/ionmc/x.py"])])
        with pytest.raises(SystemExit, match="refused"):
            _mf(fake)
        with pytest.raises(SystemExit, match="refused"):
            _cu(fake)


def test_let5_all_nan_depth_bin_emits_no_warning() -> None:
    import warnings

    mean = np.zeros((1, 1, 4))
    mean[..., 1] = 2.5
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("error")
        out = DRV._let5({"idd__q__let_d__mean": mean}, "let_d")
    assert rec == [] and np.isnan(out[0]) and out[1] == 2.5 and np.isnan(out[2])


def test_every_subcommand_freezes_cache_env_without_external_setting() -> None:
    import os
    import subprocess

    for target, host in (("plan", False), ("ledger", False), ("combine", False), ("shard", True)):
        r = subprocess.run(
            [sys.executable, DRV.DRIVER_REL, "env-probe", target], cwd=DRV.REPO_ROOT,
            env={"PATH": os.environ["PATH"]}, capture_output=True, text=True, check=False,
        )  # fmt: skip
        assert r.returncode == 0, r.stderr
        out = json.loads(r.stdout.strip().splitlines()[-1])
        assert out["env"]["IONMC_CACHE_DIR"] == str(DRV.REPO_ROOT / ".ionmc-cache/ionmc-data")
        assert out["env"]["IONMC_REQUIRE_DATA"] == "1", target
        assert (out["env"]["IONMC_SINGLE_PROCESS"] == "1") is host, target


def test_every_evidence_unit_runs_at_fixed_histories_per_batch() -> None:
    """A-7(iii) cap 6: every campaign-2 shard runs at CAMPAIGN2_HISTORIES_PER_BATCH exactly."""
    hpb = DRV.CAMPAIGN2_HISTORIES_PER_BATCH
    assert hpb == 50 and DRV.CAMPAIGN == 2
    plan = [p for p in DRV.shard_plan() if p["unit"] != "prof1"]
    for p in plan:
        assert p["n"] % hpb == 0 and p["batches"] == p["n"] // hpb, p["unit"]
    assert {p["batches"] for p in plan if p["unit"] == "case1"} == {30}
    assert {p["batches"] for p in plan if p["unit"] == "case11"} == {100}
    assert next(p for p in DRV.shard_plan() if p["unit"] == "prof1")["batches"] == 2
    assert all(
        p["n"] // p["batches"] <= hpb for p in DRV.rehearsal_plan()
    )  # smaller only lowers LS2
    assert all(p["n"] // p["batches"] == hpb for p in DRV.capprobe_plan())
    with pytest.raises(ValueError):
        DRV.campaign2_batches(1525)


def test_campaign1_plan_keeps_the_sealed_ten_batches(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(DRV, "CAMPAIGN", 1)
    plan = [p for p in DRV.shard_plan() if p["unit"] != "prof1"]
    for unit in {p["unit"] for p in plan}:
        assert sum(p["batches"] for p in plan if p["unit"] == unit) == 10, unit
    assert {p["batches"] for p in plan if p["unit"] == "case1"} == {5}


# --- CONS-5 gate (decision 0047 section 6): evidence mode fails closed ---------------------------
VIOLATION = {"name": "partition_failure", "fraction": 0.0093, "bound": 1e-4}


def _acc(within: bool) -> dict:
    return {"cons5": {"within_bounds": within, "violations": [] if within else [VIOLATION]}}


def test_cons5_gate_refuses_in_evidence_mode_and_warns_in_rehearsal(
    capsys: pytest.CaptureFixture[str],
) -> None:
    DRV.cons5_gate("case4", _acc(True), False)  # within bounds: passes
    DRV.cons5_gate("tdfulln-C", None, False)  # nuclear off: no counters, passes
    with pytest.raises(SystemExit, match="combine refused: unit case4 violates the CONS-5") as ei:
        DRV.cons5_gate("case4", _acc(False), False)
    assert "partition_failure" in str(ei.value) and "0.0093" in str(ei.value)
    DRV.cons5_gate("case4", _acc(False), True)  # rehearsal: printed only
    err = capsys.readouterr().err
    assert "WARNING (rehearsal" in err and "partition_failure" in err


def test_combine_applies_the_cons5_gate(shards: dict, monkeypatch: pytest.MonkeyPatch) -> None:
    """The gate sits in combine(), used by combine_unit and the combine / ledger-bind commands."""
    loaded = [DRV.load_partial(f) for f in shards["good"]]
    real = DRV._accounting
    monkeypatch.setattr(DRV, "_accounting", lambda res: {**real(res), **_acc(False)})  # type: ignore[arg-type]
    monkeypatch.setattr(DRV, "check_clean_head", lambda *a, **k: None)  # evidence mode, no git
    with pytest.raises(SystemExit, match="violates the CONS-5"):
        DRV.combine(loaded, False, planned=lambda u, r: shards["plans"], run_ids=RUNS)
    comb = DRV.combine(
        loaded, True, planned=lambda u, r: shards["plans"], run_ids=RUNS
    )  # rehearsal
    assert comb["meta"]["accounting"]["cons5"]["within_bounds"] is False
    monkeypatch.setattr(DRV, "_accounting", lambda res: {**real(res), **_acc(True)})  # type: ignore[arg-type]
    ok = DRV.combine(loaded, False, planned=lambda u, r: shards["plans"], run_ids=RUNS)
    assert ok["meta"]["accounting"]["cons5"]["within_bounds"] is True


def test_ledger_bind_command_writes_nothing_when_a_unit_violates(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    ledger = tmp_path / "ledger.json"
    ledger.write_text("original")
    monkeypatch.setattr(DRV, "ROOT", tmp_path)
    monkeypatch.setattr(DRV, "LEDGER_REL", "ledger.json")
    monkeypatch.setattr(DRV, "ledger_bind", lambda *a, **k: {"entries": []})

    def violating(unit: str, rehearsal: bool, *a: object) -> dict:
        DRV.cons5_gate(unit, _acc(False), rehearsal)
        raise AssertionError("unreachable in evidence mode")

    monkeypatch.setattr(DRV, "combine_unit", violating)
    with pytest.raises(SystemExit, match="violates the CONS-5"):
        DRV.main(["ledger-bind"])
    assert (
        ledger.read_text() == "original"
    )  # the ledger is rewritten only after every unit combined


# --- campaign-2 seed rows and the blind units (plan section C) ------------------------------------
def test_campaign2_rows_blind_units_and_rehearsal_seeds(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(DRV, "CAMPAIGN", 1)
    plan1 = DRV.shard_plan()
    rehearsal1 = DRV.rehearsal_plan()
    monkeypatch.setattr(DRV, "CAMPAIGN", 2)
    plan = DRV.shard_plan()
    assert DRV.R2 == {k: v + 20 for k, v in DRV.R1.items()} and max(DRV.R2.values()) == 32
    ev = [p for p in plan if p["unit"] != "prof1" and p["unit"] not in DRV.BLIND_UNITS]
    old = [p for p in plan1 if p["unit"] != "prof1"]
    assert [(p["unit"], p["shard"], p["r"] - 20, p["k"], p["n"]) for p in ev] == [
        (p["unit"], p["shard"], p["r"], p["k"], p["n"]) for p in old
    ]  # rows 21-32 mirror rows 1-12 with the same k rules
    assert [p["r"] for p in plan if p["unit"] == "prof1"] == [28]
    blind = [p for p in plan if p["unit"] in DRV.BLIND_UNITS]
    assert [p["unit"] for p in blind] == [f"case{c}" for c in range(16, 22) for _ in (0, 1)]
    for p in blind:
        thin = int(p["unit"][4:]) >= 19
        i = int(p["unit"][4:]) - (18 if thin else 15)
        assert p["r"] == (34 if thin else 33) and p["k"] == 10 * (i - 1) + p["shard"]
        assert p["thin"] is thin and p["n"] == (5000 if thin else 1500) and p["nuclear"]
        assert p["control"] == "none" and p["batches"] == DRV.campaign2_batches(p["n"])
        assert (p["ion"], p["e_per_u"]) == DRV.BLIND_CASES[int(p["unit"][4:])]
    assert [(p["unit"], p["e_per_u"]) for p in blind[::2]][:3] == [
        ("case16", 150.0), ("case17", 250.0), ("case18", 200.0)]  # fmt: skip
    seeds = [p["seed"] for p in plan]
    assert len(seeds) == len(set(seeds))
    assert all(20900000 <= s <= 20904999 for s in seeds)  # frag9: r <= 49, k <= 99
    assert all(0 <= p["r"] <= 49 and 0 <= p["k"] <= 99 for p in plan)
    probe = {p["seed"] for p in DRV.capprobe_plan()}  # row 13
    assert not set(seeds) & ({p["seed"] for p in plan1} | probe)
    rp = DRV.rehearsal_plan()
    assert {p["unit"] for p in rp} >= DRV.BLIND_UNITS
    assert [p["batches"] for p in rp] == [2] * len(rp)
    rs = [p["seed"] for p in rp]
    assert rs[0] == 20905100 and len(set(rs)) == len(rs) and rs == sorted(rs)
    assert 20905100 <= min(rs) and max(rs) < 20907000  # non-evidence window
    assert not set(rs) & {p["seed"] for p in rehearsal1} and not set(rs) & set(seeds)
    assert not set(rs) & set(DRV.SMOKE_CONSUMED)
    monkeypatch.setattr(DRV, "CAMPAIGN", 1)  # campaign 1 is unchanged
    assert not any(p["unit"] in DRV.BLIND_UNITS for p in DRV.shard_plan())
    assert DRV.rehearsal_plan() == rehearsal1 and DRV.rehearsal_plan()[0]["seed"] == 20905006


def test_ledger_subcommand_merges_campaign2_entries_keeping_existing_ones() -> None:
    old = DRV.ledger()
    base = {**old, "entries": [{**e, "status": "consumed"} for e in old["entries"][:5]]}
    merged = DRV.merged_ledger(base)
    assert merged["entries"][:5] == base["entries"]
    assert [e["seed"] for e in merged["entries"]] == [e["seed"] for e in old["entries"]]
    assert DRV.merged_ledger(merged) == merged  # idempotent


# --- FX34: load_partial reads each file once and checks the signed manifest first ----------------
class _FlagOnLoad:
    """Deserialising this payload creates the directory ``flag``."""

    def __init__(self, flag: Path) -> None:
        self.flag = str(flag)

    def __reduce__(self) -> tuple:
        return (os.mkdir, (self.flag,))


def _flag_partial(tmp_path: Path) -> tuple[Path, Path, Path, dict[str, str]]:
    """A written partial with a flag payload and its manifest, as a signed run publishes it."""
    d = tmp_path / "rehearsal"
    flag = tmp_path / "deserialised"
    rec = {"plan": {"unit": "fx34", "shard": 0}}
    jp = DRV.write_partial(rec, _FlagOnLoad(flag), True, d)
    pkl = d / "fx34-s0.pkl"
    manifest = {
        f"validation/generated/v3009/rehearsal/{f.name}": hashlib.sha256(f.read_bytes()).hexdigest()
        for f in (jp, pkl)
    }
    return jp, pkl, flag, manifest


def _rewrite_record(jp: Path, **kw: object) -> None:
    """Change the record and recompute its own digest (a self-consistent rewrite)."""
    rec = {**json.loads(jp.read_text()), **kw}
    rec.pop("content_sha256")
    rec["content_sha256"] = hashlib.sha256(
        json.dumps(rec, sort_keys=True, default=str).encode()
    ).hexdigest()
    jp.write_text(json.dumps(rec))


def test_load_partial_flag_payload_is_detected_and_manifest_keys_match(tmp_path: Path) -> None:
    jp, _pkl, flag, manifest = _flag_partial(tmp_path)
    DRV.load_partial(jp, manifest)
    assert flag.is_dir()  # the flag works: a deserialised payload sets it
    with pytest.raises(SystemExit, match="signed run's manifest"):  # no entry, no load
        DRV.load_partial(jp, {})


def test_load_partial_refuses_a_payload_differing_from_the_manifest(tmp_path: Path) -> None:
    jp, pkl, flag, manifest = _flag_partial(tmp_path)
    pkl.write_bytes(pkl.read_bytes() + b"x")
    _rewrite_record(jp, pkl_sha256=hashlib.sha256(pkl.read_bytes()).hexdigest())
    # the record matches the payload; the manifest entry of the record is rewritten too, so that
    # only the payload entry differs
    manifest["validation/generated/v3009/rehearsal/fx34-s0.json"] = hashlib.sha256(
        jp.read_bytes()
    ).hexdigest()
    with pytest.raises(SystemExit, match=r"fx34-s0\.pkl.*signed run's manifest"):
        DRV.load_partial(jp, manifest)
    assert not flag.exists()


def test_load_partial_refuses_a_record_differing_from_the_manifest(tmp_path: Path) -> None:
    jp, _pkl, flag, manifest = _flag_partial(tmp_path)
    _rewrite_record(jp, extra=1)
    with pytest.raises(SystemExit, match=r"fx34-s0\.json.*signed run's manifest"):
        DRV.load_partial(jp, manifest)
    assert not flag.exists()


def test_load_partial_refuses_a_payload_name_that_is_not_plain(tmp_path: Path) -> None:
    jp, _pkl, flag, manifest = _flag_partial(tmp_path)
    _rewrite_record(jp, pkl="../rehearsal/fx34-s0.pkl")
    manifest["validation/generated/v3009/rehearsal/fx34-s0.json"] = hashlib.sha256(
        jp.read_bytes()
    ).hexdigest()
    with pytest.raises(SystemExit, match="not a plain file name"):
        DRV.load_partial(jp, manifest)
    assert not flag.exists()


@pytest.mark.parametrize("signed", [True, False])
def test_load_partial_uses_the_verified_bytes_of_one_read(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, signed: bool
) -> None:
    jp, pkl, flag, manifest = _flag_partial(tmp_path)
    real = Path.read_bytes
    reads: list[str] = []

    def once(self: Path) -> bytes:
        if self not in (jp, pkl):
            return real(self)
        reads.append(self.name)
        data = real(self)
        self.write_bytes(b"replaced after the first read")
        return data

    def no_text(self: Path, *a: object, **k: object) -> str:
        raise AssertionError(f"{self.name} opened a second time")

    monkeypatch.setattr(Path, "read_bytes", once)
    monkeypatch.setattr(Path, "read_text", no_text)
    rec, _ = DRV.load_partial(jp, manifest if signed else None)
    assert reads == [jp.name, pkl.name] and rec["plan"]["unit"] == "fx34"
    assert flag.is_dir()  # the payload that was read (and verified), not the replacement


def test_load_shard_passes_the_verified_manifest(
    shards: dict, fake: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    fake.build()
    real = DRV.load_partial
    seen: list[tuple[Path, object]] = []

    def record(path: Path, manifest: object = None) -> object:
        seen.append((path, manifest))
        return real(path, manifest)

    monkeypatch.setattr(DRV, "load_partial", record)
    _cu(fake)
    assert len(seen) == 2
    for path, manifest in seen:
        files = [path, path.with_suffix(".pkl")]
        assert manifest == {
            f"validation/generated/v3009/rehearsal/{f.name}": hashlib.sha256(
                f.read_bytes()
            ).hexdigest()
            for f in files
        }


def test_verify_host_run_digest_is_of_the_verified_bytes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """FX36: a record file replaced after the read does not change the returned digest."""
    argv = ["python", "x"]
    sha = "a" * 40
    raw = json.dumps({
        "argv": argv, "sha_after": sha, "succeeded": True, "exit_code": 0, "timed_out": False,
        "dirty_before": False, "dirty_after": False, "committed_state_unchanged": True,
    }).encode()  # fmt: skip
    f = tmp_path / "RUN-x.json"
    f.write_bytes(raw)

    def verify(rec: Any, *a: Any, **kw: Any) -> tuple[str, str]:
        f.write_bytes(b"{}")  # replaced between the read and the return
        return "verified", ""

    r2_io = SimpleNamespace(published_manifest=lambda root, rid: ("d", {}))
    hrr = SimpleNamespace(verify_run_record=verify)
    monkeypatch.setattr(DRV, "pinned_trust", lambda: None)
    monkeypatch.setattr(DRV, "_host_modules", lambda: (None, hrr, r2_io))
    _files, got = DRV.verify_host_run("RUN-x", tmp_path / "a" / "b", tmp_path, sha, argv)
    assert got == hashlib.sha256(raw).hexdigest()
    assert f.read_bytes() == b"{}"


def test_manifest_records_the_verified_digests(
    shards: dict, fake: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """FX36: shard files, prof1.json and the summary replaced after their verified reads."""
    fake.build()
    gen = fake.tmp / "validation/generated"  # type: ignore[attr-defined]
    files = [*gen.glob("RUN-*/v3009/rehearsal/*"), fake.tmp / "summaries/summary-case3.json"]  # type: ignore[attr-defined]
    before = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
    real = DRV.check_ledger

    def replace(*a: Any) -> Any:  # runs after every read, before the manifest is assembled
        for f in files:
            f.write_bytes(b"replaced")
        return real(*a)

    monkeypatch.setattr(DRV, "check_ledger", replace)
    got = {n.split("/", 1)[1]: v for n, v in _mf(fake)["digests"].items()}
    assert got == before and {"prof1.json", "summary-case3.json"} <= set(got)
    assert all(f.read_bytes() == b"replaced" for f in files)
