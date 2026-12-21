"""V3-009 A-13 clarification 4 (b), (c), (i): the sandbox side of ``v3009_c3.py``, part 1:
``c3_combine``, ``cons5_table``, ``rehearse --bind`` (rehearsal record, projection) and
``binding_validate_c3``.  Synthetic: temporary roots, a signed host-record stub, the synthetic
table world; no history is transported at a fresh case and no real nuclear table is loaded.
Not a clinical claim.
"""

from __future__ import annotations

import copy
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCRIPTS = ROOT / "validation" / "scripts" / "nuclear"
PLAN = ROOT / "validation" / "plans" / "v3-009-acceptance.md"
REAL_LEDGER = ROOT / "validation" / "results" / "nuclear" / "v3-009" / "c3" / "seed-ledger-c3.json"
SHA = "a" * 40
EXTRA = {"multiple_scattering": False}


def _load(name: str, path: Path) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


C = _load("v3009_c3", SCRIPTS / "v3009_c3.py")
D = C.D
G = C.GRADE


# --- shared synthetic pieces ---------------------------------------------------------------------
def counters_block(n: int = 200, **counts: int) -> dict[str, Any]:
    cnt = {k: 0 for k in (*G.COUNT_BOUNDS, *G.FROZEN_EXACT_ZERO)} | counts
    fr = {k: cnt[k] / n for k in G.COUNT_BOUNDS}
    fr[G.ENERGY_FRACTION] = 0.0
    return {"bounds": G.FROZEN_STORED_BOUNDS, "n_histories": n, "counts": cnt, "fractions": fr}


def comb_of(block: dict[str, Any] | None) -> dict[str, Any]:
    return {"meta": {"accounting": None if block is None else {"cons5": block}}}


# --- T9 cons5_table ------------------------------------------------------------------------------
def test_cons5_table_bounds_exact_zero_and_energy_fraction() -> None:
    n = 20000
    for k, bound in G.FROZEN_BOUNDS.items():
        if k == G.ENERGY_FRACTION:
            continue
        at = int(bound * n)  # count / n equals the bound (not above it)
        row = C.cons5_table({"c3-case22-B": comb_of(counters_block(n, **{k: at}))})["c3-case22-B"]
        assert row["violations"] == [] and row["within_bounds"] is True, k
        row = C.cons5_table({"c3-case22-B": comb_of(counters_block(n, **{k: at + 1}))})[
            "c3-case22-B"
        ]
        assert row["violations"] == [k] and row["within_bounds"] is False, k
    for k in G.FROZEN_EXACT_ZERO:
        row = C.cons5_table({"c3-case22-B": comb_of(counters_block(n, **{k: 1}))})["c3-case22-B"]
        assert row["violations"] == [k]
    over = counters_block(n)
    over["fractions"][G.ENERGY_FRACTION] = 2 * G.FROZEN_BOUNDS[G.ENERGY_FRACTION]
    assert C.cons5_table({"c3-case22-B": comb_of(over)})["c3-case22-B"]["violations"] == [
        G.ENERGY_FRACTION
    ]
    ok = C.cons5_table({"c3-case22-B": comb_of(counters_block(n))})["c3-case22-B"]
    assert ok["counters"] and ok["fractions"] and ok["nuclear_off"] is False
    # a stored fraction that disagrees with count / n is malformed (fail closed), not trusted
    bad = counters_block(n)
    bad["counts"]["partition_failure"] = 5
    assert C.cons5_table({"c3-case22-B": comb_of(bad)})["c3-case22-B"]["violations"][0].startswith(
        "malformed"
    )
    # the frozen constants are the grader's objects (imported, not copied)
    assert C.GRADE.FROZEN_BOUNDS is G.FROZEN_BOUNDS


def test_cons5_table_nuclear_off_exemption_only_for_the_three_tdfulln_units() -> None:
    off = [u["unit"] for u in C.c3_units() if u["control"] == "nuclear-off"]
    assert sorted(off) == ["c3-tdfulln-C", "c3-tdfulln-He", "c3-tdfulln-O"]
    for name in off:
        row = C.cons5_table({name: comb_of(None)})[name]
        assert row["nuclear_off"] and row["violations"] == [] and row["counters"] is None
    # counters on a nuclear-off unit are unexpected
    assert C.cons5_table({off[0]: comb_of(counters_block())})[off[0]]["violations"] == [
        "unexpected_counters"
    ]
    for u in C.c3_units():  # every other unit without counters is a violation
        if u["control"] != "nuclear-off":
            row = C.cons5_table({u["unit"]: comb_of(None)})[u["unit"]]
            assert row["violations"] == ["no_counters"] and row["nuclear_off"] is False
    with pytest.raises(SystemExit) as exc:
        C.cons5_table({"tdfulln-C": comb_of(None)})  # a campaign-2 name is not a c3 unit
    assert exc.value.code == 2


# --- T8 c3_combine on the synthetic table world --------------------------------------------------
def _world() -> Any:
    return _load("v3009_world", HERE / "_v3_009_world.py")


UNIT = "c3-case22-B"


def _plans(mode: str = "rehearsal") -> list[dict[str, Any]]:
    base = C.unit_plan(UNIT, 0, mode)
    return [
        {**D.rehearsal_plan()[0], **base, "ion": "C", "e_per_u": 200.0, "shard": s,
         "seed": base["seed"] + s, "n": 4, "batches": 2, "control": "none", "mode": mode}
        for s in range(2)
    ]  # fmt: skip


@pytest.fixture(scope="module")
def world() -> Any:
    """Two tiny synthetic shards of a B-arm unit (frozen constants patched to the synthetic table)
    as c3 records (the driver's ``run_shard`` plus the c3 provenance fields)."""
    W = _world()
    mp = pytest.MonkeyPatch()
    W.get_world().patch(mp)
    mp.setattr(D, "EVIDENCE_TABLE_ID", W.TABLE_ID)
    mp.setattr(D, "EVIDENCE_PHYSICS_EXTRA", EXTRA)
    mp.setattr(D, "A7_FROZEN_CAP", 6)
    mp.setattr(D, "A7_FROZEN_SRC_TREE", D.git_src_tree())
    mp.setattr(D, "require_a7_probe_binding", lambda *a, **k: None)
    mp.setattr(D, "git_state", lambda: (SHA, False))
    mp.setattr(D, "_git_status", lambda untracked: [])
    mp.setattr(D, "HOST_ENV_APPLIED_BEFORE_NUMPY", True)
    mp.setattr(D, "THREAD_PROBE", dict(D.FROZEN_THREAD_PROBE))
    for k, v in D.HOST_ENV.items():
        mp.setenv(k, str(D.ROOT / v) if k == "IONMC_CACHE_DIR" else v)
    plans = _plans()
    parts = []
    for p in plans:
        rec, part = D.run_shard(p)
        rec.update(
            mode="rehearsal", src_ionmc_tree=C.C3_SRC_TREE, ledger_sha256=C.C3_LEDGER_SHA256,
            a13_rule_text_sha256=C.A13_HASH_EXPECTED, plan_sha256="p" * 64,
            predicates_sha256="q" * 64, hold_marker_sha256="m" * 64, ledger_model="M_B",
            ledger_control="none", pkl=f"{p['shard']}.pkl", pkl_sha256="0" * 64,
        )  # fmt: skip
        parts.append((rec, part))
    yield {"W": W, "plans": plans, "parts": parts, "mp": mp}
    mp.undo()


@pytest.fixture
def patched(world: Any, monkeypatch: pytest.MonkeyPatch) -> Any:
    W = world["W"]
    monkeypatch.setattr(C, "unit_plan", lambda u, sh, mode: world["plans"][sh])
    monkeypatch.setattr(
        C,
        "build_eff",
        lambda p: D._validate(
            D.build_config(p, p["n"], p["batches"], p["seed"], W.TABLE_ID, EXTRA)
        ),
    )
    return world


def _parts(world: Any, **edit: Any) -> list[tuple[dict[str, Any], Any]]:
    return [(copy.deepcopy(r), p) for r, p in world["parts"]]


def test_c3_combine_equals_the_concatenation_reference(patched: Any) -> None:
    from ionmc import results

    parts = _parts(patched)
    comb = C.c3_combine(parts, "rehearsal", run_ids={0: "RUN-t", 1: "RUN-t"})
    assert comb["cons5_violations"] == [] and comb["fail_closed"] is False
    assert comb["meta"]["n"] == 8 and comb["meta"]["seeds"] == [p["seed"] for p in patched["plans"]]
    assert comb["meta"]["run_ids"] == ["RUN-t", "RUN-t"] and comb["meta"]["combine_rule"]
    again = C.c3_combine(list(reversed(parts)), "rehearsal")  # shard order does not matter
    for k, a in comb["arrays"].items():
        assert np.array_equal(a, again["arrays"][k], equal_nan=True), k
    res = comb["result"]
    acc = res.channel_raw.acc
    assert acc.dtype == np.int64
    for j, (_, part) in enumerate(parts):  # integer accumulators: the shard rows, bitwise
        assert np.array_equal(acc[2 * j : 2 * j + 2], part.channel_acc)
    shard_nums = []
    for (_r, part), p in zip(parts, patched["plans"], strict=True):
        eff = C.build_eff(p)
        shard_nums.append(results._quantity_batches(D._finish(eff, [part])))
    for key, (num, den) in results._quantity_batches(res).items():
        assert np.array_equal(num, np.concatenate([d[key][0] for d in shard_nums], axis=0)), key
        if den is not None:
            assert np.array_equal(den, np.concatenate([d[key][1] for d in shard_nums], axis=0))


def test_c3_combine_equals_the_driver_combine(
    patched: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The c3 mirror and the frozen driver ``combine`` give the identical result on one input."""
    parts = _parts(patched)
    monkeypatch.setattr(D, "check_clean_head", lambda *a, **k: None)
    ref = D.combine(parts, True, planned=lambda u, r: patched["plans"], run_ids={0: "R", 1: "R"})
    mine = C.c3_combine(parts, "rehearsal")
    assert set(ref["arrays"]) == set(mine["arrays"])
    for k, a in ref["arrays"].items():
        assert np.array_equal(a, mine["arrays"][k], equal_nan=True), k
    assert ref["meta"]["accounting"] == mine["meta"]["accounting"]


@pytest.mark.parametrize(
    ("edit", "match"),
    [
        (lambda ps: ps[1][0].update(table_id="x" * 64), "differ in table_id"),
        (lambda ps: ps[1][0].update(table_request="x" * 64), "differ in table_request"),
        (lambda ps: ps[1][0].update(eff_digest="x" * 64), "differ in eff_digest"),
        (lambda ps: ps[1][0].update(code_sha="b" * 40), "differ in code_sha"),
        (lambda ps: ps[1][0].update(src_ionmc_tree="b" * 40), "differ in src_ionmc_tree"),
        (
            lambda ps: ps[1][0].update(physics_extra={"straggling": False}),
            "differ in physics_extra",
        ),
        (lambda ps: ps.pop(), "missing shard"),
        (lambda ps: ps.append(ps[0]), "not the planned"),
        (lambda ps: ps[0][0]["plan"].update(seed=1), "ledger"),
        (lambda ps: ps[0][0]["plan"].update(n=8), "differs from the plan in"),
        (lambda ps: ps[0][0]["plan"].update(batches=4), "differs from the plan in"),
        (lambda ps: ps[0][0]["plan"].update(control="sigma_r_x1p10"), "differs from the plan in"),
        (lambda ps: ps[0][0]["plan"].update(arm="K"), "differs from the plan in"),
        (lambda ps: ps[0][0]["plan"].update(model="M_K"), "differs from the plan in"),
        (lambda ps: ps[0][0]["plan"].update(case=23), "differs from the plan in"),
        (lambda ps: [r.update(code_sha="short") for r, _ in ps], "40-hex"),
        (lambda ps: [r.update(host_env={}) for r, _ in ps], "frozen configuration"),
    ],
)
def test_c3_combine_refusals(
    patched: Any, edit: Any, match: str, capsys: pytest.CaptureFixture[str]
) -> None:
    parts = _parts(patched)
    edit(parts)
    with pytest.raises(SystemExit) as exc:
        C.c3_combine(parts, "rehearsal")
    assert exc.value.code == 2 and match in capsys.readouterr().err


def test_c3_combine_wrong_arm_table_and_unit_refused(
    patched: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    parts = _parts(patched)
    # a consistent B-table pair presented as a K-arm unit (and as a nuclear-off control)
    for name in ("c3-case23-K", "c3-tdfulln-C"):
        monkeypatch.setattr(
            C, "unit_plan", lambda u, sh, mode, name=name: {**patched["plans"][sh], "unit": name}
        )
        for r, _ in parts:
            r["plan"] = {**r["plan"], "unit": name}
        with pytest.raises(SystemExit) as exc:
            C.c3_combine(parts, "rehearsal")
        assert exc.value.code == 2
        assert "not the arm's frozen configuration" in capsys.readouterr().err
    mixed = _parts(patched)
    mixed[1][0]["plan"] = {**mixed[1][0]["plan"], "unit": "c3-case22-B-other"}
    with pytest.raises(SystemExit) as exc:
        C.c3_combine(mixed, "rehearsal")
    assert exc.value.code == 2
    with pytest.raises(SystemExit) as exc:
        C.c3_combine([], "rehearsal")
    assert exc.value.code == 2


def test_c3_combine_cons5_is_warn_only_in_rehearsal_and_fail_closed_in_evidence(
    patched: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    real = D._accounting

    def bad(res: Any) -> Any:
        acc = real(res)
        assert acc is not None
        blk = copy.deepcopy(acc["cons5"])
        blk["counts"]["queue_overflow"] = 1
        return {**acc, "cons5": blk}

    monkeypatch.setattr(D, "_accounting", bad)
    reh = C.c3_combine(_parts(patched), "rehearsal")
    assert reh["cons5_violations"] == ["queue_overflow"] and reh["fail_closed"] is False
    assert "WARNING (rehearsal, not refused)" in capsys.readouterr().err
    plans = [{**p, "mode": "evidence"} for p in patched["plans"]]
    monkeypatch.setattr(C, "unit_plan", lambda u, sh, mode: plans[sh])
    parts = _parts(patched)
    for r, _ in parts:
        r.update(mode="evidence", plan={**r["plan"], "mode": "evidence"})
    ev = C.c3_combine(parts, "evidence")  # not raised: the caller writes seal-stop and exits 3
    assert ev["cons5_violations"] == ["queue_overflow"] and ev["fail_closed"] is True
    assert C.cons5_table({UNIT: ev})[UNIT]["violations"] == ["queue_overflow"]


# --- T-bind: rehearse --bind on a synthetic published tree ---------------------------------------
R_SHA = "c" * 40


def bind_root(tmp: Path, mp: pytest.MonkeyPatch) -> Path:
    root = tmp / "root"
    (root / C.C3_REL).mkdir(parents=True)
    (root / C.PLAN_REL).parent.mkdir(parents=True)
    (root / C.PLAN_REL).write_bytes(PLAN.read_bytes())
    (root / C.C3_REL / C.LEDGER_NAME).write_bytes(REAL_LEDGER.read_bytes())
    (root / C.C3_REL / C.PRED_NAME).write_text("{}")
    mp.setattr(C, "ROOT", root)
    mp.setattr(C, "git_status_entries", lambda: [])
    mp.setattr(C, "_git_ok", lambda *a: True)
    return root


def make_tree(tmp: Path, rid_of: Any = lambda unit, sh: "RUN-1") -> tuple[Path, Path]:
    gen, hr = tmp / "generated", tmp / "host-records"
    hr.mkdir()
    pred_sha = C.B.sha256_bytes(b"{}")
    for u in C.c3_units():
        for sh in (0, 1):
            p = C.unit_plan(u, sh, "rehearsal")
            rec = {
                "plan": p, "n": p["n"], "wall_s": 1.0, "code_sha": R_SHA,
                "src_ionmc_tree": C.C3_SRC_TREE, "ledger_sha256": C.C3_LEDGER_SHA256,
                "a13_rule_text_sha256": C.A13_HASH_EXPECTED, "plan_sha256": "p" * 64,
                "predicates_sha256": pred_sha, "hold_marker_sha256": "m" * 64,
            }  # fmt: skip
            if u["model"] == "M_K" and u["control"] != "nuclear-off":
                rec["ion_candidate"] = {"name": "a12-k", "table_id": C.CANDIDATE_TABLE_ID}
            d = gen / rid_of(u["unit"], sh) / "v3009" / C.GENERATED_SUBDIR["rehearsal"]
            D.write_partial(rec, {"edep": [sh]}, True, d)
    return gen, hr


def stub_combine(rate: float = 100.0, bad_unit: str | None = None) -> Any:
    def fake(parts: Any, mode: str, **kw: Any) -> dict[str, Any]:
        rec = parts[0][0]
        u = C.unit_by_name(rec["plan"]["unit"])
        blk = None
        if u["control"] != "nuclear-off":
            blk = counters_block(200, **({"queue_overflow": 1} if u["unit"] == bad_unit else {}))
        meta = {
            "n": 200, "seeds": [r["plan"]["seed"] for r, _ in parts], "plan": {"batches": 4},
            "eff_digest": "e" * 64, "table_id": None if blk is None else "t" * 64,
            "hist_per_s": rate, "wall_s": 200 / rate, "ion_candidate": rec.get("ion_candidate"),
            "accounting": None if blk is None else {"cons5": blk},
        }  # fmt: skip
        return {"meta": meta}

    return fake


@pytest.fixture
def bindw(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Any:
    root = bind_root(tmp_path, monkeypatch)
    gen, hr = make_tree(tmp_path)
    calls: list[tuple[str, str, list[str]]] = []

    def verify(rid: str, g: Path, h: Path, sha: str, argv: list[str]) -> tuple[dict[str, str], str]:
        calls.append((rid, sha, argv))
        if argv != D_ARGV:
            raise SystemExit("refused: host run did not execute the planned command")
        sub = C.GENERATED_SUBDIR["rehearsal"]
        files = {f"validation/generated/v3009/{sub}/{f.name}": C.B.sha256_bytes(f.read_bytes())
                 for f in g.glob(f"{rid}/v3009/{sub}/*")}  # fmt: skip
        return files, "h" * 64

    monkeypatch.setattr(D, "verify_host_run", verify)
    monkeypatch.setattr(C, "c3_combine", stub_combine())
    out = root / C.C3_REL / C.REHEARSAL_NAME
    return {"root": root, "gen": gen, "hr": hr, "calls": calls, "out": out, "mp": monkeypatch}


D_ARGV = [C.D.HOST_PYTHON, C.SELF_REL, "rehearse"]


def test_rehearse_bind_pass_writes_the_record_once(
    bindw: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    assert C.cmd_rehearse_bind(bindw["gen"], bindw["hr"]) == 0
    assert bindw["calls"] and all(c[1] == R_SHA and c[2] == D_ARGV for c in bindw["calls"])
    assert {c[0] for c in bindw["calls"]} == {"RUN-1"}
    rec = json.loads(bindw["out"].read_text())
    assert rec["verdict"] == "PASS" and rec["code_sha"] == R_SHA and rec["run_id"] == "RUN-1"
    assert rec["src_ionmc_tree"] == C.C3_SRC_TREE and rec["host_record_sha256"] == "h" * 64
    assert rec["ledger_sha256"] == C.C3_LEDGER_SHA256
    assert rec["a13_rule_text_sha256"] == C.A13_HASH_EXPECTED
    assert rec["hold_marker_line_sha256"] == "m" * 64 and rec["plan_sha256"] == "p" * 64
    assert rec["predicates_sha256"] == C.B.sha256_bytes(b"{}")
    assert set(rec["units"]) == {u["unit"] for u in C.c3_units()}
    k = rec["units"]["c3-case23-K"]
    assert k["ion_candidate"]["name"] == "a12-k" and k["seeds"] == [20906006, 20906007]
    assert "ion_candidate" not in rec["units"]["c3-case22-B"]
    off = rec["units"]["c3-tdfulln-C"]
    assert off["nuclear_off"] is True and off["counters"] is None and off["violations"] == []
    want0 = ("seeds", "n", "batches", "eff_digest", "table_id", "counters", "fractions")
    want = (*want0, "within_bounds", "violations", "nuclear_off", "hist_per_s", "wall_s")
    assert set(want) <= set(k)
    pr = rec["projection"]
    assert pr["within_cap"] and pr["within_stop"] and pr["total_h"] <= pr["cap_h"] == 16
    assert pr["stop_h"] == 8 and pr["parhist_s"] == 875.0 and len(pr["per_unit_s"]) == 28
    assert pr["per_unit_s"]["c3-case22-B"] == pytest.approx(2 * 10000 / 100.0)
    assert pr["total_s"] == pytest.approx(sum(pr["per_unit_s"].values()) + 875.0)
    assert len(rec["cons5_table"]) == 28 and len(rec["consumed_seeds"]) == 56
    c0 = rec["consumed_seeds"][0]
    assert c0["seed"] == 20906000 and c0["unit"] == C.c3_units()[0]["unit"] and c0["shard"] == 0
    assert c0["run_id"] == "RUN-1" and c0["code_sha"] == R_SHA and len(c0["record_sha256"]) == 64
    assert [c["seed"] for c in rec["consumed_seeds"]] == list(range(20906000, 20906056))
    # T14: no `source` key anywhere, the footer
    assert rec["footer"] == "Not a clinical claim." and rec["not_a_clinical_claim"] is True

    def keys(o: Any) -> set[str]:
        if isinstance(o, dict):
            return set(o) | {x for v in o.values() for x in keys(v)}
        if isinstance(o, list):
            return {x for v in o for x in keys(v)}
        return set()

    assert "source" not in keys(rec) and "source" not in rec
    out = capsys.readouterr().out
    assert "c3-tdfulln-C" in out and "nuclear-off (no counters, exempt)" in out
    assert out.count("within bounds") == 25 and "verdict PASS" in out
    # the host side accepts the written record (digest, tree, code diff)
    ctx = {"src_ionmc_tree": C.C3_SRC_TREE}
    doc, _ = C.require_rehearsal_pass(ctx)
    assert doc["units"]["c3-case23-K"]["eff_digest"] == "e" * 64
    # written once: a second invocation refuses and does not touch the record
    before = bindw["out"].read_bytes()
    with pytest.raises(SystemExit) as exc:
        C.cmd_rehearse_bind(bindw["gen"], bindw["hr"])
    assert exc.value.code == 2 and bindw["out"].read_bytes() == before


def test_rehearse_bind_violation_writes_a_stop_record_and_exits_3(bindw: Any) -> None:
    bindw["mp"].setattr(C, "c3_combine", stub_combine(bad_unit="c3-case24-K"))
    assert C.cmd_rehearse_bind(bindw["gen"], bindw["hr"]) == C.EXIT_STOP == 3
    rec = json.loads(bindw["out"].read_text())
    assert rec["verdict"] == "STOP" and rec["stop_units"] == ["c3-case24-K"]
    assert rec["units"]["c3-case24-K"]["violations"] == ["queue_overflow"]
    assert rec["units"]["c3-case24-K"]["within_bounds"] is False
    with pytest.raises(SystemExit) as exc:  # evidence is blocked: the host side refuses a STOP
        C.require_rehearsal_pass({"src_ionmc_tree": C.C3_SRC_TREE})
    assert exc.value.code == 2


def test_rehearse_bind_projection_beyond_the_8h_stop_is_a_stop(bindw: Any) -> None:
    bindw["mp"].setattr(C, "c3_combine", stub_combine(rate=1.0))  # ~140 h projected
    assert C.cmd_rehearse_bind(bindw["gen"], bindw["hr"]) == 3
    rec = json.loads(bindw["out"].read_text())
    assert rec["verdict"] == "STOP" and rec["stop_units"] == []
    assert not rec["projection"]["within_cap"] and not rec["projection"]["within_stop"]
    r = C.project_c3({u["unit"]: 3.0 for u in C.c3_units()})  # between the 8 h STOP and the cap
    assert r["within_cap"] is False or r["within_stop"] is False
    mid = C.project_c3({u["unit"]: 1e9 for u in C.c3_units()})
    assert mid["within_stop"] and mid["total_s"] == pytest.approx(875.0, abs=1e-3)
    with pytest.raises(SystemExit):
        C.project_c3({})  # a unit without a measured rate


def test_rehearse_bind_two_run_ids_refuse(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    root = bind_root(tmp_path, monkeypatch)
    gen, hr = make_tree(tmp_path, lambda u, sh: "RUN-2" if (u, sh) == ("c3-att-C", 1) else "RUN-1")
    monkeypatch.setattr(D, "verify_host_run", lambda *a: ({}, "h" * 64))
    with pytest.raises(SystemExit) as exc:
        C.cmd_rehearse_bind(gen, hr)
    assert exc.value.code == 2 and not (root / C.C3_REL / C.REHEARSAL_NAME).exists()


def test_rehearse_bind_refusals(bindw: Any) -> None:
    mp, gen, hr = bindw["mp"], bindw["gen"], bindw["hr"]

    def refuses() -> None:
        with pytest.raises(SystemExit) as exc:
            C.cmd_rehearse_bind(gen, hr)
        assert exc.value.code == 2 and not bindw["out"].exists()

    mp.setattr(C, "expected_argv_c3", lambda e: [*D_ARGV, "--bogus"])  # wrong argv
    refuses()
    mp.undo()  # (the fixture's patches are undone; rebuild what the rest needs)
    mp.setattr(C, "ROOT", bindw["root"])
    mp.setattr(C, "git_status_entries", lambda: [])
    mp.setattr(
        D, "verify_host_run", lambda *a: ({}, "h" * 64)
    )  # published manifest lacks the files
    mp.setattr(C, "_git_ok", lambda *a: True)
    refuses()
    # a code diff between R and HEAD (or R not an ancestor) refuses
    mp.setattr(C, "_git_ok", lambda *a: a[0] != "diff")
    mp.setattr(D, "verify_host_run", lambda rid, g, h, sha, argv: (_manifest(g, rid), "h" * 64))
    refuses()
    mp.setattr(C, "_git_ok", lambda *a: a[0] != "merge-base")
    refuses()
    mp.setattr(C, "_git_ok", lambda *a: True)
    mp.setattr(C, "git_status_entries", lambda: [("??", ("src/ionmc/x.py",))])  # a dirty tree
    refuses()
    mp.setattr(C, "git_status_entries", lambda: [])
    (bindw["root"] / C.PLAN_REL).write_text("no A-13 here\n")  # a13 hash
    refuses()


def _manifest(g: Path, rid: str) -> dict[str, str]:
    sub = C.GENERATED_SUBDIR["rehearsal"]
    return {f"validation/generated/v3009/{sub}/{f.name}": C.B.sha256_bytes(f.read_bytes())
            for f in g.glob(f"{rid}/v3009/{sub}/*")}  # fmt: skip


def test_rehearse_bind_artifact_tamper_and_extra_refuse(bindw: Any) -> None:
    gen, hr = bindw["gen"], bindw["hr"]
    sub = C.GENERATED_SUBDIR["rehearsal"]
    extra = gen / "RUN-1" / "v3009" / sub / "stray.json"
    extra.write_text("{}")  # an artifact beyond the 112 planned ones
    with pytest.raises(SystemExit) as exc:
        C.cmd_rehearse_bind(gen, hr)
    assert exc.value.code == 2
    extra.unlink()
    f = gen / "RUN-1" / "v3009" / sub / "c3-att-C-s0.pkl"
    sealed = _manifest(gen, "RUN-1")
    bindw["mp"].setattr(D, "verify_host_run", lambda *a: (sealed, "h" * 64))
    f.write_bytes(f.read_bytes() + b"x")  # differs from the published manifest
    with pytest.raises(SystemExit) as exc:
        C.cmd_rehearse_bind(gen, hr)
    assert exc.value.code == 2 and not bindw["out"].exists()


def test_cli_flags(bindw: Any, capsys: pytest.CaptureFixture[str]) -> None:
    assert (
        C.main(["rehearse", "--bind", "--generated", str(bindw["gen"]),
                "--host-records", str(bindw["hr"])]) == 0
    )  # fmt: skip
    assert bindw["out"].is_file()
    bad = (["seeds", "--bind"], ["rehearse", "--generated", "x"], ["run", "--host-records", "x"])
    for argv in (*bad, ["rehearse", "--bind", "--unit", "c3-att-C"]):
        with pytest.raises(SystemExit) as exc:
            C.main(argv)
        assert exc.value.code == 2, argv
    assert "bootstrap" not in capsys.readouterr().out


# --- binding_validate_c3 ------------------------------------------------------------------------
def _binding(ledger: dict[str, Any]) -> dict[str, Any]:
    ents = [
        {"seed": e["seed"], "unit": e["unit"], "shard": e["shard"], "run_id": "RUN-9",
         "host_record_sha256": "1" * 64, "code_sha": "d" * 40, "record_sha256": "2" * 64}
        for e in ledger["entries"] if e["purpose"] != "rehearsal"
    ]  # fmt: skip
    return {"entries": ents}


def test_binding_validate_c3() -> None:
    ledger = json.loads(REAL_LEDGER.read_text())
    good = _binding(ledger)
    assert len(good["entries"]) == 56 and C.binding_validate_c3(ledger, good) is None
    dup = {"entries": [*good["entries"], good["entries"][0]]}
    assert "2 times" in str(C.binding_validate_c3(ledger, dup))
    miss = {"entries": good["entries"][1:]}
    assert "0 times" in str(C.binding_validate_c3(ledger, miss))
    seed = copy.deepcopy(good)
    seed["entries"][3]["seed"] += 1
    assert C.binding_validate_c3(ledger, seed) is not None
    shard = copy.deepcopy(good)
    shard["entries"][3]["shard"] = 1 - shard["entries"][3]["shard"]
    assert C.binding_validate_c3(ledger, shard) is not None
    unbound = copy.deepcopy(good)
    unbound["entries"][5]["run_id"] = None
    assert "verified run" in str(C.binding_validate_c3(ledger, unbound))
    unbound["entries"][5].update(run_id="RUN-9", host_record_sha256="zz")
    assert "verified run" in str(C.binding_validate_c3(ledger, unbound))
    surplus = {"entries": [*good["entries"], {**good["entries"][0], "seed": 1}]}
    assert "surplus" in str(C.binding_validate_c3(ledger, surplus))
    mixed = copy.deepcopy(good)
    mixed["entries"][0]["code_sha"] = "e" * 40
    assert "code sha" in str(C.binding_validate_c3(ledger, mixed))
    # PAR-HIST supplement: bound likewise by (case, arm, seed)
    ph = {
        "entries": [
            {"seed": 20904500 + i, "case": c, "arm": a}
            for i, (c, a) in enumerate((c, a) for c in C.PARHIST_CASES for a in "BK")
        ]
    }
    pb = {**good, "parhist_entries": [{**e, "run_id": "RUN-8", "host_record_sha256": "1" * 64,
                                       "code_sha": "d" * 40, "record_sha256": "3" * 64}
                                      for e in ph["entries"]]}  # fmt: skip
    assert C.binding_validate_c3(ledger, pb, ph) is None
    pb["parhist_entries"].pop()
    assert "PAR-HIST" in str(C.binding_validate_c3(ledger, pb, ph))


# ============================================================
# Part 2 (clarification 4 (g), (h)): seal --bind, seal, seal_problem, super_batches (T10, T11, T14)
# ============================================================
import os  # noqa: E402
import shutil  # noqa: E402
import subprocess  # noqa: E402
from types import SimpleNamespace  # noqa: E402

GIT_ENV = {
    **os.environ, "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t", "GIT_COMMITTER_NAME": "t",
    "GIT_COMMITTER_EMAIL": "t@t", "GIT_CONFIG_NOSYSTEM": "1",
}  # fmt: skip
MARKER = ("- 2026-12-24 A-13 item (13) hold cleared (IR-20261220-163255-DFBCA9): answered by the "
          "operator; no model change.")  # fmt: skip
B1_FILES = ("par-fn-attempt-2.json", "perf-grade-attempt-2.json")


def git(root: Path, *args: str) -> str:
    r = subprocess.run(["git", "-c", "commit.gpgsign=false", *args], cwd=root, check=True,
                       capture_output=True, text=True, env=GIT_ENV)  # fmt: skip
    return r.stdout.strip()


def commit(root: Path, msg: str = "x") -> str:
    git(root, "add", "-A")
    git(root, "commit", "-q", "--allow-empty", "-m", msg)
    return git(root, "rev-parse", "HEAD")


def _sha(b: bytes) -> str:
    return str(C.B.sha256_bytes(b))


def _put(root: Path, rel: str, data: bytes | str) -> None:
    p = root / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(data if isinstance(data, bytes) else data.encode())


@pytest.fixture
def repo(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Any:
    """A real temporary git repository R -> S (records), the plan with a cleared hold marker, the
    real ledger, a PAR-HIST ledger, b1 attempt-2 stubs; ``C.ROOT`` and the src tree are patched."""
    root = tmp_path / "repo"
    root.mkdir()
    git(root, "init", "-q")
    plan = PLAN.read_text(encoding="utf-8")
    assert C._hold_lines(plan) == []
    _put(root, C.PLAN_REL, plan.rstrip("\n") + "\n" + MARKER + "\n")
    _put(root, "src/ionmc/x.py", "x = 1\n")
    _put(root, "validation/scripts/y.py", "y = 1\n")
    _put(root, "tests/z.py", "z = 1\n")
    _put(root, f"{C.C3_REL}/{C.LEDGER_NAME}", REAL_LEDGER.read_bytes())
    _put(root, f"{C.C3_REL}/{C.PRED_NAME}", b"{}")
    for n in B1_FILES:
        _put(root, f"{C.B1_REL}/{n}", f'{{"n": "{n}"}}')
    monkeypatch.setattr(C, "ROOT", root)
    r_sha = commit(root, "R")
    tree = git(root, "rev-parse", f"{r_sha}:src/ionmc")
    monkeypatch.setattr(C, "C3_SRC_TREE", tree)
    plan_b = (root / C.PLAN_REL).read_bytes()
    ident = {"code_sha": r_sha, "src_ionmc_tree": tree}
    ph = C.parhist_doc({}, ident, root / C.PLAN_REL)
    _put(root, f"{C.C3_REL}/{C.PARHIST_LEDGER_NAME}", json.dumps(ph, indent=1) + "\n")
    hold_sha = _sha(C._hold_lines(plan_b.decode())[0].encode())
    units = {u["unit"]: {"eff_digest": "e" * 64} for u in C.c3_units()}
    reh = {"verdict": "PASS", "code_sha": r_sha, "src_ionmc_tree": tree, "units": units,
           "predicates_sha256": _sha(b"{}"), "plan_sha256": _sha(plan_b), "run_id": "RUN-reh",
           "host_record_sha256": "a" * 64, "hold_marker_line_sha256": hold_sha,
           "footer": C.FOOTER}  # fmt: skip
    _put(root, f"{C.C3_REL}/{C.REHEARSAL_NAME}", json.dumps(reh, indent=1) + "\n")
    s_sha = commit(root, "S")
    return {"root": root, "tmp": tmp_path, "R": r_sha, "S": s_sha, "tree": tree, "hold": hold_sha,
            "plan_sha": _sha(plan_b), "mp": monkeypatch, "reh": reh}  # fmt: skip


def evidence_tree(
    rp: Any, sha_of: Any = None, eff_of: Any = None
) -> tuple[Path, Path, dict[str, Any]]:
    """Published evidence directories (28 x 4 artifacts, six PAR-HIST records), one run per job."""
    tmp, s_sha = rp["tmp"], rp["S"]
    gen, hr = tmp / "generated", tmp / "host-records"
    for d in (gen, hr):
        shutil.rmtree(d, ignore_errors=True)
    hr.mkdir()
    sub = C.GENERATED_SUBDIR["evidence"]
    argv_of: dict[str, tuple[list[str], str]] = {
        "RUN-reh": (C.expected_argv_c3({"cmd": "rehearse"}), rp["R"])}  # fmt: skip
    common = {"src_ionmc_tree": rp["tree"], "ledger_sha256": C.C3_LEDGER_SHA256,
              "a13_rule_text_sha256": C.A13_HASH_EXPECTED, "plan_sha256": rp["plan_sha"],
              "predicates_sha256": _sha(b"{}"), "hold_marker_sha256": rp["hold"]}  # fmt: skip
    for u in C.c3_units():
        rid = f"RUN-{u['unit']}"
        argv_of[rid] = (C.expected_argv_c3({"cmd": "run", "unit": u["unit"]}), s_sha)
        for sh in (0, 1):
            p = C.unit_plan(u, sh, "evidence")
            rec = {"plan": p, "n": p["n"], "wall_s": 1.0, "dirty": False, "mode": "evidence",
                   "code_sha": sha_of(u["unit"]) if sha_of else s_sha, "ledger_model": u["model"],
                   "eff_digest": eff_of(u["unit"]) if eff_of else "e" * 64, **common}  # fmt: skip
            D.write_partial(rec, {"edep": [sh]}, False, gen / rid / "v3009" / sub)
    ph_doc = json.loads((rp["root"] / C.C3_REL / C.PARHIST_LEDGER_NAME).read_text())
    ph_sha = _sha((rp["root"] / C.C3_REL / C.PARHIST_LEDGER_NAME).read_bytes())
    for e in ph_doc["entries"]:
        rid = f"RUN-ph-{e['case']}-{e['arm']}"
        argv_of[rid] = (C.expected_argv_c3({"cmd": "run", "par_hist": True, "case": e["case"],
                                            "arm": e["arm"]}), s_sha)  # fmt: skip
        rec = {"schema": C.SCHEMA_PARHIST, "cmd": "par-hist", "case": e["case"], "arm": e["arm"],
               "seeds": [e["seed"]], "verdict": "PASS", "code_sha": s_sha, "dirty": False,
               "parhist_ledger_sha256": ph_sha, "footer": C.FOOTER,
               "not_a_clinical_claim": True, **common}  # fmt: skip
        d = gen / rid / "v3009" / sub
        d.mkdir(parents=True)
        (d / f"par-hist-{e['case']}-{e['arm']}.json").write_text(json.dumps(rec))
    return gen, hr, argv_of


def fake_summary(u: Any, comb: Any, shards: Any, rid: str, host_sha: str, row: Any, b: int = 10
                 ) -> dict[str, Any]:  # fmt: skip
    """A summary with the fields the seal reads (summarise / super-batches are tested apart)."""
    recs = [r for r, _ in shards]
    off = u["control"] == "nuclear-off"
    table = None if off else (C.DEFAULT_TABLE_ID if u["model"] == "M_B" else C.CANDIDATE_TABLE_ID)
    sm = {"unit": u["unit"], "schema": C.SCHEMA_SUMMARY, "row": u["row"], "case": u["case"],
          "control": u["control"], "model": u["model"], "arm": u["arm"],
          "ledger_model": recs[0]["ledger_model"], "n": 20000, "batches": 400,
          "seeds": [r["plan"]["seed"] for r in recs], "eff_digest": recs[0]["eff_digest"],
          "table_id": table,
          "npz_sha256": None if off else ("1" if u["model"] == "M_B" else "2") * 64,
          "src_ionmc_tree": recs[0]["src_ionmc_tree"], "code_sha": recs[0]["code_sha"],
          "run_id": rid, "host_record_sha256": host_sha, "cons5": {
              "counters": None, "within_bounds": None if off else True, "violations": [],
              "nuclear_off": off},
          "shards": [{"shard": int(r["plan"]["shard"]), "seed": int(r["plan"]["seed"]),
                      "json_sha256": j, "pkl": r["pkl"], "pkl_sha256": r["pkl_sha256"],
                      "content_sha256": r["content_sha256"]} for r, j in shards],
          "super_batches": {"B": b}, "footer": C.FOOTER, "not_a_clinical_claim": True}  # fmt: skip
    if u["model"] == "M_K" and not off:
        sm["ion_candidate"] = {"name": "a12-k", "table_id": C.CANDIDATE_TABLE_ID}
    return sm


def install_stubs(rp: Any, argv_of: Any, bad_unit: str | None = None) -> None:
    mp = rp["mp"]

    def verify(rid: str, g: Path, h: Path, sha: str, argv: list[str]) -> tuple[dict[str, str], str]:
        want = argv_of.get(rid)
        if want is None or argv != want[0] or sha != want[1]:
            raise SystemExit("refused: host run did not execute the planned command")
        files = {f"validation/generated/v3009/{f.parent.name}/{f.name}": _sha(f.read_bytes())
                 for f in g.glob(f"{rid}/v3009/*/*")}  # fmt: skip
        return files, "a" * 64

    mp.setattr(D, "verify_host_run", verify)
    mp.setattr(C, "c3_combine", stub_combine(bad_unit=bad_unit))
    mp.setattr(C, "unit_summary", fake_summary)


def run_bind(rp: Any, gen: Path, hr: Path) -> int:
    return int(C.cmd_seal_bind(gen, hr))


def c3files(rp: Any, pattern: str) -> list[Path]:
    return sorted((rp["root"] / C.C3_REL).glob(pattern))


def bound(rp: Any, **kw: Any) -> Any:
    gen, hr, argv_of = evidence_tree(rp, **kw)
    install_stubs(rp, argv_of)
    return gen, hr


def test_seal_bind_writes_binding_parhist_and_summaries_once(
    repo: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    gen, hr = bound(repo)
    assert run_bind(repo, gen, hr) == 0
    c3 = repo["root"] / C.C3_REL
    binding = json.loads((c3 / C.BINDING_NAME).read_text())
    ledger = json.loads(REAL_LEDGER.read_text())
    ph = json.loads((c3 / C.PARHIST_LEDGER_NAME).read_text())
    assert C.binding_validate_c3(ledger, binding, ph) is None
    assert binding["code_sha"] == repo["S"] and binding["rehearsal_code_sha"] == repo["R"]
    assert len(binding["entries"]) == 56 and len(binding["parhist_entries"]) == 6
    e0 = binding["entries"][0]
    assert set(e0) == {"seed", "unit", "shard", "run_id", "host_record_sha256", "code_sha",
                       "record_sha256"}  # fmt: skip
    assert e0["seed"] == 20903500 and e0["record_sha256"] == _sha(
        next(gen.glob(f"RUN-{e0['unit']}/v3009/*/{e0['unit']}-s0.json")).read_bytes()
    )
    p0 = binding["parhist_entries"][0]
    assert set(p0) == {"seed", "case", "arm", "run_id", "host_record_sha256", "code_sha",
                       "record_sha256"}  # fmt: skip
    pcs = c3files(repo, "par-hist-*.json")
    assert len(pcs) == 6 and len(c3files(repo, "summary-*.json")) == 28
    cp = json.loads((c3 / "par-hist-he150-B.json").read_text())
    assert cp["verdict"] == "PASS" and cp["bound_run_id"] == "RUN-ph-he150-B"
    assert (
        cp["host_record_sha256"] == "a" * 64
        and cp["published_record_sha256"] == p0["record_sha256"]
    )
    out = capsys.readouterr().out
    assert "c3-case22-B" in out and "wrote" in out
    # T14: the footer, no `source` key anywhere
    for f in (c3 / C.BINDING_NAME, *pcs, *c3files(repo, "summary-*.json")):
        d = json.loads(f.read_text())
        assert d["footer"] == C.FOOTER and d["not_a_clinical_claim"] is True
        assert "source" not in C._walk_keys(d), f.name
    before = (c3 / C.BINDING_NAME).read_bytes()
    with pytest.raises(SystemExit) as exc:  # written once
        run_bind(repo, gen, hr)
    assert exc.value.code == 2 and (c3 / C.BINDING_NAME).read_bytes() == before


def test_seal_bind_cons5_violation_writes_seal_stop_and_nothing_else(repo: Any) -> None:
    gen, hr, argv_of = evidence_tree(repo)
    install_stubs(repo, argv_of, bad_unit="c3-case24-K")
    assert run_bind(repo, gen, hr) == C.EXIT_STOP == 3
    stop = json.loads((repo["root"] / C.C3_REL / C.SEAL_STOP_NAME).read_text())
    assert stop["code_sha"] == repo["S"] and stop["units_with_violations"] == {
        "c3-case24-K": ["queue_overflow"]}  # fmt: skip
    assert stop["footer"] == C.FOOTER and "source" not in C._walk_keys(stop)
    assert not c3files(repo, "summary-*.json") and not c3files(repo, "par-hist-*.json")
    assert not (repo["root"] / C.C3_REL / C.BINDING_NAME).exists()
    with pytest.raises(SystemExit) as exc:  # the stop blocks a re-run
        run_bind(repo, gen, hr)
    assert exc.value.code == 2


def test_seal_bind_parhist_fail_is_a_stop(repo: Any) -> None:
    gen, hr = bound(repo)
    f = next(gen.glob("RUN-ph-c250-K/v3009/*/par-hist-c250-K.json"))
    rec = json.loads(f.read_text())
    f.write_text(json.dumps({**rec, "verdict": "FAIL"}))
    argv_of_run = next(gen.glob("RUN-ph-c250-K"))
    assert argv_of_run.name == "RUN-ph-c250-K"
    assert run_bind(repo, gen, hr) == 3
    stop = json.loads((repo["root"] / C.C3_REL / C.SEAL_STOP_NAME).read_text())
    assert stop["par_hist_not_pass"] == [{"case": "c250", "arm": "K", "verdict": "FAIL"}]
    assert (
        not c3files(repo, "summary-*.json")
        and not (repo["root"] / C.C3_REL / C.BINDING_NAME).exists()
    )


def refused(rp: Any, gen: Path, hr: Path) -> None:
    with pytest.raises(SystemExit) as exc:
        run_bind(rp, gen, hr)
    assert exc.value.code == 2
    c3 = rp["root"] / C.C3_REL
    assert not (c3 / C.BINDING_NAME).exists() and not c3files(rp, "summary-*.json")
    assert not (c3 / C.SEAL_STOP_NAME).exists()


def test_seal_bind_refusals(repo: Any) -> None:
    # a unit digest that differs from the rehearsal's
    gen, hr = bound(repo, eff_of=lambda u: "f" * 64 if u == "c3-att-C" else "e" * 64)
    refused(repo, gen, hr)


def test_seal_bind_two_evidence_shas_refuse(tmp_path: Path, repo: Any) -> None:
    gen, hr = bound(repo, sha_of=lambda u: "b" * 40 if u == "c3-att-C" else repo["S"])
    refused(repo, gen, hr)


def test_seal_bind_head_is_not_s_refuses(repo: Any) -> None:
    gen, hr = bound(repo)
    commit(repo["root"], "an extra commit: HEAD is no longer S")
    refused(repo, gen, hr)


def test_seal_bind_wrong_argv_tamper_extra_and_stale_records_refuse(repo: Any) -> None:
    gen, hr, argv_of = evidence_tree(repo)
    install_stubs(repo, argv_of)
    argv_of["RUN-c3-att-C"] = (["bogus"], repo["S"])  # the signed run executed another command
    refused(repo, gen, hr)
    argv_of["RUN-c3-att-C"] = (C.expected_argv_c3({"cmd": "run", "unit": "c3-att-C"}), repo["S"])
    extra = gen / "RUN-c3-att-C" / "v3009" / C.GENERATED_SUBDIR["evidence"] / "stray.json"
    extra.write_text("{}")
    refused(repo, gen, hr)
    extra.unlink()
    f = next(gen.glob("RUN-c3-att-C/v3009/*/c3-att-C-s0.pkl"))
    f.write_bytes(f.read_bytes() + b"x")  # the partial is tampered after the run
    refused(repo, gen, hr)
    (repo["root"] / C.C3_REL / "summary-c3-att-C.json").write_text("{}")  # a stale record exists
    with pytest.raises(SystemExit) as exc:
        run_bind(repo, gen, hr)
    assert exc.value.code == 2


def test_seal_bind_dirty_tree_and_missing_rehearsal_refuse(repo: Any) -> None:
    gen, hr = bound(repo)
    (repo["root"] / "src/ionmc/x.py").write_text("x = 2\n")
    refused(repo, gen, hr)
    git(repo["root"], "checkout", "src/ionmc/x.py")
    rehp = repo["root"] / C.C3_REL / C.REHEARSAL_NAME
    rec = json.loads(rehp.read_text())
    rehp.write_text(json.dumps({**rec, "verdict": "STOP"}))
    refused(repo, gen, hr)


# --- seal --------------------------------------------------------------------------------------
def sealed_repo(rp: Any, extra: Any = None) -> tuple[Path, Path]:
    """Run ``seal --bind`` at S, optionally edit the tree (``extra``), commit T."""
    gen, hr = bound(rp)
    assert run_bind(rp, gen, hr) == 0
    if extra is not None:
        extra(rp["root"])
    rp["T"] = commit(rp["root"], "T")
    return gen, hr


def test_seal_writes_the_manifest_once_and_seal_problem_accepts_it(
    repo: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    gen, hr = sealed_repo(repo)
    root = repo["root"]
    assert C.cmd_seal(gen, hr) == 0
    mp = root / C.C3_REL / C.SEAL_MANIFEST_NAME
    m = json.loads(mp.read_text())
    assert m["evidence_sha"] == repo["S"] and m["bind_sha"] == repo["T"]
    assert m["rehearsal_sha"] == repo["R"] and m["src_ionmc_tree"] == repo["tree"]
    assert m["plan_sha256_at_S"] == m["plan_sha256_at_T"] == repo["plan_sha"]
    assert m["a13_rule_text_sha256"] == m["a13_rule_text_sha256_at_S"] == C.A13_HASH_EXPECTED
    assert m["hold_marker_line"] == MARKER and m["hold_marker_line_sha256"] == _sha(MARKER.encode())
    assert m["files_sha256"][C.LEDGER_NAME] == C.C3_LEDGER_SHA256 == m["ledger_sha256"]
    assert m["tables"]["baseline"]["table_id"] == C.DEFAULT_TABLE_ID
    assert m["tables"]["candidate"]["npz_sha256"] == "2" * 64
    assert len(m["units"]) == 28 and len(m["par_hist"]) == 6
    u = m["units"]["c3-case23-K"]
    assert set(u) >= {"row", "arm", "model", "ledger_model", "case", "control", "seeds", "n",
                      "shards",
                      "batches", "eff_digest", "table_id", "npz_sha256", "ion_candidate", "run_id",
                      "host_record_sha256", "published", "summary", "summary_sha256",
                      "cons5_within_bounds"}  # fmt: skip
    assert u["shards"] == 2 and len(u["published"]) == 2 and u["cons5_within_bounds"] is True
    assert m["units"]["c3-tdfulln-C"]["table_id"] is None
    assert m["units"]["c3-tdfulln-C"]["ledger_model"] == "M_K"  # the ledger/record difference
    assert m["ci_forced_path_run_id"] is None and "Status entry" in m["ci_forced_path_note"]
    assert sorted(m["b1r_attempt2_records"]) == sorted(B1_FILES)
    assert m["topas"]["no_topas_bundles"] is True and m["topas"]["no_topas_records"] is True
    assert m["topas"]["entries"] == json.loads(REAL_LEDGER.read_text())["topas"]["entries"]
    assert m["labels"] == ["single-node", "same-technique"] and m["k1_status"] == "UNVALIDATED"
    assert m["item10_reading"] == "TOPAS agreement is not data validation"
    assert "source" not in C._walk_keys(m) and m["footer"] == C.FOOTER
    assert capsys.readouterr().out.strip().endswith("commit it as U")
    # seal_problem at T (before the manifest commit) and at U
    assert C.seal_problem(m, repo["T"], generated=gen, host_records=hr) is None
    u_sha = commit(root, "U")
    assert C.seal_problem(m, u_sha, generated=gen, host_records=hr) is None
    assert C.cmd_seal_verify(gen, hr) == 0 and capsys.readouterr().out.strip() == "OK"
    with pytest.raises(SystemExit) as exc:  # re-sealing is refused
        C.cmd_seal(gen, hr)
    assert exc.value.code == 2


@pytest.mark.parametrize("what", ["extra-file", "plan-edit", "script-edit", "src-edit", "decision"])
def test_seal_refuses_a_forbidden_s_to_t_diff(repo: Any, what: str) -> None:
    def edit(root: Path) -> None:
        if what == "extra-file":
            _put(root, f"{C.C3_REL}/notes.json", "{}")
        elif what == "plan-edit":
            (root / C.PLAN_REL).write_text((root / C.PLAN_REL).read_text() + "an edit\n")
        elif what == "script-edit":
            (root / "validation/scripts/y.py").write_text("y = 2\n")
        elif what == "src-edit":
            (root / "src/ionmc/x.py").write_text("x = 2\n")
        else:
            _put(root, "decisions/0047-x.md", "edit\n")

    gen, hr = sealed_repo(repo, edit)
    with pytest.raises(SystemExit) as exc:
        C.cmd_seal(gen, hr)
    assert exc.value.code == 2 and not (repo["root"] / C.C3_REL / C.SEAL_MANIFEST_NAME).exists()


def test_seal_refuses_a_missing_summary_and_a_topas_record(repo: Any) -> None:
    gen, hr = sealed_repo(repo, lambda root: (root / C.C3_REL / "summary-c3-att-C.json").unlink())
    with pytest.raises(SystemExit) as exc:
        C.cmd_seal(gen, hr)
    assert exc.value.code == 2
    # a TOPAS bundle / record in the c3 directory refuses
    for name in ("topas-frozen-bundles-c3.json", "topas-record-c3-22.json"):
        git(repo["root"], "reset", "-q", "--hard", repo["S"])
        gen, hr = sealed_repo(repo, lambda root, n=name: _put(root, f"{C.C3_REL}/{n}", "{}"))
        with pytest.raises(SystemExit) as exc:
            C.cmd_seal(gen, hr)
        assert exc.value.code == 2, name


def _seal_setup(repo: Any) -> tuple[Path, Path, dict[str, Any], str]:
    gen, hr = sealed_repo(repo)
    assert C.cmd_seal(gen, hr) == 0
    m = json.loads((repo["root"] / C.C3_REL / C.SEAL_MANIFEST_NAME).read_text())
    return gen, hr, m, repo["T"]


def test_seal_t_to_u_allows_only_the_manifest(repo: Any) -> None:
    gen, hr, m, t_sha = _seal_setup(repo)
    root = repo["root"]
    _put(root, "stray.txt", "x")
    u_sha = commit(root, "U with a stray file")
    why = C.seal_problem(m, u_sha, generated=gen, host_records=hr)
    assert why is not None and "T -> U" in why
    git(root, "reset", "-q", "--hard", t_sha)
    (root / C.C3_REL / C.SEAL_MANIFEST_NAME).write_text(json.dumps(m))
    u_sha = commit(root, "U")
    assert C.seal_problem(m, u_sha, generated=gen, host_records=hr) is None


def _flip_summary(m: dict[str, Any]) -> None:
    m["units"]["c3-att-C"]["summary_sha256"] = "0" * 64


def _flip_binding(m: dict[str, Any]) -> None:
    m["files_sha256"][C.BINDING_NAME] = "0" * 64


def _flip_b1(m: dict[str, Any]) -> None:
    m["b1r_attempt2_records"][B1_FILES[0]] = "0" * 64


def _flip_published(m: dict[str, Any]) -> None:
    m["units"]["c3-case23-K"]["published"][1]["pkl_sha256"] = "0" * 64


def _flip_host(m: dict[str, Any]) -> None:
    m["par_hist"][2]["host_record_sha256"] = "0" * 64


def _flip_a13(m: dict[str, Any]) -> None:
    m["a13_rule_text_sha256"] = "0" * 64


@pytest.mark.parametrize("flip", [_flip_summary, _flip_binding, _flip_b1, _flip_published,
                                  _flip_host, _flip_a13])  # fmt: skip
def test_seal_problem_detects_a_flipped_digest(repo: Any, flip: Any) -> None:
    gen, hr, m, t_sha = _seal_setup(repo)
    assert C.seal_problem(m, t_sha, generated=gen, host_records=hr) is None
    bad = json.loads(json.dumps(m))
    flip(bad)
    why = C.seal_problem(bad, t_sha, generated=gen, host_records=hr)
    assert why is not None and why != ""


def test_seal_problem_detects_a_forged_run_and_a_failed_parhist_blob(repo: Any) -> None:
    gen, hr, m, t_sha = _seal_setup(repo)
    f = next(gen.glob("RUN-c3-att-C/v3009/*/c3-att-C-s1.json"))
    f.write_text(f.read_text() + " ")  # differs from the signed run's manifest
    why = C.seal_problem(m, t_sha, generated=gen, host_records=hr)
    assert why is not None and "published artifact" in why
    assert C.seal_problem(m, t_sha, generated=gen, host_records=hr, verify_runs=False) is None
    # a PAR-HIST copy that is not PASS in the committed blob
    root = repo["root"]
    p = root / C.C3_REL / "par-hist-o300-K.json"
    p.write_text(json.dumps({**json.loads(p.read_text()), "verdict": "FAIL"}))
    why = C.seal_problem(
        m, commit(root, "tamper"), generated=gen, host_records=hr, verify_runs=False
    )
    assert why is not None


def test_seal_problem_is_total_on_garbage() -> None:
    assert C.seal_problem({}, "HEAD") is not None
    assert C.seal_problem({"schema": C.SCHEMA_SEAL}, "HEAD") is not None


def test_cli_seal_flags(repo: Any) -> None:
    for argv in (["seal", "--bind", "--verify"], ["seeds", "--verify"],
                 ["seal", "--unit", "c3-att-C"],
                 ["predicates", "--bind"], ["seal", "--par-hist"]):  # fmt: skip
        with pytest.raises(SystemExit) as exc:
            C.main(argv)
        assert exc.value.code == 2, argv
    gen, hr = bound(repo)
    assert C.main(["seal", "--bind", "--generated", str(gen), "--host-records", str(hr)]) == 0


# --- T11 super_batches --------------------------------------------------------------------------
NZ, NZF, NZL = 60, 30, 5
Z_AX = (np.arange(NZ) + 0.5) * 1.0


def _bragg() -> np.ndarray:
    return np.asarray(np.exp(-0.5 * ((Z_AX - 40.0) / 3.0) ** 2) + 0.02 * (Z_AX < 40.0))


def synthetic_result(nb: int = 40, amp: Any = None) -> tuple[Any, dict[str, np.ndarray]]:
    """A fake run whose every per-batch tally is ``amplitude[b] x`` a fixed shape, so the batch
    structure is known exactly (R80 and the planes are the same in every super-batch)."""
    rng = np.random.default_rng(7)
    amp = rng.uniform(0.5, 1.5, nb) if amp is None else np.asarray(amp)
    be = amp[:, None, None, None] * _bragg()[None, None, None, :]
    fz = {z: amp[:, None, None, None] * np.linspace(1.0 / z, 0.2 / z, NZF)[None, None, None, :]
          for z in (1, 2)}  # fmt: skip
    lz = {z: amp[:, None, None, None] * (1.0 + np.arange(20)[None, :, None, None] * 0.0
                                          + 0.1 * np.arange(20)[None, None, :, None] ** 2
                                          + np.zeros((1, 1, 1, NZL)))
          for z in (1, 2)}  # fmt: skip
    # lz has shape [B, 20, 20, NZL]: broadcast the lateral profile (x, y) over the depth bins

    def mean_of(a: np.ndarray, sl: slice) -> np.ndarray:
        return np.asarray(a[sl].mean(axis=0))

    grids = [SimpleNamespace(name="idd", batch_energy_mev=be),
             SimpleNamespace(name="flu"), SimpleNamespace(name="lat")]  # fmt: skip
    eff = SimpleNamespace(channels=SimpleNamespace(channels=[SimpleNamespace(grid=1),
                                                             SimpleNamespace(grid=2)]))  # fmt: skip
    res = SimpleNamespace(n_batches=nb, grids=grids, effective_config=eff)

    def sub(_res: Any, gi: int, sl: slice) -> dict[str, np.ndarray]:
        if gi == 1:
            return {f"fz{z}": mean_of(fz[z], sl) for z in (1, 2)}
        return {f"lz{z}": mean_of(lz[z], sl) for z in (1, 2)}

    arrays = {"idd__energy": be.mean(axis=0)}
    for z in (1, 2):
        arrays[f"flu__q__fz{z}__mean"] = fz[z].mean(axis=0)
        arrays[f"lat__q__lz{z}__mean"] = lz[z].mean(axis=0)
    res.sub = sub
    return res, arrays


def _comb(res: Any, arrays: Any, nuclear: bool = True, n: int = 20000) -> dict[str, Any]:
    plan = {"ion": "He", "nuclear": nuclear}
    return {"result": res, "arrays": arrays, "meta": {"plan": plan, "n": n}}


def test_super_batches_average_to_the_combined_value_and_se_is_std_over_sqrt_b(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    res, arrays = synthetic_result()
    monkeypatch.setattr(C, "_sub_quantities", res.sub)
    sb = C.super_batches(_comb(res, arrays))
    assert (
        sb["B"] == 10
        and sb["batches_per_super_batch"] == 4
        and sb["histories_per_super_batch"] == 2000
    )
    by = {e["name"]: e for e in sb["estimators"]}
    assert {"r80_mm", "tail_fraction_r80_plus_1cm", "survival_primary_zp_at_0p9_r80",
            "plane_fluence_z1_at_0p25_r80", "plane_fluence_z2_at_0p95_r80", "thin_partial_z1",
            "lateral_second_moment_mm2_z1_at_0p5_r80",
            "lateral_second_moment_mm2_z2_at_0p95_r80"} <= set(by)  # fmt: skip
    assert "thin_partial_z0" not in by  # He: Z_P - 2 = 0 is not scored
    for name, e in by.items():
        vals = np.asarray([np.nan if v is None else v for v in e["values"]])
        assert len(e["values"]) == 10
        assert e["se"] == pytest.approx(np.nanstd(vals, ddof=1) / np.sqrt(10), rel=1e-12, abs=0), (
            name
        )
        assert e["mean"] == pytest.approx(np.nanmean(vals), rel=1e-14, abs=0)
        if name.startswith(("plane_fluence", "lateral_second")):  # linear in the batch signal
            assert e["mean"] == pytest.approx(e["combined"], rel=1e-12), name
    # the amplitude is the only batch signal: a linear estimator tracks it, a ratio does not
    plane = np.asarray(by["plane_fluence_z1_at_0p5_r80"]["values"])
    amp = res.grids[0].batch_energy_mev[:, 0, 0, 0] / _bragg()[0]
    want = amp.reshape(10, 4).mean(axis=1)
    assert plane / plane[0] == pytest.approx(want / want[0], rel=1e-12)
    surv = np.asarray(by["survival_primary_zp_at_0p9_r80"]["values"])
    assert surv == pytest.approx(surv[0], rel=1e-12)
    assert sb["unavailable"] == [] and set(sb["curves"]) >= {
        "idd_mev_per_primary_1mm",
        "fluence_z1_2mm",
    }
    assert len(sb["curves"]["idd_mev_per_primary_1mm"]) == 10
    json.dumps(sb, allow_nan=False)  # strict JSON: no NaN, no inf


def test_super_batches_is_exactly_the_mean_for_dyadic_batch_values(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    amp = np.tile([0.5, 1.0, 1.5, 2.0], 10)  # 4-batch super-batches all equal: se = 0
    res, arrays = synthetic_result(amp=amp)
    monkeypatch.setattr(C, "_sub_quantities", res.sub)
    by = {e["name"]: e for e in C.super_batches(_comb(res, arrays))["estimators"]}
    e = by["plane_fluence_z1_at_0p5_r80"]
    assert (
        e["mean"]
        == pytest.approx(e["values"][0], rel=1e-14)
        == pytest.approx(e["combined"], rel=1e-14)
    )
    assert e["se"] < 1e-15 and e["n_valid"] == 10


def test_super_batches_nuclear_off_and_refusals(monkeypatch: pytest.MonkeyPatch) -> None:
    res, arrays = synthetic_result()
    sb = C.super_batches(_comb(res, {"idd__energy": arrays["idd__energy"]}, nuclear=False))
    names = {e["name"] for e in sb["estimators"]}
    assert "r80_mm" in names and not any(n.startswith("plane_fluence") for n in names)
    assert sb["unavailable"] and all(x["values"] is None and x["reason"] for x in sb["unavailable"])
    res33, arrays33 = synthetic_result(nb=33)
    with pytest.raises(SystemExit) as exc:  # not divisible into ten equal super-batches
        C.super_batches(_comb(res33, arrays33))
    assert exc.value.code == 2


def test_super_batches_on_the_real_engine_path_and_a_real_summary(patched: Any) -> None:
    """``_sub_quantities`` is the engine's own ``_grid_quantities`` on sliced accumulators: two
    super-batches of two batches reproduce the combined quantity means (a linear estimator)."""
    comb = C.c3_combine(_parts(patched), "rehearsal", run_ids={0: "RUN-t", 1: "RUN-t"})
    res = comb["result"]
    flu = [i for i, g in enumerate(res.grids) if g.name == "flu"]
    if not flu:
        pytest.skip("the synthetic world has no flu grid")
    q = C._sub_quantities(res, flu[0], slice(0, res.n_batches))
    for qn, mean in q.items():
        assert np.array_equal(mean, comb["arrays"][f"flu__q__{qn}__mean"]), qn
    half = [C._sub_quantities(res, flu[0], slice(k * 2, k * 2 + 2)) for k in (0, 1)]
    for qn in ("fz1",):
        assert (half[0][qn] + half[1][qn]) / 2.0 == pytest.approx(q[qn], rel=1e-12, abs=0)


def test_unit_summary_is_summarise_plus_the_c3_fields(patched: Any) -> None:
    parts = _parts(patched)
    for j, (r, _) in enumerate(parts):
        r.update(content_sha256=f"{j}" * 64, npz_sha256="n" * 64, pkl=f"x{j}.pkl",
                 pkl_sha256="p" * 64, src_ionmc_tree=C.C3_SRC_TREE)  # fmt: skip
    comb = C.c3_combine(parts, "rehearsal", run_ids={0: "RUN-t", 1: "RUN-t"})
    u = C.unit_by_name(UNIT)
    row = C.cons5_table({UNIT: comb})[UNIT]
    shards = [(r, "s" * 64) for r, _ in parts]
    sm = C.unit_summary(u, comb, shards, "RUN-t", "a" * 64, row, b=2)
    cons5s = [r["accounting"]["cons5"] for r, _ in parts]
    meta = {**comb["meta"], "dirty": False, "per_shard_cons5": cons5s}
    ref = D.summarise({"arrays": comb["arrays"], "meta": meta})
    for k, v in ref.items():
        assert C._clean(sm[k]) == C._clean(v), k  # NaN-safe (strict JSON: NaN -> null)
    assert sm["row"] == u["row"] and sm["arm"] == "B" and sm["model"] == "M_B"
    assert sm["run_id"] == "RUN-t" and sm["host_record_sha256"] == "a" * 64
    assert sm["cons5"]["within_bounds"] is True and sm["cons5"]["nuclear_off"] is False
    assert sm["super_batches"]["B"] == 2 and "source" not in C._walk_keys(sm)
    assert "ion_candidate" not in sm and "labels" not in sm
    assert sm["seen_adjacent"]["observables"] == ["TD-FULL-N"]  # case 22: He 200
    est = {e["name"]: e for e in sm["super_batches"]["estimators"]}
    assert est["r80_mm"]["combined"] == pytest.approx(sm["r80_mm"], nan_ok=True)
    json.dumps(sm["super_batches"], allow_nan=False)
    assert C.seen_adjacent_for(C.unit_by_name("c3-case24-K"))["observables"] == [
        "TD-FULL-N", "DIST", "LAT-FRAG"]  # fmt: skip
    assert C.seen_adjacent_for(C.unit_by_name("c3-case22-B"))["observables"] == ["TD-FULL-N"]
    assert C.seen_adjacent_for(C.unit_by_name("c3-case26-K")) is None
    assert C.seen_adjacent_for(C.unit_by_name("c3-case23-B")) is None
