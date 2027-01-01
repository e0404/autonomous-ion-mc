"""V3-009 A-13 clarification 4 (b), (c), (i): the sandbox side of ``v3009_c3.py``, part 1:
``c3_combine``, ``cons5_table``, ``rehearse --bind`` (rehearsal record, projection) and
``binding_validate_c3``.  Synthetic: temporary roots, a signed host-record stub, the synthetic
table world; no history is transported at a fresh case and no real nuclear table is loaded.
Not a clinical claim.
"""

from __future__ import annotations

import contextlib
import copy
import gc
import hashlib
import importlib.util
import json
import sys
from datetime import UTC, datetime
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
            a13_rule_text_sha256=C.A13_HASH_EXPECTED, plan_sha256="d" * 64,
            predicates_sha256="q" * 64, hold_marker_sha256="b" * 64, ledger_model="M_B",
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


REH_DURATION = 1234.5


def host_record_of(rid: str, files: dict[str, str], argv: list[str], sha: str,
                   duration: float = REH_DURATION) -> dict[str, Any]:  # fmt: skip
    """A synthetic signed-record body (the attestation is stubbed by ``fake_verify``)."""
    return {"task_id": "V3-009", "run_id": rid, "sha": sha, "sha_after": sha, "argv": argv,
            "succeeded": True, "exit_code": 0, "timed_out": False, "dirty_before": False,
            "dirty_after": False, "committed_state_unchanged": True, "duration_seconds": duration,
            "output_manifest_sha256": C._manifest_digest(files)}  # fmt: skip


def fake_verify(record: dict[str, Any], task: str, sha: str, rid: str, trust: Any,
                expected_output_manifest_sha256: str | None = None) -> tuple[str, str]:  # fmt: skip
    """The identity half of ``hrr.verify_run_record`` (the attestation needs the signer's key)."""
    want = {"task_id": task, "sha": sha, "run_id": rid,
            "output_manifest_sha256": expected_output_manifest_sha256}  # fmt: skip
    for k, v in want.items():
        if record.get(k) != v:
            return "invalid", f"signed identity mismatch: {k}"
    return "verified", "ok"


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
                "a13_rule_text_sha256": C.A13_HASH_EXPECTED, "plan_sha256": "d" * 64,
                "predicates_sha256": pred_sha, "hold_marker_sha256": "b" * 64,
                "hold_outcome": "default-B", "hold_response_sha256": None,
            }  # fmt: skip
            if u["model"] == "M_K" and u["control"] != "nuclear-off":
                rec["ion_candidate"] = {"name": "a12-k", "table_id": C.CANDIDATE_TABLE_ID}
            d = gen / rid_of(u["unit"], sh) / "v3009" / C.GENERATED_SUBDIR["rehearsal"]
            D.write_partial(rec, {"edep": [sh]}, True, d)
    sub = C.GENERATED_SUBDIR["rehearsal"]
    files = {f"validation/generated/v3009/{sub}/{f.name}": C.B.sha256_bytes(f.read_bytes())
             for f in gen.glob(f"RUN-1/v3009/{sub}/*")}  # fmt: skip
    hrec = host_record_of("RUN-1", files, D_ARGV, R_SHA)
    (hr / "RUN-1.json").write_text(json.dumps(hrec, indent=1))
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
        if not (h / f"{rid}.json").is_file():
            raise SystemExit(f"refused: no host-run record for {rid}")
        return files, C.B.sha256_bytes((h / f"{rid}.json").read_bytes())

    monkeypatch.setattr(D, "verify_host_run", verify)
    monkeypatch.setattr(C, "_verify_run_record", fake_verify)
    monkeypatch.setattr(D, "pinned_trust", lambda: {})
    monkeypatch.setattr(C, "c3_combine", stub_combine())
    out = root / C.C3_REL / C.REHEARSAL_NAME
    return {"root": root, "gen": gen, "hr": hr, "calls": calls, "out": out, "mp": monkeypatch}


D_ARGV = [C.D.HOST_PYTHON, C.SELF_REL, "rehearse"]


def head_of(bindw: Any) -> Any:
    """A HEAD-blob reader over the fixture's root (the files stand for the committed blobs)."""

    def blob(rel: str) -> bytes | None:
        f = bindw["root"] / rel
        return f.read_bytes() if f.is_file() else None

    return blob


def test_rehearse_bind_pass_writes_the_record_once(
    bindw: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    assert C.cmd_rehearse_bind(bindw["gen"], bindw["hr"]) == 0
    assert bindw["calls"] and all(c[1] == R_SHA and c[2] == D_ARGV for c in bindw["calls"])
    assert {c[0] for c in bindw["calls"]} == {"RUN-1"}
    rec = json.loads(bindw["out"].read_text())
    assert rec["verdict"] == "PASS" and rec["code_sha"] == R_SHA and rec["run_id"] == "RUN-1"
    hbytes = (bindw["hr"] / "RUN-1.json").read_bytes()
    assert rec["src_ionmc_tree"] == C.C3_SRC_TREE and rec["host_record_sha256"] == _sha(hbytes)
    assert (bindw["out"].parent / C.REHEARSAL_HOST_RECORD_NAME).read_bytes() == hbytes
    assert rec["duration_seconds"] == REH_DURATION and len(rec["published_manifest"]) == 112
    assert rec["output_manifest_sha256"] == C._manifest_digest(rec["published_manifest"])
    assert rec["hold_outcome"] == "default-B" and rec["hold_response_sha256"] is None
    assert (
        rec["units"]["c3-att-C"]["artifact_sha256"][1]["pkl"]
        == rec["published_manifest"][C._pkey("c3-att-C-s1.pkl")]
    )
    assert rec["ledger_sha256"] == C.C3_LEDGER_SHA256
    assert rec["a13_rule_text_sha256"] == C.A13_HASH_EXPECTED
    assert rec["hold_marker_line_sha256"] == "b" * 64 and rec["plan_sha256"] == "d" * 64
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
    # the host side accepts the written records (HEAD blobs: signed record, manifest, CONS-5, ...)
    ctx = {"src_ionmc_tree": C.C3_SRC_TREE}
    doc, _ = C.require_rehearsal_pass(ctx, head_of(bindw), bindw["gen"], bindw["hr"])
    assert doc["units"]["c3-case23-K"]["eff_digest"] == "e" * 64
    # W21 F2: a consistently fabricated PASS (validator satisfied) differs from the recomputation
    forged = json.loads(bindw["out"].read_text())
    forged["units"]["c3-case23-K"]["eff_digest"] = "f" * 64
    forged["projection"]["total_h"] = 0.5
    forged["output_manifest_sha256"] = "0" * 64
    real = head_of(bindw)
    fb = lambda rel: json.dumps(forged).encode() if rel.endswith(C.REHEARSAL_NAME) else real(rel)  # noqa: E731
    bindw["mp"].setattr(C, "rehearsal_validate_c3", lambda *a, **k: None)
    with pytest.raises(SystemExit) as exc:
        C.require_rehearsal_pass(ctx, fb, bindw["gen"], bindw["hr"])
    assert exc.value.code == 2
    assert C.REHEARSAL_POST_FIELDS == frozenset()
    assert "first differing key path: /output_manifest_sha256" in capsys.readouterr().err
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
        C.require_rehearsal_pass({"src_ionmc_tree": C.C3_SRC_TREE}, head_of(bindw))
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


# --- rehearsal_validate_c3: the self-authenticating record (tamper regressions) ---------------
def _valid_rehearsal(bindw: Any) -> tuple[dict[str, Any], bytes, dict[str, Any]]:
    assert C.cmd_rehearse_bind(bindw["gen"], bindw["hr"]) == 0
    rec = json.loads(bindw["out"].read_text())
    hbytes = (bindw["hr"] / "RUN-1.json").read_bytes()
    return rec, hbytes, json.loads(REAL_LEDGER.read_text())


def _problem(rec: Any, hbytes: bytes, ledger: Any) -> str | None:
    why: str | None = C.rehearsal_validate_c3(rec, hbytes, ledger, trust={})
    return why


def _retarget(rec: dict[str, Any], hrec: dict[str, Any]) -> bytes:
    """Re-seal a tampered host record consistently into the rehearsal record (sha / digest)."""
    hb = json.dumps(hrec, indent=1).encode()
    rec["host_record_sha256"] = _sha(hb)
    return hb


def test_rehearsal_validate_accepts_the_valid_record_and_each_tamper_refuses(bindw: Any) -> None:
    rec, hb, ledger = _valid_rehearsal(bindw)
    assert _problem(rec, hb, ledger) is None
    hrec = json.loads(hb)

    def tampered(edit: Any) -> dict[str, Any]:
        r = json.loads(json.dumps(rec))
        edit(r)
        return r  # type: ignore[no-any-return]

    units = list(rec["units"])
    swap = units[0], units[1]

    def seed_swap(r: dict[str, Any]) -> None:
        a, b = (r["units"][u]["seeds"] for u in swap)
        r["units"][swap[0]]["seeds"], r["units"][swap[1]]["seeds"] = b, a

    def violate(r: dict[str, Any]) -> None:
        u = r["units"]["c3-case22-B"]
        u["counters"]["queue_overflow"] = 3
        u["violations"], u["within_bounds"] = ["queue_overflow"], False

    def sha_change(r: dict[str, Any]) -> None:
        key = C._pkey("c3-att-C-s0.json")
        r["published_manifest"][key] = "0" * 64

    def sha_change_consistent(
        r: dict[str, Any],
    ) -> None:  # digest recomputed: the signature differs
        sha_change(r)
        r["output_manifest_sha256"] = C._manifest_digest(r["published_manifest"])

    def drop_file(r: dict[str, Any]) -> None:
        del r["published_manifest"][C._pkey("c3-att-C-s0.pkl")]

    def art_swap(r: dict[str, Any]) -> None:
        r["units"]["c3-att-C"]["artifact_sha256"][0]["json"] = "0" * 64

    edits = {
        "flipped within_bounds": lambda r: r["units"]["c3-case22-B"].update(within_bounds=False),
        "flipped violations": lambda r: r["units"]["c3-case22-B"].update(violations=["x"]),
        "PASS with a violation": violate,
        "extra unit": lambda r: r["units"].update(extra=dict(r["units"][units[0]])),
        "missing unit": lambda r: r["units"].pop(units[-1]),
        "seed swapped between units": seed_swap,
        "manifest sha changed": sha_change,
        "manifest sha changed, digest recomputed": sha_change_consistent,
        "manifest file dropped": drop_file,
        "artifact sha differs from manifest": art_swap,
        "verdict STOP": lambda r: r.update(verdict="STOP"),
        "stop units listed": lambda r: r.update(stop_units=["c3-case22-B"]),
        "projection tampered": lambda r: r["projection"].update(total_s=1.0),
        "rate tampered": lambda r: r["units"]["c3-case22-B"].update(hist_per_s=5.0),
        "wrong n": lambda r: r["units"]["c3-case22-B"].update(n=1),
        "wrong code sha": lambda r: r.update(code_sha="f" * 40),
        "wrong tree": lambda r: r.update(src_ionmc_tree="0" * 40),
        "wrong ledger sha": lambda r: r.update(ledger_sha256="0" * 64),
        "wrong a13": lambda r: r.update(a13_rule_text_sha256="0" * 64),
        "footer removed": lambda r: r.pop("footer"),
        "source key": lambda r: r.update(source="x"),
        "consumed seed swapped": lambda r: r["consumed_seeds"][0].update(
            seed=r["consumed_seeds"][1]["seed"]
        ),
        "consumed run id": lambda r: r["consumed_seeds"][5].update(run_id="RUN-2"),
        "nuclear_off flag": lambda r: r["units"]["c3-tdfulln-C"].update(nuclear_off=False),
        "hold outcome": lambda r: r.update(hold_outcome="maybe"),
        "hold sha for default-B": lambda r: r.update(hold_response_sha256="a" * 64),
        "duration differs": lambda r: r.update(duration_seconds=1.0),
        "host sha differs": lambda r: r.update(host_record_sha256="0" * 64),
    }
    for what, edit in edits.items():
        assert _problem(tampered(edit), hb, ledger) is not None, what
    # a host-record copy with a different output_manifest_sha256 (re-sealed into the record's sha)
    r = tampered(lambda x: None)
    hb2 = _retarget(r, {**hrec, "output_manifest_sha256": "0" * 64})
    assert "output_manifest_sha256" in str(_problem(r, hb2, ledger))
    # argv differs / failed run / dirty / wrong commit: each refuses, re-sealed consistently
    patches: dict[str, dict[str, Any]] = {
        "argv": {"argv": [*hrec["argv"], "--x"]},
        "failed": {"succeeded": False},
        "exit code": {"exit_code": 1},
        "timed out": {"timed_out": True},
        "dirty before": {"dirty_before": True},
        "dirty after": {"dirty_after": True},
        "state changed": {"committed_state_unchanged": False},
        "sha_after": {"sha_after": "f" * 40},
        "wrong task": {"task_id": "V3-010"},
        "wrong run id": {"run_id": "RUN-9"},
        "bad duration": {"duration_seconds": float("nan")},
    }
    for what, patch in patches.items():
        r = tampered(lambda x: None)
        hb3 = _retarget(r, {**hrec, **patch})
        assert _problem(r, hb3, ledger) is not None, what
    # the attestation itself: the verifier says "invalid"
    bindw["mp"].setattr(C, "_verify_run_record", lambda *a, **k: ("invalid", "bad signature"))
    assert "bad signature" in str(_problem(rec, hb, ledger))
    assert _problem(rec, b"not json", ledger) is not None  # total on garbage
    assert _problem({}, hb, ledger) is not None


def test_rehearsal_validate_passes_the_expected_identity_to_the_verifier(bindw: Any) -> None:
    rec, hb, ledger = _valid_rehearsal(bindw)
    seen: list[tuple[Any, ...]] = []

    def spy(record: Any, task: str, sha: str, rid: str, trust: Any, **kw: Any) -> tuple[str, str]:
        seen.append((task, sha, rid, kw["expected_output_manifest_sha256"]))
        return "verified", "ok"

    bindw["mp"].setattr(C, "_verify_run_record", spy)
    assert C.rehearsal_validate_c3(rec, hb, ledger, trust={"x": {}}) is None
    assert seen == [("V3-009", R_SHA, "RUN-1", C._manifest_digest(rec["published_manifest"]))]


def test_rehearse_bind_requires_the_host_record_file_and_writes_it_once(bindw: Any) -> None:
    (bindw["hr"] / "RUN-1.json").unlink()
    with pytest.raises(SystemExit) as exc:
        C.cmd_rehearse_bind(bindw["gen"], bindw["hr"])
    assert exc.value.code == 2 and not bindw["out"].exists()
    (bindw["hr"] / "RUN-1.json").write_text("{}")  # no finite duration / not the verified record
    with pytest.raises(SystemExit):
        C.cmd_rehearse_bind(bindw["gen"], bindw["hr"])
    assert (
        not bindw["out"].exists()
        and not (bindw["out"].parent / C.REHEARSAL_HOST_RECORD_NAME).exists()
    )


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
IR_ID = "IR-20261220-163255-DFBCA9"
IR_REQ = json.dumps({"request_id": IR_ID, "status": "resolved"}, indent=1) + "\n"
IR_RESP = json.dumps({"request_id": IR_ID, "resolved_at_utc": "2026-12-20T17:00:00+00:00",
                      "response": "go", "operator_note": "n"}, indent=1) + "\n"  # fmt: skip
IR_RESP_SHA = hashlib.sha256(IR_RESP.encode()).hexdigest()
AMEND_HEADING = "### Amendment A-14 (seal fixture): Option C, no model change"
AMEND_SECTION = AMEND_HEADING + "\nThe committed response provides data; no model change.\n"
DISP_BYTES = json.dumps({
    "schema": "ionmc-c3-hold-disposition-1", "request_id": IR_ID, "response_sha256": IR_RESP_SHA,
    "disposition": "no_model_change", "amendment_heading": AMEND_HEADING,
    "amendment_text_sha256": hashlib.sha256(AMEND_SECTION.encode()).hexdigest(),
    "review_id": "REVIEW-" + "cd" * 16, "recorded_at_utc": "2026-12-21T09:00:00Z"}, indent=1) + "\n"  # fmt: skip  # noqa: E501
DISP_SHA = hashlib.sha256(DISP_BYTES.encode()).hexdigest()
MARKER = (f"- 2026-12-24 A-13 item (13) hold cleared ({IR_ID}): answered by the operator; no model "
          f"change; response sha256 {IR_RESP_SHA}; disposition sha256 {DISP_SHA}.")  # fmt: skip
REH_RUN_DURATION = 3600.0
REH_HREC = json.dumps({"run_id": "RUN-reh", "duration_seconds": REH_RUN_DURATION})


def _sha_hex(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


REH_PUB = {
    C._pkey(n): _sha_hex(n.encode()) for n in C._rehearsal_names()
}  # the 112 published digests
REH_STAGE_MANIFEST = C._manifest_digest(REH_PUB)


def inputs_manifest(drop: str | None = None, wrong: str | None = None, extra: bool = True) -> bytes:
    """A synthetic ``materialize_host_input_manifest`` output: the staged rehearsal artifacts as the
    controlled host runner's ``capture_tree`` lists them (path, type, sha256, ...)."""
    ents: list[dict[str, Any]] = [{"path": ".ionmc-cache", "type": "directory"}]
    for k, v in sorted(REH_PUB.items()):
        path = f"{C.REH_STAGE_REL}/RUN-reh/{k.split('/', 2)[2]}"
        if path == drop:
            continue
        ents.append({"path": path, "type": "file", "sha256": "f" * 64 if path == wrong else v,
                     "size": 1, "mode": 292, "object": v})  # fmt: skip
    if extra:
        ents.append({"path": ".ionmc-cache/other", "type": "file", "sha256": "a" * 64,
                     "size": 1, "mode": 292, "object": "a" * 64})  # fmt: skip
    return json.dumps({"schema_version": 1, "sha": "0" * 40, "entries": ents}).encode()


def write_inputs(hr: Path, rid: str, raw: bytes | None = None, mismatch: bool = False) -> None:
    """The signed record of ``rid`` (with ``input_manifest_sha256``) and its materialized manifest;
    ``mismatch``: the signed digest is not the manifest's."""
    raw = raw if raw is not None else inputs_manifest()
    hp = hr / f"{rid}.json"
    rec = json.loads(hp.read_text()) if hp.is_file() else {"run_id": rid, "duration_seconds": 60.0}
    rec["input_manifest_sha256"] = _sha_hex(b"other" if mismatch else raw)
    hp.write_text(json.dumps(rec))
    (hr / f"{rid}.inputs.json").write_bytes(raw)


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


SELF_PLACEHOLDER = (  # real top-level definitions: the T -> P2 definition rule parses the script
    "# placeholder for validation/scripts/nuclear/v3009_c3.py\nimport os\n\nX = 1\n\n\n"
    "def seal_witness():\n    return 1\n\n\ndef rebuild_all():\n    return 1\n"
)
DRIVER_PLACEHOLDER = "# placeholder for the pinned validation/scripts/nuclear/v3009_driver.py\n"


@pytest.fixture(autouse=True)
def _enough_memory(monkeypatch: pytest.MonkeyPatch) -> Any:
    """The MemAvailable floor of clarification 9 (e) is about the host, not the synthetic tests.

    The pre-test heap (Warp, the loaded modules, the S-script snapshot) is frozen for the test:
    the per-unit ``gc.collect()`` of the bounded chains (about 130 per full seal chain) then
    walks only the objects the test itself creates. Without this, those collections cost about
    3.6 s of a 7 s test here and pushed the CI shard past its 30 min cap (run 51515588843).
    Production is unaffected; the objects a test creates are still collected normally."""
    monkeypatch.setattr(C.MEM, "mem_available", lambda text=None: 64 * C.MEM.GIB)
    gc.collect()
    gc.freeze()
    try:
        yield
    finally:
        gc.unfreeze()


def plan_without_hold(text: str) -> str:
    """The real plan minus its committed A-13 item (13) hold-marker lines (those ``C._hold_lines``
    matches); fixtures add their own synthetic marker."""
    return "".join(
        ln
        for ln in text.splitlines(keepends=True)
        if not (ln.startswith("- 2026-12-") and C.HOLD_LITERAL in ln and C.HOLD_IR in ln)
    )


@pytest.fixture
def repo(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, request: pytest.FixtureRequest) -> Any:
    """A real temporary git repository R -> S (records), the plan with a cleared hold marker, the
    real ledger, a PAR-HIST ledger, b1 attempt-2 stubs; ``C.ROOT`` and the src tree are patched.
    ``request.param`` (indirect, a dict): ``{"precommit": bytes}`` carries a configuration
    file at the base commit; ``{"void": [ids], "real": bool}`` lists the VOID rehearsal
    runs in the rehearsal record; ``evidence_tree`` then writes their records (synthetic and pinned,
    or the real signed bytes when ``real``)."""
    param = dict(getattr(request, "param", None) or {})
    root = tmp_path / "repo"
    root.mkdir()
    git(root, "init", "-q")
    plan = plan_without_hold(PLAN.read_text(encoding="utf-8"))
    assert C._hold_lines(plan) == []
    _put(root, C.PLAN_REL, plan.rstrip("\n") + "\n" + MARKER + "\n\n" + AMEND_SECTION)
    _put(root, C.HOLD_DISPOSITION_REL, DISP_BYTES)
    _put(root, "src/ionmc/x.py", "x = 1\n")
    _put(root, "validation/scripts/y.py", "y = 1\n")
    _put(
        root, C.SELF_REL, SELF_PLACEHOLDER
    )  # clarification 9: M SELF_REL is an allowed S -> P entry
    _put(root, C.DRIVER_REL, DRIVER_PLACEHOLDER)  # the driver pin of the S -> P rule
    _put(root, "tests/z.py", "z = 1\n")
    if "precommit" in param:  # clarification 11: the configuration at the base commit, before S
        _put(root, C.PRECOMMIT_REL, param["precommit"])
    _put(root, C.HOLD_REQUEST_REL, IR_REQ)
    _put(root, C.HOLD_RESPONSE_REL, IR_RESP)
    _put(root, f"{C.C3_REL}/{C.LEDGER_NAME}", REAL_LEDGER.read_bytes())
    _put(root, f"{C.C3_REL}/{C.PRED_NAME}", b"{}")
    for n in B1_FILES:
        _put(root, f"{C.B1_REL}/{n}", f'{{"n": "{n}"}}')
    monkeypatch.setattr(C, "ROOT", root)
    r_sha = commit(root, "R")
    tree = git(root, "rev-parse", f"{r_sha}:src/ionmc")
    monkeypatch.setattr(C, "C3_SRC_TREE", tree)
    monkeypatch.setattr(C, "C3_DRIVER_SHA256", _sha(DRIVER_PLACEHOLDER.encode()))
    plan_b = (root / C.PLAN_REL).read_bytes()
    ident = {"code_sha": r_sha, "src_ionmc_tree": tree}
    ph = C.parhist_doc({}, ident, root / C.PLAN_REL)
    _put(root, f"{C.C3_REL}/{C.PARHIST_LEDGER_NAME}", json.dumps(ph, indent=1) + "\n")
    hold_sha = _sha(C._hold_lines(plan_b.decode())[0].encode())
    units = {u["unit"]: {"eff_digest": "e" * 64} for u in C.c3_units()}
    reh = {"verdict": "PASS", "code_sha": r_sha, "src_ionmc_tree": tree, "units": units,
           "predicates_sha256": _sha(b"{}"), "plan_sha256": _sha(plan_b), "run_id": "RUN-reh",
           "host_record_sha256": _sha(REH_HREC.encode()),
           "hold_marker_line_sha256": hold_sha, "hold_outcome": "answered",
           "hold_response_sha256": IR_RESP_SHA, "hold_disposition_sha256": DISP_SHA,
           "hold_amendment_heading": AMEND_HEADING,
           "duration_seconds": REH_RUN_DURATION, "footer": C.FOOTER,
           "published_manifest": REH_PUB, "stage_manifest_sha256": REH_STAGE_MANIFEST,
           "void_rehearsal_runs": sorted(param.get("void", []))}  # fmt: skip
    _put(root, f"{C.C3_REL}/{C.REHEARSAL_NAME}", json.dumps(reh, indent=1) + "\n")
    _put(root, f"{C.C3_REL}/{C.REHEARSAL_HOST_RECORD_NAME}", REH_HREC)
    # the rehearsal validator / recomputation are tested apart (the rehearse --bind tests and
    # the rehearse --bind tests): here they stand for a valid committed record
    monkeypatch.setattr(C, "rehearsal_validate_c3", lambda *a, **k: None)
    monkeypatch.setattr(C, "compute_rehearsal_record", lambda *a, **k: json.loads(json.dumps(reh)))
    monkeypatch.setattr(D, "pinned_trust", lambda: {})
    s_sha = commit(root, "S")
    monkeypatch.setattr(C, "_collect_parhist_nodes", lambda: list(PH_NODES))
    rp = {"root": root, "tmp": tmp_path, "R": r_sha, "S": s_sha, "tree": tree, "hold": hold_sha,
          "plan_sha": _sha(plan_b), "mp": monkeypatch, "reh": reh, "param": param}  # fmt: skip
    rp["ci_json"] = make_ci(tmp_path, s_sha)
    rp["parhist_log"] = make_log(tmp_path, s_sha)
    rp["val_json"] = make_val(tmp_path, s_sha, rp["ci_json"], rp["parhist_log"])
    monkeypatch.setattr(D, "pinned_trust", lambda: VAL_TRUST)
    _STATE.clear()
    _STATE["S"] = s_sha
    monkeypatch.setattr(C, "_verify_run_record", lambda *a, **k: ("verified", ""))
    monkeypatch.setattr(C, "_witness_inventory", stub_witness_inventory)
    real_anc = C._is_ancestor  # only the V3-INFRA-010 ancestry is synthetic
    monkeypatch.setattr(
        C,
        "_is_ancestor",
        lambda a, b: (b == RUNNER_SHA) if a == C.INFRA010_MERGE_SHA else real_anc(a, b),
    )
    monkeypatch.setattr(
        C, "lv_inventory", stub_inventory
    )  # the real window is tested apart (F4 tests)
    _STATE.pop("pre_reh", None)  # the rehearsal's pre-launch inventory membership (synthetic ids)
    monkeypatch.setattr(C, "_rehearsal_prelaunch_ids", lambda rec: set(_STATE.get("pre_reh", ())))
    return rp


REAL_PRELAUNCH_IDS = C._rehearsal_prelaunch_ids  # before the repo fixture swaps in the stub
WIT_ID = "RUN-zzz-witness"
WIT_DURATION = 3.0
_STATE: dict[str, Any] = {}


WIT_T_ID = "RUN-20261221T230000Z-aaaaaaa1"  # the seal witness (W_T): at T (a host-runner run id)
WIT_P_ID = "RUN-20261221T230001Z-bbbbbbb1"  # the closure probe (W_P): refused at T
WIT_T_DURATION = 5.0
RUNNER_SHA = "c" * 40  # a runner at or after the V3-INFRA-010 merge (ancestry patched)
ENTRY_SHA = "e" * 64  # the registry entry's sha256 (W_T's closure_registry_entry, W_P's refusal)
FILE_SHA = "f" * 64  # the sha256 of the declared host-closure.json
PREFIX = [C.D.HOST_PYTHON, C.SELF_REL]


def wt_record(t_sha: str, tid: str | None = None) -> dict[str, Any]:
    """The signed seal witness W_T: launched, with the closure it declared (V3-INFRA-010 fields)."""
    tid = tid or WIT_T_ID
    return {"argv": C.expected_argv_c3({"cmd": "witness"}), "succeeded": True, "exit_code": 0,
            "timed_out": False, "sha": t_sha, "duration_seconds": WIT_T_DURATION, "run_id": tid,
            "task_id": "V3-009", "launched": True,
            "closure": {"schema": "ionmc-host-closure-1", "task_id": "V3-009", "shas": [],
                        "argv_prefixes": [list(PREFIX)], "reason": "r", "declared_by": tid,
                        "file_sha256": FILE_SHA},
            "closure_registry_entry": {"path": "x", "sha256": ENTRY_SHA, "status": "published"},
            "closure_registry_warning": None, "runner_checkout_sha": RUNNER_SHA,
            "runner_checkout_dirty": False}  # fmt: skip


def wp_record(t_sha: str, tid: str | None = None, pid: str | None = None) -> dict[str, Any]:
    """The closure probe W_P: the witness argv at T, refused by W_T's closure (nothing executed)."""
    return {"argv": C.expected_argv_c3({"cmd": "witness"}), "succeeded": False, "exit_code": None,
            "timed_out": False, "sha": t_sha, "run_id": pid or WIT_P_ID, "task_id": "V3-009",
            "launched": False,
            "refused_by_closure": {"declared_by": tid or WIT_T_ID, "closure_file_sha256": FILE_SHA,
                                   "matched_prefix": list(PREFIX), "reason": "r",
                                   "registry_entry_sha256": ENTRY_SHA},
            "runner_checkout_sha": RUNNER_SHA, "runner_checkout_dirty": False}  # fmt: skip


def stub_witness_inventory(rec: dict[str, Any]) -> dict[str, str | None]:
    """Stand-in for ``C._witness_inventory``: W_T lists every materialized run except itself and
    W_P; W_P (a refusal record) lists every materialized run except itself."""
    probe = rec.get("launched") is False
    inv: dict[str, str | None] = dict(_STATE["wp_inv" if probe else "wt_inv"])
    mut = _STATE.get("wp_mut" if probe else "wt_mut")
    if mut:
        mut(inv)
    return inv


def stub_inventory(
    host_records: Path, reh_run_id: str, t_sha: str | None = None, s_sha: str | None = None
) -> dict[str, Any]:
    """Stand-in for ``C.lv_inventory`` on the synthetic (non-RUN-pattern) host records:
    the window is every materialized record file; no signed archive inventory."""
    recs: dict[str, Any] = {}
    wfile = host_records / f"{WIT_ID}.json"
    if not wfile.is_file():  # the terminal witness (at S), as in the archive
        wfile.write_text(
            json.dumps(
                {
                    "argv": C.expected_argv_c3({"cmd": "witness"}),
                    "succeeded": True,
                    "exit_code": 0,
                    "timed_out": False,
                    "sha": _STATE.get("S"),
                    "duration_seconds": DURATION_OF.get(WIT_ID, WIT_DURATION),
                }
            )
        )
    tfile = host_records / f"{WIT_T_ID}.json"
    if t_sha is not None and not tfile.is_file() and not _STATE.get("no_wt"):
        tfile.write_text(  # the seal witness: ``witness`` at HEAD == T, after every other C3 run
            json.dumps(wt_record(t_sha))
        )
    pfile = host_records / f"{WIT_P_ID}.json"
    if t_sha is not None and not pfile.is_file() and not _STATE.get("no_wp"):
        pfile.write_text(json.dumps(wp_record(t_sha)))  # the closure probe, launched after W_T
    for f in sorted(host_records.glob("*.json")):
        if f.name.endswith(".inputs.json"):
            continue  # the materialized input manifests are not run records
        rec = json.loads(f.read_text())
        if f.stem == WIT_P_ID:
            continue  # a refusal record: not a campaign run, belongs to ``seal_witness``
        if t_sha is None and f.stem == WIT_T_ID:
            continue  # the campaign window ends at W_S: W_T belongs to ``seal_witness``
        if "argv" not in rec:  # minimal fixture record: infer the planned argv from the run id
            st = f.stem
            if st == reh_run_id:
                ent = {"cmd": "rehearse"}
            elif st.startswith("RUN-ph-"):
                case, arm = st[len("RUN-ph-") :].rsplit("-", 1)
                ent = {"cmd": "run", "par_hist": True, "case": case, "arm": arm}
            else:
                ent = {"cmd": "run", "unit": st[len("RUN-") :]}
            rec = {**rec, "argv": C.expected_argv_c3(ent), "succeeded": True, "exit_code": 0,
                   "timed_out": False}  # fmt: skip
        recs[f.stem] = (rec, f.read_bytes())
    if reh_run_id not in recs:  # the rehearsal record sits in the archive, not in the fixture tree
        rec = {"argv": C.expected_argv_c3({"cmd": "rehearse"}), "succeeded": True, "exit_code": 0,
               "timed_out": False, "duration_seconds": REH_RUN_DURATION}  # fmt: skip
        recs[reh_run_id] = (rec, json.dumps(rec).encode())
    inv = {
        r: _sha(raw) for r, (_, raw) in recs.items() if r != WIT_ID and r != WIT_T_ID
    }  # the witness lists only earlier runs
    _STATE["wt_inv"] = {r: _sha(raw) for r, (_, raw) in recs.items() if r != WIT_T_ID}
    _STATE["wp_inv"] = dict(_STATE["wt_inv"])
    if WIT_T_ID in recs:
        _STATE["wp_inv"][WIT_T_ID] = _sha(recs[WIT_T_ID][1])
    return {"source": WIT_ID, "window": dict.fromkeys(recs), "inventory": inv, "records": recs}


PH_NODES = [f"tests/ionmc/test_v3_009_b1_par_hist.py::test_par_hist[{n}]"
            for n in ("he150-B", "he150-K", "c250-B", "c250-K", "o300-B", "o300-K")]  # fmt: skip


def make_ci(
    tmp: Path,
    s_sha: str,
    *,
    head: str | None = None,
    job: str = "success",
    name: str = "ci.json",
    run_head: str | None = None,
) -> Path:
    """A machine-shaped ``inspect_task_ci`` output (the tool's own key set)."""
    run = {"id": 5001, "name": "CI", "status": "completed", "conclusion": "success",
           "head_sha": run_head or s_sha, "html_url": "https://example.invalid/runs/5001",
           "jobs": [{"id": i, "name": n, "conclusion": job if n == "tests" else "success"}
                    for i, n in enumerate(sorted(C.CI_REQUIRED_JOBS))]}  # fmt: skip
    doc = {"status": "observed", "task_id": "v3-009", "head_sha": head or s_sha, "pr_number": 97,
           "workflow_runs": [run]}  # fmt: skip
    p = tmp / name
    p.write_text(json.dumps(doc, indent=2))
    return p


def make_log(
    tmp: Path,
    s_sha: str,
    *,
    skip: str | None = None,
    drop: str | None = None,
    commit_sha: str | None = None,
    git_status: str = "",
    exit_code: int = 0,
    name: str = "20261221T000000Z-parhist",
) -> Path:
    d = tmp / "logs" / name
    shutil.rmtree(d, ignore_errors=True)
    d.mkdir(parents=True)
    lines = ["collected 6 items", "", "=== short test summary info ==="]
    for n in PH_NODES:
        if n == drop:
            continue
        lines.append(f"SKIPPED {n} - reason" if n == skip else f"PASSED {n}")
    lines.append("6 passed in 10s")
    (d / "log.txt").write_text("\n".join(lines) + "\n")
    (d / "command.txt").write_text("pytest -rA tests/ionmc/test_v3_009_b1_par_hist.py\n")
    (d / "meta.json").write_text(
        json.dumps(
            {
                "label": "parhist",
                "commit": commit_sha or s_sha,
                "git_status": git_status,
                "exit_code": exit_code,
            }
        )
    )
    return d


VAL_KEY = C.D._host_modules()[0].keypair_from_seed(b"\x07" * 32)
VAL_TRUST = {"validation-manager": {VAL_KEY.key_id: VAL_KEY.public_key.hex()}}


def make_val(
    tmp: Path,
    s_sha: str,
    ci: Path,
    log: Path,
    *,
    shape: str = "record",
    name: str = "val.json",
    sign: bool = True,
    signer: str = "validation-manager",
    **over: Any,
) -> Path:
    """A ``record_local_validation``-shaped record signed with the test key (the pinned trust map
    of the fixture holds its public key); ``over`` overrides top-level fields, ``det_*`` details."""
    att = C.D._host_modules()[0]
    ci_raw = ci.read_bytes()
    ids = [r["id"] for r in json.loads(ci_raw)["workflow_runs"]]
    det = {"ci_json_sha256": _sha(ci_raw), "ci_head_sha": s_sha, "ci_run_ids": ids,
           "parhist_logdir": log.name, "parhist_log_sha256": _sha((log / "log.txt").read_bytes()),
           "parhist_meta_sha256": _sha((log / "meta.json").read_bytes()),
           "parhist_command_sha256": _sha((log / "command.txt").read_bytes()),
           "parhist_nodes": sorted(PH_NODES)}  # fmt: skip
    det.update({k[4:]: v for k, v in over.items() if k.startswith("det_")})
    rec = {"schema_version": 1, "validation_id": "VAL-20261221-000000-ABCDEF", "task_id": "V3-009",
           "recorded_at_utc": "2026-12-21T00:00:00+00:00", "suite": C.C3_FORCED_PATH_SUITE,
           "status": "passed", "summary": "forced path", "details": det, "git_sha": s_sha}  # fmt: skip  # noqa: E501
    rec.update({k: v for k, v in over.items() if not k.startswith("det_")})
    if sign:
        rec = att.sign_record(rec, VAL_KEY, signer)
    doc = {"record": rec, "validation": {"validation": rec}, "records": {"records": [rec]}}[
        {"record": "record", "validation": "validation", "records": "records"}[shape]
    ]
    p = tmp / name
    p.write_text(json.dumps(doc))
    return p


def seal_cmd(rp: Any, gen: Path, hr: Path) -> int:
    return int(C.cmd_seal(gen, hr, rp["ci_json"], rp["parhist_log"], rp["val_json"]))


def clean_forced(rp: Any) -> None:
    c3 = rp["root"] / C.C3_REL
    for rel in C._forced_names():
        (c3 / rel).unlink(missing_ok=True)


def evidence_tree(
    rp: Any, sha_of: Any = None, eff_of: Any = None
) -> tuple[Path, Path, dict[str, Any]]:
    """Published evidence directories (28 x 4 artifacts, six PAR-HIST records), one run per job."""
    tmp, s_sha = rp["tmp"], rp["S"]
    gen, hr = tmp / "generated", tmp / "host-records"
    for d in (gen, hr):
        shutil.rmtree(d, ignore_errors=True)
    hr.mkdir()
    for vid in rp["param"].get(
        "void", []
    ):  # the VOID rehearsal runs listed by the rehearsal record
        if rp["param"].get("real"):
            real = ROOT / ".ionmc-cache" / "host-run-records" / f"{vid}.json"
            if not real.is_file():
                pytest.skip("void host record not materialized")
            (hr / f"{vid}.json").write_bytes(real.read_bytes())
        else:
            (hr / f"{vid}.json").write_bytes(_pin(rp["mp"], _void_rec(vid), vid))
    sub = C.GENERATED_SUBDIR["evidence"]
    argv_of: dict[str, tuple[list[str], str]] = {
        "RUN-reh": (C.expected_argv_c3({"cmd": "rehearse"}), rp["R"])}  # fmt: skip
    common = {"src_ionmc_tree": rp["tree"], "ledger_sha256": C.C3_LEDGER_SHA256,
              "a13_rule_text_sha256": C.A13_HASH_EXPECTED, "plan_sha256": rp["plan_sha"],
              "predicates_sha256": _sha(b"{}"), "hold_marker_sha256": rp["hold"],
              "hold_outcome": "answered", "hold_response_sha256": IR_RESP_SHA,
              "hold_disposition_sha256": DISP_SHA, "hold_amendment_heading": AMEND_HEADING}  # fmt: skip  # noqa: E501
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
          "r80_mm": 1.5,
          "super_batches": {"B": b, "estimators": [{"name": "r80_mm", "combined": 1.5}]},
          "footer": C.FOOTER, "not_a_clinical_claim": True}  # fmt: skip
    if u["model"] == "M_K" and not off:
        sm["ion_candidate"] = {"name": "a12-k", "table_id": C.CANDIDATE_TABLE_ID}
    return sm


DURATION_OF: dict[str, float] = {"RUN-reh": REH_RUN_DURATION}


def install_stubs(rp: Any, argv_of: Any, bad_unit: str | None = None) -> None:
    mp = rp["mp"]

    def verify(rid: str, g: Path, h: Path, sha: str, argv: list[str]) -> tuple[dict[str, str], str]:
        want = argv_of.get(rid)
        if want is None or argv != want[0] or sha != want[1]:
            raise SystemExit("refused: host run did not execute the planned command")
        files = {f"validation/generated/v3009/{f.parent.name}/{f.name}": _sha(f.read_bytes())
                 for f in g.glob(f"{rid}/v3009/*/*")}  # fmt: skip
        hp = h / f"{rid}.json"
        if not hp.is_file():
            hp.write_text(
                json.dumps({"run_id": rid, "duration_seconds": DURATION_OF.get(rid, 60.0)})
            )
            if rid != "RUN-reh":  # the rehearsal record is the committed copy, byte for byte
                write_inputs(h, rid)
        return files, _sha(hp.read_bytes())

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
                       "record_sha256", "duration_seconds"}  # fmt: skip
    assert e0["duration_seconds"] == 60.0 and binding["hold_outcome"] == "answered"
    assert binding["hold_response_sha256"] == IR_RESP_SHA
    assert e0["seed"] == 20903500 and e0["record_sha256"] == _sha(
        next(gen.glob(f"RUN-{e0['unit']}/v3009/*/{e0['unit']}-s0.json")).read_bytes()
    )
    p0 = binding["parhist_entries"][0]
    assert set(p0) == {"seed", "case", "arm", "run_id", "host_record_sha256", "code_sha",
                       "record_sha256", "duration_seconds"}  # fmt: skip
    pcs = c3files(repo, "par-hist-*.json")
    assert len(pcs) == 6 and len(c3files(repo, "summary-*.json")) == 28
    cp = json.loads((c3 / "par-hist-he150-B.json").read_text())
    assert cp["verdict"] == "PASS" and cp["bound_run_id"] == "RUN-ph-he150-B"
    assert (
        cp["host_record_sha256"] == _sha((hr / "RUN-ph-he150-B.json").read_bytes())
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


def _plan_insert_top(root: Path, new: str) -> None:
    """An insertion-only plan change before the A-13 text and the amendment section."""
    plan = root / C.PLAN_REL
    lines = plan.read_text().splitlines(keepends=True)
    plan.write_text("".join([lines[0], new, *lines[1:]]))


def _p_allowed(root: Path) -> None:
    """An allowed S -> P diff: M SELF_REL, a plan insertion, A tests/ionmc/test_v3_009_c3_*.py."""
    (root / C.SELF_REL).write_text(SELF_PLACEHOLDER + "# postprocessing edit\n")
    _plan_insert_top(root, "- 2026-12-23 (clarification 9 test insertion; no marker literals)\n")
    _put(root, "tests/ionmc/test_v3_009_c3_dummy.py", "# dummy\n")


def _plan_insert_after(root: Path, needle: str, new: str) -> None:
    plan = root / C.PLAN_REL
    lines = plan.read_text().splitlines(keepends=True)
    i = next(k for k, ln in enumerate(lines) if ln.startswith(needle))
    plan.write_text("".join([*lines[: i + 1], new, *lines[i + 1 :]]))


def _plan_delete_first_line(root: Path) -> None:
    plan = root / C.PLAN_REL
    plan.write_text("".join(plan.read_text().splitlines(keepends=True)[1:]))


P_ACCEPTED: dict[str, Any] = {
    "empty-commit": lambda root: None,
    "self-modified": lambda root: (root / C.SELF_REL).write_text(SELF_PLACEHOLDER + "# edit\n"),
    "c3-test-added": lambda root: _put(root, "tests/ionmc/test_v3_009_c3_dummy.py", "# d\n"),
    "plan-insert": lambda root: _plan_insert_top(root, "- 2026-12-23 (an insertion)\n"),
    "all-allowed": _p_allowed,
}  # fmt: skip
P_REFUSED: dict[str, Any] = {
    "src": lambda root: _put(root, "src/ionmc/x.py", "x = 2\n"),
    "infrastructure": lambda root: _put(root, "infrastructure/a.txt", "i\n"),
    "driver-edit": lambda root: (root / C.DRIVER_REL).write_text(DRIVER_PLACEHOLDER + "# edit\n"),
    "other-script": lambda root: _put(root, "validation/scripts/y.py", "y = 2\n"),
    "other-test": lambda root: _put(root, "tests/z.py", "z = 2\n"),
    "decision": lambda root: _put(root, "decisions/0047-x.md", "edit\n"),
    "c3-record": lambda root: _put(root, f"{C.C3_REL}/notes.json", "{}"),
    "plan-line-deleted": _plan_delete_first_line,
    "self-deleted": lambda root: (root / C.SELF_REL).unlink(),
    "second-hold-line": lambda root: (root / C.PLAN_REL).write_text(
        (root / C.PLAN_REL).read_text() + MARKER.replace("2026-12-24", "2026-12-25") + "\n"),
    "a13-region-insert": lambda root: _plan_insert_after(root, C.RULE_HEADER, "an inserted line\n"),
    "non-c3-test-added": lambda root: _put(root, "tests/ionmc/test_other.py", "# d\n"),
}  # fmt: skip


def make_p(rp: Any, edit: Any) -> str:
    """The postprocessing commit P after S (clarification 9): ``edit(root)`` then commit."""
    edit(rp["root"])
    rp["P"] = commit(rp["root"], "P")
    return str(rp["P"])


@pytest.mark.parametrize("what", sorted(P_ACCEPTED))
def test_seal_bind_s_to_p_rule_accepts(repo: Any, what: str) -> None:
    gen, hr = bound(repo)
    p_sha = make_p(repo, P_ACCEPTED[what])
    assert (p_sha == repo["S"]) is False
    assert run_bind(repo, gen, hr) == 0
    c3 = repo["root"] / C.C3_REL
    binding = json.loads((c3 / C.BINDING_NAME).read_text())
    assert binding["code_sha"] == repo["S"] and binding["plan_sha256"] == repo["plan_sha"]
    assert all(e["code_sha"] == repo["S"] for e in binding["entries"])
    for f in c3files(repo, "summary-*.json"):
        assert json.loads(f.read_text())["code_sha"] == repo["S"]


@pytest.mark.parametrize("what", sorted(P_REFUSED))
def test_seal_bind_s_to_p_rule_refuses(repo: Any, what: str) -> None:
    gen, hr = bound(repo)
    make_p(repo, P_REFUSED[what])
    refused(repo, gen, hr)


def test_seal_bind_head_is_not_a_descendant_of_s_refuses(repo: Any) -> None:
    gen, hr = bound(repo)
    git(repo["root"], "checkout", "-q", repo["R"])  # a sibling of S: S is not an ancestor of HEAD
    commit(repo["root"], "a commit on R, not on S")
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
    # the rehearsal record is read as a HEAD blob and fully validated: an invalid one refuses
    repo["mp"].setattr(C, "rehearsal_validate_c3", lambda *a, **k: "a flipped within_bounds")
    refused(repo, gen, hr)


# --- seal --------------------------------------------------------------------------------------
def sealed_repo(rp: Any, extra: Any = None, post: Any = None) -> tuple[Path, Path]:
    """Optionally commit P (``post(root)``, clarification 9), run ``seal --bind`` at P (or S),
    optionally edit the tree (``extra``), commit T."""
    gen, hr = bound(rp)
    if post is not None:
        make_p(rp, post)
    assert run_bind(rp, gen, hr) == 0
    if extra is not None:
        extra(rp["root"])
    rp["T"] = commit(rp["root"], "T")
    _STATE["T"] = rp["T"]
    return gen, hr


def test_seal_writes_the_manifest_once_and_seal_problem_accepts_it(
    repo: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    gen, hr = sealed_repo(repo)
    root = repo["root"]
    assert seal_cmd(repo, gen, hr) == 0
    mp = root / C.C3_REL / C.SEAL_MANIFEST_NAME
    m = json.loads(mp.read_text())
    assert m["evidence_sha"] == repo["S"] and m["bind_sha"] == repo["T"]
    assert m["rehearsal_sha"] == repo["R"] and m["src_ionmc_tree"] == repo["tree"]
    assert m["plan_sha256_at_S"] == repo["plan_sha"]
    assert m["plan_sha256_at_P"] == m["plan_sha256_at_T"] == repo["plan_sha"]  # P = S here
    assert m["postprocessing_sha"] == repo["S"] and m["postprocessing_rule"] == C.POSTPROC_RULE
    assert m["postprocessing_script_sha256"] == _sha(SELF_PLACEHOLDER.encode())
    assert m["allowed_diff_rule"] == C.ALLOWED_DIFF_RULE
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
    assert "ci_forced_path_run_id" not in m and m["summaries_rebuilt"] is True
    ci, ph = m["ci_forced_path"], m["parhist_forced_path"]
    assert ci["head_sha"] == repo["S"] and ci["run_id"] == 5001 and ci["html_url"].endswith("5001")
    assert (
        set(ci["jobs"].values()) == {"success"} and len(ci["jobs"]) == len(C.CI_REQUIRED_JOBS) == 6
    )
    assert ci["file_sha256"] == _sha((root / C.C3_REL / C.CI_NAME).read_bytes())
    assert ph["commit"] == repo["S"] and ph["nodes"] == PH_NODES and ph["n_nodes"] == 6
    assert ph["logdir_name"] == repo["parhist_log"].name
    pdir = root / C.C3_REL / C.PARHIST_CI_DIR
    assert ph["log_sha256"] == _sha((pdir / "log.txt").read_bytes())
    assert ph["meta_sha256"] == _sha((pdir / "meta.json").read_bytes())
    assert (pdir / "command.txt").is_file()
    assert u["summary_rebuilt_sha256"] == _sha(
        (root / C.C3_REL / "summary-c3-case23-K.json").read_bytes()
    )
    assert all(len(e["copy_rebuilt_sha256"]) == 64 for e in m["par_hist"])
    assert sorted(m["b1r_attempt2_records"]) == sorted(B1_FILES)
    assert m["topas"]["no_topas_bundles"] is True and m["topas"]["no_topas_records"] is True
    assert m["topas"]["entries"] == json.loads(REAL_LEDGER.read_text())["topas"]["entries"]
    assert m["labels"] == ["single-node", "same-technique"] and m["k1_status"] == "UNVALIDATED"
    assert m["item10_reading"] == "TOPAS agreement is not data validation"
    assert "source" not in C._walk_keys(m) and m["footer"] == C.FOOTER
    assert capsys.readouterr().out.strip().endswith("commit it as U")
    # seal_problem at T (before the manifest commit) and at U
    pend = {rel: (root / C.C3_REL / rel).read_bytes() for rel in C._forced_names()}
    assert C.seal_problem(m, repo["T"], generated=gen, host_records=hr, pending=pend) is None
    u_sha = commit(root, "U")
    assert C.seal_problem(m, u_sha, generated=gen, host_records=hr) is None
    capsys.readouterr()
    assert C.cmd_seal_verify(gen, hr) == 0 and capsys.readouterr().out.splitlines() == [
        "OK",
        f"h1_caveat: {C.H1_CAVEAT}",
        f'refused_after_closure: ["{WIT_P_ID}"]',
    ]
    assert C.seal_verdict(m, u_sha, generated=gen, host_records=hr) == {
        "problem": None,
        "rebuilt": True,
    }
    assert C.seal_verdict(m, u_sha, generated=gen, host_records=hr, verify_runs=False) == {
        "problem": None,
        "rebuilt": False,
    }
    with pytest.raises(SystemExit) as exc:  # re-sealing is refused
        seal_cmd(repo, gen, hr)
    assert exc.value.code == 2


@pytest.mark.parametrize("post", [None, "p"])
@pytest.mark.parametrize("what", ["extra-file", "plan-edit", "script-edit", "src-edit", "decision",
                                  "c3-script-edit"])  # fmt: skip
def test_seal_refuses_a_forbidden_s_to_t_diff(repo: Any, what: str, post: str | None) -> None:
    """Every case is a forbidden P -> T diff, with P = S and with a P that edits SELF_REL."""

    def edit(root: Path) -> None:
        if what == "c3-script-edit":
            (root / C.SELF_REL).write_text(SELF_PLACEHOLDER + "# edited between P and T\n")
        elif what == "extra-file":
            _put(root, f"{C.C3_REL}/notes.json", "{}")
        elif what == "plan-edit":
            (root / C.PLAN_REL).write_text((root / C.PLAN_REL).read_text() + "an edit\n")
        elif what == "script-edit":
            (root / "validation/scripts/y.py").write_text("y = 2\n")
        elif what == "src-edit":
            (root / "src/ionmc/x.py").write_text("x = 2\n")
        else:
            _put(root, "decisions/0047-x.md", "edit\n")

    gen, hr = sealed_repo(repo, edit, post=_p_allowed if post else None)
    with pytest.raises(SystemExit) as exc:
        seal_cmd(repo, gen, hr)
    assert exc.value.code == 2 and not (repo["root"] / C.C3_REL / C.SEAL_MANIFEST_NAME).exists()


def test_seal_refuses_a_missing_summary_and_a_topas_record(repo: Any) -> None:
    gen, hr = sealed_repo(repo, lambda root: (root / C.C3_REL / "summary-c3-att-C.json").unlink())
    with pytest.raises(SystemExit) as exc:
        seal_cmd(repo, gen, hr)
    assert exc.value.code == 2
    # a TOPAS bundle / record in the c3 directory refuses
    for name in ("topas-frozen-bundles-c3.json", "topas-record-c3-22.json"):
        git(repo["root"], "reset", "-q", "--hard", repo["S"])
        gen, hr = sealed_repo(repo, lambda root, n=name: _put(root, f"{C.C3_REL}/{n}", "{}"))
        with pytest.raises(SystemExit) as exc:
            seal_cmd(repo, gen, hr)
        assert exc.value.code == 2, name


def _seal_setup(repo: Any) -> tuple[Path, Path, dict[str, Any], str]:
    gen, hr = sealed_repo(repo)
    assert seal_cmd(repo, gen, hr) == 0
    m = json.loads((repo["root"] / C.C3_REL / C.SEAL_MANIFEST_NAME).read_text())
    c3 = repo["root"] / C.C3_REL
    repo["pending"] = {rel: (c3 / rel).read_bytes() for rel in C._forced_names()}
    return gen, hr, m, commit(repo["root"], "U")  # U: manifest + forced-path evidence files


def test_seal_t_to_u_allows_only_the_manifest(repo: Any) -> None:
    gen, hr, m, _u = _seal_setup(repo)
    t_sha = repo["T"]
    root = repo["root"]
    _put(root, "stray.txt", "x")
    u_sha = commit(root, "U with a stray file")
    why = C.seal_problem(m, u_sha, generated=gen, host_records=hr)
    assert why is not None and ("P2 -> U" in why or "sole parent" in why)
    git(root, "reset", "-q", "--hard", t_sha)
    (root / C.C3_REL / C.SEAL_MANIFEST_NAME).write_text(json.dumps(m))
    for rel, data in repo["pending"].items():  # the reset removed the tracked evidence files
        (root / C.C3_REL / rel).parent.mkdir(exist_ok=True)
        (root / C.C3_REL / rel).write_bytes(data)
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


def _flip_post_sha(m: dict[str, Any]) -> None:
    m["postprocessing_sha"] = "0" * 40


def _flip_post_script(m: dict[str, Any]) -> None:
    m["postprocessing_script_sha256"] = "0" * 64


def _flip_plan_p(m: dict[str, Any]) -> None:
    m["plan_sha256_at_P"] = "0" * 64


def _flip_plan_s(m: dict[str, Any]) -> None:
    m["plan_sha256_at_S"] = "0" * 64


def _flip_post_rule(m: dict[str, Any]) -> None:
    m["postprocessing_rule"] = m["postprocessing_rule"] + " "


def _flip_diff_rule(m: dict[str, Any]) -> None:
    m["allowed_diff_rule"] = m["allowed_diff_rule"] + " "


def _flip_seal_sha(m: dict[str, Any]) -> None:
    m["seal_sha"] = "0" * 40


def _flip_seal_rule(m: dict[str, Any]) -> None:
    m["seal_rule"] = m["seal_rule"] + " "


@pytest.mark.parametrize("flip", [_flip_summary, _flip_binding, _flip_b1, _flip_published,
                                  _flip_host, _flip_a13, _flip_post_sha, _flip_post_script,
                                  _flip_plan_p, _flip_plan_s, _flip_post_rule,
                                  _flip_diff_rule, _flip_seal_sha,
                                  _flip_seal_rule])  # fmt: skip
def test_seal_problem_detects_a_flipped_digest(repo: Any, flip: Any) -> None:
    gen, hr, m, _u = _seal_setup(repo)
    t_sha, pend = repo["T"], repo["pending"]
    assert C.seal_problem(m, t_sha, generated=gen, host_records=hr, pending=pend) is None
    bad = json.loads(json.dumps(m))
    flip(bad)
    why = C.seal_problem(bad, t_sha, generated=gen, host_records=hr, pending=pend)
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
                 ["predicates", "--bind"], ["seal", "--par-hist"],
                 ["seal", "--probe-unit", "c3-case24-B"],
                 ["seal", "--verify", "--probe-unit", "c3-case24-B"],
                 ["seal", "--bind", "--probe-unit", "no-such-unit"]):  # fmt: skip
        with pytest.raises(SystemExit) as exc:
            C.main(argv)
        assert exc.value.code == 2, argv
    gen, hr = bound(repo)
    assert C.main(["seal", "--bind", "--generated", str(gen), "--host-records", str(hr)]) == 0


def test_seal_bind_refuses_a_rehearsal_recomputation_mismatch(
    repo: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    gen, hr = bound(repo)

    def differing() -> dict[str, Any]:
        d = json.loads(json.dumps(repo["reh"]))
        d["units"]["c3-att-C"]["eff_digest"] = "f" * 64
        return d  # type: ignore[no-any-return]

    repo["mp"].setattr(C, "compute_rehearsal_record", lambda *a, **k: differing())
    refused(repo, gen, hr)
    assert "first differing key path: /units" in capsys.readouterr().err


def test_actual_lv_duration_against_the_cap(repo: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    runs = [f"RUN-{u['unit']}" for u in C.c3_units()]
    runs += [f"RUN-ph-{c}-{a}" for c in C.PARHIST_CASES for a in C.PARHIST_ARMS]

    def set_durations(last: float) -> None:
        for r in runs:
            monkeypatch.setitem(DURATION_OF, r, 1000.0)
        monkeypatch.setitem(DURATION_OF, runs[-1], last)

    cap = 16 * 3600
    set_durations(
        cap - 33 * 1000.0 - REH_RUN_DURATION - WIT_DURATION
    )  # total == cap exactly: allowed
    gen, hr = sealed_repo(repo)
    assert seal_cmd(repo, gen, hr) == 0
    pend = {r: (repo["root"] / C.C3_REL / r).read_bytes() for r in C._forced_names()}
    m = json.loads((repo["root"] / C.C3_REL / C.SEAL_MANIFEST_NAME).read_text())
    lv = m["lv_accounting"]
    assert lv["total_seconds"] == cap == lv["cap_seconds"] and lv["within_cap"] is True
    assert len(lv["runs"]) == 35 and {r["kind"] for r in lv["runs"]} == {
        "evidence",
        "par-hist",
        "rehearsal",
    }
    assert C.seal_problem(m, repo["T"], generated=gen, host_records=hr, pending=pend) is None
    # a tampered total / run duration / cap flag
    for edit in (
        lambda d: d.update(total_seconds=1.0),
        lambda d: d["runs"][0].update(duration_seconds=1.0),
        lambda d: d.update(within_cap=False),
        lambda d: d.update(cap_seconds=10**9),
    ):
        bad = json.loads(json.dumps(m))
        edit(bad["lv_accounting"])
        why = C.seal_problem(bad, repo["T"], generated=gen, host_records=hr, pending=pend)
        assert why is not None and "lv_accounting" in why
    # a record file whose duration differs from the manifest's (signed-record recomputation)
    (hr / f"{runs[0]}.json").write_text(json.dumps({"run_id": runs[0], "duration_seconds": 5.0}))
    why = C.seal_problem(m, repo["T"], generated=gen, host_records=hr, pending=pend)
    assert why is not None
    # cap + 1 s: `seal` refuses (the binding carries the durations)
    git(repo["root"], "reset", "-q", "--hard", repo["S"])
    (repo["root"] / C.C3_REL / C.SEAL_MANIFEST_NAME).unlink()
    clean_forced(repo)
    set_durations(cap - 33 * 1000.0 - REH_RUN_DURATION + 1.0)
    gen, hr = sealed_repo(repo)
    with pytest.raises(SystemExit) as exc:
        seal_cmd(repo, gen, hr)
    assert exc.value.code == 2 and not (repo["root"] / C.C3_REL / C.SEAL_MANIFEST_NAME).exists()


def test_lv_durations_missing_or_invalid_refuse(repo: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    for bad in (None, float("nan"), -1.0, "x"):
        monkeypatch.setitem(DURATION_OF, "RUN-c3-att-C", bad)
        gen, hr = bound(repo)
        refused(repo, gen, hr)  # `seal --bind` refuses a missing / non-finite / negative duration
    monkeypatch.setitem(DURATION_OF, "RUN-c3-att-C", 60.0)

    def drop(root: Path) -> None:  # the committed binding lacks one duration: `seal` refuses
        p = root / C.C3_REL / C.BINDING_NAME
        d = json.loads(p.read_text())
        del d["entries"][0]["duration_seconds"]
        p.write_text(json.dumps(d))

    gen, hr = sealed_repo(repo, drop)
    with pytest.raises(SystemExit) as exc:
        seal_cmd(repo, gen, hr)
    assert exc.value.code == 2 and not (repo["root"] / C.C3_REL / C.SEAL_MANIFEST_NAME).exists()


# --- finding 3: the seal rebuilds every summary / PAR-HIST copy from the signed partials ----
def _edit_summary(unit: str, edit: Any) -> Any:
    def extra(root: Path) -> None:
        p = root / C.C3_REL / f"summary-{unit}.json"
        d = json.loads(p.read_text())
        edit(d)
        p.write_text(json.dumps(d))

    return extra


def _edit_copy(case_arm: str, edit: Any) -> Any:
    def extra(root: Path) -> None:
        p = root / C.C3_REL / f"par-hist-{case_arm}.json"
        d = json.loads(p.read_text())
        edit(d)
        p.write_text(json.dumps(d))

    return extra


@pytest.mark.parametrize("edit, key", [
    (lambda d: d["super_batches"]["estimators"][0].update(combined=1.6),
     "/super_batches/estimators[0]/combined"),
    (lambda d: d.update(r80_mm=1.6), "/r80_mm"),
    (lambda d: d["cons5"].update(counters={"queue_overflow": 0}), "/cons5/counters"),
    (lambda d: d["super_batches"].update(B=9), "/super_batches/B"),
])  # fmt: skip
def test_seal_refuses_a_tampered_committed_summary(
    repo: Any, capsys: Any, edit: Any, key: str
) -> None:
    gen, hr = sealed_repo(repo, _edit_summary("c3-case23-K", edit))
    with pytest.raises(SystemExit) as exc:
        seal_cmd(repo, gen, hr)
    err = capsys.readouterr().err
    assert exc.value.code == 2 and "c3-case23-K" in err and key in err
    assert not (repo["root"] / C.C3_REL / C.SEAL_MANIFEST_NAME).exists()
    assert not (repo["root"] / C.C3_REL / C.CI_NAME).exists()  # nothing is copied on a refusal


def test_seal_refuses_a_tampered_parhist_copy(repo: Any, capsys: Any) -> None:
    gen, hr = sealed_repo(repo, _edit_copy("c250-B", lambda d: d.update(wall_s=1.0)))
    with pytest.raises(SystemExit):
        seal_cmd(repo, gen, hr)
    assert "par-hist-c250-B" in capsys.readouterr().err
    git(repo["root"], "reset", "-q", "--hard", repo["S"])
    gen, hr = sealed_repo(repo, _edit_copy("c250-B", lambda d: d.update(verdict="FAIL")))
    with pytest.raises(SystemExit):
        seal_cmd(repo, gen, hr)


def test_seal_problem_rebuilds_summaries_and_copies_from_the_signed_partials(repo: Any) -> None:
    gen, hr, m, _u = _seal_setup(repo)
    t_sha, pend = repo["T"], repo["pending"]
    assert C.seal_problem(m, t_sha, generated=gen, host_records=hr, pending=pend) is None
    real = C.unit_summary

    def altered(u: Any, comb: Any, shards: Any, rid: str, hsha: str, row: Any, b: int = 10) -> Any:
        sm = real(u, comb, shards, rid, hsha, row, b)
        if u["unit"] == "c3-att-C":
            sm["super_batches"]["estimators"][0]["combined"] = 9.0
        return sm

    repo["mp"].setattr(C, "unit_summary", altered)
    why = C.seal_problem(m, t_sha, generated=gen, host_records=hr, pending=pend)
    assert why is not None and "c3-att-C" in why and "/super_batches/estimators[0]/combined" in why
    # the digest-only mode does not rebuild and says so
    assert (
        C.seal_problem(m, t_sha, generated=gen, host_records=hr, verify_runs=False, pending=pend)
        is None
    )
    # a manifest whose rebuilt digest is forged
    repo["mp"].setattr(C, "unit_summary", real)
    bad = json.loads(json.dumps(m))
    bad["units"]["c3-att-C"]["summary_rebuilt_sha256"] = "0" * 64
    why = C.seal_problem(bad, t_sha, generated=gen, host_records=hr, pending=pend)
    assert why is not None and "c3-att-C" in why and "summary_rebuilt_sha256" in why
    bad = json.loads(json.dumps(m))
    bad["summaries_rebuilt"] = False
    assert C.seal_problem(bad, t_sha, generated=gen, host_records=hr, pending=pend) is not None
    # a flipped digest in digest-only mode: the reason carries the not-rebuilt marker
    bad = json.loads(json.dumps(m))
    bad["a13_rule_text_sha256"] = "0" * 64
    why = C.seal_problem(
        bad, t_sha, generated=gen, host_records=hr, verify_runs=False, pending=pend
    )
    assert why is not None and why.endswith("[digest-only, not rebuilt]")
    assert (
        C.seal_verdict(bad, t_sha, generated=gen, host_records=hr, verify_runs=False, pending=pend)[
            "rebuilt"
        ]
        is False
    )


def test_seal_problem_detects_a_tampered_parhist_copy_at_u(repo: Any) -> None:
    gen, hr, m, u_sha = _seal_setup(repo)
    assert C.seal_problem(m, u_sha, generated=gen, host_records=hr) is None
    real = C.rebuild_parhist_copy

    def altered(case: str, arm: str, *a: Any, **k: Any) -> Any:
        cp = real(case, arm, *a, **k)
        if (case, arm) == ("o300", "K"):
            cp["verdict"] = "FAIL"
        return cp

    repo["mp"].setattr(C, "rebuild_parhist_copy", altered)
    why = C.seal_problem(m, u_sha, generated=gen, host_records=hr)
    assert why is not None and "par-hist-o300-K" in why and "/verdict" in why


def test_rebuilding_twice_is_byte_identical(repo: Any) -> None:
    gen, hr = bound(repo)
    rid = "RUN-c3-case23-K"
    u = C.unit_by_name("c3-case23-K")
    reh = repo["reh"]
    a = C.rebuild_unit_summary(u, rid, gen, hr, reh, repo["S"])
    b = C.rebuild_unit_summary(u, rid, gen, hr, reh, repo["S"])
    assert C._dump(a) == C._dump(b) and "written_at" not in C._walk_keys(a)
    pa = C.rebuild_parhist_copy("he150", "B", "RUN-ph-he150-B", gen, hr, repo["S"])
    pb = C.rebuild_parhist_copy("he150", "B", "RUN-ph-he150-B", gen, hr, repo["S"])
    assert C._dump(pa) == C._dump(pb)


def test_unit_summary_is_deterministic_on_the_real_path(patched: Any) -> None:
    parts = _parts(patched)
    for j, (r, _) in enumerate(parts):
        r.update(content_sha256=f"{j}" * 64, npz_sha256="n" * 64, pkl=f"x{j}.pkl",
                 pkl_sha256="d" * 64, src_ionmc_tree=C.C3_SRC_TREE)  # fmt: skip
    u = C.unit_by_name(UNIT)
    dumps = []
    for _ in range(2):
        comb = C.c3_combine(parts, "rehearsal", run_ids={0: "RUN-t", 1: "RUN-t"})
        row = C.cons5_table({UNIT: comb})[UNIT]
        dumps.append(C._dump(C.unit_summary(u, comb, [(r, "s" * 64) for r, _ in parts],
                                            "RUN-t", "a" * 64, row, b=2)))  # fmt: skip
    assert dumps[0] == dumps[1]


# --- finding 4: the bound exact-SHA forced-path CI evidence -------------------------------------
def _refused_with(repo: Any, gen: Path, hr: Path, capsys: Any, needle: str) -> None:
    capsys.readouterr()
    with pytest.raises(SystemExit) as exc:
        seal_cmd(repo, gen, hr)
    assert exc.value.code == 2 and needle in capsys.readouterr().err
    c3 = repo["root"] / C.C3_REL
    assert not (c3 / C.SEAL_MANIFEST_NAME).exists() and not (c3 / C.CI_NAME).exists()


@pytest.mark.parametrize("what, needle", [
    ("head", "head_sha is not S"), ("run-head", "not at S"), ("job", "is not success"),
    ("missing", "--ci-json"),
])  # fmt: skip
def test_seal_refuses_bad_ci_evidence(repo: Any, capsys: Any, what: str, needle: str) -> None:
    gen, hr = sealed_repo(repo)
    tmp, s = repo["tmp"], repo["S"]
    repo["ci_json"] = {
        "head": make_ci(tmp, s, head="f" * 40, name="a.json"),
        "run-head": make_ci(tmp, s, run_head="f" * 40, name="b.json"),
        "job": make_ci(tmp, s, job="failure", name="c.json"), "missing": tmp / "absent.json",
    }[what]  # fmt: skip
    _refused_with(repo, gen, hr, capsys, needle)
    repo["ci_json"] = None
    _refused_with(repo, gen, hr, capsys, "--ci-json")


@pytest.mark.parametrize("what, needle", [
    ("skip", "is not PASSED"), ("drop", "has no PASSED line"), ("commit", "meta commit"),
    ("dirty", "dirty tree"), ("exit", "exit_code"), ("missing", "--parhist-log"),
])  # fmt: skip
def test_seal_refuses_bad_parhist_log(repo: Any, capsys: Any, what: str, needle: str) -> None:
    gen, hr = sealed_repo(repo)
    tmp, s = repo["tmp"], repo["S"]
    repo["parhist_log"] = {
        "skip": make_log(tmp, s, skip=PH_NODES[2], name="l1"),
        "drop": make_log(tmp, s, drop=PH_NODES[5], name="l2"),
        "commit": make_log(tmp, s, commit_sha="e" * 40, name="l3"),
        "dirty": make_log(tmp, s, git_status=" M x\n", name="l4"),
        "exit": make_log(tmp, s, exit_code=1, name="l5"), "missing": tmp / "no-such-logdir",
    }[what]  # fmt: skip
    _refused_with(repo, gen, hr, capsys, needle)
    repo["parhist_log"] = None
    _refused_with(repo, gen, hr, capsys, "--parhist-log")


def test_seal_accepts_the_valid_pair_and_binds_both_blocks(repo: Any) -> None:
    gen, hr, m, u_sha = _seal_setup(repo)
    assert set(m["ci_forced_path"]) == {
        "run_id",
        "html_url",
        "head_sha",
        "run_ids",
        "jobs",
        "file_sha256",
    }
    assert set(m["parhist_forced_path"]) == {"logdir_name", "commit", "nodes", "n_nodes",
                                             "log_sha256", "meta_sha256", "command_sha256"}  # fmt: skip  # noqa: E501
    assert set(m["forced_path_validation"]) == {
        "validation_id",
        "key_id",
        "suite",
        "git_sha",
        "sha256",
    }
    assert "ci_forced_path_run_id" not in m and "ci_forced_path_note" not in m
    assert C.seal_problem(m, u_sha, generated=gen, host_records=hr) is None


def test_seal_problem_detects_a_tampered_copied_evidence_file(repo: Any) -> None:
    gen, hr, m, u_sha = _seal_setup(repo)
    t_sha = repo["T"]
    root = repo["root"]
    c3 = root / C.C3_REL
    for rel, edit in (
        (C.CI_NAME, lambda t: t.replace("success", "failure", 1)),
        (f"{C.PARHIST_CI_DIR}/log.txt", lambda t: t.replace("PASSED", "SKIPPED", 1)),
        (f"{C.PARHIST_CI_DIR}/meta.json", lambda t: t.replace('""', '"x"', 1)),
    ):
        git(root, "reset", "-q", "--hard", u_sha)
        p = c3 / rel
        p.write_text(edit(p.read_text()))
        why = C.seal_problem(m, commit(root, "tamper"), generated=gen, host_records=hr,
                             verify_runs=False)  # fmt: skip
        assert why is not None, rel
    # a node set that changed since the log was taken
    git(root, "reset", "-q", "--hard", u_sha)
    repo["mp"].setattr(C, "_collect_parhist_nodes", lambda: [*PH_NODES, PH_NODES[0] + "x"])
    assert C.seal_problem(m, u_sha, generated=gen, host_records=hr, verify_runs=False) is not None
    # a T -> U that omits one evidence file
    repo["mp"].setattr(C, "_collect_parhist_nodes", lambda: list(PH_NODES))
    git(root, "reset", "-q", "--hard", t_sha)
    for rel in C._forced_names()[:-1]:
        (c3 / rel).parent.mkdir(exist_ok=True)
    (c3 / C.SEAL_MANIFEST_NAME).write_text(json.dumps(m))
    (c3 / C.CI_NAME).write_text((repo["ci_json"]).read_text())
    for nm in ("log.txt", "meta.json"):
        (c3 / C.PARHIST_CI_DIR / nm).write_text((repo["parhist_log"] / nm).read_text())
    (c3 / C.PARHIST_CI_DIR / "command.txt").unlink(missing_ok=True)
    why = C.seal_problem(
        m, commit(root, "U-short"), generated=gen, host_records=hr, verify_runs=False
    )
    assert why is not None and "P2 -> U" in why


def test_cli_seal_takes_the_forced_path_inputs_only_for_the_manifest(repo: Any) -> None:
    for argv in (["seal", "--bind", "--ci-json", "x"], ["seal", "--verify", "--parhist-log", "x"], ["seal", "--bind", "--val-json", "x"],  # noqa: E501
                 ["seeds", "--ci-json", "x"]):  # fmt: skip
        with pytest.raises(SystemExit) as exc:
            C.main(argv)
        assert exc.value.code == 2, argv
    gen, hr = sealed_repo(repo)
    with pytest.raises(SystemExit) as exc:  # `seal` without the REQUIRED inputs refuses
        C.main(["seal", "--generated", str(gen), "--host-records", str(hr)])
    assert exc.value.code == 2
    assert (
        C.main(
            [
                "seal",
                "--generated",
                str(gen),
                "--host-records",
                str(hr),
                "--ci-json",
                str(repo["ci_json"]),
                "--parhist-log",
                str(repo["parhist_log"]),
                "--val-json",
                str(repo["val_json"]),
            ]
        )
        == 0
    )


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
                 pkl_sha256="d" * 64, src_ionmc_tree=C.C3_SRC_TREE)  # fmt: skip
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


# --- W21 F3: forced-path evidence authenticity ----------------------------------------------------
def _ci_doc(s: str, jobs: list[str], name: str = "CI") -> dict[str, Any]:
    run = {"id": 7, "name": name, "status": "completed", "conclusion": "success", "head_sha": s,
           "html_url": "u", "jobs": [{"id": i, "name": n, "conclusion": "success"} for i, n in enumerate(jobs)]}  # fmt: skip  # noqa: E501
    return {"head_sha": s, "pr_number": 97, "workflow_runs": [run]}


def test_ci_block_requires_the_exact_job_set_of_the_ci_workflow() -> None:
    s = "a" * 40
    good = sorted(C.CI_REQUIRED_JOBS)
    assert C.ci_block(json.dumps(_ci_doc(s, good)).encode(), s)["run_ids"] == [7]
    for jobs, name in (
        (good[:-1], "CI"),
        ([*good, "extra"], "CI"),
        (["lint", "tests"], "CI"),
        (good, "other"),
    ):
        with pytest.raises(C._Problem):
            C.ci_block(json.dumps(_ci_doc(s, jobs, name)).encode(), s)


@pytest.mark.parametrize("what", ["flip", "signer", "sha", "unsigned", "status", "ci-sha", "logsha", "nodes",  # noqa: E501
                                  "nosuite"])  # fmt: skip
def test_seal_refuses_a_bad_validation_record(repo: Any, capsys: Any, what: str) -> None:
    gen, hr = sealed_repo(repo)
    tmp, s, ci, lg = repo["tmp"], repo["S"], repo["ci_json"], repo["parhist_log"]
    kw: dict[str, Any] = {
        "signer": {"signer": "host-runner"}, "sha": {"git_sha": "e" * 40}, "unsigned": {"sign": False},  # noqa: E501
        "status": {"status": "failed"}, "ci-sha": {"det_ci_json_sha256": "0" * 64},
        "logsha": {"det_parhist_log_sha256": "0" * 64}, "nodes": {"det_parhist_nodes": PH_NODES[:5]},  # noqa: E501
        "nosuite": {"suite": "other"}, "flip": {},
    }[what]  # fmt: skip
    p = make_val(tmp, s, ci, lg, name="bad.json", **kw)
    if what == "flip":  # one details byte altered after signing
        p.write_text(
            p.read_text().replace("forced path", "forced pat", 1).replace('"passed"', '"passed"')
        )
        d = json.loads(p.read_text())
        d["details"]["parhist_logdir"] = d["details"]["parhist_logdir"] + "x"
        p.write_text(json.dumps(d))
    repo["val_json"] = p
    with pytest.raises(SystemExit) as exc:
        seal_cmd(repo, gen, hr)
    assert exc.value.code == 2, what


def test_seal_refuses_a_missing_val_json_and_accepts_every_tool_shape(repo: Any) -> None:
    gen, hr = sealed_repo(repo)
    repo["val_json"] = None
    with pytest.raises(SystemExit):
        seal_cmd(repo, gen, hr)
    for i, shape in enumerate(("record", "validation", "records")):
        clean_forced(repo)
        repo["val_json"] = make_val(repo["tmp"], repo["S"], repo["ci_json"], repo["parhist_log"],
                                    shape=shape, name=f"shape{i}.json")  # fmt: skip
        (repo["root"] / C.C3_REL / C.SEAL_MANIFEST_NAME).unlink(missing_ok=True)
        assert seal_cmd(repo, gen, hr) == 0, shape


def test_parhist_block_validates_command_and_summary(repo: Any) -> None:
    lg = repo["parhist_log"]
    log, meta, cmd = ((lg / n).read_bytes() for n in ("log.txt", "meta.json", "command.txt"))
    ok = C.parhist_block(lg.name, log, meta, repo["S"], PH_NODES, cmd)
    assert ok["command_sha256"] == _sha(cmd)
    for bad_cmd in (b"pytest tests/ionmc/test_v3_009_b1_par_hist.py\n", b"-rA tests/ionmc/test_v3_009_b1_par_hist.py\n",  # noqa: E501
                    b"pytest -rA tests/other.py\n"):  # fmt: skip
        with pytest.raises(C._Problem):
            C.parhist_block(lg.name, log, meta, repo["S"], PH_NODES, bad_cmd)
    for bad_log in (log.replace(b"6 passed in 10s", b"5 passed in 10s"),
                    log.replace(b"6 passed in 10s", b"6 passed, 1 failed in 10s"),
                    log.replace(b"6 passed in 10s", b"")):  # fmt: skip
        with pytest.raises(C._Problem):
            C.parhist_block(lg.name, bad_log, meta, repo["S"], PH_NODES, cmd)


# --- W21 F4: complete runtime inventory -----------------------------------------------------------
def _lv_fixture(repo: Any) -> tuple[Any, Any, Any, Path]:
    """The sealed fixture's binding / rehearsal record, with ``C.lv_inventory`` replaced by a
    controllable inventory over synthetic records."""
    gen, hr, m, u_sha = _seal_setup(repo)
    root = repo["root"]
    binding = json.loads((root / C.C3_REL / C.BINDING_NAME).read_text())
    reh = json.loads((root / C.C3_REL / C.REHEARSAL_NAME).read_text())
    return (
        binding,
        reh,
        json.loads((root / C.C3_REL / C.REHEARSAL_HOST_RECORD_NAME).read_text()),
        hr,
    )


def _window(binding: Any, reh: Any, hr: Path) -> dict[str, Any]:
    base = stub_inventory(hr, reh["run_id"])
    base["inventory"] = {r: _sha(raw) for r, (_, raw) in base["records"].items() if r != WIT_ID}
    return base


def _with_inv(repo: Any, inv: dict[str, Any]) -> None:
    repo["mp"].setattr(C, "lv_inventory", lambda *a, **k: inv)


def test_lv_window_genuine_and_cap_boundary(repo: Any) -> None:
    binding, reh, hrec, hr = _lv_fixture(repo)
    inv = _window(binding, reh, hr)
    _with_inv(repo, inv)
    lv = C.lv_accounting(binding, reh, hrec, hr)
    assert [x["run_id"] for x in lv["extra_runs"]] == [WIT_ID] == [lv["inventory_source_run_id"]]
    assert lv["inventory_source_run_id"] == max(inv["records"])
    assert lv["terminal_witness"]["run_id"] == WIT_ID and lv["terminal_witness"]["total_runs"] == 35
    assert lv["window_run_ids"] == sorted(inv["records"])
    # the cap counts every window run: push the rehearsal duration to exactly the cap, then +1 s
    rest = lv["total_seconds"] - REH_RUN_DURATION
    cap = float(C.LV_CAP_S)
    for dur, ok in ((cap - rest, True), (cap - rest + 1.0, False)):
        r2, h2 = {**reh, "duration_seconds": dur}, {**hrec, "duration_seconds": dur}
        if ok:
            assert C.lv_accounting(binding, r2, h2, hr)["total_seconds"] == pytest.approx(cap)
        else:
            with pytest.raises(C._Problem, match="exceeds"):
                C.lv_accounting(binding, r2, h2, hr)
    assert C._lv_block(
        [{"run_id": "a", "duration_seconds": cap - 5.0}], [{"duration_seconds": 5.0}]
    )["within_cap"]  # extras count toward the cap
    with pytest.raises(C._Problem):
        C._lv_block([{"run_id": "a", "duration_seconds": cap - 5.0}], [{"duration_seconds": 6.0}])


def test_lv_window_refuses_omitted_duplicate_failed_and_foreign_runs(repo: Any) -> None:
    binding, reh, hrec, hr = _lv_fixture(repo)
    unit_ids = [r for r in _window(binding, reh, hr)["records"] if r.startswith("RUN-c3-")]
    victim = unit_ids[0]

    def run(mutate: Any, match: str) -> None:
        inv = _window(binding, reh, hr)
        mutate(inv)
        _with_inv(repo, inv)
        with pytest.raises(C._Problem, match=match):
            C.lv_accounting(binding, reh, hrec, hr)

    def add(rid: str, **over: Any) -> Any:
        def f(inv: dict[str, Any]) -> None:
            rec = {**inv["records"][victim][0], **over}
            inv["records"][rid] = (rec, json.dumps(rec).encode())
            inv["window"][rid] = None
            inv["inventory"][rid] = _sha(inv["records"][rid][1])

        return f

    def omitted(inv: dict[str, Any]) -> None:  # a failed run in the inventory with no record file
        inv["window"]["RUN-zz-failed"] = _sha(b"x")

    run(omitted, "materialize_host_run_records: RUN-zz-failed")
    run(add("RUN-zz-dup"), "one-shot violated")
    run(
        add("RUN-zz-foreign", argv=["python", "other.py"]),
        "foreign host run in the campaign window",
    )

    def failed(inv: dict[str, Any]) -> None:
        rec = {**inv["records"][victim][0], "succeeded": False, "exit_code": 1}
        inv["records"][victim] = (rec, json.dumps(rec).encode())
        inv["inventory"][victim] = _sha(inv["records"][victim][1])

    run(failed, "a failed unit attempt exists: campaign STOP per A-13 item \\(15\\)")

    def bad_digest(inv: dict[str, Any]) -> None:
        inv["inventory"][victim] = "0" * 64

    run(bad_digest, "differs from the inventory digest")


# --- W22 F-A: the rehearsal stage and the input-manifest proof ------------------------------------
@contextlib.contextmanager
def _refuses(capsys: Any, needle: str) -> Any:
    capsys.readouterr()
    with pytest.raises(SystemExit) as exc:
        yield
    assert exc.value.code == 2 and needle in capsys.readouterr().err


def _staged(bindw: Any) -> tuple[Path, Any, dict[str, Any]]:
    assert C.cmd_rehearse_bind(bindw["gen"], bindw["hr"]) == 0
    stage = bindw["root"] / C.REH_STAGE_REL
    ctx = {"src_ionmc_tree": C.C3_SRC_TREE}
    return stage, head_of(bindw), ctx


def _pass(bindw: Any, stage: Path, blob: Any, ctx: Any) -> Any:
    return C.require_rehearsal_pass(ctx, blob, stage, bindw["hr"])


def test_expected_argv_c3_is_canonical_and_run_unit_takes_no_generated_option() -> None:
    for ent in ({"cmd": "rehearse"}, {"cmd": "run", "unit": "c3-case22-B"}):
        assert not any(
            t.startswith("--generated") or t.startswith("--host") for t in C.expected_argv_c3(ent)
        )
    with pytest.raises(SystemExit) as exc:
        C.main(["run", "--unit", "c3-case22-B", "--generated", "x"])
    assert exc.value.code == 2


def test_rehearse_bind_stages_the_artifacts_write_once(bindw: Any, capsys: Any) -> None:
    stage, _blob, _ctx = _staged(bindw)
    rec = json.loads(bindw["out"].read_text())
    assert rec["stage_manifest_sha256"] == rec["output_manifest_sha256"]
    hb = (bindw["hr"] / "RUN-1.json").read_bytes()
    names = C.stage_verify(stage, "RUN-1", hb, {})
    assert (
        len(names) == 112
        and names["c3-att-C-s0.json"] == rec["published_manifest"][C._pkey("c3-att-C-s0.json")]
    )
    assert len(list(stage.rglob("*.json"))) == 56 and (stage / "RUN-1/v3009/c3-rehearsal").is_dir()
    C.stage_rehearsal(bindw["gen"], rec, hb)  # identical bytes: fine
    f = stage / "RUN-1/v3009/c3-rehearsal/c3-att-C-s0.json"
    f.chmod(0o644)
    f.write_bytes(f.read_bytes() + b" ")
    with _refuses(capsys, "write-once"):
        C.stage_rehearsal(bindw["gen"], rec, hb)


def test_stage_verify_refuses_missing_extra_and_altered_files(bindw: Any, capsys: Any) -> None:
    stage, _blob, _ctx = _staged(bindw)
    hb = (bindw["hr"] / "RUN-1.json").read_bytes()
    d = stage / "RUN-1/v3009/c3-rehearsal"
    with _refuses(capsys, "no staged"):
        C.stage_verify(stage, "RUN-nope", hb, {})
    f = d / "c3-att-C-s0.json"
    (d / "extra.json").write_text("{}")
    with _refuses(capsys, "exactly the 112"):
        C.stage_verify(stage, "RUN-1", hb, {})
    (d / "extra.json").unlink()
    keep = f.read_bytes()
    f.unlink()
    with _refuses(capsys, "exactly the 112"):
        C.stage_verify(stage, "RUN-1", hb, {})
    f.write_bytes(keep + b" ")
    with _refuses(capsys, "do not match the signed record"):
        C.stage_verify(stage, "RUN-1", hb, {})


def test_run_unit_admission_recomputes_from_the_stage(bindw: Any, capsys: Any) -> None:
    stage, blob, ctx = _staged(bindw)
    doc, sha = _pass(bindw, stage, blob, ctx)
    assert doc["verdict"] == "PASS" and sha == _sha(bindw["out"].read_bytes())
    d = stage / "RUN-1/v3009/c3-rehearsal"
    f = d / "c3-att-C-s1.pkl"
    keep = f.read_bytes()
    f.write_bytes(keep + b"x")  # a tampered staged byte
    with pytest.raises(SystemExit) as exc:
        _pass(bindw, stage, blob, ctx)
    assert exc.value.code == 2
    f.write_bytes(keep)
    (d / "extra.json").write_text("{}")  # an extra staged file
    with pytest.raises(SystemExit):
        _pass(bindw, stage, blob, ctx)
    (d / "extra.json").unlink()
    f.unlink()  # a missing staged file
    with pytest.raises(SystemExit):
        _pass(bindw, stage, blob, ctx)
    f.write_bytes(keep)
    assert _pass(bindw, stage, blob, ctx)[0]["verdict"] == "PASS"
    shutil.rmtree(stage)  # no stage at all
    with _refuses(capsys, "published artifact"):  # discovery finds nothing in the missing stage
        _pass(bindw, stage, blob, ctx)


def test_run_unit_admission_refuses_a_committed_record_differing_from_the_recomputation(
    bindw: Any,
) -> None:
    stage, blob, ctx = _staged(bindw)
    rec = json.loads(bindw["out"].read_text())
    rec["units"]["c3-case22-B"]["hist_per_s"] += (
        1.0  # self-consistent enough once the validator is stubbed
    )
    bindw["out"].write_text(json.dumps(rec, indent=1, sort_keys=True) + "\n")
    bindw["mp"].setattr(C, "rehearsal_validate_c3", lambda *a, **k: None)
    with pytest.raises(SystemExit) as exc:
        _pass(bindw, stage, blob, ctx)
    assert exc.value.code == 2


# the seal binding: every host job saw the genuine staged rehearsal artifacts
def _bind_refused_with(rp: Any, gen: Path, hr: Path, capsys: Any, needle: str) -> None:
    refused(rp, gen, hr)
    assert needle in capsys.readouterr().err


@pytest.mark.parametrize("what", ["missing", "digest", "lacks", "other-sha"])
def test_seal_bind_requires_the_input_manifest_proof(repo: Any, capsys: Any, what: str) -> None:
    gen, hr = bound(repo)
    victim = "RUN-c3-thin-O"
    stage_path = (
        f"{C.REH_STAGE_REL}/RUN-reh/v3009/{C.GENERATED_SUBDIR['rehearsal']}/c3-att-C-s0.json"
    )
    if what == "missing":
        (hr / f"{victim}.json").write_text(json.dumps({"run_id": victim, "duration_seconds": 60.0}))
    elif what == "digest":
        write_inputs(hr, victim, inputs_manifest(extra=False), mismatch=True)
    elif what == "lacks":
        write_inputs(hr, victim, inputs_manifest(drop=stage_path))
    else:
        write_inputs(hr, victim, inputs_manifest(wrong=stage_path))
    _bind_refused_with(repo, gen, hr, capsys, f"{victim}: run materialize_host_input_manifest")


def test_seal_binds_and_reverifies_the_rehearsal_stage_proof(repo: Any) -> None:
    gen, hr, m, _u = _seal_setup(repo)
    rs = m["rehearsal_stage"]
    assert rs["stage_rel"] == C.REH_STAGE_REL and rs["rehearsal_run_id"] == "RUN-reh"
    assert (
        rs["stage_manifest_sha256"] == REH_STAGE_MANIFEST and len(rs["verified_in_inputs_of"]) == 34
    )
    t_sha, pend = repo["T"], repo["pending"]
    assert C.seal_problem(m, t_sha, generated=gen, host_records=hr, pending=pend) is None
    victim = "RUN-c3-case22-B"
    bound_record = (hr / f"{victim}.json").read_bytes()
    wrong = inputs_manifest(wrong=f"{C.REH_STAGE_REL}/RUN-reh/v3009/c3-rehearsal/c3-att-C-s1.pkl")
    # the materialized manifest alone differs from what the signed record names
    (hr / f"{victim}.inputs.json").write_bytes(wrong)
    why = C.seal_problem(m, t_sha, generated=gen, host_records=hr, pending=pend)
    assert why is not None and "materialize_host_input_manifest" in why
    # a signed record naming that manifest: the staged-artifact check itself refuses, and the
    # changed record is no longer the bound one
    reh = json.loads((repo["root"] / C.C3_REL / C.REHEARSAL_NAME).read_text())
    write_inputs(hr, victim, wrong)
    now = {victim: _sha((hr / f"{victim}.json").read_bytes())}
    with pytest.raises(C._Problem, match="differs on 1 staged rehearsal"):
        C.rehearsal_stage_block(reh, hr, [victim], host_sha=now)
    why = C.seal_problem(m, t_sha, generated=gen, host_records=hr, pending=pend)
    assert why is not None and "differs from the verified record" in why
    (hr / f"{victim}.inputs.json").unlink()
    (hr / f"{victim}.json").write_bytes(bound_record)
    why = C.seal_problem(m, t_sha, generated=gen, host_records=hr, pending=pend)
    assert why is not None and "materialize_host_input_manifest" in why


# --- W22 F-B: the CI job set equals the workflow file ---------------------------------------------
def test_ci_required_jobs_equal_the_workflow_jobs() -> None:
    import yaml

    wf = yaml.safe_load(
        (Path(__file__).resolve().parents[2] / ".github/workflows/ci.yml").read_text()
    )
    names: set[str] = set()
    for job in wf["jobs"].values():
        shards = (job.get("strategy") or {}).get("matrix", {}).get("shard")
        if shards is None:
            names.add(job["name"])
        else:
            names |= {job["name"].replace("${{ matrix.shard }}", str(i)) for i in shards}
    assert (
        names
        == set(C.CI_REQUIRED_JOBS)
        == {"pre-commit", "tests (0)", "tests (1)", "tests (2)", "tests", "docs"}
    )


def test_ci_block_genuine_six_jobs_passes_and_any_missing_or_failing_job_refuses() -> None:
    s = "b" * 40
    good = sorted(C.CI_REQUIRED_JOBS)
    assert len(C.ci_block(json.dumps(_ci_doc(s, good)).encode(), s)["jobs"]) == 6
    for drop in good:
        with pytest.raises(C._Problem):
            C.ci_block(json.dumps(_ci_doc(s, [j for j in good if j != drop])).encode(), s)
    doc = _ci_doc(s, good)
    doc["workflow_runs"][0]["jobs"][0]["conclusion"] = "failure"
    with pytest.raises(C._Problem):
        C.ci_block(json.dumps(doc).encode(), s)


# --- W22 F-C: every inventory run id is classified ------------------------------------------------
def _add_run(inv: dict[str, Any], rid: str, argv: list[str], **over: Any) -> None:
    rec = {"argv": argv, "succeeded": True, "exit_code": 0, "timed_out": False,
           "duration_seconds": 10.0, **over}  # fmt: skip
    inv["records"][rid] = (rec, json.dumps(rec).encode())
    inv["window"][rid] = None
    inv["inventory"][rid] = _sha(inv["records"][rid][1])


def test_lv_inventory_classifies_every_run_of_the_inventory(repo: Any) -> None:
    binding, reh, hrec, hr = _lv_fixture(repo)
    reh_argv = C.expected_argv_c3({"cmd": "rehearse"})
    unit_argv = C.expected_argv_c3({"cmd": "run", "unit": "c3-case22-B"})

    def run(mutate: Any, match: str | None) -> Any:
        inv = _window(binding, reh, hr)
        mutate(inv)
        _with_inv(repo, inv)
        if match is None:
            return C.lv_accounting(binding, reh, hrec, hr)
        with pytest.raises(C._Problem, match=match):
            C.lv_accounting(binding, reh, hrec, hr)
        return None

    lv = run(lambda inv: None, None)  # the genuine fixture
    assert lv["inventory_total_runs"] == 36 and lv["pre_rehearsal_other_runs"] == 0
    assert lv["classified"] == {"rehearsal": 1, "rehearsal_void": 0, "unit": 28, "par-hist": 6,
                                "witness": 1, "other": 0}  # fmt: skip
    seeds = "a rehearsal attempt other than the bound run exists"
    run(lambda inv: _add_run(inv, "RUN-aa-rehfail", reh_argv, succeeded=False, exit_code=1), seeds)
    run(lambda inv: _add_run(inv, "RUN-aa-rehok", reh_argv), seeds)
    run(lambda inv: _add_run(inv, "RUN-zz-reh2", reh_argv), seeds)
    # a C3 unit run BEFORE the rehearsal is not ignored: it is a second attempt of the unit
    run(lambda inv: _add_run(inv, "RUN-aa-unit", unit_argv), "one-shot violated")
    run(
        lambda inv: _add_run(inv, "RUN-aa-unit", unit_argv, succeeded=False, exit_code=1),
        "one-shot violated",
    )
    # a non-C3 run before the rehearsal is outside the cap (counted only); after it, foreign
    _STATE["pre_reh"] = {"RUN-aa-other"}  # membership of the rehearsal's pre-launch inventory
    lv = run(
        lambda inv: _add_run(inv, "RUN-aa-other", ["python", "other.py"], duration_seconds=1e6),
        None,
    )
    assert lv["pre_rehearsal_other_runs"] == 1 and lv["classified"]["other"] == 1
    assert [x["run_id"] for x in lv["extra_runs"]] == [WIT_ID] and lv["inventory_total_runs"] == 37
    run(lambda inv: _add_run(inv, "RUN-zz-other", ["python", "other.py"]), "foreign host run")

    def missing(
        inv: dict[str, Any],
    ) -> None:  # an inventory id before the rehearsal without a record file
        inv["window"]["RUN-aa-missing"] = _sha(b"x")

    run(missing, "materialize_host_run_records: RUN-aa-missing")


def test_pre_rehearsal_membership_is_the_signed_inventory_not_id_order(repo: Any) -> None:
    binding, reh, hrec, hr = _lv_fixture(repo)
    other = ["python", "other.py"]

    def run(rid: str, member: bool) -> Any:
        _STATE["pre_reh"] = {rid} if member else set()
        inv = _window(binding, reh, hr)
        _add_run(inv, rid, other, duration_seconds=1e6)
        _with_inv(repo, inv)
        return C.lv_accounting(binding, reh, hrec, hr)

    assert "RUN-aa-inverted" < reh["run_id"] < "RUN-zz-late"  # the ids sort around the rehearsal
    # (a) smaller id, NOT in the inventory (launched after the rehearsal): refused
    with pytest.raises(C._Problem, match="foreign host run in the campaign window"):
        run("RUN-aa-inverted", False)
    # (b) larger id, in the inventory: pre-rehearsal, outside the cap, counted only
    lv = run("RUN-zz-late", True)
    assert lv["pre_rehearsal_other_runs"] == 1 and lv["classified"]["other"] == 1
    assert [x["run_id"] for x in lv["extra_runs"]] == [WIT_ID]


def test_prelaunch_inventory_missing_or_malformed_is_a_refusal() -> None:
    rid = "RUN-20261201T000000Z-0123abcd"
    good = {
        "schema": "ionmc-host-archive-inventory-1",
        "records": [[rid, None]],
        "total_runs": 1,
        "complete_runs": 0,
        "incomplete_run_ids": [rid],
    }
    good["digest"] = C.D._host_modules()[1].archive_digest({rid: None})
    assert REAL_PRELAUNCH_IDS({"archive_inventory": good}) == {rid}
    for rec in (
        {},
        {"archive_inventory": "x"},
        {"archive_inventory": {**good, "schema": "x"}},
        {"archive_inventory": {**good, "records": [["bad-id", None]]}},
        {"archive_inventory": {**good, "digest": "0" * 64}},
    ):
        with pytest.raises(C._Problem, match="pre-launch archive inventory"):
            REAL_PRELAUNCH_IDS(rec)


# --- W23: the terminal witness (archive finality) ---
REAL_LV_INVENTORY = C.lv_inventory  # before the repo fixture swaps in the stub


def _witness_case(repo: Any, mutate: Any, match: str | None) -> Any:
    if "_lvf" not in repo:  # the seal setup runs once per test
        repo["_lvf"] = _lv_fixture(repo)
    binding, reh, hrec, hr = repo["_lvf"]
    inv = _window(binding, reh, hr)
    mutate(inv)
    _with_inv(repo, inv)
    if match is None:
        return C.lv_accounting(binding, reh, hrec, hr)
    with pytest.raises(C._Problem, match=match):
        C.lv_accounting(binding, reh, hrec, hr)
    return None


def _wit_argv() -> list[str]:
    return C.expected_argv_c3({"cmd": "witness"})


def _unit_argv() -> list[str]:
    return C.expected_argv_c3({"cmd": "run", "unit": "c3-case22-B"})


def test_witness_genuine_fixture_passes_and_is_recorded(repo: Any) -> None:
    lv = _witness_case(repo, lambda inv: None, None)
    tw = lv["terminal_witness"]
    assert tw["run_id"] == WIT_ID == lv["inventory_source_run_id"] and tw["record_sha256"]
    assert lv["classified"]["witness"] == 1


def test_witness_missing_duplicate_wrong_sha_and_failed_are_refused(repo: Any) -> None:
    def drop(inv: dict[str, Any]) -> None:
        for k in ("records", "window", "inventory"):
            inv[k].pop(WIT_ID, None)
        inv["source"] = max(inv["records"])

    _witness_case(
        repo, drop, "no terminal witness run: run `witness` at S after the last PAR-HIST job"
    )
    _witness_case(
        repo,
        lambda inv: _add_run(inv, "RUN-zz-wit2", _wit_argv(), sha=_STATE["S"]),
        "more than one terminal witness",
    )

    def wrong_sha(inv: dict[str, Any]) -> None:
        rec = {**inv["records"][WIT_ID][0], "sha": "0" * 40}
        inv["records"][WIT_ID] = (rec, json.dumps(rec).encode())

    _witness_case(repo, wrong_sha, "not at S")

    def failed(inv: dict[str, Any]) -> None:
        rec = {**inv["records"][WIT_ID][0], "succeeded": False, "exit_code": 1}
        inv["records"][WIT_ID] = (rec, json.dumps(rec).encode())

    _witness_case(repo, failed, "did not succeed")


def test_witness_refuses_late_failed_attempt_and_unlisted_runs(repo: Any) -> None:
    # a failed attempt listed by the witness inventory whose record is not materialized
    def late_failed(inv: dict[str, Any]) -> None:
        inv["window"]["RUN-zz-lost"] = _sha(b"x")
        inv["inventory"]["RUN-zz-lost"] = _sha(b"x")

    _witness_case(repo, late_failed, "materialize_host_run_records: RUN-zz-lost")

    # an incomplete inventory entry (no record.json: digest None) in the W_S inventory (T6)
    def incomplete(inv: dict[str, Any]) -> None:
        inv["inventory"][next(r for r in sorted(inv["records"]) if r.startswith("RUN-c3-"))] = None

    _witness_case(repo, incomplete, r"materialize_host_run_records: RUN-c3-")

    # a campaign run that W_S's inventory does not list ("every campaign run is inside W_S")
    def unlisted(inv: dict[str, Any]) -> None:
        inv["inventory"].pop(next(r for r in sorted(inv["records"]) if r.startswith("RUN-c3-")))

    _witness_case(repo, unlisted, "absent from the W_S archive inventory")
    # a materialized C3 record in the window that W_S's inventory does not list
    _witness_case(
        repo,
        lambda inv: (_add_run(inv, "RUN-zz-x", _unit_argv()), inv["inventory"].pop("RUN-zz-x")),
        "does not contain every materialized C3 record",
    )

    # a unit attempt sorting AFTER the witness but in its inventory is an ordinary second attempt
    # (membership, not run-id order, decides)
    _witness_case(
        repo,
        lambda inv: _add_run(inv, "RUN-zzzz-late", _unit_argv(), succeeded=False, exit_code=1),
        "one-shot violated",
    )


def test_witness_duration_counts_toward_the_cap(repo: Any) -> None:
    binding, reh, hrec, hr = _lv_fixture(repo)
    inv = _window(binding, reh, hr)
    _with_inv(repo, inv)
    lv = C.lv_accounting(binding, reh, hrec, hr)
    cap = float(C.LV_CAP_S)
    base = lv["total_seconds"] - WIT_DURATION
    for dur, ok in ((cap - base, True), (cap - base + 1.0, False)):
        rec = {**inv["records"][WIT_ID][0], "duration_seconds": dur}
        inv["records"][WIT_ID] = (rec, json.dumps(rec).encode())
        if ok:
            assert C.lv_accounting(binding, reh, hrec, hr)["total_seconds"] == pytest.approx(cap)
        else:
            with pytest.raises(C._Problem, match="exceeds"):
                C.lv_accounting(binding, reh, hrec, hr)


def test_real_lv_inventory_selects_the_witness_by_membership_not_id_order(tmp_path: Path) -> None:
    ids = [
        "RUN-20261221T100000Z-aaaaaaaa",
        "RUN-20261221T110000Z-bbbbbbbb",
        "RUN-20261221T120000Z-cccccccc",
    ]

    def put(name: str, argv: list[str]) -> None:
        (tmp_path / f"{name}.json").write_text(json.dumps({"argv": argv}))

    put(ids[0], C.expected_argv_c3({"cmd": "rehearse"}))
    with pytest.raises(C._Problem, match="no terminal witness run"):
        REAL_LV_INVENTORY(tmp_path, ids[0])
    put(ids[1], _wit_argv())
    put(ids[2], _wit_argv())
    with pytest.raises(C._Problem, match="more than one terminal witness"):
        REAL_LV_INVENTORY(tmp_path, ids[0])
    # a unit record whose id sorts after the witness is not an id-order refusal of the inventory
    (tmp_path / f"{ids[2]}.json").write_text(json.dumps({"argv": _unit_argv()}))
    with pytest.raises(
        C._Problem, match="not verified"
    ):  # W_S selected (the only witness), then verified
        REAL_LV_INVENTORY(tmp_path, ids[0])


# --- W24: the seal witness W_T (archive finality) ---
SEAL_WITNESS_KEYS = {
    "run_id", "record_sha256", "archive_digest", "total_runs", "sha", "duration_seconds",
    "id_order_note", "closure_registry_entry_sha256", "probe_registry_entry_sha256",
    "closure_file_sha256", "closure_argv_prefixes", "closure_shas", "runner_checkout_sha",
    "probe_run_id", "probe_record_sha256", "probe_archive_digest", "refused_after_closure",
    "window_other_runs", "rehearsal_void_runs",
}  # fmt: skip


def _wt_fixture(repo: Any) -> tuple[Any, Any, Path, dict[str, Any], str]:
    gen, hr, m, u_sha = _seal_setup(repo)
    repo["gen"] = gen
    root = repo["root"]
    binding = json.loads((root / C.C3_REL / C.BINDING_NAME).read_text())
    reh = json.loads((root / C.C3_REL / C.REHEARSAL_NAME).read_text())
    assert (hr / f"{WIT_T_ID}.json").is_file()  # written by the seal run
    return binding, reh, hr, m, u_sha


def _wt_rec(hr: Path, rid: str = WIT_T_ID) -> dict[str, Any]:
    out: dict[str, Any] = json.loads((hr / f"{rid}.json").read_text())
    return out


def test_seal_witness_genuine_fixture_passes_at_t_and_u(repo: Any) -> None:
    binding, reh, hr, m, u_sha = _wt_fixture(repo)
    gen = repo["gen"]
    sw = m["seal_witness"]
    assert sw["run_id"] == WIT_T_ID and sw["sha"] == repo["T"]
    assert set(sw) == SEAL_WITNESS_KEYS
    assert sw["probe_run_id"] == WIT_P_ID != sw["run_id"]  # V10: W_P is not a second W_T
    assert sw["closure_registry_entry_sha256"] == sw["probe_registry_entry_sha256"] == ENTRY_SHA
    assert sw["closure_file_sha256"] == FILE_SHA and sw["closure_shas"] == []
    assert sw["closure_argv_prefixes"] == [PREFIX] and sw["runner_checkout_sha"] == RUNNER_SHA
    assert sw["probe_record_sha256"] == _sha((hr / f"{WIT_P_ID}.json").read_bytes())
    assert sw["refused_after_closure"] == [] and sw["window_other_runs"] == []
    assert sw["id_order_note"].startswith("information only, never a gate")
    assert sw["duration_seconds"] == WIT_T_DURATION
    lv = m["lv_accounting"]  # W_T is outside the campaign window and cap
    assert [x["run_id"] for x in lv["extra_runs"]] == [WIT_ID] and WIT_T_ID not in lv[
        "window_run_ids"
    ]
    assert C.seal_witness(binding, reh, hr, repo["T"]) == sw
    assert C.seal_problem(m, u_sha, generated=gen, host_records=hr) is None


def test_seal_witness_missing_wrong_sha_and_failed_are_refused(repo: Any) -> None:
    binding, reh, hr, m, u_sha = _wt_fixture(repo)
    t_sha, good = repo["T"], _wt_rec(hr)
    path = hr / f"{WIT_T_ID}.json"
    _STATE["no_wt"] = True
    path.unlink()
    with pytest.raises(C._Problem, match="no seal witness run"):
        C.seal_witness(binding, reh, hr, t_sha)
    for over, match in (({"sha": "0" * 40}, "no seal witness run"),
                        ({"succeeded": False, "exit_code": 1}, "did not succeed"),
                        ({"timed_out": True}, "did not succeed")):  # fmt: skip
        path.write_text(json.dumps({**good, **over}))
        with pytest.raises(C._Problem, match=match):
            C.seal_witness(binding, reh, hr, t_sha)
    path.write_text(json.dumps(good))
    path.with_name("RUN-zzzzy-wit2.json").write_text(json.dumps(good))  # T11: a second witness at T
    _STATE["wt_mut"] = lambda inv: inv.pop("RUN-zzzzy-wit2", None)  # launched after W_T: not listed
    _drop_from_ws(repo, "RUN-zzzzy-wit2")
    with pytest.raises(C._Problem, match="more than one seal witness"):
        C.seal_witness(binding, reh, hr, t_sha)
    # T10: a witness at S presented as W_T is not a witness at T
    path.with_name("RUN-zzzzy-wit2.json").unlink()
    path.write_text(json.dumps({**good, "sha": repo["S"]}))
    with pytest.raises(C._Problem, match="no seal witness run"):
        C.seal_witness(binding, reh, hr, t_sha)


def _drop_from_ws(repo: Any, *rids: str) -> None:
    """The late record is outside W_S's inventory (the stub lists every materialized file)."""

    def wrapped(*a: Any, **k: Any) -> dict[str, Any]:
        inv = stub_inventory(*a, **k)
        for key in ("records", "window", "inventory"):
            for rid in rids:
                inv[key].pop(rid, None)
        return inv

    repo["mp"].setattr(C, "lv_inventory", wrapped)


def _late(
    repo: Any, hr: Path, rid: str, sha: str, argv: list[str] | None = None, **over: Any
) -> None:
    """A materialized C3-argv record launched after W_T: in neither W_S's nor W_T's inventory."""
    rec = {"argv": argv or _unit_argv(), "succeeded": True, "exit_code": 0, "timed_out": False,
           "duration_seconds": 1.0, "sha": sha, **over}  # fmt: skip
    (hr / f"{rid}.json").write_text(json.dumps(rec))
    _STATE["wt_mut"] = lambda inv: inv.pop(rid, None)
    _STATE["wp_mut"] = lambda inv: inv.pop(rid, None)
    _drop_from_ws(repo, rid)


LATE_MSG = "a launched campaign-3 record exists outside the closure: runner bypass or dated amendment required"  # noqa: E501


def test_seal_witness_membership_replaces_run_id_order(repo: Any) -> None:
    """T2, T7, T8, T1: a late record at R, S, T or U, whatever its run id and branch, is refused."""
    binding, reh, hr, m, u_sha = _wt_fixture(repo)
    t_sha = repo["T"]
    REH_ARGV = C.expected_argv_c3({"cmd": "rehearse"})
    for rid, sha, kw in (("RUN-aaa-lowid", repo["S"], {}),  # T2: id sorts below W_S and W_T
                         ("RUN-zzzzzz-after", repo["S"], {}),
                         ("RUN-zzzzzy-side", repo["S"], {"branch": "task/v3-009-x"}),  # T8
                         ("RUN-zzzzzy-reh", repo["R"], {"argv": REH_ARGV}),  # T7
                         ("RUN-zzzzzy-at-t", t_sha, {}),
                         ("RUN-zzzzzy-at-u", u_sha, {})):  # fmt: skip
        _late(repo, hr, rid, sha, kw.pop("argv", None), **kw)
        with pytest.raises(C._Problem, match=LATE_MSG + r" \(" + rid):
            C.seal_witness(binding, reh, hr, t_sha, u_sha)
        (hr / f"{rid}.json").unlink()
    # T1: re-binding regress: W_T' at T' lists W_T and every earlier attempt; W_T is a C3 run
    # outside the campaign and was launched after W_S: refused
    t2 = "e" * 40
    t2id = "RUN-20261221T230003Z-cccccccc"
    (hr / f"{t2id}.json").write_text(json.dumps(wt_record(t2, t2id)))
    wt_digest = _sha((hr / f"{WIT_T_ID}.json").read_bytes())  # W_T' lists W_T (launched before it)
    _STATE["wt_mut"] = lambda inv: (inv.pop(t2id, None), inv.update({WIT_T_ID: wt_digest}))
    _drop_from_ws(repo, t2id, WIT_T_ID)
    with pytest.raises(C._Problem, match="launched after the campaign witness"):
        C.seal_witness(binding, reh, hr, t2)


def test_seal_witness_clock_regression_is_accepted_when_membership_holds(repo: Any) -> None:
    """T3: W_T's run id sorts BELOW W_S and a run in its own inventory: membership decides."""
    binding, reh, hr, m, u_sha = _wt_fixture(repo)
    old = hr / f"{WIT_T_ID}.json"
    low = "RUN-20200101T000000Z-aaaaaaa2"
    (hr / f"{low}.json").write_text(json.dumps(wt_record(repo["T"], low)))
    (hr / f"{WIT_P_ID}.json").write_text(json.dumps(wp_record(repo["T"], low)))
    old.unlink()
    repo["mp"].setattr(sys.modules[__name__], "WIT_T_ID", low)
    sw = C.seal_witness(binding, reh, hr, repo["T"])
    assert sw["run_id"] == low and "before" in sw["id_order_note"]


def test_seal_manifest_is_invariant_under_extra_records(repo: Any) -> None:
    """T4 (P2) and V9 (supersedes addendum 2 (d)): a materialized LAUNCHED C3-argv record outside
    every inventory is refused at ANY sha (R, S, T, U, a later sha, an unsigned sha)."""
    binding, reh, hr, m, u_sha = _wt_fixture(repo)
    gen, t_sha = repo["gen"], repo["T"]
    assert C.seal_problem(m, u_sha, generated=gen, host_records=hr) is None
    for sha in (repo["R"], repo["S"], t_sha, u_sha, "9" * 40, None):
        _late(repo, hr, "RUN-zzzzzy-extra", sha)
        why = C.seal_problem(m, u_sha, generated=gen, host_records=hr)
        assert why is not None and LATE_MSG + " (RUN-zzzzzy-extra)" in why
        (hr / "RUN-zzzzzy-extra.json").unlink()
    _STATE["wt_mut"] = _STATE["wp_mut"] = None
    repo["mp"].setattr(C, "lv_inventory", stub_inventory)
    assert C.seal_problem(m, u_sha, generated=gen, host_records=hr) is None


def test_seal_problem_is_isolated_from_the_archive(repo: Any) -> None:
    """T5 (archive isolation): ``seal_problem`` reads only the materialized records and the
    committed tree; a raising archive reader or an unmaterialized late run changes nothing."""
    binding, reh, hr, m, u_sha = _wt_fixture(repo)
    gen = repo["gen"]
    hrr = C.D._host_modules()[1]

    def boom(*a: Any, **k: Any) -> Any:
        raise AssertionError("the archive must not be read")

    repo["mp"].setattr(hrr, "host_runs_root", boom)
    repo["mp"].setattr(hrr, "load_signed_run_record", boom)
    repo["mp"].setattr(hrr, "HOST_RUNS_ROOT", Path("/nonexistent-archive-v3009"))
    assert C.seal_problem(m, u_sha, generated=gen, host_records=hr) is None


def test_seal_witness_incomplete_inventory_entry_is_refused(repo: Any) -> None:
    """T6 (W_T side; the W_S side: test_witness_refuses_late_failed_attempt_and_unlisted_runs)."""
    binding, reh, hr, m, u_sha = _wt_fixture(repo)
    unit_id = next(iter(_STATE["wt_inv"]))
    _STATE["wt_mut"] = lambda inv: inv.update(
        {unit_id: None}
    )  # a run directory without record.json
    with pytest.raises(C._Problem, match=f"materialize_host_run_records: {unit_id}"):
        C.seal_witness(binding, reh, hr, repo["T"])
    _STATE["wt_mut"] = None
    assert C.seal_witness(binding, reh, hr, repo["T"])["run_id"] == WIT_T_ID


def test_seal_witness_inventory_must_list_exactly_the_campaign(repo: Any) -> None:
    binding, reh, hr, m, u_sha = _wt_fixture(repo)
    t_sha = repo["T"]
    unit_id = next(iter(_STATE["wt_inv"]))

    def case(mut: Any, match: str) -> None:
        _STATE["wt_mut"] = mut
        with pytest.raises(C._Problem, match=match):
            C.seal_witness(binding, reh, hr, t_sha)

    case(
        lambda inv: inv.update({"RUN-zzy-lost": _sha(b"x")}),
        "materialize_host_run_records: RUN-zzy-lost",
    )
    case(lambda inv: inv.pop(unit_id), "lacks known campaign runs")
    case(lambda inv: inv.pop(WIT_ID), "lacks known campaign runs")
    case(
        lambda inv: inv.update({unit_id: "0" * 64}),
        "differs from the seal witness inventory digest",
    )
    # a materialized C3 attempt after the campaign witness, listed by W_T
    extra = {"argv": C.expected_argv_c3({"cmd": "run", "unit": "c3-case22-B"}), "succeeded": False,
             "exit_code": 1, "timed_out": False, "duration_seconds": 1.0,
             "sha": repo["S"]}  # fmt: skip
    raw = json.dumps(extra)
    (hr / "RUN-zzza-extra.json").write_text(raw)
    amend = "a C3 attempt was launched after the campaign witness: dated amendment required"
    _drop_from_ws(repo, "RUN-zzza-extra")  # not in W_S's inventory: launched after W_S (membership)
    case(lambda inv: inv.update({"RUN-zzza-extra": _sha(raw.encode())}), amend)
    # ... and one that neither W_T nor W_P lists at all: a late record
    _STATE["wp_mut"] = lambda inv: inv.pop("RUN-zzza-extra", None)
    case(lambda inv: inv.pop("RUN-zzza-extra"), LATE_MSG)
    _STATE["wp_mut"] = None
    repo["mp"].setattr(C, "lv_inventory", stub_inventory)
    _STATE["wt_mut"] = None
    (hr / "RUN-zzza-extra.json").unlink()
    assert C.seal_witness(binding, reh, hr, t_sha)["run_id"] == WIT_T_ID


def test_seal_at_u_requires_the_seal_witness(repo: Any) -> None:
    binding, reh, hr, m, u_sha = _wt_fixture(repo)
    gen = repo["gen"]
    bad = json.loads(json.dumps(m))
    del bad["seal_witness"]
    why = C.seal_problem(bad, repo["T"], generated=gen, host_records=hr, pending=repo["pending"])
    assert why is not None and "seal_witness" in why
    bad = json.loads(json.dumps(m))
    bad["seal_witness"]["record_sha256"] = "0" * 64
    why = C.seal_problem(bad, repo["T"], generated=gen, host_records=hr, pending=repo["pending"])
    assert why is not None and "seal_witness" in why
    _STATE["no_wt"] = True
    (hr / f"{WIT_T_ID}.json").unlink()
    why = C.seal_problem(m, repo["T"], generated=gen, host_records=hr, pending=repo["pending"])
    assert why is not None and "no seal witness run" in why


def test_real_lv_inventory_exempts_only_the_witness_at_t(tmp_path: Path) -> None:
    ids = [
        "RUN-20261221T100000Z-aaaaaaaa",
        "RUN-20261221T110000Z-bbbbbbbb",
        "RUN-20261221T120000Z-cccccccc",
    ]
    t_sha = "7" * 40
    rows = [(ids[0], C.expected_argv_c3({"cmd": "rehearse"}), "1" * 40),
            (ids[1], _wit_argv(), "2" * 40), (ids[2], _wit_argv(), t_sha)]  # fmt: skip
    for rid, argv, sha in rows:
        (tmp_path / f"{rid}.json").write_text(json.dumps({"argv": argv, "sha": sha}))
    with pytest.raises(C._Problem, match="more than one terminal witness"):
        REAL_LV_INVENTORY(tmp_path, ids[0])  # without T both are campaign witnesses
    with pytest.raises(C._Problem, match="not verified"):  # with T: W_S is the source, W_T exempt
        REAL_LV_INVENTORY(tmp_path, ids[0], t_sha)


# --- W27: campaign closure declared by W_T, closure probe W_P (A-13 clarification 5, addendum 3) ---  # noqa: E501
def _put_rec(hr: Path, rid: str, rec: dict[str, Any]) -> None:
    (hr / f"{rid}.json").write_text(json.dumps(rec))


def _refusal(rid_by: str = WIT_T_ID, **over: Any) -> dict[str, Any]:
    """A refusal record declared by W_T (a launch attempt after W_T) with the C3 unit argv."""
    rec = wp_record(_STATE["T"], rid_by)
    return {**rec, "argv": _unit_argv(), **over}


def _window_case(repo: Any, hr: Path, rid: str, rec: dict[str, Any]) -> None:
    """A record launched after W_T and before W_P: not in W_T's inventory, in W_P's."""
    _put_rec(hr, rid, rec)
    _STATE["wt_mut"] = lambda inv: inv.pop(rid, None)
    _drop_from_ws(repo, rid)


def test_probe_window_unmaterialized_id_refuses_the_seal(repo: Any) -> None:
    """V1: an id in W_P's inventory without a materialized record (the Codex regression)."""
    binding, reh, hr, m, u_sha = _wt_fixture(repo)
    for val in ("a" * 64, None):
        _STATE["wp_mut"] = lambda inv, val=val: inv.update({"RUN-20261221T230009Z-dddddddd": val})
        with pytest.raises(
            C._Problem, match="materialize_host_run_records: RUN-20261221T230009Z-dddddddd"
        ):
            C.seal_witness(binding, reh, hr, repo["T"])
    _STATE["wp_mut"] = None
    assert C.seal_problem(m, u_sha, generated=repo["gen"], host_records=hr) is None


def test_probe_window_launched_c3_record_refuses(repo: Any) -> None:
    """V2 (also a launched C3 spelling of another unit, and the digest check)."""
    binding, reh, hr, m, u_sha = _wt_fixture(repo)
    rid = "RUN-20261221T230010Z-eeeeeeee"
    rec = {"argv": _unit_argv(), "succeeded": True, "exit_code": 0, "timed_out": False,
           "duration_seconds": 1.0, "sha": "9" * 40, "launched": True}  # fmt: skip
    _window_case(repo, hr, rid, rec)
    with pytest.raises(C._Problem, match=C.WINDOW_LAUNCH_MSG + r" \(" + rid):
        C.seal_witness(binding, reh, hr, repo["T"])
    _put_rec(hr, rid, {**rec, "launched": False})  # a malformed refusal: not declared by W_T
    with pytest.raises(C._Problem, match="a refusal not declared by the seal witness"):
        C.seal_witness(binding, reh, hr, repo["T"])
    _STATE["wp_mut"] = lambda inv: inv.update({rid: "0" * 64})
    with pytest.raises(C._Problem, match="differs from the closure probe inventory digest"):
        C.seal_witness(binding, reh, hr, repo["T"])


def test_probe_window_refusals_and_other_runs_are_disclosed(repo: Any) -> None:
    """V3: a refusal declared by W_T in the window is accepted and disclosed; a non-C3-prefix run
    is listed; a materialized refusal is never a late C3 record, a witness or a campaign run."""
    binding, reh, hr, m, u_sha = _wt_fixture(repo)
    _STATE["T"] = repo["T"]
    r1, r2 = "RUN-20261221T230011Z-11111111", "RUN-20261221T230012Z-22222222"
    _put_rec(hr, r1, _refusal())
    _put_rec(hr, r2, {"argv": ["python", "other.py"], "succeeded": True, "exit_code": 0,
                      "timed_out": False, "sha": "9" * 40, "launched": True,
                      "task_id": "V3-009"})  # fmt: skip
    _STATE["wt_mut"] = lambda inv: (inv.pop(r1, None), inv.pop(r2, None))
    _drop_from_ws(repo, r1, r2)
    log: list[str] = []
    sw = C.seal_witness(binding, reh, hr, repo["T"], None, log)
    assert sw["refused_after_closure"] == [r1] and sw["window_other_runs"] == [r2]
    assert (
        log == sorted([r1, WIT_P_ID]) and sw["run_id"] == WIT_T_ID
    )  # disclosure lists every refusal
    kinds = C._c3_argv_kinds()
    assert not C._is_c3_rec(_refusal(), kinds) and not C._is_witness_rec(wp_record("t"), kinds)
    assert C._is_witness_rec(wt_record("t"), kinds)  # V10: only the launched record is a witness


def test_seal_witness_requires_the_declared_closure(repo: Any) -> None:
    """V4: W_T without a closure, with a wrong prefix / shas / declarer, an unpublished or warned
    registry entry, a published file that differs, or a runner below V3-INFRA-010 refuses."""
    binding, reh, hr, m, u_sha = _wt_fixture(repo)
    t_sha = repo["T"]
    good = wt_record(t_sha)
    clo = good["closure"]
    cases: list[tuple[dict[str, Any], str]] = [
        ({"closure": None}, "does not carry the expected closure"),
        ({"closure": {**clo, "argv_prefixes": [[C.D.HOST_PYTHON, "other.py"]]}}, "does not carry the expected closure"),  # noqa: E501
        ({"closure": {**clo, "argv_prefixes": [list(PREFIX), ["a", "b"]]}}, "does not carry the expected closure"),  # noqa: E501
        ({"closure": {**clo, "shas": ["a" * 40]}}, "does not carry the expected closure"),
        ({"closure": {**clo, "declared_by": WIT_P_ID}}, "does not carry the expected closure"),
        ({"closure_registry_entry": {**good["closure_registry_entry"], "status": "indeterminate"}}, "not published"),  # noqa: E501
        ({"closure_registry_warning": "w"}, "not published"),
        ({"closure_registry_entry": None}, "not published"),
        ({"runner_checkout_sha": "d" * 40}, "V3-INFRA-010 merge"),
        ({"runner_checkout_sha": "short"}, "V3-INFRA-010 merge"),
        ({"runner_checkout_sha": None}, "V3-INFRA-010 merge"),
        ({"runner_checkout_dirty": True}, "runner checkout was dirty"),
        ({"runner_checkout_dirty": None}, "runner checkout was dirty"),
        ({"launched": None}, "not a launched run"),
        ({"succeeded": False}, "did not succeed"),
    ]  # fmt: skip
    for over, match in cases:
        _put_rec(hr, WIT_T_ID, {**good, **over})
        with pytest.raises(C._Problem, match=match):
            C.seal_witness(binding, reh, hr, t_sha)
    _put_rec(hr, WIT_T_ID, good)
    pub = repo["gen"] / WIT_T_ID
    pub.mkdir()
    (pub / C.CLOSURE_NAME).write_text("tampered")  # the published copy differs from file_sha256
    with pytest.raises(C._Problem, match="differs from closure.file_sha256"):
        C.seal_witness(binding, reh, hr, t_sha, generated=repo["gen"])
    (pub / C.CLOSURE_NAME).write_text("x")
    good["closure"] = {**clo, "file_sha256": _sha(b"x")}
    _put_rec(hr, WIT_T_ID, good)
    got = C.seal_witness(binding, reh, hr, t_sha, generated=repo["gen"])
    assert got["closure_file_sha256"] == _sha(b"x")
    # a refusal record (launched false) is never selected as W_T
    _put_rec(hr, WIT_T_ID, {**good, "launched": False})
    with pytest.raises(C._Problem, match="no seal witness run"):
        C.seal_witness(binding, reh, hr, t_sha)


def test_closure_probe_is_required_and_must_be_refused_by_w_t(repo: Any) -> None:
    """V5 and V6: W_P absent, not refused, at another sha, doubled, mismatched or from a bad runner."""  # noqa: E501
    binding, reh, hr, m, u_sha = _wt_fixture(repo)
    t_sha = repo["T"]
    path = hr / f"{WIT_P_ID}.json"
    good = wp_record(t_sha)
    _STATE["no_wp"] = True
    path.unlink()
    with pytest.raises(C._Problem, match="no closure probe"):  # V6
        C.seal_witness(binding, reh, hr, t_sha)
    block = good["refused_by_closure"]
    cases: list[tuple[dict[str, Any], str]] = [
        ({"sha": "0" * 40}, "not at T"),
        ({"launched": True, "succeeded": True, "exit_code": 0}, "more than one seal witness run at T"),  # V5  # noqa: E501
        ({"refused_by_closure": None}, "not a closure refusal record"),
        ({"succeeded": True}, "not a closure refusal record"),
        ({"refused_by_closure": {**block, "declared_by": "RUN-20261221T230099Z-99999999"}}, "was refused by"),  # noqa: E501
        ({"refused_by_closure": {**block, "matched_prefix": [C.D.HOST_PYTHON, "x.py"]}}, "matched prefix"),  # noqa: E501
        ({"refused_by_closure": {**block, "registry_entry_sha256": "abc"}}, "registry_entry_sha256"),  # noqa: E501
        ({"refused_by_closure": {**block, "registry_entry_sha256": "1" * 64}}, "other than the seal witness"),  # noqa: E501
        ({"runner_checkout_sha": "d" * 40}, "V3-INFRA-010 merge"),
        ({"runner_checkout_dirty": True}, "runner checkout was dirty"),
    ]  # fmt: skip
    for over, match in cases:
        _put_rec(hr, WIT_P_ID, {**good, **over})
        with pytest.raises(C._Problem, match=match):
            C.seal_witness(binding, reh, hr, t_sha)
    _put_rec(hr, WIT_P_ID, good)  # two probes at T
    _put_rec(
        hr, "RUN-20261221T230020Z-99999999", {**good, "run_id": "RUN-20261221T230020Z-99999999"}
    )
    _STATE["wt_mut"] = lambda inv: inv.pop("RUN-20261221T230020Z-99999999", None)  # after W_T
    with pytest.raises(C._Problem, match="more than one closure probe"):
        C.seal_witness(binding, reh, hr, t_sha)
    (hr / "RUN-20261221T230020Z-99999999.json").unlink()
    _STATE["wt_mut"] = None
    _STATE["wp_mut"] = lambda inv: inv.pop(WIT_T_ID)  # W_P's inventory must list W_T
    with pytest.raises(C._Problem, match="does not list the seal witness"):
        C.seal_witness(binding, reh, hr, t_sha)


def test_refusal_after_u_does_not_change_verify(repo: Any) -> None:
    """V8: a materialized refusal declared by W_T after U is disclosure only (``seal --verify``
    is unchanged; its disclosure line lists it)."""
    binding, reh, hr, m, u_sha = _wt_fixture(repo)
    _STATE["T"] = repo["T"]
    gen = repo["gen"]
    late = "RUN-20261221T231000Z-aaaaaaaa"
    _put_rec(hr, late, _refusal())  # not in any inventory
    _STATE["wt_mut"] = lambda inv: inv.pop(late, None)
    _STATE["wp_mut"] = lambda inv: inv.pop(late, None)
    _drop_from_ws(repo, late)
    assert C.seal_problem(m, u_sha, generated=gen, host_records=hr) is None
    assert C.seal_witness(binding, reh, hr, repo["T"], u_sha, []) == m["seal_witness"]
    assert C.refused_after_closure(repo["T"], u_sha, hr) == sorted([late, WIT_P_ID])
    assert C.cmd_seal_verify(gen, hr) == 0


def test_unplanned_prefix_spelling_is_a_bypass(repo: Any) -> None:
    """The closure covers every argv beginning with the prefix: a launched record with a non-planned
    spelling (the witness argv with a duplicated option) refuses outside the inventories (LATE_MSG)
    and inside W_P's window (WINDOW_LAUNCH_MSG); a non-prefix run still lands in window_other_runs."""  # noqa: E501
    binding, reh, hr, m, u_sha = _wt_fixture(repo)
    t_sha = repo["T"]
    rid = "RUN-20261221T230030Z-33333333"
    argv = [*C.expected_argv_c3({"cmd": "witness"}), "--x", "--x"]
    assert tuple(argv) not in C._c3_argv_kinds()
    rec = {"argv": argv, "succeeded": True, "exit_code": 0, "timed_out": False,
           "duration_seconds": 1.0, "sha": "9" * 40, "launched": True}  # fmt: skip
    _late(repo, hr, rid, "9" * 40, argv)  # outside W_T's and W_P's inventories
    with pytest.raises(C._Problem, match=LATE_MSG + r" \(" + rid):
        C.seal_witness(binding, reh, hr, t_sha)
    assert C.seal_problem(m, u_sha, generated=repo["gen"], host_records=hr) is not None
    _STATE["wp_mut"] = None  # inside W_P's window
    with pytest.raises(C._Problem, match=C.WINDOW_LAUNCH_MSG + r" \(" + rid):
        C.seal_witness(binding, reh, hr, t_sha)
    _put_rec(hr, rid, {**rec, "argv": ["python", "other.py"]})  # not a prefix match: other run
    sw = C.seal_witness(binding, reh, hr, t_sha)
    assert sw["window_other_runs"] == [rid] and sw["refused_after_closure"] == []


def test_prefix_records_inside_w_t_inventory_must_be_bound(repo: Any) -> None:
    """An in-W_T-inventory launched prefix record with an alternate spelling or a refusal refuses;
    a bound planned unit passes."""
    binding, reh, hr, m, u_sha = _wt_fixture(repo)
    _STATE["T"] = repo["T"]
    t_sha = repo["T"]
    rid = "RUN-20261221T230040Z-44444444"
    dup = [*_unit_argv(), "--unit", "c3-case22-B"]
    rec = {"argv": dup, "succeeded": True, "exit_code": 0, "timed_out": False,
           "duration_seconds": 1.0, "sha": repo["S"], "launched": True}  # fmt: skip
    msg = "a campaign-3 prefix record in the seal witness inventory is not a bound campaign record"
    _put_rec(hr, rid, rec)  # listed by W_T (and W_P): the stub lists every materialized file
    _drop_from_ws(repo, rid)  # launched after W_S
    with pytest.raises(C._Problem, match=msg + ": " + rid):
        C.seal_witness(binding, reh, hr, t_sha)
    assert C.seal_problem(m, u_sha, generated=repo["gen"], host_records=hr) is not None
    _put_rec(hr, rid, {**rec, "argv": ["python", C.SELF_REL, "bogus"]})
    with pytest.raises(C._Problem, match=msg):
        C.seal_witness(binding, reh, hr, t_sha)
    _put_rec(hr, rid, _refusal())  # a refusal inside W_T's own inventory cannot occur
    with pytest.raises(C._Problem, match="a refusal declared by W_T inside W_T's own inventory"):
        C.seal_witness(binding, reh, hr, t_sha)
    (hr / f"{rid}.json").unlink()
    assert C.seal_witness(binding, reh, hr, t_sha)["run_id"] == WIT_T_ID  # bound units pass
    assert C.seal_problem(m, u_sha, generated=repo["gen"], host_records=hr) is None


# --- A-13 clarification 7: the void first rehearsal run -----------------------------------------
VOID_ID = C.REHEARSAL_VOID_RUNS[0]
VOID_IDS = C.REHEARSAL_VOID_RUNS


def _void_rec(_rid: str = VOID_ID, **over: Any) -> dict[str, Any]:
    rec = {"argv": C.expected_argv_c3({"cmd": "rehearse"}), "launched": True, "succeeded": False,
           "exit_code": 1, "timed_out": False, "duration_seconds": 0.96, "stdout": "",
           "stdout_total_chars": 0, "stdout_truncated": False, "stderr_truncated": False,
           "output_manifest_sha256": None, "output_publication_error": None,
           "output_paths": ["validation/generated/x", "benchmarks/generated/x"],
           "sha": C.REHEARSAL_VOID_SHA[_rid], "sha_after": C.REHEARSAL_VOID_SHA[_rid],
           "committed_state_unchanged": True}  # fmt: skip
    rec.update(over)
    return rec


def _pin(monkeypatch: pytest.MonkeyPatch, rec: dict[str, Any], rid: str = VOID_ID) -> bytes:
    """Pin the sha256 of a synthetic void record (the real pin is for the real signed bytes)."""
    raw = json.dumps(rec).encode()
    monkeypatch.setitem(C.REHEARSAL_VOID_RECORD_SHA256, rid, _sha(raw))
    return raw


@pytest.mark.parametrize("VOID_ID", VOID_IDS)
def test_void_rehearsal_real_record_is_accepted(VOID_ID: str) -> None:
    real = ROOT / ".ionmc-cache" / "host-run-records" / f"{VOID_ID}.json"
    if not real.is_file():
        pytest.skip("void host record not materialized")
    raw = real.read_bytes()
    rec = json.loads(raw)
    assert C.void_rehearsal_problem(VOID_ID, rec, raw) is None
    assert C.void_rehearsal_problem(VOID_ID, rec, raw + b" ") is not None  # byte-altered copy
    assert C.void_rehearsal_problem("RUN-other", rec, raw) is not None
    for key, val in (
        ("stdout", "x"),
        ("exit_code", 0),
        ("launched", False),
        ("succeeded", True),
        ("timed_out", True),
        ("stdout_total_chars", 3),
        ("stdout_truncated", True),
        ("stderr_truncated", True),
        ("output_manifest_sha256", "a" * 64),
        ("output_publication_error", "e"),
        ("sha", "0" * 40),
        ("sha_after", "0" * 40),
        ("committed_state_unchanged", False),
        ("argv", ["python", "x.py"]),
    ):
        assert C.void_rehearsal_problem(VOID_ID, {**rec, key: val}, raw) is not None, (
            key
        )  # sha ok, field altered


def test_void_rehearsal_pins_cover_both_runs() -> None:
    assert len(VOID_IDS) == 2
    assert set(C.REHEARSAL_VOID_SHA) == set(C.REHEARSAL_VOID_RECORD_SHA256) == set(VOID_IDS)


@pytest.mark.parametrize("VOID_ID", VOID_IDS)
def test_void_rehearsal_problem_refuses_every_deviation(
    monkeypatch: pytest.MonkeyPatch, VOID_ID: str
) -> None:
    good = _void_rec(VOID_ID)
    raw = _pin(monkeypatch, good, VOID_ID)
    other = next(i for i in VOID_IDS if i != VOID_ID)
    assert C.void_rehearsal_problem(VOID_ID, _void_rec(other), raw) is not None  # other run's sha
    assert C.void_rehearsal_problem(VOID_ID, good, raw) is None  # output_paths non-empty is fine
    assert C.void_rehearsal_problem("RUN-other", good, raw) is not None
    assert C.void_rehearsal_problem(VOID_ID, good, raw + b" ") is not None
    for over in ({"stdout": "x"}, {"exit_code": 0}, {"exit_code": True}, {"launched": False},
                 {"argv": ["python", "x.py"]}, {"output_manifest_sha256": "a" * 64},
                 {"sha": "0" * 40}, {"timed_out": True}, {"stdout_truncated": True}):  # fmt: skip
        assert C.void_rehearsal_problem(VOID_ID, {**good, **over}, raw) is not None, over


def test_main_puts_root_src_first_on_sys_path(monkeypatch: pytest.MonkeyPatch) -> None:
    src = str(ROOT / "src")
    monkeypatch.setattr(sys, "path", ["a", src, "b"])
    with pytest.raises(SystemExit) as exc:
        C.main(["seeds", "--bind"])  # refuses at argument validation, after the path fix
    assert exc.value.code == 2 and sys.path[0] == src and sys.path.count(src) == 1


def test_seal_classifies_the_void_run_and_refuses_a_second_attempt(
    repo: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    binding, reh, hrec, hr = _lv_fixture(repo)
    reh_argv = C.expected_argv_c3({"cmd": "rehearse"})

    def run(mutate: Any, match: str | None) -> Any:
        inv = _window(binding, reh, hr)
        mutate(inv)
        _with_inv(repo, inv)
        if match is None:
            return C.lv_accounting(binding, reh, hrec, hr)
        with pytest.raises(C._Problem, match=match):
            C.lv_accounting(binding, reh, hrec, hr)
        return None

    base = run(lambda inv: None, None)

    def add_void(inv: dict[str, Any], **over: Any) -> None:
        rec = {k: v for k, v in _void_rec(duration_seconds=7.0, **over).items() if k != "argv"}
        _add_run(inv, VOID_ID, reh_argv, **rec)
        monkeypatch.setitem(C.REHEARSAL_VOID_RECORD_SHA256, VOID_ID, inv["inventory"][VOID_ID])

    lv = run(add_void, None)
    assert lv["classified"]["rehearsal_void"] == 1 and lv["classified"]["rehearsal"] == 1
    assert lv["inventory_total_runs"] == base["inventory_total_runs"] + 1
    assert lv["total_seconds"] == pytest.approx(base["total_seconds"] + 7.0)
    assert VOID_ID in [x["run_id"] for x in lv["extra_runs"]]
    assert VOID_ID not in [r["run_id"] for r in lv["runs"]]
    seeds = "a rehearsal attempt other than the bound run exists"
    run(lambda inv: (add_void(inv), _add_run(inv, "RUN-zz-reh2", reh_argv)), seeds)
    run(lambda inv: add_void(inv, stdout="CONS-5 ..."), seeds)
    run(lambda inv: _add_run(inv, "RUN-aa-rehfail", reh_argv, succeeded=False, exit_code=1), seeds)


def test_void_run_is_listed_in_the_rehearsal_record_and_recomputes(bindw: Any) -> None:
    raw = _pin(bindw["mp"], _void_rec())
    (bindw["hr"] / f"{VOID_ID}.json").write_bytes(raw)
    assert C.cmd_rehearse_bind(bindw["gen"], bindw["hr"]) == 0
    rec = json.loads(bindw["out"].read_text())
    assert rec["void_rehearsal_runs"] == [VOID_ID] and rec["run_id"] == "RUN-1"
    again = json.loads(C._dump_rehearsal(C.compute_rehearsal_record(bindw["gen"], bindw["hr"])))
    assert C._first_diff(again, rec) is None
    (
        bindw["hr"] / f"{VOID_ID}.json"
    ).unlink()  # computed, not post-hoc: the record differs without it
    gone = json.loads(C._dump_rehearsal(C.compute_rehearsal_record(bindw["gen"], bindw["hr"])))
    assert gone["void_rehearsal_runs"] == [] and C._first_diff(gone, rec) is not None
    (bindw["hr"] / f"{VOID_ID}.json").write_bytes(raw + b" ")  # bytes differ from the pin
    with pytest.raises(SystemExit):
        C.compute_rehearsal_record(bindw["gen"], bindw["hr"])


# --- A-13 clarification 9: bounded-memory `seal --bind`, the S -> P rule, the P-based seal ----
import itertools  # noqa: E402
import weakref  # noqa: E402
from importlib.machinery import SourceFileLoader  # noqa: E402

SNAP = HERE / "data" / "v3009_c3_at_87b9f250.py.txt"
SNAP_SHA = "20a44ec4224fef7910ff14c450a3e7ff6874c35cb1f36c541d672eb35bd835e6"
GIB = C.MEM.GIB


def test_rules_are_pinned_to_the_plan_paragraph_and_the_s_script_snapshot() -> None:
    para = next(ln for ln in PLAN.read_text(encoding="utf-8").splitlines()
                if ln.startswith("**[2026-12-23, A-13 clarification 9"))  # fmt: skip
    assert C.POSTPROC_RULE in para and C.ALLOWED_DIFF_RULE in para
    assert C.SEAL_PEAK_BUDGET == 20 * GIB and C.SEAL_RLIMIT_AS == 24 * GIB
    assert hashlib.sha256(SNAP.read_bytes()).hexdigest() == SNAP_SHA
    assert SNAP_SHA[:8] in C.POSTPROC_RULE


def load_s_module(mp: pytest.MonkeyPatch) -> Any:
    """The byte copy of the S script as a module; the stubs of ``install_stubs`` are mirrored."""
    assert hashlib.sha256(SNAP.read_bytes()).hexdigest() == SNAP_SHA
    name = "v3009_c3_S"
    loader = SourceFileLoader(name, str(SNAP))
    spec = importlib.util.spec_from_loader(name, loader)
    assert spec is not None
    mod = importlib.util.module_from_spec(spec)
    loader.exec_module(mod)
    return mod


def mirror(smod: Any, mp: pytest.MonkeyPatch) -> None:
    names = ("ROOT", "C3_SRC_TREE", "rehearsal_validate_c3", "compute_rehearsal_record",
             "c3_combine", "unit_summary", "_collect_parhist_nodes")  # fmt: skip
    for nm in names:
        mp.setattr(smod, nm, getattr(C, nm))


def _bind_names() -> list[str]:
    return [C.BINDING_NAME, *(f"summary-{u['unit']}.json" for u in C.c3_units()),
            *(f"par-hist-{c}-{a}.json" for c in C.PARHIST_CASES
              for a in C.PARHIST_ARMS)]  # fmt: skip


def test_bounded_bind_is_byte_equal_to_the_retained_all_s_script(
    repo: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    """E1: the S script (HEAD = S) and this script (HEAD = P) write the same 35 files."""
    smod = load_s_module(repo["mp"])
    gen, hr = bound(repo)
    mirror(smod, repo["mp"])
    c3 = repo["root"] / C.C3_REL
    capsys.readouterr()
    assert smod.cmd_seal_bind(gen, hr) == 0
    out_s = capsys.readouterr().out
    names = _bind_names()
    assert len(names) == 35
    s_bytes = {n: (c3 / n).read_bytes() for n in names}
    for n in names:
        (c3 / n).unlink()
    make_p(repo, _p_allowed)
    assert run_bind(repo, gen, hr) == 0
    out_p = capsys.readouterr().out
    assert {n: (c3 / n).read_bytes() for n in names} == s_bytes
    assert (
        out_s.split("seal --bind: wrote")[0] == out_p.split("seal --bind: wrote")[0]
    )  # the CONS-5 table


class _Tracked:
    __slots__ = ("obj", "__weakref__")


def _tracking_load(refs: list[Any], peaks: list[int]) -> Any:
    real = D.load_partial

    def load(path: Path, manifest: Any = None) -> Any:
        rec, part = real(path, manifest)
        t = _Tracked()
        t.obj = part
        gc.collect()
        refs.append(weakref.ref(t))
        peaks.append(sum(1 for r in refs if r() is not None))
        return rec, t

    return load


def test_bind_keeps_at_most_one_units_partials_alive_and_the_s_script_keeps_all(repo: Any) -> None:
    gen, hr = bound(repo)
    refs: list[Any] = []
    peaks: list[int] = []
    repo["mp"].setattr(D, "load_partial", _tracking_load(refs, peaks))
    assert run_bind(repo, gen, hr) == 0
    assert len(peaks) == 56 and max(peaks) <= 2
    smod = load_s_module(repo["mp"])
    mirror(smod, repo["mp"])
    c3 = repo["root"] / C.C3_REL
    for n in _bind_names():
        (c3 / n).unlink()
    refs.clear()
    peaks.clear()
    assert smod.cmd_seal_bind(gen, hr) == 0
    assert max(peaks) == 56  # the retained-all defect: the test discriminates


def test_bind_stops_when_the_peak_exceeds_the_budget(
    repo: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    gen, hr = bound(repo)
    k = 3
    calls = itertools.count()

    def status(
        text: str | None = None,
    ) -> dict[str, int]:  # preflight, phase 1, then one call per unit
        hwm = 21 * GIB if next(calls) >= 1 + k else GIB
        return {"VmRSS": GIB, "VmHWM": hwm, "VmSize": 2 * GIB, "VmPeak": 2 * GIB}

    repo["mp"].setattr(C.MEM, "read_status", status)
    capsys.readouterr()
    refused(repo, gen, hr)
    err = capsys.readouterr().err
    assert f"[seal-bind {k:02d}/28]" in err and f"[seal-bind {k + 1:02d}/28]" not in err
    assert "memory:" in err and "nothing written" in err


def test_bind_memory_error_is_a_refusal(repo: Any, capsys: pytest.CaptureFixture[str]) -> None:
    gen, hr, argv_of = evidence_tree(repo)
    install_stubs(repo, argv_of)
    inner, n = C.c3_combine, itertools.count(1)

    def boom(parts: Any, mode: str, **kw: Any) -> Any:
        if next(n) == 3:
            raise MemoryError("synthetic")
        return inner(parts, mode, **kw)

    repo["mp"].setattr(C, "c3_combine", boom)
    capsys.readouterr()
    refused(repo, gen, hr)
    assert "memory: MemoryError" in capsys.readouterr().err


def test_bind_refuses_when_too_little_memory_is_available(repo: Any, capsys: Any) -> None:
    gen, hr = bound(repo)
    repo["mp"].setattr(C.MEM, "mem_available", lambda text=None: 23 * GIB)
    refused(repo, gen, hr)
    assert "MemAvailable" in capsys.readouterr().err
    repo["mp"].setattr(
        C.MEM, "read_status", lambda text=None: (_ for _ in ()).throw(OSError("no /proc"))
    )
    refused(repo, gen, hr)  # the budget cannot be enforced


def test_deferred_summary_refusal_never_masks_a_stop(repo: Any) -> None:
    gen, hr, argv_of = evidence_tree(repo)
    install_stubs(repo, argv_of, bad_unit="c3-case24-K")

    def summary(u: Any, *a: Any, **k: Any) -> Any:
        if u["unit"] == "c3-att-C":
            raise SystemExit("refused: synthetic summary refusal")
        return fake_summary(u, *a, **k)

    repo["mp"].setattr(C, "unit_summary", summary)
    assert run_bind(repo, gen, hr) == C.EXIT_STOP
    assert (repo["root"] / C.C3_REL / C.SEAL_STOP_NAME).is_file()
    assert not c3files(repo, "summary-*.json")
    (repo["root"] / C.C3_REL / C.SEAL_STOP_NAME).unlink()
    repo["mp"].setattr(
        C, "c3_combine", stub_combine()
    )  # no STOP now: the deferred refusal is raised
    refused(repo, gen, hr)


def test_probe_unit_writes_nothing_and_prints_memory_only(
    repo: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    gen, hr = bound(repo)
    before = git(repo["root"], "status", "--porcelain")
    capsys.readouterr()
    assert C.main(["seal", "--bind", "--probe-unit", "c3-case24-B", "--generated", str(gen),
                   "--host-records", str(hr)]) == 0  # fmt: skip
    cap = capsys.readouterr()
    text = (cap.out + cap.err).lower()
    assert "probe ok" in text and "[seal-bind 1/1] c3-case24-b" in text
    for word in ("within bounds", "within_bounds", "violation", "r80", "hist_per_s", "counters"):
        assert word not in text, word
    assert git(repo["root"], "status", "--porcelain") == before
    assert (
        not c3files(repo, "summary-*.json")
        and not (repo["root"] / C.C3_REL / C.BINDING_NAME).exists()
    )


def test_seal_commands_refuse_low_memory_and_memory_errors(repo: Any, capsys: Any) -> None:
    gen, hr = sealed_repo(repo)
    repo["mp"].setattr(C.MEM, "mem_available", lambda text=None: GIB)
    with pytest.raises(SystemExit) as exc:
        seal_cmd(repo, gen, hr)
    assert exc.value.code == 2 and "MemAvailable" in capsys.readouterr().err
    repo["mp"].setattr(C.MEM, "mem_available", lambda text=None: 64 * GIB)

    def boom(*a: Any, **k: Any) -> Any:
        raise MemoryError("synthetic")

    real = C.rebuild_unit_summary
    repo["mp"].setattr(C, "rebuild_unit_summary", boom)
    with pytest.raises(SystemExit) as exc:
        seal_cmd(repo, gen, hr)
    assert exc.value.code == 2 and "memory: MemoryError" in capsys.readouterr().err
    repo["mp"].setattr(C, "rebuild_unit_summary", real)
    capsys.readouterr()
    assert seal_cmd(repo, gen, hr) == 0
    assert "[seal-rebuild 34/34]" in capsys.readouterr().err


def test_seal_with_a_postprocessing_commit_records_p_only_in_the_manifest(repo: Any) -> None:
    (
        gen,
        hr,
    ) = sealed_repo(repo, post=_p_allowed)
    assert seal_cmd(repo, gen, hr) == 0
    c3 = repo["root"] / C.C3_REL
    m = json.loads((c3 / C.SEAL_MANIFEST_NAME).read_text())
    assert m["evidence_sha"] == repo["S"] and m["postprocessing_sha"] == repo["P"] != repo["S"]
    assert m["bind_sha"] == repo["T"] and m["postprocessing_rule"] == C.POSTPROC_RULE
    assert m["postprocessing_script_sha256"] == _sha(
        (SELF_PLACEHOLDER + "# postprocessing edit\n").encode()
    )
    assert (
        m["plan_sha256_at_S"] == repo["plan_sha"] != m["plan_sha256_at_P"] == m["plan_sha256_at_T"]
    )
    binding = json.loads((c3 / C.BINDING_NAME).read_text())
    assert binding["code_sha"] == repo["S"] and binding["plan_sha256"] == m["plan_sha256_at_S"]
    assert "postprocessing_sha" not in binding
    u_sha = commit(repo["root"], "U")
    assert C.seal_problem(m, u_sha, generated=gen, host_records=hr) is None
    assert C.cmd_seal_verify(gen, hr) == 0


def test_seal_refuses_a_bind_commit_with_two_parents(repo: Any, capsys: Any) -> None:
    gen, hr = bound(repo)
    assert run_bind(repo, gen, hr) == 0
    root = repo["root"]
    git(root, "add", "-A")
    tree = git(root, "write-tree")
    other = git(root, "commit-tree", "-m", "side", "-p", repo["S"], f"{repo['S']}^{{tree}}")
    t = git(root, "commit-tree", "-m", "T", "-p", repo["S"], "-p", other, tree)
    git(root, "reset", "-q", "--soft", t)
    _STATE["T"] = t
    with pytest.raises(SystemExit) as exc:
        seal_cmd(repo, gen, hr)
    assert exc.value.code == 2 and "exactly one parent" in capsys.readouterr().err


def test_seal_refuses_a_forbidden_s_to_p_diff_that_bind_never_saw(repo: Any, capsys: Any) -> None:
    gen, hr = bound(repo)
    assert run_bind(repo, gen, hr) == 0  # at S
    root = repo["root"]
    _put(root, "validation/scripts/y.py", "y = 2\n")
    git(root, "add", "validation/scripts/y.py")
    git(root, "commit", "-q", "-m", "P with a forbidden path")
    repo["T"] = commit(root, "T")
    _STATE["T"] = repo["T"]
    with pytest.raises(SystemExit) as exc:
        seal_cmd(repo, gen, hr)
    assert exc.value.code == 2 and "S -> P" in capsys.readouterr().err


def test_host_gates_keep_r_to_head_and_the_seal_side_evaluates_at_s(repo: Any, capsys: Any) -> None:
    hrd = repo["tmp"] / "hr"
    hrd.mkdir()
    ident = {"code_sha": repo["S"], "src_ionmc_tree": repo["tree"]}
    make_p(repo, _p_allowed)
    assert C._repo_code_ok(repo["R"]) is False  # the host rule R..HEAD sees SELF_REL modified
    with pytest.raises(SystemExit) as exc:
        C.require_rehearsal_pass(ident, None, None, hrd)
    assert exc.value.code == 2 and "differ between the rehearsed commit" in capsys.readouterr().err
    doc, _sha_reh = C.require_rehearsal_pass(ident, None, None, hrd, evidence_sha=repo["S"])
    assert doc["verdict"] == "PASS" and C._repo_code_ok(repo["R"], repo["S"]) is True
    _put(repo["root"], "validation/scripts/y.py", "y = 3\n")  # an R..S script diff
    s2 = commit(repo["root"], "S2 with a script change")
    assert C._repo_code_ok(repo["R"], s2) is False
    with pytest.raises(SystemExit) as exc:
        C.require_rehearsal_pass(ident, None, None, hrd, evidence_sha=s2)
    assert exc.value.code == 2 and "R..S code" in capsys.readouterr().err


def test_bind_unit_equals_the_explicit_composition_on_the_real_engine_path(
    patched: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """E2: ``_bind_unit``'s summary text is ``_dump(unit_summary(c3_combine -> cons5_table))``."""
    s_sha, rid = "5" * 40, "RUN-e2"
    d = tmp_path / "generated" / rid / "v3009" / C.GENERATED_SUBDIR["evidence"]
    for rec, part in patched["parts"]:
        r = copy.deepcopy(rec)
        r.update(mode="evidence", dirty=False, code_sha=s_sha)
        D.write_partial(r, part, False, d)
    real = C.unit_summary
    monkeypatch.setattr(
        C, "unit_summary", lambda u, comb, sh, rid_, hs, row: real(u, comb, sh, rid_, hs, row, b=2)
    )
    sub = C.GENERATED_SUBDIR["evidence"]
    files = {f"validation/generated/v3009/{sub}/{f.name}": _sha(f.read_bytes())
             for f in d.iterdir()}  # fmt: skip
    monkeypatch.setattr(D, "verify_host_run", lambda *a, **k: (files, "h" * 64))
    u = C.unit_by_name(UNIT)
    jsha = tuple(_sha((d / f"{UNIT}-s{sh}.json").read_bytes()) for sh in (0, 1))
    eff = patched["parts"][0][0]["eff_digest"]
    reh = {"units": {UNIT: {"eff_digest": eff}}}
    ub = C._bind_unit(u, rid, tmp_path / "generated", tmp_path, reh, s_sha, {}, "h" * 64, jsha)
    loaded = [D.load_partial(d / f"{UNIT}-s{sh}.json") for sh in (0, 1)]
    comb = C.c3_combine(loaded, "evidence", run_ids={0: rid, 1: rid})
    row = C.cons5_table({UNIT: comb})[UNIT]
    want = C._dump(
        real(
            u,
            comb,
            [(r, j) for (r, _), j in zip(loaded, jsha, strict=True)],
            rid,
            "h" * 64,
            row,
            b=2,
        )
    )
    assert ub.deferred is None and ub.summary_text == want and ub.row == row
    assert ub.n == comb["meta"]["n"] and ub.rec_sha == jsha and ub.host_sha == "h" * 64


# --- Codex REVIEW-ee1ff083: bounded rehearsal recomputation, monitored seal check / verify -------
def test_rehearsal_recompute_keeps_at_most_one_units_partials_and_equals_the_s_script(
    bindw: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    """compute_rehearsal_record (real, not stubbed) releases each unit's partials; the record is
    byte-equal to the one the retained-all S script computes on the same tree."""
    refs: list[Any] = []
    peaks: list[int] = []
    bindw["mp"].setattr(D, "load_partial", _tracking_load(refs, peaks))
    capsys.readouterr()
    rec = C.compute_rehearsal_record(bindw["gen"], bindw["hr"])
    err = capsys.readouterr().err
    assert len(peaks) == 56 and max(peaks) <= 2
    assert "[rehearsal-recompute 28/28]" in err and "[rehearsal-recompute 01/28]" in err
    smod = load_s_module(bindw["mp"])
    for nm in ("ROOT", "C3_SRC_TREE", "c3_combine", "_verify_run_record", "_git_ok"):
        bindw["mp"].setattr(smod, nm, getattr(C, nm))
    refs.clear()
    peaks.clear()
    rec_s = smod.compute_rehearsal_record(bindw["gen"], bindw["hr"])
    assert max(peaks) == 56  # the retained-all defect: the test discriminates
    assert C._dump_rehearsal(rec) == smod._dump_rehearsal(rec_s)


def test_rehearse_bind_budget_exceeded_refuses_and_writes_nothing(
    bindw: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    calls = itertools.count()

    def status(text: str | None = None) -> dict[str, int]:
        hwm = 21 * GIB if next(calls) >= 3 else GIB  # preflight, then per unit
        return {"VmRSS": GIB, "VmHWM": hwm, "VmSize": 2 * GIB, "VmPeak": 2 * GIB}

    bindw["mp"].setattr(C.MEM, "read_status", status)
    bindw["mp"].setattr(C.MEM, "mem_available", lambda text=None: 64 * GIB)
    with pytest.raises(SystemExit) as exc:
        C.cmd_rehearse_bind(bindw["gen"], bindw["hr"])
    assert exc.value.code == 2
    err = capsys.readouterr().err
    assert "memory:" in err and "nothing written" in err
    assert not bindw["out"].exists()
    assert not (bindw["out"].parent / C.REHEARSAL_HOST_RECORD_NAME).exists()


def test_rehearse_bind_memory_error_refuses_and_writes_nothing(bindw: Any) -> None:
    def boom(*a: Any, **k: Any) -> Any:
        raise MemoryError("synthetic")

    bindw["mp"].setattr(C, "c3_combine", boom)
    with pytest.raises(SystemExit) as exc:
        C.cmd_rehearse_bind(bindw["gen"], bindw["hr"])
    assert exc.value.code == 2 and not bindw["out"].exists()


def test_seal_verify_is_monitored_and_a_budget_breach_refuses(
    repo: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    gen, hr = sealed_repo(repo)
    assert seal_cmd(repo, gen, hr) == 0
    commit(repo["root"], "U")
    capsys.readouterr()
    assert C.cmd_seal_verify(gen, hr) == 0
    lines = [ln for ln in capsys.readouterr().err.splitlines() if ln.startswith("[seal-verify ")]
    assert len(lines) == 34 and lines[0].startswith("[seal-verify 01/34]")
    assert lines[-1].startswith("[seal-verify 34/34]")
    calls = itertools.count()

    def status(text: str | None = None) -> dict[str, int]:
        hwm = 21 * GIB if next(calls) >= 1 + 5 else GIB  # preflight, then one per item
        return {"VmRSS": GIB, "VmHWM": hwm, "VmSize": 2 * GIB, "VmPeak": 2 * GIB}

    repo["mp"].setattr(C.MEM, "read_status", status)
    with pytest.raises(SystemExit) as exc:
        C.cmd_seal_verify(gen, hr)
    assert exc.value.code == 2
    err = capsys.readouterr().err
    assert "[seal-verify 05/34]" in err and "[seal-verify 06/34]" in err
    assert "[seal-verify 07/34]" not in err and "memory:" in err


def test_seal_prints_both_the_rebuild_and_the_check_progress(
    repo: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    gen, hr = sealed_repo(repo)
    capsys.readouterr()
    assert seal_cmd(repo, gen, hr) == 0
    err = capsys.readouterr().err
    assert "[seal-rebuild 34/34]" in err and "[seal-check 34/34]" in err


@pytest.mark.parametrize("doc", ["[]", '{"par_hist": null}', '{"schema": "x"}', "{not json", ""])
def test_seal_verify_refuses_a_malformed_manifest_with_exit_2(
    repo: Any, capsys: pytest.CaptureFixture[str], doc: str
) -> None:
    """REVIEW-b43f8c0a minor: a manifest that is not the expected mapping is an exit-2 refusal
    (never an uncaught AttributeError / TypeError); the monitor is sized from the planned counts."""
    gen, hr = sealed_repo(repo)
    assert seal_cmd(repo, gen, hr) == 0
    commit(repo["root"], "U")
    (repo["root"] / C.C3_REL / C.SEAL_MANIFEST_NAME).write_text(doc)
    commit(repo["root"], "U-bad")
    capsys.readouterr()
    with pytest.raises(SystemExit) as exc:
        C.cmd_seal_verify(gen, hr)
    assert exc.value.code == 2
    if doc in ("{not json", ""):  # invalid JSON: the refusal names the manifest
        assert C.SEAL_MANIFEST_NAME in capsys.readouterr().err


# --- A-13 clarification 10: the seal-time correction commit P2 (S -> P -> T -> P2 -> U) ---------
T_C10 = "8e52a05ce418a301749670906c6b6f485d6e5a50"  # the campaign-3 bind commit named by the plan
REAL_VOID_RECORDS = ROOT / ".ionmc-cache" / "host-run-records"


def make_p2(rp: Any, edit: Any, n_commits: int = 1) -> str:
    """P2 (clarification 10) on top of T: ``edit`` is a callable (run ``n_commits`` times, a commit
    each), a list of callables (one commit each) or ``None`` (P2 = T)."""
    edits = list(edit) if isinstance(edit, list | tuple) else [edit] * n_commits
    rp["P2"] = rp["T"]
    for e in edits if edit is not None else []:
        e(rp["root"])
        rp["P2"] = commit(rp["root"], "P2")
    return str(rp["P2"])


def p2_sealed(rp: Any, edit: Any, n_commits: int = 1) -> tuple[Path, Path]:
    """``seal --bind`` at P (an allowed S -> P diff), commit T, then P2 after T."""
    gen, hr = sealed_repo(rp, post=_p_allowed)
    make_p2(rp, edit, n_commits)
    return gen, hr


def _self_edit(old: str, new: str) -> Any:
    def edit(root: Path) -> None:
        text = (root / C.SELF_REL).read_text()
        assert old in text, old
        (root / C.SELF_REL).write_text(text.replace(old, new, 1))

    return edit


def _self_append(text: str) -> Any:
    def edit(root: Path) -> None:
        (root / C.SELF_REL).write_text((root / C.SELF_REL).read_text() + text)

    return edit


# (edit, changed definitions, added definitions)
P2_ACCEPTED: dict[str, Any] = {
    "p2-equals-t": (None, [], []),
    "self-modified": (_self_append("# a comment\n"), [], []),
    "c3-test-added": (
        lambda root: _put(root, "tests/ionmc/test_v3_009_c3_extra.py", "# e\n"), [], []),
    "c3-test-modified": (
        lambda root: _put(root, "tests/ionmc/test_v3_009_c3_dummy.py", "# changed\n"), [], []),
    "plan-insert": (lambda root: _plan_insert_top(root, "- 2026-12-24 (a P2 insertion)\n"), [], []),
    "allowed-def-changed": (
        _self_edit("def seal_witness():\n    return 1", "def seal_witness():\n    return 2"),
        ["seal_witness"], []),
    "new-def-and-import": (
        _self_append("import json\n\n\ndef helper_new():\n    return json.dumps(1)\n"),
        [], ["helper_new"]),
    "new-constant-with-docstring": (_self_append('NEW_C = 5\n"""A new constant."""\n'), [],
                                    ["NEW_C"]),
    "three-linear-commits": (
        [_self_append("# 1\n"), _self_append("# 2\n"), _self_append("def h3():\n    return 3\n")],
        [], ["h3"]),
}  # fmt: skip


def _rebind_at_another_commit(root: Path) -> None:
    """A branch from P that adds the seed binding again (T is not an ancestor of the new tip)."""
    t = git(root, "rev-parse", "HEAD")
    rel = f"{C.C3_REL}/{C.BINDING_NAME}"
    data = git(root, "show", f"{t}:{rel}")
    git(root, "checkout", "-q", "-b", "rebound", f"{t}^")
    _put(root, rel, data + "\n")


def _merge_side_branch(root: Path) -> None:
    base = git(root, "rev-parse", "--abbrev-ref", "HEAD")
    git(root, "checkout", "-q", "-b", "side")
    _put(root, "tests/ionmc/test_v3_009_c3_side.py", "# side\n")
    commit(root, "side")
    git(root, "checkout", "-q", base)
    git(root, "merge", "-q", "--no-ff", "-m", "merge", "side")


def _delete_then_readd_binding() -> list[Any]:
    rel = f"{C.C3_REL}/{C.BINDING_NAME}"
    keep: dict[str, str] = {}

    def delete(root: Path) -> None:
        keep["data"] = (root / rel).read_text()
        (root / rel).unlink()

    def readd(root: Path) -> None:
        _put(root, rel, keep["data"])

    return [delete, readd]


P2_REFUSED: dict[str, tuple[Any, str]] = {
    "extra-file": (lambda root: _put(root, "stray.txt", "x"), "more than the allowed paths"),
    "src": (lambda root: _put(root, "src/ionmc/x.py", "x = 2\n"), "more than the allowed paths"),
    "infrastructure": (lambda root: _put(root, "infrastructure/a.txt", "i\n"),
                       "more than the allowed paths"),
    "driver-edit": (lambda root: (root / C.DRIVER_REL).write_text(DRIVER_PLACEHOLDER + "# e\n"),
                    "more than the allowed paths"),
    "other-script": (lambda root: _put(root, "validation/scripts/y.py", "y = 2\n"),
                     "more than the allowed paths"),
    "bounded-memory-edit": (
        lambda root: _put(root, "validation/scripts/nuclear/bounded_memory.py", "# b\n"),
        "more than the allowed paths"),
    "other-test": (lambda root: _put(root, "tests/z.py", "z = 2\n"), "more than the allowed paths"),
    "non-c3-test-added": (lambda root: _put(root, "tests/ionmc/test_other.py", "# d\n"),
                          "more than the allowed paths"),
    "c3-record": (lambda root: _put(root, f"{C.C3_REL}/notes.json", "{}"),
                  "more than the allowed paths"),
    "c3-test-deleted": (lambda root: (root / "tests/ionmc/test_v3_009_c3_dummy.py").unlink(),
                        "more than the allowed paths"),
    "plan-line-deleted": (_plan_delete_first_line, "deletes plan lines"),
    "self-deleted": (lambda root: (root / C.SELF_REL).unlink(), "more than the allowed paths"),
    "second-hold-line": (
        lambda root: (root / C.PLAN_REL).write_text(
            (root / C.PLAN_REL).read_text() + MARKER.replace("2026-12-24", "2026-12-25") + "\n"),
        "hold-marker lines"),
    "a13-region-insert": (
        lambda root: _plan_insert_after(root, C.RULE_HEADER, "an inserted line\n"),
                          "a13 hash"),
    "frozen-def-changed": (
        _self_edit("def rebuild_all():\n    return 1", "def rebuild_all():\n    return 2"),
        "frozen top-level definition"),
    "constant-changed": (_self_edit("X = 1", "X = 2"), "frozen top-level definition"),
    "def-removed": (_self_edit("def rebuild_all():\n    return 1\n", ""),
                    "top-level definition of T is removed"),
    "import-removed": (_self_edit("import os\n", ""), "an import of T is removed"),
    "new-assignment-with-call": (_self_append("NEW_C = len('x')\n"), "contains a call"),
    "global-in-changed-def": (
        _self_edit("def seal_witness():\n    return 1",
                   "def seal_witness():\n    global X\n    X = 2\n    return 1"),
        "uses global or nonlocal"),
    "setattr-in-new-def": (
        _self_append("def helper_new():\n    setattr(object, 'a', 1)\n"), "calls setattr"),
    "two-parent-p2": (_merge_side_branch, "a merge commit lies between T and HEAD"),
    "rebound-at-another-commit": (_rebind_at_another_commit, "P -> T"),
    "binding-added-twice": (_delete_then_readd_binding(),
                            "exactly one commit must add the seed binding"),
}  # fmt: skip


def _p2_setup(repo: Any, edit: Any) -> tuple[Path, Path, dict[str, Any], str]:
    gen, hr = p2_sealed(repo, edit)
    assert seal_cmd(repo, gen, hr) == 0
    m = json.loads((repo["root"] / C.C3_REL / C.SEAL_MANIFEST_NAME).read_text())
    c3 = repo["root"] / C.C3_REL
    repo["pending"] = {rel: (c3 / rel).read_bytes() for rel in C._forced_names()}
    return gen, hr, m, commit(repo["root"], "U")


def test_seal_at_t_is_the_p2_equals_t_case(repo: Any) -> None:
    gen, hr, m, u_sha = _p2_setup(repo, None)
    assert m["seal_sha"] == m["bind_sha"] == repo["T"]
    assert m["seal_changed_defs"] == [] and m["seal_added_defs"] == []
    assert m["plan_sha256_at_P2"] == m["plan_sha256_at_T"]
    assert m["seal_rule"] == C.POSTPROC2_RULE
    assert m["seal_script_sha256"] == _sha((SELF_PLACEHOLDER + "# postprocessing edit\n").encode())
    assert C.seal_problem(m, u_sha, generated=gen, host_records=hr) is None


@pytest.mark.parametrize("what", sorted(P2_ACCEPTED))
def test_seal_t_to_p2_rule_accepts(repo: Any, what: str) -> None:
    edit, changed, added = P2_ACCEPTED[what]
    gen, hr, m, u_sha = _p2_setup(repo, edit)
    assert m["bind_sha"] == repo["T"] and m["seal_sha"] == repo["P2"]
    assert (m["seal_sha"] == m["bind_sha"]) is (what == "p2-equals-t")
    assert m["postprocessing_sha"] == repo["P"] != repo["T"]
    assert m["seal_changed_defs"] == changed and m["seal_added_defs"] == added
    assert m["seal_script_sha256"] == _sha(_show_blob(repo["root"], repo["P2"], C.SELF_REL))
    assert C.seal_problem(m, u_sha, generated=gen, host_records=hr) is None
    assert C.cmd_seal_verify(gen, hr) == 0


def _show_blob(root: Path, rev: str, rel: str) -> bytes:
    return subprocess.run(["git", "show", f"{rev}:{rel}"], cwd=root, check=True,
                          capture_output=True).stdout  # fmt: skip


@pytest.mark.parametrize("what", sorted(P2_REFUSED))
def test_seal_t_to_p2_rule_refuses(repo: Any, capsys: Any, what: str) -> None:
    edit, needle = P2_REFUSED[what]
    gen, hr = p2_sealed(repo, edit)
    _refused_with(repo, gen, hr, capsys, needle)


def test_cmd_seal_refuses_the_t_to_p2_rule_before_any_rebuild(
    repo: Any, capsys: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    def boom(*a: Any, **k: Any) -> Any:
        raise AssertionError("rebuild_all ran before the T -> P2 rule")

    gen, hr = p2_sealed(repo, lambda root: _put(root, "stray.txt", "x"))
    monkeypatch.setattr(C, "rebuild_all", boom)
    _refused_with(repo, gen, hr, capsys, "T -> P2: T -> P2 changes more than the allowed paths")


def test_seal_p2_to_u_allows_only_the_manifest(repo: Any) -> None:
    gen, hr, m, u_sha = _p2_setup(repo, _self_append("# a comment\n"))
    root = repo["root"]
    assert C.seal_problem(m, u_sha, generated=gen, host_records=hr) is None
    for what, edit in (("stray", lambda: _put(root, "stray.txt", "x")),
                       ("script", lambda: (root / C.SELF_REL).write_text("# changed after P2\n")),
                       ("plan", lambda: (root / C.PLAN_REL).write_text(
                           (root / C.PLAN_REL).read_text() + "an edit\n"))):  # fmt: skip
        git(root, "reset", "-q", "--hard", u_sha)
        edit()
        why = C.seal_problem(m, commit(root, what), generated=gen, host_records=hr,
                             verify_runs=False)  # fmt: skip
        assert why is not None and ("P2 -> U" in why or "sole parent" in why), what


def _flip_p2_script(m: dict[str, Any]) -> None:
    m["seal_script_sha256"] = "0" * 64


def _flip_p2_sha_to_t(m: dict[str, Any]) -> None:
    m["seal_sha"] = m["bind_sha"]


def _flip_p2_plan(m: dict[str, Any]) -> None:
    m["plan_sha256_at_P2"] = "0" * 64


def _flip_p2_changed(m: dict[str, Any]) -> None:
    m["seal_changed_defs"] = ["x"]


def _flip_p2_added(m: dict[str, Any]) -> None:
    m["seal_added_defs"] = [*m["seal_added_defs"], "x"]


def _flip_p2_void(m: dict[str, Any]) -> None:
    m["seal_witness"]["rehearsal_void_runs"] = ["x"]


@pytest.mark.parametrize("flip", [_flip_seal_sha, _flip_p2_sha_to_t, _flip_p2_script,
                                  _flip_seal_rule, _flip_p2_plan, _flip_p2_changed,
                                  _flip_p2_added, _flip_p2_void])  # fmt: skip
def test_seal_problem_detects_a_flipped_p2_field(repo: Any, flip: Any) -> None:
    edit = _self_edit("def seal_witness():\n    return 1", "def seal_witness():\n    return 2")
    gen, hr, m, u_sha = _p2_setup(repo, edit)
    assert repo["P2"] != repo["T"]
    bad = json.loads(json.dumps(m))
    flip(bad)
    why = C.seal_problem(bad, u_sha, generated=gen, host_records=hr)
    assert why is not None and why != ""


def test_seal_problem_refuses_a_seal_sha_that_is_not_a_descendant_of_t(repo: Any) -> None:
    gen, hr, m, u_sha = _seal_setup(repo)
    bad = {**m, "seal_sha": repo["S"]}
    why = C.seal_problem(bad, u_sha, generated=gen, host_records=hr, verify_runs=False)
    assert why is not None and "T -> P2" in why


def test_seal_defs_problem_pure() -> None:
    base = SELF_PLACEHOLDER.encode()
    ok = (None, [], [])
    assert C._seal_defs_problem(base, base) == ok
    assert C._seal_defs_problem(base, base + b"# comment\n") == ok
    assert C._seal_defs_problem(base, base.replace(b"X = 1", b"X  =  1")) == ok  # formatting only
    assert C._seal_defs_problem(base, b'"""A new module docstring."""\n' + base) == ok
    why, _, _ = C._seal_defs_problem(base, base + b"def broken(:\n")
    assert why is not None and "does not parse" in why
    why, _, _ = C._seal_defs_problem(base, base + b"X = 2\n")
    assert why is not None and "duplicate top-level name X" in why
    why, _, _ = C._seal_defs_problem(base + b"X = 2\n", base)
    assert why is not None and "duplicate top-level name X" in why
    why, ch, ad = C._seal_defs_problem(
        base, base.replace(b"return 1\n\n\ndef rebuild", b"return 2\n\n\ndef rebuild")
    )
    assert why is None and ch == ["seal_witness"] and ad == []  # fmt: skip
    # a docstring of an existing constant counts as a change of that frozen definition
    t = base + b'K = 1\n"""old"""\n'
    why, _, _ = C._seal_defs_problem(t, base + b'K = 1\n"""new"""\n')
    assert why is not None and "frozen top-level definition" in why
    why, _, ad = C._seal_defs_problem(base, base + b'K = 1\n"""a docstring"""\n')
    assert why is None and ad == ["K"]
    for bad in (b"if True:\n    pass\n", b"print(1)\n"):  # another top-level statement
        why, _, _ = C._seal_defs_problem(base, base + bad)
        assert why is not None and "other top-level statements" in why
    for bad_assign in (b"K = (lambda: 1)\n", b"K = [i for i in range(2)]\n", b"K = f()\n"):
        why, _, _ = C._seal_defs_problem(base, base + bad_assign)
        assert why is not None and "contains a call" in why, bad_assign
    for call in (
        "globals()",
        "vars()",
        "exec('1')",
        "eval('1')",
        "__import__('os')",
        "delattr(1, 'a')",
    ):
        why, _, _ = C._seal_defs_problem(base, base + f"def n():\n    return {call}\n".encode())
        assert why is not None and "calls" in why, call


P3_SCRIPT_FILE = Path(__file__).parent / "data" / "v3009_c3_at_9a1f11a3.py.txt"
P3_SCRIPT_SHA = "1461dab0ee8d0cc0b9ce4653c2ac966bf06b0bd00cb8c55d58a4d7fb993efdec"


def test_seal_defs_accept_the_real_t_script_and_the_p3_script() -> None:
    r = subprocess.run(["git", "show", f"{T_C10}:{C.SELF_REL}"], cwd=ROOT, capture_output=True)
    if r.returncode != 0:
        pytest.skip("the campaign-3 bind commit is not in this clone")
    defs, imports, others = C._seal_defs(r.stdout)
    assert (
        len(defs) > 300 and imports and others
    )  # a genuine module, no syntax or duplicate problem
    p3 = P3_SCRIPT_FILE.read_bytes()
    assert hashlib.sha256(p3).hexdigest() == P3_SCRIPT_SHA  # the seal_script_sha256 of the manifest
    why, changed, added = C._seal_defs_problem(r.stdout, p3)
    assert why is None and set(changed) <= set(C.SEAL_DEFS_ALLOWED), (why, changed)
    assert len(changed) == 4 and len(added) == 15, (changed, added)


def test_bind_commit_of_requires_exactly_one_adding_commit_and_no_merge(repo: Any) -> None:
    root = repo["root"]
    with pytest.raises(C._Problem, match=r"found 0"):
        C._bind_commit_of(repo["S"])  # the binding is not yet added
    gen, hr = sealed_repo(repo, post=_p_allowed)
    assert C._bind_commit_of("HEAD") == repo["T"]
    _put(root, "tests/ionmc/test_v3_009_c3_x.py", "# x\n")
    after = commit(root, "later")
    assert C._bind_commit_of(after) == repo["T"]
    _merge_side_branch(root)
    with pytest.raises(C._Problem, match="a merge commit lies between T and HEAD"):
        C._bind_commit_of("HEAD")
    git(root, "reset", "-q", "--hard", after)
    for e in _delete_then_readd_binding():
        e(root)
        commit(root, "toggle")
    with pytest.raises(C._Problem, match=r"found 2"):
        C._bind_commit_of("HEAD")


# --- the VOID rehearsal runs of the rehearsal record (clarification 10 (c)) -----------------------
@pytest.mark.parametrize("repo", [{"void": list(VOID_IDS)}], indirect=True)
def test_seal_witness_lists_the_void_runs_of_the_rehearsal_record(repo: Any) -> None:
    gen, hr, m, u_sha = _p2_setup(repo, None)
    assert m["seal_witness"]["rehearsal_void_runs"] == sorted(VOID_IDS)
    assert C.seal_problem(m, u_sha, generated=gen, host_records=hr) is None
    assert C.cmd_seal_verify(gen, hr) == 0


@pytest.mark.parametrize("repo", [{"void": list(VOID_IDS), "real": True}], indirect=True)
def test_seal_witness_accepts_the_real_void_records(repo: Any) -> None:
    gen, hr, m, u_sha = _p2_setup(repo, None)  # the real signed bytes, no pin monkeypatch
    assert m["seal_witness"]["rehearsal_void_runs"] == sorted(VOID_IDS)
    assert C.seal_problem(m, u_sha, generated=gen, host_records=hr) is None


def test_seal_refuses_a_non_void_foreign_c3_run_in_the_seal_witness_inventory(
    repo: Any, capsys: Any
) -> None:
    gen, hr = sealed_repo(repo)
    # a second launched rehearsal run that is not one of the two pinned VOID runs
    (hr / "RUN-zz-reh2.json").write_bytes(json.dumps(_void_rec(VOID_IDS[0])).encode())
    _refused_with(repo, gen, hr, capsys, "a rehearsal attempt other than the bound run exists")


@pytest.mark.parametrize("repo", [{"void": [VOID_IDS[0]]}], indirect=True)
def test_seal_refuses_a_void_id_not_listed_by_the_rehearsal_record(repo: Any, capsys: Any) -> None:
    gen, hr = sealed_repo(repo)
    (hr / f"{VOID_IDS[1]}.json").write_bytes(_pin(repo["mp"], _void_rec(VOID_IDS[1]), VOID_IDS[1]))
    _refused_with(repo, gen, hr, capsys, "outside the campaign")


@pytest.mark.parametrize("repo", [{"void": list(VOID_IDS)}], indirect=True)
def test_seal_refuses_a_listed_void_run_with_altered_record_bytes(repo: Any, capsys: Any) -> None:
    gen, hr = sealed_repo(repo)
    rid = VOID_IDS[0]
    path = hr / f"{rid}.json"
    path.write_bytes(path.read_bytes() + b" ")  # the pinned sha256 no longer matches
    binding = json.loads((repo["root"] / C.C3_REL / C.BINDING_NAME).read_text())
    with pytest.raises(C._Problem, match=f"void rehearsal run {rid} is not acceptable"):
        C.seal_witness(binding, repo["reh"], hr, repo["T"])  # the witness check itself
    _refused_with(
        repo, gen, hr, capsys, "the record bytes differ from the pinned void-record sha256"
    )


@pytest.mark.parametrize(
    "what", ["missing", "not-a-list", "unsorted", "unknown-id", "not-materialized"]
)
def test_seal_refuses_a_rehearsal_record_without_a_valid_void_rehearsal_runs(
    repo: Any, what: str
) -> None:
    gen, hr = sealed_repo(repo)
    reh = json.loads(json.dumps(repo["reh"]))
    ids = list(VOID_IDS)
    if what == "missing":
        del reh["void_rehearsal_runs"]
    elif what == "not-a-list":
        reh["void_rehearsal_runs"] = ids[0]
    elif what == "unsorted":
        reh["void_rehearsal_runs"] = ids[::-1]
    elif what == "unknown-id":
        reh["void_rehearsal_runs"] = ["RUN-other"]
    else:
        reh["void_rehearsal_runs"] = [ids[0]]  # listed but no record in the host records
    binding = json.loads((repo["root"] / C.C3_REL / C.BINDING_NAME).read_text())
    with pytest.raises(C._Problem) as exc:
        C.seal_witness(binding, reh, hr, repo["T"])
    msg = str(exc.value)
    assert (
        ("sorted list" in msg)
        if what in ("missing", "not-a-list", "unsorted")
        else ("void rehearsal run" in msg or "materialize_host_run_records" in msg)
    ), msg


# --- clarification 11: the P3 -> U configuration change --------------------------------------
# The configuration at P3 (before commit U rewrote the live file), pinned as a byte-exact data file.
P3_CFG_FILE = Path(__file__).parent / "data" / "v3009_precommit_at_9a1f11a3.yaml.txt"
P3_CFG_SHA = "e6d43ea87a539e0b5c1a1dc545ee4bd31b7f6de1f02e711252e820e0c1ebc2da"
P3_CFG_BLOB = P3_CFG_FILE.read_bytes()
# The configuration at U (the P3 blob with the two whole-line substitutions), pinned likewise so
# that later legitimate changes of the live configuration never touch this historical check.
U_CFG_FILE = Path(__file__).parent / "data" / "v3009_precommit_at_89fbfaae.yaml.txt"
U_CFG_SHA = "72eca1bdc78f2abd893296f7b4cb84953c711676bf87c1aca4f8ca2d9fd44f86"
U_CFG_BLOB = U_CFG_FILE.read_bytes()
CFG = b"".join(P3_CFG_BLOB.splitlines(keepends=True)[:16])
(OLD1, NEW1), (OLD2, NEW2) = C.PRECOMMIT_U_SUBST
CFG_U = CFG.replace(OLD1, NEW1).replace(OLD2, NEW2)
CFG_DUP = CFG + OLD1 + b"\n"
_CFG = [{"precommit": CFG}]


def _u_with(
    repo: Any, cfg: bytes | None, six: bool = True
) -> tuple[dict[str, Any], str, Path, Path]:
    """Seal at P2 = T, then write ``cfg`` as the configuration (``None``: leave it) and commit U."""
    gen, hr = p2_sealed(repo, None)
    assert seal_cmd(repo, gen, hr) == 0
    m = json.loads((repo["root"] / C.C3_REL / C.SEAL_MANIFEST_NAME).read_text())
    repo["pending"] = {
        rel: (repo["root"] / C.C3_REL / rel).read_bytes() for rel in C._forced_names()
    }
    if cfg is not None:
        _put(repo["root"], C.PRECOMMIT_REL, cfg)
    return m, commit(repo["root"], "U"), gen, hr


def _u_why(repo: Any, cfg: bytes | None) -> str | None:
    m, u, gen, hr = _u_with(repo, cfg)
    return C.seal_problem(m, u, generated=gen, host_records=hr, verify_runs=False)


def test_the_substitution_constant_matches_the_real_configuration() -> None:
    assert hashlib.sha256(P3_CFG_BLOB).hexdigest() == P3_CFG_SHA
    assert len(P3_CFG_BLOB.split(b"\n")) == 42  # 41 lines, trailing newline
    lines = P3_CFG_BLOB.split(b"\n")
    assert lines.count(OLD1) == lines.count(OLD2) == 1
    # the configuration committed at U is the P3 blob with the two whole-line substitutions
    assert hashlib.sha256(U_CFG_BLOB).hexdigest() == U_CFG_SHA
    assert U_CFG_BLOB == P3_CFG_BLOB.replace(OLD1, NEW1).replace(OLD2, NEW2)


@pytest.mark.parametrize("repo", _CFG, indirect=True)
def test_c11_u_without_the_config_entry_is_refused(repo: Any) -> None:
    why = _u_why(repo, None)
    assert why is not None and "P3 -> U" in why and C.PRECOMMIT_REL in why


@pytest.mark.parametrize("repo", _CFG, indirect=True)
def test_c11_u_with_the_exact_substitutions_is_accepted(repo: Any) -> None:
    assert CFG_U != CFG and _u_why(repo, CFG_U) is None


@pytest.mark.parametrize("what", ["extra-exclusion", "hook-line", "trailing-newline", "only-first",
                                  "only-second", "crlf", "unchanged-ws"])  # fmt: skip
@pytest.mark.parametrize("repo", _CFG, indirect=True)
def test_c11_u_with_any_other_byte_is_refused(repo: Any, what: str) -> None:
    cfg = {"extra-exclusion": CFG_U.replace(b"parhist-ci-at-S/)", b"parhist-ci-at-S/|x/)", 1),
           "hook-line": CFG_U.replace(b"id: ", b"id:  ", 1),
           "trailing-newline": CFG_U + b"\n",
           "only-first": CFG.replace(OLD1, NEW1),
           "only-second": CFG.replace(OLD2, NEW2),
           "crlf": CFG_U.replace(NEW1 + b"\n", NEW1 + b"\r\n"),
           "unchanged-ws": CFG_U.replace(b"\n", b" \n", 1)}[what]  # fmt: skip
    assert cfg != CFG_U
    why = _u_why(repo, cfg)
    assert why is not None and "P3 -> U" in why and C.PRECOMMIT_REL in why


@pytest.mark.parametrize("repo", [{"precommit": CFG_DUP}], indirect=True)
def test_c11_a_target_line_twice_forbids_the_config_entry(repo: Any) -> None:
    why = _u_why(repo, CFG_DUP.replace(OLD1, NEW1).replace(OLD2, NEW2))
    assert why is not None and "P3 -> U" in why and C.PRECOMMIT_REL in why


@pytest.mark.parametrize("repo", [{"precommit": CFG_DUP}], indirect=True)
def test_c11_a_target_line_twice_accepts_the_six_entries(repo: Any) -> None:
    assert _u_why(repo, None) is None


@pytest.mark.parametrize(
    "repo", [{"precommit": CFG.replace(OLD2, b"        exclude: ^x$")}], indirect=True
)
def test_c11_a_missing_target_line_forbids_the_config_entry(repo: Any) -> None:
    why = _u_why(repo, CFG_U)
    assert why is not None and "P3 -> U" in why and C.PRECOMMIT_REL in why


def test_c11_no_file_at_p3_and_u_adds_it_is_refused(repo: Any) -> None:
    why = _u_why(repo, CFG_U)
    assert why is not None and "P3 -> U" in why and C.PRECOMMIT_REL in why


@pytest.mark.parametrize("how", ["empty", "reverted"])
def test_c11_u_must_be_a_single_commit_on_p3(repo: Any, how: str) -> None:
    gen, hr = p2_sealed(repo, None)
    assert seal_cmd(repo, gen, hr) == 0
    root = repo["root"]
    mf = json.loads((root / C.C3_REL / C.SEAL_MANIFEST_NAME).read_text())
    repo["pending"] = {rel: (root / C.C3_REL / rel).read_bytes() for rel in C._forced_names()}
    stash = {rel: (root / C.C3_REL / rel).read_bytes() for rel in C._forced_names()}
    stash[C.SEAL_MANIFEST_NAME] = (root / C.C3_REL / C.SEAL_MANIFEST_NAME).read_bytes()
    for rel in stash:
        (root / C.C3_REL / rel).unlink()
    if how == "empty":
        commit(root, "empty")
    else:
        _put(root, "stray.txt", "x")
        commit(root, "stray")
        (root / "stray.txt").unlink()
        commit(root, "revert")
    for rel, data in stash.items():
        _put(root, f"{C.C3_REL}/{rel}", data)
    u = commit(root, "U")
    why = C.seal_problem(mf, u, generated=gen, host_records=hr, verify_runs=False)
    assert why is not None and "sole parent" in why


def test_c11_clarification_11_is_pinned_to_the_plan_paragraph() -> None:
    text = PLAN.read_text(encoding="utf-8")
    paras = [
        ln for ln in text.splitlines() if ln.startswith("**[2026-12-24, A-13 clarification 11")
    ]
    assert len(paras) == 1
    for old, new in C.PRECOMMIT_U_SUBST:
        assert old.decode() in paras[0] and new.decode() in paras[0]
    assert C.PRECOMMIT_REL in paras[0]
    assert C.a13_rule_text_sha256().startswith("12640639")
    assert len(C._hold_lines(text)) == 1
    why, _ = C.hold_evaluate(text, datetime.now(UTC), blob=lambda rel: C.head_blob(rel, "HEAD"))
    assert why is None, why


# --- the pins ---------------------------------------------------------------------------------
def test_clarification_10_is_pinned_to_the_plan_paragraph() -> None:
    text = PLAN.read_text(encoding="utf-8")
    para = next(
        ln for ln in text.splitlines() if ln.startswith("**[2026-12-24, A-13 clarification 10")
    )
    assert C.POSTPROC2_RULE in para
    assert C.POSTPROC2_RULE.startswith("The diff `git diff --no-renames --name-status T P2`")
    assert C.POSTPROC2_RULE.endswith("`exec`, `eval` or `__import__`).")
    for name in C.SEAL_DEFS_ALLOWED:
        assert f"`{name}`" in C.POSTPROC2_RULE
    for needle in (T_C10, "RUN-20261224T102304Z-73426577", *C.REHEARSAL_VOID_RUNS):
        assert needle in para, needle
    assert len(C._hold_lines(text)) == 1
    assert C._a13_of(text.encode("utf-8")) == C.A13_HASH_EXPECTED
    why, info = C.hold_evaluate(text, datetime.now(UTC), blob=lambda rel: C.head_blob(rel, "HEAD"))
    assert why is None, why
    disp = json.loads(C.head_blob(C.HOLD_DISPOSITION_REL, "HEAD") or b"{}")
    section = C.plan_section_bytes(text, disp["amendment_heading"])
    assert section is not None and _sha(section) == disp["amendment_text_sha256"]


# --- FX34: every caller that binds a signed run hands load_partial its verified manifest ---------
def _recording_load(mp: pytest.MonkeyPatch) -> list[tuple[Path, Any]]:
    real = D.load_partial
    seen: list[tuple[Path, Any]] = []

    def load(path: Path, manifest: Any = None) -> Any:
        seen.append((path, manifest))
        return real(path, manifest)

    mp.setattr(D, "load_partial", load)
    return seen


def _assert_verified(seen: list[tuple[Path, Any]], gen: Path) -> None:
    """Each call got the whole published manifest of the run that holds the partial."""
    assert seen
    for path, manifest in seen:
        assert manifest is not None
        top = gen / path.relative_to(gen).parts[0]
        assert manifest == {
            f"validation/generated/{f.relative_to(top).as_posix()}": _sha(f.read_bytes())
            for f in top.rglob("*")
            if f.is_file()
        }


def test_rehearsal_recompute_passes_the_verified_manifest(bindw: Any) -> None:
    seen = _recording_load(bindw["mp"])
    C.compute_rehearsal_record(bindw["gen"], bindw["hr"])
    assert len(seen) == 56
    _assert_verified(seen, bindw["gen"])


def test_seal_bind_unit_passes_the_verified_manifest(repo: Any) -> None:
    gen, hr = bound(repo)
    seen = _recording_load(repo["mp"])
    assert run_bind(repo, gen, hr) == 0
    assert len(seen) == 56
    _assert_verified(seen, gen)


def test_rebuild_unit_summary_passes_the_verified_manifest(repo: Any) -> None:
    gen, hr = bound(repo)
    seen = _recording_load(repo["mp"])
    u = C.unit_by_name("c3-case23-K")
    C.rebuild_unit_summary(u, "RUN-c3-case23-K", gen, hr, repo["reh"], repo["S"])
    assert len(seen) == 2
    _assert_verified(seen, gen)


# --- FX36: recorded digests are those of the verified bytes, not of a later read ------------------
def _replace_after_load(mp: pytest.MonkeyPatch) -> dict[Path, str]:
    """Each partial's JSON is changed right after ``load_partial``; returns the verified digests."""
    real = D.load_partial
    verified: dict[Path, str] = {}

    def load(path: Path, manifest: Any = None) -> Any:
        data = path.read_bytes()
        out = real(path, manifest)
        verified[path] = _sha(data)
        path.write_bytes(data + b" ")
        return out

    mp.setattr(D, "load_partial", load)
    return verified


def _recording_summary(mp: pytest.MonkeyPatch) -> list[str]:
    real = C.unit_summary
    seen: list[str] = []

    def summary(u: Any, comb: Any, shards: Any, *a: Any) -> Any:
        seen.extend(d for _r, d in shards)
        return real(u, comb, shards, *a)

    mp.setattr(C, "unit_summary", summary)
    return seen


def test_rebuild_unit_summary_records_the_verified_digest(repo: Any) -> None:
    gen, hr = bound(repo)
    verified = _replace_after_load(repo["mp"])
    seen = _recording_summary(repo["mp"])
    u = C.unit_by_name("c3-case23-K")
    C.rebuild_unit_summary(u, "RUN-c3-case23-K", gen, hr, repo["reh"], repo["S"])
    assert len(verified) == 2 and seen == list(verified.values())
    assert all(_sha(p.read_bytes()) != d for p, d in verified.items())


def test_seal_bind_records_the_verified_digest(repo: Any) -> None:
    gen, hr = bound(repo)
    verified = _replace_after_load(repo["mp"])
    seen = _recording_summary(repo["mp"])
    assert run_bind(repo, gen, hr) == 0
    evidence = [d for p, d in verified.items() if p.is_relative_to(gen)]
    assert len(evidence) == 56 and sorted(seen) == sorted(evidence)
    binding = json.loads((repo["root"] / C.C3_REL / C.BINDING_NAME).read_text())
    assert sorted(e["record_sha256"] for e in binding["entries"]) == sorted(evidence)


def test_rehearsal_recompute_records_the_verified_digest(bindw: Any) -> None:
    verified = _replace_after_load(bindw["mp"])
    rec = C.compute_rehearsal_record(bindw["gen"], bindw["hr"])
    got = [e["record_sha256"] for e in rec["consumed_seeds"]]
    assert len(verified) == 56 and sorted(got) == sorted(verified.values())


def test_rebuild_parhist_copy_records_the_verified_digest(repo: Any) -> None:
    gen, hr = bound(repo)
    f = next(gen.glob("RUN-ph-he150-B/v3009/*/par-hist-he150-B.json"))
    data = f.read_bytes()
    real = Path.read_bytes
    reads: list[int] = []

    def read(self: Path) -> bytes:
        out = real(self)
        if self == f:
            reads.append(1)
            if len(reads) == 2:  # the first read is the stub verifier's manifest
                f.write_bytes(b"{}")
        return out

    repo["mp"].setattr(Path, "read_bytes", read)
    cp = C.rebuild_parhist_copy("he150", "B", "RUN-ph-he150-B", gen, hr, repo["S"])
    assert len(reads) == 2 and cp["published_record_sha256"] == _sha(data)
    assert cp["verdict"] == "PASS" and real(f) == b"{}"


def test_seal_bind_records_the_digest_of_the_bytes_read_first(repo: Any) -> None:
    """A shard and a PAR-HIST record replaced after the binding (the shard restored before the
    second phase reads it again): the binding keeps the verified digests."""
    gen, hr = bound(repo)
    shard = next(gen.glob("RUN-c3-case23-K/v3009/*/c3-case23-K-s0.json"))
    ph = next(gen.glob("RUN-ph-he150-B/v3009/*/par-hist-he150-B.json"))
    want = {f: f.read_bytes() for f in (shard, ph)}
    real_stage, real_status = C.rehearsal_stage_block, C.MEM.read_status
    replaced: list[int] = []

    def stage(*a: Any, **k: Any) -> Any:
        out = real_stage(*a, **k)
        if len(a) == 3:  # the seal call, after every bind_artifacts
            replaced.append(1)
            for f, data in want.items():
                f.write_bytes(data + b" ")
        return out

    def status() -> Any:
        if replaced:
            shard.write_bytes(want[shard])
        return real_status()

    repo["mp"].setattr(C, "rehearsal_stage_block", stage)
    repo["mp"].setattr(C.MEM, "read_status", status)
    assert run_bind(repo, gen, hr) == 0
    assert replaced and ph.read_bytes() != want[ph]
    binding = json.loads((repo["root"] / C.C3_REL / C.BINDING_NAME).read_text())
    e = [x for x in binding["entries"] if x["unit"] == "c3-case23-K" and x["shard"] == 0]
    p = [x for x in binding["parhist_entries"] if (x["case"], x["arm"]) == ("he150", "B")]
    assert e[0]["record_sha256"] == _sha(want[shard]) and p[0]["record_sha256"] == _sha(want[ph])


@pytest.mark.parametrize("which", ["c3-case23-K-s0", "par-hist-he150-B"])
def test_seal_bind_refuses_first_bytes_that_differ_from_the_manifest(
    repo: Any, capsys: pytest.CaptureFixture[str], which: str
) -> None:
    gen, hr = bound(repo)
    f = next(gen.glob(f"RUN-*/v3009/*/{which}.json"))
    real = Path.read_bytes
    reads: list[int] = []

    def read(self: Path) -> bytes:
        out = real(self)
        if self == f:
            reads.append(1)
            if len(reads) == 1:  # valid JSON, other bytes than the signed ones
                return out + b" "
        return out

    repo["mp"].setattr(Path, "read_bytes", read)
    refused(repo, gen, hr)
    assert "bytes read differ from the signed run's manifest" in capsys.readouterr().err


# --- FX37: a PAR-HIST record is verified before any of its fields is used ------------------------
def _first_read_differs(mp: pytest.MonkeyPatch, f: Path, other: bytes) -> None:
    """The first read of ``f`` returns ``other``; later reads (the manifest) the file's bytes."""
    real = Path.read_bytes
    reads: list[int] = []

    def read(self: Path) -> bytes:
        out = real(self)
        if self == f:
            reads.append(1)
            if len(reads) == 1:
                return other
        return out

    mp.setattr(Path, "read_bytes", read)


def _ph_c250(gen: Path) -> Path:
    return next(gen.glob("RUN-ph-c250-K/v3009/*/par-hist-c250-K.json"))


def test_seal_bind_stop_refuses_an_unverified_parhist_record(
    repo: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    gen, hr = bound(repo)
    f = _ph_c250(gen)
    fail = json.dumps({**json.loads(f.read_text()), "verdict": "FAIL"}).encode()
    _first_read_differs(repo["mp"], f, fail)
    refused(repo, gen, hr)  # no seal-stop.json
    assert "bytes read differ from the signed run's manifest" in capsys.readouterr().err


def test_seal_bind_stop_from_an_authentic_parhist_fail_uses_the_verified_digest(
    repo: Any,
) -> None:
    gen, hr = bound(repo)
    f = _ph_c250(gen)
    f.write_text(json.dumps({**json.loads(f.read_text()), "verdict": "FAIL"}))
    data = f.read_bytes()
    real = D.bind_artifacts
    manifest: dict[str, str] = {}

    def bind(*a: Any) -> Any:
        out = real(*a)
        if "RUN-ph-c250-K" in a[-1]:  # the verified manifest of this PAR-HIST run
            manifest.update(a[-1]["RUN-ph-c250-K"])
            f.write_bytes(data + b" ")  # a later read is not what is judged
        return out

    repo["mp"].setattr(D, "bind_artifacts", bind)
    assert run_bind(repo, gen, hr) == C.EXIT_STOP
    assert list(manifest.values()) == [_sha(data)]
    stop = json.loads((repo["root"] / C.C3_REL / C.SEAL_STOP_NAME).read_text())
    assert stop["par_hist_not_pass"] == [{"case": "c250", "arm": "K", "verdict": "FAIL"}]


def test_seal_bind_probe_refuses_an_unverified_parhist_record(
    repo: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    gen, hr = bound(repo)
    f = _ph_c250(gen)
    _first_read_differs(repo["mp"], f, f.read_bytes() + b" ")
    with pytest.raises(SystemExit) as exc:
        C.cmd_seal_bind(gen, hr, "c3-case24-B")
    assert exc.value.code == 2
    got = capsys.readouterr()
    assert "probe OK" not in got.out
    assert "bytes read differ from the signed run's manifest" in got.err
    assert not (repo["root"] / C.C3_REL / C.SEAL_STOP_NAME).exists()


# -- FX38: the staging check parses the verified host-record bytes --------------------------------
def test_stage_check_refuses_a_host_record_changed_after_its_verification(
    repo: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    gen, hr = bound(repo)
    real = C.rehearsal_stage_block
    blocks: list[Any] = []

    def recording(*a: Any, **k: Any) -> Any:
        blocks.append((a, k, real(*a, **k)))
        return blocks[-1][2]

    repo["mp"].setattr(C, "rehearsal_stage_block", recording)
    assert run_bind(repo, gen, hr) == 0
    a, k, out = blocks[0]
    assert real(*a, **k) == out  # unchanged records pass with the same block
    rid = a[2][0]
    f = hr / f"{rid}.json"
    f.write_bytes(f.read_bytes() + b" ")  # still the same signed input_manifest_sha256
    with pytest.raises(C._Problem, match="differs from the verified record"):
        real(*a, **k)


@pytest.mark.parametrize("which", ["evidence", "parhist", "rehearsal", "witness"])
def test_seal_check_refuses_a_host_record_replaced_before_its_duration_is_used(
    repo: Any, which: str
) -> None:
    gen, hr, m, _u = _seal_setup(repo)
    t_sha, pend = repo["T"], repo["pending"]
    assert C.seal_problem(m, t_sha, generated=gen, host_records=hr, pending=pend) is None
    lv = m["lv_accounting"]
    binding = json.loads((repo["root"] / C.C3_REL / C.BINDING_NAME).read_text())
    rid = {
        "evidence": binding["entries"][0]["run_id"],
        "parhist": binding["parhist_entries"][0]["run_id"],
        "rehearsal": m["rehearsal_run_id"],
        "witness": lv["terminal_witness"]["run_id"],
    }[which]
    assert rid in {r["run_id"] for r in [*lv["runs"], *lv.get("extra_runs", [])]}
    real = C.rehearsal_validate_c3

    def validate(*a: Any, **k: Any) -> Any:  # the last step before the durations are read
        out = real(*a, **k)
        _touch_record(hr / f"{rid}.json")
        return out

    repo["mp"].setattr(C, "rehearsal_validate_c3", validate)
    why = C.seal_problem(m, t_sha, generated=gen, host_records=hr, pending=pend)
    assert why is not None and "differs from its recorded digest" in why and rid in why


def _touch_record(f: Path) -> None:
    f.write_bytes(f.read_bytes() + b" ")


def test_lv_inventory_uses_the_bytes_already_read(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    src, other = "RUN-20261221T110000Z-bbbbbbbb", "RUN-20261221T100000Z-aaaaaaaa"
    (tmp_path / f"{src}.json").write_text(json.dumps({"argv": _wit_argv()}))
    (tmp_path / f"{other}.json").write_text(json.dumps({"argv": _unit_argv()}))
    want = {r: (tmp_path / f"{r}.json").read_bytes() for r in (src, other)}
    gone = "RUN-20261221T090000Z-99999999"

    def verify(rec: Any, *a: Any) -> tuple[str, str]:  # replaces every file after the first read
        for r in want:
            (tmp_path / f"{r}.json").write_text("{}")
        return "verified", ""

    monkeypatch.setattr(C, "_verify_run_record", verify)
    monkeypatch.setattr(
        D._host_modules()[1], "inventory_entries", lambda rec: {other: "x", gone: "y"}
    )
    out = REAL_LV_INVENTORY(tmp_path, other)
    assert out["source"] == src and {r: raw for r, (_, raw) in out["records"].items()} == want


def test_rehearse_bind_refuses_a_host_record_replaced_after_its_verification(bindw: Any) -> None:
    real = C.compute_rehearsal_record

    def compute(*a: Any, **k: Any) -> Any:
        rec = real(*a, **k)
        _touch_record(bindw["hr"] / f"{rec['run_id']}.json")
        return rec

    bindw["mp"].setattr(C, "compute_rehearsal_record", compute)
    with pytest.raises(SystemExit) as exc:
        C.cmd_rehearse_bind(bindw["gen"], bindw["hr"])
    assert exc.value.code == 2 and not bindw["out"].exists()
    assert not (bindw["root"] / C.REH_STAGE_REL).exists()
