"""V3-009 B1 phase 5: the host qualification driver ``v3009_b1.py`` (argv, seeds, ledger, attempt
gate, refusals, grading on synthetic per-batch records, summary) and its measurement kernels end to
end on the synthetic world at N = 4 / 8.  Nothing here runs a host job or reads a real table.  Not a
clinical claim."""

from __future__ import annotations

import importlib.util
import json
import os
import re
import shutil
import statistics
import subprocess
import sys
import types
from pathlib import Path
from typing import Any
from unittest.mock import ANY

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCRIPTS = ROOT / "validation" / "scripts" / "nuclear"


def _load(name: str, path: Path) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


H = _load("v3009_b1_c250", HERE / "_v3_009_b1_c250.py")
B = _load("v3009_b1", SCRIPTS / "v3009_b1.py")
D = B.D


@pytest.fixture
def real_recompute() -> None:
    """Marker fixture: the test grades its synthetic records for real (see ``_stub_recompute``)."""


@pytest.fixture
def real_ledger() -> None:
    """Marker fixture: the test's readers check its synthetic records against its seed ledger."""


@pytest.fixture(autouse=True)
def _stub_ledger_check(request: pytest.FixtureRequest, monkeypatch: pytest.MonkeyPatch) -> None:
    """Tests with hand-written records and no seed ledger skip the FX38 digest check of records
    outside the committed directory; tests requesting ``real_ledger`` run it everywhere."""
    if "real_ledger" in request.fixturenames:
        return
    real, committed = B.LedgerSnapshot.problem, B.B1_DIR

    def check(self: object, name: str, raw: bytes) -> str | None:
        return real(self, name, raw) if self.root == committed else None  # type: ignore[attr-defined]

    monkeypatch.setattr(B.LedgerSnapshot, "problem", check)


@pytest.fixture
def real_pin() -> None:
    """Marker fixture: the test keeps the committed ``B1_LEDGER_SHA256``."""


@pytest.fixture(autouse=True)
def _synthetic_ledger_pin(request: pytest.FixtureRequest, monkeypatch: pytest.MonkeyPatch) -> None:
    """Synthetic seed ledgers cannot hash to the committed pin; ``ANY`` accepts them."""
    if "real_pin" not in request.fixturenames:
        monkeypatch.setattr(B, "B1_LEDGER_SHA256", ANY)


@pytest.fixture(autouse=True)
def _stub_recompute(request: pytest.FixtureRequest, monkeypatch: pytest.MonkeyPatch) -> None:
    """Tests with hand-written minimal records (no statistics) stub the grade re-derivation to the
    stored grade; tests requesting ``real_recompute`` run the real grading functions."""
    if "real_recompute" in request.fixturenames:
        return
    monkeypatch.setattr(
        B,
        "_recompute_grade",
        lambda row, attempt, root, ledger=None: B._grade_of(row, attempt, root),
    )


# -- 1. argv and argparse ------------------------------------------------------------------------
def test_expected_argv_and_parser() -> None:
    p = B.build_parser()
    py = D.HOST_PYTHON
    s = B.SELF_REL
    for a in (1, 2, 3):
        assert B.expected_argv_b1({"cmd": "par-fn-record", "attempt": a}) == [
            py,
            s,
            "par-fn-record",
            "--attempt",
            str(a),
        ]
        for c in B.PC:
            e = {"cmd": "par-hist", "case": c, "attempt": a}
            assert B.expected_argv_b1(e) == [py, s, "par-hist", "--case", c, "--attempt", str(a)]
        for side in ("python", "warp"):
            e = {"cmd": "par-stat", "side": side, "attempt": a, "control": None}
            assert B.expected_argv_b1(e) == [py, s, "par-stat", "--side", side, "--attempt", str(a)]
            for c in B.PERF_CASES:
                e = {"cmd": "perf", "side": side, "case": c, "attempt": a}
                assert B.expected_argv_b1(e) == [
                    py,
                    s,
                    "perf",
                    "--side",
                    side,
                    "--case",
                    c,
                    "--attempt",
                    str(a),
                ]
    e = {"cmd": "par-stat", "side": "warp", "attempt": 1, "control": B.CONTROL}
    assert B.expected_argv_b1(e)[-2:] == ["--control", "sigma_r_x1p10"]
    assert B.expected_argv_b1(e) == p_argv(
        p, ["par-stat", "--side", "warp", "--attempt", "1", "--control", B.CONTROL]
    )
    for bad in (["par-stat", "--side", "warp", "--attempt", "1", "--control", "other"],
                ["par-hist", "--case", "he220", "--attempt", "1"],
                ["perf", "--side", "warp", "--case", "he150", "--attempt", "1"],
                ["par-stat", "--side", "gpu", "--attempt", "1"]):  # fmt: skip
        with pytest.raises(SystemExit):
            p.parse_args(bad)
    with pytest.raises(SystemExit):
        B.main(["par-stat", "--side", "python", "--attempt", "1", "--control", B.CONTROL])


def p_argv(p: Any, argv: list[str]) -> list[str]:
    a = p.parse_args(argv)
    out: list[str] = B.expected_argv_b1(
        {"cmd": a.cmd, "side": a.side, "attempt": a.attempt, "control": a.control}
    )
    return out


# -- 2. seeds --------------------------------------------------------------------------------------
def test_seed_table() -> None:
    assert [B.seed_of(14, B.k_par_hist(i, 1)) for i in (1, 2, 3)] == [20901401, 20901411, 20901421]
    assert B.seed_of(15, B.k_par_stat("python", 1)) == 20901511
    assert B.seed_of(16, B.k_par_stat("warp", 1)) == 20901611
    assert B.seed_of(16, B.k_par_stat("warp", 1, True)) == 20901691
    assert [B.seed_of(18, B.k_par_fn(i, 1)) for i in (1, 2, 3)] == [20901801, 20901811, 20901821]
    for a in (1, 2, 3):
        assert B.k_par_hist(2, a) == 10 + a and B.k_par_stat("warp", a, True) == 90 + a
    # clarification 1 (1): every warm-up is k = 10 (i - 1); timed k = 10 (i - 1) + 3 (A - 1) + r
    for i in (1, 2, 3):
        assert [B.seed_of(17, B.k_perf(i, 1, r)) for r in range(4)] == [
            20901700 + 10 * (i - 1) + r for r in range(4)
        ]
        timed = [B.k_perf(i, a, r) - 10 * (i - 1) for a in (1, 2, 3) for r in (1, 2, 3)]
        assert timed == list(range(1, 10))  # no timed seed is shared between attempts
        assert all(B.k_perf(i, a, 0) == 10 * (i - 1) for a in (1, 2, 3))
    ks = [(e["r"], e["k"]) for a in (1, 2, 3) for e in B.planned_entries(a)]
    assert all(r in B.ROWS and k <= 99 for r, k in ks)
    frozen = {
        x["seed"]
        for x in json.loads(
            (ROOT / "validation/results/nuclear/v3-009/seed-ledger.json").read_text()
        )["entries"]
    }
    seeds = [e["seed"] for e in B.planned_entries(1)]
    assert len(seeds) == len(set(seeds)) == 21 and not set(seeds) & frozen
    assert not {e["seed"] for a in (2, 3) for e in B.planned_entries(a)} & frozen


def test_perf_attempt_two_is_not_refused_by_a_warmup_rule(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    assert not hasattr(B, "PERF_WARMUP_RULE")
    monkeypatch.setattr(B, "src_tree", lambda rev="HEAD": "tree-new")
    _write_row_evidence(tmp_path, 17, 1, "tree-old", "FAIL")  # complete records and a bound grade
    (tmp_path / "attempt-record-row17-attempt-2.json").write_text(
        json.dumps({"src_change": "x", "cause": "y"})
    )
    B.require_attempt(17, 2, tmp_path)


# -- 3. ledger and bind ------------------------------------------------------------------------
def test_ledger_deterministic_and_committed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(B, "B1_DIR", tmp_path)
    monkeypatch.setattr(B, "LEDGER_B1", tmp_path / "seed-ledger-b1.json")
    B.cmd_ledger()
    first = (tmp_path / "seed-ledger-b1.json").read_bytes()
    B.cmd_ledger()
    assert (tmp_path / "seed-ledger-b1.json").read_bytes() == first
    committed = ROOT / "validation/results/nuclear/v3-009/b1/seed-ledger-b1.json"
    assert first.endswith(b"}\n") and committed.read_bytes().endswith(b"}\n")

    def plan(
        raw: bytes,
    ) -> list[dict[str, Any]]:  # binding flips status / run_id / record_sha256 only
        return [
            {**e, "status": "planned", "run_id": None, "record_sha256": None}
            for e in json.loads(raw)["entries"]
        ]

    # the committed ledger grows by whole attempts (B1-R attempt 2 appended by `ledger --attempt 2
    # --b1r`, records commit 65dfeaa9); the attempt-1 block is the deterministic regeneration
    com = plan(committed.read_bytes())
    assert [e for e in com if e["attempt"] == 1] == plan(first)
    # REVIEW-acae04a4 (minor): the attempt-2 block is the deterministic B1-R plan (`ledger
    # --attempt 2 --b1r` on top of attempt 1, admitted by the committed cause record), exactly
    b1r = B.ledger_doc(json.loads(first), 2, ROOT / "validation/results/nuclear/v3-009/b1", True)
    assert com == plan(json.dumps(b1r).encode())


def _add_hist(gen: Path, case: str, k: int, run: str = "RUN-1") -> Path:
    f = gen / run / "v3009b1" / "14" / f"par-hist-{case}-attempt-1.json"
    f.parent.mkdir(parents=True, exist_ok=True)
    rec = {"row": 14, "cmd": "par-hist", "case": case, "side": None, "control": None,
           "attempt": 1, "code_sha": "a" * 40, "seeds": [20901400 + k],
           "verdict": "PASS"}  # fmt: skip
    f.write_text(json.dumps(rec))
    return f


def _published(tmp_path: Path, argv_ok: bool) -> tuple[Path, Path]:
    gen = tmp_path / "generated"
    rec = {"row": 14, "cmd": "par-hist", "case": "he150",
           "side": None, "control": None, "attempt": 1,
           "code_sha": "a" * 40, "seeds": [20901401], "wall_s": 1.0, "verdict": "PASS"}  # fmt: skip
    f = gen / "RUN-1" / "v3009b1" / "14" / "par-hist-he150-attempt-1.json"
    f.parent.mkdir(parents=True)
    f.write_text(json.dumps(rec))
    return gen, tmp_path / "records"


def test_bind_flips_only_verified_runs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    b1 = tmp_path / "b1"
    b1.mkdir()
    monkeypatch.setattr(B, "B1_DIR", b1)
    monkeypatch.setattr(B, "LEDGER_B1", b1 / "seed-ledger-b1.json")
    B.cmd_ledger()
    gen, hr = _published(tmp_path, True)
    monkeypatch.setattr(D, "generated_dir", lambda: gen)
    monkeypatch.setattr(D, "host_records_dir", lambda: hr)
    seen: list[list[str]] = []
    pub = B.sha256_bytes(
        (gen / "RUN-1" / "v3009b1" / "14" / "par-hist-he150-attempt-1.json").read_bytes()
    )

    def good(rid: str, g: Path, h: Path, sha: str, argv: list[str]) -> tuple[dict[str, str], str]:
        seen.append(argv)
        files = {f"validation/generated/v3009b1/14/{f.name}": B.sha256_bytes(f.read_bytes())
                 for f in g.glob("RUN-1/v3009b1/14/*.json")}  # fmt: skip
        assert files["validation/generated/v3009b1/14/par-hist-he150-attempt-1.json"] == pub
        return files, "h" * 64

    def bad(*a: Any) -> Any:
        raise SystemExit("refused: host run did not execute the planned command")

    before = (b1 / "seed-ledger-b1.json").read_bytes()
    monkeypatch.setattr(D, "verify_host_run", bad)
    with pytest.raises(SystemExit):
        B.cmd_bind(14, 1)
    assert (b1 / "seed-ledger-b1.json").read_bytes() == before and not list(b1.glob("par-hist-*"))
    monkeypatch.setattr(D, "verify_host_run", good)
    with pytest.raises(SystemExit, match="missing host artifact"):  # c250 / o300 not produced
        B.cmd_bind(14, 1)
    for case, k in (("c250", 2), ("o300", 3)):
        _add_hist(gen, case, 10 * (k - 1) + 1)
    assert B.cmd_bind(14, 1) == 0
    assert seen[0] == [D.HOST_PYTHON, B.SELF_REL, "par-hist", "--case", "he150", "--attempt", "1"]
    led = json.loads((b1 / "seed-ledger-b1.json").read_text())
    st = {x["seed"]: x["status"] for x in led["entries"]}
    assert st[20901401] == "consumed" and st[20901411] == "consumed"
    out = json.loads((b1 / "par-hist-he150-attempt-1.json").read_text())
    assert (
        out["run_id"] == "RUN-1"
        and out["host_record_sha256"] == "h" * 64
        and out["published_sha256"] == pub == out["content_sha256"]
    )


def _bind_world(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, manifest: bool = True
) -> tuple[Path, Path]:
    b1 = tmp_path / "b1"
    b1.mkdir()
    monkeypatch.setattr(B, "B1_DIR", b1)
    monkeypatch.setattr(B, "LEDGER_B1", b1 / "seed-ledger-b1.json")
    with monkeypatch.context() as m:  # a synthetic attempt-1 ledger is not the pinned one
        m.setattr(B, "B1_LEDGER_SHA256", ANY)
        B.cmd_ledger()
    gen, hr = _published(tmp_path, True)
    for case, k in (("c250", 2), ("o300", 3)):
        _add_hist(gen, case, 10 * (k - 1) + 1)
    monkeypatch.setattr(D, "generated_dir", lambda: gen)
    monkeypatch.setattr(D, "host_records_dir", lambda: hr)

    def verify(rid: str, g: Path, h: Path, sha: str, argv: list[str]) -> tuple[dict[str, str], str]:
        files = {}
        if manifest:
            for f in g.glob(f"{rid}/v3009b1/*/*.json"):
                files[f"validation/generated/v3009b1/{f.parent.name}/{f.name}"] = B.sha256_bytes(
                    f.read_bytes()
                )
        return files, "h" * 64

    monkeypatch.setattr(D, "verify_host_run", verify)
    return gen, b1


def test_bind_one_to_one(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    gen, b1 = _bind_world(tmp_path, monkeypatch)
    dup = _add_hist(gen, "c250", 11, run="RUN-2")
    with pytest.raises(SystemExit, match="duplicate host runs; operator decision required"):
        B.cmd_bind(14, 1)
    assert not list(b1.glob("par-hist-*"))
    dup.unlink()
    assert B.cmd_bind(14, 1) == 0
    assert len(list(b1.glob("par-hist-*"))) == 3
    # an existing committed record with different content is never overwritten
    f = gen / "RUN-1" / "v3009b1" / "14" / "par-hist-c250-attempt-1.json"
    f.write_text(json.dumps({**json.loads(f.read_text()), "verdict": "FAIL"}))
    with pytest.raises(SystemExit, match="already committed and differs"):
        B.cmd_bind(14, 1)
    assert json.loads((b1 / "par-hist-c250-attempt-1.json").read_text())["verdict"] == "PASS"


def test_bind_destination_compared_by_bytes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _, b1 = _bind_world(tmp_path, monkeypatch)
    assert B.cmd_bind(14, 1) == 0
    first = (b1 / "par-hist-c250-attempt-1.json").read_bytes()
    assert B.cmd_bind(14, 1) == 0  # identical committed record: idempotent no-op
    assert (b1 / "par-hist-c250-attempt-1.json").read_bytes() == first
    tampered = json.loads(first)
    tampered["verdict"] = "FAIL"  # content_sha256 left as declared
    (b1 / "par-hist-c250-attempt-1.json").write_text(B.dumps(tampered))
    with pytest.raises(SystemExit, match="already committed and differs"):
        B.cmd_bind(14, 1)


def test_scientific_fail_exits_zero(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A FAIL verdict is a successfully written record: exit 0 (the signed run must be bindable)."""
    monkeypatch.setattr(B, "host_gate", lambda: ("a" * 40, "t" * 40))
    monkeypatch.setattr(B, "require_attempt", lambda *a, **k: None)
    monkeypatch.setattr(B, "require_planned", lambda *a, **k: None)
    monkeypatch.setattr(B, "make_eff", lambda *a, **k: object())
    monkeypatch.setattr(B, "common", lambda *a, **k: {"row": a[1], **k})
    monkeypatch.setattr(D, "eff_digest", lambda e: "d")
    written: list[dict[str, Any]] = []

    def wr(row: int, stem: str, rec: dict[str, Any]) -> str:
        written.append(rec)
        return stem

    monkeypatch.setattr(B, "write_record", wr)
    monkeypatch.setattr(B, "measure_par_hist", lambda *a: {"pass": False})
    assert B.host_par_hist("he150", 1) == 0 and written[-1]["verdict"] == "FAIL"
    monkeypatch.setattr(B, "par_fn_records", lambda att, make: {"n_rec": 500, "pass": False})
    assert B.host_par_fn(1) == 0 and written[-1]["verdict"] == "FAIL"


def test_bind_requires_published_hash(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _, b1 = _bind_world(tmp_path, monkeypatch, manifest=False)
    with pytest.raises(SystemExit, match="published manifest"):
        B.cmd_bind(14, 1)
    assert not list(b1.glob("par-hist-*"))


# -- FX37: cmd_bind records the bytes it read once ----------------------------------------
def _replacing_verifier(monkeypatch: pytest.MonkeyPatch, name: str, before_manifest: bool) -> None:
    """Replaces ``name`` (verdict FAIL) inside the stub verifier, before or after it hashes."""
    real = D.verify_host_run

    def verify(rid: str, g: Path, h: Path, sha: str, argv: list[str]) -> tuple[dict[str, str], str]:
        f = g / rid / "v3009b1" / "14" / name
        doc = json.loads(f.read_text())
        other = json.dumps({**doc, "verdict": "FAIL", "seeds": [20901999]})
        if before_manifest and "c250" in argv:
            f.write_text(other)
        out = real(rid, g, h, sha, argv)
        if not before_manifest and "c250" in argv:
            f.write_text(other)
        return out

    monkeypatch.setattr(D, "verify_host_run", verify)


def test_bind_record_and_digest_come_from_the_verified_snapshot(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    gen, b1 = _bind_world(tmp_path, monkeypatch)
    name = "par-hist-c250-attempt-1.json"
    f = gen / "RUN-1" / "v3009b1" / "14" / name
    data = f.read_bytes()
    _replacing_verifier(monkeypatch, name, before_manifest=False)
    assert B.cmd_bind(14, 1) == 0
    out = json.loads((b1 / name).read_text())
    assert f.read_bytes() != data and out["verdict"] == "PASS"
    assert out["content_sha256"] == out["published_sha256"] == B.sha256_bytes(data)
    led = json.loads((b1 / "seed-ledger-b1.json").read_text())
    st = {x["seed"]: x["status"] for x in led["entries"]}
    assert out["seeds"] == [20901411] and st[20901411] == "consumed"  # the snapshot's seeds


def test_bind_snapshot_differing_from_the_manifest_writes_nothing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _, b1 = _bind_world(tmp_path, monkeypatch)
    before = (b1 / "seed-ledger-b1.json").read_bytes()
    _replacing_verifier(monkeypatch, "par-hist-c250-attempt-1.json", before_manifest=True)
    with pytest.raises(SystemExit, match="published manifest"):
        B.cmd_bind(14, 1)
    assert not list(b1.glob("par-hist-*"))
    assert (b1 / "seed-ledger-b1.json").read_bytes() == before


def test_bind_ledger_digest_is_of_the_compared_bytes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _, b1 = _bind_world(tmp_path, monkeypatch)
    assert B.cmd_bind(14, 1) == 0
    dest = b1 / "par-hist-c250-attempt-1.json"
    compared = dest.read_bytes()
    real = Path.read_bytes

    def read_bytes(self: Path, *a: Any, **k: Any) -> bytes:
        if self == B.LEDGER_B1:  # read after every comparison, before the ledger update
            dest.write_bytes(compared + b" ")
        return real(self, *a, **k)

    before = B.LEDGER_B1.read_bytes()  # read before the hook is installed
    monkeypatch.setattr(Path, "read_bytes", read_bytes)
    with pytest.raises(SystemExit, match="changed after the comparison"):
        B.cmd_bind(14, 1)
    assert dest.read_bytes() != compared
    assert real(B.LEDGER_B1) == before


def test_bind_refuses_a_record_appearing_after_the_comparison(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _, b1 = _bind_world(tmp_path, monkeypatch)
    before = (b1 / "seed-ledger-b1.json").read_bytes()
    dest = b1 / "par-hist-he150-attempt-1.json"
    real = Path.read_bytes

    def read_bytes(self: Path, *a: Any, **k: Any) -> bytes:
        if self == B.LEDGER_B1:  # read after every comparison, before any write
            dest.write_bytes(b"other")
        return real(self, *a, **k)

    monkeypatch.setattr(Path, "read_bytes", read_bytes)
    with pytest.raises(SystemExit, match="appeared after the comparison"):
        B.cmd_bind(14, 1)
    assert dest.read_bytes() == b"other"
    assert (b1 / "seed-ledger-b1.json").read_bytes() == before


# -- FX39b: cmd_bind writes only records of the pinned ledger ------------------------------
def _pinned_world(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, row: int, attempt: int) -> Path:
    """A copy of the committed seed ledger and synthetic host artifacts of (row, attempt); only the
    host-run verification is stubbed."""
    b1, gen = tmp_path / "b1", tmp_path / "generated"
    b1.mkdir()
    committed = ROOT / "validation/results/nuclear/v3-009/b1/seed-ledger-b1.json"
    (b1 / "seed-ledger-b1.json").write_bytes(committed.read_bytes())
    monkeypatch.setattr(B, "B1_DIR", b1)
    monkeypatch.setattr(B, "LEDGER_B1", b1 / "seed-ledger-b1.json")
    monkeypatch.setattr(D, "generated_dir", lambda: gen)
    monkeypatch.setattr(D, "host_records_dir", lambda: tmp_path / "records")
    out = gen / "RUN-1" / "v3009b1" / str(row)
    out.mkdir(parents=True)
    suffix = f"-attempt-{attempt}.json"
    cmd = {14: "par-hist", 17: "perf", 18: "par-fn-record"}.get(row, "par-stat")
    for name in B.planned_record_names(row, attempt):
        part = name.removesuffix(suffix)
        control = B.CONTROL if part.endswith("warp-control") else None
        rec = {"row": row, "cmd": cmd, "attempt": attempt, "control": control,
               "case": next((c for c in (*B.PC, *B.PERF_CASES) if c in part), None),
               "side": "warp" if "warp" in part else "python", "code_sha": "a" * 40,
               "seeds": [B.seed_of(row, 99)], "verdict": "PASS"}  # fmt: skip
        if row in B.ROWS_B:
            rec["variant"] = "b"
        (out / name).write_text(json.dumps(rec))

    def verify(rid: str, g: Path, h: Path, sha: str, argv: list[str]) -> tuple[dict[str, str], str]:
        files = {f"validation/generated/v3009b1/{row}/{f.name}": B.sha256_bytes(f.read_bytes())
                 for f in out.glob("*.json")}  # fmt: skip
        return files, "h" * 64

    monkeypatch.setattr(D, "verify_host_run", verify)
    return b1


@pytest.mark.parametrize(
    ("row", "attempt", "match"),
    [
        (14, 3, "no consumed seed-ledger entry"),
        (17, 3, "B1_PINNED_SHA256"),
        (18, 3, "no consumed seed-ledger entry"),
        (19, 3, "no consumed seed-ledger entry"),
        (20, 3, "no consumed seed-ledger entry"),
        (15, 2, "no consumed seed-ledger entry"),
        (16, 2, "no consumed seed-ledger entry"),
        (14, 2, "differs from the seed ledger record_sha256"),  # other bytes than the recorded ones
    ],
)
def test_bind_writes_only_records_of_the_pinned_ledger(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    real_pin: None,
    real_ledger: None,
    row: int,
    attempt: int,
    match: str,
) -> None:
    b1 = _pinned_world(tmp_path, monkeypatch, row, attempt)
    before = (b1 / "seed-ledger-b1.json").read_bytes()
    with pytest.raises(SystemExit, match=match):
        B.cmd_bind(row, attempt)
    assert [f.name for f in b1.iterdir()] == ["seed-ledger-b1.json"]
    assert (b1 / "seed-ledger-b1.json").read_bytes() == before


# -- 3b. attempts 2-3: grade-record unlock, ledger attempt N, planned-seed refusal ---------
@pytest.mark.parametrize(
    "row,grade",
    [(15, "par-stat"), (16, "par-stat"), (17, "perf"), (19, "par-stat-b"), (20, "par-stat-b")],
)
def test_graded_rows_unlock_via_grade_record(
    row: int, grade: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(B, "src_tree", lambda rev="HEAD": "tree-new")
    for r in B.SHARED_GRADE_ROWS.get(row, (row,)):  # a shared grade needs both rows' records
        _write_row_evidence(tmp_path, r, 1, "tree-old", "PASS")  # complete records, bound grade
    grade_file = tmp_path / B.GRADE_FILES[row].format(a=1)
    assert grade_file.name.startswith(grade)
    passing = grade_file.read_text()
    grade_file.unlink()
    with pytest.raises(SystemExit, match="needs a committed attempt-1 FAIL"):
        B.require_attempt(row, 2, tmp_path)
    grade_file.write_text(passing)
    with pytest.raises(SystemExit, match="needs a committed attempt-1 FAIL"):
        B.require_attempt(row, 2, tmp_path)
    _set_grade(tmp_path, row, 1, lambda g: {**g, "verdict": "FAIL"})
    with pytest.raises(SystemExit, match="attempt record"):
        B.require_attempt(row, 2, tmp_path)
    (tmp_path / f"attempt-record-row{row}-attempt-2.json").write_text(
        json.dumps({"src_change": "x", "cause": "y"})
    )
    B.require_attempt(row, 2, tmp_path)


def test_ledger_attempt_two(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(B, "B1_DIR", tmp_path)
    monkeypatch.setattr(B, "LEDGER_B1", tmp_path / "seed-ledger-b1.json")
    B.cmd_ledger()
    with pytest.raises(SystemExit, match="not planned"):
        B.cmd_ledger(2)
    _write_row_evidence(tmp_path, 17, 1, "tree-old", "FAIL")
    B.cmd_ledger(2)
    first = (tmp_path / "seed-ledger-b1.json").read_bytes()
    B.cmd_ledger(2)
    assert (tmp_path / "seed-ledger-b1.json").read_bytes() == first
    ents = json.loads(first)["entries"]
    a2 = [e for e in ents if e["attempt"] == 2]
    assert len(a2) == len(B.planned_entries(2)) == 18
    p17 = sorted((e["case"], e["k"]) for e in a2 if e["r"] == 17)
    assert p17 == [("c400", 14), ("c400", 15), ("c400", 16), ("he220", 4), ("he220", 5),
                   ("he220", 6), ("o400", 24), ("o400", 25), ("o400", 26)]  # fmt: skip
    warm = [e for e in ents if e["r"] == 17 and e["k"] == 0]
    assert len(warm) == 1 and warm[0]["attempt"] == 1
    B.require_planned(17, 2, [20901700, 20901704, 20901705, 20901706])
    with pytest.raises(SystemExit, match="not a planned ledger entry"):
        B.require_planned(17, 3, [20901707])
    with pytest.raises(SystemExit, match="not a planned ledger entry"):
        B.require_planned(14, 1, [12345])


# -- 4. refusals ------------------------------------------------------------------------------
def test_host_gate_refusals(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(D, "git_state", lambda: ("a" * 40, True))
    with pytest.raises(SystemExit, match="dirty"):
        B.host_gate()
    monkeypatch.setattr(D, "git_state", lambda: ("zz", False))
    with pytest.raises(SystemExit, match="40-hex"):
        B.host_gate()
    monkeypatch.setattr(D, "git_state", lambda: ("a" * 40, False))
    monkeypatch.setenv("IONMC_SINGLE_PROCESS", "0")
    with pytest.raises(SystemExit, match="SINGLE_PROCESS"):
        B.host_gate()


def test_attempt_gate(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(B, "src_tree", lambda rev="HEAD": "tree-b")
    B.require_attempt(14, 1, tmp_path)
    with pytest.raises(SystemExit, match="needs a committed attempt-1 FAIL"):
        B.require_attempt(14, 2, tmp_path)
    (tmp_path / "par-hist-he150-attempt-1.json").write_text(
        json.dumps({"verdict": "FAIL", "src_ionmc_tree": "tree-b"})
    )
    with pytest.raises(SystemExit, match="already has an attempt-1"):
        B.require_attempt(14, 1, tmp_path)
    with pytest.raises(SystemExit, match="attempt record"):
        B.require_attempt(14, 2, tmp_path)
    fix = tmp_path / "attempt-record-row14-attempt-2.json"
    fix.write_text(json.dumps({"src_change": "fix", "cause": "bug"}))
    with pytest.raises(SystemExit, match="unchanged"):
        B.require_attempt(14, 2, tmp_path)
    monkeypatch.setattr(B, "src_tree", lambda rev="HEAD": "tree-c")
    B.require_attempt(14, 2, tmp_path)
    with pytest.raises(SystemExit, match="4th failure"):
        B.require_attempt(14, 4, tmp_path)
    (tmp_path / "par-hist-he150-attempt-1.json").write_text(json.dumps({"verdict": "PASS"}))
    with pytest.raises(SystemExit, match="FAIL"):
        B.require_attempt(14, 2, tmp_path)


# -- 5. par-stat-grade on synthetic per-batch records ---------------------------------------------
def _record(seed: int, n: int, scale: float = 1.0, zero_family: bool = False) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    nb, nz = 10, 400
    z = np.arange(nz) + 0.5
    prof = (
        np.exp(-(((z - 250.0) / 6.0) ** 2))
        + 0.3 * (z < 250.0) * (1.0 + z / 250.0)
        + 0.002 * np.exp(-np.abs(z - 250.0) / 40.0)
    )
    sd = 0.02 * np.sqrt(3000.0 / n)
    idd = scale * prof * (1.0 + sd * rng.standard_normal((nb, nz)))
    pl = np.arange(200)
    fz = np.stack(
        [
            (zz + 1.0) * (1.0 - 0.003 * pl) * (1.0 + sd * rng.standard_normal((nb, 200)))
            for zz in range(6)
        ],
        axis=1,
    )
    if zero_family:
        fz[:] = 0.0
    lat = 5.0 + 0.01 * pl[None, None, :] + sd * rng.standard_normal((nb, 2, 200))
    obs = {"idd": idd.tolist(), "fz_all": fz.tolist(), "lat_m2": lat.tolist(),
           "total_deposit_mev": idd.sum(axis=1).tolist(),
           "r80_mm": [250.0 + 0.1 * rng.standard_normal() for _ in range(nb)],
           "r20_minus_r80_mm": [1.0 + 0.05 * rng.standard_normal() for _ in range(nb)],
           "r80_fix_own": 250.2}  # fmt: skip
    counts = {
        "queue_overflow": int(rng.poisson(100 * n / 3000)),
        "partition_failure": int(rng.poisson(50 * n / 3000)),
        "stall": 0,
    }
    return {"n": n, "n_batches": nb, "observables": obs,
            "cons5": {"counts": counts, "within_bounds": True},
            "cons2": {"n_violations": 0, "n_histories": n}}  # fmt: skip


def RB(control: str) -> str:  # the rebuilt digest of the C250 configuration (synthetic)
    return "ctl" if control == B.CONTROL else "e0"


def _stamp(rec: dict[str, Any], eff: str = "e0", **kw: Any) -> dict[str, Any]:
    base = {"code_sha": "a" * 40, "src_ionmc_tree": "t" * 40, "table_id": "tab",
            "hardware": {"cpu_model": "cpu0"}, "eff_digest": eff}  # fmt: skip
    return {**rec, **base, **kw}


def test_par_stat_grade_refuses_mixed_provenance() -> None:
    py, warp = _stamp(_record(1, 3000)), _stamp(_record(2, 30000))
    ctl = _stamp(_record(3, 30000, scale=1.10), eff="ctl")
    g = B.par_stat_grade(py, warp, ctl, RB)
    assert (
        g["provenance"]["eff_digest_control"] == "ctl" and g["provenance"]["code_sha"] == "a" * 40
    )
    with pytest.raises(SystemExit, match="code_sha"):
        B.par_stat_grade(py, _stamp(_record(2, 30000), code_sha="b" * 40), ctl, RB)
    with pytest.raises(SystemExit, match="hardware"):
        B.par_stat_grade(py, warp, _stamp(ctl, hardware={"cpu_model": "cpu1"}), RB)
    with pytest.raises(SystemExit, match="eff_digest"):
        B.par_stat_grade(py, _stamp(_record(2, 30000), eff="other"), ctl, RB)


def test_par_stat_grade_rebuilds_digests(monkeypatch: pytest.MonkeyPatch) -> None:
    py, warp = _stamp(_record(1, 3000)), _stamp(_record(2, 30000))
    ctl = _stamp(_record(3, 30000, scale=1.10), eff="ctl")
    seen: list[str] = []

    def good(control: str) -> str:
        seen.append(control)
        return RB(control)

    B.par_stat_grade(py, warp, ctl, good)
    assert seen == ["none", "none", B.CONTROL]
    with pytest.raises(SystemExit, match="warp-control record's eff_digest differs"):
        B.par_stat_grade(py, warp, ctl, lambda c: "e0")
    with pytest.raises(SystemExit, match="python record's eff_digest differs"):
        B.par_stat_grade(py, warp, ctl, lambda c: "zzz")
    monkeypatch.delenv("IONMC_CACHE_DIR", raising=False)
    with pytest.raises(SystemExit, match="IONMC_CACHE_DIR is unset"):
        B.par_stat_grade(py, warp, ctl)


def test_par_stat_grade() -> None:
    py = _stamp(_record(1, 3000))
    warp = _stamp(_record(2, 30000))
    ctl = _stamp(_record(3, 30000, scale=1.10), eff="ctl")
    g = B.par_stat_grade(py, warp, ctl, RB)
    assert g["verdict"] == "PASS", json.dumps(
        {k: g["main"]["pair"].get(k) for k in ("families", "scalars", "error")}
    )
    assert g["power_control"] == "FAIL-as-required" and "status" not in g
    # a 10 % shifted IDD fails the main pair
    shifted = B.par_stat_grade(py, _stamp(_record(2, 30000, scale=1.10)), ctl, RB)
    assert (
        shifted["main"]["verdict"] == "FAIL"
        and shifted["main"]["pair"]["families"]["idd"] != "pass"
    )
    # an all-zero family is inconclusive and fails
    zero = B.par_stat_grade(py, _stamp(_record(2, 30000, zero_family=True)), ctl, RB)
    assert zero["main"]["verdict"] == "FAIL"
    # a control pair that passes: STOP
    stop = B.par_stat_grade(py, warp, _stamp(_record(4, 30000), eff="ctl"), RB)
    assert stop["status"] == "STOP: PAR-STAT non-discriminating" and stop["verdict"] == "FAIL"
    # CONS-2 violation fails; CONS-5 out of bounds fails
    w2 = dict(warp, cons2={"n_violations": 1, "n_histories": 30000})
    assert B.par_stat_grade(py, w2, ctl, RB)["main"]["verdict"] == "FAIL"
    w3 = json.loads(json.dumps(warp))
    w3["cons5"]["within_bounds"] = False
    assert B.par_stat_grade(py, w3, ctl, RB)["main"]["cons5"]["pass"] is False


# -- 6. perf-grade --------------------------------------------------------------------------------
def _perf(
    side: str, case: str, hist: float, sha: str = "a" * 40, cpu: str = "cpu0"
) -> dict[str, Any]:
    reps = [{"hist_s": hist * 0.9}, {"hist_s": hist}, {"hist_s": hist * 1.3}]
    return {
        "code_sha": sha,
        "hardware": {"cpu_model": cpu},
        "repeats": reps,
        "src_ionmc_tree": "t" * 40,
        "table_id": "tbl-1",
        "eff_digest": f"e-{side}-{case}",
    }


def _all(mp: float, mw: float, **kw: Any) -> dict[tuple[str, str], dict[str, Any]]:
    return {
        (s, c): _perf(s, c, mp if s == "python" else mw, **kw)
        for c in B.PERF_CASES
        for s in ("python", "warp")
    }


def test_perf_grade_boundaries() -> None:
    assert (
        B.perf_grade(_all(2.0, 20.0))["verdict"] == "PASS"
    )  # ratio exactly 10.0, rate exactly 20.0
    assert B.perf_grade(_all(2.0, 19.99))["verdict"] == "FAIL"  # rate 19.99 (ratio 9.995 too)
    assert B.perf_grade(_all(1.0, 19.99))["verdict"] == "FAIL"  # ratio fine, rate 19.99
    assert B.perf_grade(_all(2.6, 25.0))["verdict"] == "FAIL"  # rate fine, ratio 9.6
    assert B.perf_grade(_all(2.0, 20.0))["cases"]["c400"]["ratio"] == 10.0
    prov = B.perf_grade(_all(2.0, 20.0))["provenance"]
    assert prov["ion_candidate"] == "none" and prov["table_id"] == "tbl-1"
    assert prov["src_ionmc_tree"] == "t" * 40 and prov["code_sha"] == "a" * 40
    assert prov["eff_digest"]["c400"] == {"python": "e-python-c400", "warp": "e-warp-c400"}
    recs = _all(2.0, 20.0)
    recs[("warp", "o400")] = _perf("warp", "o400", 20.0, sha="b" * 40)
    with pytest.raises(SystemExit, match="different SHAs"):
        B.perf_grade(recs)
    recs = _all(2.0, 20.0)
    recs[("python", "he220")] = _perf("python", "he220", 2.0, cpu="cpu1")
    with pytest.raises(SystemExit, match="hardware"):
        B.perf_grade(recs)
    one = {"repeats": [{"hist_s": 1.0}, {"hist_s": 100.0}, {"hist_s": 3.0}]}
    assert B.hist_s_median(one) == statistics.median([1.0, 100.0, 3.0]) == 3.0


# -- 7. summary, imports, driver -------------------------------------------------------------------
def test_summary_and_sources() -> None:
    led = B.ledger_doc()
    rec = {"row": 14, "case": "he150", "attempt": 1, "seeds": [1], "n": 200, "verdict": "PASS"}
    recs = {"par-hist-he150-attempt-1.json": {**rec, "wall_s": 7200.0}}
    a, b = B.render_summary(recs, led), B.render_summary(recs, led)
    assert (
        a == b
        and a.rstrip().endswith("Not a clinical claim.")
        and "2.000 h" in a
        and "STOP" not in a
    )
    recs["par-fn-attempt-1.json"] = {
        "coverage": {"pairs_sweep_only": [{"z": 3, "a": 7, "material": "w", "name": "lithium7"}],
                     "elements_sweep_only": ["3-7:O"]},
        "n_rec_ladder": [{"n_rec": 20}, {"n_rec": 50}],
    }  # fmt: skip
    lim = B.render_summary(recs, led)
    assert "## Limitations" in lim and "lithium7" in lim and "3-7:O" in lim and "[20, 50]" in lim
    assert "## Limitations" not in a
    del recs["par-fn-attempt-1.json"]
    recs["x-attempt-1.json"] = {"wall_s": 6.0 * 3600.0}
    assert "STOP: the 6 h" in B.render_summary(recs, led)
    for name in ("v3009_b1.py", "v3009_b1_parity.py"):
        src = (SCRIPTS / name).read_text()
        assert (
            not re.search(r"^\s*(import|from)\s+tests\b", src, re.M)
            and src.endswith("\n")
            and not src.endswith("\n\n")
        )
    src = (SCRIPTS / "v3009_b1.py").read_text()
    assert 'spec_from_file_location("v3009_driver"' in src and 'v3009_driver.py", "w"' not in src
    r = subprocess.run(
        ["git", "diff", "--quiet", "HEAD", "--", "validation/scripts/nuclear/v3009_driver.py"],
        cwd=ROOT,
        check=False,
    )
    assert r.returncode == 0  # the driver is untouched (read-only import)


# -- 7b. B1 clarification 3: batch realisation ------------------------------------------------
def test_batch_table_per_command(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    monkeypatch.setenv(
        "IONMC_CACHE_DIR", str(tmp_path)
    )  # rebuild_digest refuses an unset cache (CI has none)
    assert [B.batches_for(n) for n in (20, 300, 3000, 30000)] == [2, 6, 60, 600]
    got: list[tuple[str, int, int]] = []

    budgets: list[Any] = []

    def fake_make(case: Any, n: int, nb: int, seed: int, **k: Any) -> Any:
        got.append((case[0], n, nb))
        budgets.append(k.get("memory_budget"))
        return types.SimpleNamespace(
            run=types.SimpleNamespace(memory_budget_bytes=k.get("memory_budget"))
        )

    monkeypatch.setattr(B, "make_eff", fake_make)
    monkeypatch.setattr(B, "host_gate", lambda: ("a" * 40, "t" * 40))
    monkeypatch.setattr(B, "require_attempt", lambda *a, **k: None)
    monkeypatch.setattr(B, "require_planned", lambda *a, **k: None)
    monkeypatch.setattr(B, "common", lambda *a, **k: {})
    monkeypatch.setattr(B, "write_record", lambda *a, **k: "x")
    monkeypatch.setattr(D, "eff_digest", lambda e: "d")
    monkeypatch.setattr(
        B, "measure_par_stat", lambda eff, side, z, n, nb: {"n": n, "n_batches": nb}
    )
    for side, n in (("python", 3000), ("warp", 30000)):
        got.clear()
        B.host_par_stat(side, 1, None)
        assert got == [("C", n, n // 50)] and budgets[-1] == 2**33
    B.host_par_stat("warp", 1, B.CONTROL)
    assert budgets[-1] == 2**33  # the same on the control side
    assert B.rebuild_digest("none", 1) == "d" and budgets[-1] == 2**33 and got[-1] == ("C", 100, 2)
    budgets.clear()
    monkeypatch.setattr(B, "cold_compile_seconds", lambda *a: {})

    def fake_perf(side: str, make: Any, seeds: Any, n: int, warm: int, sim_run: Any = None) -> Any:
        for nn in (warm, n, 300):
            make(nn, 1)
        return {}

    monkeypatch.setattr(B, "measure_perf", fake_perf)
    for side, n in (("python", 300), ("warp", 3000)):
        got.clear()
        B.host_perf(side, "c400", 1)
        assert [(x[1], x[2]) for x in got[:-1]] == [(20, 2), (n, n // 50), (300, 6)]
        assert got[-1][2] == n // 50  # the record's own eff
        assert set(budgets) == {None}  # PERF keeps the default memory budget


def test_t12_uses_super_batch_size_and_unequal_calibration() -> None:
    py = {**_stamp(_record(1, 3000)), "n_batches": 60, "super_batch_size": 300}
    wp_ = {**_stamp(_record(2, 30000)), "n_batches": 600, "super_batch_size": 3000}
    P = B.load_parity()
    seen: list[int] = []
    orig = P.t12_from_record

    def spy(rec: Any, r80: Any, hpb: int) -> Any:
        seen.append(hpb)
        return orig(rec, r80, hpb)

    P.t12_from_record = spy
    try:
        out = P.par_stat_pair(py, wp_)
    finally:
        P.t12_from_record = orig
    assert seen == [300, 3000]  # not n // n_batches (= 50 for both)

    def calibrations(x: Any) -> set[str]:
        if isinstance(x, dict):
            own = {x["calibration"]} if isinstance(x.get("calibration"), str) else set()
            return own.union(*(calibrations(v) for v in x.values()))
        return set()

    assert calibrations(out["t12"]) == {"studentized_bootstrap_t"}
    other = {**_stamp(_record(3, 3000)), "n_batches": 60, "super_batch_size": 300}
    assert calibrations(P.par_stat_pair(py, other)["t12"]) == {"studentized_permutation"}


def test_par_stat_super_batches() -> None:
    """10 super-batches (batch b -> b mod 10), N / 10 histories each; the sums equal the run totals;
    the 1e-12 self-check against QuantityResult.mean passes; T12 grading input has 10 rows."""
    P = B.load_parity()
    with pytest.MonkeyPatch.context() as mp:
        eff = H.c250(mp, n=100, n_batches=20, diag=False)
        cap = P.capture(eff, 100, backend="python")
        res = D._finish(eff, [cap["part"]])
        obs = P.par_stat_observables(res, 6, 100, 20)
        grid = {g.name: g for g in res.grids}
        bidd = np.asarray(grid[P.IDD_GRID].batch_energy_mev, dtype=np.float64)
        bidd = bidd.reshape(20, -1)
        idd = np.asarray(obs["idd"])
        assert idd.shape[0] == 10 and len(obs["fz_all"]) == 10 and len(obs["lat_m2"]) == 10
        for k in range(10):
            assert np.array_equal(
                idd[k], (bidd[k] + bidd[k + 10]) / 2
            )  # b mod 10 = k; rows per primary
        e_ref = np.asarray(grid[P.IDD_GRID].energy_mev, dtype=np.float64).reshape(-1)
        assert np.allclose(idd.mean(axis=0), e_ref, rtol=1e-12, atol=0.0)
        # planted: the former sum (twice the mean) fails the energy_mev self-check
        real = grid[P.IDD_GRID]
        half = bidd.mean(axis=0) / 2.0
        mp.setattr(type(real), "energy_mev", property(lambda self: half), raising=False)
        with pytest.raises(SystemExit, match="IDD mean differs from GridResult.energy_mev"):
            P.par_stat_observables(res, 6, 100, 20)
        with pytest.raises(SystemExit, match="multiples of 10"):
            P.par_stat_observables(res, 6, 100, 15)
        t12 = P.t12_from_record({"observables": obs}, 20.0, 10)
        assert "idd" in t12.arrays


# -- 8. the measurement kernels on the synthetic world (N = 4 / 8) --------------------------------
def test_measure_kernels_synthetic() -> None:
    with pytest.MonkeyPatch.context() as mp:
        ed = H.c250(mp, n=8, n_batches=4, trace=8)
        ep = H.c250(mp, n=8, n_batches=4, diag=False)
        hist = B.measure_par_hist(ed, ep, 8)
        assert hist["pass"], hist["python_vs_warp_diag_off"]
        assert hist["warp_diag_on_vs_off_bitwise"] == {"edep": True, "counter_rows": True}
        ep100 = H.c250(mp, n=100, n_batches=20, diag=False)
        st = B.measure_par_stat(ep100, "python", 6, 100, 20)
        assert st["cons2"]["n_violations"] == 0 and len(st["observables"]["idd"]) == 10
        P = B.load_parity()
        t12 = P.t12_from_record({"observables": st["observables"]}, 20.0, 2)
        assert (
            set(t12.arrays) >= {"idd", "fz_r25", "fz_r95", "dist_tail"}
            and "survival_0p9" in t12.scalars
        )

        def make(n: int, seed: int) -> Any:
            return H.c250(mp, n=n, n_batches=2, seed=seed, diag=False)

        seeds = {r: 20901700 + r for r in range(4)}
        for side in ("python", "warp"):
            out = B.measure_perf(side, make, seeds, 4, 2)
            assert len(out["repeats"]) == 3 and out["median_hist_s"] > 0.0


# -- 7c. B1 clarification 3 addendum 2: the grader rebuild reproduces the recorded digests ---------
@pytest.mark.skipif(
    os.environ.get("IONMC_LV_TIER") != "1", reason="LV tier: real table, validate only"
)
def test_rebuild_digest_matches_par_stat_configurations() -> None:
    """The effective-configuration digest keeps the histories per batch: the N = 100 / 2-batch
    rebuild equals the python (3000 / 60) and warp (30000 / 600) PAR-STAT digests; N = 20 / 2
    differs."""
    assert os.environ.get("IONMC_CACHE_DIR")
    digest = {
        (n, nb): D.eff_digest(
            B.make_eff(B.PC["c250"], n, nb, 1, memory_budget=B.PAR_STAT_MEMORY_BUDGET)
        )
        for n, nb in ((20, 2), (100, 2), (3000, 60), (30000, 600))
    }
    assert (
        digest[(100, 2)]
        == digest[(3000, 60)]
        == digest[(30000, 600)]
        == B.rebuild_digest("none", 1)
    )
    assert digest[(20, 2)] != digest[(100, 2)]
    ctl = D.eff_digest(B.make_eff(B.PC["c250"], 30000, 600, 1, control=B.CONTROL,
                                  memory_budget=B.PAR_STAT_MEMORY_BUDGET))  # fmt: skip
    assert ctl == B.rebuild_digest(B.CONTROL, 1) and ctl != digest[(100, 2)]


# -- 9. A-9: PAR-STAT-B (rows 19 / 20) ------------------------------------------------------------
def test_par_stat_b_table_argv_and_ledger(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    assert B.PAR_STAT_B_N == {"python": 12000, "warp": 30000} and B.ROWS_B == (19, 20)
    assert [B.batches_for(n) for n in (12000, 30000)] == [240, 600]
    assert B.seed_of(19, B.k_par_stat("python", 1)) == 20901911
    assert B.seed_of(20, B.k_par_stat("warp", 1)) == 20902011
    assert B.seed_of(20, B.k_par_stat("warp", 1, True)) == 20902091
    ents = B.planned_entries_b(1)
    assert [(e["r"], e["k"], e["side"], e["control"]) for e in ents] == [
        (19, 11, "python", None), (20, 11, "warp", None), (20, 91, "warp", B.CONTROL)]  # fmt: skip
    assert all(e["row_use"] == "PAR-STAT-B" and e["status"] == "planned" for e in ents)
    frozen = {
        x["seed"]
        for x in json.loads(
            (ROOT / "validation/results/nuclear/v3-009/seed-ledger.json").read_text()
        )["entries"]
    }
    old = {e["seed"] for e in B.planned_entries(1)}
    assert not {e["seed"] for e in ents} & (frozen | old)
    # argv: variant a is unchanged, variant b adds ``--variant b`` before the control
    py, s = D.HOST_PYTHON, B.SELF_REL
    e = {"cmd": "par-stat", "side": "python", "attempt": 1, "control": None, "variant": "b"}
    assert B.expected_argv_b1(e) == [py, s, "par-stat", "--side", "python", "--attempt", "1",
                                     "--variant", "b"]  # fmt: skip
    e = {"cmd": "par-stat", "side": "warp", "attempt": 1, "control": B.CONTROL, "variant": "b"}
    assert B.expected_argv_b1(e)[-4:] == ["--variant", "b", "--control", B.CONTROL]
    a = B.build_parser().parse_args(
        ["par-stat", "--side", "warp", "--attempt", "1", "--variant", "b", "--control", B.CONTROL]
    )
    assert a.variant == "b"
    assert (
        B.build_parser().parse_args(["par-stat", "--side", "warp", "--attempt", "1"]).variant == "a"
    )
    with pytest.raises(SystemExit):
        B.build_parser().parse_args(
            ["par-stat", "--side", "warp", "--attempt", "1", "--variant", "c"]
        )
    assert B.entry_of({"cmd": "par-stat", "attempt": 1, "side": "warp", "control": None,
                       "variant": "b"})["variant"] == "b"  # fmt: skip
    assert "variant" not in B.entry_of({"cmd": "par-stat", "attempt": 1, "side": "warp"})
    assert B.planned_record_names(19, 1) == ["par-stat-b-python-attempt-1.json"]
    assert B.planned_record_names(20, 1) == [
        "par-stat-b-warp-attempt-1.json", "par-stat-b-warp-control-attempt-1.json"]  # fmt: skip
    assert B.planned_record_names(15, 1) == ["par-stat-python-attempt-1.json"]  # unchanged
    # ledger: the old 21 entries are untouched and first; the three B entries are appended
    monkeypatch.setattr(B, "B1_DIR", tmp_path)
    monkeypatch.setattr(B, "LEDGER_B1", tmp_path / "seed-ledger-b1.json")
    doc = B.ledger_doc()
    assert doc["rows"] == [14, 15, 16, 17, 18, 19, 20] and len(doc["entries"]) == 24
    assert doc["entries"][:21] == B.planned_entries(1) and doc["entries"][21:] == ents
    assert not any(x["r"] in (19, 20) for x in B.ledger_doc(attempt=1)["entries"][:21])
    B.cmd_ledger()
    again = (tmp_path / "seed-ledger-b1.json").read_bytes()
    B.cmd_ledger()
    assert (tmp_path / "seed-ledger-b1.json").read_bytes() == again
    committed = json.loads(
        (ROOT / "validation/results/nuclear/v3-009/b1/seed-ledger-b1.json").read_text()
    )
    att1 = [x for x in committed["entries"] if x["attempt"] == 1]  # later attempts follow
    assert [(x["seed"], x["r"]) for x in att1[21:]] == [(e["seed"], e["r"]) for e in ents]
    B.require_planned(19, 1, [20901911])
    B.require_planned(20, 1, [20902011, 20902091])
    with pytest.raises(SystemExit, match="not a planned ledger entry"):
        B.require_planned(19, 1, [20902011])


def test_par_stat_b_host_batches_and_records(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    got: list[tuple[str, int, int]] = []
    budgets: list[Any] = []
    written: list[tuple[int, str, dict[str, Any]]] = []
    gated: list[int] = []

    def fake_make(case: Any, n: int, nb: int, seed: int, **k: Any) -> Any:
        got.append((case[0], n, nb))
        budgets.append(k.get("memory_budget"))
        return types.SimpleNamespace(run=types.SimpleNamespace(memory_budget_bytes=2**33))

    monkeypatch.setattr(B, "make_eff", fake_make)
    monkeypatch.setattr(B, "host_gate", lambda: ("a" * 40, "t" * 40))
    monkeypatch.setattr(B, "require_attempt", lambda row, *a, **k: gated.append(row))
    monkeypatch.setattr(B, "require_planned", lambda *a, **k: None)
    monkeypatch.setattr(B, "common", lambda cmd, row, *a, **k: {"row": row, **k})
    monkeypatch.setattr(B, "write_record", lambda row, stem, rec: written.append((row, stem, rec)))
    monkeypatch.setattr(D, "eff_digest", lambda e: "d")
    monkeypatch.setattr(
        B,
        "measure_par_stat",
        lambda eff, side, z, n, nb: {"n": n, "n_batches": nb,
                                     "super_batch_size": n // 10, "memory_budget_bytes": 2**33},
    )  # fmt: skip
    B.host_par_stat("python", 1, None, "b")
    B.host_par_stat("warp", 1, None, "b")
    B.host_par_stat("warp", 1, B.CONTROL, "b")
    assert got == [("C", 12000, 240), ("C", 30000, 600), ("C", 30000, 600)]
    assert set(budgets) == {2**33} and gated == [19, 20, 20]
    assert [(w[0], w[1]) for w in written] == [
        (19, "par-stat-b-python-attempt-1"),
        (20, "par-stat-b-warp-attempt-1"),
        (20, "par-stat-b-warp-control-attempt-1"),
    ]
    assert all(w[2]["variant"] == "b" for w in written)
    assert [w[2]["super_batch_size"] for w in written] == [1200, 3000, 3000]
    assert all(w[2]["memory_budget_bytes"] == 2**33 for w in written)
    written.clear()
    B.host_par_stat("python", 1, None)  # variant a: unchanged names, rows, no variant key
    assert written[0][:2] == (15, "par-stat-python-attempt-1") and "variant" not in written[0][2]
    assert got[-1] == ("C", 3000, 60)


def test_par_stat_b_grade_and_summary(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(B, "B1_DIR", tmp_path)
    monkeypatch.setattr(B, "rebuild_digest", lambda control, seed: RB(control))
    # synthetic grade bytes cannot hash to the committed pins
    monkeypatch.setattr(B, "B1_PINNED_SHA256", {"par-stat-b-grade-attempt-1.json": ANY})
    P = B.load_parity()
    recs = {
        "par-stat-b-python-attempt-1.json": _stamp(_record(1, 12000), row=19, variant="b",
                                                   n_batches=240, super_batch_size=1200),
        "par-stat-b-warp-attempt-1.json": _stamp(_record(2, 30000), row=20, variant="b",
                                                 n_batches=600, super_batch_size=3000),
        "par-stat-b-warp-control-attempt-1.json": _stamp(_record(3, 30000, scale=1.10), eff="ctl",
                                                         row=20, variant="b", n_batches=600,
                                                         super_batch_size=3000),
    }  # fmt: skip
    with pytest.raises(SystemExit, match="no committed record par-stat-b-python"):
        B.cmd_par_stat_grade(1, "b")
    for name, r in recs.items():
        (tmp_path / name).write_text(json.dumps(r))
    seen: list[int] = []
    orig = P.t12_from_record

    def spy(rec: Any, r80: Any, hpb: int) -> Any:
        seen.append(hpb)
        return orig(rec, r80, hpb)

    monkeypatch.setattr(P, "t12_from_record", spy)
    rc = B.cmd_par_stat_grade(1, "b")
    assert seen[:2] == [1200, 3000] and set(seen) == {1200, 3000}  # unequal-structure calibration
    grade = json.loads((tmp_path / "par-stat-b-grade-attempt-1.json").read_text())
    assert (
        grade["variant"] == "b"
        and grade["attempt"] == 1
        and rc == (0 if grade["verdict"] == "PASS" else 1)
    )
    assert not (tmp_path / "par-stat-grade-attempt-1.json").exists()
    assert grade["provenance"]["eff_digest_control"] == "ctl"
    # variant a still reads (and writes) the unprefixed names
    with pytest.raises(SystemExit, match="no committed record par-stat-python"):
        B.cmd_par_stat_grade(1)
    # a PASS needs the control to FAIL: a passing control pair is the STOP status
    (tmp_path / "par-stat-b-warp-control-attempt-1.json").write_text(
        json.dumps(
            _stamp(
                _record(4, 30000),
                eff="ctl",
                row=20,
                variant="b",
                n_batches=600,
                super_batch_size=3000,
            )
        )  # fmt: skip
    )
    (tmp_path / "par-stat-b-grade-attempt-1.json").unlink()  # a grade file is never overwritten
    B.cmd_par_stat_grade(1, "b")
    stop = json.loads((tmp_path / "par-stat-b-grade-attempt-1.json").read_text())
    assert stop["verdict"] == "FAIL" and stop["status"] == "STOP: PAR-STAT non-discriminating"
    # the summary lists the grade records and the variant of each par-stat record
    led = B.ledger_doc()
    text = B.render_summary(
        {"par-stat-b-python-attempt-1.json": {**recs["par-stat-b-python-attempt-1.json"],
                                              "cmd": "par-stat"},
         "par-stat-python-attempt-1.json": {"cmd": "par-stat", "row": 15, "verdict": "RECORDED"}},
        led,
        {"par-stat-b-grade-attempt-1.json": stop},
    )  # fmt: skip
    assert "## Grade records" in text and "variant b" in text and "variant a" in text
    assert (
        "`par-stat-b-grade-attempt-1.json`: attempt 1, variant b, verdict FAIL, status STOP" in text
    )
    assert "## Grade records" not in B.render_summary({}, led)


def test_bind_planned_names_rows_19_20(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(B, "B1_DIR", tmp_path)
    monkeypatch.setattr(B, "LEDGER_B1", tmp_path / "seed-ledger-b1.json")
    B.cmd_ledger()
    gen = tmp_path / "gen"
    gen.mkdir()
    monkeypatch.setattr(D, "generated_dir", lambda: gen)
    monkeypatch.setattr(D, "host_records_dir", lambda: tmp_path / "hr")
    expected = {
        19: ["par-stat-b-python-attempt-1.json"],
        20: ["par-stat-b-warp-attempt-1.json", "par-stat-b-warp-control-attempt-1.json"],
    }
    for row, names in expected.items():
        with pytest.raises(SystemExit, match=f"missing host artifact {names[0]} \\(row {row}"):
            B.cmd_bind(row, 1)


# -- 9b. LV tier: validate-only builds of the PAR-STAT-B configurations ---------------------------
@pytest.mark.skipif(
    os.environ.get("IONMC_LV_TIER") != "1", reason="LV tier: real table, validate only"
)
def test_par_stat_b_configurations_validate_and_match_rebuild() -> None:
    """The python (12000 / 240) and warp (30000 / 600) PAR-STAT-B configurations pass ``validate``
    (240 batches: accumulators below 2^33 bytes) and carry the digest of the grader's N = 100
    rebuild; the control carries the control digest."""
    assert os.environ.get("IONMC_CACHE_DIR")
    for side in ("python", "warp"):
        n = B.PAR_STAT_B_N[side]
        eff = B.make_eff(
            B.PC["c250"], n, B.batches_for(n), 1, memory_budget=B.PAR_STAT_MEMORY_BUDGET
        )
        assert D.eff_digest(eff) == B.rebuild_digest("none", 1)
    ctl = B.make_eff(B.PC["c250"], 30000, B.batches_for(30000), 1, control=B.CONTROL,
                     memory_budget=B.PAR_STAT_MEMORY_BUDGET)  # fmt: skip
    assert D.eff_digest(ctl) == B.rebuild_digest(B.CONTROL, 1)


# -- 10. fix round 11: strict JSON, README byte equality, ledger header ---------------------------
def test_dumps_is_strict_json() -> None:
    def refuse(tok: str) -> Any:
        raise ValueError(tok)

    obj = {"a": float("nan"), "b": [1.0, float("inf")], "c": {"d": (float("-inf"), 2.0)}}
    out = B.dumps(obj)
    assert out.endswith("}\n") and not out.endswith("\n\n")
    got = json.loads(out, parse_constant=refuse)  # a strict parser accepts it
    assert got == {"a": None, "b": [1.0, None], "c": {"d": [None, 2.0]}}
    npobj = {"x": np.array([1.0, np.nan]), "y": np.float64("nan"), "z": np.float32("inf")}
    assert json.loads(B.dumps(npobj), parse_constant=refuse) == {
        "x": [1.0, None],
        "y": None,
        "z": None,
    }
    # readers turn null back into NaN
    P = B.load_parity()
    obs = {"idd": [[1.0, 2.0]], "fz_all": [[[1.0, 2.0]]], "lat_m2": [[[None, 1.0]] * 2]}
    obs |= {"r80_mm": [1.0], "r20_minus_r80_mm": [1.0], "total_deposit_mev": [1.0]}
    rec = {"observables": obs}
    t = P.t12_from_record(rec, 1.0, 1)
    assert t.arrays["idd"].dtype == np.float64
    lat = t.scalars["lat_m2_z1_0p5"]  # built from the null-bearing lat_m2 plane
    assert lat.dtype == np.float64 and np.isnan(lat).all()
    assert all(t.scalars[k].dtype == np.float64 for k in t.scalars if k.startswith("lat_m2_"))


def test_strict_token_count_and_summary_limitation() -> None:
    assert B._strict_token_count('{"a": [NaN, 1.0, Infinity], "b": -Infinity}') == 3
    assert B._strict_token_count(B.dumps({"a": float("nan")})) == 0
    text = B.render_summary({"par-stat-python-attempt-1.json": {"cmd": "par-stat"}}, B.ledger_doc(),
                            None, {"par-stat-python-attempt-1.json": 11})  # fmt: skip
    assert (
        "`par-stat-python-attempt-1.json`: 11 non-standard JSON tokens (NaN) in observables/lat_m2"
        in text
    )
    assert "later records write null" in text and "## Limitations" in text


def test_committed_readme_is_the_rendered_summary() -> None:
    b1 = ROOT / "validation/results/nuclear/v3-009/b1"
    files = [f for f in sorted(b1.glob("*-attempt-*.json"))
             if f.name.split("-")[0] in ("par", "perf") and "grade" not in f.name]  # fmt: skip
    recs = {f.name: json.loads(f.read_text()) for f in files}
    nonstd = {f.name: B._strict_token_count(f.read_text()) for f in files}
    grades = {f.name: json.loads(f.read_text()) for f in sorted(b1.glob("*grade-attempt-*.json"))}
    ledger = json.loads((b1 / "seed-ledger-b1.json").read_text())
    text = B.render_summary(recs, ledger, grades, nonstd)
    assert text == B.render_summary(recs, ledger, grades, nonstd)
    assert (b1 / "README.md").read_bytes() == text.encode()


def test_committed_ledger_rows_header() -> None:
    committed = json.loads(
        (ROOT / "validation/results/nuclear/v3-009/b1/seed-ledger-b1.json").read_text()
    )
    assert committed["rows"] == [14, 15, 16, 17, 18, 19, 20] == B.ledger_doc()["rows"]


# -- 11. fix round 13: null-safe observables and bind of a legacy NaN-token record ---------------
def _null_obs(**over: Any) -> dict[str, Any]:
    rec = _stamp(_record(1, 3000))
    rec["observables"] = {**rec["observables"], **over}
    return rec


def test_null_observables_are_nan_not_type_errors() -> None:
    P = B.load_parity()
    for key in ("r80_mm", "r20_minus_r80_mm", "total_deposit_mev"):
        rec = _null_obs(**{key: [1.0, None, 2.0]})
        t = P.t12_from_record(rec, 250.0, 300)
        arr = t.scalars[key]
        assert arr.dtype == np.float64 and np.isnan(arr[1]) and arr[0] == 1.0
    py = _null_obs(r80_fix_own=None)
    out = P.par_stat_pair(py, _stamp(_record(2, 30000)))  # fail closed, no TypeError
    assert out["pass"] is False and "not finite" in out["error"]
    assert P.par_stat_pair(_null_obs(r80_fix_own=float("nan")), py)["pass"] is False


def test_bind_legacy_nan_token_destination(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _, b1 = _bind_world(tmp_path, monkeypatch)
    assert B.cmd_bind(14, 1) == 0
    dest = b1 / "par-hist-c250-attempt-1.json"
    doc = json.loads(dest.read_text())
    doc["legacy_plane"] = None
    # the reconstructed record (null) equals the legacy file (bare NaN token): re-bind is a no-op
    orig_dumps = B.dumps
    monkeypatch.setattr(
        B,
        "dumps",
        lambda o: orig_dumps(
            {**o, "legacy_plane": None} if "content_sha256" in o and o.get("case") == "c250" else o
        ),
    )
    legacy = orig_dumps(doc).replace('"legacy_plane": null', '"legacy_plane": NaN')
    assert "NaN" in legacy
    dest.write_text(legacy)
    before = dest.read_bytes()
    assert B.cmd_bind(14, 1) == 0
    assert dest.read_bytes() == before and b"NaN" in before
    dest.write_text(legacy.replace('"verdict": "PASS"', '"verdict": "FAIL"'))
    with pytest.raises(SystemExit, match="already committed and differs"):
        B.cmd_bind(14, 1)


# -- 11. fix round 14: planned-command check independent of option order --------------------------
def test_executed_argv_accepts_option_order_and_refuses_changes(tmp_path: Path) -> None:
    planned = B.expected_argv_b1(
        {"cmd": "par-stat", "side": "python", "attempt": 1, "variant": "b"}
    )
    assert planned[-4:] == ["--attempt", "1", "--variant", "b"]
    swapped = [*planned[:5], "--variant", "b", "--attempt", "1"]
    hr = tmp_path / "host-run-records"
    hr.mkdir()
    (hr / "RUN-x.json").write_text(json.dumps({"argv": swapped}))
    assert B.executed_argv("RUN-x", hr, planned) == swapped  # same command, options reordered
    (hr / "RUN-y.json").write_text(json.dumps({"argv": planned}))
    assert B.executed_argv("RUN-y", hr, planned) == planned
    for bad in (
        [*planned[:-1], "a"],  # variant a instead of b
        [*planned, "--control", "sigma_r_x1p10"],  # an extra option
        planned[:-2],  # a missing option
        [*planned[:4], "warp", *planned[5:]],  # another side
    ):
        (hr / "RUN-z.json").write_text(json.dumps({"argv": bad}))
        with pytest.raises(SystemExit, match="did not execute the planned command"):
            B.executed_argv("RUN-z", hr, planned)
    assert (
        B.executed_argv("RUN-none", hr, planned) == planned
    )  # the driver refuses a missing record
    with pytest.raises(SystemExit, match="not a host invocation"):
        B.canonical_argv([*planned, "--dangling"])


# -- 12. fix rounds 15/16: the legacy comparison accepts the NaN -> null value-token change only ---
def test_canonical_bytes_is_nan_to_null_only(tmp_path: Path) -> None:
    esc = "x" + chr(92) + chr(34) + "NaN y"  # a string with an escaped quote before NaN
    rec = {"a": [1.0, None, 2.0], "b": {"c": None}, "z": "value is null here", "q": esc}
    strict = B.dumps(rec)
    legacy = strict.replace(" null,", " NaN,").replace(" null\n", " NaN\n")  # value tokens only
    assert legacy.count("NaN") == 3 and legacy != strict
    f = tmp_path / "legacy.json"
    f.write_bytes(legacy.encode())
    assert B._canonical_bytes(f) == strict.encode()  # the only accepted difference
    f.write_bytes(strict.encode())
    assert B._canonical_bytes(f) == strict.encode()
    for altered in (
        legacy.replace("NaN", "Infinity", 1),  # another non-finite token
        legacy.replace("NaN", "-Infinity", 1),
        strict.replace("\n", "", 1),  # formatting
        strict.replace("\n", "\r\n"),  # line endings are bytes too
        strict.replace("1.0", "1.00", 1),  # a numeric spelling
        strict.replace("value is null here", "value is NaN here"),  # inside a string: untouched
        strict.replace("NaN y", "null y"),  # after an escaped quote, inside the string: untouched
        B.dumps({"b": {"c": None}, "a": [1.0, None, 2.0]}),
    ):
        f.write_bytes(altered.encode())
        assert B._canonical_bytes(f) != strict.encode(), altered
    assert B._nan_to_null(b'{"s": "a NaN b", "v": NaN, "w": [NaN,NaN], "t": "NaN"}') == (
        b'{"s": "a NaN b", "v": null, "w": [null,null], "t": "NaN"}'
    )
    assert B._nan_to_null(b"xNaN NaNx [NaN]") == b"xNaN NaNx [null]"  # value positions only


# -- 11. A-13 item (12) / clarification 3: B1-R support (synthetic; no host job, no real table) --
CAND = "a12-k"
TREE_OLD, TREE_NEW = "t" * 40, "f272f9f96a68b1c45bab835561b75fe80cb76a0c"


TABLE_ID, CODE_SHA = "tbl-1", "c" * 40


def _ledger_rows(root: Path, names: list[str], monkeypatch: pytest.MonkeyPatch) -> None:
    """Consumed seed-ledger entries of ``names`` with the digest of their current bytes (perf: the
    warp record's digest, as ``cmd_bind`` leaves it) and pins of the perf-python records."""
    f = root / "seed-ledger-b1.json"
    doc = json.loads(f.read_text()) if f.is_file() else {"entries": []}
    for name in sorted(names):  # perf-python sorts before perf-warp
        m = B._RECORD_NAME.fullmatch(name)
        assert m is not None
        kind, part, a = m.group(1), m.group(2), int(m.group(3))
        if kind == "perf-python":
            monkeypatch.setitem(
                B.B1_PINNED_SHA256, name, B.sha256_bytes((root / name).read_bytes())
            )
        row = {"par-hist": 14, "par-fn": 18, "par-stat": 15, "par-stat-b": 19}.get(kind, 17)
        if kind.startswith("par-stat") and part != "python":
            row += 1
        key = {
            "r": row, "attempt": a,
            "case": part if kind == "par-hist" or kind.startswith("perf") else None,
            "control": "x" if part == "warp-control" else None,
        }  # fmt: skip
        doc["entries"] = [e for e in doc["entries"] if any(e[k] != v for k, v in key.items())]
        doc["entries"].append(
            {
                **key,
                "status": "consumed",
                "record_sha256": B.sha256_bytes((root / name).read_bytes()),
            }
        )
    f.write_text(json.dumps(doc))


def _write_row_evidence(
    root: Path, row: int, attempt: int, tree: str, verdict: str = "PASS", cand: bool = False
) -> None:
    """EVERY planned record of ``row`` at ``attempt`` (control records FAIL by design) and, for the
    graded rows, a grade with the key set of the real writers (attempt, variant, provenance /
    code_sha, cases), bound to the records."""
    recs: dict[str, dict[str, Any]] = {}
    for name in B.planned_record_names(row, attempt):
        rec: dict[str, Any] = {
            "row": row, "attempt": attempt, "src_ionmc_tree": tree, "code_sha": CODE_SHA,
            "table_id": TABLE_ID, "eff_digest": "ctl-d" if "control" in name else "d",
            "verdict": "FAIL" if "control" in name else verdict,
        }  # fmt: skip
        if cand:
            rec["ion_candidate"] = {"name": CAND}
        recs[name] = rec
        (root / name).write_text(json.dumps(rec))
    if row in B.GRADE_FILES:
        grade: dict[str, Any] = {"attempt": attempt, "verdict": verdict}
        if row == 17:
            grade.update(code_sha=CODE_SHA, cases={c: {} for c in B.PERF_CASES})
            grade["provenance"] = {
                "code_sha": CODE_SHA, "src_ionmc_tree": tree, "table_id": TABLE_ID,
                "ion_candidate": CAND if cand else "none",
                "eff_digest": {c: {"python": "d", "warp": "d"} for c in B.PERF_CASES},
            }  # fmt: skip
        else:
            grade["provenance"] = {
                "code_sha": CODE_SHA, "src_ionmc_tree": tree, "table_id": TABLE_ID,
                "eff_digest": "d", "eff_digest_control": "ctl-d",
                **({"ion_candidate": CAND} if cand else {}),
            }  # fmt: skip
            if row in (19, 20):
                grade["variant"] = "b"
        (root / B.GRADE_FILES[row].format(a=attempt)).write_text(json.dumps(grade))


def _b1r_root(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, *, cause: bool = True) -> Path:
    """Complete PASS attempt-1 evidence of every B1-R row on the old tree; cause record optional."""
    monkeypatch.setattr(B, "src_tree", lambda rev="HEAD": TREE_NEW)
    for row in B.B1R_ROWS:
        _write_row_evidence(tmp_path, row, 1, TREE_OLD)
    if cause:
        _write_cause(tmp_path)
    return tmp_path


def _cause_doc(**over: Any) -> dict[str, Any]:
    doc: dict[str, Any] = {
        "phase": "B1-R", "amendment": "A-13 (12)", "attempt": 2, "src_change": B.B1R_SRC_CHANGE,
        "cause": B.B1R_CAUSE, "src_ionmc_tree": TREE_NEW,
        "attempt1_trees": {str(r): TREE_OLD for r in B.B1R_ROWS},
    }  # fmt: skip
    doc.update(over)
    return doc


def _write_cause(root: Path, **over: Any) -> None:
    (root / "b1r-cause-attempt-2.json").write_text(json.dumps(_cause_doc(**over)))


def test_b1r_argv_round_trip_and_none_is_unchanged() -> None:
    p, py, s = B.build_parser(), D.HOST_PYTHON, B.SELF_REL
    ent = [
        ({"cmd": "par-fn-record", "attempt": 2}, ["par-fn-record", "--attempt", "2"]),
        ({"cmd": "par-hist", "case": "c250", "attempt": 2},
         ["par-hist", "--case", "c250", "--attempt", "2"]),
        ({"cmd": "par-stat", "side": "warp", "attempt": 2, "variant": "b", "control": B.CONTROL},
         ["par-stat", "--side", "warp", "--attempt", "2", "--variant", "b",
          "--control", B.CONTROL]),
        ({"cmd": "perf", "side": "python", "case": "o400", "attempt": 2},
         ["perf", "--side", "python", "--case", "o400", "--attempt", "2"]),
    ]  # fmt: skip
    for entry, tail in ent:
        none = B.expected_argv_b1(entry)
        assert none == [py, s, *tail] and "--ion-candidate" not in none
        k = B.expected_argv_b1({**entry, "ion_candidate": CAND})
        assert k == [*none, "--ion-candidate", CAND]
        ns = p.parse_args(k[2:])
        assert ns.ion_candidate == CAND and p.parse_args(none[2:]).ion_candidate == "none"
        assert ("--ion-candidate", CAND) == tuple(
            B.canonical_argv(k)[3 + 2 * sorted(x for x in k[3::2]).index("--ion-candidate") :][:2]
        )
    with pytest.raises(SystemExit):
        p.parse_args(
            ["perf", "--side", "warp", "--case", "he220", "--attempt", "2", "--ion-candidate", "x"]
        )
    cc = p.parse_args(
        ["cold-compile", "--case", "c400", "--seed", "1", "--cache", "x", "--ion-candidate", CAND]
    )
    assert cc.ion_candidate == CAND
    assert (
        B.entry_of({"cmd": "perf", "attempt": 2, "case": "c400", "side": "warp"}).get(
            "ion_candidate"
        )
        is None
    )
    rec = {
        "cmd": "perf",
        "attempt": 2,
        "case": "c400",
        "side": "warp",
        "ion_candidate": {"name": CAND},
    }
    assert B.entry_of(rec)["ion_candidate"] == CAND
    assert B.expected_argv_b1(B.entry_of(rec))[-2:] == ["--ion-candidate", CAND]


def test_make_eff_candidate_path_passes_table_and_extra(monkeypatch: pytest.MonkeyPatch) -> None:
    from ionmc import config as cfg

    seen: list[tuple[Any, ...]] = []

    class Stop(Exception):
        pass

    def spy(*args: Any) -> Any:
        seen.append(args)
        raise Stop

    monkeypatch.setattr(D, "build_config", spy)
    for cand in ("none", CAND):
        with pytest.raises(Stop):
            B.make_eff(B.PC["c250"], 20, 2, 7, candidate=cand)
    assert seen[0][4:] == (D.EVIDENCE_TABLE_ID, D.EVIDENCE_PHYSICS_EXTRA)
    assert seen[1][4] == cfg.A13_CANDIDATE_TABLE_ID
    assert seen[1][5] == {**D.EVIDENCE_PHYSICS_EXTRA, "nuclear_ion_candidate": CAND}
    with pytest.raises(SystemExit, match="ion-candidate"):
        B.make_eff(B.PC["c250"], 20, 2, 7, candidate="other")


def test_b1r_common_fields(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(D, "thread_probe", lambda: {})
    monkeypatch.setattr(D, "observed_host_env", lambda: {})
    monkeypatch.setattr(B, "versions", lambda: {})
    monkeypatch.setattr(B, "hardware", lambda: {})
    cand = {"name": CAND, "table_id": "K"}
    eff = types.SimpleNamespace(ion_nuclear=types.SimpleNamespace(
        table=types.SimpleNamespace(table_id="K"),
        summary=lambda: {"ion_candidate": cand, "npz_sha256": "n" * 64}))  # fmt: skip
    base = B.common("perf", 17, "a" * 40, "t", 1)
    assert (
        base["table_id"] == D.EVIDENCE_TABLE_ID
        and "ion_candidate" not in base
        and "phase" not in base
    )
    assert B.common("perf", 17, "a" * 40, "t", 1, eff=eff)["table_id"] == "K"
    r = B.common("perf", 17, "a" * 40, "t", 2, eff=eff, candidate=CAND)
    assert r["ion_candidate"] == cand and r["npz_sha256"] == "n" * 64 and r["phase"] == "B1-R"
    assert set(r) - set(base) == {"ion_candidate", "npz_sha256", "phase"}
    assert "source" not in r


def test_b1r_attempt_gate(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    root = _b1r_root(tmp_path, monkeypatch, cause=False)
    for row in B.B1R_ROWS:  # no cause file
        with pytest.raises(SystemExit, match="b1r-cause-attempt-2"):
            B.require_attempt(row, 2, root, candidate=CAND)
    _write_cause(root)
    monkeypatch.setattr(B, "B1R_SRC_TREE", TREE_NEW)
    for row in B.B1R_ROWS:  # attempt-1 PASS rows are admitted
        B.require_attempt(row, 2, root, candidate=CAND)
    for row in (15, 16):
        with pytest.raises(SystemExit, match="not a B1-R row"):
            B.require_attempt(row, 2, root, candidate=CAND)
    with pytest.raises(SystemExit, match="B1-R only"):
        B.require_attempt(14, 1, root, candidate=CAND)
    with pytest.raises(SystemExit, match="needs --ion-candidate a12-k"):
        B.require_attempt(14, 2, root)  # "none" is refused where the cause record exists
    with pytest.raises(SystemExit, match="ion-candidate"):
        B.require_attempt(14, 2, root, candidate="other")
    monkeypatch.setattr(
        B, "src_tree", lambda rev="HEAD": TREE_OLD
    )  # tree == attempt-1 tree / not the cause tree
    with pytest.raises(SystemExit, match="not the B1-R tree"):
        B.require_attempt(14, 2, root, candidate=CAND)
    monkeypatch.setattr(B, "src_tree", lambda rev="HEAD": TREE_NEW)
    monkeypatch.setattr(B, "B1R_SRC_TREE", TREE_OLD)  # a tree other than 5a0435ad's
    with pytest.raises(SystemExit, match="not the B1-R tree"):
        B.require_attempt(14, 2, root, candidate=CAND)
    monkeypatch.setattr(B, "B1R_SRC_TREE", TREE_NEW)
    for f in root.glob("*-attempt-1.json"):  # attempt-1 record on the SAME tree
        d = json.loads(f.read_text())
        f.write_text(json.dumps({**d, "src_ionmc_tree": TREE_NEW}))
    with pytest.raises(SystemExit, match="unchanged"):
        B.require_attempt(14, 2, root, candidate=CAND)
    for f in root.glob("*-attempt-1.json"):
        d = json.loads(f.read_text())
        f.write_text(json.dumps({**d, "src_ionmc_tree": TREE_OLD}))
    (root / "par-hist-he150-attempt-2.json").write_text(json.dumps({"row": 14, "verdict": "PASS"}))
    with pytest.raises(SystemExit, match="already has an attempt-2"):
        B.require_attempt(14, 2, root, candidate=CAND)
    (root / "par-hist-he150-attempt-2.json").unlink()
    (root / "b1r-cause-attempt-2.json").write_text(json.dumps({"phase": "B1-R"}))
    with pytest.raises(SystemExit, match="amendment"):
        B.require_attempt(14, 2, root, candidate=CAND)
    with pytest.raises(SystemExit, match="4th failure"):
        B.require_attempt(14, 4, root, candidate=CAND)


@pytest.mark.parametrize(
    ("field", "over"),
    [
        ("phase", {"phase": "B1"}),
        ("amendment", {"amendment": "A-13 (11)"}),
        ("attempt", {"attempt": 3}),
        ("src_change", {"src_change": "x..y"}),
        ("cause", {"cause": "c"}),
        ("src_ionmc_tree", {"src_ionmc_tree": TREE_OLD}),
        ("attempt1_trees", {"attempt1_trees": {str(r): TREE_OLD for r in (14, 17, 18, 19)}}),
        ("attempt1_trees", {"attempt1_trees": [TREE_OLD]}),
        (
            "attempt1_trees",
            {"attempt1_trees": {**{str(r): TREE_OLD for r in B.B1R_ROWS}, "14": "z"}},
        ),
    ],
)
def test_b1r_cause_record_tampering_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, field: str, over: dict[str, Any]
) -> None:
    root = _b1r_root(tmp_path, monkeypatch, cause=False)
    monkeypatch.setattr(B, "B1R_SRC_TREE", TREE_NEW)
    _write_cause(root, **over)
    for row in B.B1R_ROWS:
        with pytest.raises(SystemExit, match=field):
            B.require_attempt(row, 2, root, candidate=CAND)


def test_b1r_cause_record_requires_pass_attempt1_records(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = _b1r_root(tmp_path, monkeypatch)
    monkeypatch.setattr(B, "B1R_SRC_TREE", TREE_NEW)
    B.require_attempt(14, 2, root, candidate=CAND)
    (root / "par-fn-attempt-1.json").write_text(  # host-record verdict (row 18)
        json.dumps({"row": 18, "verdict": "FAIL", "src_ionmc_tree": TREE_OLD})
    )
    with pytest.raises(SystemExit, match="attempt1_trees"):
        B.require_attempt(14, 2, root, candidate=CAND)
    (root / "par-fn-attempt-1.json").write_text(
        json.dumps({"row": 18, "verdict": "PASS", "src_ionmc_tree": TREE_OLD})
    )
    g = root / "perf-grade-attempt-1.json"
    g.write_text(json.dumps({**json.loads(g.read_text()), "verdict": "FAIL"}))  # grade verdict
    with pytest.raises(SystemExit, match="attempt1_trees"):
        B.require_attempt(14, 2, root, candidate=CAND)


def _b1r_attempt2_failed(
    root: Path, monkeypatch: pytest.MonkeyPatch, failed: tuple[int, ...]
) -> None:
    """Complete attempt-2 a12-k evidence on TREE_NEW: rows in ``failed`` FAIL, the others PASS."""
    for row in B.B1R_ROWS:
        _write_row_evidence(root, row, 2, TREE_NEW, "FAIL" if row in failed else "PASS", cand=True)
    if {19, 20} & set(failed):  # one grade shared by rows 19 and 20
        g = root / "par-stat-b-grade-attempt-2.json"
        g.write_text(json.dumps({**json.loads(g.read_text()), "verdict": "FAIL"}))


def test_b1r_attempt3_is_failure_only_and_needs_no_attempt3_cause(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = _b1r_root(tmp_path, monkeypatch)  # attempt-2 cause file present
    monkeypatch.setattr(B, "B1_DIR", root)
    monkeypatch.setattr(B, "LEDGER_B1", root / "seed-ledger-b1.json")
    tree3 = "n" * 40
    monkeypatch.setattr(B, "src_tree", lambda rev="HEAD": tree3)
    monkeypatch.setattr(B, "B1R_SRC_TREE", tree3)
    # without any attempt-2 FAIL record: both refuse (no attempt-3 cause file exists)
    for row in B.B1R_ROWS:
        with pytest.raises(SystemExit, match="FAIL record"):
            B.require_attempt(row, 3, root, candidate=CAND)
    with pytest.raises(SystemExit, match="FAIL record"):
        B.ledger_doc(None, 3, root, b1r=True)
    # attempt 2 all PASS: still refused
    _b1r_attempt2_failed(root, monkeypatch, ())
    with pytest.raises(SystemExit, match="FAIL record"):
        B.require_attempt(14, 3, root, candidate=CAND)
    with pytest.raises(SystemExit, match="FAIL record"):
        B.ledger_doc(None, 3, root, b1r=True)
    # attempt-2 FAIL of rows 14 and 18 only
    _b1r_attempt2_failed(root, monkeypatch, (14, 18))
    assert not (root / "b1r-cause-attempt-3.json").exists()
    B.require_attempt(14, 3, root, candidate=CAND)
    B.require_attempt(18, 3, root, candidate=CAND)
    for row in (17, 19, 20):  # PASSED at attempt 2
        with pytest.raises(SystemExit, match="FAIL record"):
            B.require_attempt(row, 3, root, candidate=CAND)
    doc = B.ledger_doc(None, 3, root, b1r=True)
    new = [e for e in doc["entries"] if e["attempt"] == 3]
    assert {e["r"] for e in new} == {14, 18}
    assert sorted(e["seed"] for e in new) == sorted(
        [20901403, 20901413, 20901423, 20901803, 20901813, 20901823]
    )
    # unchanged tree vs the failed attempt, a tree other than the pin, an existing attempt-3 record
    monkeypatch.setattr(B, "src_tree", lambda rev="HEAD": TREE_NEW)
    monkeypatch.setattr(B, "B1R_SRC_TREE", TREE_NEW)
    with pytest.raises(SystemExit, match="unchanged"):
        B.require_attempt(14, 3, root, candidate=CAND)
    monkeypatch.setattr(B, "src_tree", lambda rev="HEAD": tree3)
    monkeypatch.setattr(B, "B1R_SRC_TREE", TREE_OLD)
    with pytest.raises(SystemExit, match="not the B1-R tree"):
        B.require_attempt(14, 3, root, candidate=CAND)
    monkeypatch.setattr(B, "B1R_SRC_TREE", tree3)
    (root / "par-hist-he150-attempt-3.json").write_text(json.dumps({"row": 14, "verdict": "FAIL"}))
    with pytest.raises(SystemExit, match="already has an attempt-3"):
        B.require_attempt(14, 3, root, candidate=CAND)
    with pytest.raises(SystemExit, match="already have an attempt-3"):
        B.ledger_doc(None, 3, root, b1r=True)
    with pytest.raises(SystemExit, match="4th failure"):
        B.require_attempt(14, 4, root, candidate=CAND)


def test_b1r_ledger_plans_exactly_five_rows(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(B, "B1_DIR", tmp_path)
    monkeypatch.setattr(B, "LEDGER_B1", tmp_path / "seed-ledger-b1.json")
    B.cmd_ledger()
    before = json.loads((tmp_path / "seed-ledger-b1.json").read_text())["entries"]
    with pytest.raises(SystemExit, match="b1r-cause-attempt-2"):
        B.cmd_ledger(2, b1r=True)
    with pytest.raises(SystemExit, match="start at attempt 2"):
        B.ledger_doc(None, 1, tmp_path, b1r=True)
    _write_cause(tmp_path)
    with pytest.raises(
        SystemExit, match="--b1r"
    ):  # the plain attempt-2 ledger is refused once B1-R is on
        B.cmd_ledger(2)
    B.cmd_ledger(2, b1r=True)
    first = (tmp_path / "seed-ledger-b1.json").read_bytes()
    B.cmd_ledger(2, b1r=True)
    assert (tmp_path / "seed-ledger-b1.json").read_bytes() == first  # idempotent
    ents = json.loads(first)["entries"]
    new = [e for e in ents if e["attempt"] == 2]
    assert len(ents) == len(before) + 18 == len(new) + len(before)
    assert {e["r"] for e in new} == {14, 17, 18, 19, 20}
    got = sorted(e["seed"] for e in new)
    want = sorted(
        [20901402, 20901412, 20901422]  # PAR-HIST row 14
        + [20901802, 20901812, 20901822]  # PAR-FN row 18
        + [20901912, 20902012, 20902092]  # PAR-STAT-B: python, warp, control
        + [20901704, 20901705, 20901706, 20901714, 20901715, 20901716,
           20901724, 20901725, 20901726]  # PERF timed (warm-up 0/10/20 is shared, not re-added)
    )  # fmt: skip
    assert got == want and len(set(got)) == 18
    ctl = [e for e in new if e["control"]]
    assert [(e["r"], e["k"]) for e in ctl] == [(20, 92)]
    B.require_planned(18, 2, [20901802, 20901812, 20901822])
    B.require_planned(17, 2, [20901700, 20901704, 20901705, 20901706])


def test_b1r_grades_refuse_mixed_arms_and_overwrite(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    k = {"ion_candidate": {"name": CAND}, "table_id": "tab"}
    py, warp = _stamp(_record(1, 3000), **k), _stamp(_record(2, 30000), **k)
    ctl = _stamp(_record(3, 30000, scale=1.10), eff="ctl", **k)
    out = B.par_stat_grade(py, warp, ctl, RB)
    assert out["provenance"]["ion_candidate"] == CAND
    with pytest.raises(SystemExit, match="mix arms"):
        B.par_stat_grade(py, {**warp, "ion_candidate": None}, ctl, RB)
    with pytest.raises(SystemExit, match="mix arms"):
        B.par_stat_grade(py, warp, {**ctl, "table_id": "other"}, RB)
    seen: list[str] = []
    monkeypatch.setattr(
        B, "rebuild_digest", lambda control, seed, cand="none": (seen.append(cand), RB(control))[1]
    )
    B.par_stat_grade(py, warp, ctl)
    assert seen == [CAND] * 3  # the grader rebuild uses the records' arm
    base = {
        "code_sha": "a" * 40,
        "hardware": {"c": 1},
        "table_id": "tab",
        "src_ionmc_tree": "t" * 40,
    }
    hs = lambda s: [{"hist_s": 1.0 if s == "python" else 50.0}]  # noqa: E731
    recs = {(s, c): {**base, "ion_candidate": {"name": CAND}, "repeats": hs(s)}
            for c in B.PERF_CASES for s in ("python", "warp")}  # fmt: skip
    assert B.perf_grade(recs)["verdict"] == "PASS"
    recs[("warp", "c400")] = {**recs[("warp", "c400")], "ion_candidate": None}
    with pytest.raises(SystemExit, match="mix arms"):
        B.perf_grade(recs)
    # grade files are never overwritten (every attempt; attempt 1 on the committed copy below)
    monkeypatch.setattr(B, "B1_DIR", tmp_path)
    for s in ("python", "warp", "warp-control"):
        (tmp_path / f"par-stat-b-{s}-attempt-2.json").write_text(json.dumps(py))
    for c in B.PERF_CASES:
        for s in ("python", "warp"):
            (tmp_path / f"perf-{s}-{c}-attempt-2.json").write_text(json.dumps(py))
    (tmp_path / "par-stat-b-grade-attempt-2.json").write_text("{}")
    (tmp_path / "perf-grade-attempt-2.json").write_text("{}")
    with pytest.raises(SystemExit, match="already exists"):
        B.cmd_par_stat_grade(2, "b")
    with pytest.raises(SystemExit, match="already exists"):
        B.cmd_perf_grade(2)


def test_b1r_summary_accounting_split() -> None:
    led = B.ledger_doc()
    b1 = {
        "row": 14,
        "case": "he150",
        "attempt": 1,
        "seeds": [1],
        "n": 200,
        "verdict": "PASS",
        "wall_s": 7200.0,
    }
    r = {**b1, "attempt": 2, "phase": "B1-R", "wall_s": 3600.0 * 3.0}
    recs = {"par-hist-he150-attempt-1.json": b1}
    plain = B.render_summary(recs, led)
    assert "B1-R" not in plain  # no B1-R record: the README is unchanged
    recs["par-hist-he150-attempt-2.json"] = r
    s = B.render_summary(recs, led)
    assert (
        "2.000 h of the 6 h cap" in s
        and "3.000 h of the 4.0 h phase budget" in s
        and "STOP" not in s
    )
    recs["par-hist-c250-attempt-2.json"] = {**r, "wall_s": 3600.0 * 1.5}
    s = B.render_summary(recs, led)
    assert (
        "2.000 h of the 6 h cap" in s and "STOP: the 4.0 h B1-R" in s and "STOP: the 6 h" not in s
    )


def test_b1r_cause_command(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(B, "B1_DIR", tmp_path)
    root = _b1r_root(tmp_path, monkeypatch, cause=False)
    monkeypatch.setattr(B, "B1R_SRC_TREE", TREE_NEW)
    state = {"porcelain": ""}

    def fake_run(argv: list[str], **kw: Any) -> Any:
        out = state["porcelain"] if argv[1] == "status" else "c" * 40 + "\n"
        return subprocess.CompletedProcess(argv, 0, out, "")

    monkeypatch.setattr(B.subprocess, "run", fake_run)
    state["porcelain"] = " M src/x.py\n"
    with pytest.raises(SystemExit, match="dirty"):
        B.cmd_b1r_cause(2, root)
    state["porcelain"] = (
        "?? " + str(root / "b1r-cause-attempt-2.json") + "\n"
    )  # own output only: tolerated
    monkeypatch.setattr(B, "ROOT", root)
    state["porcelain"] = "?? b1r-cause-attempt-2.json\n"
    with pytest.raises(SystemExit, match="B1-R attempt must"):
        B.cmd_b1r_cause(1, root)
    B.cmd_b1r_cause(2, root)
    doc = json.loads((root / "b1r-cause-attempt-2.json").read_text())
    assert (
        doc["phase"] == "B1-R"
        and doc["amendment"] == "A-13 (12)"
        and doc["src_change"] == "ea14b449..5a0435ad"
    )
    assert (
        doc["src_ionmc_tree"] == TREE_NEW
        and doc["attempt1_trees"] == {str(r): TREE_OLD for r in B.B1R_ROWS}
        and doc["attempt"] == 2
    )
    assert (
        doc["cause"] == "A-13 selector commit, A-8 (d) condition (1)"
        and doc["code_sha"] == "c" * 40
    )
    assert "source" not in doc
    for row in B.B1R_ROWS:  # the written record admits the re-run
        B.require_attempt(row, 2, root, candidate=CAND)
    with pytest.raises(SystemExit, match="already exists"):
        B.cmd_b1r_cause(2, root)
    (root / "b1r-cause-attempt-2.json").unlink()
    monkeypatch.setattr(B, "B1R_SRC_TREE", "other")
    with pytest.raises(SystemExit, match="not the B1-R tree"):
        B.cmd_b1r_cause(2, root)
    monkeypatch.setattr(B, "B1R_SRC_TREE", TREE_NEW)
    for f in root.glob("*-attempt-1.json"):
        f.write_text(json.dumps({"row": 14, "src_ionmc_tree": TREE_NEW}))
    with pytest.raises(SystemExit, match="unchanged"):
        B.cmd_b1r_cause(2, root)
    for f in root.glob("*-attempt-1.json"):
        f.unlink()
    with pytest.raises(SystemExit, match="no committed attempt-1 record"):
        B.cmd_b1r_cause(2, root)


def _fake_table(tid: str, sig: float, other: float = 1.0) -> Any:
    arrays = {"grid_e_per_u": np.arange(5.0),  # not per-projectile
              "sigma_eff_mb": np.full((2, 3, 4), 1.0) * np.array([other, sig])[:, None, None],
              "chan_cdf": np.ones((2, 3))}  # fmt: skip
    return types.SimpleNamespace(table_id=tid, info={"npz_sha256": "sha-" + tid},
                                 projectiles=[(1, 1), (6, 12)],
                                 arrays=arrays)  # fmt: skip


def test_candidate_provenance_pass_and_failures() -> None:
    from ionmc import config as cfg

    kid = cfg.A13_CANDIDATE_TABLE_ID
    cand, base = _fake_table(kid, 2.0), _fake_table(D.EVIDENCE_TABLE_ID, 3.0)
    eff = types.SimpleNamespace(ion_nuclear=types.SimpleNamespace(table=_fake_table(kid, 2.0)))
    ok = B.candidate_provenance(eff, lambda: cand, lambda: base)
    assert ok["pass"] and ok["c12_equal_candidate_bitwise"] and ok["c12_differs_from_default"]
    assert ok["c12_arrays"] == ["chan_cdf", "sigma_eff_mb"]
    # the pack's table is B (default arrays): not equal to K
    eff_b = types.SimpleNamespace(
        ion_nuclear=types.SimpleNamespace(table=_fake_table(D.EVIDENCE_TABLE_ID, 3.0))
    )
    bad = B.candidate_provenance(eff_b, lambda: cand, lambda: base)
    assert (
        not bad["pass"]
        and not bad["id_and_sha_equal_candidate"]
        and not bad["c12_equal_candidate_bitwise"]
    )
    # K arrays identical to the default: the non-vacuity check fails
    same = B.candidate_provenance(eff, lambda: cand, lambda: _fake_table(D.EVIDENCE_TABLE_ID, 2.0))
    assert not same["pass"] and not same["c12_differs_from_default"]
    # same id, one 12C element changed
    t = _fake_table(kid, 2.0)
    t.arrays["sigma_eff_mb"] = t.arrays["sigma_eff_mb"].copy()
    t.arrays["sigma_eff_mb"][1, 0, 0] = 2.0 + 1e-15
    odd = B.candidate_provenance(types.SimpleNamespace(ion_nuclear=types.SimpleNamespace(table=t)),
                                 lambda: cand, lambda: base)  # fmt: skip
    assert not odd["c12_equal_candidate_bitwise"] and not odd["pass"]


def test_host_par_fn_candidate_provenance_sets_verdict(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """A False provenance sets verdict FAIL; the candidate is threaded to make_eff and common."""
    seen: list[Any] = []
    eff = types.SimpleNamespace(ion_nuclear=types.SimpleNamespace(
        table=types.SimpleNamespace(table_id="K"),
        summary=lambda: {"ion_candidate": {"name": CAND}, "npz_sha256": "n"}))  # fmt: skip
    monkeypatch.setattr(B, "host_gate", lambda: ("a" * 40, TREE_NEW))
    monkeypatch.setattr(B, "require_attempt", lambda *a, **k: seen.append(k.get("candidate")))
    monkeypatch.setattr(B, "require_planned", lambda *a: None)
    monkeypatch.setattr(B, "make_eff", lambda *a, **k: (seen.append(k.get("candidate")), eff)[1])
    monkeypatch.setattr(
        B, "par_fn_records", lambda attempt, make: {"n_rec": 20, "pass": True, "cases": {}}
    )
    monkeypatch.setattr(D, "eff_digest", lambda e: "d")
    monkeypatch.setattr(D, "thread_probe", lambda: {})
    monkeypatch.setattr(D, "observed_host_env", lambda: {})
    monkeypatch.setattr(B, "versions", lambda: {})
    monkeypatch.setattr(B, "hardware", lambda: {})
    monkeypatch.setattr(B, "ROOT", tmp_path)
    for good in (True, False):
        monkeypatch.setattr(B, "candidate_provenance", lambda e, good=good: {"pass": good})
        B.host_par_fn(2, CAND)
        rec = json.loads((tmp_path / B.GEN_REL / "18" / "par-fn-attempt-2.json").read_text())
        assert rec["verdict"] == ("PASS" if good else "FAIL") and rec["phase"] == "B1-R"
        assert set(rec["candidate_provenance"]) == set(B.PC)
        (tmp_path / B.GEN_REL / "18" / "par-fn-attempt-2.json").unlink()
    assert set(seen) == {CAND}


@pytest.mark.skipif(
    os.environ.get("IONMC_LV_TIER") != "1", reason="LV tier: real tables, validate only"
)
def test_lv_b1r_candidate_configurations_validate_and_digests() -> None:
    """Every B1-R job's K-arm configuration validates (also sigma_r_x1p10 + a12-k at memory 2^33);
    the K-arm eff_digest at N = 100 / 2 equals that at 30000 / 600 (A-9 addendum 2 binding for K)
    and differs from the B-arm digest.  Validate-only; nothing is transported."""
    assert os.environ.get("IONMC_CACHE_DIR")
    from ionmc import config as cfg

    for case in B.PC.values():  # PAR-HIST (diag on/off) and PAR-FN
        e = B.make_eff(
            case,
            B.PAR_HIST_N,
            B.PAR_HIST_B,
            20901402,
            diag=True,
            trace=B.PAR_HIST_N,
            candidate=CAND,
        )
        assert e.ion_nuclear.table.table_id == cfg.A13_CANDIDATE_TABLE_ID
        assert B.make_eff(case, B.PAR_HIST_N, B.PAR_HIST_B, 20901402, candidate=CAND) is not None
        assert B.make_eff(case, 20, 10, 20901802, candidate=CAND) is not None
    for case in B.PERF_CASES.values():  # PERF warm-up and timed configurations
        for n in B.PERF_N.values():
            assert B.make_eff(case, n, B.batches_for(n), 20901704, candidate=CAND) is not None
        assert (
            B.make_eff(case, B.PERF_WARM_N, B.batches_for(B.PERF_WARM_N), 20901700, candidate=CAND)
            is not None
        )
    dig: dict[tuple[str, int, int], str] = {}
    for control in ("none", B.CONTROL):
        for n, nb in ((100, 2), (12000, B.batches_for(12000)), (30000, 600)):
            e = B.make_eff(B.PC["c250"], n, nb, 20902012, control=control, candidate=CAND,
                           memory_budget=B.PAR_STAT_MEMORY_BUDGET)  # fmt: skip
            dig[(control, n, nb)] = D.eff_digest(e)
        assert (
            dig[(control, 100, 2)]
            == dig[(control, 30000, 600)]
            == dig[(control, 12000, B.batches_for(12000))]
        )
        assert dig[(control, 100, 2)] == B.rebuild_digest(control, 1, CAND)
    b_digest = D.eff_digest(
        B.make_eff(B.PC["c250"], 100, 2, 1, memory_budget=B.PAR_STAT_MEMORY_BUDGET)
    )
    assert dig[("none", 100, 2)] != b_digest
    assert dig[(B.CONTROL, 100, 2)] != dig[("none", 100, 2)]


# -- 12. REVIEW-62d9bd36: complete PASS evidence (F1), one cause validator for all attempts (F2) --
ALL_EVIDENCE = [(row, n) for row in B.B1R_ROWS for n in B.planned_record_names(row, 1)]
GRADE_EVIDENCE = [
    (row, B.GRADE_FILES[row].format(a=1)) for row in B.B1R_ROWS if row in B.GRADE_FILES
]


@pytest.mark.parametrize(("row", "name"), [*ALL_EVIDENCE, *GRADE_EVIDENCE])
def test_b1r_missing_attempt1_evidence_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, row: int, name: str
) -> None:
    root = _b1r_root(tmp_path, monkeypatch)
    monkeypatch.setattr(B, "B1R_SRC_TREE", TREE_NEW)
    B.require_attempt(row, 2, root, candidate=CAND)
    (root / name).unlink()
    for r in B.B1R_ROWS:  # the cause record is refused for every row, naming the missing record
        # a row whose only record was removed is refused earlier ("no attempt-1 record")
        with pytest.raises(SystemExit, match=name.replace(".", r"\.") + "|no attempt-1 record"):
            B.require_attempt(r, 2, root, candidate=CAND)


@pytest.mark.parametrize("field", ["row", "attempt", "src_ionmc_tree"])
@pytest.mark.parametrize("row", B.B1R_ROWS)
def test_b1r_wrong_attempt1_field_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, row: int, field: str
) -> None:
    root = _b1r_root(tmp_path, monkeypatch)
    monkeypatch.setattr(B, "B1R_SRC_TREE", TREE_NEW)
    for name in B.planned_record_names(row, 1):
        f = root / name
        rec = json.loads(f.read_text())
        rec[field] = {"row": 99, "attempt": 7, "src_ionmc_tree": ""}[field]
        f.write_text(json.dumps(rec))
        # (a counterpart record of a shared grade may be reported first, as a provenance mismatch)
        both = f"{name}.*field {field}|field.*{field}.*{name}"
        with pytest.raises(SystemExit, match=both):
            B.require_attempt(14, 2, root, candidate=CAND)
        rec.pop(field)
        f.write_text(json.dumps(rec))
        with pytest.raises(SystemExit, match=both):
            B.require_attempt(14, 2, root, candidate=CAND)
        rec[field] = {"row": row, "attempt": 1, "src_ionmc_tree": TREE_OLD}[field]
        f.write_text(json.dumps(rec))


def test_b1r_differing_attempt1_trees_within_a_row_are_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = _b1r_root(tmp_path, monkeypatch)
    monkeypatch.setattr(B, "B1R_SRC_TREE", TREE_NEW)
    f = root / B.planned_record_names(17, 1)[0]
    f.write_text(json.dumps({**json.loads(f.read_text()), "src_ionmc_tree": "q" * 40}))
    with pytest.raises(SystemExit, match="different src_ionmc_tree"):
        B.require_attempt(14, 2, root, candidate=CAND)


def test_b1r_attempt_passed_and_retry_need_complete_records(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = _b1r_root(tmp_path, monkeypatch)
    for row in B.B1R_ROWS:
        assert B.attempt_passed(row, 1, root)
        f = root / B.planned_record_names(row, 1)[-1]
        text = f.read_text()
        f.unlink()
        assert not B.attempt_passed(row, 1, root)
        f.write_text(text)  # a shared grade also needs the counterpart row's records
    # a row FAILED at attempt 2 counts only with all its planned records (and the grade file)
    monkeypatch.setattr(B, "B1_DIR", root)
    monkeypatch.setattr(B, "LEDGER_B1", root / "seed-ledger-b1.json")
    for row in B.B1R_ROWS:
        _write_row_evidence(root, row, 1, TREE_OLD)
    tree3 = "n" * 40
    monkeypatch.setattr(B, "src_tree", lambda rev="HEAD": tree3)
    monkeypatch.setattr(B, "B1R_SRC_TREE", tree3)
    _b1r_attempt2_failed(root, monkeypatch, (14,))
    B.require_attempt(14, 3, root, candidate=CAND)
    (root / B.planned_record_names(14, 2)[-1]).unlink()
    with pytest.raises(SystemExit, match="FAIL record"):
        B.require_attempt(14, 3, root, candidate=CAND)
    with pytest.raises(SystemExit, match="FAIL record"):
        B.ledger_doc(None, 3, root, b1r=True)


def _attempt3_root(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    root = _b1r_root(tmp_path, monkeypatch)
    monkeypatch.setattr(B, "B1_DIR", root)
    monkeypatch.setattr(B, "LEDGER_B1", root / "seed-ledger-b1.json")
    tree3 = "n" * 40
    monkeypatch.setattr(B, "src_tree", lambda rev="HEAD": tree3)
    monkeypatch.setattr(B, "B1R_SRC_TREE", tree3)
    _b1r_attempt2_failed(root, monkeypatch, (14, 18))
    return root


def test_b1r_attempt3_valid_cause_is_admitted(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = _attempt3_root(tmp_path, monkeypatch)
    B.require_attempt(14, 3, root, candidate=CAND)
    assert {
        e["r"] for e in B.ledger_doc(None, 3, root, b1r=True)["entries"] if e["attempt"] == 3
    } == {14, 18}


@pytest.mark.parametrize(
    ("field", "over"),
    [
        ("phase", {"phase": "B1"}),
        ("amendment", {"amendment": "A-13 (11)"}),
        ("attempt", {"attempt": 3}),
        ("src_change", {"src_change": "x..y"}),
        ("cause", {"cause": "c"}),
        ("src_ionmc_tree", {"src_ionmc_tree": TREE_OLD}),
        ("attempt1_trees", {"attempt1_trees": {str(r): TREE_OLD for r in (14, 17, 18, 19)}}),
        ("attempt1_trees", {"attempt1_trees": [TREE_OLD]}),
        (
            "attempt1_trees",
            {"attempt1_trees": {**{str(r): TREE_OLD for r in B.B1R_ROWS}, "14": "z"}},
        ),
    ],
)
def test_b1r_attempt3_cause_tampering_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, field: str, over: dict[str, Any]
) -> None:
    root = _attempt3_root(tmp_path, monkeypatch)
    _write_cause(root, **over)
    with pytest.raises(SystemExit, match=field):
        B.require_attempt(14, 3, root, candidate=CAND)
    with pytest.raises(SystemExit, match=field):
        B.ledger_doc(None, 3, root, b1r=True)


def test_b1r_attempt3_refuses_incomplete_attempt1_and_foreign_attempt2_tree(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = _attempt3_root(tmp_path, monkeypatch)
    name = B.planned_record_names(17, 1)[2]
    (root / name).unlink()
    with pytest.raises(SystemExit, match=name):
        B.require_attempt(14, 3, root, candidate=CAND)
    with pytest.raises(SystemExit, match=name):
        B.ledger_doc(None, 3, root, b1r=True)
    _write_row_evidence(root, 17, 1, TREE_OLD)
    B.require_attempt(14, 3, root, candidate=CAND)
    f = root / "par-fn-attempt-2.json"  # an attempt-2 record whose tree differs from the cause tree
    f.write_text(json.dumps({**json.loads(f.read_text()), "src_ionmc_tree": "q" * 40}))
    with pytest.raises(SystemExit, match="src_ionmc_tree"):
        B.require_attempt(14, 3, root, candidate=CAND)
    with pytest.raises(SystemExit, match="src_ionmc_tree"):
        B.ledger_doc(None, 3, root, b1r=True)


# -- 13. REVIEW-304a7bad: the grade is evidence, bound to the records (admission and retry) --
def _set_grade(root: Path, row: int, attempt: int, mutate: Any) -> Path:
    f = root / B.GRADE_FILES[row].format(a=attempt)
    doc = mutate(json.loads(f.read_text()))
    f.write_text(doc if isinstance(doc, str) else json.dumps(doc))
    return f


def _prov(**over: Any) -> Any:
    return lambda g: {**g, "provenance": {**g["provenance"], **over}}


def _drop_arm(g: dict[str, Any]) -> dict[str, Any]:
    return {**g, "provenance": {k: v for k, v in g["provenance"].items() if k != "ion_candidate"}}


# (field matched in the message, mutation of a grade of the row)
_COMMON_GRADE_DEFECTS = [
    ("not a JSON object", lambda g: json.dumps([g])),
    ("field attempt", lambda g: {**g, "attempt": 7}),
    ("field verdict", lambda g: {**g, "verdict": "pass"}),
    ("field verdict", lambda g: {**g, "verdict": None}),
]
GRADE_DEFECTS = {
    17: [
        *_COMMON_GRADE_DEFECTS,
        ("field variant", lambda g: {**g, "variant": "b"}),
        ("field code_sha", lambda g: {**g, "code_sha": "z" * 40}),
        ("field cases", lambda g: {**g, "cases": {"c1": {}}}),
    ],
    **{
        r: [
            *_COMMON_GRADE_DEFECTS,
            ("field variant", lambda g: {**g, "variant": "a"}),
            ("field variant", lambda g: {k: v for k, v in g.items() if k != "variant"}),
            ("provenance.src_ionmc_tree", _prov(src_ionmc_tree="x" * 40)),
            ("provenance.table_id", _prov(table_id="other")),
            ("provenance.code_sha", _prov(code_sha="z" * 40)),
            ("provenance.ion_candidate", _prov(ion_candidate="a12-other")),
            ("provenance.ion_candidate", _drop_arm),
            ("provenance.eff_digest", _prov(eff_digest="zz")),
            *(
                [("provenance.eff_digest_control", _prov(eff_digest_control="zz"))]
                if r == 20
                else []
            ),
            ("field provenance is not", lambda g: {**g, "provenance": []}),
        ]
        for r in (19, 20)
    },
}
# the attempt-1 evidence of the admission tests is arm none (nothing to drop from the grade)
GRADE_CASES = [(r, i) for r, ds in GRADE_DEFECTS.items() for i in range(len(ds))]
ADMISSION_CASES = [(r, i) for r, i in GRADE_CASES if GRADE_DEFECTS[r][i][1] is not _drop_arm]


@pytest.mark.parametrize(("row", "i"), ADMISSION_CASES)
def test_b1r_attempt2_admission_refuses_unbound_grade(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, row: int, i: int
) -> None:
    root = _b1r_root(tmp_path, monkeypatch)
    monkeypatch.setattr(B, "B1R_SRC_TREE", TREE_NEW)
    B.require_attempt(14, 2, root, candidate=CAND)
    field, mutate = GRADE_DEFECTS[row][i]
    f = _set_grade(root, row, 1, mutate)
    assert not B.attempt_passed(row, 1, root)
    for r in B.B1R_ROWS:
        with pytest.raises(SystemExit, match=rf"{re.escape(f.name)}.*{re.escape(field)}"):
            B.require_attempt(r, 2, root, candidate=CAND)


@pytest.mark.parametrize(("row", "i"), GRADE_CASES)
def test_b1r_attempt3_retry_refuses_unbound_fail_grade(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, row: int, i: int
) -> None:
    root = _attempt3_root(tmp_path, monkeypatch)
    for r in B.B1R_ROWS:  # rows 14 and 18 failed at attempt 2; make the graded row fail as well
        _write_row_evidence(
            root, r, 2, TREE_NEW, "FAIL" if r in (14, 18, row) else "PASS", cand=True
        )
    if row in (19, 20):  # one grade shared by rows 19 and 20
        _set_grade(root, row, 2, lambda g: {**g, "verdict": "FAIL"})
    assert B._b1r_failed(row, 2, root)
    assert B.attempt_failed(row, 2, root)
    B.require_attempt(row, 3, root, candidate=CAND)
    field, mutate = GRADE_DEFECTS[row][i]
    _set_grade(root, row, 2, mutate)
    assert not B._b1r_failed(row, 2, root)
    assert not B.attempt_failed(row, 2, root)
    assert B._evidence_problem(row, 2, root) is not None
    with pytest.raises(SystemExit, match=r"FAIL record"):
        B.require_attempt(row, 3, root, candidate=CAND)
    assert re.search(re.escape(field), str(B._evidence_problem(row, 2, root)))
    assert B.GRADE_FILES[row].format(a=2) in str(B._evidence_problem(row, 2, root))


# -- 14. REVIEW-5b771fed: PERF grade provenance (F1) and shared PAR-STAT grades (F2) -------------
def _drop_prov(g: dict[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in g.items() if k != "provenance"}


def _perf_prov(**over: Any) -> Any:
    return lambda g: {**g, "provenance": {**g["provenance"], **over}}


_PERF_EFF = {c: {"python": "d", "warp": "d"} for c in B.PERF_CASES}
PERF_PROV_DEFECTS = [
    ("provenance.ion_candidate", _perf_prov(ion_candidate="none")),
    ("provenance.table_id", _perf_prov(table_id="default-table")),
    ("provenance.src_ionmc_tree", _perf_prov(src_ionmc_tree="x" * 40)),
    ("provenance.code_sha", _perf_prov(code_sha="z" * 40)),
    (
        "provenance.eff_digest.c400.warp",
        _perf_prov(eff_digest={**_PERF_EFF, "c400": {"python": "d", "warp": "zz"}}),
    ),
    (
        "provenance.eff_digest.he220.python",
        _perf_prov(eff_digest={**_PERF_EFF, "he220": {"warp": "d"}}),
    ),
    ("provenance.eff_digest.he220.python", _perf_prov(eff_digest=None)),
    ("field provenance missing", _drop_prov),
]


@pytest.mark.parametrize(
    ("field", "mutate"), PERF_PROV_DEFECTS, ids=[d[0] for d in PERF_PROV_DEFECTS]
)
def test_perf_grade_provenance_is_bound_on_retry(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, field: str, mutate: Any
) -> None:
    root = _attempt3_root(tmp_path, monkeypatch)
    for r in B.B1R_ROWS:
        _write_row_evidence(
            root, r, 2, TREE_NEW, "FAIL" if r in (14, 17, 18) else "PASS", cand=True
        )
    assert B._b1r_failed(17, 2, root)
    B.require_attempt(17, 3, root, candidate=CAND)
    f = _set_grade(root, 17, 2, mutate)
    assert not B._b1r_failed(17, 2, root) and not B.attempt_failed(17, 2, root)
    assert re.search(re.escape(field), str(B._evidence_problem(17, 2, root)))
    assert f.name in str(B._evidence_problem(17, 2, root))
    with pytest.raises(SystemExit, match=r"FAIL record"):
        B.require_attempt(17, 3, root, candidate=CAND)


def test_perf_grade_legacy_schema_only_for_attempt1_default_arm(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(B.D, "EVIDENCE_TABLE_ID", TABLE_ID)
    _write_row_evidence(tmp_path, 17, 1, TREE_OLD)
    _set_grade(tmp_path, 17, 1, _drop_prov)
    assert B._evidence_problem(17, 1, tmp_path) is None and B.attempt_passed(17, 1, tmp_path)
    # attempt >= 2: refused even for arm none / default table
    _write_row_evidence(tmp_path, 17, 2, TREE_NEW)
    _set_grade(tmp_path, 17, 2, _drop_prov)
    assert "provenance missing" in str(B._evidence_problem(17, 2, tmp_path))
    assert not B.attempt_passed(17, 2, tmp_path)
    # attempt 1 with a candidate-arm record, or another table, is refused
    for tweak in ({"ion_candidate": {"name": CAND}}, {"table_id": "other"}):
        name = B.planned_record_names(17, 1)[0]
        f = tmp_path / name
        orig = f.read_text()
        f.write_text(json.dumps({**json.loads(orig), **tweak}))
        assert "provenance missing" in str(B._evidence_problem(17, 1, tmp_path))
        assert not B.attempt_passed(17, 1, tmp_path)
        f.write_text(orig)
    assert B.attempt_passed(17, 1, tmp_path)


def test_perf_attempt2_admission_with_legacy_grade(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = _b1r_root(tmp_path, monkeypatch)
    monkeypatch.setattr(B, "B1R_SRC_TREE", TREE_NEW)
    monkeypatch.setattr(B.D, "EVIDENCE_TABLE_ID", TABLE_ID)
    _set_grade(root, 17, 1, _drop_prov)
    B.require_attempt(14, 2, root, candidate=CAND)
    name = B.planned_record_names(17, 1)[1]
    f = root / name
    f.write_text(json.dumps({**json.loads(f.read_text()), "ion_candidate": {"name": CAND}}))
    with pytest.raises(SystemExit, match=r"grade-attempt-1.*provenance missing"):
        B.require_attempt(14, 2, root, candidate=CAND)
    f.write_text(
        json.dumps({**json.loads(f.read_text()), "ion_candidate": None, "table_id": "other"})
    )
    with pytest.raises(SystemExit, match=r"grade-attempt-1.*provenance missing"):
        B.require_attempt(14, 2, root, candidate=CAND)


# F2: a counterpart-only mismatch refuses BOTH rows of the pair
def _mutate_record(root: Path, name: str, **over: Any) -> None:
    f = root / name
    f.write_text(json.dumps({**json.loads(f.read_text()), **over}))


def _pair_world(root: Path, pair: tuple[int, int]) -> None:
    for r in pair:
        _write_row_evidence(root, r, 2, TREE_NEW, "FAIL", cand=True)
    _set_grade(root, pair[0], 2, lambda g: {**g, "verdict": "FAIL"})


PAIR_CASES = [
    (pair, asked, kind)
    for pair in ((19, 20), (15, 16))
    for asked in pair
    for kind in ("eff_digest", "code_sha", "src_ionmc_tree", "missing")
]


@pytest.mark.parametrize(("pair", "asked", "kind"), PAIR_CASES)
def test_shared_par_stat_grade_binds_counterpart_records(
    tmp_path: Path, pair: tuple[int, int], asked: int, kind: str
) -> None:
    _pair_world(tmp_path, pair)
    assert B._b1r_failed(asked, 2, tmp_path) and B.attempt_failed(asked, 2, tmp_path)
    other = pair[1] if asked == pair[0] else pair[0]
    # a record the asked row does not own: python for rows 20/16, control for 19/15
    name = B.planned_record_names(other, 2)[-1 if other == pair[1] else 0]
    if kind == "missing":
        (tmp_path / name).unlink()
    else:
        _mutate_record(tmp_path, name, **{kind: "zz" if kind != "src_ionmc_tree" else "x" * 40})
    problem = B._grade_problem(asked, 2, tmp_path)
    assert problem is not None and (name in problem or kind in problem)
    assert not B._b1r_failed(asked, 2, tmp_path)
    assert not B.attempt_failed(asked, 2, tmp_path)
    assert not B.attempt_passed(asked, 2, tmp_path)


# -- 15. REVIEW-b56aa825: every union member is validated (F1); the grade is re-derived (F2) -------
@pytest.mark.parametrize("pair", [(19, 20), (15, 16)])
@pytest.mark.parametrize("asked_first", [True, False])
@pytest.mark.parametrize(
    ("field", "value"),
    [("row", 99), ("attempt", 1), ("src_ionmc_tree", ""), ("src_ionmc_tree", None)],
)
def test_shared_grade_validates_counterpart_row_attempt_tree(
    tmp_path: Path, pair: tuple[int, int], asked_first: bool, field: str, value: Any
) -> None:
    _pair_world(tmp_path, pair)
    asked = pair[0] if asked_first else pair[1]
    assert B._b1r_failed(asked, 2, tmp_path)
    other = pair[1] if asked_first else pair[0]
    name = B.planned_record_names(other, 2)[-1 if other == pair[1] else 0]
    _mutate_record(tmp_path, name, **{field: value})
    problem = B._grade_problem(asked, 2, tmp_path)
    assert problem is not None and name in problem and field in problem
    assert not B._b1r_failed(asked, 2, tmp_path)
    assert not B.attempt_failed(asked, 2, tmp_path)
    assert not B.attempt_passed(asked, 2, tmp_path)


def _real_par_stat_world(
    root: Path,
    pair: tuple[int, int],
    attempt: int,
    cand: bool,
    ctl_scale: float = 1.10,
    warp_scale: float = 1.0,
) -> None:
    """Real (synthetic-statistics) PAR-STAT records of both rows of ``pair`` and the grade written
    exactly as ``cmd_par_stat_grade`` writes it."""
    b = pair[0] == 19
    n_py = 12000 if b else 3000
    extra: dict[str, Any] = {"ion_candidate": {"name": CAND}} if cand else {}
    py = _stamp(_record(1, n_py), attempt=attempt, row=pair[0], **extra)
    warp = _stamp(_record(2, 30000, scale=warp_scale), attempt=attempt, row=pair[1], **extra)
    ctl = _stamp(
        _record(3, 30000, scale=ctl_scale), eff="ctl", attempt=attempt, row=pair[1], **extra
    )
    for name, rec in zip(
        [*B.planned_record_names(pair[0], attempt), *B.planned_record_names(pair[1], attempt)],
        (py, warp, ctl),
        strict=True,
    ):
        (root / name).write_text(json.dumps(rec))
    out = B.par_stat_grade(py, warp, ctl, RB)
    extra_g = {"variant": "b"} if b else {}
    (root / B.GRADE_FILES[pair[0]].format(a=attempt)).write_text(
        B.dumps({"attempt": attempt, **extra_g, **out})
    )


def _real_perf_world(root: Path, attempt: int, cand: bool, mw: float = 500.0) -> None:
    recs = _all(10.0, mw)
    for (side, case), rec in recs.items():
        rec.update(row=17, attempt=attempt, **({"ion_candidate": {"name": CAND}} if cand else {}))
        (root / f"perf-{side}-{case}-attempt-{attempt}.json").write_text(json.dumps(rec))
    (root / B.GRADE_FILES[17].format(a=attempt)).write_text(
        B.dumps({"attempt": attempt, **B.perf_grade(recs)})
    )


def _scale_python_idd(rec: dict[str, Any]) -> dict[str, Any]:
    obs = rec[
        "observables"
    ]  # the IDD is normalised per batch: shift the range and tilt the depth shape
    obs["r80_mm"] = [x + 5.0 for x in obs["r80_mm"]]
    obs["idd"] = [[(1.0 + i / 400.0) * x for i, x in enumerate(row)] for row in obs["idd"]]
    return rec


def _bump_counter(rec: dict[str, Any]) -> dict[str, Any]:
    rec["cons5"]["counts"]["queue_overflow"] += 5000
    return rec


@pytest.mark.parametrize("pair", [(19, 20), (15, 16)])
@pytest.mark.parametrize("asked_first", [True, False])
@pytest.mark.parametrize("attempt", [1, 2])
@pytest.mark.parametrize("kind", ["array", "counter", "stored_main", "stored_verdict"])
def test_par_stat_grade_is_rederived_from_records(
    tmp_path: Path,
    real_recompute: None,
    pair: tuple[int, int],
    asked_first: bool,
    attempt: int,
    kind: str,
) -> None:
    # attempt 1: arm none, PASS admission; attempt 2: a12-k, FAIL retry (the control passes)
    cand = attempt == 2
    _real_par_stat_world(tmp_path, pair, attempt, cand, ctl_scale=1.10 if attempt == 1 else 1.0)
    asked = pair[0] if asked_first else pair[1]
    assert B._grade_problem(asked, attempt, tmp_path) is None
    if attempt == 1:
        assert B.attempt_passed(asked, attempt, tmp_path)
    else:
        assert B._b1r_failed(asked, attempt, tmp_path) and B.attempt_failed(
            asked, attempt, tmp_path
        )
    if kind in ("array", "counter"):
        name = B.planned_record_names(pair[0], attempt)[0]
        f = tmp_path / name
        rec = json.loads(f.read_text())
        f.write_text(json.dumps(_scale_python_idd(rec) if kind == "array" else _bump_counter(rec)))
        key = "_pair"  # first differing path: main.* or control_pair.* (python is in both)
    else:
        gf = tmp_path / B.GRADE_FILES[pair[0]].format(a=attempt)
        g = json.loads(gf.read_text())
        if kind == "stored_main":
            g["main"]["pair"] = {**g["main"]["pair"], "pass": not g["main"]["pair"]["pass"]}
            key = "main.pair.pass"
        else:  # the verdict itself, bound to nothing else but the records
            g["verdict"] = "PASS" if g["verdict"] == "FAIL" else "FAIL"
            key = "verdict"
        gf.write_text(json.dumps(g))
    problem = B._grade_problem(asked, attempt, tmp_path)
    assert problem is not None and "recomputed" in problem, problem
    assert key in problem or (
        key == "_pair" and ("main." in problem or "control_pair." in problem)
    ), problem
    assert not B.attempt_passed(asked, attempt, tmp_path)
    assert not B.attempt_failed(asked, attempt, tmp_path)
    assert not B._b1r_failed(asked, attempt, tmp_path)


@pytest.mark.parametrize("attempt", [1, 2])
@pytest.mark.parametrize("kind", ["repeats", "stored_ratio_min", "stored_cases", "stored_verdict"])
def test_perf_grade_is_rederived_from_records(
    tmp_path: Path, real_recompute: None, attempt: int, kind: str
) -> None:
    cand = attempt == 2
    _real_perf_world(
        tmp_path, attempt, cand, mw=500.0 if attempt == 1 else 50.0
    )  # 2: ratio 5, FAIL
    assert B._grade_problem(17, attempt, tmp_path) is None
    if attempt == 1:
        assert B.attempt_passed(17, attempt, tmp_path)
    else:
        assert B._b1r_failed(17, attempt, tmp_path) and B.attempt_failed(17, attempt, tmp_path)
    if kind == "repeats":
        f = tmp_path / f"perf-warp-c400-attempt-{attempt}.json"
        rec = json.loads(f.read_text())
        rec["repeats"] = [{"hist_s": 1000.0 * (i + 1)} for i in range(3)]
        f.write_text(json.dumps(rec))
        key = "cases.c400"
    else:
        gf = tmp_path / B.GRADE_FILES[17].format(a=attempt)
        g = json.loads(gf.read_text())
        if kind == "stored_ratio_min":
            g["ratio_min"] *= 2.0
            key = "ratio_min"
        elif kind == "stored_cases":
            g["cases"]["he220"]["median_warp_hist_s"] += 1.0
            key = "cases.he220.median_warp_hist_s"
        else:
            g["verdict"] = "PASS" if g["verdict"] == "FAIL" else "FAIL"
            key = "verdict"
        gf.write_text(json.dumps(g))
    problem = B._grade_problem(17, attempt, tmp_path)
    assert problem is not None and "recomputed" in problem and key in problem, problem
    assert not B.attempt_passed(17, attempt, tmp_path)
    assert not B.attempt_failed(17, attempt, tmp_path)
    assert not B._b1r_failed(17, attempt, tmp_path)


def test_legacy_perf_grade_without_provenance_still_rederives_results(
    tmp_path: Path, real_recompute: None, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(B.D, "EVIDENCE_TABLE_ID", TABLE_ID)
    _real_perf_world(tmp_path, 1, False)
    gf = tmp_path / B.GRADE_FILES[17].format(a=1)
    g = json.loads(gf.read_text())
    legacy = {k: v for k, v in g.items() if k != "provenance"}
    gf.write_text(json.dumps(legacy))
    assert B._grade_problem(17, 1, tmp_path) is None  # provenance exempt only here
    gf.write_text(json.dumps({**legacy, "ratio_min": 1.0}))
    assert "ratio_min" in str(B._grade_problem(17, 1, tmp_path))


# -- FX38: a reader verifies the bytes it parses against the seed ledger -------------------------
@pytest.mark.parametrize("row", [14, 16, 17, 18, 20])
def test_readers_refuse_a_record_whose_bytes_differ_from_the_ledger(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, real_ledger: None, row: int
) -> None:
    for r in B.SHARED_GRADE_ROWS.get(row, (row,)):  # a shared grade binds both rows
        _write_row_evidence(tmp_path, r, 1, "tree-old")
        _ledger_rows(tmp_path, B.planned_record_names(r, 1), monkeypatch)
    assert B._records_of(row, 1, tmp_path)
    assert B._evidence_problem(row, 1, tmp_path) is None
    name = B.planned_record_names(row, 1)[-1]  # a record that holds its own ledger digest
    f = tmp_path / name
    f.write_bytes(f.read_bytes() + b" ")
    with pytest.raises(SystemExit, match="differs from the seed ledger record_sha256"):
        B._records_of(row, 1, tmp_path)
    assert "seed ledger record_sha256" in str(B._evidence_problem(row, 1, tmp_path))
    assert not B.attempt_passed(row, 1, tmp_path)
    (tmp_path / "seed-ledger-b1.json").write_text(json.dumps({"entries": []}))
    with pytest.raises(SystemExit, match="no consumed seed-ledger entry"):
        B._records_of(row, 1, tmp_path)


def test_grade_command_refuses_a_record_that_differs_from_the_ledger(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, real_ledger: None
) -> None:
    monkeypatch.setattr(B, "B1_DIR", tmp_path)
    _write_row_evidence(tmp_path, 17, 1, "tree-old")
    _ledger_rows(tmp_path, B.planned_record_names(17, 1), monkeypatch)
    f = tmp_path / "perf-warp-c400-attempt-1.json"
    f.write_bytes(f.read_bytes() + b" ")
    grade = (tmp_path / "perf-grade-attempt-1.json").read_bytes()
    for cmd in (lambda: B.cmd_perf_grade(1), B.cmd_summary):
        with pytest.raises(SystemExit, match="seed ledger record_sha256"):
            cmd()
    assert (tmp_path / "perf-grade-attempt-1.json").read_bytes() == grade


def test_every_committed_record_named_by_the_ledger_matches_its_digest(real_pin: None) -> None:
    root = B.B1_DIR
    led = json.loads((root / "seed-ledger-b1.json").read_bytes())
    want = {e["record_sha256"] for e in led["entries"] if e["status"] == "consumed"}
    names = [
        f.name for f in sorted(root.glob("*-attempt-*.json")) if B._RECORD_NAME.fullmatch(f.name)
    ]
    entries = B.LedgerSnapshot(root).entries()
    assert names and {n: B._ledger_problem(entries, n, (root / n).read_bytes()) for n in names} == {
        n: None for n in names
    }
    held = {B.sha256_bytes((root / n).read_bytes()) for n in names}
    assert want <= held  # every consumed digest is that of a committed record


def _sealed_rows(root: Path, monkeypatch: pytest.MonkeyPatch, *rows: int) -> None:
    for row in rows:
        _write_row_evidence(root, row, 1, "tree-old")
        _ledger_rows(root, B.planned_record_names(row, 1), monkeypatch)


def _touch(f: Path) -> None:
    f.write_bytes(f.read_bytes() + b" ")


@pytest.mark.parametrize("rows", [(15, 16), (19, 20), (17,)])
def test_grade_binding_and_rederivation_refuse_other_record_bytes(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    real_ledger: None,
    real_recompute: None,
    rows: tuple[int, ...],
) -> None:
    _sealed_rows(tmp_path, monkeypatch, *rows)
    row = rows[-1]
    assert B._grade_binding_problem(row, 1, tmp_path) is None

    def stub(*a: Any, **k: Any) -> dict[str, Any]:  # the grading itself: only the reads are tested
        return {"verdict": "PASS"}

    monkeypatch.setattr(B, "par_stat_grade", stub)
    monkeypatch.setattr(B, "perf_grade", stub)
    assert B._recompute_grade(row, 1, tmp_path)["verdict"] == "PASS"
    name = B.planned_record_names(row, 1)[-1]
    _touch(tmp_path / name)
    why = str(B._grade_binding_problem(row, 1, tmp_path))
    assert name in why and "record_sha256" in why
    with pytest.raises(SystemExit, match="record_sha256"):
        B._recompute_grade(row, 1, tmp_path)


def test_perf_python_record_needs_its_pin(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, real_ledger: None
) -> None:
    _sealed_rows(tmp_path, monkeypatch, 17)
    monkeypatch.setattr(B, "B1_DIR", tmp_path)
    name = "perf-python-he220-attempt-1.json"
    assert B._load_b1(name)["row"] == 17
    _touch(tmp_path / name)
    with pytest.raises(SystemExit, match="differs from its pinned sha256"):
        B._load_b1(name)
    assert "pinned sha256" in str(B._evidence_problem(17, 1, tmp_path))
    monkeypatch.delitem(B.B1_PINNED_SHA256, name)
    with pytest.raises(SystemExit, match="has no pinned sha256"):
        B._records_of(17, 1, tmp_path)


def test_gate_takes_the_verdict_of_the_checked_grade_bytes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _write_row_evidence(tmp_path, 17, 1, "tree-old", "PASS")
    g = tmp_path / "perf-grade-attempt-1.json"
    original = g.read_bytes()

    def recompute(row: int, attempt: int, root: Path, ledger: Any = None) -> dict[str, Any]:
        out = B._grade_of(row, attempt, root)
        g.write_bytes(original.replace(b'"PASS"', b'"FAIL"'))  # replaced after the check
        return out

    monkeypatch.setattr(B, "_recompute_grade", recompute)
    assert B.attempt_passed(17, 1, tmp_path)
    g.write_bytes(original)
    assert not B.attempt_failed(17, 1, tmp_path)
    assert g.read_bytes() != original


def test_summary_refuses_a_grade_without_or_other_than_its_pin(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(B, "B1_DIR", tmp_path)
    monkeypatch.setattr(B, "LEDGER_B1", tmp_path / "seed-ledger-b1.json")
    B.LEDGER_B1.write_text(json.dumps({"entries": []}))
    g = tmp_path / "perf-grade-attempt-1.json"
    g.write_text(json.dumps({"attempt": 1, "verdict": "PASS"}))
    monkeypatch.setitem(B.B1_PINNED_SHA256, g.name, B.sha256_bytes(g.read_bytes()))
    _touch(g)
    with pytest.raises(SystemExit, match="pinned sha256"):
        B.cmd_summary()
    monkeypatch.delitem(B.B1_PINNED_SHA256, g.name)
    with pytest.raises(SystemExit, match="pinned sha256"):
        B.cmd_summary()
    assert not (tmp_path / "README.md").exists()


def test_committed_records_and_grades_pass_the_byte_checks(real_ledger: None) -> None:
    root = B.B1_DIR
    files = sorted(root.glob("*-attempt-*.json"))
    records = [f.name for f in files if B._RECORD_NAME.fullmatch(f.name)]
    grades = [f.name for f in files if "grade" in f.name]
    assert len(records) == 29 and len(grades) == 5
    for n in records:
        assert B._bound_json(root, n)["attempt"] in (1, 2)
    for n in grades:
        assert B.sha256_bytes((root / n).read_bytes()) == B.B1_PINNED_SHA256[n]
    seal = json.loads((root.parent / "c3" / "seal-manifest.json").read_bytes())
    sealed = seal["b1r_attempt2_records"]
    attempt2 = [n for n in B.B1_PINNED_SHA256 if n.endswith("attempt-2.json")]
    assert len(attempt2) == 5
    assert {n: B.B1_PINNED_SHA256[n] for n in attempt2} == {n: sealed[n] for n in attempt2}


def _committed_copy(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """A copy of the committed B1 directory (real ledger file, records and grades)."""
    root = tmp_path / "b1-copy"
    shutil.copytree(B.B1_DIR, root)
    monkeypatch.setattr(B, "B1_DIR", root)
    monkeypatch.setattr(B, "LEDGER_B1", root / "seed-ledger-b1.json")
    return root


def test_readers_accept_the_committed_bytes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, real_ledger: None
) -> None:
    root = _committed_copy(tmp_path, monkeypatch)
    committed = (root / "README.md").read_bytes()
    assert B.cmd_summary() == 0  # every record and grade byte check
    assert (root / "README.md").read_bytes() == committed
    assert B._load_b1("perf-warp-c400-attempt-2.json")["attempt"] == 2  # its own attempt's entries
    assert B._load_b1("perf-python-c400-attempt-2.json")["attempt"] == 2


@pytest.mark.parametrize(
    "src, dst",
    [
        ("perf-warp-c400-attempt-1.json", "perf-warp-he220-attempt-1.json"),
        ("perf-python-c400-attempt-1.json", "perf-python-he220-attempt-1.json"),
        ("perf-warp-c400-attempt-1.json", "perf-warp-c400-attempt-2.json"),
        ("par-stat-b-warp-attempt-1.json", "par-stat-b-warp-control-attempt-1.json"),
        ("par-hist-c250-attempt-1.json", "par-hist-he150-attempt-1.json"),
    ],
)
def test_a_bound_record_under_another_name_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, real_ledger: None, src: str, dst: str
) -> None:
    root = _committed_copy(tmp_path, monkeypatch)
    committed = (root / "README.md").read_bytes()
    (root / dst).write_bytes((root / src).read_bytes())
    for read in (lambda: B._load_b1(dst), B.cmd_summary):
        with pytest.raises(SystemExit, match="sha256"):
            read()
    assert (root / "README.md").read_bytes() == committed


# -- FX39 (findings I3, I4): one authenticated ledger snapshot; B1 closed at attempt 2 ---------
def test_committed_ledger_is_pinned(real_pin: None) -> None:
    assert B.sha256_bytes((B.B1_DIR / "seed-ledger-b1.json").read_bytes()) == B.B1_LEDGER_SHA256


def test_changed_record_with_matching_changed_ledger_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, real_ledger: None, real_pin: None
) -> None:
    root = _committed_copy(tmp_path, monkeypatch)
    name = "perf-warp-c400-attempt-2.json"
    old = B.sha256_bytes((root / name).read_bytes())
    (root / name).write_bytes((root / name).read_bytes() + b"\n")
    ledger = root / "seed-ledger-b1.json"
    new = B.sha256_bytes((root / name).read_bytes())
    ledger.write_bytes(ledger.read_bytes().replace(old.encode(), new.encode()))
    committed = (root / "README.md").read_bytes()
    for read in (lambda: B._load_b1(name), B.cmd_summary, lambda: B._records_of(17, 2, root),
                 lambda: B.cmd_perf_grade(2)):  # fmt: skip
        with pytest.raises(SystemExit, match="differs from B1_LEDGER_SHA256"):
            read()
    for gate in (B._evidence_problem, B._grade_binding_problem):
        assert "differs from B1_LEDGER_SHA256" in str(gate(17, 2, root))
    assert not B.attempt_passed(17, 2, root)
    assert (root / "README.md").read_bytes() == committed


@pytest.mark.parametrize("op", ["summary", "passed", "evidence", "records", "perf_grade"])
def test_one_ledger_read_per_operation(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, real_ledger: None, real_pin: None,
    real_recompute: None, op: str,
) -> None:  # fmt: skip
    root = _committed_copy(tmp_path, monkeypatch)
    reads: list[str] = []
    real_bytes, real_text = Path.read_bytes, Path.read_text

    def count(p: Path) -> None:
        if p.name == "seed-ledger-b1.json":
            reads.append(str(p))

    def read_bytes(self: Path) -> bytes:
        count(self)
        return real_bytes(self)

    def read_text(self: Path, *a: Any, **k: Any) -> str:
        count(self)
        return real_text(self, *a, **k)

    monkeypatch.setattr(Path, "read_bytes", read_bytes)
    monkeypatch.setattr(Path, "read_text", read_text)
    if op == "summary":
        assert B.cmd_summary() == 0
    elif op == "passed":
        assert B.attempt_passed(17, 2, root)
    elif op == "evidence":
        assert B._evidence_problem(20, 2, root) is None
    elif op == "records":
        assert B._records_of(17, 2, root)
    else:
        with pytest.raises(SystemExit, match="already exists"):
            B.cmd_perf_grade(2)
    assert len(reads) == 1


@pytest.mark.parametrize("pinned", ["other", "planned"])
def test_bind_against_the_closed_ledger_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, real_pin: None, pinned: str
) -> None:
    """``other``: the ledger read is not the pinned one; ``planned``: it is, but the bind (a new
    consumption) would change it."""
    _, b1 = _bind_world(tmp_path, monkeypatch)
    before = (b1 / "seed-ledger-b1.json").read_bytes()
    if pinned == "planned":
        monkeypatch.setattr(B, "B1_LEDGER_SHA256", B.sha256_bytes(before))
    listing = sorted(p.name for p in b1.iterdir())
    with pytest.raises(SystemExit, match="dated plan amendment"):
        B.cmd_bind(14, 1)
    assert (b1 / "seed-ledger-b1.json").read_bytes() == before
    assert sorted(p.name for p in b1.iterdir()) == listing


@pytest.mark.parametrize("cmd", ["ledger", "require_planned"])
def test_seed_commands_require_the_pinned_ledger(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, real_pin: None, cmd: str
) -> None:
    root = _committed_copy(tmp_path, monkeypatch)
    ledger = root / "seed-ledger-b1.json"
    ledger.write_bytes(ledger.read_bytes() + b"\n")
    before = ledger.read_bytes()
    run = {"ledger": lambda: B.cmd_ledger(2, b1r=True),
           "require_planned": lambda: B.require_planned(17, 2, [20901700])}[cmd]  # fmt: skip
    with pytest.raises(SystemExit, match="differs from B1_LEDGER_SHA256"):
        run()
    assert ledger.read_bytes() == before


def test_bind_compares_perf_python_destinations_with_their_pins(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The ledger holds the perf-warp digest only: an unpinned perf-python record is not bound."""
    _, b1 = _bind_world(tmp_path, monkeypatch)
    gen = tmp_path / "perf-gen"
    (gen / "RUN-9" / "v3009b1" / "17").mkdir(parents=True)
    for name in B.planned_record_names(17, 1):
        side, case = name.split("-")[1:3]
        rec = {"row": 17, "cmd": "perf", "case": case, "side": side, "control": None,
               "attempt": 1, "code_sha": "a" * 40, "seeds": [], "verdict": "RECORDED"}  # fmt: skip
        (gen / "RUN-9" / "v3009b1" / "17" / name).write_text(json.dumps(rec))
    monkeypatch.setattr(D, "generated_dir", lambda: gen)
    before = (b1 / "seed-ledger-b1.json").read_bytes()
    listing = sorted(p.name for p in b1.iterdir())
    with pytest.raises(SystemExit, match="B1_PINNED_SHA256"):
        B.cmd_bind(17, 1)
    assert (b1 / "seed-ledger-b1.json").read_bytes() == before
    assert sorted(p.name for p in b1.iterdir()) == listing


@pytest.mark.parametrize("b1r", [False, True])
def test_ledger_of_a_further_attempt_is_refused_as_closed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, real_pin: None, b1r: bool
) -> None:
    root = _committed_copy(tmp_path, monkeypatch)
    before = {p.name: p.read_bytes() for p in root.iterdir() if p.is_file()}
    with pytest.raises(SystemExit, match="closed at attempt 2.*dated plan amendment"):
        B.cmd_ledger(3, b1r=b1r)
    assert {p.name: p.read_bytes() for p in root.iterdir() if p.is_file()} == before


def test_every_reader_accepts_the_committed_files_with_the_real_pins(
    real_ledger: None, real_pin: None, real_recompute: None
) -> None:
    """Nothing is monkeypatched; read only (``summary`` on a copy: ``test_readers_accept_...``)."""
    root = B.B1_DIR
    assert B.sha256_bytes((root / B.LEDGER_B1.name).read_bytes()) == B.B1_LEDGER_SHA256
    assert B.LedgerSnapshot(root).entries()
    records = [
        f.name for f in sorted(root.glob("*-attempt-*.json")) if B._RECORD_NAME.fullmatch(f.name)
    ]
    assert len(records) == 29
    for name in records:
        assert B._load_b1(name)["attempt"] in (1, 2)
    grades = 0
    for row in B.ROW_FILES:
        for attempt in (1, 2):
            names = B.planned_record_names(row, attempt)
            if not (root / names[0]).is_file():
                continue
            assert B._records_of(row, attempt, root)
            assert B._evidence_problem(row, attempt, root) is None, (row, attempt)
            if row in B.GRADE_FILES:
                grades += 1
                assert B._grade_binding_problem(row, attempt, root) is None
                assert B._recompute_grade(row, attempt, root)["attempt"] == attempt
            assert B.attempt_passed(row, attempt, root) != B.attempt_failed(row, attempt, root)
    assert grades >= 5
    for name, want in B.B1_PINNED_SHA256.items():
        assert B.sha256_bytes((root / name).read_bytes()) == want


# -- FX40 (findings J2, J3, J5): a closed campaign never replaces a historical record -----------
def _tree_digest(root: Path) -> dict[str, str]:
    return {
        p.relative_to(root).as_posix(): B.sha256_bytes(p.read_bytes()) if p.is_file() else "dir"
        for p in sorted(root.rglob("*"))
    }


def _refused(argv: list[str], match: str) -> None:
    with pytest.raises(SystemExit, match=match) as e:
        B.main(argv)
    assert e.value.code not in (None, 0)


def _no_grading(*a: Any, **k: Any) -> Any:
    raise AssertionError("graded although the grade file exists")


@pytest.mark.parametrize(
    "argv",
    [
        ["perf-grade", "--attempt", "1"],
        ["perf-grade", "--attempt", "2"],
        ["par-stat-grade", "--attempt", "1"],
        ["par-stat-grade", "--attempt", "1", "--variant", "b"],
        ["par-stat-grade", "--attempt", "2", "--variant", "b"],
    ],
)
def test_grade_command_refuses_an_existing_grade(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, real_ledger: None, real_pin: None,
    argv: list[str],
) -> None:  # fmt: skip
    root = _committed_copy(tmp_path, monkeypatch)
    monkeypatch.setattr(B, "perf_grade", _no_grading)
    monkeypatch.setattr(B, "par_stat_grade", _no_grading)
    before = _tree_digest(root)
    _refused(argv, "already exists")
    assert _tree_digest(root) == before


def test_perf_grade_writes_only_the_pinned_bytes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, real_ledger: None, real_pin: None
) -> None:
    """The committed attempt-1 grade has no ``provenance``: its regeneration differs from the pin.
    The attempt-2 grade is regenerated byte for byte."""
    root = _committed_copy(tmp_path, monkeypatch)
    (root / "perf-grade-attempt-1.json").unlink()
    before = _tree_digest(root)
    _refused(["perf-grade", "--attempt", "1"], "B1_PINNED_SHA256")
    assert _tree_digest(root) == before
    dest = root / "perf-grade-attempt-2.json"
    committed = dest.read_bytes()
    dest.unlink()
    assert B.main(["perf-grade", "--attempt", "2"]) in (0, 1)
    assert dest.read_bytes() == committed


def test_grade_writer_creates_exclusively(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    dest = tmp_path / "perf-grade-attempt-1.json"
    dest.write_bytes(b"historical")
    monkeypatch.setitem(B.B1_PINNED_SHA256, dest.name, B.sha256_bytes(b"new"))
    with pytest.raises(SystemExit, match="already exists"):
        B._write_pinned_grade(dest, "new")
    assert dest.read_bytes() == b"historical"


@pytest.mark.parametrize(
    "name",
    [
        "par-stat-grade-attempt-1.json",
        "par-stat-b-grade-attempt-1.json",
        "par-stat-b-grade-attempt-2.json",
        "perf-grade-attempt-1.json",
        "perf-grade-attempt-2.json",
        "par-hist-c250-attempt-2.json",  # row 14
        "par-stat-python-attempt-1.json",  # row 15
        "par-stat-warp-control-attempt-1.json",  # row 16
        "perf-warp-o400-attempt-2.json",  # row 17
        "par-fn-attempt-1.json",  # row 18
        "par-stat-b-python-attempt-2.json",  # row 19
        "par-stat-b-warp-attempt-1.json",  # row 20
    ],
)
def test_summary_refuses_an_incomplete_directory(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, real_ledger: None, real_pin: None, name: str
) -> None:
    root = _committed_copy(tmp_path, monkeypatch)
    (root / name).unlink()
    before = _tree_digest(root)
    _refused(["summary"], f"missing .*{re.escape(name)}")
    assert _tree_digest(root) == before  # README.md included


def test_summary_of_the_complete_copy_is_the_committed_readme(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, real_ledger: None, real_pin: None
) -> None:
    root = _committed_copy(tmp_path, monkeypatch)
    committed = (root / "README.md").read_bytes()
    (root / "README.md").unlink()
    assert B.main(["summary"]) == 0
    assert (root / "README.md").read_bytes() == committed


@pytest.mark.parametrize(
    "argv",
    [
        ["ledger", "--attempt", "1"],
        ["ledger", "--attempt", "2"],
        ["ledger", "--attempt", "2", "--b1r"],
    ],
)
def test_ledger_command_does_not_create_an_unpinned_ledger(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, real_ledger: None, real_pin: None,
    argv: list[str],
) -> None:  # fmt: skip
    root = _committed_copy(tmp_path, monkeypatch)
    (root / "seed-ledger-b1.json").unlink()
    before = _tree_digest(root)
    with pytest.raises(SystemExit) as e:
        B.main(argv)
    assert str(e.value.code).startswith("refused:")
    assert _tree_digest(root) == before


def test_refused_ledger_command_creates_no_directory(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, real_pin: None
) -> None:
    root = tmp_path / "absent"
    monkeypatch.setattr(B, "B1_DIR", root)
    monkeypatch.setattr(B, "LEDGER_B1", root / "seed-ledger-b1.json")
    _refused(["ledger", "--attempt", "1"], "other than the pinned one")
    assert not root.exists()
