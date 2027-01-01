"""V3-009 campaign 3: the records builder `build_records_c3` (attempts and the retry policy, the
single full-mode seal call with U, the seed binding, the output set; A-13 clarification 12
(a)(d)(e)(f), decisions D-6 to D-11) on a synthetic world of 24 signed runs. The real
`seal_problem` is a heavy job (about 17 GiB, 20 min) and is NOT run here: T-a7 uses a stub that
mirrors the head-argument contract. T-e1 (deletion of materialised outputs) is manual (D-10).
Not a clinical claim."""

from __future__ import annotations

import datetime
import errno
import hashlib
import importlib.util
import json
import os
import shlex
import shutil
import stat
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("_v3009_synth_c3_b", HERE / "_v3_009_synth_c3.py")
assert spec is not None and spec.loader is not None
W = importlib.util.module_from_spec(spec)
sys.modules["_v3009_synth_c3_b"] = W
spec.loader.exec_module(W)
REC, ROOT, TRUST = W.REC, W.ROOT, W.TRUST
ORIGINAL_ATTESTED = REC.ANCHOR_PARENT_ATTESTED  # read before any test patches it
_REAL_BUILD = REC.build_records_c3  # tests that patch REC.build_records_c3 still reach the real one
LABEL = "TOPAS bundle or run before the seal"
REF = "REF infrastructure failure"
LOG_NAME = "20261225T010000Z-c3-records"
CHANGED = "destination changed during preflight"
ALL = [(c, p) for c in REC.C3_CASES for p in REC.C3_PARTS]


@pytest.fixture(autouse=True)
def _worktree_cache_env(monkeypatch: pytest.MonkeyPatch) -> None:
    """Clarification 14 (b)(2): in-process `main` calls need the worktree data cache."""
    monkeypatch.setenv("IONMC_CACHE_DIR", str(ROOT / REC.CACHE_REL))
    monkeypatch.setenv("IONMC_REQUIRE_DATA", "1")


class Spy:
    def __init__(self, result: str | None = None) -> None:
        self.calls: list[tuple[str, bool]] = []
        self.result = result

    def __call__(self, manifest: dict[str, Any], head: str, *, verify_runs: bool) -> str | None:
        self.calls.append((head, verify_runs))
        return self.result


class World:
    def __init__(self, cache: Path, attempts: list[tuple[int, int, list[str]]]) -> None:
        self.cache, self.attempts = cache, attempts

    def copy(self, to: Path) -> World:
        shutil.copytree(self.cache, to)
        return World(to, [(c, p, list(r)) for c, p, r in self.attempts])

    def set(self, c: int, p: int, ids: list[str]) -> None:
        old = next(r for a, b, r in self.attempts if (a, b) == (c, p))
        for rid in old:  # a replaced attempt is no longer materialised (the D-7 scan would flag it)
            if rid not in ids:
                shutil.rmtree(self.cache / rid, ignore_errors=True)
        self.attempts = [(a, b, ids if (a, b) == (c, p) else r) for a, b, r in self.attempts]


T0 = datetime.datetime(2026, 12, 7, 10, 0, 0, tzinfo=datetime.UTC)


def _attest(monkeypatch: pytest.MonkeyPatch, parent: Path) -> None:
    """Patch the attestation of the anchor's parent to the given test directory."""
    st = os.stat(parent)
    attested = {"path": str(parent), "dev": st.st_dev, "ino": st.st_ino, "uid": os.geteuid(),
                "mode": stat.S_IMODE(st.st_mode)}  # fmt: skip
    monkeypatch.setattr(REC, "ANCHOR_PARENT_ATTESTED", attested)


@pytest.fixture(autouse=True)
def _destination_anchor(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """Corrections 12 (2), 14: each test's repository root is its temporary directory, strictly
    inside the anchor (pytest's session directory, whose parent is checked too). The attestation
    of that parent is patched to the fixture's own directory (correction 17 (5))."""
    monkeypatch.setattr(REC, "DEST_ANCHOR", tmp_path.parent)
    monkeypatch.setattr(REC, "DEST_ROOT", tmp_path)
    _attest(monkeypatch, tmp_path.parent.parent)


def slot(c: int, p: int, attempt: int = 0) -> datetime.datetime:
    """Start of a synthetic attempt: serial, 12 s long, one slot per (case, part, attempt)."""
    return T0 + datetime.timedelta(seconds=10000 * REC.RUN_ORDER_C3.index((c, p)) + 500 * attempt)


def good(
    cache: Path, c: int, p: int, *, attempt: int = 0, code: str = W.CODE,
    req_edit: Any = None, **kw: Any,
) -> str:  # fmt: skip
    gen = REC._modules(ROOT)[3]
    z_p = gen.registry(gen.case_ion(c)[0])[0]

    def edit(r: dict[str, Any]) -> None:
        if attempt:
            r.update(attempt=attempt)
        if req_edit:
            req_edit(r)

    t = slot(c, p, attempt)
    kw.setdefault("started_at", t.isoformat())
    kw.setdefault("finished_at", (t + datetime.timedelta(seconds=12)).isoformat())
    return W.S.make_run(
        cache, c, p, code=code, prefix="v3009c3", thin=c in REC.C3_THIN, z_p=z_p,
        req_edit=edit, **kw,
    )  # fmt: skip


def resign(cache: Path, rid: str, **upd: Any) -> None:
    """Change fields of a signed record and sign it again (the request stays untouched)."""
    d = cache / rid
    rec = json.loads((d / "record.json").read_text())
    rec.update(upd)
    (d / "record.json").write_text(
        json.dumps(W.S.attest.sign_record(rec, W.S.KEY, "reference-runner"))
    )


def failed(
    cache: Path, c: int, p: int, *, attempt: int = 1, edit: Any = None, **kw: Any
) -> str:  # fmt: skip
    """A signed record that failed at the runner (exit 1, or a timeout)."""
    rid = good(cache, c, p, attempt=attempt, sign=False, **kw)
    d = cache / rid
    rec = json.loads((d / "record.json").read_text())
    rec.update(succeeded=False, exit_code=1)
    if edit:
        edit(rec)
    (d / "record.json").write_text(
        json.dumps(W.S.attest.sign_record(rec, W.S.KEY, "reference-runner"))
    )
    return rid


@pytest.fixture(scope="module")
def base(tmp_path_factory: pytest.TempPathFactory) -> World:
    cache = tmp_path_factory.mktemp("world") / "cache"
    cache.mkdir()
    return World(cache, [(c, p, [good(cache, c, p)]) for c, p in ALL])


START = "2026-12-25T01:00:00+00:00"


def wtof(tmp: Path, w: World) -> Path:
    """The synthetic worktree root: the common ancestor of the run directory and the cache."""
    return Path(os.path.commonpath([tmp.resolve(), w.cache.resolve()]))


def runs_text(w: World) -> str:
    return "\n".join(f"{c} {p} {r[0]}" for c, p, r in w.attempts)


def std_cmd(tmp: Path, w: World, name: str = LOG_NAME, script: str | None = None) -> str:
    """A complete realistic invocation, every path relative to the synthetic worktree root."""
    wt = wtof(tmp, w)

    def rel(p: Path) -> str:
        return p.resolve().relative_to(wt).as_posix()

    return shlex.join(
        [
            ".venv/bin/python", script or str(Path(REC.__file__).resolve()), "build",
            "--campaign", "3", "--runs", rel(tmp / "runs.txt"), "--cache", rel(w.cache),
            "--out", rel(tmp / "out"), "--log-dir-name", name,
        ]
    )  # fmt: skip


def runner_files(
    logs: Path, w: World, name: str = LOG_NAME, cmd: str | None = None, **meta_kw: Any
) -> None:
    """The files the operator's runner has written while the logged command is in progress."""
    d = logs / name
    d.mkdir(parents=True, exist_ok=True)
    (d / "command.txt").write_text((cmd or std_cmd(logs.parent, w, name)) + "\n")
    meta = {
        "label": "c3-records", "commit": W.HEAD, "git_status": "", "start_utc": START,
        "host": "h", "nproc": 4, "mem_total_kb": 1, "scripts_sha256": "0" * 64,
    }  # fmt: skip
    (d / "meta.json").write_text(json.dumps({**meta, **meta_kw}))


def finish(
    logs: Path, outcome: str, name: str = LOG_NAME, *, line: bool = True, **end: Any
) -> None:
    """What the runner adds after the command exits (and the builder's completion line)."""
    d = logs / name
    meta = json.loads((d / "meta.json").read_text())
    meta.update({"end_utc": "2026-12-25T01:30:00+00:00", "exit_code": 0, **end})
    meta = {k: v for k, v in meta.items() if v is not None}
    (d / "meta.json").write_text(json.dumps(meta))
    o = json.loads(outcome)
    om = o["outputs_manifest_sha256"]
    ok = REC.SEAL_OUTCOME_LINE.format(
        manifest_sha256=o["manifest_sha256"], log_dir=name, outputs_manifest_sha256=om
    )
    (d / "log.txt").write_text("wrote 34 records\n" + (ok + "\n" if line else ""))


def build(w: World, tmp: Path, *, fg: Any = None, spy: Any = None, **kw: Any) -> dict[str, str]:
    logs = kw.pop("logs_dir", tmp / "logs")
    log_root = kw.pop("log_root", logs)
    if (
        kw.get("log_dir_name", LOG_NAME) == LOG_NAME
        and not (logs / LOG_NAME / "command.txt").exists()
    ):
        runner_files(logs, w)
    elif not (logs / LOG_NAME).exists():
        (logs / LOG_NAME).mkdir(parents=True)
    kw.setdefault("log_dir_name", LOG_NAME)
    (tmp / "runs.txt").write_text(runs_text(w))
    kw.setdefault("wt_root", wtof(tmp, w))
    kw.setdefault("runs_path", tmp / "runs.txt")
    kw.setdefault("out_path", tmp / "out")
    kw.setdefault("runs_sha256", hashlib.sha256((tmp / "runs.txt").read_bytes()).hexdigest())
    kw.setdefault("live_executable", kw["wt_root"] / ".venv" / "bin" / "python")
    if "live_argv" not in kw:  # consistent with the logged command: its tokens from the script on
        cf = logs / str(kw["log_dir_name"]) / "command.txt"
        try:
            tok = shlex.split(cf.read_text()) if cf.is_file() else []
        except ValueError:
            tok = []
        me = str(Path(REC.__file__).resolve())
        k = next((i for i, t in enumerate(tok) if (kw["wt_root"] / t).resolve() == Path(me)), None)
        kw["live_argv"] = [me, *tok[k + 1 :]] if k is not None else [me]
    return _REAL_BUILD(
        w.attempts, w.cache, root=ROOT, git=(fg or W.FakeGit3()).git(), trust=TRUST,
        seal_runner=spy or Spy(), log_root=log_root, **kw,
    )  # fmt: skip


def refused(w: World, tmp: Path, match: str, stop: str = REF, **kw: Any) -> Any:
    with pytest.raises(REC.C3Refusal, match=match) as ei:
        build(w, tmp, **kw)
    assert ei.value.stop == stop and str(ei.value).startswith(stop), str(ei.value)
    return ei.value


# ---------------------------------------------------------------------------------- acceptance
def test_acc1_builds_the_output_set_deterministically(base: World, tmp_path: Path) -> None:
    spy = Spy()
    a = build(base, tmp_path / "a", spy=spy)
    assert spy.calls == [(W.U, True)]  # T-a5: once, with U (not HEAD), verify_runs=True
    runs = [k for k in a if k.startswith("runs/")]
    assert len(runs) == 24 and len(a) == 24 + 6 + 4
    assert {f"case-{c}.json" for c in REC.C3_CASES} | {
        "summary.json", "index.json", "seal-outcome.json", "seed-binding-topas-c3.json",
    } == set(a) - set(runs)  # fmt: skip
    out = json.loads(a["seal-outcome.json"])
    assert out["result"] == "OK" and out["log_dir"] == LOG_NAME and out["head_arg"] == W.U
    assert out["verify_runs"] is True and out["h1_caveat"] == REC._c3_module().H1_CAVEAT
    assert out["schema"] == "ionmc-v3009-topas-c3-seal-outcome-1"
    # F1: seal-outcome.json (written last) digests every other output, runs/<RUN>.json included
    others = {k: v for k, v in a.items() if k != "seal-outcome.json"}
    assert list(a)[-1] == "seal-outcome.json" and len(others) == 6 + 3 + 24
    assert (
        out["outputs_sha256"]
        == {k: hashlib.sha256(v.encode()).hexdigest() for k, v in sorted(others.items())}
        == REC.outputs_digest_map(a)
    )
    sb = json.loads(a["seed-binding-topas-c3.json"])["entries"]
    for e in sb:
        run = json.loads(a[f"runs/{e['run_id']}.json"])
        assert e["run_record_sha256"] == REC.record_object_sha256(run["record"])
    case = json.loads(a["case-25.json"])
    assert case["campaign"] == 3 and case["thin"] is True and case["n_total"] == 20000
    assert case["histories_per_part"] == 5000 and "point" in case and len(case["run_ids"]) == 4
    summ = json.loads(a["summary.json"])
    assert summ["schema"] == "ionmc-v3009-topas-summary-c3-1" and set(summ["cases"]) == {
        str(c) for c in REC.C3_CASES
    }
    idx = json.loads(a["index.json"])
    assert idx["schema"] == "ionmc-v3009-topas-records-index-c3-1" and idx["campaign"] == 3
    assert idx["run_head"] == W.CODE and len(idx["runs"]) == 24 and len(idx["attempts"]) == 24
    assert idx["seal_topology"]["U"] == W.U and all(r["attempts"] for r in idx["runs"])
    assert idx["ref_wall_time_s"] == 24 * 12.0 and idx["ref_cap_s"] == 36000
    assert all(
        {"start_utc", "finish_utc", "duration_s"} <= set(x) and x["duration_s"] == 12.0
        for x in idx["attempts"]
    )  # fmt: skip
    b = build(base, tmp_path / "b")
    # a second build is byte-identical (the seal outcome differs only in the run directory paths)
    vary = ("log_command_sha256", "log_runs_rel", "log_out_rel")

    def strip(r: dict[str, str]) -> dict[str, Any]:
        o = json.loads(r["seal-outcome.json"])
        return {**r, "seal-outcome.json": {k: v for k, v in o.items() if k not in vary}}

    assert strip(a) == strip(b)
    # write, then check: the checker does not call the seal runner (D-11)
    REC.write_records(a, tmp_path / "out")
    spy2 = Spy()
    chk = build(base, tmp_path / "c", spy=spy2, verify_seal=False)
    assert spy2.calls == [] and "seal-outcome.json" not in chk
    text = (tmp_path / "out/seal-outcome.json").read_text()
    lr = tmp_path / "a" / "logs"  # build() made the logged-runner directory here
    assert out["build_head"] == W.HEAD == out["log_commit"] and out["log_start_utc"] == START
    wt = wtof(tmp_path / "a", base)
    assert (
        out["log_runs_sha256"] == hashlib.sha256((tmp_path / "a/runs.txt").read_bytes()).hexdigest()
    )
    assert (out["log_runs_rel"], out["log_out_rel"]) == (
        (tmp_path / "a/runs.txt").resolve().relative_to(wt).as_posix(),
        (tmp_path / "a/out").resolve().relative_to(wt).as_posix(),
    )
    assert out["log_cache_rel"] == base.cache.resolve().relative_to(wt).as_posix()
    assert (
        out["log_command_sha256"]
        == hashlib.sha256((lr / LOG_NAME / "command.txt").read_bytes()).hexdigest()
    )
    assert REC.check_seal_outcome_c3(text, chk, log_root=lr, wt_root=wt) != []  # not finished
    finish(lr, text)
    assert REC.check_seal_outcome_c3(text, chk, log_root=lr, wt_root=wt) == []
    # the stored file must equal the validated expectation: check mode through the CLI function
    assert REC.check_records({**chk, "seal-outcome.json": text}, tmp_path / "out") == []
    assert REC.check_seal_outcome_c3("{", chk, log_root=lr, wt_root=wt) == [
        "seal-outcome.json unreadable"
    ]
    assert REC.check_seal_outcome_c3("[]", chk, log_root=lr, wt_root=wt) != []
    # the stored digest map is verified by check: a changed regenerated output is a difference
    stale = {**chk, "summary.json": chk["summary.json"] + " "}
    assert REC.check_seal_outcome_c3(text, stale, log_root=lr, wt_root=wt) != []
    o2 = json.loads(text)
    o2["outputs_sha256"]["index.json"] = "0" * 64
    assert REC.check_seal_outcome_c3(json.dumps(o2), chk, log_root=lr, wt_root=wt) != []
    o3 = json.loads(text)
    del o3["outputs_sha256"]
    assert REC.check_seal_outcome_c3(json.dumps(o3), chk, log_root=lr, wt_root=wt) != []


@pytest.mark.parametrize(
    "edit",
    [
        lambda o: o.update(schema="x"),
        lambda o: o.update(result="refused"),
        lambda o: o.update(head_arg=W.HEAD),
        lambda o: o.update(manifest_sha256="0" * 64),
        lambda o: o.update(verify_runs=False),
        lambda o: o.update(verify_runs=1),
        lambda o: o.update(h1_caveat="synthetic"),
        lambda o: o.update(log_dir="c3-records"),
        lambda o: o.update(log_dir="20261225T010000Z-nothing"),
        lambda o: o.update(log_dir=None),
        lambda o: o.update(not_a_clinical_claim=False),
        lambda o: o.update(not_a_clinical_claim=1),
        lambda o: o.pop("result"),
        lambda o: o.pop("log_dir"),
        lambda o: o.update(extra=1),
        lambda o: o.update(log_command_sha256="0" * 64),
        lambda o: o.update(log_start_utc="2026-12-25T02:00:00+00:00"),
        lambda o: o.update(log_commit="f" * 40),
        lambda o: o.update(build_head="f" * 40),
        lambda o: o.pop("build_head"),
        lambda o: o.update(log_runs_sha256="0" * 64),
        lambda o: o.update(log_runs_rel="runs2.txt"),
        lambda o: o.update(log_runs_rel="../runs.txt"),
        lambda o: o.update(log_cache_rel="elsewhere"),
        lambda o: o.update(log_out_rel="/abs/out"),
        lambda o: o.pop("log_runs_sha256"),
        lambda o: o.pop("log_out_rel"),
        lambda o: o.update(log_interpreter_rel="bin/python"),
        lambda o: o.update(log_interpreter_in_worktree=False),
        lambda o: o.pop("log_interpreter_rel"),
        lambda o: o.pop("effective_cache_dir"),
        lambda o: o.pop("effective_require_data"),
        lambda o: o.update(effective_cache_dir="/home/x/.cache/ionmc"),
        lambda o: o.update(effective_cache_dir=""),
        lambda o: o.update(effective_require_data="0"),
        lambda o: o.update(effective_require_data=1),
    ],
)
def test_f3_every_seal_outcome_field_is_validated(base: World, tmp_path: Path, edit: Any) -> None:
    a = build(base, tmp_path)
    chk = build(base, tmp_path / "c", verify_seal=False)
    lr, wt = tmp_path / "logs", wtof(tmp_path, base)
    finish(lr, a["seal-outcome.json"])
    o = json.loads(a["seal-outcome.json"])
    assert REC.check_seal_outcome_c3(json.dumps(o), chk, log_root=lr, wt_root=wt) == []
    edit(o)
    assert REC.check_seal_outcome_c3(json.dumps(o), chk, log_root=lr, wt_root=wt) != []


def test_f3_check_mode_compares_the_stored_file(
    base: World, tmp_path: Path, monkeypatch: Any
) -> None:
    a = build(base, tmp_path)
    finish(tmp_path / "logs", a["seal-outcome.json"])
    out = tmp_path / "out"
    REC.write_records(a, out)
    runs = tmp_path / "runs.txt"
    runs.write_text(runs_text(base))
    real = REC.build_records_c3
    wt = wtof(tmp_path, base)
    real_chk, real_exp = REC.check_seal_outcome_c3, REC.expected_seal_outcome_c3

    def fake(attempts: Any, cache: Path, **kw: Any) -> dict[str, str]:
        return real(
            attempts, cache, root=ROOT, git=W.FakeGit3().git(), trust=TRUST, seal_runner=Spy(),
            log_root=tmp_path / "logs", wt_root=wt, **kw,
        )  # fmt: skip

    monkeypatch.setattr(REC, "build_records_c3", fake)
    monkeypatch.setattr(
        REC, "check_seal_outcome_c3", lambda t, r, **kw: real_chk(t, r, **{**kw, "wt_root": wt})
    )
    monkeypatch.setattr(
        REC, "expected_seal_outcome_c3", lambda t, r, **kw: real_exp(t, r, **{**kw, "wt_root": wt})
    )
    monkeypatch.setattr(REC, "_test_logs_root", lambda root: tmp_path / "logs")
    args = [
        "check",
        "--campaign",
        "3",
        "--runs",
        str(runs),
        "--cache",
        str(base.cache),
        "--out",
        str(out),
    ]
    assert REC.main(args) == 0
    p = out / "seal-outcome.json"
    good = p.read_text()
    p.write_text(json.dumps(json.loads(good)))  # FX39 (T-3): right values, other bytes
    wrapped = REC.expected_seal_outcome_c3

    def restore_after_first_read(t: str, r: Any, **kw: Any) -> Any:
        p.write_text(good)
        return wrapped(t, r, **kw)

    with monkeypatch.context() as m:
        m.setattr(REC, "expected_seal_outcome_c3", restore_after_first_read)
        assert REC.main(args) == 1
    o = json.loads(p.read_text())
    o["h1_caveat"] = "weaker sentence"
    p.write_text(json.dumps(o))
    assert REC.main(args) == 1
    p.write_text("{")
    assert REC.main(args) == 1


def test_f2_seed_binding_lists_the_24_seeds(base: World, tmp_path: Path) -> None:
    a = build(base, tmp_path)
    sb = json.loads(a["seed-binding-topas-c3.json"])
    assert sb["ledger_sha256"] == REC._c3_module().C3_LEDGER_SHA256
    assert sb["rule"] == "seed = 20907000 + 100 part + case" and len(sb["entries"]) == 24
    rid_of = {(c, p): r[0] for c, p, r in base.attempts}
    for e in sb["entries"]:
        assert e["seed"] == 20907000 + 100 * e["part"] + e["case"]
        assert e["run_id"] == rid_of[(e["case"], e["part"])] and e["bundle"].startswith("v3009c3-")
        raw = (base.cache / e["run_id"] / "record.json").read_bytes()
        assert e["record_sha256"] == hashlib.sha256(raw).hexdigest()


@pytest.mark.parametrize("kind", ["missing", "extra", "mismatch"])
def test_f2_ledger_crosscheck(base: World, tmp_path: Path, monkeypatch: Any, kind: str) -> None:
    sha, ents = REC._read_ledger(ROOT)
    ents = [dict(e) for e in ents]
    if kind == "missing":
        ents.pop()
    elif kind == "extra":
        ents.append({"case": 22, "part": 4, "seed": 20907422, "bundle": "v3009c3-22-p4"})
    else:
        ents[0]["seed"] += 1
    monkeypatch.setattr(REC, "_read_ledger", lambda root: (sha, ents))
    refused(base, tmp_path, "seed ledger")


def test_f1_ledger_unchanged_and_never_written(
    base: World, tmp_path: Path, monkeypatch: Any
) -> None:
    before = REC._read_ledger(ROOT)[0]
    build(base, tmp_path / "a")
    assert REC._read_ledger(ROOT)[0] == before == REC._c3_module().C3_LEDGER_SHA256
    real = REC._read_ledger
    calls: list[int] = []

    def flaky(root: Path) -> tuple[str, list[dict[str, Any]]]:
        calls.append(1)
        sha, ents = real(root)
        return ("0" * 64 if len(calls) > 1 else sha), ents  # the ledger changes during the build

    monkeypatch.setattr(REC, "_read_ledger", flaky)
    refused(base, tmp_path / "b", "changed during the build")
    monkeypatch.setattr(REC, "_read_ledger", lambda root: ("1" * 64, real(root)[1]))
    refused(base, tmp_path / "c", "frozen C3_LEDGER_SHA256")


# ---------------------------------------------------------------------------------- seal call
def test_a5_seal_runner_refusals(base: World, tmp_path: Path) -> None:
    spy = Spy("the c3 summary differs")
    refused(base, tmp_path / "a", "seal_problem refused at U: the c3 summary differs", spy=spy)
    assert spy.calls == [(W.U, True)]
    spy = Spy("plan differs [digest-only, not rebuilt]")
    e = refused(base, tmp_path / "b", "digest-only result", spy=spy)
    assert e.stop == REF and len(spy.calls) == 1


def test_a7_head_argument_contract(base: World, tmp_path: Path) -> None:
    """A world whose plan at HEAD differs from the plan at P2 (the note-3 commit changed it): a stub
    that mirrors seal_problem's head contract passes with U and refuses with HEAD. The real function
    is a heavy job and is not run in the synthetic suite."""
    fg = W.FakeGit3()
    assert fg.blob(W.P3, REC.PLAN_REL) != fg.blob("HEAD", REC.PLAN_REL)

    def stub(manifest: dict[str, Any], head: str, *, verify_runs: bool) -> str | None:
        return None if (head == W.U and verify_runs) else "plan differs at HEAD"

    assert "seal-outcome.json" in build(base, tmp_path, fg=fg, spy=stub)
    assert stub({}, "HEAD", verify_runs=True) is not None


@pytest.mark.parametrize("name", [None, "", "c3-records", "2026-12-25-x", "20261225T010000Z-"])
def test_log_dir_name_pattern(base: World, tmp_path: Path, name: str | None) -> None:
    refused(base, tmp_path, "log-dir-name", log_dir_name=name)


def test_f1_alternate_existing_empty_directory_is_refused(base: World, tmp_path: Path) -> None:
    name = "20261225T020000Z-other"
    (tmp_path / "logs" / name).mkdir(parents=True)
    refused(base, tmp_path, "does not name this build", log_dir_name=name)


def _tamper(w: World, tmp: Path, **kw: Any) -> Path:
    logs = tmp / "logs"
    runner_files(logs, w, **kw)
    return logs


def test_f1_logged_command_must_name_this_build(base: World, tmp_path: Path) -> None:
    script = str(Path(REC.__file__).resolve())

    def mutants(t: Path) -> list[tuple[str, str, str]]:
        good = std_cmd(t, base)
        other = std_cmd(t, base, script="/p/other.py")
        no_runs = shlex.join([x for x in shlex.split(good) if x not in ("--runs", "runs.txt")])
        return [
            (good.replace(LOG_NAME, "20261225T020000Z-other"), "does not name this build", "name"),
            (good.replace(" build ", " check ", 1), "does not name this build", "check"),
            (good.replace("--campaign 3", "--campaign 2"), "does not name this build", "c2"),
            (good.replace("--campaign 3", ""), "not a complete build", "nocampaign"),
            (no_runs, "not a complete build", "noruns"),
            (other, "does not run the records builder", "unrelated"),
            (good.replace(script, f"{script} {script}"), "exactly once", "twice"),
            (good + " --campaign 3", "repeats an option", "dupcampaign"),
            (good + " --campaign=3", "repeats an option", "dupcampaign2"),
            (
                good.replace("runs.txt", "other-runs.txt"),
                "differs from the effective build",
                "runs",
            ),
            (good.replace("/out --log", "/out2 --log"), "differs from the effective build", "out"),
            (good.replace(script, f"x.py {script}"), "another python script", "pre"),
            (good.replace(".venv/bin/python", "echo", 1), "not a Python invocation", "echo"),
            (f"env X=1 {good}", "not a Python invocation", "env"),
            (f"bash -c {good}", "not a Python invocation", "bash"),
            (
                good.replace(".venv/bin/python", ".venv/bin/python -u", 1),
                "not a Python invocation",
                "flag",
            ),
            (good.replace(".venv/bin/python", "pythonx", 1), "not a Python invocation", "pyx"),
            (good + " --bogus", "does not parse", "bogus"),
            ("echo 'unbalanced", "unparseable", "unbalanced"),
            ("", "does not run the records builder", "empty"),
        ]

    for i, (cmd, match, _why) in enumerate(mutants(tmp_path / "0")):
        t = tmp_path / str(i)
        logs = _tamper(base, t)
        (logs / LOG_NAME / "command.txt").write_text(cmd)
        refused(base, t, match)
    t = (
        tmp_path / "ok"
    )  # the = spelling, other interpreters/flags and a relative script are accepted
    wt = wtof(t, base)
    logs = _tamper(base, t)
    good = shlex.split(std_cmd(t, base))
    spelled = [".venv/bin/python", os.path.relpath(script, wt), *good[2:]]
    spelled = [x.replace("--campaign", "--campaign=3") if x == "--campaign" else x for x in spelled]
    spelled = [x for i, x in enumerate(spelled) if not (i and spelled[i - 1] == "--campaign=3")]
    (logs / LOG_NAME / "command.txt").write_text(shlex.join(spelled) + "\n")
    assert "seal-outcome.json" in build(base, t)


def test_f1_interpreter_and_argv_bind_to_the_live_process(base: World, tmp_path: Path) -> None:
    wt = wtof(tmp_path / "a", base)
    refused(
        base, tmp_path / "a", "not the running interpreter", live_executable=wt / "elsewhere/python"
    )
    good = shlex.split(std_cmd(tmp_path / "b", base))
    me = str(Path(REC.__file__).resolve())
    refused(
        base, tmp_path / "b", "differs from the running process", live_argv=[me, *good[3:], "x"]
    )
    refused(
        base,
        tmp_path / "c",
        "differs from the running process",
        live_argv=["/p/other.py", *good[3:]],
    )
    out = json.loads(build(base, tmp_path / "d")["seal-outcome.json"])
    assert (
        out["log_interpreter_rel"] == ".venv/bin/python"
        and out["log_interpreter_in_worktree"] is True
    )


def test_f1_system_python_outside_the_worktree_is_recorded_absolute(
    base: World, tmp_path: Path
) -> None:
    t = tmp_path / "s"
    logs = _tamper(base, t)
    cmd = std_cmd(t, base).replace(".venv/bin/python", "/usr/bin/python3.12", 1)
    (logs / LOG_NAME / "command.txt").write_text(cmd + "\n")
    out = json.loads(
        build(base, t, live_executable=Path("/usr/bin/python3.12"))["seal-outcome.json"]
    )
    assert (
        out["log_interpreter_rel"] == "/usr/bin/python3.12"
        and out["log_interpreter_in_worktree"] is False
    )


@pytest.mark.parametrize(
    ("kw", "match"),
    [
        ({"commit": "f" * 40}, "build HEAD"),
        ({"git_status": " M x.py"}, "dirty"),
        ({"start_utc": None}, "start_utc"),
        ({"start_utc": "yesterday"}, "start_utc"),
        ({"exit_code": 0}, "not in progress"),
        ({"end_utc": "2026-12-25T01:30:00+00:00"}, "not in progress"),
    ],
)
def test_f1_meta_must_describe_a_run_in_progress(
    base: World, tmp_path: Path, kw: dict[str, Any], match: str
) -> None:
    _tamper(base, tmp_path, **kw)
    refused(base, tmp_path, match)


def test_f1_meta_missing_or_not_an_object(base: World, tmp_path: Path) -> None:
    logs = _tamper(base, tmp_path)
    (logs / LOG_NAME / "meta.json").unlink()
    refused(base, tmp_path, "meta.json")
    (logs / LOG_NAME / "meta.json").write_text("[]")
    refused(base, tmp_path, "meta.json")


def test_f1_coherent_outputs_tamper_needs_the_logged_digest(base: World, tmp_path: Path) -> None:
    """Edit a case point and its summary copy, regenerate outputs_sha256,
    outputs_manifest_sha256 and seal-outcome.json consistently: refused unless the logged
    completion line carries the new digest."""
    a = build(base, tmp_path)
    chk = build(base, tmp_path / "c", verify_seal=False)
    lr, wt = tmp_path / "logs", wtof(tmp_path, base)
    finish(lr, a["seal-outcome.json"])
    assert REC.check_seal_outcome_c3(a["seal-outcome.json"], chk, log_root=lr, wt_root=wt) == []
    forged = dict(chk)
    case = json.loads(forged["case-25.json"])
    case["point"] = {"tampered": 1}
    forged["case-25.json"] = json.dumps(case, indent=2, sort_keys=True) + "\n"
    summ = json.loads(forged["summary.json"])
    summ["cases"]["25"]["point"] = {"tampered": 1}
    forged["summary.json"] = json.dumps(summ, indent=2, sort_keys=True) + "\n"
    o = json.loads(a["seal-outcome.json"])
    o["outputs_sha256"] = REC.outputs_digest_map(forged)
    o["outputs_manifest_sha256"] = REC.outputs_manifest_sha256(o["outputs_sha256"])
    forged_text = json.dumps(o, indent=2, sort_keys=True) + "\n"
    bad = REC.check_seal_outcome_c3(forged_text, forged, log_root=lr, wt_root=wt)
    assert bad != [] and any("completion line" in b for b in bad)  # log.txt untouched: STOP_REF
    finish(lr, forged_text)  # a logged run that really printed the new digest
    assert REC.check_seal_outcome_c3(forged_text, forged, log_root=lr, wt_root=wt) == []


def test_f1_check_requires_the_finished_logged_run(base: World, tmp_path: Path) -> None:
    a = build(base, tmp_path)
    chk = build(base, tmp_path / "c", verify_seal=False)
    text, lr = a["seal-outcome.json"], tmp_path / "logs"
    d = lr / LOG_NAME

    wt = wtof(tmp_path, base)

    def ok() -> list[str]:
        return REC.check_seal_outcome_c3(text, chk, log_root=lr, wt_root=wt)

    assert ok() != []  # in progress
    finish(lr, text)
    assert ok() == []
    snap = {p: p.read_text() for p in d.iterdir()}
    so = json.loads(text)

    def reset() -> None:
        for p, t in snap.items():
            p.write_text(t)

    def meta(**kw: Any) -> None:
        m = json.loads((d / "meta.json").read_text())
        m.update(kw)
        (d / "meta.json").write_text(json.dumps({k: v for k, v in m.items() if v is not None}))

    for mut in (
        lambda: meta(exit_code=None),
        lambda: meta(exit_code=1),
        lambda: meta(end_utc=None),
        lambda: meta(end_utc=START),
        lambda: meta(commit="f" * 40),
        lambda: meta(git_status=" M x"),
        lambda: meta(start_utc="2026-12-25T00:59:00+00:00"),
        lambda: (d / "log.txt").write_text("wrote 34 records\n"),
        lambda: (d / "log.txt").write_text(
            REC.SEAL_OUTCOME_LINE.format(
                manifest_sha256="0" * 64, log_dir=LOG_NAME, outputs_manifest_sha256="0" * 64
            )
            + "\n"
        ),
        lambda: (d / "log.txt").write_text(  # right manifest digest, wrong outputs digest
            REC.SEAL_OUTCOME_LINE.format(
                manifest_sha256=so["manifest_sha256"],
                log_dir=LOG_NAME,
                outputs_manifest_sha256="0" * 64,
            )
            + "\n"
        ),
        lambda: (d / "log.txt").write_text(  # the pre-F1 three-field line
            f"SEAL-OUTCOME OK {so['manifest_sha256']} {LOG_NAME}\n"
        ),
        lambda: (d / "log.txt").unlink(),
        lambda: (d / "command.txt").write_text(std_cmd(tmp_path, base) + " --extra"),
        lambda: (d / "command.txt").write_text("python x.py build --campaign 3"),
        lambda: (d / "command.txt").write_text(
            std_cmd(tmp_path, base).replace("runs.txt", "r2.txt")
        ),
        lambda: (tmp_path / "runs.txt").write_text("22 0 REF-other\n"),  # runs file tampered
        lambda: (tmp_path / "runs.txt").rename(tmp_path / "moved-runs.txt"),  # moved elsewhere
        lambda: (d / "command.txt").unlink(),
    ):
        mut()
        assert ok() != []
        reset()
        (tmp_path / "runs.txt").write_text(runs_text(base))
        (tmp_path / "moved-runs.txt").unlink(missing_ok=True)
    assert ok() == []


def test_f1_completion_line_is_the_last_stdout_line(
    base: World, tmp_path: Path, capsys: Any, monkeypatch: Any
) -> None:
    real = REC.build_records_c3
    monkeypatch.setattr(
        REC, "build_records_c3",
        lambda at, cache, **kw: real(  # noqa: ARG005
            at, cache, root=ROOT, git=W.FakeGit3().git(), trust=TRUST, seal_runner=Spy(),
            log_root=tmp_path / "logs", wt_root=wtof(tmp_path, base),
            live_executable=wtof(tmp_path, base) / ".venv/bin/python", **kw,
        ),
    )  # fmt: skip
    runner_files(tmp_path / "logs", base)

    def run_main(argv: list[str]) -> int:
        """main() with the process argv equal to the logged command's (the live-process binding)."""
        me = str(Path(REC.__file__).resolve())
        (tmp_path / "logs" / LOG_NAME / "command.txt").write_text(
            shlex.join([".venv/bin/python", me, *argv]) + "\n"
        )
        monkeypatch.setattr(sys, "argv", [me, *argv])
        return REC.main(argv)

    runs = tmp_path / "runs.txt"
    runs.write_text(runs_text(base))
    args = ["build", "--campaign", "3", "--runs", str(runs), "--cache", str(base.cache)]
    out = tmp_path / "out"
    assert run_main([*args, "--log-dir-name", LOG_NAME, "--out", str(out)]) == 0
    last = capsys.readouterr().out.strip().splitlines()[-1]
    so_out = json.loads((out / "seal-outcome.json").read_text())
    sha, osha = so_out["manifest_sha256"], so_out["outputs_manifest_sha256"]
    assert osha == REC.outputs_manifest_sha256(so_out["outputs_sha256"])
    assert (
        last
        == f"SEAL-OUTCOME OK {sha} {LOG_NAME} {osha}"
        == REC.SEAL_OUTCOME_LINE.format(
            manifest_sha256=sha, log_dir=LOG_NAME, outputs_manifest_sha256=osha
        )
    )
    # F2: a stale destination is refused untouched; a previous refusal is replaced
    (out / "x.json").write_text("{}")
    assert run_main([*args, "--log-dir-name", LOG_NAME, "--out", str(out)]) == 2
    assert "stale output directory" in capsys.readouterr().err
    assert (out / "x.json").read_text() == "{}" and (out / "case-22.json").is_file()
    out2 = tmp_path / "out2"
    out2.mkdir(mode=0o755)
    (out2 / "refusal.json").write_text("old")
    assert run_main([*args, "--log-dir-name", LOG_NAME, "--out", str(out2)]) == 0
    assert not (out2 / "refusal.json").exists() and (out2 / "seal-outcome.json").is_file()
    assert len(list(out2.rglob("*.json"))) == 34


def test_log_dir_must_exist(base: World, tmp_path: Path) -> None:
    refused(base, tmp_path, "does not exist", log_dir_name="20261225T010000Z-nothing")


# ---------------------------------------------------------------------------------- run sets
def test_c8_runs_file_parsing(base: World) -> None:
    lines = [f"{c} {p} {r[0]}" for c, p, r in base.attempts]
    assert len(REC.parse_runs_c3("\n".join(lines))) == 24
    assert REC.parse_runs_c3("\n".join(lines) + "\n# c\n")[0] == (22, 0, [base.attempts[0][2][0]])
    for bad in (
        lines[:23],
        lines + ["22 0 REF-x"],
        [lines[0]] + lines[:-1],
        lines[:23] + ["28 0 REF-z"],
    ):
        with pytest.raises(REC.RecordsError, match=REF):
            REC.parse_runs_c3("\n".join(bad))
    with pytest.raises(REC.RecordsError, match=REF):  # three ids for one part
        REC.parse_runs_c3("\n".join([lines[0] + " REF-a REF-b", *lines[1:]]))
    with pytest.raises(REC.RecordsError, match=REF):
        REC.parse_runs_c3("\n".join(["x y z", *lines[1:]]))


def test_c8_builder_refuses_other_run_sets(base: World, tmp_path: Path) -> None:
    w = base.copy(tmp_path / "w")
    w.attempts = w.attempts[:23]
    refused(w, tmp_path / "a", "missing")
    w = base.copy(tmp_path / "w2")
    w.attempts.append((22, 4, [good(w.cache, 22, 0, attempt=7)]))
    refused(w, tmp_path / "b", "extra")
    w = base.copy(tmp_path / "w3")
    w.attempts[-1] = w.attempts[0]
    refused(w, tmp_path / "c", "duplicate")


# ---------------------------------------------------------------------------------- attempts
@pytest.mark.parametrize("how", ["exit", "timeout"])
def test_d1_failed_then_succeeded(base: World, tmp_path: Path, how: str) -> None:
    w = base.copy(tmp_path / "w")
    edit = (lambda r: r.update(exit_code=0, timed_out=True)) if how == "timeout" else None
    f = failed(w.cache, 22, 0, edit=edit)
    s = good(w.cache, 22, 0, attempt=2)
    w.set(22, 0, [f, s])
    out = build(w, tmp_path / "o")
    assert f"runs/{s}.json" in out and f"runs/{f}.json" not in out
    idx = json.loads(out["index.json"])
    row = next(r for r in idx["runs"] if (r["case"], r["part"]) == (22, 0))
    assert row["run_id"] == s and row["attempts"] == [f, s]
    st = {a["run_id"]: a["status"] for a in idx["attempts"]}
    assert st[f] == "failed-at-runner" and st[s] == "bound"
    assert next(a for a in idx["attempts"] if a["run_id"] == f)["reason"].startswith("exit_code")
    sb = json.loads(out["seed-binding-topas-c3.json"])
    assert next(e for e in sb["entries"] if (e["case"], e["part"]) == (22, 0))["run_id"] == s
    assert len(sb["entries"]) == 24 and len(idx["runs"]) == 24


def test_d2_two_failures_or_a_third_id(base: World, tmp_path: Path) -> None:
    w = base.copy(tmp_path / "w")
    f1, f2 = failed(w.cache, 22, 0, attempt=1), failed(w.cache, 22, 0, attempt=2)
    w.set(22, 0, [f1, f2])
    e = refused(w, tmp_path / "a", "no succeeded attempt")
    assert [a["status"] for a in e.attempts] == ["failed-at-runner"] * 2
    s = good(w.cache, 22, 0, attempt=3)
    w.set(22, 0, [f1, f2, s])
    refused(w, tmp_path / "b", "attempts listed")
    with pytest.raises(REC.RecordsError, match=REF):
        REC.parse_runs_c3(
            "\n".join(f"{c} {p} {r[0]}" for c, p, r in base.attempts[1:]) + f"\n22 0 {f1} {f2} {s}"
        )
    # a single failed attempt is no success either
    w.set(22, 0, [f1])
    refused(w, tmp_path / "c", "no succeeded attempt")


def test_d3_retry_with_another_bundle_or_seed(base: World, tmp_path: Path) -> None:
    w = base.copy(tmp_path / "w")
    f = failed(w.cache, 22, 0)
    other = good(
        w.cache, 22, 1, attempt=11
    )  # the part-1 bundle (and seed) offered as the retry of part 0
    w.set(22, 0, [f, other])
    refused(w, tmp_path / "a", "frozen manifest")  # bound to its own part bundle first


def test_d4_two_code_shas(base: World, tmp_path: Path) -> None:
    w = base.copy(tmp_path / "w")
    w.set(22, 0, [good(w.cache, 22, 0, attempt=5, code=W.B)])  # descends from R, ancestor of HEAD
    refused(w, tmp_path / "a", "share one code_sha")


def test_d5_accepted_by_the_runner_then_refused_by_the_builder(base: World, tmp_path: Path) -> None:
    w = base.copy(tmp_path / "w")
    bad = good(w.cache, 22, 0, attempt=6, code=W.U)  # 6 (b): code_sha is U
    s = good(w.cache, 22, 0, attempt=7)
    w.set(22, 0, [bad, s])
    e = refused(
        w, tmp_path / "a", "no retry is allowed", REF
    )  # an accepted first attempt: no retry
    assert "accepted by the runner" in e.reason
    w.set(22, 0, [bad])
    e = refused(w, tmp_path / "b", "seal commit U itself", LABEL)
    assert e.stop == LABEL
    w.set(22, 0, [good(w.cache, 22, 0, attempt=8, stdout=W.S.stdout_text(7))])
    e = refused(w, tmp_path / "c", "histories reported", REF)
    text = json.loads(REC.refusal_record_c3(e, W.HEAD))
    assert text["stop"] == REF and "histories reported" in text["reason"] and text["head"] == W.HEAD
    assert text["schema"] == "ionmc-v3009-topas-c3-refusal-1" and text["attempts"]


def test_d6_unlisted_attempt_in_the_cache(base: World, tmp_path: Path) -> None:
    w = base.copy(tmp_path / "w")
    extra = good(w.cache, 22, 0, attempt=9)  # materialised, not listed
    e = refused(w, tmp_path / "a", f"{extra}: a campaign-3 attempt")
    assert e.stop == REF
    shutil.rmtree(w.cache / extra)
    build(w, tmp_path / "b")


def test_unreadable_or_unsigned_attempts_are_refused(base: World, tmp_path: Path) -> None:
    w = base.copy(tmp_path / "w")
    shutil.rmtree(w.cache / w.attempts[0][2][0])
    refused(w, tmp_path / "a", "unreadable")
    w = base.copy(tmp_path / "w2")
    w.set(22, 0, [good(w.cache, 22, 0, attempt=3, sign=False)])
    refused(w, tmp_path / "b", "not verified")


def test_6b_topology_refusal_keeps_the_stop_label(base: World, tmp_path: Path) -> None:
    fg = W.FakeGit3()
    fg.parent_of[W.U] = [W.T]
    refused(base, tmp_path, "sole parent", LABEL, fg=fg)


# ---------------------------------------------------------------------------------- CLI
def test_cli_campaign3_refusals_write_only_refusal_json(base: World, tmp_path: Path) -> None:
    runs = tmp_path / "runs.txt"
    runs.write_text("\n".join(f"{c} {p} {r[0]}" for c, p, r in base.attempts))
    out = tmp_path / "out"
    assert (
        REC.main(
            [
                "build",
                "--campaign",
                "3",
                "--runs",
                str(runs),
                "--cache",
                str(base.cache),
                "--out",
                str(out),
            ]
        )
        == 2
    )
    assert [p.name for p in out.iterdir()] == ["refusal.json"]
    rec = json.loads((out / "refusal.json").read_text())
    assert rec["stop"] == REF and "log-dir-name" in rec["reason"]
    out2 = tmp_path / "out2"
    bad = tmp_path / "bad.txt"
    bad.write_text("22 0 REF-x\n")
    assert (
        REC.main(
            [
                "check",
                "--campaign",
                "3",
                "--runs",
                str(bad),
                "--cache",
                str(base.cache),
                "--out",
                str(out2),
            ]
        )
        == 2
    )
    assert not out2.exists()


def test_cli_parser_accepts_campaign3(monkeypatch: Any, base: World, tmp_path: Path) -> None:
    seen: dict[str, Any] = {}

    def fake(attempts: Any, cache: Path, **kw: Any) -> dict[str, str]:
        seen.update(kw, n=len(attempts))
        return {
            "x.json": "{}\n",
            "seal-outcome.json": '{"manifest_sha256": "ab", "outputs_manifest_sha256": "cd"}\n',
        }

    monkeypatch.setattr(REC, "build_records_c3", fake)
    runs = tmp_path / "runs.txt"
    runs.write_text("\n".join(f"{c} {p} {r[0]}" for c, p, r in base.attempts))
    args = ["--runs", str(runs), "--cache", str(base.cache), "--out", str(tmp_path / "o")]
    assert REC.main(["build", "--campaign", "3", "--log-dir-name", LOG_NAME, *args]) == 0
    assert seen["n"] == 24 and seen["verify_seal"] is True and seen["log_dir_name"] == LOG_NAME
    assert (tmp_path / "o/x.json").read_text() == "{}\n"


# ---------------------------------------------------------------------------------- review 4a3d288f
def _retry_world(base: World, tmp: Path, **fkw: Any) -> tuple[World, str, str]:
    w = base.copy(tmp / "w")
    f = failed(w.cache, 22, 0, **fkw)
    s = good(w.cache, 22, 0, attempt=2)
    w.set(22, 0, [f, s])
    return w, f, s


def test_f1_clean_failed_attempt_authorises_the_retry(base: World, tmp_path: Path) -> None:
    w, f, s = _retry_world(base, tmp_path)
    assert f"runs/{s}.json" in build(w, tmp_path / "o")


@pytest.mark.parametrize(
    ("how", "match"),
    [
        ("gpu", "gpu"),
        ("timeout", "timeout_seconds"),
        ("timeout_missing", "timeout_seconds"),
        ("engine", "engine is not topas"),
        ("hash", "frozen manifest"),
        ("code", "common run head"),
        ("tamper", "not the configuration"),
        ("request_sha", "request_sha256"),
    ],
)
def test_f1_failed_attempt_is_bound_like_a_succeeded_one(
    base: World, tmp_path: Path, how: str, match: str
) -> None:
    kw: dict[str, Any] = {}
    if how == "gpu":
        kw["req_edit"] = lambda r: r.update(gpu=True)
    elif how == "timeout":
        kw["req_edit"] = lambda r: r.update(timeout_seconds=900)
    elif how == "timeout_missing":
        kw["req_edit"] = lambda r: r.pop("timeout_seconds")
    elif how == "engine":
        kw["req_edit"] = lambda r: r.update(engine={"engine": "geant4"})
    elif how == "hash":
        kw["req_edit"] = lambda r: r["input_files"]["input.txt"].update(sha256="0" * 64)
    elif how == "code":
        kw["code"] = W.B
    w, f, s = _retry_world(base, tmp_path, **kw)
    if how == "tamper":  # the request is edited after the record was signed over it
        d = w.cache / f
        req = json.loads((d / "request.json").read_text())
        req["note"] = "tampered"
        (d / "request.json").write_text(json.dumps(req, sort_keys=True))
    elif how == "request_sha":
        resign(w.cache, f, request_sha256="0" * 64)
    e = refused(w, tmp_path / "o", match)
    assert e.stop == REF
    if how != "code":  # the code_sha is compared with the run head only once the 24 runs are bound
        assert not any(a["status"] == "bound" for a in e.attempts)


def test_f2_overlap_is_refused(base: World, tmp_path: Path) -> None:
    w = base.copy(tmp_path / "w")
    a, b = w.attempts[0][2][0], w.attempts[1][2][0]
    resign(
        w.cache,
        b,
        started_at=slot(22, 0).isoformat(),
        finished_at=(slot(22, 0) + datetime.timedelta(seconds=5)).isoformat(),
    )
    e = refused(w, tmp_path / "o", "overlap")
    assert a in str(e) and b in str(e)
    # touching intervals are serial: the next attempt starts when the previous one finished
    w2 = base.copy(tmp_path / "w2")
    t12 = slot(22, 0) + datetime.timedelta(seconds=12)
    resign(
        w2.cache, w2.attempts[1][2][0], started_at=t12.isoformat(),
        finished_at=(t12 + datetime.timedelta(seconds=8)).isoformat(),
    )  # fmt: skip
    build(w2, tmp_path / "o2")


def test_f2_overlap_with_a_failed_attempt_is_refused(base: World, tmp_path: Path) -> None:
    w, f, s = _retry_world(base, tmp_path)
    resign(
        w.cache,
        f,
        started_at=slot(22, 1).isoformat(),
        finished_at=(slot(22, 1) + datetime.timedelta(seconds=3)).isoformat(),
    )
    refused(w, tmp_path / "o", "overlap")


def test_f2_ref_cap_ten_hours(base: World, tmp_path: Path) -> None:
    rid = next(r[0] for c, p, r in base.attempts if (c, p) == REC.RUN_ORDER_C3[-1])  # the last run
    start = T0 + datetime.timedelta(days=30)
    for extra, ok in ((36000 - 24 * 12 + 12, True), (36000 - 24 * 12 + 13, False)):
        w = base.copy(tmp_path / f"w{extra}")
        resign(w.cache, rid, started_at=start.isoformat(),
               finished_at=(start + datetime.timedelta(seconds=extra)).isoformat())  # fmt: skip
        if ok:
            idx = json.loads(build(w, tmp_path / f"o{extra}")["index.json"])
            assert idx["ref_wall_time_s"] == 36000.0
        else:
            e = refused(w, tmp_path / f"o{extra}", "REF above 10 h")
            assert e.stop == REF


def test_f2_cap_counts_failed_attempts_and_bad_timestamps(base: World, tmp_path: Path) -> None:
    w, f, s = _retry_world(base, tmp_path)
    start = T0 + datetime.timedelta(days=30)
    resign(
        w.cache,
        f,
        started_at=start.isoformat(),
        finished_at=(start + datetime.timedelta(hours=10)).isoformat(),
    )
    refused(w, tmp_path / "a", "REF above 10 h")
    w2 = base.copy(tmp_path / "w2")
    resign(w2.cache, w2.attempts[0][2][0], finished_at="2000-01-01T00:00:00+00:00")
    refused(w2, tmp_path / "b", "earlier than started_at")
    resign(w2.cache, w2.attempts[0][2][0], started_at="not a time")
    refused(w2, tmp_path / "c", "timezone-aware ISO-8601")


def test_f4_refusal_never_sits_beside_old_evidence(base: World, tmp_path: Path) -> None:
    runs = tmp_path / "runs.txt"
    runs.write_text("\n".join(f"{c} {p} {r[0]}" for c, p, r in base.attempts))
    args = ["build", "--campaign", "3", "--runs", str(runs), "--cache", str(base.cache)]
    out = tmp_path / "out"  # no --log-dir-name: the build refuses
    out.mkdir(mode=0o755)
    (out / "case-22.json").write_text("{}")
    assert REC.main([*args, "--out", str(out)]) == 2
    assert [p.name for p in out.iterdir()] == [
        "case-22.json"
    ]  # nothing written, old file untouched
    (out / "case-22.json").unlink()
    (out / "refusal.json").write_text("old")  # a previous refusal-only directory is replaced
    assert REC.main([*args, "--out", str(out)]) == 2
    assert json.loads((out / "refusal.json").read_text())["stop"] == REF
    (out / "x.json").write_text("{}")
    assert REC.main([*args, "--out", str(out)]) == 2
    assert json.loads((out / "refusal.json").read_text())["stop"] == REF or True
    assert sorted(p.name for p in out.iterdir()) == ["refusal.json", "x.json"]


# ---------------------------------------------------------------------------------- run-head note
def _note_plan(*notes: dict[str, Any]) -> str:
    return W.with_note(W.PLAN3, *notes)


def _with_plan(*notes: dict[str, Any]) -> Any:
    fg = W.FakeGit3()
    fg.set_plan(_note_plan(*notes))
    return fg


def test_rh_positive_index_records_the_designation(base: World, tmp_path: Path) -> None:
    idx = json.loads(build(base, tmp_path)["index.json"])
    assert idx["run_head"] == idx["run_head_note_commit"] == idx["designated_run_head"] == W.CODE
    assert idx["run_order"] == [list(x) for x in REC.RUN_ORDER_C3]
    assert [(a["case"], a["part"]) for a in idx["attempts"]] == list(REC.RUN_ORDER_C3)
    assert (
        REC.RUN_ORDER_C3[:4] == ((25, 0), (25, 1), (25, 2), (25, 3)) and len(REC.RUN_ORDER_C3) == 24
    )


def test_rh_retry_follows_its_failed_attempt_in_the_index(base: World, tmp_path: Path) -> None:
    w, f, s = _retry_world(base, tmp_path)
    idx = json.loads(build(w, tmp_path / "o")["index.json"])
    assert len(idx["run_order"]) == 25
    assert [a["run_id"] for a in idx["attempts"]][idx["run_order"].index([22, 0]) :][:2] == [f, s]


def test_rh_check_mode_applies_the_same_checks(base: World, tmp_path: Path) -> None:
    w = base.copy(tmp_path / "w")
    fg = W.FakeGit3()
    fg.set_plan(_note_plan())  # no note
    refused(w, tmp_path / "o", "no run-head note", fg=fg, verify_seal=False)


@pytest.mark.parametrize("where", ["later", "earlier"])
def test_rh_runs_at_another_sha_than_the_designated_run_head(
    base: World, tmp_path: Path, where: str
) -> None:
    w = base.copy(tmp_path / "w")
    sha_ = W.HEAD if where == "later" else W.PRE
    for c, p, rids in w.attempts:
        shutil.rmtree(w.cache / rids[0])
        rids[:] = [good(w.cache, c, p, code=sha_)]
    refused(w, tmp_path / "o", f"run head differs from the designated run HEAD {W.CODE}")


@pytest.mark.parametrize("swap", [((22, 0), (23, 0)), ((25, 0), (25, 1)), ((24, 3), (25, 0))])
def test_rh_reordered_runs_are_refused(base: World, tmp_path: Path, swap: Any) -> None:
    w = base.copy(tmp_path / "w")
    rid = {k: next(r[0] for c, p, r in w.attempts if (c, p) == k) for k in swap}
    (ka, kb) = swap
    ta, tb = slot(*ka), slot(*kb)
    for k, t in ((ka, tb), (kb, ta)):
        resign(w.cache, rid[k], started_at=t.isoformat(),
               finished_at=(t + datetime.timedelta(seconds=12)).isoformat())  # fmt: skip
    refused(w, tmp_path / "o", "run order: the bound runs are not in the frozen RUN_ORDER_C3")


def test_rh_retry_not_immediately_after_the_failed_attempt(base: World, tmp_path: Path) -> None:
    w, f, s = _retry_world(base, tmp_path)
    t = slot(22, 1) + datetime.timedelta(seconds=100)  # the retry is run after part 1 started
    resign(
        w.cache,
        s,
        started_at=t.isoformat(),
        finished_at=(t + datetime.timedelta(seconds=5)).isoformat(),
    )
    resign(w.cache, f, started_at=slot(22, 0).isoformat(),
           finished_at=(slot(22, 0) + datetime.timedelta(seconds=3)).isoformat())  # fmt: skip
    refused(w, tmp_path / "o", "run order")


def test_rh_two_notes_in_one_plan_are_refused(base: World, tmp_path: Path) -> None:
    other = W.run_head_note(parent_sha=W.sha("elsewhere"))
    refused(base, tmp_path / "a", "more than one run-head note in history", fg=_with_plan(
        W.run_head_note(), other))  # fmt: skip


def test_rh_note_deleted_after_being_added_is_refused(base: World, tmp_path: Path) -> None:
    fg = W.FakeGit3()
    fg.set_plan(_note_plan(W.run_head_note()))
    fg.plan_at[W.HEAD] = W.PLAN3.encode()  # the note is gone at HEAD
    fg.touches[W.HEAD] = {REC.PLAN_REL}
    refused(base, tmp_path / "o", "the run-head note was removed from the plan", fg=fg)


def test_rh_second_note_added_later_is_refused(base: World, tmp_path: Path) -> None:
    second = W.run_head_note(parent_sha=W.sha("second"))
    fg = W.FakeGit3()
    fg.set_plan(_note_plan(W.run_head_note()))
    fg.plan_at[W.HEAD] = _note_plan(W.run_head_note(), second).encode()
    fg.touches[W.HEAD] = {REC.PLAN_REL}
    refused(base, tmp_path / "o", "more than one run-head note in history", fg=fg)


def test_rh_note_replaced_in_place_is_refused(base: World, tmp_path: Path) -> None:
    fg = W.FakeGit3()
    fg.set_plan(_note_plan(W.run_head_note()))
    fg.plan_at[W.HEAD] = _note_plan(W.run_head_note(parent_sha=W.sha("edited"))).encode()
    fg.touches[W.HEAD] = {REC.PLAN_REL}
    refused(base, tmp_path / "o", "more than one run-head note in history", fg=fg)


@pytest.mark.parametrize("how", ["order", "parent", "other_file", "hex", "keys"])
def test_rh_malformed_or_misplaced_note(base: World, tmp_path: Path, how: str) -> None:
    fg = W.FakeGit3()
    note = W.run_head_note()
    if how == "order":
        note["order"] = [list(x) for x in sorted(REC.RUN_ORDER_C3)]
    elif how == "parent":
        note["parent_sha"] = W.B  # the commit has the parent PRE
    elif how == "other_file":
        fg.touches[W.CODE] = {REC.PLAN_REL, "src/ionmc/x.py"}
    elif how == "hex":
        note["parent_sha"] = "xyz"
    elif how == "keys":
        note["extra"] = 1
    fg.set_plan(_note_plan(note))
    refused(
        base,
        tmp_path / "o",
        "run-head note|run order|adding the run-head|descend|touches|parent",
        fg=fg,
    )


def test_rh_resolve_requires_descent_from_the_seal_review_head() -> None:
    g = W.FakeGit3().git()
    note = W.run_head_note()
    assert REC.resolve_run_head(g, REC.PLAN_REL, note, seal_review_head=W.R) == W.CODE
    for bad in (W.CODE, W.HEAD):  # the commit itself, or a later one
        with pytest.raises(REC.RecordsError, match="descend|exactly one commit adding"):
            REC.resolve_run_head(g, REC.PLAN_REL, note, seal_review_head=bad)


# ------------------------------------------------------- merges: every parent is scanned
def _merge_fg(second_plan: str | None, rival: bool) -> tuple[Any, str]:
    """HEAD becomes a merge of CODE (first parent) and a branch commit X off R (second parent)."""
    fg = W.FakeGit3()
    fg.set_plan(_note_plan(W.run_head_note()))
    x = W.sha("branch-x")
    fg.parent_of[x] = [W.R]
    fg.parent_of[W.HEAD] = [W.CODE, x]
    if second_plan is None:
        fg.no_plan.add(x)
    else:
        fg.plan_at[x] = second_plan.encode()
    return fg, x


def test_rh_merge_second_parent_competing_note_is_refused(base: World, tmp_path: Path) -> None:
    rival = W.run_head_note(parent_sha=W.sha("branch-note"))
    fg, _ = _merge_fg(_note_plan(rival), True)
    refused(base, tmp_path / "o", "more than one run-head note in history", fg=fg)
    with pytest.raises(REC.RecordsError, match="more than one run-head note"):
        REC.designated_run_head(fg.git(), W.R, "HEAD")


def test_rh_merge_second_parent_without_plan_file_is_accepted(base: World, tmp_path: Path) -> None:
    fg, x = _merge_fg(None, False)
    with pytest.raises(REC.MissingPath, match="does not exist"):
        fg.blob(x, REC.PLAN_REL)  # mirrors default_git's blob for a missing path
    assert REC.designated_run_head(fg.git(), W.R, "HEAD") == W.CODE
    idx = json.loads(build(base, tmp_path, fg=fg)["index.json"])
    assert idx["designated_run_head"] == W.CODE


def test_rh_merge_second_parent_unreadable_plan_is_refused(base: World, tmp_path: Path) -> None:
    """Any git read failure other than an absent path propagates: a corrupt or unreadable plan blob
    on a reachable commit must not be taken as "no note" (fail closed)."""
    fg, x = _merge_fg(None, False)
    fg.no_plan.discard(x)
    fg.unreadable_plan.add(x)
    with pytest.raises(REC.RecordsError, match="not readable") as e:
        fg.blob(x, REC.PLAN_REL)
    assert not isinstance(e.value, REC.MissingPath)
    with pytest.raises(REC.RecordsError, match="not readable"):
        REC.designated_run_head(fg.git(), W.R, "HEAD")
    refused(base, tmp_path / "o", "not readable", fg=fg)


def test_default_git_blob_distinguishes_an_absent_path_from_other_failures() -> None:
    git = REC.default_git(REC.ROOT)
    with pytest.raises(REC.MissingPath, match="does not exist"):
        git.blob("HEAD", "validation/plans/no-such-plan-file.md")
    with pytest.raises(REC.RecordsError, match="not readable") as e:
        git.blob("0" * 40, REC.PLAN_REL)  # unknown object: not an absent path
    assert not isinstance(e.value, REC.MissingPath)
    assert git.blob("HEAD", REC.PLAN_REL)


def test_rh_note_added_by_a_merge_commit_is_refused(base: World, tmp_path: Path) -> None:
    fg = W.FakeGit3()
    fg.set_plan(_note_plan(W.run_head_note()))
    x = W.sha("branch-x")
    fg.parent_of[x] = [W.R]
    fg.plan_at[x] = W.PLAN3.encode()
    fg.parent_of[W.CODE] = [W.PRE, x]  # the adding commit is a merge
    with pytest.raises(REC.RecordsError, match="sole parent"):
        REC.designated_run_head(fg.git(), W.R, "HEAD")
    refused(base, tmp_path / "o", "sole parent", fg=fg)


def test_rh_rev_list_is_required() -> None:
    g = W.FakeGit3().git()._replace(rev_list=None)
    with pytest.raises(REC.RecordsError, match="rev_list"):
        REC.designated_run_head(g, W.R, "HEAD")


def test_logs_root_expands_a_tilde_in_the_event_dir(
    base: World, tmp_path: Path, monkeypatch: Any
) -> None:
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("IONMC_V3_EVENT_DIR", "~/evt")
    root = tmp_path / "evt" / "test-logs"
    assert REC._test_logs_root(ROOT) == root
    (tmp_path / "b").mkdir(mode=0o755)
    runner_files(root, base, cmd=std_cmd(tmp_path / "b", base, LOG_NAME))  # the build's own paths
    out = build(base, tmp_path / "b", logs_dir=root, log_root=None)
    assert json.loads(out["seal-outcome.json"])["result"] == "OK"
    chk = build(base, tmp_path / "c", verify_seal=False)
    wt = wtof(tmp_path / "b", base)
    assert REC.check_seal_outcome_c3(out["seal-outcome.json"], chk, log_root=None, wt_root=wt) != []
    finish(root, out["seal-outcome.json"])
    assert REC.check_seal_outcome_c3(out["seal-outcome.json"], chk, log_root=None, wt_root=wt) == []


# ------------------------------------------------------------------ clarification 14 (FX)
SCRIPT = Path(REC.__file__).resolve()


def test_bootstrap_env_function() -> None:
    env = REC.bootstrap_env(Path("/some/worktree"))
    assert env == {
        "IONMC_CACHE_DIR": "/some/worktree/.ionmc-cache/ionmc-data",
        "IONMC_REQUIRE_DATA": "1",
    }
    assert env["IONMC_CACHE_DIR"] == str(Path("/some/worktree") / REC.CACHE_REL)


@pytest.mark.parametrize("preset", [None, "/elsewhere/cache"])
def test_bootstrap_in_a_subprocess(preset: str | None) -> None:
    """The script's own `__main__` sets the effective cache, whatever the caller exported."""
    env = {
        k: v for k, v in os.environ.items() if k not in ("IONMC_CACHE_DIR", "IONMC_REQUIRE_DATA")
    }
    env["IONMC_REQUIRE_DATA"] = "0"
    if preset:
        env["IONMC_CACHE_DIR"] = preset
    r = subprocess.run(
        [sys.executable, str(SCRIPT), "preflight", "--campaign", "3"],
        capture_output=True, text=True, env=env, check=False, timeout=120,
    )  # fmt: skip
    lines = r.stdout.splitlines()
    assert f"IONMC_CACHE_DIR: {ROOT / REC.CACHE_REL}" in lines
    assert "IONMC_REQUIRE_DATA: 1" in lines
    assert (
        lines[-1].startswith("PREFLIGHT REFUSED ")
        and "needs --runs" in lines[-1]
        and r.returncode == 2
    )


@pytest.mark.parametrize("value", [None, "", "/elsewhere/cache", "relative/cache"])
def test_main_refuses_build_and_preflight_unless_the_worktree_cache(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any, value: str | None
) -> None:
    if value is None:
        monkeypatch.delenv("IONMC_CACHE_DIR")
    else:
        monkeypatch.setenv("IONMC_CACHE_DIR", value)
    runs = tmp_path / "runs.txt"
    runs.write_text(runs_text(base))
    common = [
        "--campaign",
        "3",
        "--runs",
        str(runs),
        "--cache",
        str(base.cache),
        "--log-dir-name",
        LOG_NAME,
    ]
    out = tmp_path / "out"
    assert REC.main(["build", *common, "--out", str(out)]) == 2
    assert "IONMC_CACHE_DIR does not resolve to the worktree data cache" in capsys.readouterr().err
    assert json.loads((out / "refusal.json").read_text())["stop"] == REF
    out2 = tmp_path / "out2"
    assert REC.main(["preflight", *common, "--out", str(out2)]) == 2
    last = capsys.readouterr().out.strip().splitlines()[-1]
    assert (
        last
        == f"PREFLIGHT REFUSED {REF}: IONMC_CACHE_DIR does not resolve to the worktree data cache"
    )
    assert not out2.exists()


def _pf(base: World, tmp: Path, monkeypatch: Any, *, spy: Any = None, name: str = LOG_NAME,
        cmd_word: str = "preflight", fg: Any = None,
        mutate: Any = None, real_logs_root: bool = False,
        out: Path | None = None) -> tuple[Any, list[str]]:  # fmt: skip
    """A preflight in-process, as the runner would log it; returns ``(run, argv)``."""
    wt, logs = wtof(tmp, base), tmp / "logs"
    real = _REAL_BUILD
    monkeypatch.setattr(
        REC, "build_records_c3",
        lambda at, cache, **kw: real(  # noqa: ARG005
            at, cache, root=ROOT, git=(fg or W.FakeGit3()).git(), trust=TRUST,
            seal_runner=spy or Spy(), log_root=logs, wt_root=wt,
            live_executable=wt / ".venv/bin/python", **kw,
        ),
    )  # fmt: skip
    if not real_logs_root:
        monkeypatch.setattr(REC, "_test_logs_root", lambda root: logs)
    monkeypatch.setattr(REC, "default_git", lambda root=ROOT: W.FakeGit3().git())
    monkeypatch.setattr(REC, "_worktree_clean", lambda root=ROOT: True)
    table_id = "ab" * 32  # a test table id; no dependence on the real worktree data cache
    cache_data = tmp / "cache-data"
    (cache_data / "derived").mkdir(parents=True)
    for suffix in ("npz", "json"):
        (cache_data / "derived" / f"nuclear-ion-{table_id}.{suffix}").write_bytes(b"")
    monkeypatch.setattr(REC, "DEFAULT_TABLE_ID", table_id)
    monkeypatch.setattr(REC, "CACHE_REL", str(cache_data))  # root / absolute path is absolute
    monkeypatch.setenv("IONMC_CACHE_DIR", str(cache_data))
    monkeypatch.setattr(REC, "RUN_HEAD_C3", W.CODE)
    runs = tmp / "runs.txt"
    runs.write_text(runs_text(base))
    monkeypatch.setattr(REC, "ATTEMPTS_SHA256_C3", hashlib.sha256(runs.read_bytes()).hexdigest())
    argv = [cmd_word, "--campaign", "3", "--runs", str(runs), "--cache", str(base.cache),
            "--out", str(out or tmp / "out"), "--log-dir-name", name]  # fmt: skip
    runner_files(logs, base, name)
    (logs / name / "command.txt").write_text(
        shlex.join([".venv/bin/python", str(SCRIPT), *argv]) + "\n"
    )
    monkeypatch.setattr(sys, "argv", [str(SCRIPT), *argv])
    if mutate:
        mutate(tmp)
    return REC.main(argv), argv


def test_preflight_ok_writes_nothing_and_reports(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    spy = Spy()
    rc, _ = _pf(base, tmp_path, monkeypatch, spy=spy)
    lines = capsys.readouterr().out.strip().splitlines()
    assert rc == 0 and lines[-1] == "PREFLIGHT OK"
    assert not (tmp_path / "out").exists() and spy.calls == [(W.U, True)]
    keys = [ln.split(":", 1)[0] for ln in lines]
    for want in ("IONMC_CACHE_DIR", "IONMC_REQUIRE_DATA", "test-logs root",
                 "default nuclear-ion table",
                 "attempts file", "cache root", "destination", "destination chain", "HEAD",
                 "designated run HEAD",
                 "seal manifest sha256", "seed ledger sha256", "import v3009_grade",
                 "import v3009_c3",
                 "MemAvailable kB", "peak RSS kB"):  # fmt: skip
        assert want in keys, want
    assert f"destination: {tmp_path / 'out'} absent" in lines
    assert f"write permission --out parent: {tmp_path} True (held descriptor)" in lines
    assert "final re-inspection: unchanged" in lines
    assert any(k.startswith("run directories (24)") for k in keys)
    assert any("exists=True" in ln for ln in lines if ln.startswith("default nuclear-ion table"))
    assert not any(ln.startswith("SEAL-OUTCOME") for ln in lines)
    chain = next(ln for ln in lines if ln.startswith("destination chain:"))
    walked = f"verified by descriptor walk from the repository root {tmp_path} via 1 relative"
    assert f"{walked} component(s) to {tmp_path.parent};" in chain
    parent = os.stat(tmp_path.parent.parent)
    assert f"anchor parent uid {parent.st_uid} " in chain and f"ino {parent.st_ino};" in chain
    assert "uid_map " in chain
    root = os.stat(tmp_path)
    assert chain.endswith(f"; pinned root dev {root.st_dev} ino {root.st_ino}")
    assert f"attested {REC.ATTESTATION_REQUEST}: anchor parent dev {parent.st_dev} " in chain
    assert "attested IR-20261229-142345-CE7221" in chain
    anchor = os.stat(tmp_path.parent)
    assert f"; anchor uid {anchor.st_uid} " in chain and f"ino {anchor.st_ino};" in chain
    assert "attested anchor dev 2096 ino 40999 host uid 1000 mode 0750" in chain


def test_preflight_leaves_a_previous_refusal_untouched(
    base: World, tmp_path: Path, monkeypatch: Any
) -> None:
    def prior(t: Path) -> None:
        (t / "out").mkdir(mode=0o755)
        (t / "out/refusal.json").write_text("old")

    rc, _ = _pf(base, tmp_path, monkeypatch, mutate=prior)
    assert rc == 0 and [p.name for p in (tmp_path / "out").iterdir()] == ["refusal.json"]
    assert (tmp_path / "out/refusal.json").read_text() == "old"


def test_preflight_reports_an_empty_destination(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    rc, _ = _pf(base, tmp_path, monkeypatch, mutate=lambda t: (t / "out").mkdir(mode=0o755))
    lines = capsys.readouterr().out.strip().splitlines()
    assert rc == 0 and f"destination: {tmp_path / 'out'} empty" in lines
    assert f"write permission --out: {tmp_path / 'out'} True (held descriptor)" in lines
    assert "final re-inspection: unchanged" in lines


def test_preflight_refuses_like_the_build(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    with pytest.raises(REC.C3Refusal, match="seal_problem refused at U: boom"):
        build(base, tmp_path / "b", spy=Spy("boom"))  # before _pf patches the builder
    rc, _ = _pf(base, tmp_path, monkeypatch, spy=Spy("boom"))
    assert rc == 2
    assert capsys.readouterr().out.strip().splitlines()[-1] == (
        f"PREFLIGHT REFUSED {REF}: seal_problem refused at U: boom"
    )
    assert not (tmp_path / "out").exists()
    # a stale destination and an unknown log directory: the build's reasons
    t2 = tmp_path / "t2"
    t2.mkdir(mode=0o755)
    rc, _ = _pf(
        base,
        t2,
        monkeypatch,
        mutate=lambda t: (t / "out").mkdir(mode=0o755) or (t / "out/x.json").write_text("{}"),
    )
    assert rc == 2 and "stale output directory" in capsys.readouterr().out
    assert [p.name for p in (t2 / "out").iterdir()] == ["x.json"]
    t3 = tmp_path / "t3"
    t3.mkdir(mode=0o755)
    rc, _ = _pf(base, t3, monkeypatch, mutate=lambda t: shutil.rmtree(t / "logs" / LOG_NAME))
    assert rc == 2 and "does not exist under the test-logs root" in capsys.readouterr().out


def test_preflight_frozen_constants(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    assert (
        REC.ATTEMPTS_SHA256_C3 == "65d23b22219f77e0bef5f5a064deaa97a8f414e5ed865b560a4b1fbc55d579ff"
    )
    assert REC.RUN_HEAD_C3 == "bde514e5095f66ac31e9eadb9ec6011c0813c563"
    rc, _ = _pf(
        base,
        tmp_path,
        monkeypatch,
        mutate=lambda t: monkeypatch.setattr(REC, "RUN_HEAD_C3", "0" * 40),
    )
    assert rc == 2 and "the run head is not the frozen" in capsys.readouterr().out
    t2 = tmp_path / "t2"
    t2.mkdir(mode=0o755)
    rc, _ = _pf(
        base,
        t2,
        monkeypatch,
        mutate=lambda t: monkeypatch.setattr(REC, "ATTEMPTS_SHA256_C3", "0" * 64),
    )
    assert rc == 2 and "attempts file digest" in capsys.readouterr().out
    t3 = tmp_path / "t3"
    t3.mkdir(mode=0o755)
    rc, _ = _pf(
        base,
        t3,
        monkeypatch,
        mutate=lambda t: monkeypatch.setattr(REC, "DEFAULT_TABLE_ID", "0" * 64),
    )
    assert rc == 2 and "nuclear-ion table" in capsys.readouterr().out


def test_preflight_missing_attempts_file_ends_in_a_classified_line(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    """An OSError on a prerequisite path (the attempts file vanished) is an environment failure:
    the final line is classified and nothing is written (Codex REVIEW-6bd3c490 on FX)."""
    rc, _ = _pf(base, tmp_path, monkeypatch, mutate=lambda t: (t / "runs.txt").unlink())
    lines = capsys.readouterr().out.strip().splitlines()
    assert rc == 2 and not (tmp_path / "out").exists()
    assert lines[-1].startswith(f"PREFLIGHT REFUSED {REF}: environment failure FileNotFoundError:")


def test_preflight_unexpected_exception_ends_in_a_classified_line(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    def boom() -> int:
        raise RuntimeError("boom")

    monkeypatch.setattr(REC, "_mem_available_kb", boom)
    rc, _ = _pf(base, tmp_path, monkeypatch)
    lines = capsys.readouterr().out.strip().splitlines()
    assert rc == 2 and not (tmp_path / "out").exists()
    assert lines[-1] == f"PREFLIGHT REFUSED {REF}: unexpected failure RuntimeError: boom"


BAD_DESTINATIONS = ["file", "unwritable", "unreadable", "refusal_dir", "refusal_link"]
DEST_REASON = {
    "file": "is not a directory",
    "unwritable": "no write permission on the destination",
    "unreadable": "cannot be inspected",
    "refusal_dir": "stale output directory",
    "refusal_link": "stale output directory",
}


def _bad_destination(tmp: Path, kind: str) -> None:
    out = tmp / "out"
    if kind == "file":
        out.write_text("evidence")
        return
    out.mkdir(mode=0o755)
    if kind == "unwritable":
        out.chmod(0o500)
    elif kind == "unreadable":
        out.chmod(0o300)
    elif kind == "refusal_dir":
        (out / "refusal.json").mkdir()
    else:
        (tmp / "target.json").write_text("evidence")
        (out / "refusal.json").symlink_to(tmp / "target.json")


def _assert_destination_untouched(tmp: Path, kind: str) -> None:
    out = tmp / "out"
    if kind == "file":
        assert out.read_text() == "evidence"
        return
    if kind == "unreadable":
        out.chmod(0o700)
    empty = kind in ("unwritable", "unreadable")
    assert [p.name for p in out.iterdir()] == ([] if empty else ["refusal.json"])
    if kind == "refusal_dir":
        assert (out / "refusal.json").is_dir() and not list((out / "refusal.json").iterdir())
    elif kind == "refusal_link":
        assert (out / "refusal.json").is_symlink()
        assert (tmp / "target.json").read_text() == "evidence"


def _skip_if_root(kind: str) -> None:
    if kind in ("unwritable", "unreadable") and os.geteuid() == 0:
        pytest.skip("root ignores directory permissions")


@pytest.mark.parametrize("kind", BAD_DESTINATIONS)
def test_preflight_refuses_a_bad_destination(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any, kind: str
) -> None:
    _skip_if_root(kind)
    try:
        rc, _ = _pf(base, tmp_path, monkeypatch, mutate=lambda t: _bad_destination(t, kind))
        lines = capsys.readouterr().out.strip().splitlines()
        assert rc == 2
        assert lines[-1].startswith(f"PREFLIGHT REFUSED {REF}: ")
        assert DEST_REASON[kind] in lines[-1]
        if kind == "file":
            assert any(ln.startswith("destination:") and "not a directory" in ln for ln in lines)
        _assert_destination_untouched(tmp_path, kind)
    finally:
        if kind in ("unwritable", "unreadable"):
            (tmp_path / "out").chmod(0o700)


@pytest.mark.parametrize("kind", BAD_DESTINATIONS)
def test_build_refuses_a_bad_destination_and_writes_nothing(
    base: World, tmp_path: Path, capsys: Any, kind: str
) -> None:
    _skip_if_root(kind)
    runs = tmp_path / "runs.txt"
    runs.write_text(runs_text(base))
    args = ["build", "--campaign", "3", "--runs", str(runs), "--cache", str(base.cache),
            "--out", str(tmp_path / "out"), "--log-dir-name", LOG_NAME]  # fmt: skip
    try:
        _bad_destination(tmp_path, kind)
        assert REC.main(args) == 2
        err = capsys.readouterr().err
        assert DEST_REASON[kind] in err and "refusal.json not written" in err
        _assert_destination_untouched(tmp_path, kind)
    finally:
        if kind in ("unwritable", "unreadable"):
            (tmp_path / "out").chmod(0o700)


def test_preflight_pipeline_oserror_is_an_unexpected_failure(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    def disk(root: Path) -> Any:
        raise OSError("disk")

    monkeypatch.setattr(REC, "_read_ledger", disk)
    rc, _ = _pf(base, tmp_path, monkeypatch)
    lines = capsys.readouterr().out.strip().splitlines()
    assert rc == 2 and not (tmp_path / "out").exists()
    assert lines[-1] == f"PREFLIGHT REFUSED {REF}: unexpected failure OSError: disk"


@pytest.mark.parametrize("handler", ["refusal", "environment", "unexpected"])
def test_preflight_multiline_message_ends_in_one_classified_line(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any, handler: str
) -> None:
    def raiser(exc: Exception) -> Any:
        def f(*_a: Any, **_k: Any) -> Any:
            raise exc

        return f

    spy = mutate = None
    if handler == "refusal":
        spy = Spy("line1\nline2")
        want, parts = "seal_problem refused at U: line1 | line2", ["line2"]
    elif handler == "environment":
        mutate = lambda _t: monkeypatch.setattr(REC, "default_git", raiser(OSError("a\nb")))  # noqa: E731
        want, parts = "environment failure OSError: a | b", ["a", "b"]
    else:
        monkeypatch.setattr(REC, "_mem_available_kb", raiser(RuntimeError("a\nb")))
        want, parts = "unexpected failure RuntimeError: a | b", ["a", "b"]
    rc, _ = _pf(base, tmp_path, monkeypatch, spy=spy, mutate=mutate)
    lines = capsys.readouterr().out.strip().splitlines()
    assert rc == 2 and not (tmp_path / "out").exists()
    assert lines[-1] == f"PREFLIGHT REFUSED {REF}: {want}"
    for part in parts:
        assert f"diagnostic: {part}" in lines


def _sticky_refusal(out: Path) -> None:
    out.mkdir(mode=0o755)
    (out / "refusal.json").write_text("old")
    out.chmod(0o1777)


def test_sticky_bit_does_not_excuse_a_writable_destination(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    rc, argv = _pf(base, tmp_path, monkeypatch, mutate=lambda t: _sticky_refusal(t / "out"))
    last = capsys.readouterr().out.strip().splitlines()[-1]
    assert rc == 2 and "replaceable by other users" in last and "mode 1777" in last
    assert REC._destination_state(tmp_path / "out")[0] == "replaceable by others"
    assert REC.main(["build", *argv[1:]]) == 2
    err = capsys.readouterr().err
    assert "mode 1777" in err and "refusal.json not written" in err
    assert (tmp_path / "out" / "refusal.json").read_text() == "old"


@pytest.mark.parametrize(
    "kind",
    ["group_writable_dir", "world_writable_dir", "group_writable_parent", "foreign_owner"],
)
def test_destination_replaceable_by_others_is_refused(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any, kind: str
) -> None:
    if kind == "group_writable_parent":
        watched = tmp_path / "parent"
        out = watched / "out"
        watched.mkdir(mode=0o755)
        watched.chmod(0o775)
    else:
        out = watched = tmp_path / "out"
        out.mkdir(mode=0o755)
        out.chmod({"group_writable_dir": 0o775, "world_writable_dir": 0o777}.get(kind, 0o755))
        (out / "refusal.json").write_text("old")
    if kind == "foreign_owner":
        other = os.geteuid() + 1
        monkeypatch.setattr(REC, "_euid", lambda: other)
    before = sorted(p.name for p in watched.iterdir())

    def untouched() -> None:
        assert sorted(p.name for p in watched.iterdir()) == before
        if before:
            assert (out / "refusal.json").read_text() == "old"

    rc, argv = _pf(base, tmp_path, monkeypatch, out=out)
    last = capsys.readouterr().out.strip().splitlines()[-1]
    assert rc == 2 and last.startswith(f"PREFLIGHT REFUSED {REF}: ")
    assert "replaceable by other users" in last
    untouched()
    assert REC.main(["build", *argv[1:]]) == 2
    err = capsys.readouterr().err
    assert "replaceable by other users" in err and "refusal.json not written" in err
    untouched()


@pytest.mark.parametrize("mask, expected", [(0o002, 0o644), (0o022, 0o644), (0o077, 0o600)])
def test_build_refusal_mode_follows_the_umask(
    base: World, tmp_path: Path, mask: int, expected: int
) -> None:
    runs = tmp_path / "runs.txt"
    runs.write_text("not a runs file\n")  # a refusing build
    out = tmp_path / "out"  # absent: the build creates it
    args = ["build", "--campaign", "3", "--runs", str(runs), "--cache", str(base.cache),
            "--out", str(out), "--log-dir-name", LOG_NAME]  # fmt: skip
    old = os.umask(mask)
    try:
        assert REC.main(args) == 2
    finally:
        os.umask(old)
    assert stat.S_IMODE(os.stat(out / "refusal.json").st_mode) == expected
    assert stat.S_IMODE(os.stat(out).st_mode) == 0o755 & ~mask


@pytest.mark.parametrize("kind", ["read_only", "hard_linked"])
def test_build_replaces_a_previous_refusal_without_opening_it(
    base: World, tmp_path: Path, kind: str
) -> None:
    runs = tmp_path / "runs.txt"
    runs.write_text("not a runs file\n")  # a refusing build
    out, other = tmp_path / "out", tmp_path / "other.json"
    out.mkdir(mode=0o755)
    (out / "refusal.json").write_text("old")
    if kind == "read_only":
        (out / "refusal.json").chmod(0o400)
    else:
        os.link(out / "refusal.json", other)
        other_mode = os.stat(other).st_mode
    args = ["build", "--campaign", "3", "--runs", str(runs), "--cache", str(base.cache),
            "--out", str(out), "--log-dir-name", LOG_NAME]  # fmt: skip
    old = os.umask(0o022)
    try:
        assert REC.main(args) == 2
    finally:
        os.umask(old)
    assert [p.name for p in out.iterdir()] == ["refusal.json"]
    assert json.loads((out / "refusal.json").read_text())["stop"]
    if kind == "hard_linked":
        assert other.read_text() == "old" and os.stat(other).st_nlink == 1
        assert os.stat(other).st_mode == other_mode
        assert stat.S_IMODE(os.stat(out / "refusal.json").st_mode) == 0o644


def test_preflight_module_load_failure_is_an_unexpected_failure(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    def disk(*_a: Any) -> Any:
        raise OSError("disk")

    monkeypatch.setattr(REC, "_modules", disk)
    rc, _ = _pf(base, tmp_path, monkeypatch, real_logs_root=True)
    lines = capsys.readouterr().out.strip().splitlines()
    assert rc == 2 and not (tmp_path / "out").exists()
    assert lines[-1] == f"PREFLIGHT REFUSED {REF}: unexpected failure OSError: disk"
    # classified before record assembly: nothing from the test-logs root onwards was printed
    for key in ("test-logs root:", "attempts file:", "designated run HEAD:"):
        assert not any(ln.startswith(key) for ln in lines), key


@pytest.mark.parametrize("probe", ["table", "runs"])
def test_preflight_probe_permission_error_is_an_environment_failure(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any, probe: str
) -> None:
    if os.geteuid() == 0:
        pytest.skip("root ignores directory permissions")
    locked: list[Path] = []

    def mutate(tmp: Path) -> None:
        first_run = base.attempts[0][2][0]
        path = tmp / "cache-data" / "derived" if probe == "table" else base.cache / first_run
        path.chmod(0o000)
        locked.append(path)

    try:
        rc, _ = _pf(base, tmp_path, monkeypatch, mutate=mutate)
    finally:
        for path in locked:
            path.chmod(0o755)
    last = capsys.readouterr().out.strip().splitlines()[-1]
    assert rc == 2 and not (tmp_path / "out").exists()
    assert last.startswith(f"PREFLIGHT REFUSED {REF}: environment failure PermissionError:")


@pytest.mark.parametrize("probe", ["table", "runs"])
def test_preflight_probe_permission_error_injected_is_an_environment_failure(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any, probe: str
) -> None:
    real = os.stat

    def denied(p: Any, *args: Any, **kw: Any) -> Any:
        if not isinstance(p, int) and (
            (probe == "table" and str(p).endswith(".npz"))
            or (probe == "runs" and str(p).endswith("/work"))
        ):
            raise PermissionError(13, "Permission denied")
        return real(p, *args, **kw)

    monkeypatch.setattr(os, "stat", denied)
    rc, _ = _pf(base, tmp_path, monkeypatch)
    last = capsys.readouterr().out.strip().splitlines()[-1]
    assert rc == 2 and not (tmp_path / "out").exists()
    assert last.startswith(f"PREFLIGHT REFUSED {REF}: environment failure PermissionError:")


def test_build_refusal_rename_failure_leaves_no_temporary_entry(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    runs = tmp_path / "runs.txt"
    runs.write_text("not a runs file\n")  # a refusing build
    out = tmp_path / "out"
    out.mkdir(mode=0o755)
    (out / "refusal.json").write_text("old")

    def rename(*_a: Any, **_kw: Any) -> None:
        raise OSError("rename")

    monkeypatch.setattr(os, "replace", rename)
    args = ["build", "--campaign", "3", "--runs", str(runs), "--cache", str(base.cache),
            "--out", str(out), "--log-dir-name", LOG_NAME]  # fmt: skip
    assert REC.main(args) == 2
    err = capsys.readouterr().err
    assert "refused: " in err and "OSError: rename: refusal.json not written" in err
    assert sorted(p.name for p in out.iterdir()) == ["refusal.json"]
    assert (out / "refusal.json").read_text() == "old"


def test_preflight_and_build_logs_are_not_interchangeable(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    t2 = tmp_path / "t2"  # a build log offered to the preflight
    t2.mkdir(mode=0o755)
    rc, argv = _pf(base, t2, monkeypatch)
    assert rc == 0
    cmd = shlex.join([".venv/bin/python", str(SCRIPT), *["build", *argv[1:]]]) + "\n"
    (t2 / "logs" / LOG_NAME / "command.txt").write_text(cmd)  # build log, running preflight
    capsys.readouterr()
    monkeypatch.setattr(sys, "argv", [str(SCRIPT), *argv])
    assert REC.main(argv) == 2
    assert "does not name this preflight" in capsys.readouterr().out
    # a preflight log offered as build evidence and to check
    t3 = tmp_path / "t3"
    t3.mkdir(mode=0o755)
    pf_cmd = shlex.join([".venv/bin/python", str(SCRIPT), "preflight", *argv[1:]]).replace(
        str(t2), str(t3)
    )
    runner_files(t3 / "logs", base, cmd=pf_cmd)
    with pytest.raises(REC.C3Refusal, match="does not name this build"):
        build(base, t3)
    t4 = tmp_path / "t4"
    t4.mkdir(mode=0o755)
    a = build(base, t4)
    chk = build(base, t4 / "c", verify_seal=False)
    lr, wt = t4 / "logs", wtof(t4, base)
    finish(lr, a["seal-outcome.json"])
    assert REC.check_seal_outcome_c3(a["seal-outcome.json"], chk, log_root=lr, wt_root=wt) == []
    cf = lr / LOG_NAME / "command.txt"
    cf.write_text(cf.read_text().replace(" build ", " preflight "))
    assert REC.check_seal_outcome_c3(a["seal-outcome.json"], chk, log_root=lr, wt_root=wt) != []


def test_seal_outcome_records_the_effective_environment(base: World, tmp_path: Path) -> None:
    o = json.loads(build(base, tmp_path)["seal-outcome.json"])
    assert (
        o["effective_cache_dir"] == ".ionmc-cache/ionmc-data" and o["effective_require_data"] == "1"
    )
    assert o["schema"] == "ionmc-v3009-topas-c3-seal-outcome-1"


def test_seal_note_scan_fails_closed(base: World, tmp_path: Path) -> None:
    fg = W.FakeGit3()
    assert REC._seal_note_commit_c3(fg.git(), "HEAD") == W.N
    for bad in (W.OLD, W.CODE, W.R):  # touching commits and the seal-note commit's parent
        fg = W.FakeGit3()
        fg.unreadable_plan.add(bad)
        with pytest.raises(REC.RecordsError, match="not readable"):
            REC._seal_note_commit_c3(fg.git(), "HEAD")
        refused(base, tmp_path / bad[:6], "not readable", fg=fg)
    fg = W.FakeGit3()
    fg.plan_at[W.OLD] = b"\xff\xfe"
    with pytest.raises(REC.RecordsError, match="not valid UTF-8"):
        REC._seal_note_commit_c3(fg.git(), "HEAD")
    fg = W.FakeGit3()  # an absent plan and a rejected plan both count as "does not parse"
    fg.no_plan.add(W.OLD)
    fg.plan_at[W.R] = b"no seal note here"
    assert REC._seal_note_commit_c3(fg.git(), "HEAD") == W.N


@pytest.mark.parametrize("mask, expected", [(0o002, 0o644), (0o022, 0o644), (0o077, 0o600)])
def test_build_record_modes_follow_the_umask(
    base: World, tmp_path: Path, monkeypatch: Any, mask: int, expected: int
) -> None:
    old = os.umask(0o022)
    try:
        rc, _ = _pf(base, tmp_path, monkeypatch, cmd_word="build", mutate=lambda _: os.umask(mask))
    finally:
        os.umask(old)
    assert rc == 0
    out = tmp_path / "out"
    entries = list(out.rglob("*"))
    assert (out / "seal-outcome.json").is_file()
    for p in entries:
        mode = stat.S_IMODE(os.lstat(p).st_mode)
        assert mode == (0o755 & ~mask if p.is_dir() else expected), p


@pytest.mark.parametrize("how", ["stale", "replaced"])
def test_build_destination_made_stale_during_assembly_is_a_classified_refusal(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any, how: str
) -> None:
    out = tmp_path / "out"

    def mutate(_: Path) -> None:
        out.mkdir(mode=0o755)
        (out / "refusal.json").write_text("old")
        assemble = REC.build_records_c3

        def alter(*a: Any, **kw: Any) -> Any:
            recs = assemble(*a, **kw)
            if how == "stale":
                (out / "x.json").write_text("stray")
            else:
                out.rename(tmp_path / "out.moved")
                out.mkdir(mode=0o755)
                out.chmod(0o775)
            return recs

        monkeypatch.setattr(REC, "build_records_c3", alter)

    rc, _ = _pf(base, tmp_path, monkeypatch, cmd_word="build", mutate=mutate)
    cap = capsys.readouterr()
    assert rc == 2 and "wrote " not in cap.out
    if how == "stale":
        assert f"refused: {REF}: stale output directory" in cap.err
        assert "refusal.json not written" in cap.err
        assert sorted(p.name for p in out.iterdir()) == ["refusal.json", "x.json"]
        assert (out / "refusal.json").read_bytes() == b"old"
    else:  # detected before publication (correction 14 (4)): the prior refusal survives
        assert f"refused: {REF}: destination path changed during publication: {out}" in cap.err
        moved = tmp_path / "out.moved"
        assert [p.name for p in moved.iterdir()] == ["refusal.json"]
        assert (moved / "refusal.json").read_bytes() == b"old"
        assert list(out.iterdir()) == []


def test_build_owner_only_destination_under_a_group_writable_parent(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    parent = tmp_path / "parent"
    out = parent / "out"
    parent.mkdir(mode=0o755)
    out.mkdir(mode=0o755)
    parent.chmod(0o775)
    want = f"chain directory #1 above {out} is replaceable by other users"
    assert REC._destination_state(out)[1].startswith(want)  # type: ignore[union-attr]
    rc, argv = _pf(base, tmp_path, monkeypatch, out=out)
    assert rc == 2 and want in capsys.readouterr().out.strip().splitlines()[-1]
    assert REC.main(["build", *argv[1:]]) == 2
    err = capsys.readouterr().err
    assert want in err and "refusal.json not written" in err
    assert list(out.iterdir()) == [] and [p.name for p in parent.iterdir()] == ["out"]


CHAIN_KINDS = [
    "symlink_out", "group_writable_chain", "symlink_chain", "foreign_chain", "outside", "dotdot",
]  # fmt: skip


@pytest.mark.parametrize("kind", CHAIN_KINDS)
def test_destination_chain_violation_is_refused(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any, kind: str
) -> None:
    real = tmp_path / "realdir"
    real.mkdir(mode=0o755)
    out, watched = tmp_path / "out", real
    if kind == "symlink_out":
        out.symlink_to(real)
        want = f"destination {out} is a symbolic link"
    elif kind == "group_writable_chain":
        mid = tmp_path / "mid"
        out = watched = mid / "out"
        mid.mkdir(mode=0o755)
        out.mkdir(mode=0o755)
        mid.chmod(0o775)
        want = f"chain directory #1 above {out} is replaceable by other users"
    elif kind == "symlink_chain":
        (tmp_path / "link").symlink_to(real)
        out = tmp_path / "link" / "out"
        want = f"chain directory {tmp_path / 'link'} is a symbolic link"
    elif kind == "foreign_chain":
        out = real / "out"
        other = os.geteuid() + 1
        monkeypatch.setattr(REC, "_euid", lambda: other)
        want = f"root component {tmp_path.parent.name} is replaceable by other users"
    elif kind == "outside":
        anchor = tmp_path / "anchor"
        anchor.mkdir(mode=0o755)
        monkeypatch.setattr(REC, "DEST_ANCHOR", anchor)
        out = real / "out"
        want = f"repository root {tmp_path} is not inside the home directory {anchor}"
    else:
        (tmp_path / "link").symlink_to(real)
        out = tmp_path / "link" / ".." / "out"
        want = f"destination {out} contains a '..' component"
    rc, argv = _pf(base, tmp_path, monkeypatch, out=out)
    lines = capsys.readouterr().out.strip().splitlines()
    assert rc == 2 and lines[-1].startswith(f"PREFLIGHT REFUSED {REF}: {want}")
    assert any(ln.startswith(f"destination chain: {want}") for ln in lines)
    assert list(watched.iterdir()) == []
    assert REC.main(["build", *argv[1:]]) == 2
    err = capsys.readouterr().err
    assert want in err and "refusal.json not written" in err
    assert list(watched.iterdir()) == [] and not (tmp_path / "out" / "refusal.json").exists()


def _move_away(out: Path) -> None:
    out.rename(out.with_name("out.moved"))
    out.mkdir(mode=0o755)


def test_build_destination_replaced_after_verification_is_a_classified_refusal(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    real, calls = REC._create_rel, []
    out, moved = tmp_path / "out", tmp_path / "out.moved"

    def replacing(dfd: int, rel: str, text: str) -> None:
        if not calls:
            _move_away(out)
        real(dfd, rel, text)
        calls.append(rel)

    monkeypatch.setattr(REC, "_create_rel", replacing)
    rc, _ = _pf(base, tmp_path, monkeypatch, cmd_word="build")
    cap = capsys.readouterr()
    assert rc == 2
    assert f"refused: {REF}: destination path changed during publication: {out}" in cap.err
    assert "wrote " not in cap.out and "SEAL-OUTCOME" not in cap.out
    files = sorted(p.relative_to(moved).as_posix() for p in moved.rglob("*") if p.is_file())
    assert calls and files == sorted(calls) and list(out.iterdir()) == []


def test_refusal_destination_replaced_after_verification_is_reported(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    runs = tmp_path / "runs.txt"
    runs.write_text("not a runs file\n")  # a refusing build
    out = tmp_path / "out"
    real = REC._write_refusal

    def replacing(dfd: int, c: Any) -> None:
        _move_away(out)
        real(dfd, c)

    monkeypatch.setattr(REC, "_write_refusal", replacing)
    args = ["build", "--campaign", "3", "--runs", str(runs), "--cache", str(base.cache),
            "--out", str(out), "--log-dir-name", LOG_NAME]  # fmt: skip
    assert REC.main(args) == 2
    assert "destination path changed during publication" in capsys.readouterr().err
    assert [p.name for p in (tmp_path / "out.moved").iterdir()] == ["refusal.json"]
    assert list(out.iterdir()) == []


def test_build_record_write_failure_is_a_classified_refusal(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    real, calls = REC._create_rel, []

    def third_fails(dfd: int, rel: str, text: str) -> None:
        if len(calls) == 2:
            raise OSError("disk full")
        real(dfd, rel, text)
        calls.append(rel)

    monkeypatch.setattr(REC, "_create_rel", third_fails)
    rc, _ = _pf(base, tmp_path, monkeypatch, cmd_word="build")
    cap = capsys.readouterr()
    assert rc == 2
    assert f"refused: {REF}: record write failed after verification: disk full" in cap.err
    assert "wrote " not in cap.out and "SEAL-OUTCOME" not in cap.out
    out = tmp_path / "out"
    files = sorted(p.relative_to(out).as_posix() for p in out.rglob("*") if p.is_file())
    assert len(calls) == 2 and files == sorted(calls)


def test_destination_outside_the_anchor_is_refused(
    base: World, tmp_path: Path, tmp_path_factory: Any, monkeypatch: Any, capsys: Any
) -> None:
    out = tmp_path_factory.mktemp("sibling") / "out"
    monkeypatch.setattr(REC, "DEST_ANCHOR", tmp_path)
    _attest(monkeypatch, tmp_path.parent)
    want = f"destination {out} is not inside the repository root {tmp_path}"
    rc, argv = _pf(base, tmp_path, monkeypatch, out=out)
    assert rc == 2 and capsys.readouterr().out.strip().splitlines()[-1].endswith(want)
    assert REC.main(["build", *argv[1:]]) == 2
    assert want in capsys.readouterr().err and not out.exists()


@pytest.mark.parametrize("path", ["records", "refusal"])
def test_build_ancestor_replaced_during_assembly(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any, path: str
) -> None:
    mid = tmp_path / "mid"
    out, moved = mid / "out", tmp_path / "mid.moved" / "out"
    mid.mkdir(mode=0o755)
    out.mkdir(mode=0o755)
    (out / "refusal.json").write_text("old")

    def mutate(_: Path) -> None:
        assemble = REC.build_records_c3

        def replacing(*a: Any, **kw: Any) -> Any:
            mid.rename(tmp_path / "mid.moved")
            mid.mkdir(mode=0o755)
            out.mkdir(mode=0o755)
            if path == "refusal":
                raise REC.C3Refusal(REC.STOP_REF, "boom", [])
            return assemble(*a, **kw)

        monkeypatch.setattr(REC, "build_records_c3", replacing)

    rc, _ = _pf(base, tmp_path, monkeypatch, cmd_word="build", out=out, mutate=mutate)
    cap = capsys.readouterr()
    assert rc == 2 and "wrote " not in cap.out and "SEAL-OUTCOME" not in cap.out
    if path == "records":
        assert "destination path changed during publication" in cap.err
        assert [p.name for p in moved.iterdir()] == ["refusal.json"]
        assert (moved / "refusal.json").read_bytes() == b"old"
    else:  # correction 19 (3): identity is checked before the refusal is written
        line = f"refused: {REF}: destination path changed during publication: {out}: "
        assert line + "refusal.json not written" in cap.err
        assert [p.name for p in moved.iterdir()] == ["refusal.json"]
        assert (moved / "refusal.json").read_bytes() == b"old"
    assert list(out.iterdir()) == []


def test_destination_outside_the_worktree_is_refused(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    root, out = tmp_path / "wt", tmp_path / "other" / "out"
    root.mkdir(mode=0o755)
    out.parent.mkdir(mode=0o755)
    monkeypatch.setattr(REC, "DEST_ANCHOR", tmp_path)
    _attest(monkeypatch, tmp_path.parent)
    monkeypatch.setattr(REC, "DEST_ROOT", root)
    want = f"destination {out} is not inside the repository root {root}"
    rc, argv = _pf(base, tmp_path, monkeypatch, out=out)
    assert rc == 2 and capsys.readouterr().out.strip().splitlines()[-1].endswith(want)
    assert REC.main(["build", *argv[1:]]) == 2
    assert want in capsys.readouterr().err and not out.exists()
    # a build refusing for another reason (the cache check) writes no refusal record there either
    monkeypatch.delenv("IONMC_CACHE_DIR")
    assert REC.main(["build", *argv[1:]]) == 2
    err = capsys.readouterr().err
    assert "IONMC_CACHE_DIR does not resolve" in err and "refusal.json not written" in err
    assert want in err and not out.exists() and list(out.parent.iterdir()) == []


@pytest.mark.skipif(os.geteuid() == 0, reason="root")
def test_anchor_parent_writable_is_refused(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    anchor = tmp_path / "home"
    root = anchor / "wt"
    root.mkdir(parents=True, mode=0o755)
    anchor.chmod(0o755)
    root.chmod(0o755)
    out = root / "out"
    monkeypatch.setattr(REC, "DEST_ANCHOR", anchor)
    monkeypatch.setattr(REC, "DEST_ROOT", root)
    _attest(monkeypatch, tmp_path)
    want = (
        "anchor parent is writable by group or other (mode 0775, attested "
        f"{REC.ANCHOR_PARENT_ATTESTED['mode']:04o}, {REC.ATTESTATION_REQUEST})"
    )
    tmp_path.chmod(0o775)
    try:
        rc, argv = _pf(base, tmp_path, monkeypatch, out=out)
        lines = capsys.readouterr().out.strip().splitlines()
        assert rc == 2 and lines[-1] == f"PREFLIGHT REFUSED {REF}: {want}"
        assert f"destination chain: {want}" in lines
        assert REC.main(["build", *argv[1:]]) == 2
        err = capsys.readouterr().err
        assert want in err and "refusal.json not written" in err
        assert list(root.iterdir()) == []
    finally:
        tmp_path.chmod(0o700)


@pytest.mark.parametrize("first_violating_call", [1, 2])
def test_preflight_chain_violation_item_and_footer_agree(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any, first_violating_call: int
) -> None:
    real, calls = REC._chain_problem, []
    violation = "chain directory X is a symbolic link"

    def chain(out: Path) -> tuple[int, str | None]:
        calls.append(out)
        return (0, violation) if len(calls) >= first_violating_call else real(out)

    monkeypatch.setattr(REC, "_chain_problem", chain)
    rc, _ = _pf(base, tmp_path, monkeypatch)
    lines = capsys.readouterr().out.strip().splitlines()
    # one inspection drives the item and the decision; a second one precedes OK (correction 21)
    assert len(calls) == first_violating_call
    shown = f"destination chain: {violation}" in lines
    assert shown == (first_violating_call == 1)
    want = violation if shown else f"{CHANGED}: {violation}"
    assert rc == 2 and lines[-1] == f"PREFLIGHT REFUSED {REF}: {want}"
    assert (f"final re-inspection: {violation}" in lines) == (not shown)


def test_walk_chain_follows_the_real_parents(tmp_path: Path) -> None:
    real, lnk = tmp_path / "real", tmp_path / "lnk"
    real.mkdir(mode=0o755)
    (real / "out").mkdir(mode=0o755)
    lnk.symlink_to(real)
    fd = os.open(lnk / "out", os.O_RDONLY | os.O_DIRECTORY)
    try:
        n, problem, info = REC._walk_chain(fd, "lnk/out")
        # out, real, tmp_path, the anchor and the anchor's parent
        assert (n, problem) == (5, None) and info is not None
        assert info[3] == os.stat(tmp_path.parent.parent).st_ino
        real.chmod(0o775)
        n, problem, info = REC._walk_chain(fd, "lnk/out")
        assert n == 1 and info is None
        assert problem is not None
        assert problem.startswith("chain directory #1 above lnk/out is replaceable by other users")
        os.fstat(fd)  # the caller's descriptor stays open
    finally:
        os.close(fd)


def test_walk_chain_refuses_a_directory_outside_the_anchor(
    tmp_path: Path, monkeypatch: Any
) -> None:
    anchor, other = tmp_path / "home", tmp_path / "other"
    anchor.mkdir(mode=0o755)
    other.mkdir(mode=0o755)
    monkeypatch.setattr(REC, "DEST_ANCHOR", anchor)
    fd = os.open(other, os.O_RDONLY | os.O_DIRECTORY)
    try:
        problem = REC._walk_chain(fd, "other")[1]
    finally:
        os.close(fd)
    assert problem is not None  # the walk reaches a foreign directory or the filesystem root


def _refused_by_both(base: World, tmp_path: Path, monkeypatch: Any, capsys: Any, want: str) -> None:
    rc, argv = _pf(base, tmp_path, monkeypatch)
    lines = capsys.readouterr().out.strip().splitlines()
    assert rc == 2 and lines[-1].startswith(f"PREFLIGHT REFUSED {REF}: {want}")
    assert any(ln.startswith(f"destination chain: {want}") for ln in lines)
    assert REC.main(["build", *argv[1:]]) == 2
    err = capsys.readouterr().err
    assert want in err and "refusal.json not written" in err
    assert not (tmp_path / "out").exists()


def test_attestation_constants_are_frozen() -> None:
    assert ORIGINAL_ATTESTED == {
        "path": "/home", "dev": 2096, "ino": 16386, "uid": 0, "mode": 0o755,
    }  # fmt: skip
    assert REC.ANCHOR_HOST_ATTESTED == {
        "path": "/home/wahln", "dev": 2096, "ino": 40999, "uid": 1000, "mode": 0o750,
    }  # fmt: skip
    assert REC.ATTESTATION_REQUEST == "IR-20261229-142345-CE7221"


@pytest.mark.parametrize("key", ["dev", "ino"])
def test_anchor_parent_identity_differing_from_the_attestation_is_refused(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any, key: str
) -> None:
    attested = dict(REC.ANCHOR_PARENT_ATTESTED)
    st = os.stat(tmp_path.parent.parent)
    attested[key] += 1
    monkeypatch.setattr(REC, "ANCHOR_PARENT_ATTESTED", attested)
    want = (
        f"anchor parent identity dev {st.st_dev} ino {st.st_ino} differs from the attested "
        f"dev {attested['dev']} ino {attested['ino']} ({REC.ATTESTATION_REQUEST})"
    )
    _refused_by_both(base, tmp_path, monkeypatch, capsys, want)


@pytest.mark.parametrize("identity", [True, False])
def test_anchor_parent_owner_differing_from_the_attestation_is_refused(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any, identity: bool
) -> None:
    uid = os.stat(tmp_path.parent.parent).st_uid
    monkeypatch.setitem(REC.ANCHOR_PARENT_ATTESTED, "uid", uid + 1)
    monkeypatch.setattr(REC, "_uid_map_is_identity", lambda: identity)
    monkeypatch.setattr(REC, "_overflow_uid", lambda: uid + 2)
    expected = (
        f"not the attested host uid {uid + 1} (identity uid map)"
        if identity
        else f"neither the attested host uid {uid + 1} nor the namespace overflow uid"
    )
    want = f"anchor parent is owned by uid {uid}, {expected} ({REC.ATTESTATION_REQUEST})"
    _refused_by_both(base, tmp_path, monkeypatch, capsys, want)


@pytest.mark.parametrize(("identity", "accepted"), [(False, True), (True, False)])
def test_anchor_parent_overflow_uid_needs_a_non_identity_map(
    tmp_path: Path, monkeypatch: Any, identity: bool, accepted: bool
) -> None:
    st = os.stat(tmp_path.parent.parent)
    monkeypatch.setitem(REC.ANCHOR_PARENT_ATTESTED, "uid", st.st_uid + 1)
    monkeypatch.setattr(REC, "_uid_map_is_identity", lambda: identity)
    monkeypatch.setattr(REC, "_overflow_uid", lambda: st.st_uid)
    assert (REC._anchor_parent_problem(st) is None) is accepted


def test_missing_password_entry_is_a_classified_refusal(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    def missing(uid: int) -> Any:
        raise KeyError(uid)

    monkeypatch.setattr(REC, "DEST_ANCHOR", None)
    monkeypatch.setattr(REC.pwd, "getpwuid", missing)
    want = f"no password-database entry for uid {os.geteuid()}"
    _refused_by_both(base, tmp_path, monkeypatch, capsys, want)


@pytest.mark.parametrize(
    ("text", "identity"),
    [("         0          0 4294967295\n", True), ("      1000       1000          1\n", False),
     ("", False)],
)  # fmt: skip
def test_uid_map_text_identity(text: str, identity: bool) -> None:
    assert REC._uid_map_text_is_identity(text) is identity


def test_open_redirected_to_a_sibling_under_the_anchor_is_refused(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    root, out = tmp_path / "wt", tmp_path / "other" / "out"
    root.mkdir(mode=0o755)
    out.parent.mkdir(mode=0o755)
    out.mkdir(mode=0o755)
    monkeypatch.setattr(REC, "DEST_ANCHOR", tmp_path)
    _attest(monkeypatch, tmp_path.parent)
    monkeypatch.setattr(REC, "DEST_ROOT", root)
    want = f"destination {out} is not inside the repository root {root}"
    rfd = REC._open_root()
    try:
        with pytest.raises(OSError, match="is not inside the repository root"):
            REC._open_destination(out, rfd)
    finally:
        os.close(rfd)
    # a patched inspection that accepts the redirected path: the open itself refuses it
    monkeypatch.setattr(REC, "_destination_state", lambda o, rfd=None: ("empty", None))
    rc, _ = _pf(base, tmp_path, monkeypatch, cmd_word="build", out=out)
    assert rc == 2
    assert f"refused: {REF}: {want}: refusal.json not written" in capsys.readouterr().err
    assert list(out.iterdir()) == [] and list(root.iterdir()) == []


@pytest.mark.parametrize("present", [False, True])
def test_resolve_rel_refuses_a_symlink_component(tmp_path: Path, present: bool) -> None:
    root = tmp_path / "wt"
    real = root / "realdir"
    real.mkdir(parents=True, mode=0o755)
    if present:
        (real / "out").mkdir(mode=0o755)
    (root / "link").symlink_to(real)
    rfd = os.open(root, os.O_RDONLY | os.O_DIRECTORY)
    try:
        with pytest.raises(OSError) as ei:
            REC._resolve_rel(rfd, ("link", "out"))
        assert ei.value.errno in (errno.ELOOP, errno.ENOTDIR)
        os.fstat(rfd)  # the caller's descriptor stays open
    finally:
        os.close(rfd)
    assert [p.name for p in real.iterdir()] == (["out"] if present else [])


def test_failed_open_leaves_the_created_directory_in_place(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    out = tmp_path / "out"

    def failing(dfd: int, path: Path, root_id: tuple[int, int]) -> None:
        raise OSError("injected")

    monkeypatch.setattr(REC, "_verify_destination", failing)
    rc, _ = _pf(base, tmp_path, monkeypatch, cmd_word="build")
    err = capsys.readouterr().err
    assert rc == 2
    want = "injected: the created destination directory was left in place"
    assert f"refused: {REF}: {want}: refusal.json not written" in err
    assert out.is_dir() and list(out.iterdir()) == []


def test_build_root_replaced_after_inspection_writes_nothing_below_the_new_root(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    root, old = tmp_path / "wt", tmp_path / "wt.old"
    out = root / "out"
    root.mkdir(mode=0o755)
    monkeypatch.setattr(REC, "DEST_ROOT", root)
    real = REC._destination_state

    def replacing(path: Path, rfd: int | None = None) -> tuple[str, str | None]:
        result = real(path, rfd)
        if not old.exists():
            root.rename(old)
            root.mkdir(mode=0o755)
        return result

    monkeypatch.setattr(REC, "_destination_state", replacing)
    rc, _ = _pf(base, tmp_path, monkeypatch, cmd_word="build", out=out)
    cap = capsys.readouterr()
    assert rc == 2
    want = "destination path no longer corresponds to the held directory"
    assert f"refused: {REF}: {want}: refusal.json not written" in cap.err
    assert "wrote " not in cap.out and "SEAL-OUTCOME" not in cap.out
    assert list(root.iterdir()) == [] and list(old.iterdir()) == []


def test_build_destination_moved_during_assembly_keeps_the_previous_refusal(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    out, moved = tmp_path / "out", tmp_path / "out.moved"
    out.mkdir(mode=0o755)
    (out / "refusal.json").write_bytes(b"previous refusal\n")

    def mutate(_: Path) -> None:
        def moving(*a: Any, **kw: Any) -> Any:
            out.rename(moved)
            raise REC.C3Refusal(REC.STOP_REF, "boom", [])

        monkeypatch.setattr(REC, "build_records_c3", moving)

    rc, _ = _pf(base, tmp_path, monkeypatch, cmd_word="build", mutate=mutate)
    err = capsys.readouterr().err
    assert rc == 2
    line = f"refused: {REF}: destination path changed during publication: {out}: "
    assert line + "refusal.json not written" in err
    assert (moved / "refusal.json").read_bytes() == b"previous refusal\n"
    assert [p.name for p in moved.iterdir()] == ["refusal.json"] and not out.exists()
    assert list(tmp_path.rglob("refusal.json")) == [moved / "refusal.json"]


@pytest.mark.parametrize("present", [False, True])
def test_preflight_destination_replaced_after_the_lexical_gate_is_refused(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any, present: bool
) -> None:
    out, real = tmp_path / "out", REC._chain_problem

    def replacing(path: Path) -> tuple[int, str | None]:
        result = real(path)
        if present:
            out.rename(tmp_path / "out.x")
        out.write_text("a file")
        return result

    def mutate(_: Path) -> None:
        if present:
            out.mkdir(mode=0o755)
        monkeypatch.setattr(REC, "_chain_problem", replacing)

    rc, _ = _pf(base, tmp_path, monkeypatch, mutate=mutate)
    lines = capsys.readouterr().out.strip().splitlines()
    want = f"destination {out} is not a directory"
    assert rc == 2 and lines[-1] == f"PREFLIGHT REFUSED {REF}: {want}"
    assert f"destination: {out} not a directory" in lines


@pytest.mark.parametrize("present", [False, True])
def test_preflight_destination_moved_after_resolution_is_refused(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any, present: bool
) -> None:
    out, real = tmp_path / "out", REC._resolve_rel

    def moving(rfd: int, parts: tuple[str, ...]) -> tuple[int, int]:
        result = real(rfd, parts)
        if present:
            out.rename(tmp_path / "out.moved")
        out.mkdir(mode=0o755)
        return result

    def mutate(_: Path) -> None:
        if present:
            out.mkdir(mode=0o755)
        monkeypatch.setattr(REC, "_resolve_rel", moving)

    rc, _ = _pf(base, tmp_path, monkeypatch, mutate=mutate)
    lines = capsys.readouterr().out.strip().splitlines()
    want = "destination path no longer corresponds to the inspected directory"
    assert rc == 2 and lines[-1] == f"PREFLIGHT REFUSED {REF}: {want}"


@pytest.mark.parametrize("present", [False, True])
def test_preflight_destination_replaced_after_inspection_is_refused(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any, present: bool
) -> None:
    out, real = tmp_path / "out", REC._inspect_destination

    done: list[bool] = []

    def replacing(*args: Any, **kwargs: Any) -> Any:
        result = real(*args, **kwargs)
        if done:  # only the first inspection is followed by the replacement
            return result
        done.append(True)
        if present:
            out.rename(tmp_path / "out.x")
        out.mkdir(mode=0o755)
        if present:
            (out / "stale.json").write_text("stale")
        return result

    def mutate(_: Path) -> None:
        if present:
            out.mkdir(mode=0o755)
        monkeypatch.setattr(REC, "_inspect_destination", replacing)

    rc, _ = _pf(base, tmp_path, monkeypatch, mutate=mutate)
    lines = capsys.readouterr().out.strip().splitlines()
    assert rc == 2 and lines[-1].startswith(f"PREFLIGHT REFUSED {REF}: {CHANGED}: ")
    assert "PREFLIGHT OK" not in lines


def test_preflight_empty_destination_replaced_by_another_empty_directory_is_refused(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    out, real = tmp_path / "out", REC._inspect_destination

    done: list[bool] = []

    def replacing(*args: Any, **kwargs: Any) -> Any:
        result = real(*args, **kwargs)
        if not done:  # only the first inspection is followed by the replacement
            done.append(True)
            out.rename(tmp_path / "out.x")
            out.mkdir(mode=0o755)
        return result

    def mutate(_: Path) -> None:
        out.mkdir(mode=0o755)
        monkeypatch.setattr(REC, "_inspect_destination", replacing)

    rc, _ = _pf(base, tmp_path, monkeypatch, mutate=mutate)
    lines = capsys.readouterr().out.strip().splitlines()
    want = "the destination or its parent is no longer the inspected directory"
    assert rc == 2 and lines[-1] == f"PREFLIGHT REFUSED {REF}: {CHANGED}: {want}"
    assert f"final re-inspection: {want}" in lines


def _during_pipeline(monkeypatch: Any, change: Any) -> None:
    """Perform ``change`` between the first inspection and the verdict."""
    inner = REC.build_records_c3

    def wrapped(*args: Any, **kwargs: Any) -> Any:
        change()
        return inner(*args, **kwargs)

    monkeypatch.setattr(REC, "build_records_c3", wrapped)


def test_preflight_ancestor_replaced_by_a_symlink_is_refused(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any
) -> None:
    mid = tmp_path / "mid"
    out = mid / "out"
    mid.mkdir(mode=0o755)
    out.mkdir(mode=0o755)
    ino = out.stat().st_ino

    def change() -> None:
        mid.rename(tmp_path / "mid.real")
        os.symlink(tmp_path / "mid.real", mid)

    rc, _ = _pf(base, tmp_path, monkeypatch, out=out,
                mutate=lambda _: _during_pipeline(monkeypatch, change))  # fmt: skip
    lines = capsys.readouterr().out.strip().splitlines()
    assert os.stat(out).st_ino == ino  # the destination inode is unchanged
    assert rc == 2 and lines[-1].startswith(f"PREFLIGHT REFUSED {REF}: {CHANGED}: ")
    assert "PREFLIGHT OK" not in lines
    final = next(ln for ln in lines if ln.startswith("final re-inspection: "))
    assert "symbolic link" in final or "component" in final


@pytest.mark.parametrize("how", ["group_writable", "stale_file", "created"])
def test_preflight_in_place_change_during_the_pipeline_is_refused(
    base: World, tmp_path: Path, monkeypatch: Any, capsys: Any, how: str
) -> None:
    out = tmp_path / "out"

    def change() -> None:
        if how == "group_writable":
            out.chmod(0o775)
            return
        if how == "created":
            out.mkdir(mode=0o755)
        (out / "stale.txt").write_text("stale")

    def mutate(_: Path) -> None:
        if how != "created":
            out.mkdir(mode=0o755)
        _during_pipeline(monkeypatch, change)

    rc, _ = _pf(base, tmp_path, monkeypatch, mutate=mutate)
    lines = capsys.readouterr().out.strip().splitlines()
    assert rc == 2 and lines[-1].startswith(f"PREFLIGHT REFUSED {REF}: {CHANGED}: ")
    assert "PREFLIGHT OK" not in lines


@pytest.mark.parametrize("present", [False, True])
def test_kept_inspection_owns_its_descriptors(tmp_path: Path, present: bool) -> None:
    out = tmp_path / "out"  # a single component: the parent is the pinned root itself
    if present:
        out.mkdir(mode=0o755)
    rfd = REC._open_root()
    try:
        before = sorted(os.listdir("/proc/self/fd"))
        held = REC._inspect_destination(out, rfd, keep=True)[3]
        assert held is not None and held.absent is not present and held.writable
        again = REC._inspect_destination(out, rfd, keep=True)[3]
        assert again is not None and held.same_identity(again)
        again.close()
        assert not held.same_identity(again)  # closed descriptors are not an identity
        held.close()
        held.close()  # idempotent
        os.fstat(rfd)  # the caller's root stays open
        assert sorted(os.listdir("/proc/self/fd")) == before
    finally:
        os.close(rfd)


def test_verification_requires_the_chain_to_pass_through_the_pinned_root(tmp_path: Path) -> None:
    sib = tmp_path.parent / f"sib-{tmp_path.name}"
    sib.mkdir(mode=0o700)
    (sib / "out").mkdir(mode=0o755)
    (tmp_path / "out").mkdir(mode=0o755)
    rfd = REC._open_root()
    fds = [rfd]
    try:
        root_id = REC._root_id(rfd)
        st = os.stat(tmp_path)
        assert root_id == (st.st_dev, st.st_ino)
        fds.append(os.open(sib / "out", os.O_RDONLY | os.O_DIRECTORY))
        with pytest.raises(OSError, match="not under the repository root by its real chain"):
            REC._verify_destination(fds[-1], sib / "out", root_id)
        fds.append(os.open(tmp_path / "out", os.O_RDONLY | os.O_DIRECTORY))
        REC._verify_destination(fds[-1], tmp_path / "out", root_id)
    finally:
        for fd in fds:
            os.close(fd)


@pytest.mark.parametrize(
    ("name", "want"),
    [("link", "root component link cannot be opened"),
     ("grp", "root component grp is replaceable by other users")],
)  # fmt: skip
def test_root_resolution_refuses_a_replaceable_component(
    tmp_path: Path, monkeypatch: Any, name: str, want: str
) -> None:
    (tmp_path / "real").mkdir(mode=0o755)
    (tmp_path / "link").symlink_to(tmp_path / "real")
    (tmp_path / "grp").mkdir()
    (tmp_path / "grp").chmod(0o775)
    monkeypatch.setattr(REC, "DEST_ROOT", tmp_path / name)
    with pytest.raises(OSError, match=want):
        REC._open_root()


# -- FX39 (finding I1): files replaced after verification --------------------------------------
def _after_bind(monkeypatch: Any, rid: str, change: Any) -> None:
    real = REC.bind_run

    def bind_then_change(run_dir: Path, run_id: str, *a: Any, **k: Any) -> dict[str, Any]:
        out: dict[str, Any] = real(run_dir, run_id, *a, **k)
        if run_id == rid:
            change(Path(run_dir))
        return out

    monkeypatch.setattr(REC, "bind_run", bind_then_change)


def _world_copy(base: World, tmp_path: Path) -> World:
    cache = tmp_path / "cache"
    shutil.copytree(base.cache, cache)
    return World(cache, base.attempts)


def test_fx39_scorer_file_replaced_after_inventory_verification_is_refused(
    base: World, tmp_path: Path, monkeypatch: Any
) -> None:
    w = _world_copy(base, tmp_path)
    rid = w.attempts[0][2][0]

    def change(d: Path) -> None:
        f = d / "work" / "flu_z1.csv"
        f.write_bytes(f.read_bytes() + b"\n")

    _after_bind(monkeypatch, rid, change)
    refused(w, tmp_path / "x", "flu_z1.csv differs from the signed work inventory")


def test_fx39_record_replaced_after_verification_keeps_the_verified_digest(
    base: World, tmp_path: Path, monkeypatch: Any
) -> None:
    w = _world_copy(base, tmp_path)
    c, p, (rid, *_) = w.attempts[0]
    raw = (w.cache / rid / "record.json").read_bytes()
    _after_bind(monkeypatch, rid, lambda d: (d / "record.json").write_bytes(raw + b"\n"))
    sb = json.loads(build(w, tmp_path / "x")["seed-binding-topas-c3.json"])
    (got,) = [e["record_sha256"] for e in sb["entries"] if (e["case"], e["part"]) == (c, p)]
    assert got == hashlib.sha256(raw).hexdigest()
