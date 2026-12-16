"""V3-009 B1 phase 5: the host qualification driver ``v3009_b1.py`` (argv, seeds, ledger, attempt
gate, refusals, grading on synthetic per-batch records, summary) and its measurement kernels end to
end on the synthetic world at N = 4 / 8.  Nothing here runs a host job or reads a real table.  Not a
clinical claim."""

from __future__ import annotations

import importlib.util
import json
import re
import statistics
import subprocess
import sys
from pathlib import Path
from typing import Any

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
    (tmp_path / "perf-warp-c400-attempt-1.json").write_text(
        json.dumps({"verdict": "FAIL", "src_ionmc_tree": "tree-old"})
    )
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
    assert committed.read_bytes() == first and first.endswith(b"}\n")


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

    def good(rid: str, g: Path, h: Path, sha: str, argv: list[str]) -> tuple[dict[str, str], str]:
        seen.append(argv)
        return {"v3009b1/14/par-hist-he150-attempt-1.json": "p" * 64}, "h" * 64

    def bad(*a: Any) -> Any:
        raise SystemExit("refused: host run did not execute the planned command")

    before = (b1 / "seed-ledger-b1.json").read_bytes()
    monkeypatch.setattr(D, "verify_host_run", bad)
    with pytest.raises(SystemExit):
        B.cmd_bind(14, 1)
    assert (b1 / "seed-ledger-b1.json").read_bytes() == before and not list(b1.glob("par-hist-*"))
    monkeypatch.setattr(D, "verify_host_run", good)
    assert B.cmd_bind(14, 1) == 0
    assert seen == [[D.HOST_PYTHON, B.SELF_REL, "par-hist", "--case", "he150", "--attempt", "1"]]
    led = json.loads((b1 / "seed-ledger-b1.json").read_text())
    st = {x["seed"]: x["status"] for x in led["entries"]}
    assert st[20901401] == "consumed" and st[20901411] == "planned"
    out = json.loads((b1 / "par-hist-he150-attempt-1.json").read_text())
    assert (
        out["run_id"] == "RUN-1"
        and out["host_record_sha256"] == "h" * 64
        and out["published_sha256"] == "p" * 64
    )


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


def test_par_stat_grade() -> None:
    py = _record(1, 3000)
    warp = _record(2, 30000)
    ctl = _record(3, 30000, scale=1.10)
    g = B.par_stat_grade(py, warp, ctl)
    assert g["verdict"] == "PASS", json.dumps(
        {k: g["main"]["pair"].get(k) for k in ("families", "scalars", "error")}
    )
    assert g["power_control"] == "FAIL-as-required" and "status" not in g
    # a 10 % shifted IDD fails the main pair
    shifted = B.par_stat_grade(py, _record(2, 30000, scale=1.10), ctl)
    assert (
        shifted["main"]["verdict"] == "FAIL"
        and shifted["main"]["pair"]["families"]["idd"] != "pass"
    )
    # an all-zero family is inconclusive and fails
    zero = B.par_stat_grade(py, _record(2, 30000, zero_family=True), ctl)
    assert zero["main"]["verdict"] == "FAIL"
    # a control pair that passes: STOP
    stop = B.par_stat_grade(py, warp, _record(4, 30000))
    assert stop["status"] == "STOP: PAR-STAT non-discriminating" and stop["verdict"] == "FAIL"
    # CONS-2 violation fails; CONS-5 out of bounds fails
    w2 = dict(warp, cons2={"n_violations": 1, "n_histories": 30000})
    assert B.par_stat_grade(py, w2, ctl)["main"]["verdict"] == "FAIL"
    w3 = json.loads(json.dumps(warp))
    w3["cons5"]["within_bounds"] = False
    assert B.par_stat_grade(py, w3, ctl)["main"]["cons5"]["pass"] is False


# -- 6. perf-grade --------------------------------------------------------------------------------
def _perf(
    side: str, case: str, hist: float, sha: str = "a" * 40, cpu: str = "cpu0"
) -> dict[str, Any]:
    reps = [{"hist_s": hist * 0.9}, {"hist_s": hist}, {"hist_s": hist * 1.3}]
    return {"code_sha": sha, "hardware": {"cpu_model": cpu}, "repeats": reps}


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


# -- 8. the measurement kernels on the synthetic world (N = 4 / 8) --------------------------------
def test_measure_kernels_synthetic() -> None:
    with pytest.MonkeyPatch.context() as mp:
        ed = H.c250(mp, n=8, n_batches=4, trace=8)
        ep = H.c250(mp, n=8, n_batches=4, diag=False)
        hist = B.measure_par_hist(ed, ep, 8)
        assert hist["pass"], hist["python_vs_warp_diag_off"]
        assert hist["warp_diag_on_vs_off_bitwise"] == {"edep": True, "counter_rows": True}
        st = B.measure_par_stat(ep, "python", 6, 8, 4)
        assert st["cons2"]["n_violations"] == 0 and len(st["observables"]["idd"]) == 4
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
