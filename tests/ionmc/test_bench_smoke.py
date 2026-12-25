# ruff: noqa: E501
"""Smoke test of the EM-only benchmark harness: 1e3 histories, one repeat, JSON written."""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
import types
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import pytest

REPO = Path(__file__).resolve().parents[2]


def test_bench_em_smoke() -> None:
    out = REPO / "benchmarks" / "generated" / "transport" / "test-smoke.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.unlink(missing_ok=True)
    try:
        cmd = [sys.executable, str(REPO / "benchmarks/transport/bench_em.py"), "--out", str(out),
               "--histories", "1000", "--workers", "1", "--repeats", "1"]  # fmt: skip
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=600, cwd=REPO)
        assert r.returncode == 0, r.stderr[-2000:]
        doc = json.loads(out.read_text())
        assert doc["targets"] is None and "EM-only" in doc["label"]
        kinds = [x["kind"] for x in doc["results"]]
        assert kinds == ["cold_start", "repeat_1"]
        assert all(x["valid"] and x["label"] == "EM-only" for x in doc["results"])
        again = subprocess.run(cmd, capture_output=True, text=True, timeout=60, cwd=REPO)
        assert again.returncode != 0  # refuses to overwrite
    finally:
        out.unlink(missing_ok=True)


# -- A-10 calibration-1 (benchmarks/transport/perf_calibration.py): CI-safe, no tables, no host ----------
def _perfcal() -> Any:
    name = "perf_calibration_under_test"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(
        name, REPO / "benchmarks/transport/perf_calibration.py"
    )
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def test_perfcal_import_is_light() -> None:
    code = (
        "import importlib.util, sys; s = importlib.util.spec_from_file_location('m', "
        f"{str(REPO / 'benchmarks/transport/perf_calibration.py')!r}); m = importlib.util.module_from_spec(s); "
        "sys.modules['m'] = m; s.loader.exec_module(m); assert 'numpy' not in sys.modules and 'ionmc' not in sys.modules and 'warp' not in sys.modules"
    )
    r = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, cwd=REPO, check=False
    )
    assert r.returncode == 0, r.stderr[-1500:]


def test_perfcal_jobs_invariants() -> None:
    pc = _perfcal()
    seeds = [e["seed"] for e in pc.all_seeds()]
    assert len(seeds) == len(set(seeds))
    assert all(21_000_000 <= s < 21_010_000 for s in seeds)
    assert all(e["job"] != "J0" for e in pc.all_seeds()) and 0 not in pc.JOBS
    assert pc.seed(2, 0, 4, 1) == 21002004 and pc.seed(2, 0, 4, 2) == 21002009
    with pytest.raises(ValueError):
        pc.seed(0, 0, 0)
    assert sorted(pc.JOBS) == list(range(1, 10))
    for pts in pc.JOBS.values():
        assert len({p.p for p in pts}) == len(pts) and all(0 <= p.p <= 99 for p in pts)
        for p in pts:
            assert p.runs and all(0 <= r <= 4 and k in pc.KINDS for r, k in p.runs)
            assert len({r for r, _ in p.runs}) == len(p.runs)
    for j in (2, 4, 7):
        assert sum(k == "instrumented" for p in pc.JOBS[j] for _, k in p.runs) == 1
    assert sum(len(pc.JOBS[j]) for j in range(2, 10)) == 3 + 1 + 10 + 3 + 13 + 3 + 1 + 1
    caps = sum(pc.JOB_CAP_H.values()) + pc.JOB_CAP_H_J0
    assert abs(caps - 6.4) < 1e-9 and abs(sum(pc.JOB_PROJECTION_H.values()) - 3.3) < 1e-9
    for j, cap in pc.JOB_CAP_H.items():
        assert cap >= pc.JOB_PROJECTION_H[j]
    assert sum(pc.JOB_CAP_H.values()) + pc.JOB_CAP_H_J0 + 3.0 <= 8.0 + 1e-9 or caps <= 8.0
    assert {j: pc.timeout_seconds(j) for j in range(9)} == {j: int(round(c * 3600)) for j, c in
                                                            {**pc.JOB_CAP_H, 0: 0.25}.items()}  # fmt: skip


def _acc(bytes_: int | None, budget: int | None = None) -> dict[str, Any]:
    return {
        "accepted": True,
        "budget": budget,
        "accumulator_bytes": bytes_,
        "histories_per_batch": 1,
        "eff_digest": "d",
    }


def _ref(cls: str = "UnsupportedCombinationError", nbytes: int | None = None) -> dict[str, Any]:
    msg = f"per-batch accumulators need {nbytes} bytes, above" if nbytes else "floor"
    return {"accepted": False, "class": cls, "message": msg, "accumulator_bytes": nbytes}


def _pt(pc: Any, **kw: Any) -> Any:
    base = dict(p=0, workload="CF-DL", backend="warp-cpu", variant="", precision="float64", n=1000, grid_mm=2.0,
                n_batches=20, budget="31|33", runs=((1, "single"),))  # fmt: skip
    return pc.Point(**{**base, **kw})


def test_perfcal_runnable_rule() -> None:
    pc = _perfcal()
    big = 10**12

    def run(
        vf: Any, pt: Any, rate: Any = None, job_s: float = 1e9, step_s: float = 1e9
    ) -> dict[str, Any]:
        out: dict[str, Any] = pc.runnable(pt, vf, rate, job_s, step_s)
        return out

    r = run(lambda n, b, bud: _acc(10, bud), _pt(pc))
    assert r["runnable"] and r["budget"] == 2**31 and r["n_batches"] == 20
    r = run(lambda n, b, bud: _acc(10, bud) if bud == 2**33 else _ref(nbytes=big), _pt(pc))
    assert r["runnable"] and r["budget"] == 2**33 and r["batches_fallback"] is None
    r = run(lambda n, b, bud: _ref(nbytes=big), _pt(pc))
    assert not r["runnable"] and r["refusal"]["rule"] == "b" and r["accumulator_bytes"] == big
    r = run(
        lambda n, b, bud: _ref("QuantumFloorError"), _pt(pc)
    )  # floor: no batch fallback, rule a
    assert r["refusal"]["rule"] == "a" and len(r["tried"]) == 2
    # n_batches by rule (4)(c): 40 refused, 20 accepted (N divisible)
    r = run(
        lambda n, b, bud: _acc(10, bud) if b <= 20 else _ref(nbytes=big),
        _pt(pc, n=1000, n_batches=None),
    )
    assert r["n_batches"] == 20 and r["batches_rule"] == "n_batches by rule (4)(c)"
    # 40 skipped when N % 40 != 0 (N = 1020 -> 20 first)
    seen: list[int] = []

    def rec(n: int, b: int, bud: int | None) -> dict[str, Any]:
        seen.append(b)
        return _acc(10, bud)

    r = run(rec, _pt(pc, n=1020, n_batches=None))
    assert seen[0] == 20 and r["n_batches"] == 20
    # A-10 clarification 1 (1): a frozen n_batches is the only value tried; a refusal is NOT_RUNNABLE
    tried: list[int] = []

    def frozen_vf(n: int, b: int, bud: int | None) -> dict[str, Any]:
        tried.append(b)
        return _acc(10, bud) if b == 10 else _ref(nbytes=big)

    r = run(frozen_vf, _pt(pc, n=1000, n_batches=20))
    assert not r["runnable"] and r["refusal"]["rule"] == "b" and set(tried) == {20}
    assert r["n_batches"] is None and r["batches_fallback"] is None
    r = run(
        lambda n, b, bud: _acc(10, bud) if b == 10 else _ref(nbytes=big),
        _pt(pc, n=1000, n_batches=None),
    )  # no stated value: the fallback list applies and is labelled as such
    assert r["n_batches"] == 10 and r["batches_fallback"] == 10
    assert "frozen" not in r["batches_rule"] and r["batches_rule"] == "n_batches by rule (4)(c)"
    r = run(lambda n, b, bud: _acc(10, bud), _pt(pc, n=1000, n_batches=20))
    assert r["batches_rule"] == "frozen by A-10 (3)" and r["batches_fallback"] is None
    r = run(lambda n, b, bud: _acc(10, bud), _pt(pc, n=7, n_batches=None))
    assert r["refusal"]["rule"] == "c"
    r = run(lambda n, b, bud: _acc(15 * 2**30, bud), _pt(pc))
    assert r["refusal"]["rule"] == "d"
    r = run(lambda n, b, bud: _acc(2**30, bud), _pt(pc))
    assert r["runnable"]
    r = run(lambda n, b, bud: _acc(10, bud), _pt(pc), rate=lambda q: 500.0, job_s=100.0)
    assert r["refusal"]["rule"] == "e" and r["refusal"]["class"] == "ProjectionExceedsBudget"
    r = run(lambda n, b, bud: _acc(10, bud), _pt(pc), rate=lambda q: 50.0, job_s=100.0, step_s=10.0)
    assert r["refusal"]["rule"] == "e"
    r = run(lambda n, b, bud: _acc(10, bud), _pt(pc, budget="33"))
    assert r["budget"] == 2**33
    assert (
        pc.resolve_point(_pt(pc, n="NMAX", n_batches="BMAX"), {"n_max": 8304, "b_max_33": 48}).n
        == 8304
    )
    assert pc.resolve_point(_pt(pc, n="20H4"), {"h_star_4mm": 120}).n == 2400


def test_perfcal_refusal_parsing_bisection_and_nmax() -> None:
    pc = _perfcal()
    assert (
        pc.parse_refusal_bytes(
            "per-batch accumulators need 3542400000 bytes (including one private copy"
        )
        == 3542400000
    )
    assert (
        pc.parse_refusal_bytes(
            "per-batch accumulators including 17 scoring channels need 177120000 bytes (one"
        )
        == 177120000
    )
    assert pc.parse_refusal_bytes("quantum floor") is None
    assert pc.bisect_largest(lambda h: h <= 173, 150, 199) == (173, None)
    assert pc.bisect_largest(lambda h: True, 150, 199) == (199, "upper end accepted")
    assert pc.bisect_largest(lambda h: False, 150, 199) == (None, "lower end refused")
    assert pc.n_max(48, 173) == 8304 and pc.n_max(48, 199) == 9000 // 48 * 48 == 8976
    assert pc.j9_allowed(1.0, 100.0)[0] is True
    assert pc.j9_allowed(7.0, 100.0)[0] is False and pc.j9_allowed(0.0, None)[0] is False
    refs = [{"key": ("CF-D", "warp-cpu", "float64", ""), "n": 1000, "wall": 10.0, "grid_mm": 2.0, "n_batches": 20},
            {"key": ("CF-D", "warp-cpu", "float64", ""), "n": 10**5, "wall": 400.0, "grid_mm": 2.0, "n_batches": 20}]  # fmt: skip
    q = _pt(pc, workload="CF-D", n=10**4, runs=((1, "single"),))
    assert (
        abs(pc.projected_wall(q, refs) - 40.0) < 1e-9
    )  # nearest in log n is 1e5 (ratio 10 both; min picks first)  # noqa: E501
    assert pc.projected_wall(_pt(pc, workload="P3"), refs) is None


def _canon(v: list[str]) -> tuple[str, ...]:
    # canonical ordering (v3009_b1.canonical_argv semantics): sorted option pairs
    pairs = sorted((v[i], v[i + 1]) for i in range(3, len(v), 2))
    return (*v[:3], *(t for pr in pairs for t in pr))


def test_perfcal_argv_round_trip() -> None:
    pc = _perfcal()
    j0 = "benchmarks/results/perf-calibration-1/J0.json"
    a = pc.expected_argv("J2", 1, 0.47, j0, 7)
    assert a == ["python", "benchmarks/transport/perf_calibration.py", "run", "--job", "J2", "--attempt", "1",
                 "--out", "benchmarks/generated/perf-calibration-1", "--cumulative-hours", "0.47",
                 "--host-runs-total", "7", "--j0", j0]  # fmt: skip
    assert pc.expected_argv("J0", 1, 0.0, None, 12) == [
        "python", "benchmarks/transport/perf_calibration.py", "run", "--job", "J0", "--attempt", "1",
        "--out", "benchmarks/generated/perf-calibration-1", "--cumulative-hours", "0.00", "--host-runs-total", "12"]  # fmt: skip
    assert "--j0" in pc.expected_argv("J9", 1, 1.0, j0, 0)
    assert "--inventory" not in a and not hasattr(pc, "argv_inventory_id")  # A-10 clarification 4
    assert pc.argv_host_runs_total(a) == 7 and pc.argv_host_runs_total(a[:9]) is None
    for bad in (-1, True, 1.0, None):
        with pytest.raises(ValueError, match="host_runs_total"):
            pc.expected_argv("J3", 1, 0.0, None, bad)
    for job in ("J0", "J2", "J3", "J6", "J9"):
        argv = pc.expected_argv(job, 1, 0.0, j0, 3)
        assert (len(argv) - 3) % 2 == 0 and all(
            argv[i].startswith("--") for i in range(3, len(argv), 2)
        )
        pairs = sorted((argv[i], argv[i + 1]) for i in range(3, len(argv), 2))
        shuffled = [*argv[:3], *(t for pr in reversed(pairs) for t in pr)]
        assert _canon(shuffled) == _canon(argv)
    assert pc.timeout_seconds(9, 3.0) == 10800 and pc.timeout_seconds(9, 7.0) == 14400


def test_perfcal_cold_cache_env(tmp_path: Path) -> None:
    pc = _perfcal()
    base = {"WARP_CACHE_PATH": "/persistent/warp", "X": "1"}
    env, cold = pc.child_env(base, "cold", "warp-cpu", tmp_path)
    assert (
        cold is not None
        and cold.is_dir()
        and not any(cold.iterdir())
        and env["WARP_CACHE_PATH"] == str(cold)
    )
    assert base["WARP_CACHE_PATH"] == "/persistent/warp" and cold.parent == tmp_path
    for kind in ("warm", "timed", "instrumented", "single"):
        e, c = pc.child_env(base, kind, "warp-cpu", tmp_path)
        assert c is None and e == base
    e, c = pc.child_env(base, "cold", "python", tmp_path)
    assert c is None and e == base
    full = tmp_path / "full"
    full.mkdir()
    (full / "kernel.o").write_text("x")
    with pytest.raises(pc.ColdCacheNotEmpty):
        pc.child_env(base, "cold", "warp-cpu", tmp_path, cold_dir=full)
    assert pc.cache_entries(full) == 1 and pc.cache_entries(tmp_path / "nope") is None


def _walk_keys(x: Any) -> Iterator[str]:
    if isinstance(x, dict):
        for k, v in x.items():
            yield k
            yield from _walk_keys(v)
    elif isinstance(x, list):
        for v in x:
            yield from _walk_keys(v)


def _walk_values(x: Any) -> Iterator[Any]:
    if isinstance(x, dict):
        for v in x.values():
            yield from _walk_values(v)
    elif isinstance(x, list):
        for v in x:
            yield from _walk_values(v)
    else:
        yield x


def test_perfcal_record_schema_round_trip() -> None:
    pc = _perfcal()
    runs = [{"r": 0, "seed": 1, "kind": "cold", "exit_code": 0, "wall_seconds": 5.0, "histories_per_second": 200.0,
             "histories_per_second_runner": 250.0, "process_wall_seconds": 9.0, "compilation_seconds": 3.0,
             "host_peak_mib": 800.0},
            {"r": 1, "seed": 2, "kind": "timed", "exit_code": 0, "wall_seconds": 2.0, "histories_per_second": 500.0,
             "histories_per_second_runner": 520.0, "process_wall_seconds": 4.0, "compilation_seconds": 0.0,
             "host_peak_mib": 700.0},
            {"r": 4, "seed": 3, "kind": "instrumented", "exit_code": 0, "wall_seconds": 2.2, "histories_per_second": 450.0,
             "compilation_seconds": 0.0, "host_peak_mib": 710.0,
             "kernel": {"cpu_kernel_seconds": 1.5, "launches_by_kernel": {}, "reason": None}}]  # fmt: skip
    m = pc.point_metrics(runs, "warp-cpu")
    assert (
        m["wall_seconds"] == 2.0
        and m["cold_start_seconds"] == 9.0
        and m["compilation_seconds"] == 3.0
    )
    assert abs(m["host_seconds"] - 0.7) < 1e-12 and m["host_peak_mib"] == 800.0
    assert (
        m["gpu_kernel_seconds"] is None and m["null_reasons"]["gpu_peak_mib"] == pc.GPU_NULL_REASON
    )
    mp = pc.point_metrics(runs[:1], "python")
    assert mp["host_seconds"] == 5.0 and mp["basis"].startswith("cold run")
    rec = {"schema": pc.SCHEMA, "label": pc.LABEL, "status": "RECORDED", "footer": pc.FOOTER,
           "points": [{"status": "NOT_RUNNABLE", "refusal": {"rule": "b", "class": "X", "message": "m"},
                       "metrics": m, "x": float("nan"), "y": [float("inf"), 1.0]}]}  # fmt: skip
    text = pc.dumps(rec)
    back = json.loads(text)
    assert (
        back["points"][0]["x"] is None
        and back["points"][0]["y"] == [None, 1.0]
        and back["schema"] == pc.SCHEMA
    )
    assert (
        "source" not in set(_walk_keys(back))
        and back["label"] == "calibration measurement; no target; no pass/fail"
    )
    assert text.endswith("\n") and not text.endswith("\n\n")
    assert {back["status"], back["points"][0]["status"]} <= set(pc.STATUS_WORDS)
    assert not {"PASS", "FAIL"} & {v for v in _walk_values(back) if isinstance(v, str)}
    assert "source" not in set(_walk_keys(pc.planned_ledger()))
    assert len(pc.planned_ledger()["entries"]) == len(pc.all_seeds())


def test_perfcal_accuracy_and_launch_timer() -> None:
    import numpy as np

    pc = _perfcal()
    dose = np.zeros((3, 3, 3))
    dose[1, 1, 1], dose[0, 0, 0], dose[2, 2, 2] = 10.0, 6.0, 4.0
    std = np.full((3, 3, 3), 0.5)
    std[1, 1, 1], std[0, 0, 0] = 0.2, 0.3
    defined = dose > 0
    a = pc.accuracy(dose, std, defined, 1000)
    assert abs(a["max_voxel_rel_se"] - 0.02) < 1e-12 and a["n_voxels_above_50pct"] == 2
    assert abs(a["mean_rel_se_above_50pct"] - (0.02 + 0.05) / 2) < 1e-12
    assert a["n_hist_to_2pct_derived"] == 1000
    dose[...] = np.nan
    assert "reason" in pc.accuracy(dose, std, defined, 1000)

    ticks = iter(range(100))
    calls: list[str] = []

    class K:
        key = "kern"

    mod = types.SimpleNamespace(launch=lambda *a, **k: calls.append("x"))
    orig = mod.launch
    with pc.LaunchTimer(mod, clock=lambda: float(next(ticks))) as lt:
        mod.launch(K())
        mod.launch(kernel=K())
    assert mod.launch is orig and len(calls) == 2
    s = lt.summary()
    assert s["launches_by_kernel"]["kern"]["count"] == 2 and s["cpu_kernel_seconds"] == 2.0
    with pytest.raises(RuntimeError):
        with pc.LaunchTimer(mod):
            raise RuntimeError("boom")
    assert mod.launch is orig
    with pc.LaunchTimer(mod) as lt2:
        pass
    assert (
        lt2.summary()["cpu_kernel_seconds"] is None
        and "no launch observed" in lt2.summary()["reason"]
    )


def test_perfcal_cli_guards_and_dry_run() -> None:
    script = str(REPO / "benchmarks/transport/perf_calibration.py")
    env = {k: v for k, v in os.environ.items() if k != "IONMC_CACHE_DIR"}
    bad = subprocess.run([sys.executable, script, "run", "--job", "J0", "--out", "/tmp/x"], capture_output=True,
                         text=True, cwd=REPO, env=env, check=False)  # fmt: skip
    assert bad.returncode != 0 and "--out must be under" in (bad.stderr + bad.stdout)
    big = subprocess.run([sys.executable, script, "run", "--job", "J2", "--budget-hours", "9"], capture_output=True,
                         text=True, cwd=REPO, env=env, check=False)  # fmt: skip
    assert big.returncode != 0 and "8.0" in (big.stderr + big.stdout)
    code = (
        "import runpy, sys; sys.argv = ['x', 'run', '--dry-run']; "
        f"\ntry:\n runpy.run_path({script!r}, run_name='__main__')\nexcept SystemExit as e:\n pass\n"
        "assert 'warp' not in sys.modules and 'numpy' not in sys.modules"
    )
    r = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, cwd=REPO, env=env, check=False
    )
    assert r.returncode == 0, r.stderr[-1500:]
    out = r.stdout
    pc = _perfcal()
    for j, pts in pc.JOBS.items():
        for p in pts:
            assert f"J{j} p{p.p} " in out
    assert out.count("J0 validate J") == sum(len(pc.JOBS[j]) for j in pc.J0_JOBS) + len(
        pc.J0_COVERAGE
    )
    assert "bisections" in out and out.strip().endswith("Not a clinical claim.")
    led = subprocess.run([sys.executable, script, "ledger", "--out", str(REPO / "benchmarks/generated/nope/x.json")],
                         capture_output=True, text=True, cwd=REPO, env=env, check=False)  # fmt: skip
    try:
        assert led.returncode == 0
        doc = json.loads((REPO / "benchmarks/generated/nope/x.json").read_text())
        assert doc["family"] == "perfcal1" and len(doc["entries"]) == len(pc.all_seeds())
        again = subprocess.run([sys.executable, script, "ledger", "--out", str(REPO / "benchmarks/generated/nope/x.json")],
                               capture_output=True, text=True, cwd=REPO, env=env, check=False)  # fmt: skip
        assert again.returncode != 0  # write-once
    finally:
        (REPO / "benchmarks/generated/nope/x.json").unlink(missing_ok=True)


# -- W2: perf_propose (A-10 (5)) and bench_ion_nuclear (J1) ---------------------------------------------
def _load_script(name: str, rel: str) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, REPO / rel)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def _propose() -> Any:
    return _load_script("perf_propose_under_test", "benchmarks/transport/perf_propose.py")


def _prun(
    kind: str, r: int = 1, hs: float = 10.0, wall: float = 100.0, **kw: Any
) -> dict[str, Any]:
    return {"r": r, "kind": kind, "exit_code": 0, "histories_per_second": hs, "wall_seconds": wall,
            "host_peak_mib": 1000.0, **kw}  # fmt: skip


def _ppt(p: int, workload: str, backend: str, n: int, runs: list[dict[str, Any]], status: str = "RECORDED",
         refusal: dict[str, Any] | None = None, rse: float | None = 0.02) -> dict[str, Any]:  # fmt: skip
    return {"p": p, "workload": workload, "backend": backend, "variant": "", "status": status, "refusal": refusal,
            "run": {"n": n}, "runs": runs, "accuracy": {"max_voxel_rel_se": rse}}  # fmt: skip


def _prec(job: str, points: list[dict[str, Any]]) -> dict[str, Any]:
    return {
        "schema": "ionmc-perf-calib-1",
        "job": job,
        "attempt": 1,
        "status": "RECORDED",
        "dirty": False,
        "code_sha": "a" * 40,
        "src_ionmc_tree": "b" * 40,
        "scripts_tree_sha256": "f" * 64,
        "inputs": [{"sha256": "c" * 64}],
        "points": points,
    }


def _cell(prop: dict[str, Any], workload: str, backend: str) -> dict[str, Any]:
    return next(c for c in prop["cells"] if c["workload"] == workload and c["backend"] == backend)


def test_propose_rounding_and_rules() -> None:
    P = _propose()
    assert P.floor2(0.959) == 0.95 and P.floor2(17.6) == 17.0 and P.floor2(64.0) == 64.0
    assert (
        P.ceil2(130.0) == 130.0
        and P.ceil2(91.5) == 92.0
        and P.ceil2(0.01845) == 0.019
        and P.ceil2(10.95) == 11.0
    )
    assert P._scaled("1.25", 104.0) == 130.0  # exact decimal: ceil2 stays 130, not 140
    with pytest.raises(ValueError):
        P.floor2(0.0)
    with pytest.raises(ValueError):
        P.ceil2(-1.0)
    # case 1: CF python, single run 1.37 hist/s -> 0.70 x 1.37 = 0.959 -> 0.95; no warp floor on python
    prop = P.propose(
        [_prec("J3", [_ppt(0, "CF-DL", "python", 1000, [_prun("single", hs=1.37, wall=730.0)])])]
    )
    t = _cell(prop, "CF-DL", "python")["targets"]["histories_per_second"]
    assert (
        t["value"] == 0.95
        and t["flags"] == []
        and t["n_values"] == 1
        and t["max_voxel_rel_se"] == 0.02
    )
    # case 2: P3 warp timed [123.3, 130.0, 128.0] -> floor2(0.80 x 123.3 = 98.64) = 98; CV 0.0271, no flag
    runs = [_prun("timed", i + 1, hs=h) for i, h in enumerate((123.3, 130.0, 128.0))]
    prop = P.propose([_prec("J4", [_ppt(1, "P3", "warp-cpu", 100000, runs)])])
    t = _cell(prop, "P3", "warp-cpu")["targets"]["histories_per_second"]
    assert (
        t["value"] == 98.0
        and t["flags"] == []
        and t["cv"] == pytest.approx(0.02706, abs=5e-5)
        and t["n_values"] == 3
    )


def test_propose_cf_floor_noisy_and_max_metrics() -> None:
    P = _propose()
    # case 3: CF-DL warp [22, 23, 24] -> rule floor2(17.6) = 17 -> target 20, flagged "below campaign-3 need"
    runs = [
        _prun("timed", i + 1, hs=h, wall=w)
        for i, (h, w) in enumerate(((22.0, 100.0), (23.0, 104.0), (24.0, 101.0)))
    ]
    prop = P.propose([_prec("J2", [_ppt(2, "CF-DL", "warp-cpu", 8304, runs)])])
    tg = _cell(prop, "CF-DL", "warp-cpu")["targets"]
    assert (
        tg["histories_per_second"]["rule_value"] == 17.0
        and tg["histories_per_second"]["value"] == 20.0
    )
    assert "below campaign-3 need" in tg["histories_per_second"]["flags"]
    # case 4: wall [100, 104, 101] -> ceil2(1.25 x 104) = 130 (not 140)
    assert tg["wall_seconds"]["value"] == 130.0 and tg["wall_seconds"]["n"] == 8304
    # a CF rule value above 20 is kept (no flag): [30, 31, 32] -> floor2(24.0) = 24
    runs = [_prun("timed", i + 1, hs=h) for i, h in enumerate((30.0, 31.0, 32.0))]
    prop = P.propose([_prec("J2", [_ppt(2, "CF-DL", "warp-cpu", 8304, runs)])])
    t = _cell(prop, "CF-DL", "warp-cpu")["targets"]["histories_per_second"]
    assert t["value"] == 24.0 and t["flags"] == []
    # case 4b: single-run wall 61.0 -> ceil2(1.5 x 61) = 92
    prop = P.propose(
        [_prec("J5", [_ppt(1, "P3", "python", 10000, [_prun("single", hs=5.0, wall=61.0)])])]
    )
    assert _cell(prop, "P3", "python")["targets"]["wall_seconds"]["value"] == 92.0
    # case 6: hist/s [100, 120, 80] -> CV 0.20 flags "noisy"; target floor2(0.80 x 80) = 64 (unchanged by the flag)
    runs = [_prun("timed", i + 1, hs=h) for i, h in enumerate((100.0, 120.0, 80.0))]
    prop = P.propose([_prec("J4", [_ppt(1, "P3", "warp-cpu", 100000, runs)])])
    t = _cell(prop, "P3", "warp-cpu")["targets"]["histories_per_second"]
    assert t["value"] == 64.0 and t["flags"] == ["noisy"] and t["cv"] == pytest.approx(0.2)


def test_propose_cap_cold_compile_and_host_split() -> None:
    P = _propose()
    # case 5: host_peak_mib single 12000 -> 18000 -> capped 16384 "cap binding"; 9000 -> 13500 -> 14000, no flag
    big = _ppt(
        0, "CF-DL", "python", 1000, [_prun("single", hs=1.0, wall=10.0, host_peak_mib=12000.0)]
    )
    t = _cell(P.propose([_prec("J3", [big])]), "CF-DL", "python")["targets"]["host_peak_mib"]
    assert t["value"] == 16384.0 and t["rule_value"] == 18000.0 and t["flags"] == ["cap binding"]
    small = _ppt(
        0, "CF-DL", "python", 1000, [_prun("single", hs=1.0, wall=10.0, host_peak_mib=9000.0)]
    )
    t = _cell(P.propose([_prec("J3", [small])]), "CF-DL", "python")["targets"]["host_peak_mib"]
    assert t["value"] == 14000.0 and t["flags"] == []
    # case 7: cold_start single 7.3 -> 11; compilation single 0.0123 -> 0.019; host_seconds = instrumented wall - kernel
    cold = _prun("cold", 0, wall=9.0, process_wall_seconds=7.3, compilation_seconds=0.0123)
    inst = _prun("instrumented", 4, wall=20.0, kernel={"cpu_kernel_seconds": 12.0})
    runs = [_prun("timed", i + 1, hs=h) for i, h in enumerate((30.0, 31.0, 32.0))]
    rec = _prec(
        "J2",
        [
            _ppt(0, "CF-DL", "warp-cpu", 1000, [cold, *runs, inst]),
            _ppt(2, "CF-DL", "warp-cpu", 8304, runs),
        ],
    )
    tg = _cell(P.propose([rec]), "CF-DL", "warp-cpu")["targets"]
    assert tg["cold_start_seconds"]["value"] == 11.0 and tg["cold_start_seconds"]["n"] == 1000
    assert tg["compilation_seconds"]["value"] == 0.019
    assert tg["host_seconds"]["value"] == 12.0 and tg["host_seconds"]["rule_value"] == ceil_ref(
        1.5 * 8.0
    )


def ceil_ref(x: float) -> float:
    return float(_propose().ceil2(x))


def test_propose_null_reasons_and_no_projection() -> None:
    P = _propose()
    gpu = "no target proposed: no runnable GPU path for this workload (GPU nuclear deferred, operator disposition B)"
    # case 8: NOT_RUNNABLE cell -> all 8 metrics null with the refusal; GPU metrics of a RECORDED cell -> the exact reason
    refused = _ppt(
        2,
        "CF-DL",
        "warp-cpu",
        8304,
        [],
        status="NOT_RUNNABLE",
        refusal={"class": "QuantumFloorError", "message": "m"},
    )
    ok = _ppt(0, "CF-DL", "python", 1000, [_prun("single", hs=1.37, wall=730.0)])
    prop = P.propose([_prec("J2", [refused]), _prec("J3", [ok])])
    cell = _cell(prop, "CF-DL", "warp-cpu")
    assert len(cell["targets"]) == 8 and all(t["value"] is None for t in cell["targets"].values())
    for m, r in cell["null_reasons"].items():
        assert r == (gpu if m.startswith("gpu_") else "no target proposed: QuantumFloorError: m")
    rec = _cell(prop, "CF-DL", "python")
    assert (
        rec["null_reasons"]["gpu_kernel_seconds"] == gpu
        and rec["null_reasons"]["gpu_peak_mib"] == gpu
    )
    assert rec["targets"]["histories_per_second"]["value"] == 0.95
    assert (
        prop["complete"] is False and prop["status"] == "PROPOSED — unratified; not a release plan"
    )
    # a cell with no record is "not measured"; INF warp-cpu cites the V3-007 GPU evidence
    inf = _cell(prop, "INF", "warp-cpu")
    assert (
        inf["null_reasons"]["histories_per_second"] == "no target proposed: not measured"
        and "V3-007 PERF-1/PERF-2" in inf["gpu_evidence_cited"]
    )
    # only measured values: a larger projected_s / a projection field never enters a target
    ok2 = dict(ok, projected_s=1.0)
    ok2["runs"] = [dict(r, projected_wall=1.0) for r in ok["runs"]]
    assert P.propose([_prec("J3", [ok2])])["cells"] == P.propose([_prec("J3", [ok])])["cells"]
    # the largest recorded N is the defining cell (P3 warp-cpu: 1e5 over 1e4; 1e6 refused)
    cells = [_ppt(0, "P3", "warp-cpu", 10000, [_prun("single", hs=500.0)]), _ppt(1, "P3", "warp-cpu", 100000, [_prun("single", hs=400.0)]),
             _ppt(2, "P3", "warp-cpu", 1000000, [], status="NOT_RUNNABLE", refusal={"class": "E", "message": "x"})]  # fmt: skip
    p3 = _cell(P.propose([_prec("J4", cells)]), "P3", "warp-cpu")
    assert p3["n"] == 100000 and p3["targets"]["histories_per_second"]["value"] == 280.0


def test_propose_render_and_json_keys(tmp_path: Path) -> None:
    P = _propose()
    ok = _ppt(0, "CF-DL", "python", 1000, [_prun("single", hs=1.37, wall=730.0)])
    prop = P.propose([_prec("J3", [ok])], anchor=[])  # anchored (no anchor reasons)
    md = P.render_markdown(prop)
    assert "Status: PROPOSED — unratified; not a release plan" in md and md.rstrip().endswith(
        "Not a clinical claim."
    )
    assert "J3-attempt-1" in md and "a" * 40 in md and "no target proposed: not measured" in md
    import re

    assert re.search(r"\b(PASS|FAIL)\b", md) is None

    def keys(o: Any) -> Iterator[str]:
        if isinstance(o, dict):
            for k, v in o.items():
                yield k
                yield from keys(v)
        elif isinstance(o, list):
            for v in o:
                yield from keys(v)

    assert "source" not in set(keys(prop)) and json.loads(json.dumps(prop, allow_nan=False)) == prop
    rd = tmp_path / "rec"
    rd.mkdir()
    (rd / "J3.json").write_text(json.dumps(_prec("J3", [ok])))
    out, mdp = tmp_path / "p.json", tmp_path / "p.md"
    argv = [
        sys.executable,
        str(REPO / "benchmarks/transport/perf_propose.py"),
        "propose",
        "--records",
        str(rd),
        "--out",
        str(out),
        "--markdown",
        str(mdp),
    ]
    # a lone record without summary.json and host binding is unanchored: refused, no markdown
    assert subprocess.run(argv, capture_output=True, text=True, check=False).returncode != 0
    assert json.loads(out.read_text())["status"] == "REFUSED" and not mdp.exists()
    assert (
        subprocess.run(argv, capture_output=True, text=True, check=False).returncode != 0
    )  # write-once


def test_benchnuc_dry_run_argv_ratio_and_record_label() -> None:
    bn = _load_script("bench_ion_nuclear_under_test", "benchmarks/transport/bench_ion_nuclear.py")
    pc = _load_script("perf_calibration", "benchmarks/transport/perf_calibration.py")
    assert [(p.p, p.backend, p.n, p.n_batches) for p in pc.JOBS[1]] == [
        (p, b, n, nb) for p, _c, b, n, nb in bn.POINTS
    ]
    script = REPO / "benchmarks/transport/bench_ion_nuclear.py"
    r = subprocess.run(
        [sys.executable, "-I", str(script), "run", "--dry-run"],
        capture_output=True,
        text=True,
        cwd=REPO,
        check=False,
    )
    assert r.returncode == 0, r.stderr[-1500:]
    out = r.stdout
    for p, case, backend, n, _nb in bn.POINTS:
        assert f"J1 p{p} {case} {backend} N={n}" in out
        for k in range(4):
            assert f"r{k}={pc.seed(1, p, k, 1)}" in out
    assert (
        "produced after the B1 PERF verdict; report-only; never re-grades PERF" in out
        and out.strip().endswith("Not a clinical claim.")
    )
    assert "--cumulative-hours 0.00 --host-runs-total <N>\n" in out  # the orchestrator supplies N
    assert (
        "archive inventory: not a host run" in out
    )  # no IONMC_HOST_ARCHIVE_INVENTORY in a dry run
    argv = bn.host_argv(1, 0.0, 5)
    assert (
        argv[:3] == ["python", "benchmarks/transport/bench_ion_nuclear.py", "run"]
        and len(argv) % 2 == 1
    )
    assert all(
        o.startswith("--") for o in argv[3::2]
    )  # option pairs only (canonical_argv semantics)
    ref = pc.expected_argv("J1", 1, 0.0, None, 5)
    assert argv[:1] + argv[2:] == ref[:1] + ref[2:]
    assert argv[-2:] == ["--host-runs-total", "5"]
    assert "host argv: " + " ".join(argv) in "\n".join(bn.dry_run_lines(1, 0.0, False, 5))

    # ratio: median warp / median python; null with a reason when a side is not RECORDED
    def pt(h: float, status: str = "RECORDED") -> dict[str, Any]:
        return {
            "status": status,
            "metrics": {"histories_per_second_runner": h, "histories_per_second": h / 2},
        }

    rb = bn.ratio_block(pt(60.0), pt(1.5))
    assert (
        rb["value"] == pytest.approx(40.0)
        and rb["value_end_to_end"] == pytest.approx(40.0)
        and rb["reason"] is None
    )
    nb = bn.ratio_block(pt(0.0, "NOT_RUNNABLE"), pt(1.5))
    assert nb["value"] is None and "NOT_RUNNABLE" in nb["reason"]
    assert bn.job_status([{"status": "NOT_RUNNABLE"}, {"status": "RECORDED"}]) == "RECORDED"
    assert bn.job_status([{"status": "FAILED"}, {"status": "RECORDED"}]) == "FAILED"
    assert bn.job_status([{"status": "NOT_RUNNABLE"}]) == "NOT_RUNNABLE"
    assert bn.LABEL.count("produced after the B1 PERF verdict") == 1 and "no pass/fail" in bn.LABEL
    # --out outside benchmarks/generated is refused before any import of tables or numpy
    bad = subprocess.run(
        [sys.executable, str(script), "run", "--out", "/tmp/x-j1"],
        capture_output=True,
        text=True,
        cwd=REPO,
        check=False,
    )
    assert bad.returncode != 0


# -- A-10 clarification 1 (F1, F2, F4, F5, F6) ---------------------------------------------------------------
def test_perfcal_projection_first_cell_rule() -> None:
    pc = _perfcal()
    pt = _pt(pc, n=1000)
    key = ["CF-DL", "warp-cpu", "float64", ""]
    host = {
        "key": key,
        "n": 1,
        "wall": 0.1,
        "grid_mm": None,
        "n_batches": None,
        "origin": "host-record",
    }
    meas = {
        "key": key,
        "n": 500,
        "wall": 10.0,
        "grid_mm": 2.0,
        "n_batches": 20,
        "origin": "measured",
    }
    assert pc.projected_wall(pt, []) is None
    assert pc.projected_wall(pt, [host]) == pytest.approx(
        100.0
    )  # committed host record, first cell
    assert pc.projected_wall(pt, [host, meas]) == pytest.approx(20.0)  # a measured rate wins
    other = {**meas, "key": ["CF-DL", "python", "float64", ""]}
    assert pc.projected_wall(pt, [other]) is None  # a different backend is no reference
    # runnable(): no projection at all -> runs, bounded by cap and timeout alone, with the labelled note
    r = pc.runnable(pt, lambda n, b, bud: _acc(10, bud), lambda q: None, 1.0, 1.0)
    assert r["runnable"] and r["projected_s"] is None
    assert r["projection_note"] == "no projection: first cell"
    r = pc.runnable(pt, lambda n, b, bud: _acc(10, bud), lambda q: 5.0, 100.0, 100.0)
    assert r["runnable"] and r["projection_note"] is None
    assert not (REPO / "benchmarks/transport/perf_calibration.py").read_text().count("decision R")
    # the committed refs: B1 host records are origin host-record, never "measured"
    assert all(x["origin"] == "host-record" for x in pc.b1_refs())


def test_perfcal_j0_coverage_and_not_measured_seedless(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    pc = _perfcal()
    monkeypatch.setattr(
        pc, "verify_bound", lambda rec, *a: {}
    )  # binding re-verification: test_perf_calibration_smoke
    cov = {(p.workload, p.n, p.n_batches, p.grid_mm, p.backend) for p in pc.J0_COVERAGE}
    assert cov == {("CF-DL", 1000, 2, 2.0, "warp-cpu"), ("CF-DL", 1000, 10, 2.0, "warp-cpu")}
    assert all(p.runs == () for p in pc.J0_COVERAGE) and 0 not in pc.JOBS
    lines = "\n".join(pc.dry_run_lines())
    assert (
        "coverage; validate-only, outcome recorded; no seed" in lines
        and lines.count("summary not-measured") == 4
    )
    # none of them draws a seed: no runs, not in JOBS, so the ledger never lists them
    assert all(e["job"] != "J0" for e in pc.all_seeds())
    assert len({e["seed"] for e in pc.all_seeds()}) == len(pc.all_seeds())
    # not-measured entries: labelled projection from the measured python rate only; never a target
    rec = {"job": "J3", "points": [
        {"status": "RECORDED", "workload": "CF-DL", "backend": "python", "precision": "float64", "variant": "",
         "metrics": {"wall_seconds": 20.0}, "run": {"n": 1000, "n_batches": 20},
         "geometry": {"scoring_grid_mm": 2.0}}]}  # fmt: skip
    (tmp_path / "J3-attempt-1.json").write_text(json.dumps(rec))
    nm = pc.not_measured_entries(tmp_path)
    assert [(e["workload"], e["n"]) for e in nm] == [
        ("CF-DL", 10**5),
        ("CF-DL", 10**6),
        ("P3", 10**5),
        ("P3", 10**6),
    ]
    assert nm[0]["projected_wall_seconds"] == pytest.approx(2000.0) and nm[1][
        "projected_wall_seconds"
    ] == pytest.approx(20000.0)
    assert all(
        e["status"] == "NOT_MEASURED" and e["target"] is None and "seed" not in e for e in nm
    )
    assert nm[2]["projected_wall_seconds"] is None and "no projection" in nm[2]["projection_label"]
    assert "never feeds a target" in nm[0]["projection_label"]


# the signed host-run binding of summarize (A-10 clarification 2 (3)) is tested in
# tests/ionmc/test_perf_calibration_smoke.py against synthetic signed host-run records


def test_perfcal_child_wall_includes_save_for_influence() -> None:
    pc = _perfcal()
    # synthetic child result: wall 2.5 = transport 2.0 + save 0.5; the point-level metrics follow wall_seconds
    out = {"wall_seconds": 2.5, "transport_seconds": 2.0, "save_seconds": 0.5}
    assert out["wall_seconds"] >= out["transport_seconds"] + out["save_seconds"]
    runs = [{"r": 1, "seed": 1, "kind": "single", "exit_code": 0, "wall_seconds": 2.5, "transport_seconds": 2.0,
             "save_seconds": 0.5, "histories_per_second": 1e4 / 2.5, "histories_per_second_runner": 6000.0,
             "compilation_seconds": 0.0, "host_peak_mib": 1.0}]  # fmt: skip
    m = pc.point_metrics(runs, "python")
    assert (
        m["wall_seconds"] == 2.5
        and m["transport_seconds"] == 2.0
        and m["histories_per_second"] == 4000.0
    )
    assert (
        "results.save" in m["definitions"]["wall_seconds"]
        and "non-INF" in m["definitions"]["transport_seconds"]
    )
    src = (REPO / "benchmarks/transport/perf_calibration.py").read_text()
    assert "wall = transport_wall + (save_s or 0.0)" in src


def test_perfcal_git_state_is_whole_tree() -> None:
    pc = _perfcal()
    assert not hasattr(pc, "DIRTY_PATHS")
    src = (REPO / "benchmarks/transport/perf_calibration.py").read_text()
    assert '["git", "status", "--porcelain"]' in src


def test_benchnuc_every_point_is_em_only() -> None:
    bn = _load_script("bench_ion_nuclear_under_test", "benchmarks/transport/bench_ion_nuclear.py")
    for pl in bn.point_plan(1, True):
        child = {"eff_digest": "d", "thread_probe": {"threads": 1}, "threads_after": 1,
                 "warmup": {"seed": 1, "n": 20, "wall_seconds": 1.0, "compile_seconds": 0.5},
                 "repeats": [{"r": r, "seed": r, "wall_seconds": 1.0, "compilation_seconds": 0.0,
                              "transport_seconds": 1.0, "valid": True, "histories_per_second": 20.0,
                              "histories_per_second_runner": 21.0} for r in (1, 2, 3)],
                 "accuracy": {}}  # fmt: skip
        pt = bn.point_record(pl, child, {"code": 0, "host_peak_mib": 1.0}, "tid")
        assert pt["physics"]["nuclear"] is False and pt["physics"]["em_only"] is True
        assert pt["runs"][0]["transport_seconds"] == pt["runs"][0]["wall_seconds"]


# -- A-10 clarification 5 (1): the host runs the scripts from the checkout without an installed ionmc --------
_NO_IONMC_HARNESS = """
import importlib.abc, importlib.util, runpy, sys
from pathlib import Path
SRC = {src!r}
sys.path[:] = [p for p in sys.path if p != SRC]


class _NoIonmc(importlib.abc.MetaPathFinder):
    def find_spec(self, name, path, target=None):
        if name.split('.')[0] == 'ionmc' and (not sys.path or sys.path[0] != SRC):
            raise ImportError("No module named 'ionmc'")
        return None


sys.meta_path.insert(0, _NoIonmc())
script = {script!r}
sys.argv = [script] + {argv!r}
{prelude}
try:
    runpy.run_path(script, run_name='__main__')
except BaseException as exc:  # the run stops later (no cache); only the import matters here
    print('STOPPED', type(exc).__name__, exc)
import ionmc
print('IONMC_FILE', ionmc.__file__)
"""

_BENCH_PRELUDE = """
# bench_ion_nuclear loads perf_calibration by path and reuses sys.modules['perf_calibration']; stop right after
# the real driver load (the first ionmc import) instead of running the 45 s J1 smoke
_s = importlib.util.spec_from_file_location('perf_calibration', {pc!r})
_pc = importlib.util.module_from_spec(_s)
sys.modules['perf_calibration'] = _pc
_s.loader.exec_module(_pc)
_real = _pc.load_driver


def _stop():
    _real()
    print('DRIVER_LOADED')
    raise SystemExit(0)


_pc.load_driver = _stop
"""


def _host_run(
    rel: str, argv: list[str], prelude: str = "", tmp: Path | None = None
) -> subprocess.CompletedProcess[str]:
    code = _NO_IONMC_HARNESS.format(
        src=str(REPO / "src"), script=str(REPO / rel), argv=argv, prelude=prelude
    )
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    env["IONMC_CACHE_DIR"] = str(
        (tmp or REPO) / "no-cache"
    )  # absent: the run stops at the cache check, after the import
    return subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, cwd=REPO, env=env, check=False
    )


def test_host_condition_finder_reproduces_missing_ionmc(tmp_path: Path) -> None:
    """Control: without the bootstrap the finder raises exactly the host's ModuleNotFoundError-class failure."""
    code = (
        "import importlib.abc, sys\n"
        f"SRC = {str(REPO / 'src')!r}\n"
        "sys.path[:] = [p for p in sys.path if p != SRC]\n"
        "class F(importlib.abc.MetaPathFinder):\n"
        "    def find_spec(self, name, path, target=None):\n"
        "        if name.split('.')[0] == 'ionmc' and (not sys.path or sys.path[0] != SRC):\n"
        "            raise ImportError(\"No module named 'ionmc'\")\n"
        "        return None\n"
        "sys.meta_path.insert(0, F())\n"
        "try:\n    import ionmc\nexcept ImportError as e:\n    print('RAISED', e)\n"
        "sys.path.insert(0, SRC)\nimport ionmc\nprint('OK', ionmc.__file__)\n"
    )
    r = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, cwd=REPO, check=False
    )
    assert r.returncode == 0, r.stderr[-1500:]
    assert "RAISED No module named 'ionmc'" in r.stdout and f"OK {REPO / 'src'}" in r.stdout


def test_perfcal_bootstraps_src_without_installed_ionmc(tmp_path: Path) -> None:
    r = _host_run("benchmarks/transport/perf_calibration.py",
                  ["run", "--job", "J0", "--validate-only", "--out", "benchmarks/generated/clar5-bootstrap-test"],
                  tmp=tmp_path)  # fmt: skip
    assert r.returncode == 0 and "ModuleNotFoundError" not in r.stderr, r.stderr[-1500:]
    assert "No module named 'ionmc'" not in r.stderr
    assert f"IONMC_FILE {REPO / 'src'}" in r.stdout, r.stdout
    assert not (REPO / "benchmarks/generated/clar5-bootstrap-test").exists()


def test_bench_ion_nuclear_bootstraps_src_without_installed_ionmc(tmp_path: Path) -> None:
    pre = _BENCH_PRELUDE.format(pc=str(REPO / "benchmarks/transport/perf_calibration.py"))
    r = _host_run("benchmarks/transport/bench_ion_nuclear.py",
                  ["run", "--smoke", "--out", "benchmarks/generated/clar5-bootstrap-test"], prelude=pre, tmp=tmp_path)  # fmt: skip
    assert r.returncode == 0 and "No module named 'ionmc'" not in r.stderr, r.stderr[-1500:]
    assert "DRIVER_LOADED" in r.stdout and f"IONMC_FILE {REPO / 'src'}" in r.stdout, r.stdout
