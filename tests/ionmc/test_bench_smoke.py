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
    # frozen B refused by memory -> fallback list (decision R1)
    r = run(
        lambda n, b, bud: _acc(10, bud) if b == 10 else _ref(nbytes=big),
        _pt(pc, n=1000, n_batches=20),
    )
    assert r["n_batches"] == 10 and r["batches_fallback"] == 10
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
    a = pc.expected_argv("J2", 1, 0.47, j0)
    assert a == ["python", "benchmarks/transport/perf_calibration.py", "run", "--job", "J2", "--attempt", "1",
                 "--out", "benchmarks/generated/perf-calibration-1", "--cumulative-hours", "0.47", "--j0", j0]  # fmt: skip
    assert "--j0" not in pc.expected_argv("J0", 1, 0.0, None) and "--j0" in pc.expected_argv(
        "J9", 1, 1.0, j0
    )
    for job in ("J0", "J2", "J3", "J6", "J9"):
        argv = pc.expected_argv(job, 1, 0.0, j0)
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
    assert out.count("J0 validate J") == sum(len(pc.JOBS[j]) for j in pc.J0_JOBS)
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
