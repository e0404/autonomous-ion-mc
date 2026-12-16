# ruff: noqa: E501
"""A-10 job J1 (plan item (h)(4)): the campaign main configuration, nuclear OFF on both sides.

C 400 MeV/u and p 150 MeV; python 300 histories / warp-cpu 3000, an untimed warm-up of N = 20 and three
timed repeats per side (the B1 PERF protocol, one fresh child process per point). Report-only: the
warp/python ratios are produced after the B1 PERF verdict and never re-grade PERF. Record schema
``ionmc-perf-calib-1`` (job J1; statuses RECORDED, NOT_RUNNABLE, FAILED; seeds of family perfcal1,
j = 1). Module level imports nothing from ionmc, numpy or ``validation/``.

Subcommands: ``run`` (``--dry-run`` lists the points, seeds and the host argv) and ``_child`` (internal).

Not a clinical claim.
"""

from __future__ import annotations

import argparse
import dataclasses
import importlib.util
import json
import os
import statistics
import subprocess
import sys
import threading
import time
from pathlib import Path
from typing import Any

_BOOT_ENV = {
    "IONMC_CACHE_DIR": ".ionmc-cache/ionmc-data",
    "IONMC_REQUIRE_DATA": "1",
    "IONMC_SINGLE_PROCESS": "1",
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}  # byte-equal to the driver's HOST_ENV (asserted after the driver import)
ENV_BEFORE_NUMPY = False
if __name__ == "__main__":
    _root = Path(__file__).resolve().parents[2]
    _first = next((t for t in sys.argv[1:] if not t.startswith("-")), None)
    if _first in ("run", "_child"):
        for _k, _v in _BOOT_ENV.items():
            if _k == "IONMC_CACHE_DIR":
                os.environ.setdefault(_k, str(_root / _v))
            else:
                os.environ[_k] = _v
        ENV_BEFORE_NUMPY = "numpy" not in sys.modules

sys.dont_write_bytecode = True
REPO = Path(__file__).resolve().parents[2]
SELF = Path(__file__).resolve()
PERFCAL = REPO / "benchmarks" / "transport" / "perf_calibration.py"
JOB = "J1"
J = 1
SCRIPT_REL = "benchmarks/transport/bench_ion_nuclear.py"
WARM_N = 20  # B1 PERF untimed warm-up (2 batches of 10)
REPEATS = 3
SMOKE_N = {"python": 10, "warp-cpu": 20}
JOB_CAP_H = 0.5
PROJECTION_H = 0.25
BUDGET_H = 8.0
LABEL = ("calibration measurement; no target; no pass/fail; B1 report-only ratios, "
         "produced after the B1 PERF verdict; report-only; never re-grades PERF")  # fmt: skip
FOOTER = "Not a clinical claim."
CHILD_TAG = "#BENCHNUC "
# (p, species, backend, N, n_batches): the frozen J1 list of A-10 (3) (the same data as perf_calibration.JOBS[1])
POINTS: tuple[tuple[int, str, str, int, int], ...] = (
    (0, "C400", "python", 300, 6),
    (1, "C400", "warp-cpu", 3000, 60),
    (2, "P150", "python", 300, 6),
    (3, "P150", "warp-cpu", 3000, 60),
)


def _load_perfcal() -> Any:
    """``perf_calibration`` by path (record helpers, seeds); importing it touches no ionmc / numpy."""
    name = "perf_calibration"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, PERFCAL)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def host_argv(attempt: int, cumulative_hours: float, host_runs_total: int) -> list[str]:
    """The host invocation: ``perf_calibration.expected_argv("J1", ...)`` with this script (option pairs only);
    ``host_runs_total`` = the authoritative V3-009 host-run count before the job (REVIEW-467ac7ec F1) =
    ``total_runs`` of the host-runner archive inventory (A-10 clarification 4)."""
    a: list[str] = list(_load_perfcal().expected_argv(JOB, attempt, cumulative_hours, None, host_runs_total))
    a[1] = SCRIPT_REL
    return a


def point_plan(attempt: int, smoke: bool = False) -> list[dict[str, Any]]:
    pc = _load_perfcal()
    out = []
    for p, case, backend, n, nb in POINTS:
        if smoke:
            n, nb = SMOKE_N[backend], 2
        out.append({"p": p, "case": case, "backend": backend, "n": n, "n_batches": nb, "warmup_n": WARM_N,
                    "seeds": {str(r): pc.seed(J, p, r, attempt) for r in range(0, REPEATS + 1)}})  # fmt: skip
    return out


def ratio_block(warp: dict[str, Any], py: dict[str, Any]) -> dict[str, Any]:
    """Report-only median(warp) / median(python) of the runner-level and end-to-end hist/s; null with a
    reason when a side is not RECORDED."""
    for side, pt in (("warp-cpu", warp), ("python", py)):
        if pt.get("status") != "RECORDED":
            return {"value": None, "value_end_to_end": None, "reason": f"{side} side is {pt.get('status')}"}
    mw, mp = warp["metrics"], py["metrics"]
    if not mw.get("histories_per_second_runner") or not mp.get("histories_per_second_runner"):
        return {"value": None, "value_end_to_end": None, "reason": "a side has no timed repeat"}
    return {"value": mw["histories_per_second_runner"] / mp["histories_per_second_runner"],
            "value_end_to_end": mw["histories_per_second"] / mp["histories_per_second"], "reason": None,
            "definition": "median warp-cpu hist/s over median python hist/s (value: runner level, B1 PERF measure)"}  # fmt: skip


def job_status(points: list[dict[str, Any]]) -> str:
    if any(p["status"] == "FAILED" for p in points):
        return "FAILED"
    return "RECORDED" if any(p["status"] == "RECORDED" for p in points) else "NOT_RUNNABLE"


# -- child (one fresh process per point) ---------------------------------------------------------------
def build_cfg(D: Any, case: str, backend: str, n: int, n_batches: int, seed: int) -> Any:
    """Campaign main configuration (``D.build_config``), nuclear OFF; p 150 swaps in the proton pencil."""
    from ionmc.physics.projectiles import PROTON
    from ionmc.sources import PencilBeamSource

    cfg = D.build_config({"ion": "C", "e_per_u": 400.0, "thin": False, "nuclear": False, "control": "none"},
                         n, n_batches, seed, D.EVIDENCE_TABLE_ID)  # fmt: skip
    cfg = dataclasses.replace(cfg, run=dataclasses.replace(cfg.run, backend=backend))
    if case == "P150":
        cfg = dataclasses.replace(
            cfg, source=PencilBeamSource(PROTON, (0.0, 0.0, -5.0), (0.0, 0.0, 1.0), 150.0, 0.75, 3.0),
            physics=dataclasses.replace(cfg.physics, stopping_model="bethe-ionmc-v1"))  # fmt: skip
    return cfg


def child_main(spec_path: str) -> int:
    spec = json.loads(Path(spec_path).read_text())
    pc = _load_perfcal()
    D = pc.load_driver()
    probe = D.thread_probe()
    from ionmc.simulation import Simulation

    case, backend, n, nb = spec["case"], spec["backend"], spec["n"], spec["n_batches"]
    seeds = {int(k): v for k, v in spec["seeds"].items()}
    out: dict[str, Any] = {"thread_probe": probe, "repeats": []}
    try:  # a validate refusal (public contract) is NOT_RUNNABLE, never a changed case
        out["eff_digest"] = D.eff_digest(D._validate(build_cfg(D, case, backend, n, nb, seeds[1])))
    except Exception as exc:  # noqa: BLE001
        out["refusal"] = {"rule": "validate", "class": type(exc).__name__, "message": str(exc)}
        print(CHILD_TAG + json.dumps(out), flush=True)
        return 0
    t0 = time.perf_counter()
    res0 = Simulation(build_cfg(D, case, backend, spec["warmup_n"], 2, seeds[0])).run()
    out["warmup"] = {"seed": seeds[0], "n": spec["warmup_n"], "wall_seconds": time.perf_counter() - t0,
                     "compile_seconds": float(res0.timings.get("compile", 0.0))}  # fmt: skip
    for r in range(1, REPEATS + 1):
        sim = Simulation(build_cfg(D, case, backend, n, nb, seeds[r]))  # untimed
        t0 = time.perf_counter()
        res = sim.run()
        wall = time.perf_counter() - t0
        tim = dict(res.timings)
        comp = float(tim.get("compile", 0.0))
        transport = float(tim.get("transport", wall))  # timings["transport"]: runner-level rate only
        out["repeats"].append({"r": r, "seed": seeds[r], "wall_seconds": wall, "compilation_seconds": comp,
                               "transport_seconds": wall, "timings_transport_seconds": transport, "valid": bool(res.valid),
                               "histories_per_second": n / wall,
                               "histories_per_second_runner": n / (transport - comp) if transport > comp else None})  # fmt: skip
    try:
        g = res.grids[0]
        out["accuracy"] = pc.accuracy(g.dose_gy, g.dose_std_gy, g.defined_mask, n)
    except Exception as exc:  # noqa: BLE001
        out["accuracy"] = {"reason": f"not computed: {type(exc).__name__}: {exc}"}
    out["threads_after"] = pc._threads()
    print(CHILD_TAG + json.dumps(pc._finite_or_none(out)), flush=True)
    return 0


# -- parent --------------------------------------------------------------------------------------------
def measured_child(argv: list[str], log: Path, env: dict[str, str], timeout: float) -> dict[str, Any]:
    t0 = time.perf_counter()
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "ab") as fh:
        proc = subprocess.Popen(argv, cwd=REPO, env=env, stdout=fh, stderr=subprocess.STDOUT)  # noqa: S603
        timer = threading.Timer(max(timeout, 1.0), proc.kill)
        timer.start()
        _, status, ru = os.wait4(proc.pid, 0)
        timer.cancel()
    return {"code": os.waitstatus_to_exitcode(status), "wall_s": time.perf_counter() - t0,
            "host_peak_mib": ru.ru_maxrss / 1024.0}  # fmt: skip


def parse_child(log: Path) -> dict[str, Any] | None:
    lines = [ln for ln in log.read_text(errors="replace").splitlines() if ln.startswith(CHILD_TAG)]
    return json.loads(lines[-1][len(CHILD_TAG):]) if lines else None


def point_record(plan: dict[str, Any], child: dict[str, Any] | None, m: dict[str, Any], proton_tid: str | None) -> dict[str, Any]:
    pc = _load_perfcal()
    backend = plan["backend"]
    proton = plan["case"] == "P150"
    pt: dict[str, Any] = {
        "p": plan["p"], "workload": f"J1-{plan['case']}", "variant": "nuclear-off", "backend": backend,
        "precision": "float64", "label": "B1 report-only ratios; nuclear off", "status": "RECORDED", "refusal": None,
        "physics": {"nuclear": False, "stopping_model": "bethe-ionmc-v1" if proton else "bethe-ionmc-v2",
                    "nuclear_table_id": None, "nuclear_control": "none", "em_only": True,
                    "proton_table_id_resolved": proton_tid if proton else None},
        "beam": {"species": "proton" if proton else "carbon12", "energy_per_u_mev": 150.0 if proton else 400.0,
                 "sigma_lat_mm": 3.0, "sigma_e_rel": 0.005},
        "geometry": {"kind": "box", "scoring_grid_mm": "campaign main (idd 1 mm depth, fluence, lateral)", "shape": None},
        "run": {"n": plan["n"], "n_batches": plan["n_batches"], "warmup_n": plan["warmup_n"],
                "memory_budget_bytes": None, "batches_fallback": False},
        "seeds": plan["seeds"], "runs": [], "cv": {}, "metrics": None, "accuracy": None, "warmup": None,
        "eff_digest": None, "projected_s": None}  # fmt: skip
    if child is None or m["code"] != 0:
        pt["status"] = "FAILED"
        pt["refusal"] = {"rule": "execution", "class": "ChildFailure", "message": f"exit code {m['code']}; no result line"}
        return pt
    pt["eff_digest"] = child.get("eff_digest")
    pt["thread_probe"] = child.get("thread_probe")
    if child.get("refusal"):
        pt["status"] = "NOT_RUNNABLE"
        pt["refusal"] = child["refusal"]
        return pt
    if (child.get("thread_probe") or {}).get("threads") != 1:
        pt["status"] = "FAILED"
        pt["refusal"] = {"rule": "thread-probe", "class": "ThreadProbe", "message": f"threads = {(child.get('thread_probe') or {}).get('threads')} (expected 1)"}
        return pt
    pt["warmup"] = child["warmup"]
    runs = [{"r": x["r"], "seed": x["seed"], "kind": "timed", "cache_state": "warm", "exit_code": 0,
             "process_wall_seconds": None, "wall_seconds": x["wall_seconds"],
             "histories_per_second": x["histories_per_second"],
             "histories_per_second_runner": x["histories_per_second_runner"],
             "compilation_seconds": x["compilation_seconds"], "transport_seconds": x["transport_seconds"],  # = wall (no save at J1)
             "valid": x["valid"], "host_peak_mib": m["host_peak_mib"], "threads": child.get("threads_after"),
             "kernel": None} for x in child["repeats"]]  # fmt: skip
    pt["runs"] = runs
    pt["cv"] = pc.cv_block(runs)
    met = pc.point_metrics(runs, backend)
    reason = "warm-up in process (B1 protocol)"
    met["null_reasons"].update({"cold_start_seconds": reason, "compilation_seconds": reason})
    met["compilation_seconds_warmup"] = child["warmup"]["compile_seconds"]
    pt["metrics"] = met
    pt["accuracy"] = child.get("accuracy")
    if not all(x["valid"] for x in child["repeats"]):
        pt["status"] = "FAILED"
        pt["refusal"] = {"rule": "result", "class": "InvalidResult", "message": "a repeat reported valid = false"}
    return pt


def dry_run_lines(attempt: int, cumulative_hours: float, smoke: bool,
                  host_runs_total: int | None = None) -> list[str]:  # fmt: skip
    lines = [f"J1 bench_ion_nuclear: nuclear OFF both sides; warm-up N = {WARM_N} + {REPEATS} timed repeats per point",
             f"label: {LABEL}"]  # fmt: skip
    for pl in point_plan(attempt, smoke):
        seeds = " ".join(f"r{r}={s}" for r, s in pl["seeds"].items())
        lines.append(f"J1 p{pl['p']} {pl['case']} {pl['backend']} N={pl['n']} n_batches={pl['n_batches']} seeds: {seeds}")
    argv = host_argv(attempt, cumulative_hours, host_runs_total if host_runs_total is not None else 0)
    if host_runs_total is None:  # the orchestrator supplies N from list_host_run_records
        argv[argv.index("--host-runs-total") + 1] = "<N>"
    lines.append("host argv: " + " ".join(argv))
    if not os.environ.get(_load_perfcal().ARCHIVE_ENV):
        lines.append(f"{_load_perfcal().NOT_HOST_NOTE} ({_load_perfcal().ARCHIVE_ENV} unset; archive checks skipped)")
    lines.append(FOOTER)
    return lines


def run_job(args: argparse.Namespace) -> int:
    pc = _load_perfcal()
    if args.job != JOB:
        raise SystemExit("refused: this script runs job J1 only")
    out = Path(args.out).resolve()
    if args.budget_hours > BUDGET_H:
        raise SystemExit(f"refused: --budget-hours above {BUDGET_H}")
    if args.dry_run:
        print("\n".join(dry_run_lines(args.attempt, args.cumulative_hours, args.smoke, args.host_runs_total)))
        return 0
    if out != pc.GEN_ROOT and pc.GEN_ROOT not in out.parents:
        raise SystemExit(f"refused: --out must be under {pc.GEN_ROOT}")
    rec_path = out / pc.record_name(JOB, args.attempt)
    if rec_path.exists():
        raise SystemExit(f"refused: {rec_path} exists (write-once)")
    if args.cumulative_hours + PROJECTION_H > args.budget_hours:
        print("refused: the cumulative step budget cannot take J1", file=sys.stderr)
        return 3
    derived_h: float | None = None
    seen: list[str] | None = None
    pre: dict[str, Any] | None = None
    if args.smoke:
        sha, dirty = pc.git_state()
        tree = pc.src_tree()
    else:
        sha, dirty = pc.git_state()
        if dirty or len(sha) != 40:
            raise SystemExit("refused: the working tree is dirty or HEAD is not a 40-hex commit")
        bad = [k for k in _BOOT_ENV if k != "IONMC_CACHE_DIR" and os.environ.get(k) != "1"]
        if bad or not ENV_BEFORE_NUMPY:
            raise SystemExit(f"refused: host environment not frozen before numpy: {bad}")
        tree = pc.src_tree()
        # REVIEW-6ca2893f F2: the cumulative hours are derived from the signed durations of the bound records
        # REVIEW-b9828aea F2: attempt rule, no unbound signed time; REVIEW-467ac7ec F1: exact materialized inventory
        # A-10 clarification 4: the host-runner-signed archive inventory first (= the materialized records)
        pre = pc.host_preflight(JOB, args.attempt, pc.RESULTS, host_runs_total=args.host_runs_total,
                                inventory_path=os.environ.get(pc.ARCHIVE_ENV))  # fmt: skip
        seen = pre["host_run_ids_seen"]
        derived_h = pc.check_cumulative(args.cumulative_hours, pc.RESULTS)
        if not pre["not_runnable_reason"] and derived_h + PROJECTION_H > args.budget_hours:
            print("refused: the derived cumulative step budget cannot take J1", file=sys.stderr)
            return 3
    mtree = pc.measurement_tree("HEAD")
    if not args.smoke:  # A-10 clarification 2 (1): one measurement tree across the step
        pc.check_prior_trees(pc.RESULTS, mtree)
    D = pc.load_driver()
    cache = os.environ.get("IONMC_CACHE_DIR", str(REPO / _BOOT_ENV["IONMC_CACHE_DIR"]))
    try:
        proton_tid: str | None = pc.proton_table_id(cache)
        proton_note = None
    except Exception as exc:  # noqa: BLE001
        proton_tid, proton_note = None, f"unresolved (nuclear off; not needed): {type(exc).__name__}: {exc}"
    work = out / "J1-work"
    t_job = time.perf_counter()
    points = []
    nr_reason = pre["not_runnable_reason"] if pre else None  # an incomplete archived run: nothing is measured
    plan = [] if nr_reason else point_plan(args.attempt, args.smoke)
    for pl in plan:
        sd = work / f"p{pl['p']}"
        sd.mkdir(parents=True, exist_ok=True)
        spec_path = sd / "spec.json"
        spec_path.write_text(json.dumps({**pl, "workdir": str(sd)}))
        remaining = JOB_CAP_H * 3600 - (time.perf_counter() - t_job)
        m = measured_child([sys.executable, str(SELF), "_child", "--spec", str(spec_path)], sd / "child.log", dict(os.environ), remaining)
        child = parse_child(sd / "child.log") if (sd / "child.log").exists() else None
        points.append(point_record(pl, child, m, proton_tid))
        pc.write_partial(out / "J1.partial.json", {"job": JOB, "points": points})
    byp = {p["p"]: p for p in points}
    ins = [SELF, PERFCAL]
    rec = {"schema": pc.SCHEMA, "step": pc.STEP, "amendment": "A-10", "job": JOB, "attempt": args.attempt,
           "label": LABEL, "report_only": True, "smoke": bool(args.smoke), "status": "NOT_RUNNABLE" if nr_reason else job_status(points),
           "code_sha": sha, "dirty": dirty, "src_ionmc_tree": tree, "scripts_tree_sha256": mtree["scripts_tree_sha256"],
           "j0_path": None, "provenance": "git",
           "table_id": D.EVIDENCE_TABLE_ID, "proton_table_id": proton_tid, "proton_table_id_note": proton_note,
           "hardware": pc.hardware(), "versions": pc.versions(), "host_env": D.observed_host_env(),
           "host_env_before_numpy": ENV_BEFORE_NUMPY, "thread_probe": points[0].get("thread_probe") if points else None,
           "cpu_workers": 1, "device": "cpu", "argv": list(sys.argv),
           "inputs": [{"path": str(p.relative_to(REPO)), "sha256": pc.sha256_file(p)} for p in ins],
           "cumulative_hours_in": args.cumulative_hours, "budget_hours": args.budget_hours, "job_cap_h": JOB_CAP_H,
           "cumulative_hours_supplied": args.cumulative_hours, "cumulative_hours_derived": derived_h,
           "host_runs_total": args.host_runs_total, "host_run_ids_seen": seen,
           **pc.archive_result_fields(pre), "not_runnable_reason": nr_reason,
           "projection_h": PROJECTION_H, "job_wall_seconds": time.perf_counter() - t_job,
           "seeds": [{"p": pl["p"], "r": int(r), "attempt": args.attempt, "seed": s, "status": "consumed"} for pl in plan for r, s in pl["seeds"].items()],
           "points": points, "nuclear_off_ratio_c400": ratio_block(byp[1], byp[0]) if byp else None,
           "proton_ratio_p150": ratio_block(byp[3], byp[2]) if byp else None, "footer": FOOTER}  # fmt: skip
    pc.write_once(rec_path, rec)
    pc.write_partial(out / "J1.partial.json", {"job": JOB, "status": "final record written", "record": rec_path.name})
    print(f"{rec_path}: {rec['status']}")
    return 0


def main(argv: list[str] | None = None) -> int:
    # The host runs this from the checkout snapshot without an installed ``ionmc``: ``src`` first on sys.path
    # (as ``perf_calibration.bootstrap_src``, v3009_b1.main; A-10 clarification 5).
    src = str(REPO / "src")
    if src in sys.path:
        sys.path.remove(src)
    sys.path.insert(0, src)
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0] if __doc__ else "")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--job", default=JOB)
    r.add_argument("--attempt", type=int, choices=(1, 2), default=1)
    r.add_argument("--out", default="benchmarks/generated/perf-calibration-1")
    r.add_argument("--cumulative-hours", type=float, default=0.0)
    r.add_argument("--host-runs-total", type=int, default=None,
                   help="required on the host: the authoritative V3-009 host-run count before this job (REVIEW-467ac7ec F1)")
    r.add_argument("--budget-hours", type=float, default=BUDGET_H)
    r.add_argument("--dry-run", action="store_true")
    r.add_argument("--smoke", action="store_true", help="sandbox smoke only: python 10 / warp-cpu 20 histories, not a measurement")
    c = sub.add_parser("_child")
    c.add_argument("--spec", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "_child":
        return child_main(a.spec)
    a.out = str(a.out if Path(a.out).is_absolute() else REPO / a.out)
    return run_job(a)


if __name__ == "__main__":
    raise SystemExit(main())
