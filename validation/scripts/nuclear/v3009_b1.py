"""V3-009 B1 host qualification driver (plan A-8 rows PAR-HIST, PAR-STAT, PERF, PAR-FN; clarification 1).

Host subcommands (``par-fn-record``, ``par-hist``, ``par-stat``, ``perf``) run through
``run_host_validation`` and write exactly one self-contained JSON record under
``validation/generated/v3009b1/<row>/``; the sandbox subcommands ``ledger``, ``bind``,
``par-stat-grade``, ``perf-grade`` and ``summary`` work on the committed records under
``validation/results/nuclear/v3-009/b1/``.  Warp is reached only through
``warp_ion_nuclear.run_qualification`` (CAP-B1).  ``v3009_driver.py`` is imported READ-ONLY (the A-7
digests hash it); the shared strict comparison is ``v3009_b1_parity.py``.  No ``src/ionmc`` change.
Not a clinical claim.
"""

from __future__ import annotations

import argparse
import dataclasses
import hashlib
import importlib.util
import json
import math
import os
import statistics
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

HOST_CMDS = frozenset({"par-fn-record", "par-hist", "par-stat", "perf"})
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
    _root = Path(__file__).resolve().parents[3]
    os.environ["IONMC_CACHE_DIR"] = str(_root / _BOOT_ENV["IONMC_CACHE_DIR"])
    os.environ["IONMC_REQUIRE_DATA"] = "1"
    _first = next((t for t in sys.argv[1:] if not t.startswith("-")), None)
    if _first in HOST_CMDS or _first == "cold-compile":
        for _k, _v in _BOOT_ENV.items():
            os.environ[_k] = os.environ[_k] if _k == "IONMC_CACHE_DIR" else _v
        ENV_BEFORE_NUMPY = "numpy" not in sys.modules

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
B1_REL = "validation/results/nuclear/v3-009/b1"
B1_DIR = ROOT / B1_REL
LEDGER_B1 = B1_DIR / "seed-ledger-b1.json"
SELF_REL = "validation/scripts/nuclear/v3009_b1.py"
GEN_REL = "validation/generated/v3009b1"
FOOTER = "Not a clinical claim."
SCHEMA = "v3009-b1-1"
BASE = 20900000
ROWS = (14, 15, 16, 17, 18)
ROWS_B = (19, 20)  # A-9 PAR-STAT-B (19 python, 20 warp + control); the ledger header lists ``ROWS`` only
PC = {"he150": ("He", 150.0, 1), "c250": ("C", 250.0, 2), "o300": ("O", 300.0, 3)}
PERF_CASES = {"he220": ("He", 220.0, 1), "c400": ("C", 400.0, 2), "o400": ("O", 400.0, 3)}
CONTROL = "sigma_r_x1p10"
ROW_FILES = {14: "par-hist-", 15: "par-stat-", 16: "par-stat-", 17: "perf-", 18: "par-fn-",
             19: "par-stat-b-", 20: "par-stat-b-"}  # fmt: skip
PAR_HIST_N, PAR_HIST_B = 200, 10
PAR_STAT_N = {"python": 3000, "warp": 30000}
PAR_STAT_B_N = {"python": 12000, "warp": 30000}  # A-9: PAR-STAT-B (Python 240 batches of 50, B = 10 x 1200)
PAR_STAT_MEMORY_BUDGET = 2**33  # B1 clarification 3 addendum: PAR-STAT configurations only
PAR_STAT_B = 10  # super-batches of the T12 rule (internal batches: ``batches_for``)
PERF_N = {"python": 300, "warp": 3000}
PERF_WARM_N = 20
REBUILD_N = 100  # grader digest rebuild: 2 batches of 50 (clarification 3 addendum 2)
PERF_REPEATS = 3
PERF_RATIO_MIN, PERF_RATE_MIN = 10.0, 20.0
CAMPAIGN2_PYTHON_H = 11.56
CAP_HOURS = 6.0
MAX_ATTEMPT = 3


def load_driver() -> Any:
    """``v3009_driver.py`` imported READ-ONLY by path (never edited, never copied)."""
    if "v3009_driver" in sys.modules:
        return sys.modules["v3009_driver"]
    spec = importlib.util.spec_from_file_location("v3009_driver", HERE / "v3009_driver.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_driver"] = mod
    spec.loader.exec_module(mod)
    return mod


def load_parity() -> Any:
    if "v3009_b1_parity" in sys.modules:
        return sys.modules["v3009_b1_parity"]
    spec = importlib.util.spec_from_file_location("v3009_b1_parity", HERE / "v3009_b1_parity.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_b1_parity"] = mod
    spec.loader.exec_module(mod)
    return mod


D = load_driver()
assert D.HOST_ENV == _BOOT_ENV, "the bootstrap environment differs from the driver's HOST_ENV"


def _finite_or_none(x: Any) -> Any:
    """Strict-JSON preparation: every float NaN / +-inf (also numpy floats) becomes ``None``."""
    if isinstance(x, dict):
        return {k: _finite_or_none(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_finite_or_none(v) for v in x]
    if hasattr(x, "tolist") and not isinstance(x, (str, bytes)):  # numpy arrays and scalars (no numpy import here)
        return _finite_or_none(x.tolist())
    if isinstance(x, float) and not math.isfinite(x):
        return None
    return x


def dumps(obj: Any) -> str:
    """Strict JSON (no bare NaN / Infinity tokens): readers rebuild arrays with ``dtype=float``."""
    return json.dumps(_finite_or_none(obj), indent=1, sort_keys=True, default=str, allow_nan=False) + "\n"


def _strict_token_count(text: str) -> int:
    """Number of bare ``NaN`` / ``Infinity`` / ``-Infinity`` tokens (0 for strict JSON)."""
    n = 0

    def hook(_: str) -> Any:
        nonlocal n
        n += 1
        return None

    json.loads(text, parse_constant=hook)
    return n


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


# -- seeds and the ledger ---------------------------------------------------------------------
def seed_of(row: int, k: int) -> int:
    assert (row in ROWS or row in ROWS_B) and 0 <= k <= 99
    return int(D.evidence_seed(row, k))


def k_par_hist(i: int, attempt: int) -> int:
    return 10 * (i - 1) + attempt


def k_par_fn(i: int, attempt: int) -> int:
    return 10 * (i - 1) + attempt


def k_par_stat(side: str, attempt: int, control: bool = False) -> int:
    return (90 if control else 10) + attempt


def k_perf(i: int, attempt: int, r: int) -> int:
    """Clarification 1 (1): the untimed warm-up (r = 0) of EVERY attempt is ``10 (i - 1)``; the timed
    repeats r = 1..3 of attempt A use ``10 (i - 1) + 3 (A - 1) + r``."""
    return 10 * (i - 1) if r == 0 else 10 * (i - 1) + 3 * (attempt - 1) + r


def planned_entries(attempt: int) -> list[dict[str, Any]]:
    def e(row: int, k: int, use: str, case: str | None, side: str, repeat: int | None,
          control: str | None = None) -> dict[str, Any]:  # fmt: skip
        return {"seed": seed_of(row, k), "r": row, "k": k, "row_use": use, "case": case,
                "side": side, "attempt": attempt, "repeat": repeat, "control": control,
                "purpose": "B1 engineering (non-evidence)", "status": "planned",
                "run_id": None, "record_sha256": None}  # fmt: skip

    out: list[dict[str, Any]] = []
    for case, (_, _, i) in PC.items():
        out.append(e(14, k_par_hist(i, attempt), "PAR-HIST", case, "python+warp", None))
    out.append(e(15, k_par_stat("python", attempt), "PAR-STAT", "c250", "python", None))
    out.append(e(16, k_par_stat("warp", attempt), "PAR-STAT", "c250", "warp", None))
    out.append(e(16, k_par_stat("warp", attempt, True), "PAR-STAT", "c250", "warp", None, CONTROL))
    for case, (_, _, i) in PERF_CASES.items():
        for r in range(0 if attempt == 1 else 1, PERF_REPEATS + 1):
            out.append(e(17, k_perf(i, attempt, r), "PERF", case, "python+warp", r))
    for case, (_, _, i) in PC.items():
        out.append(e(18, k_par_fn(i, attempt), "PAR-FN", case, "warp-twins", None))
    return out


def planned_entries_b(attempt: int) -> list[dict[str, Any]]:
    """A-9 PAR-STAT-B (i = 2, C 250): rows 19 (Python) and 20 (warp, control at k = 90 + attempt)."""

    def e(row: int, k: int, side: str, control: str | None = None) -> dict[str, Any]:
        return {"seed": seed_of(row, k), "r": row, "k": k, "row_use": "PAR-STAT-B", "case": "c250",
                "side": side, "attempt": attempt, "repeat": None, "control": control,
                "purpose": "B1 engineering (non-evidence)", "status": "planned",
                "run_id": None, "record_sha256": None}  # fmt: skip

    return [e(19, k_par_stat("python", attempt), "python"),
            e(20, k_par_stat("warp", attempt), "warp"),
            e(20, k_par_stat("warp", attempt, True), "warp", CONTROL)]  # fmt: skip


def ledger_doc(existing: dict[str, Any] | None = None, attempt: int = 1,
               root: Path | None = None) -> dict[str, Any]:  # fmt: skip
    """Appends the planned entries of ``attempt`` (idempotent).  Attempt A > 1 only when the committed
    records show a FAIL of attempt A - 1 for at least one row."""
    root = B1_DIR if root is None else root
    if not 1 <= attempt <= MAX_ATTEMPT:
        raise SystemExit(f"refused: attempt {attempt} is outside 1..{MAX_ATTEMPT}")
    if attempt > 1 and not any(attempt_failed(r, attempt - 1, root) for r in ROWS):
        raise SystemExit(f"refused: no committed attempt-{attempt - 1} FAIL record of any row; "
                         f"attempt {attempt} seeds are not planned")  # fmt: skip
    entries = list(existing["entries"]) if existing else []
    have = {(x["seed"], x["attempt"]) for x in entries}
    for x in [*planned_entries(attempt), *(planned_entries_b(attempt) if attempt == 1 else [])]:
        if (x["seed"], x["attempt"]) not in have:
            entries.append(x)
    return {"schema": 1, "family": "frag9", "base": BASE, "rows": [*ROWS, *ROWS_B], "entries": entries}


def cmd_ledger(attempt: int = 1) -> int:
    ex = json.loads(LEDGER_B1.read_text()) if LEDGER_B1.is_file() else None
    B1_DIR.mkdir(parents=True, exist_ok=True)
    LEDGER_B1.write_text(dumps(ledger_doc(ex, attempt)))
    print(f"wrote {B1_REL}/seed-ledger-b1.json (attempt {attempt})")
    return 0


def require_planned(row: int, attempt: int, seeds: list[int]) -> None:
    """Every seed a host command is about to use must be a planned entry of the committed ledger (the
    untimed PERF warm-up seed is shared by all attempts: any attempt's entry counts)."""
    if not LEDGER_B1.is_file():
        raise SystemExit("refused: no committed B1 seed ledger")
    ents = json.loads(LEDGER_B1.read_text())["entries"]
    for sd in seeds:
        ok = any(x["seed"] == sd and x["r"] == row and (x["attempt"] == attempt or x.get("repeat") == 0)
                 for x in ents)  # fmt: skip
        if not ok:
            raise SystemExit(f"refused: seed {sd} is not a planned ledger entry of row {row} attempt "
                             f"{attempt} (run `ledger --attempt {attempt}` after the committed FAIL)")  # fmt: skip


# -- argv, attempt gate ------------------------------------------------------------------------
def expected_argv_b1(entry: dict[str, Any]) -> list[str]:
    """The canonical host invocation signed in the host-run record."""
    cmd, a = entry["cmd"], str(entry["attempt"])
    base = [D.HOST_PYTHON, SELF_REL, cmd]
    if cmd == "par-fn-record":
        return [*base, "--attempt", a]
    if cmd == "par-hist":
        return [*base, "--case", entry["case"], "--attempt", a]
    if cmd == "par-stat":
        tail = ["--control", CONTROL] if entry.get("control") else []
        if entry.get("variant") == "b":
            tail = ["--variant", "b", *tail]
        return [*base, "--side", entry["side"], "--attempt", a, *tail]
    if cmd == "perf":
        return [*base, "--side", entry["side"], "--case", entry["case"], "--attempt", a]
    raise SystemExit(f"refused: {cmd!r} is not a host subcommand")


def src_tree(rev: str = "HEAD") -> str:
    r = subprocess.run(["git", "rev-parse", f"{rev}:src/ionmc"], cwd=ROOT, capture_output=True,
                       text=True, check=False)  # fmt: skip
    return r.stdout.strip()


def _records_of(row: int, attempt: int, root: Path) -> list[dict[str, Any]]:
    recs = [json.loads(f.read_text()) for f in sorted(root.glob(f"{ROW_FILES[row]}*attempt-{attempt}.json"))
            if not f.name.endswith("grade-attempt-" + str(attempt) + ".json")]  # fmt: skip
    return [r for r in recs if r.get("row", row) == row]  # rows 15/16 share the par-stat- prefix


GRADE_FILES = {15: "par-stat-grade-attempt-{a}.json", 16: "par-stat-grade-attempt-{a}.json",
               17: "perf-grade-attempt-{a}.json", 19: "par-stat-b-grade-attempt-{a}.json",
               20: "par-stat-b-grade-attempt-{a}.json"}  # fmt: skip


def attempt_failed(row: int, attempt: int, root: Path) -> bool:
    """FAIL of ``row`` at ``attempt``: rows 15/16/17 carry verdict RECORDED in the host records, the
    PASS/FAIL is in the committed grade record; rows 14 and 18 carry it in the host record."""
    if row in GRADE_FILES:
        g = root / GRADE_FILES[row].format(a=attempt)
        return g.is_file() and json.loads(g.read_text()).get("verdict") == "FAIL"
    return any(r.get("verdict") == "FAIL" for r in _records_of(row, attempt, root))


def require_attempt(row: int, attempt: int, root: Path | None = None) -> None:
    """Rule (d), per ROW (clarification 1, point 3)."""
    root = B1_DIR if root is None else root
    if row not in ROW_FILES:
        raise SystemExit(f"refused: row {row} is not a B1 row")
    if attempt < 1:
        raise SystemExit("refused: attempt must be >= 1")
    if attempt > MAX_ATTEMPT:
        raise SystemExit(f"STOP (4th failure): row {row} has no further attempt")
    if attempt == 1:
        if _records_of(row, 1, root):
            raise SystemExit(f"refused: row {row} already has an attempt-1 record")
        return
    prev = _records_of(row, attempt - 1, root)
    if not prev or not attempt_failed(row, attempt - 1, root):
        raise SystemExit(f"refused: attempt {attempt} of row {row} needs a committed attempt-{attempt - 1} FAIL record")
    fix = root / f"attempt-record-row{row}-attempt-{attempt}.json"
    if not fix.is_file():
        raise SystemExit(f"refused: no committed attempt record {fix.name} naming the src change and its cause")
    doc = json.loads(fix.read_text())
    if not (doc.get("src_change") and doc.get("cause")):
        raise SystemExit(f"refused: {fix.name} must name src_change and cause")
    if any(r.get("src_ionmc_tree") == src_tree() for r in prev):
        raise SystemExit("refused: src/ionmc is unchanged since the failed attempt (no re-run on an unchanged tree)")
    if _records_of(row, attempt, root):
        raise SystemExit(f"refused: row {row} already has an attempt-{attempt} record")


# -- common record ---------------------------------------------------------------------------
def hardware() -> dict[str, Any]:
    import platform

    model = ""
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                model = line.split(":", 1)[1].strip()
                break
    except OSError:
        pass
    return {"cpu_model": model, "logical_cpus": os.cpu_count(), "machine": platform.machine(),
            "platform": platform.platform(), "libc": " ".join(platform.libc_ver())}  # fmt: skip


def versions() -> dict[str, str]:
    import numpy as np
    import warp as wp

    return {"python": sys.version.split()[0], "numpy": np.__version__, "warp": wp.config.version}


def host_gate() -> tuple[str, str]:
    """Clean-tree, single-process and thread gates of every host command (clarification 1, point 2)."""
    sha, dirty = D.git_state()
    if dirty or len(sha) != 40 or any(c not in "0123456789abcdef" for c in sha):
        raise SystemExit("refused: the working tree is dirty or HEAD is not a 40-hex commit")
    obs = D.observed_host_env()
    thread_vars = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")
    if os.environ.get("IONMC_SINGLE_PROCESS") != "1" or any(obs.get(k) != "1" for k in thread_vars):
        raise SystemExit("refused: IONMC_SINGLE_PROCESS=1 and every thread limit = 1 are required")
    if not ENV_BEFORE_NUMPY:
        raise SystemExit("refused: the host environment was not applied before numpy")
    return sha, src_tree()


def common(cmd: str, row: int, sha: str, tree: str, attempt: int, **kw: Any) -> dict[str, Any]:
    probe = D.thread_probe()
    return {"schema": SCHEMA, "row": row, "cmd": cmd, "attempt": attempt, "code_sha": sha,
            "dirty": False, "src_ionmc_tree": tree, "table_id": D.EVIDENCE_TABLE_ID,
            "host_env": D.observed_host_env(), "host_env_before_numpy": ENV_BEFORE_NUMPY,
            "thread_probe": probe, "versions": versions(), "hardware": hardware(),
            "precision": "float64", "device": "cpu", "cpu_workers": 1,
            "backend_qualification": "b1-unqualified", "footer": FOOTER, **kw}  # fmt: skip


def write_record(row: int, stem: str, rec: dict[str, Any]) -> Path:
    out = ROOT / GEN_REL / str(row) / f"{stem}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists():
        raise SystemExit(f"refused: {out} already exists")
    out.write_text(dumps(rec))
    return out


def batches_for(n: int) -> int:
    """B1 clarification 3: PERF / PAR-STAT runs use the campaign-2 convention ``N / 50`` (LS2 quantum floor);
    only the N = 20 configurations (warm-up, cold compile; validate needs >= 2 batches) use 2 batches of
    10.  The grader digest rebuild uses ``REBUILD_N`` = 100 (2 batches of 50: the effective-configuration
    digest depends on the histories per batch, addendum 2).  PAR-HIST (200 / 10) and
    PAR-FN (<= 50 per batch, 10 batches) keep their own counts."""
    return 2 if n == PERF_WARM_N else int(D.campaign2_batches(n))


def make_eff(case: tuple[str, float, int], n: int, n_batches: int, seed: int, *, control: str = "none",
             diag: bool = False, trace: int = 0, memory_budget: int | None = None) -> Any:  # fmt: skip
    """``validate(build_config(...))`` of the campaign main geometry (backend python); diagnostics
    on request."""
    from ionmc import config as cfg

    c = D.build_config({"ion": case[0], "e_per_u": case[1], "thin": False, "nuclear": True,
                        "control": control}, n, n_batches, seed, D.EVIDENCE_TABLE_ID,
                       D.EVIDENCE_PHYSICS_EXTRA)  # fmt: skip
    if memory_budget is not None:  # PAR-STAT only: the per-batch accumulators of the super-batches
        c = dataclasses.replace(c, run=dataclasses.replace(c.run, memory_budget_bytes=memory_budget))
    if diag:
        c = dataclasses.replace(c, diagnostics=cfg.DiagnosticsOptions(
            track_end_positions=True, escape_records=True, trace_histories=trace))  # fmt: skip
    return D._validate(c)


# -- measurement kernels (injected eff builders: testable on the synthetic world) ---------------
def measure_par_hist(eff_diag: Any, eff_plain: Any, n: int) -> dict[str, Any]:
    """Row 14, one case: P (python, diag on), Wd (warp, diag on), W0 (warp, diag off)."""
    P = load_parity()
    cp = P.capture(eff_diag, n, backend="python")
    cw = P.capture(eff_diag, n, backend="warp")
    c0 = P.capture(eff_plain, n, backend="warp")
    v_pd = P.compare_par_hist(cp, cw)
    v_p0 = P.compare_par_hist(cp, c0, traces=False)
    wd0 = {"edep": all(P.bitwise(a, b) for a, b in zip(cw["part"].edep, c0["part"].edep, strict=True)),
           "counter_rows": bool((cw["counter_rows"] == c0["counter_rows"]).all())}  # fmt: skip
    return {
        "n": n, "events": len(cp["events"]), "python_vs_warp_diag_on": v_pd,
        "python_vs_warp_diag_off": v_p0, "warp_diag_on_vs_off_bitwise": wd0,
        "wall_python_s": cp["seconds"], "wall_warp_diag_on_s": cw["seconds"],
        "wall_warp_diag_off_s": c0["seconds"], "compile_s": cw["part"].meta["compile_s"],
        "rounds": len(cw["part"].meta["rounds"]), "pass": bool(v_pd["pass"] and v_p0["pass"]),
    }  # fmt: skip


def measure_par_stat(eff: Any, side: str, z_p: int, n: int, n_batches: int) -> dict[str, Any]:
    P = load_parity()
    cap = P.capture(eff, n, backend="python" if side == "python" else "warp")
    res = D._finish(eff, [cap["part"]])
    acct = D._accounting(res)
    assert acct is not None
    return {
        "n": n, "n_batches": n_batches, "super_batch_size": n // load_parity().N_SUPER,
        "memory_budget_bytes": int(eff.run.memory_budget_bytes), "seconds": cap["seconds"],
        "observables": P.par_stat_observables(res, z_p, n, n_batches),
        "cons5": acct["cons5"], "cons2": P.cons2_per_history(cap["tally_rows"], cap["col_nt"]),
        "counters": cap["counters"], "n_events": len(cap["events"]),
    }  # fmt: skip


def thread_count() -> int:
    try:
        for line in Path("/proc/self/status").read_text().splitlines():
            if line.startswith("Threads:"):
                return int(line.split()[1])
    except OSError:
        pass
    return -1


def measure_perf(side: str, make: Any, seeds: dict[int, int], n: int, warm_n: int,
                 sim_run: Any = None) -> dict[str, Any]:  # fmt: skip
    """Row 17, one (side, case): untimed warm-up (r = 0), timed repeats r = 1..3.  ``make(n, seed)``
    builds the validated eff (untimed).  The timed call is the runner call only."""
    from ionmc.transport import reference as ref
    from ionmc.transport import warp_ion_nuclear as WN

    def run(eff: Any, nn: int) -> Any:
        return ref._Reference(eff).run_range(0, nn) if side == "python" else WN.run_qualification(eff, 0, nn)

    eff0 = make(warm_n, seeds[0])
    t0 = time.perf_counter()
    part0 = run(eff0, warm_n)
    warm_s = time.perf_counter() - t0
    out: dict[str, Any] = {"warmup_s": warm_s, "threads_after_warmup": thread_count(), "repeats": []}
    if side == "warp":
        out["compile_s"] = part0.meta["compile_s"]
    for r in range(1, PERF_REPEATS + 1):
        eff = make(n, seeds[r])
        t0 = time.perf_counter()
        run(eff, n)
        wall = time.perf_counter() - t0
        out["repeats"].append({"r": r, "seed": seeds[r], "wall_s": wall, "hist_s": n / wall})
    out["median_hist_s"] = statistics.median(x["hist_s"] for x in out["repeats"])
    out["process_threads_report_only"] = {"after_warmup": out["threads_after_warmup"], "after_last": thread_count()}
    if side == "warp":  # report-only 3 x 300 overhead check on the timed seeds, histories [0, 300)
        ov = []
        for r in range(1, PERF_REPEATS + 1):
            eff = make(300, seeds[r])
            t0 = time.perf_counter()
            WN.run_qualification(eff, 0, 300)
            ov.append({"r": r, "wall_s": time.perf_counter() - t0})
        out["overhead_3x300_report_only"] = ov
    elif sim_run is not None:
        out["sim_run_wall_s_report_only"] = sim_run()
    return out


def par_fn_records(attempt: int, make: dict[str, Any]) -> dict[str, Any]:
    return load_parity().par_fn_ladder(make)  # type: ignore[no-any-return]


# -- host commands -------------------------------------------------------------------------------
def host_par_fn(attempt: int) -> int:
    sha, tree = host_gate()
    require_attempt(18, attempt)
    require_planned(18, attempt, [seed_of(18, k_par_fn(i, attempt)) for _, _, i in PC.values()])
    t0 = time.perf_counter()
    seeds = {c: seed_of(18, k_par_fn(PC[c][2], attempt)) for c in PC}
    body = par_fn_records(attempt, {c: (lambda n, c=c: make_eff(PC[c], n, 10, seeds[c])) for c in PC})
    cases = {c: make_eff(PC[c], body["n_rec"], 10, seeds[c]) for c in PC}
    rec = common("par-fn-record", 18, sha, tree, attempt, seeds=seeds, n=body["n_rec"], n_batches=10,
                 eff_digest={c: D.eff_digest(e) for c, e in cases.items()}, wall_s=time.perf_counter() - t0,
                 verdict="PASS" if body["pass"] else "FAIL", **body)  # fmt: skip
    print(write_record(18, f"par-fn-attempt-{attempt}", rec), rec["verdict"])
    return 0  # a scientific FAIL is a successfully written record (verdict in the JSON), exit 0


def host_par_hist(case: str, attempt: int) -> int:
    sha, tree = host_gate()
    require_attempt(14, attempt)
    seed = seed_of(14, k_par_hist(PC[case][2], attempt))
    require_planned(14, attempt, [seed])
    t0 = time.perf_counter()
    ed = make_eff(PC[case], PAR_HIST_N, PAR_HIST_B, seed, diag=True, trace=PAR_HIST_N)
    ep = make_eff(PC[case], PAR_HIST_N, PAR_HIST_B, seed)
    body = measure_par_hist(ed, ep, PAR_HIST_N)
    rec = common("par-hist", 14, sha, tree, attempt, case=case, seeds=[seed], n_batches=PAR_HIST_B,
                 eff_digest=D.eff_digest(ed), wall_s=time.perf_counter() - t0,
                 verdict="PASS" if body["pass"] else "FAIL", **body)  # fmt: skip
    print(write_record(14, f"par-hist-{case}-attempt-{attempt}", rec), rec["verdict"])
    return 0  # a scientific FAIL is a successfully written record (verdict in the JSON), exit 0


def host_par_stat(side: str, attempt: int, control: str | None, variant: str = "a") -> int:
    sha, tree = host_gate()
    row = (16 if side == "warp" else 15) + (4 if variant == "b" else 0)
    require_attempt(row, attempt)
    if control and side != "warp":
        raise SystemExit("refused: --control is valid only with --side warp")
    k = k_par_stat(side, attempt, bool(control))
    seed = seed_of(row, k)
    require_planned(row, attempt, [seed])
    t0 = time.perf_counter()
    n = (PAR_STAT_B_N if variant == "b" else PAR_STAT_N)[side]
    nb = batches_for(n)
    eff = make_eff(PC["c250"], n, nb, seed, control=control or "none", memory_budget=PAR_STAT_MEMORY_BUDGET)
    z_p = 6
    body = measure_par_stat(eff, side, z_p, n, nb)
    stem = f"par-stat-{'b-' if variant == 'b' else ''}{side}{'-control' if control else ''}-attempt-{attempt}"
    extra = {"variant": "b"} if variant == "b" else {}
    rec = common("par-stat", row, sha, tree, attempt, case="c250", side=side, control=control, seeds=[seed],
                 eff_digest=D.eff_digest(eff), wall_s=time.perf_counter() - t0, verdict="RECORDED",
                 **extra, **body)  # fmt: skip
    print(write_record(row, stem, rec))
    return 0


def cold_compile_seconds(case: str, seed: int) -> dict[str, Any]:
    """Report-only: compile of the no-diag kernel with an EMPTY temporary Warp kernel cache (subprocess)."""
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        r = subprocess.run([sys.executable, str(HERE / Path(SELF_REL).name), "cold-compile", "--case", case,
                            "--seed", str(seed), "--cache", tmp], capture_output=True, text=True,
                           check=False, cwd=ROOT)  # fmt: skip
    try:
        return {"compile_cold_s": float(json.loads(r.stdout.strip().splitlines()[-1])["compile_s"])}
    except (ValueError, IndexError, KeyError):
        return {"compile_cold_error": (r.stderr or r.stdout)[-300:]}


def host_cold_compile(case: str, seed: int, cache: str) -> int:
    import warp as wp

    wp.config.kernel_cache_dir = cache
    from ionmc.transport import warp_ion_nuclear as WN

    eff = make_eff(PERF_CASES[case], PERF_WARM_N, batches_for(PERF_WARM_N), seed)
    print(json.dumps({"compile_s": WN.IonNuclearWarpRunner(eff).compile_s}))
    return 0


def host_perf(side: str, case: str, attempt: int) -> int:
    sha, tree = host_gate()
    require_attempt(17, attempt)
    ion, e, i = PERF_CASES[case]
    seeds = {r: seed_of(17, k_perf(i, attempt, r)) for r in range(0, PERF_REPEATS + 1)}
    require_planned(17, attempt, list(seeds.values()))
    t0 = time.perf_counter()
    n = PERF_N[side]
    cold = cold_compile_seconds(case, seeds[0]) if side == "warp" else {}

    def make(nn: int, seed: int) -> Any:
        return make_eff(PERF_CASES[case], nn, batches_for(nn), seed)

    def sim_run() -> float:
        from ionmc.simulation import Simulation

        cfg = D.build_config({"ion": ion, "e_per_u": e, "thin": False, "nuclear": True, "control": "none"},
                             300, batches_for(300), seeds[1], D.EVIDENCE_TABLE_ID, D.EVIDENCE_PHYSICS_EXTRA)  # fmt: skip
        t = time.perf_counter()
        Simulation(cfg).run()
        return time.perf_counter() - t

    body = measure_perf(side, make, seeds, n, PERF_WARM_N, sim_run if side == "python" else None)
    body.update(cold)
    eff = make(n, seeds[1])
    rec = common("perf", 17, sha, tree, attempt, case=case, side=side, n=n, n_batches=batches_for(n),
                 seeds=[{"r": r, "k": k_perf(i, attempt, r), "seed": s} for r, s in seeds.items()],
                 eff_digest=D.eff_digest(eff), wall_s=time.perf_counter() - t0, verdict="RECORDED",
                 gating_threads={"device": "cpu", "cpu_workers": 1, "single_process": True}, **body)  # fmt: skip
    print(write_record(17, f"perf-{side}-{case}-attempt-{attempt}", rec))
    return 0


# -- grading (sandbox) -------------------------------------------------------------------------
PROVENANCE_KEYS = ("code_sha", "src_ionmc_tree", "table_id")


def rebuild_digest(control: str, seed: int) -> str:
    """``eff_digest(validate(build_config(C250 nominal / control)))`` at grading time (the digest excludes
    seed, n_histories and n_batches but keeps the histories per batch, hence ``REBUILD_N`` = 100 with
    ``batches_for(100)`` = 2, i.e. the 50 per batch of every PAR-STAT record).  Needs the LV cache."""
    if not os.environ.get("IONMC_CACHE_DIR"):
        raise SystemExit("refused: IONMC_CACHE_DIR is unset; the grader rebuilds the effective configuration")
    return str(D.eff_digest(make_eff(PC["c250"], REBUILD_N, batches_for(REBUILD_N), seed, control=control,
                                 memory_budget=PAR_STAT_MEMORY_BUDGET)))


def par_stat_grade(py: dict[str, Any], warp: dict[str, Any], ctl: dict[str, Any],
                   rebuild: Any = None) -> dict[str, Any]:  # fmt: skip
    """Refuses (no grade) unless the three records share code_sha, src_ionmc_tree, table_id, the hardware
    fingerprint, and python/warp share ``eff_digest`` (the control's digest differs by the control only;
    it is recorded)."""
    recs = {"python": py, "warp": warp, "warp-control": ctl}
    for key in PROVENANCE_KEYS:
        vals = {n: r.get(key) for n, r in recs.items()}
        if len(set(map(str, vals.values()))) != 1 or None in vals.values():
            raise SystemExit(f"refused: PAR-STAT records disagree on {key}: {vals}")
    if len({json.dumps(r.get("hardware"), sort_keys=True) for r in recs.values()}) != 1:
        raise SystemExit("refused: PAR-STAT records come from different hardware fingerprints")
    if py.get("eff_digest") is None or py.get("eff_digest") != warp.get("eff_digest"):
        raise SystemExit("refused: PAR-STAT python and warp records have different eff_digest")
    rb = rebuild if rebuild is not None else (lambda control: rebuild_digest(control, int(py.get("seeds", [1])[0])))
    for name, rec, control in (("python", py, "none"), ("warp", warp, "none"), ("warp-control", ctl, CONTROL)):
        if rec["eff_digest"] != rb(control):
            raise SystemExit(f"refused: the {name} record's eff_digest differs from the rebuilt "
                             f"C250 configuration (control {control})")  # fmt: skip
    P = load_parity()
    main = P.par_stat_pair(py, warp)
    control = P.par_stat_pair(py, ctl)
    c5 = P.cons5_z(py["cons5"]["counts"], int(py["n"]), warp["cons5"]["counts"], int(warp["n"]))
    c5["within_bounds"] = bool(py["cons5"]["within_bounds"] and warp["cons5"]["within_bounds"])
    c5["pass"] = bool(c5["pass"] and c5["within_bounds"])
    c2 = warp["cons2"]
    c2_pass = c2["n_violations"] == 0
    main_pass = bool(main["pass"] and c5["pass"] and c2_pass)
    out: dict[str, Any] = {
        "main": {"verdict": "PASS" if main_pass else "FAIL", "pair": main, "cons5": c5,
                 "cons2": {**c2, "pass": c2_pass}},
        "power_control": "FAIL-as-required" if not control["pass"] else "PASS",
        "control_pair": control, "footer": FOOTER,
        "provenance": {**{k: py[k] for k in PROVENANCE_KEYS}, "eff_digest": py["eff_digest"],
                       "eff_digest_control": ctl.get("eff_digest")},
    }  # fmt: skip
    if control["pass"]:
        out["status"] = "STOP: PAR-STAT non-discriminating"
    row_pass = main_pass and not control["pass"]
    out["verdict"] = "PASS" if row_pass else "FAIL"
    return out


def hist_s_median(rec: dict[str, Any]) -> float:
    return float(statistics.median(x["hist_s"] for x in rec["repeats"]))


def perf_grade(recs: dict[tuple[str, str], dict[str, Any]]) -> dict[str, Any]:
    """Per case ratio = median warp / median python; PASS iff ratio >= 10 AND median warp >= 20 hist/s at all
    three cases; refuses mixed SHAs or hardware fingerprints."""
    keys = [(s, c) for c in PERF_CASES for s in ("python", "warp")]
    missing = [k for k in keys if k not in recs]
    if missing:
        raise SystemExit(f"refused: missing perf records {missing}")
    shas = {r["code_sha"] for r in recs.values()}
    hw = {json.dumps(r["hardware"], sort_keys=True) for r in recs.values()}
    if len(shas) != 1 or len(hw) != 1:
        raise SystemExit("refused: perf records come from different SHAs or hardware fingerprints")
    cases: dict[str, Any] = {}
    ok = True
    for c in PERF_CASES:
        mp, mw = hist_s_median(recs[("python", c)]), hist_s_median(recs[("warp", c)])
        ratio = mw / mp
        passed = bool(ratio >= PERF_RATIO_MIN and mw >= PERF_RATE_MIN)
        ok &= passed
        cases[c] = {"median_python_hist_s": mp, "median_warp_hist_s": mw, "ratio": ratio, "pass": passed,
                    "report_only": {"seconds_per_3000_warp": 3000.0 / mw,
                                    "campaign2_case7_seconds": 3016.0}}  # fmt: skip
    rmin = min(v["ratio"] for v in cases.values())
    return {"cases": cases, "ratio_min": rmin, "code_sha": next(iter(shas)), "verdict": "PASS" if ok else "FAIL",
            "report_only": {"expected_ratio": "45-65x", "campaign2_equivalent_h": CAMPAIGN2_PYTHON_H / rmin,
                            "campaign2_equivalent_h_n2e4": CAMPAIGN2_PYTHON_H / rmin * 20000 / 3000},
            "footer": FOOTER}  # fmt: skip


def _load_b1(name: str) -> dict[str, Any]:
    f = B1_DIR / name
    if not f.is_file():
        raise SystemExit(f"refused: no committed record {name}")
    return json.loads(f.read_text())  # type: ignore[no-any-return]


def cmd_par_stat_grade(attempt: int, variant: str = "a") -> int:
    pre = "par-stat-b-" if variant == "b" else "par-stat-"
    py, w, c = (_load_b1(f"{pre}{s}-attempt-{attempt}.json") for s in ("python", "warp", "warp-control"))
    out = par_stat_grade(py, w, c)
    extra = {"variant": "b"} if variant == "b" else {}
    (B1_DIR / f"{pre}grade-attempt-{attempt}.json").write_text(dumps({"attempt": attempt, **extra, **out}))
    print(out["verdict"], out.get("status", ""))
    return 0 if out["verdict"] == "PASS" else 1


def cmd_perf_grade(attempt: int) -> int:
    recs = {(s, c): _load_b1(f"perf-{s}-{c}-attempt-{attempt}.json") for c in PERF_CASES for s in ("python", "warp")}
    out = perf_grade(recs)
    (B1_DIR / f"perf-grade-attempt-{attempt}.json").write_text(dumps({"attempt": attempt, **out}))
    print(out["verdict"])
    return 0 if out["verdict"] == "PASS" else 1


# -- bind (sandbox) ---------------------------------------------------------------------------
def entry_of(rec: dict[str, Any]) -> dict[str, Any]:
    out = {"cmd": rec["cmd"], "attempt": rec["attempt"], "case": rec.get("case"),
           "side": rec.get("side"), "control": rec.get("control")}  # fmt: skip
    if rec.get("variant"):
        out["variant"] = rec["variant"]
    return out


def planned_record_names(row: int, attempt: int) -> list[str]:
    a = f"attempt-{attempt}.json"
    if row == 14:
        return [f"par-hist-{c}-{a}" for c in PC]
    if row == 15:
        return [f"par-stat-python-{a}"]
    if row == 16:
        return [f"par-stat-warp-{a}", f"par-stat-warp-control-{a}"]
    if row == 19:
        return [f"par-stat-b-python-{a}"]
    if row == 20:
        return [f"par-stat-b-warp-{a}", f"par-stat-b-warp-control-{a}"]
    if row == 17:
        return [f"perf-{s}-{c}-{a}" for c in PERF_CASES for s in ("python", "warp")]
    if row == 18:
        return [f"par-fn-{a}"]
    raise SystemExit(f"refused: row {row} is not a B1 row")


def _nan_to_null(data: bytes) -> bytes:
    """``data`` with every bare ``NaN`` value token outside JSON strings replaced by ``null`` and no
    other byte changed (no newline normalisation; string contents, ``Infinity`` tokens and every other
    byte are left as they are)."""
    out = bytearray()
    i, n, in_str = 0, len(data), False
    while i < n:
        c = data[i : i + 1]
        if in_str:
            out += c
            if c == b"\\" and i + 1 < n:  # escaped character: copy it verbatim
                out += data[i + 1 : i + 2]
                i += 1
            elif c == b'"':
                in_str = False
            i += 1
            continue
        if c == b'"':
            in_str = True
            out += c
            i += 1
            continue
        if data[i : i + 3] == b"NaN":
            prev = bytes(out).rstrip(b" \t\r\n")[-1:]
            nxt = data[i + 3 : i + 4]
            if prev in (b"[", b",", b":") and (nxt == b"" or nxt in (b"]", b",", b"}", b" ", b"\t", b"\r", b"\n")):
                out += b"null"
                i += 3
                continue
        out += c
        i += 1
    return bytes(out)


def _canonical_bytes(dest: Path) -> bytes:
    """The committed bytes with every bare ``NaN`` value token (the legacy records written before the
    strict writer; bound evidence bytes, never rewritten) replaced by ``null`` and nothing else changed:
    formatting, line endings, key order, ``Infinity`` tokens, string contents or any other byte
    difference still make the committed file differ from its null-writing reconstruction."""
    return _nan_to_null(dest.read_bytes())


def canonical_argv(argv: list[str]) -> tuple[str, ...]:
    """``(python, script, subcommand)`` plus the sorted ``--option value`` pairs: the argparse meaning of a
    host invocation, independent of the order in which the options were given."""
    if len(argv) < 3 or (len(argv) - 3) % 2:
        raise SystemExit(f"refused: not a host invocation: {argv}")
    pairs = sorted((argv[i], argv[i + 1]) for i in range(3, len(argv), 2))
    if any(not o.startswith("--") for o, _ in pairs):
        raise SystemExit(f"refused: not a host invocation: {argv}")
    return (*argv[:3], *(t for pr in pairs for t in pr))


def executed_argv(rid: str, host_records: Path, planned: list[str]) -> list[str]:
    """The argv the signed host record carries, accepted only if it is the planned command up to the
    order of its ``--option value`` pairs (argparse order independence); the driver then verifies the
    record byte-exactly against that argv."""
    rec_file = host_records / f"{rid}.json"
    if not rec_file.is_file():
        return planned  # the driver refuses a missing record itself ("no host-run record")
    got = json.loads(rec_file.read_text()).get("argv")
    if not isinstance(got, list) or canonical_argv([str(x) for x in got]) != canonical_argv(planned):
        raise SystemExit(f"refused: host run {rid} did not execute the planned command {planned} (got {got})")
    return [str(x) for x in got]


def cmd_bind(row: int, attempt: int) -> int:
    """One-to-one: every planned record of (row, attempt) must exist exactly once across ``RUN-*``, be
    verified against its signed host run and equal its published-manifest entry; nothing is overwritten."""
    names = planned_record_names(row, attempt)
    gen = D.generated_dir()
    host_records = D.host_records_dir()
    plan: list[tuple[Path, dict[str, Any], dict[str, Any], str]] = []
    for name in names:
        hits = sorted(gen.glob(f"RUN-*/v3009b1/{row}/{name}"))
        if not hits:
            raise SystemExit(f"refused: missing host artifact {name} (row {row} attempt {attempt})")
        if len(hits) > 1:
            raise SystemExit(f"refused: duplicate host runs; operator decision required: {name} in "
                             f"{[h.parents[2].name for h in hits]}")  # fmt: skip
        f = hits[0]
        rec = json.loads(f.read_text())
        if rec.get("attempt") != attempt or rec.get("row") != row:
            raise SystemExit(f"refused: {name} does not carry row {row} attempt {attempt}")
        rid = f.parents[2].name
        files, host_sha = D.verify_host_run(rid, gen, host_records, rec["code_sha"],
                                            executed_argv(rid, host_records, expected_argv_b1(entry_of(rec))))  # fmt: skip
        content_sha = sha256_bytes(f.read_bytes())
        pub_sha = files.get(f"validation/generated/v3009b1/{f.parent.name}/{f.name}")
        if pub_sha is None or pub_sha != content_sha:
            raise SystemExit(f"refused: {name} differs from (or is absent in) the published manifest of {rid}")
        out = {**rec, "run_id": rid, "host_record_sha256": host_sha, "published_sha256": pub_sha,
               "content_sha256": content_sha}  # fmt: skip
        dest = B1_DIR / name
        if dest.exists() and _canonical_bytes(dest) != dumps(out).encode():
            raise SystemExit(f"refused: {dest.name} is already committed and differs from the record "
                             "reconstructed from the verified artifact")  # fmt: skip
        plan.append((dest, out, rec, rid))
    ledger = json.loads(LEDGER_B1.read_text())
    B1_DIR.mkdir(parents=True, exist_ok=True)
    for dest, out, rec, rid in plan:
        if not dest.exists():
            dest.write_text(dumps(out))
        seeds = [s["seed"] if isinstance(s, dict) else s
                 for s in (rec["seeds"].values() if isinstance(rec["seeds"], dict) else rec["seeds"])]  # fmt: skip
        for x in ledger["entries"]:
            if x["seed"] in seeds and x["attempt"] == attempt:
                x["status"], x["run_id"], x["record_sha256"] = "consumed", rid, sha256_bytes(dest.read_bytes())
    LEDGER_B1.write_text(dumps(ledger))
    print(f"bound {len(plan)} record(s) of row {row} attempt {attempt}")
    return 0


# -- summary (sandbox) -------------------------------------------------------------------------
def render_summary(recs: dict[str, dict[str, Any]], ledger: dict[str, Any],
                   grades: dict[str, dict[str, Any]] | None = None,
                   nonstd: dict[str, int] | None = None) -> str:  # fmt: skip
    """Deterministic README of the committed B1 JSON only."""
    lines = ["# V3-009 B1 host qualification (committed records)", ""]
    walls = 0.0
    for name in sorted(recs):
        r = recs[name]
        v = r.get("verdict", "")
        seeds = r.get("seeds", "")
        lines.append(f"- `{name}`: row {r.get('row', '')}, case {r.get('case', '')}, side {r.get('side', '')}, "
                     f"attempt {r.get('attempt', '')}, seeds {json.dumps(seeds, sort_keys=True)}, "
                     f"N {r.get('n', '')}, verdict {v}"
                     + (f", variant {r.get('variant', 'a')}" if r.get("cmd") == "par-stat" else ""))  # fmt: skip
        walls += float(r.get("wall_s", 0.0) or 0.0)
    cons = [x for x in ledger["entries"] if x["status"] == "consumed"]
    hours = walls / 3600.0
    lines += ["", f"Seeds: {len(ledger['entries'])} planned, {len(cons)} consumed.",
              f"Cumulative B1 host wall of the bound records: {hours:.3f} h of the {CAP_HOURS:.0f} h cap."]  # fmt: skip
    if hours > CAP_HOURS:
        lines.append("STOP: the 6 h B1 host-time cap is exceeded.")
    lim: list[str] = []
    for name in sorted(recs):
        n_tok = (nonstd or {}).get(name, 0)
        if n_tok > 0:
            lim.append(f"- `{name}`: {n_tok} non-standard JSON tokens (NaN) in observables/lat_m2 - Z = 2 lateral "
                       "moment at planes without Z = 2 fluence in a super-batch; bound bytes preserved; "
                       "later records write null")  # fmt: skip
        cov = recs[name].get("coverage") if name.startswith("par-fn-") else None
        if isinstance(cov, dict):
            for x in cov.get("pairs_sweep_only", []):
                lim.append(f"- `{name}`: species {x['z']}-{x['a']} ({x.get('name', '')}) in {x['material']}: "
                           "device-row pair covered by the sweep only, never reached by transport")  # fmt: skip
            for x in cov.get("elements_sweep_only", []):
                lim.append(f"- `{name}`: (species, element) {x}: rate inputs covered by the sweep only")
            steps = recs[name].get("n_rec_ladder", [])
            lim.append(f"- `{name}`: N_rec ladder {[st['n_rec'] for st in steps]}; the element cumulative "
                       "rates have no device twin (host-only, identity-asserted)")  # fmt: skip
    if grades:
        lines += ["", "## Grade records", ""]
        for name in sorted(grades):
            g = grades[name]
            st = f", status {g['status']}" if g.get("status") else ""
            lines.append(f"- `{name}`: attempt {g.get('attempt', '')}, variant {g.get('variant', 'a')}, "
                         f"verdict {g.get('verdict', '')}{st}")  # fmt: skip
    if lim:
        lines += ["", "## Limitations", "", *lim]
    lines += ["", FOOTER, ""]
    return "\n".join(lines)


def cmd_summary() -> int:
    files = [f for f in sorted(B1_DIR.glob("*-attempt-*.json"))
             if f.name.split("-")[0] in ("par", "perf") and "grade" not in f.name]  # fmt: skip
    recs = {f.name: json.loads(f.read_text()) for f in files}
    nonstd = {f.name: _strict_token_count(f.read_text()) for f in files}
    grades = {f.name: json.loads(f.read_text()) for f in sorted(B1_DIR.glob("*grade-attempt-*.json"))}
    (B1_DIR / "README.md").write_text(render_summary(recs, json.loads(LEDGER_B1.read_text()), grades, nonstd))
    return 0


# -- CLI -----------------------------------------------------------------------------------------
def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="v3009_b1.py", description="V3-009 B1 host qualification driver")
    sub = ap.add_subparsers(dest="cmd", required=True)
    att: dict[str, Any] = {"type": int, "required": True}
    p = sub.add_parser("par-fn-record")
    p.add_argument("--attempt", **att)
    p = sub.add_parser("par-hist")
    p.add_argument("--case", choices=sorted(PC), required=True)
    p.add_argument("--attempt", **att)
    p = sub.add_parser("par-stat")
    p.add_argument("--side", choices=("python", "warp"), required=True)
    p.add_argument("--attempt", **att)
    p.add_argument("--control", choices=(CONTROL,))
    p.add_argument("--variant", choices=("a", "b"), default="a")
    p = sub.add_parser("perf")
    p.add_argument("--side", choices=("python", "warp"), required=True)
    p.add_argument("--case", choices=sorted(PERF_CASES), required=True)
    p.add_argument("--attempt", **att)
    p = sub.add_parser("ledger")
    p.add_argument("--attempt", type=int, default=1)
    p = sub.add_parser("bind")
    p.add_argument("--row", type=int, required=True)
    p.add_argument("--attempt", **att)
    p = sub.add_parser("par-stat-grade")
    p.add_argument("--attempt", **att)
    p.add_argument("--variant", choices=("a", "b"), default="a")
    p = sub.add_parser("perf-grade")
    p.add_argument("--attempt", **att)
    sub.add_parser("summary")
    p = sub.add_parser("cold-compile")  # hidden helper of perf (warp, report-only)
    p.add_argument("--case", choices=sorted(PERF_CASES), required=True)
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--cache", required=True)
    return ap


def main(argv: list[str]) -> int:
    # The host sandbox runs ``python validation/scripts/nuclear/v3009_b1.py`` from the checkout
    # without an installed ``ionmc``: put ``src`` first on sys.path before any ionmc import (the
    # ionmc imports are inside functions), exactly as v3009_driver.main does.
    src = str(ROOT / "src")
    if src in sys.path:
        sys.path.remove(src)
    sys.path.insert(0, src)
    a = build_parser().parse_args(argv)
    if a.cmd == "par-stat" and a.control and a.side != "warp":
        raise SystemExit("refused: --control is valid only with --side warp")
    if a.cmd == "par-fn-record":
        return host_par_fn(a.attempt)
    if a.cmd == "par-hist":
        return host_par_hist(a.case, a.attempt)
    if a.cmd == "par-stat":
        return host_par_stat(a.side, a.attempt, a.control, a.variant)
    if a.cmd == "perf":
        return host_perf(a.side, a.case, a.attempt)
    if a.cmd == "cold-compile":
        return host_cold_compile(a.case, a.seed, a.cache)
    if a.cmd == "ledger":
        return cmd_ledger(a.attempt)
    if a.cmd == "bind":
        return cmd_bind(a.row, a.attempt)
    if a.cmd == "par-stat-grade":
        return cmd_par_stat_grade(a.attempt, a.variant)
    if a.cmd == "perf-grade":
        return cmd_perf_grade(a.attempt)
    return cmd_summary()


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
