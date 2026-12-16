# ruff: noqa: E501
"""A-10 performance calibration-1 (plan item (h)(3)): measurement, no target, no pass/fail.

Subcommands: ``run`` (one job J0-J9; J1 lives in ``bench_ion_nuclear.py``), ``_child`` (internal: one
fresh process per (point, repeat)), ``ledger`` (planned seed ledger), ``bind`` (sandbox: verify the signed
host-run record of one (job, attempt) and copy its record into the tracked results dir, A-10 clarification 2
(1)), ``summarize`` (sandbox: bound records only, signed walls only, clarification 2 (3)). Every record has the
schema ``ionmc-perf-calib-1`` and the label "calibration measurement; no target; no pass/fail"; its status
words are RECORDED, NOT_RUNNABLE or FAILED. The frozen matrix is the module-level data ``JOBS`` (A-10 (3));
the runnable rule (4) is the pure function ``runnable``. Nothing here changes ``src/ionmc``. Module level
imports nothing from ionmc, numpy or ``validation/`` (heavy imports are inside functions).

Signed host-run inventory (A-10 clarification 3; REVIEW-be2a56b9 F1/F2). The authoritative host-run archive is
readable only by the orchestrator (``list_host_run_records``), never by these scripts, so its completeness is carried
by a SIGNED INVENTORY. Immediately before EACH host job, ``bind``, ``bind-failed`` and ``summarize`` the
orchestrator, at the clean commit of that step: (1) lists ALL pages of the V3-009 host runs with
``list_host_run_records``; (2) materializes ALL of them into ``.ionmc-cache/host-run-records/<run_id>.json``
(``materialize_host_run_records``); (3) records a local validation (``record_local_validation``; signer
validation-manager) with suite ``v3-009-perfcal-inventory``, status passed and
``details = {"inventory": {"total_runs": N, "records": [[run_id, record_sha256], ...]}}`` (the listing verbatim,
sorted by run_id; ``record_sha256`` = the listing's byte digest of the signed record); (4) copies that signed record
verbatim to ``.ionmc-cache/perfcal-inventory/<validation_id>.json``; (5) passes ``--host-runs-total N --inventory
<validation_id>`` to a job (canonical argv: immediately after ``--cumulative-hours``) and ``--inventory
<validation_id>`` to ``bind`` / ``bind-failed`` / ``summarize``. ``load_inventory`` verifies the record's attestation
against the committed trust (``attest.classify_record``, the shared rule: canonical JSON of the record without
``attestation``), signer, suite, task id, status and commit; ``check_inventory`` requires its commit = HEAD (the
step's commit), N = ``total_runs`` = the listed pairs = the materialized records, the materialized set = the listed
set and every file's sha256 = its listed digest. Every materialized host record is verified first
(``host_inventory``: pinned ``verify_run_record``, task V3-009, run id = file stem, no duplicates); one unverifiable
record refuses the step. ``bind`` / ``bind-failed`` require an inventory that lists the bound run (recorded after
it) and is a superset of every inventory referenced by the bound records (monotone; stored as
``bind_inventory_id`` / ``bind_inventory_sha256``; the run's own inventory is ``inventory_id`` /
``inventory_sha256``); ``summarize`` requires a final inventory that is a superset of all of them and lists every
bound run (``inventory_final_id``); the proposer re-verifies it. An omitted archived run is a false statement in a
signed orchestrator record, auditable against the archive and contradicted by any later inventory.

Not a clinical claim.
"""

from __future__ import annotations

import argparse
import dataclasses
import hashlib
import importlib
import importlib.util
import json
import math
import os
import re
import statistics
import subprocess
import sys
import tempfile
import threading
import time
from collections.abc import Callable, Iterator, Sequence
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
HOST_CMDS = frozenset({"run", "_child"})
ENV_BEFORE_NUMPY = False
if __name__ == "__main__":
    _root = Path(__file__).resolve().parents[2]
    _first = next((t for t in sys.argv[1:] if not t.startswith("-")), None)
    if _first in HOST_CMDS:
        for _k, _v in _BOOT_ENV.items():
            if _k == "IONMC_CACHE_DIR":
                os.environ.setdefault(_k, str(_root / _v))
            else:
                os.environ[_k] = _v
        ENV_BEFORE_NUMPY = "numpy" not in sys.modules

sys.dont_write_bytecode = True
REPO = Path(__file__).resolve().parents[2]
SELF = Path(__file__).resolve()
GEN_ROOT = REPO / "benchmarks" / "generated"
DEFAULT_OUT_REL = "benchmarks/generated/perf-calibration-1"
RESULTS_REL = "benchmarks/results/perf-calibration-1"
RESULTS = REPO / RESULTS_REL
LEDGER_NAME = "seed-ledger.json"  # the tracked seed ledger: RESULTS / LEDGER_NAME
HOST_RECORDS = REPO / ".ionmc-cache" / "host-run-records"  # materialized signed host-run records (B1 flow)
TASK_ID = "V3-009"
INVENTORY_DIR = REPO / ".ionmc-cache" / "perfcal-inventory"  # signed inventory records <validation_id>.json
INVENTORY_SUITE = "v3-009-perfcal-inventory"
INVENTORY_SIGNER = "validation-manager"
VAL_ID_RE = re.compile(r"VAL-[A-Za-z0-9][A-Za-z0-9._-]{0,127}")
SCRIPT_RELS = ("benchmarks/transport/perf_calibration.py", "benchmarks/transport/bench_ion_nuclear.py",
               "benchmarks/transport/perf_propose.py")  # the scripts half of the measurement tree  # fmt: skip
BENCH_J1_REL = "benchmarks/transport/bench_ion_nuclear.py"
TRUST_REL = "infrastructure/keys/trusted_attestation_keys.json"
VERIFIER_RELS = ("infrastructure/experiment_v3/attest.py", "infrastructure/validation/host_run_records.py",
                 "validation/scripts/ion_em/r2_io.py")  # fmt: skip
RECORD_RE = re.compile(r"J\d-attempt-[12]\.json")
FAILED_RE = re.compile(r"J\d-attempt-[12]\.failed\.json")  # a bound FAILED attempt (REVIEW-b9828aea F2)
FAILED_SCHEMA = "ionmc-perf-calib-failed-1"
STDERR_TAIL_CHARS = 2000
CAL_SCRIPT_RELS = ("benchmarks/transport/perf_calibration.py", "benchmarks/transport/bench_ion_nuclear.py")
RUN_ID_RE = re.compile(r"RUN-[A-Za-z0-9][A-Za-z0-9._-]{0,127}")
B1_REL = "validation/results/nuclear/v3-009/b1"
INF7_CASES = REPO / "validation" / "scripts" / "influence" / "inf7_cases.py"
DRIVER = REPO / "validation" / "scripts" / "nuclear" / "v3009_driver.py"

SCHEMA = "ionmc-perf-calib-1"
STEP = "perf-calibration-1"
LABEL = "calibration measurement; no target; no pass/fail"
FOOTER = "Not a clinical claim."
STATUS_WORDS = ("RECORDED", "NOT_RUNNABLE", "FAILED", "VALIDATE_OK")  # VALIDATE_OK: a J0 validate-only cell that validate accepted (no measurement)
KINDS = ("cold", "warm", "timed", "instrumented", "single")
SEED_BASE = 21_000_000
STEP_BUDGET_H = 8.0
J9_RULE_H = 7.5
J9_FACTOR = 1.3
MEM_CEIL = 16 * 2**30
MEM_HEADROOM = 2 * 2**30
BATCH_FALLBACK = (40, 20, 10, 2)
GPU_NULL_REASON = "no runnable GPU path for this workload (GPU nuclear deferred, operator disposition B)"
LABEL_CFD = "dose-only subset; not the performance.json carbon-fragments scorer set"
LABEL_P3 = "EM-only; proton nuclear on Warp pending V3-005B"
LABEL_INF = "EM-only; influence output only"
LABEL_INF_PY = "J = 1 full physics; influence output only"
LABEL_1MM = "1 mm report-only"
BUDGETS = {"31|33": (2**31, 2**33), "33": (2**33,), "31": (2**31,), "r9": (None,)}
JOB_CAP_H = {1: 0.5, 2: 0.8, 3: 0.6, 4: 0.9, 5: 0.9, 6: 1.4, 7: 0.75, 8: 0.3}
JOB_CAP_H_J0 = 0.25
JOB_PROJECTION_H = {0: 0.05, 1: 0.25, 2: 0.35, 3: 0.35, 4: 0.45, 5: 0.5, 6: 0.9, 7: 0.3, 8: 0.15}
J9_CAP_MAX_H = 4.0


@dataclasses.dataclass(frozen=True)
class Point:
    """One frozen point of A-10 (3). ``n`` / ``n_batches`` may be the strings resolved from J0 ("NMAX",
    "20H4", "BMAX"); ``n_batches`` None = rule (4)(c) (largest of BATCH_FALLBACK that validate accepts)."""

    p: int
    workload: str
    backend: str
    variant: str
    precision: str
    n: int | str
    grid_mm: float | None
    n_batches: int | str | None
    budget: str
    runs: tuple[tuple[int, str], ...]
    label: str = ""
    j0_gated: bool = False
    nbeamlets: int = 0
    runner: str = "perf_calibration"


_S = ((1, "single"),)
_COLD_T3 = ((0, "cold"), (1, "timed"), (2, "timed"), (3, "timed"))
_COLD_T3_I = (*_COLD_T3, (4, "instrumented"))
_T3_I = ((1, "timed"), (2, "timed"), (3, "timed"), (4, "instrumented"))
_COLD_S = ((0, "cold"), (1, "single"))


def _pt(p: int, workload: str, backend: str, variant: str, prec: str, n: int | str, grid: float | None,
        nb: int | str | None, budget: str, runs: tuple[tuple[int, str], ...], label: str = "",
        **kw: Any) -> Point:  # fmt: skip
    return Point(p, workload, backend, variant, prec, n, grid, nb, budget, runs, label, **kw)


def _build_jobs() -> dict[int, tuple[Point, ...]]:
    w, py = "warp-cpu", "python"
    j: dict[int, tuple[Point, ...]] = {}
    j1w = ((0, "warm"), (1, "timed"), (2, "timed"), (3, "timed"))
    j1 = {"runner": "bench_ion_nuclear", "label": "B1 report-only ratios; nuclear off"}
    j[1] = (
        _pt(0, "J1-C400", py, "nuclear-off", "float64", 300, None, 6, "r9", j1w, **j1),
        _pt(1, "J1-C400", w, "nuclear-off", "float64", 3000, None, 60, "r9", j1w, **j1),
        _pt(2, "J1-P150", py, "nuclear-off", "float64", 300, None, 6, "r9", j1w, **j1),
        _pt(3, "J1-P150", w, "nuclear-off", "float64", 3000, None, 60, "r9", j1w, **j1),
    )  # fmt: skip
    j[2] = (
        _pt(0, "CF-DL", w, "", "float64", 1000, 2.0, 20, "33", _COLD_T3_I),
        _pt(1, "CF-DL", w, "", "float64", 3000, 2.0, 20, "33", _S),
        _pt(2, "CF-DL", w, "", "float64", "NMAX", 2.0, "BMAX", "33", _S),
    )  # fmt: skip
    j[3] = (_pt(0, "CF-DL", py, "", "float64", 1000, 2.0, 20, "33", ((0, "cold"),)),)
    b = "31|33"
    p3 = (w, "WAT", "float64")
    j[4] = (
        _pt(0, "P3", *p3, 10**4, 2.0, None, b, _COLD_S, LABEL_P3),
        _pt(1, "P3", *p3, 10**5, 2.0, None, b, _T3_I, LABEL_P3),
        _pt(2, "P3", *p3, 10**6, 2.0, None, b, _S, LABEL_P3),
        _pt(3, "P3", w, "WAT", "float32", 10**5, 2.0, None, b, _S, LABEL_P3),
        _pt(4, "P3", w, "HET", "float64", 10**5, 2.0, None, b, _S, LABEL_P3, j0_gated=True),
        _pt(5, "P3", *p3, 10**5, 1.0, None, b, _S, LABEL_P3),
        _pt(6, "P3", *p3, 10**5, 4.0, None, b, _S, LABEL_P3),
        _pt(7, "P3", *p3, 10**5, 2.0, 2, b, _S, LABEL_P3),
        _pt(8, "P3", *p3, 10**5, 2.0, 10, b, _S, LABEL_P3),
        _pt(9, "P3", *p3, 10**5, 2.0, 40, b, _S, LABEL_P3),
    )  # fmt: skip
    j[5] = (
        _pt(0, "P3", py, "WAT", "float64", 10**3, 2.0, None, b, _COLD_T3, "full physics"),
        _pt(1, "P3", py, "WAT", "float64", 10**4, 2.0, None, b, _S, "full physics"),
        _pt(2, "P3", py, "HET", "float64", 10**3, 2.0, None, b, _S, "full physics", j0_gated=True),
    )  # fmt: skip
    cfd = (w, "", "float64")
    j[6] = (
        _pt(0, "CF-D", *cfd, 10**3, 2.0, 20, b, _S, LABEL_CFD),
        _pt(1, "CF-D", *cfd, 10**4, 2.0, 20, b, _S, LABEL_CFD),
        _pt(2, "CF-D", *cfd, 10**5, 2.0, 20, b, _S, LABEL_CFD),
        _pt(3, "CF-D", *cfd, 10**4, 1.0, 10, b, _S, LABEL_CFD),
        _pt(4, "CF-D", *cfd, 10**4, 4.0, 10, b, _S, LABEL_CFD),
        _pt(5, "CF-D", *cfd, 10**4, 2.0, 2, b, _S, LABEL_CFD),
        _pt(6, "CF-D", *cfd, 10**4, 2.0, 10, b, _S, LABEL_CFD),
        _pt(7, "CF-D", *cfd, 10**4, 2.0, 40, b, _S, LABEL_CFD),
        _pt(8, "CF-DL", *cfd, 1000, 4.0, 20, b, _S),
        _pt(9, "CF-DL", *cfd, "20H4", 4.0, 20, b, _S),
        _pt(10, "CF-DL", *cfd, 200, 1.0, 4, "33", _S, LABEL_1MM),
        _pt(11, "CF-DL", *cfd, 200, 2.0, 4, "33", _S),
        _pt(12, "CF-DL", *cfd, 200, 4.0, 4, "33", _S),
    )  # fmt: skip
    inf = (w, "", "float32", )
    j[7] = (
        _pt(0, "INF", *inf, 10**4, None, 20, "r9", _COLD_S, LABEL_INF, j0_gated=True, nbeamlets=1),
        _pt(1, "INF", *inf, 10**5, None, 20, "r9", _S, LABEL_INF, j0_gated=True, nbeamlets=10),
        _pt(2, "INF", *inf, 10**6, None, 20, "r9", _T3_I, LABEL_INF, j0_gated=True, nbeamlets=100),
    )  # fmt: skip
    j[8] = (_pt(0, "INF", py, "", "float64", 1000, None, 20, "r9", _S, LABEL_INF_PY, nbeamlets=1),)
    j[9] = (_pt(0, "CF-D", *cfd, 10**6, 2.0, 20, "31", _S, LABEL_CFD),)
    return j


JOBS: dict[int, tuple[Point, ...]] = _build_jobs()
LABEL_COVERAGE = "J0 coverage cell (A-10 clarification 1 (3)); validate-only; no seed drawn"
# A-10 clarification 1 (3): explicit validate-only J0 cells, CF-DL 2 mm N = 1000 at the two batch counts the
# floor refuses; each is recorded RECORDED (accepted) or NOT_RUNNABLE with the refusal class and message.
J0_COVERAGE: tuple[Point, ...] = (
    Point(90, "CF-DL", "warp-cpu", "", "float64", 1000, 2.0, 2, "33", (), LABEL_COVERAGE),
    Point(91, "CF-DL", "warp-cpu", "", "float64", 1000, 2.0, 10, "33", (), LABEL_COVERAGE),
)
# A-10 (3) / clarification 1 (3): python points at N >= 1e5 are not measured; summary.json carries them as
# explicit "not measured" entries with a labelled projection only (never a target, never a seed).
NOT_MEASURED_PY: tuple[tuple[str, str, int], ...] = (
    ("CF-DL", "", 10**5),
    ("CF-DL", "", 10**6),
    ("P3", "WAT", 10**5),
    ("P3", "WAT", 10**6),
)
JOB_TIMEOUT_S = {0: 900, 1: 1800, 2: 2880, 3: 2160, 4: 3240, 5: 3240, 6: 5040, 7: 2700, 8: 1080}
J0_JOBS = (2, 3, 4, 5, 6, 7, 8, 9)


def seed(j: int, p: int, r: int, attempt: int = 1) -> int:
    """perfcal1 seed: 21 000 000 + 1000 j + 10 p + r (retry: r + 5). J0 draws none."""
    if not 1 <= j <= 9:
        raise ValueError("J0 draws no seed; jobs are 1..9")
    if not (0 <= p <= 99 and 0 <= r <= 4 and attempt in (1, 2)):
        raise ValueError(f"no perfcal1 seed for p={p} r={r} attempt={attempt}")
    return SEED_BASE + 1000 * j + 10 * p + r + (5 if attempt == 2 else 0)


def all_seeds() -> list[dict[str, Any]]:
    """Every planned (job, point, run, attempt) with its seed."""
    out = []
    for j, pts in JOBS.items():
        for pt in pts:
            for r, kind in pt.runs:
                for attempt in (1, 2):
                    out.append({"seed": seed(j, pt.p, r, attempt), "job": f"J{j}", "p": pt.p, "r": r,
                                "attempt": attempt, "kind": kind})  # fmt: skip
    return out


def n_max(b_max: int, h_star: int) -> int:
    """N_max = min(B_max x h*, 9000) rounded down to a multiple of B_max."""
    return min(b_max * h_star, 9000) // b_max * b_max


def bisect_largest(accept: Callable[[int], bool], lo: int, hi: int) -> tuple[int | None, str | None]:
    """Largest integer in [lo, hi] that ``accept`` takes (accept monotone: true then false)."""
    if accept(hi):
        return hi, "upper end accepted"
    if not accept(lo):
        return None, "lower end refused"
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if accept(mid):
            lo = mid
        else:
            hi = mid
    return lo, None


def record_name(job: str, attempt: int) -> str:
    """``<job>-attempt-<n>.json``: the one file name of a (job, attempt) record, generated and tracked."""
    return f"{job}-attempt-{attempt}.json"


def expected_argv(job: str, attempt: int, cumulative_hours: float, j0_path: str | None,
                  host_runs_total: int, inventory_id: str) -> list[str]:  # fmt: skip
    """The exact canonical host invocation (interpreter, script, subcommand and options, in this order). The
    signed host-run record must carry exactly this list (``bind``/``summarize`` compare it with ``==``).
    ``host_runs_total`` = the authoritative V3-009 host-run count before the job (REVIEW-467ac7ec F1);
    ``inventory_id`` = the validation id of the signed inventory recorded before the job (clarification 3 (2))."""
    if not (isinstance(host_runs_total, int) and not isinstance(host_runs_total, bool) and host_runs_total >= 0):
        raise ValueError(f"host_runs_total must be a non-negative int, got {host_runs_total!r}")
    if not (isinstance(inventory_id, str) and VAL_ID_RE.fullmatch(inventory_id)):
        raise ValueError(f"inventory_id must be a VAL-... validation id, got {inventory_id!r}")
    script = BENCH_J1_REL if job == "J1" else "benchmarks/transport/perf_calibration.py"
    a = ["python", script, "run", "--job", job, "--attempt", str(attempt),
         "--out", DEFAULT_OUT_REL, "--cumulative-hours", f"{cumulative_hours:.2f}",
         "--host-runs-total", str(host_runs_total), "--inventory", inventory_id]  # fmt: skip
    if job in ("J2", "J6", "J9"):
        if j0_path is None:
            raise ValueError(f"{job} needs the J0 record path")
        a += ["--j0", j0_path]
    return a


def timeout_seconds(job: int, remaining_h: float | None = None) -> int:
    if job == 9:
        return int(min(J9_CAP_MAX_H * 3600, (remaining_h or 0.0) * 3600))
    return JOB_TIMEOUT_S[job]


# -- strict JSON ------------------------------------------------------------------------------
def _finite_or_none(x: Any) -> Any:
    if isinstance(x, dict):
        return {k: _finite_or_none(v) for k, v in x.items()}
    if isinstance(x, list | tuple):
        return [_finite_or_none(v) for v in x]
    if hasattr(x, "tolist") and not isinstance(x, str | bytes):
        return _finite_or_none(x.tolist())
    if isinstance(x, float) and not math.isfinite(x):
        return None
    return x


def dumps(obj: Any) -> str:
    return json.dumps(_finite_or_none(obj), indent=1, sort_keys=True, default=str, allow_nan=False) + "\n"


def write_once(path: Path, obj: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        raise SystemExit(f"refused: {path} exists (write-once)")
    path.write_text(dumps(obj))


def write_partial(path: Path, obj: Any) -> None:
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(dumps(obj))
    os.replace(tmp, path)


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# -- refusals, validate and the runnable rule (A-10 (4)) --------------------------------------------
def parse_refusal_bytes(message: str) -> int | None:
    """Accumulator bytes in a refusal text (config.py and transport/channels.py: "need N bytes")."""
    m = re.search(r"need (\d+) bytes", message)
    return int(m.group(1)) if m else None


def fallback_batches(n: int) -> list[int]:
    return [b for b in BATCH_FALLBACK if n % b == 0]


ValidateFn = Callable[[int, int, int | None], dict[str, Any]]
RateFn = Callable[[Point], "float | None"]


def runnable(point: Point, validate_fn: ValidateFn, rate_fn: RateFn | None, remaining_job_s: float,
             remaining_step_s: float) -> dict[str, Any]:  # fmt: skip
    """Rule (4) for one resolved point (``n`` an int, ``n_batches`` an int or None), A-10 clarification 1.

    ``validate_fn(n, n_batches, budget)`` returns ``{"accepted": True, "budget", "accumulator_bytes",
    "histories_per_batch", "eff_digest"}`` or ``{"accepted": False, "class", "message",
    "accumulator_bytes"}``. (a)+(b) smallest accepting budget (2^31 then 2^33 unless frozen); (c) literal,
    clarification 1 (1): a frozen ``n_batches`` is the ONLY value tried and a refusal at it is NOT_RUNNABLE;
    the fallback list BATCH_FALLBACK (largest accepted, N divisible) applies only when (3) states no value;
    (d) accumulator bytes + 2 GiB <= 16 GiB; (e) projected wall <= the remaining job and step budgets;
    ``rate_fn`` returning None means no projection exists (clarification 1 (2)): the cell runs bounded by the
    job cap and the host timeout alone and the result carries ``projection_note`` "no projection: first cell"."""
    n = point.n
    assert isinstance(n, int)
    frozen = point.n_batches if isinstance(point.n_batches, int) else None
    budgets = BUDGETS[point.budget]
    out: dict[str, Any] = {"runnable": False, "n": n, "n_batches": None, "budget": None,
                           "accumulator_bytes": None, "histories_per_batch": None, "eff_digest": None,
                           "batches_fallback": None, "batches_rule": None, "refusal": None,
                           "projected_s": None, "projection_note": None, "tried": []}  # fmt: skip

    def refuse(rule: str, cls: str, msg: str) -> dict[str, Any]:
        out["refusal"] = {"rule": rule, "class": cls, "message": msg}
        return out

    def try_batches(b: int) -> tuple[dict[str, Any] | None, dict[str, Any]]:
        last: dict[str, Any] = {}
        for bud in budgets:
            v = validate_fn(n, b, bud)
            out["tried"].append({"n_batches": b, "budget": bud, "accepted": bool(v["accepted"]),
                                 "class": v.get("class")})  # fmt: skip
            if v["accepted"]:
                return v, v
            last = v
        return None, last

    order = [frozen] if frozen is not None else fallback_batches(n)
    if not order:
        return refuse("c", "NoDivisibleBatchCount", f"no n_batches in {BATCH_FALLBACK} divides N = {n}")
    chosen: tuple[int, dict[str, Any]] | None = None
    last: dict[str, Any] = {}
    for b in order:
        v, last = try_batches(b)
        if v is not None:
            chosen = (b, v)
            break
    if chosen is None:
        memory = last.get("accumulator_bytes") is not None
        out["accumulator_bytes"] = last.get("accumulator_bytes")
        return refuse("b" if memory else "a", str(last.get("class")), str(last.get("message")))
    b, v = chosen
    out.update(n_batches=b, budget=v.get("budget"), accumulator_bytes=v.get("accumulator_bytes"),
               histories_per_batch=v.get("histories_per_batch"), eff_digest=v.get("eff_digest"),
               batches_fallback=(b if frozen is None else None),
               batches_rule=("n_batches by rule (4)(c)" if frozen is None else "frozen by A-10 (3)"))  # fmt: skip
    acc = v.get("accumulator_bytes")
    if acc is not None and acc + MEM_HEADROOM > MEM_CEIL:
        return refuse("d", "AccumulatorExceedsHost", f"accumulator {acc} bytes + 2 GiB > 16 GiB")
    proj = rate_fn(dataclasses.replace(point, n_batches=b)) if rate_fn is not None else None
    out["projected_s"] = proj
    if proj is None and rate_fn is not None:
        out["projection_note"] = "no projection: first cell"
    if proj is not None and proj > min(remaining_job_s, remaining_step_s):
        return refuse("e", "ProjectionExceedsBudget",
                      f"projected {proj:.0f} s > remaining {min(remaining_job_s, remaining_step_s):.0f} s")  # fmt: skip
    out["runnable"] = True
    return out


def resolve_point(point: Point, derived: dict[str, Any] | None) -> Point:
    """Replace "NMAX" / "20H4" / "BMAX" by the J0 values; a missing value -> the string stays."""
    d = derived or {}
    n, nb = point.n, point.n_batches
    if n == "NMAX" and d.get("n_max") is not None:
        n = int(d["n_max"])
    if n == "20H4" and d.get("h_star_4mm") is not None:
        n = 20 * int(d["h_star_4mm"])
    if nb == "BMAX" and d.get("b_max_33") is not None:
        nb = int(d["b_max_33"])
    return dataclasses.replace(point, n=n, n_batches=nb)


# -- projection ---------------------------------------------------------------------------------
def rate_key(pt: Point) -> tuple[str, str, str, str]:
    return (pt.workload, pt.backend, pt.precision, pt.variant)


def projected_wall(pt: Point, refs: Sequence[dict[str, Any]]) -> float | None:
    """wall_ref * n / n_ref (nearest |log n - log n_ref|, same grid and batches preferred) times the runs.

    ``refs``: ``{"key", "n", "wall", "grid_mm", "n_batches", "origin"}``. A-10 clarification 1 (2): a measured
    rate (origin "measured", this step) of the same key is used when one exists; otherwise the committed host
    records (origin "host-record"); None when neither exists (the caller records "no projection: first cell")."""
    assert isinstance(pt.n, int)
    cand = [r for r in refs if tuple(r["key"]) == rate_key(pt) and r["n"] > 0 and r["wall"] > 0]
    measured = [r for r in cand if r.get("origin", "measured") == "measured"]
    cand = measured or cand
    if not cand:
        return None
    same = [r for r in cand if r.get("grid_mm") == pt.grid_mm and r.get("n_batches") == pt.n_batches]
    best = min(same or cand, key=lambda r: abs(math.log(pt.n / r["n"])))
    return float(best["wall"] * pt.n / best["n"] * len(pt.runs))


def j9_allowed(cumulative_h: float, rate_hist_s: float | None) -> tuple[bool, str]:
    if rate_hist_s is None or rate_hist_s <= 0:
        return False, "no J6 p2 (CF-D 1e5) rate available"
    need = J9_FACTOR * (1e6 / rate_hist_s) / 3600.0
    ok = cumulative_h + need <= J9_RULE_H
    return ok, f"cumulative {cumulative_h:.2f} h + 1.3 x projection {need / J9_FACTOR:.2f} h vs {J9_RULE_H} h"


# -- metrics ------------------------------------------------------------------------------------
def _med(xs: list[float]) -> float | None:
    return statistics.median(xs) if xs else None


def cv_of(xs: list[float]) -> float | None:
    if len(xs) < 2 or statistics.mean(xs) == 0:
        return None
    return statistics.stdev(xs) / statistics.mean(xs)


def point_metrics(runs: list[dict[str, Any]], backend: str) -> dict[str, Any]:
    """The eight performance.json metrics (+ null_reasons). ``runs`` are run records of one point."""
    ok = [r for r in runs if r.get("exit_code") == 0 and r.get("wall_seconds") is not None]
    timed = [r for r in ok if r["kind"] in ("timed", "single", "warm")]
    basis = "timed/single runs"
    if not timed:
        timed = [r for r in ok if r["kind"] == "cold"]
        basis = "cold run (no warm repeat at this point)"
    cold = [r for r in ok if r["kind"] == "cold"]
    inst = [r for r in ok if r["kind"] == "instrumented"]
    nr: dict[str, str] = {}
    m: dict[str, Any] = {"wall_seconds": _med([r["wall_seconds"] for r in timed]),
                         "histories_per_second": _med([r["histories_per_second"] for r in timed]),
                         "histories_per_second_runner": _med([r["histories_per_second_runner"] for r in timed
                                                              if r.get("histories_per_second_runner")]),
                         "transport_seconds": _med([r["transport_seconds"] for r in timed
                                                    if r.get("transport_seconds") is not None]),
                         "basis": basis}  # fmt: skip
    for k in ("wall_seconds", "histories_per_second"):
        if m[k] is None:
            nr[k] = "no successful run"
    m["cold_start_seconds"] = cold[0]["process_wall_seconds"] if cold else None
    m["compilation_seconds"] = cold[0]["compilation_seconds"] if cold else None
    warm = [r["compilation_seconds"] for r in timed if r["kind"] != "cold" and r.get("compilation_seconds") is not None]
    m["compilation_seconds_warm"] = _med(warm)
    if not cold:
        nr["cold_start_seconds"] = nr["compilation_seconds"] = "no cold run at this point"
    if backend == "python":
        m["host_seconds"] = m["wall_seconds"]
        m["cpu_kernel_seconds"] = None
        if m["host_seconds"] is None:
            nr["host_seconds"] = "no successful run"
    elif inst and (inst[0].get("kernel") or {}).get("cpu_kernel_seconds") is not None:
        m["cpu_kernel_seconds"] = inst[0]["kernel"]["cpu_kernel_seconds"]
        m["host_seconds"] = inst[0]["wall_seconds"] - m["cpu_kernel_seconds"]
    else:
        m["host_seconds"] = m["cpu_kernel_seconds"] = None
        kern = (inst[0].get("kernel") or {}) if inst else {}
        nr["host_seconds"] = str(kern.get("reason") or "no instrumented repeat at this point")
    m["gpu_kernel_seconds"] = m["gpu_peak_mib"] = None
    nr["gpu_kernel_seconds"] = nr["gpu_peak_mib"] = GPU_NULL_REASON
    peaks = [r["host_peak_mib"] for r in runs if r.get("host_peak_mib") is not None]
    m["host_peak_mib"] = max(peaks) if peaks else None
    if not peaks:
        nr["host_peak_mib"] = "no run"
    m["null_reasons"] = nr
    m["definitions"] = {"wall_seconds": "child-internal Simulation(cfg) + run(), plus results.save for the influence "
                        "workload (A-10 clarification 1 (6)); median of timed/single runs",
                        "transport_seconds": "child-internal Simulation(cfg) + run() only; equals wall_seconds at every "
                        "non-INF point (no save)",
                        "histories_per_second": "N / wall_seconds, median",
                        "histories_per_second_runner": "N / (timings.transport - timings.compile)",
                        "cold_start_seconds": "external process wall of the cold run (empty Warp cache)",
                        "compilation_seconds": "timings.compile of the cold run",
                        "host_seconds": "warp: instrumented wall - sum of wp.launch time; python: wall",
                        "host_peak_mib": "max wait4 ru_maxrss over runs"}  # fmt: skip
    return m


def cv_block(runs: list[dict[str, Any]]) -> dict[str, float | None]:
    t = [r for r in runs if r.get("exit_code") == 0 and r["kind"] in ("timed", "single", "warm")]
    return {"wall_seconds": cv_of([r["wall_seconds"] for r in t]),
            "histories_per_second": cv_of([r["histories_per_second"] for r in t])}  # fmt: skip


def accuracy(dose: Any, std: Any, defined: Any, n: int) -> dict[str, Any]:
    """Max-dose-voxel relative SE, mean relative SE over voxels > 50 % of max, derived N for 2 %."""
    import numpy as np

    d = np.asarray(dose, dtype=float)
    s = np.asarray(std, dtype=float)
    m = np.asarray(defined, dtype=bool) & np.isfinite(d)
    if not m.any():
        return {"reason": "influence output; no dose grid"}
    imax = int(np.argmax(np.where(m, d, -np.inf)))
    dmax = d.ravel()[imax]
    rse = float(s.ravel()[imax] / dmax)
    hi = m & (d > 0.5 * dmax)
    mean_rse = float(np.mean(s[hi] / d[hi]))
    return {"max_dose_gy_per_history": float(dmax), "max_voxel_rel_se": rse,
            "mean_rel_se_above_50pct": mean_rse, "n_voxels_above_50pct": int(hi.sum()),
            "n_hist_to_2pct_derived": math.ceil(n * (rse / 0.02) ** 2),
            "derived_label": "derived, 1/sqrt(N) scaling, not measured"}  # fmt: skip


class LaunchTimer:
    """Benchmark-side timing wrapper of ``warp.launch``, active only inside the ``with`` block
    (CPU launches are synchronous); the original attribute is restored even on an exception."""

    def __init__(self, module: Any, clock: Callable[[], float] = time.perf_counter) -> None:
        self.module, self.clock = module, clock
        self.seconds: dict[str, float] = {}
        self.counts: dict[str, int] = {}
        self._orig: Any = None

    def __enter__(self) -> LaunchTimer:
        self._orig = self.module.launch
        orig = self._orig

        def timed(*a: Any, **k: Any) -> Any:
            key = str(getattr(a[0] if a else k.get("kernel"), "key", "?"))
            s = self.clock()
            try:
                return orig(*a, **k)
            finally:
                self.seconds[key] = self.seconds.get(key, 0.0) + self.clock() - s
                self.counts[key] = self.counts.get(key, 0) + 1

        self.module.launch = timed
        return self

    def __exit__(self, *exc: object) -> None:
        self.module.launch = self._orig

    def summary(self) -> dict[str, Any]:
        total = sum(self.counts.values())
        if total == 0:
            return {"cpu_kernel_seconds": None, "launches_by_kernel": {}, "method": "benchmark-side warp.launch wrapper",
                    "reason": "no launch observed (not separable without a src/ionmc change)"}  # fmt: skip
        return {"cpu_kernel_seconds": sum(self.seconds.values()),
                "launches_by_kernel": {k: {"count": self.counts[k], "seconds": self.seconds[k]} for k in self.counts},
                "method": "benchmark-side warp.launch wrapper", "reason": None}  # fmt: skip


# -- child environment (cold / warm Warp cache) ------------------------------------------------------
class ColdCacheNotEmpty(RuntimeError):
    pass


def cache_entries(path: str | Path | None) -> int | None:
    if path is None or not Path(path).is_dir():
        return None
    return sum(1 for _ in Path(path).iterdir())


def child_env(base: dict[str, str], kind: str, backend: str, workroot: Path,
              cold_dir: Path | None = None) -> tuple[dict[str, str], Path | None]:  # fmt: skip
    """Environment of one child. Cold warp run: ``WARP_CACHE_PATH`` = a new empty temporary directory
    (refused if it is not empty); every other run inherits ``base`` untouched."""
    env = dict(base)
    if kind != "cold" or backend == "python":
        return env, None
    if cold_dir is None:
        workroot.mkdir(parents=True, exist_ok=True)
        cold_dir = Path(tempfile.mkdtemp(prefix="warp-cold-", dir=workroot))
    if cache_entries(cold_dir):
        raise ColdCacheNotEmpty(f"cold Warp cache {cold_dir} is not empty; the run is not launched")
    env["WARP_CACHE_PATH"] = str(cold_dir)
    return env, cold_dir


# -- case builders (A-10 (2)); heavy imports inside ---------------------------------------------------
def _load_path(name: str, path: Path) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def load_driver() -> Any:
    """``v3009_driver`` by path, read-only; call only after the bootstrap."""
    d = _load_path("v3009_driver", DRIVER)
    assert d.HOST_ENV == _BOOT_ENV, "the bootstrap environment differs from the driver's HOST_ENV"
    return d


def load_inf7() -> Any:
    return _load_path("inf7_cases", INF7_CASES)


def _grid(s: float) -> Any:
    from ionmc.scoring import ScoringGrid

    return (ScoringGrid((-60.0, -60.0, 0.0), (s, s, s), (int(120 / s), int(120 / s), int(300 / s)), "g"),)


def _box() -> Any:
    from ionmc.geometry import BoxPhantom
    from ionmc.materials import WATER

    return BoxPhantom((-60.0, -60.0, 0.0), (120.0, 120.0, 300.0), WATER)


def _het_geometry() -> Any:
    import numpy as np

    from ionmc.geometry import VoxelGeometry
    from ionmc.materials import BONE_COMPACT_ICRU, LUNG_ICRP, WATER

    mats = (WATER, BONE_COMPACT_ICRU, LUNG_ICRP)
    idx = np.zeros((120, 120, 300), dtype=np.int32)
    idx[60:120, :, 40:60] = 1  # bone: x in [0, 60) mm, all y, z in [40, 60) mm
    idx[:, :, 80:120] = 2  # lung: all x, y, z in [80, 120) mm
    dens = np.array([m.density_g_cm3 for m in mats], dtype=np.float64)[idx]
    dens[idx == 2] = 0.26
    return VoxelGeometry((-60.0, -60.0, 0.0), (1.0, 1.0, 1.0), (120, 120, 300), mats, idx, dens)


def build_cf(driver: Any, grid_mm: float, n: int, n_batches: int, backend: Any, budget: int | None,
             seed_: int, let: bool) -> Any:  # fmt: skip
    from ionmc import config as C
    from ionmc.scoring import TallyRequest
    from ionmc.sources import PencilBeamSource
    from ionmc.species import species_by_name

    c12 = species_by_name("carbon12").projectile
    assert c12 is not None and budget is not None
    e = 290.0 * c12.a
    tallies = (TallyRequest("dose", "g", "dose"),) + ((TallyRequest("let_d", "g", "let_d"),) if let else ())
    return C.SimulationConfig(
        PencilBeamSource(c12, (0.0, 0.0, -5.0), (0.0, 0.0, 1.0), e, 0.005 * e, 3.0), _box(), _grid(grid_mm),
        C.PhysicsOptions(nuclear=True, stopping_model="bethe-ionmc-v3", nuclear_table_id=driver.EVIDENCE_TABLE_ID,
                         nuclear_control="none"),
        C.RunOptions(backend, "float64", seed_, n, n_batches=n_batches, cpu_workers=1, memory_budget_bytes=budget),
        C.DiagnosticsOptions(), tallies)  # fmt: skip


def build_p3(variant: str, backend: Any, precision: Any, n: int, n_batches: int, grid_mm: float,
             budget: int | None, seed_: int, table_id: str | None) -> Any:  # fmt: skip
    from ionmc import config as C
    from ionmc.physics.projectiles import PROTON
    from ionmc.scoring import TallyRequest
    from ionmc.sources import PencilBeamSource

    assert budget is not None
    full = backend == "python"
    return C.SimulationConfig(
        PencilBeamSource(PROTON, (0.0, 0.0, -5.0), (0.0, 0.0, 1.0), 150.0, 0.75, 3.0),
        _box() if variant == "WAT" else _het_geometry(), _grid(grid_mm),
        C.PhysicsOptions(nuclear=full, nuclear_table_id=table_id if full else None, stopping_model="bethe-ionmc-v1"),
        C.RunOptions(backend, precision, seed_, n, n_batches=n_batches, cpu_workers=1, memory_budget_bytes=budget),
        C.DiagnosticsOptions(), (TallyRequest("dose", "g", "dose"), TallyRequest("let_d", "g", "let_d")))  # fmt: skip


def build_inf(nbeamlets: int, nj: int, backend: str, precision: str, seed_: int, nuclear_tid: str | None,
              workdir: Path, cache: str) -> Any:  # fmt: skip
    """inf7 r = 9 text (backend / precision override), perfcal1 seed, optional python full physics."""
    inf7 = load_inf7()
    from ionmc import configio

    k_mode = {1: 5, 10: 6, 100: 0}[nbeamlets]
    text = inf7.render(9, k_mode, nj=nj, backend=backend, precision=precision)
    text, k = re.subn(r"^seed = \d+$", f"seed = {seed_}", text, flags=re.M)
    assert k == 1
    if nuclear_tid is not None:
        text, k = re.subn(r"^nuclear = false$", f'nuclear = true\nnuclear_table_id = "{nuclear_tid}"', text, flags=re.M)
        assert k == 1
    workdir.mkdir(parents=True, exist_ok=True)
    path = workdir / f"inf-j{nbeamlets}.toml"
    path.write_text(text)
    loaded = configio.load_toml_full(path)
    configio.verify_datasets(loaded.config)
    return loaded


def proton_table_id(cache: str) -> str:
    """The V3-007 resolver."""
    return str(load_inf7().nuclear_table_id(cache))


def make_config(driver: Any, pt: Point, n: int, n_batches: int, budget: int | None, seed_: int,
                workdir: Path, cache: str, table_id: str | None) -> tuple[Any, Any]:  # fmt: skip
    """``(SimulationConfig, LoadedConfig | None)`` of a resolved point."""
    assert pt.workload in ("CF-DL", "CF-D", "P3", "INF"), pt.workload
    if pt.workload in ("CF-DL", "CF-D"):
        assert pt.grid_mm is not None
        return build_cf(driver, pt.grid_mm, n, n_batches, pt.backend, budget, seed_, pt.workload == "CF-DL"), None
    if pt.workload == "P3":
        assert pt.grid_mm is not None
        return build_p3(pt.variant, pt.backend, pt.precision, n, n_batches, pt.grid_mm, budget, seed_, table_id), None
    nj = n // pt.nbeamlets
    py = pt.backend == "python"
    loaded = build_inf(pt.nbeamlets, nj, pt.backend, pt.precision, seed_, table_id if py else None, workdir, cache)
    return loaded.config, loaded


def describe(pt: Point, table_id: str | None, driver_table_id: str | None) -> dict[str, Any]:
    """Physics / beam / geometry blocks of a point record (no ionmc import)."""
    if pt.workload.startswith("CF"):
        phys = {"nuclear": True, "stopping_model": "bethe-ionmc-v3", "nuclear_table_id": driver_table_id,
                "nuclear_control": "none", "em_only": False}  # fmt: skip
        beam = {"species": "carbon12", "energy_per_u_mev": 290.0, "sigma_lat_mm": 3.0, "sigma_e_rel": 0.005}
    elif pt.workload == "P3":
        full = pt.backend == "python"
        phys = {"nuclear": full, "stopping_model": "bethe-ionmc-v1", "nuclear_table_id": table_id if full else None,
                "nuclear_control": None, "em_only": not full}  # fmt: skip
        beam = {"species": "proton", "energy_per_u_mev": 150.0, "sigma_lat_mm": 3.0, "sigma_e_rel": 0.005}
    else:
        full = pt.backend == "python"
        phys = {"nuclear": full, "stopping_model": "bethe-ionmc-v1", "nuclear_table_id": table_id if full else None,
                "nuclear_control": None, "em_only": not full}  # fmt: skip
        beam = {"species": "proton", "energy_per_u_mev": "70-160 (inf7 r = 9)", "sigma_lat_mm": None, "sigma_e_rel": None}
    kind = "r9" if pt.workload == "INF" else ("voxel-het" if pt.variant == "HET" else "box")
    geo = {"kind": kind, "scoring_grid_mm": pt.grid_mm,
           "shape": None if pt.grid_mm is None else [int(120 / pt.grid_mm), int(120 / pt.grid_mm), int(300 / pt.grid_mm)]}  # fmt: skip
    return {"physics": phys, "beam": beam, "geometry": geo}


# -- validate (real) ------------------------------------------------------------------------------
def make_validate_fn(driver: Any, pt: Point, seed_: int, workdir: Path, cache: str, table_id: str | None) -> ValidateFn:
    from ionmc import config as C
    from ionmc.errors import BackendUnavailableError, UnsupportedCombinationError

    def vf(n: int, n_batches: int, budget: int | None) -> dict[str, Any]:
        try:
            cfg, _ = make_config(driver, pt, n, n_batches, budget, seed_, workdir, cache, table_id)
            eff = C.validate(cfg)
        except (UnsupportedCombinationError, BackendUnavailableError) as e:
            msg = str(e)
            return {"accepted": False, "class": type(e).__name__, "message": msg,
                    "accumulator_bytes": parse_refusal_bytes(msg), "budget": budget}  # fmt: skip
        tal = eff.summary().get("tallies") or {}
        return {"accepted": True, "budget": budget, "accumulator_bytes": tal.get("memory_bytes"),
                "accumulator_bytes_reason": None if tal.get("memory_bytes") is not None else "summary()['tallies'] absent",
                "histories_per_batch": tal.get("histories_per_batch"), "eff_digest": driver.eff_digest(eff)}  # fmt: skip

    return vf


# -- git, hardware, versions ---------------------------------------------------------------------

def git_state() -> tuple[str, bool]:
    sha = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True, check=False).stdout.strip()
    st = subprocess.run(["git", "status", "--porcelain"], cwd=REPO, capture_output=True,
                        text=True, check=False).stdout  # whole worktree, not path-scoped  # fmt: skip
    return sha, bool(st.strip())


def src_tree() -> str:
    return subprocess.run(["git", "rev-parse", "HEAD:src/ionmc"], cwd=REPO, capture_output=True, text=True,
                          check=False).stdout.strip()  # fmt: skip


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
    """Whole-tree clean, 40-hex HEAD, single-process env and bootstrap-before-numpy (host runs only)."""
    sha, dirty = git_state()
    if dirty or len(sha) != 40 or any(c not in "0123456789abcdef" for c in sha):
        raise SystemExit("refused: the working tree is dirty or HEAD is not a 40-hex commit")
    bad = [k for k in _BOOT_ENV if k != "IONMC_CACHE_DIR" and os.environ.get(k) != "1"]
    if bad:
        raise SystemExit(f"refused: host environment not frozen: {bad}")
    if not ENV_BEFORE_NUMPY:
        raise SystemExit("refused: the host environment was not applied before numpy")
    return sha, src_tree()


# -- child ------------------------------------------------------------------------------------------
def _threads() -> int:
    try:
        for line in Path("/proc/self/status").read_text().splitlines():
            if line.startswith("Threads:"):
                return int(line.split()[1])
    except OSError:
        pass
    return -1


def child_main(spec_path: str) -> int:
    """One run in a fresh process: builds (untimed), then times ``Simulation(cfg)`` + ``run()``."""
    spec = json.loads(Path(spec_path).read_text())
    D = load_driver()
    probe0 = D.thread_probe()
    from ionmc.simulation import Simulation

    pt = Point(**{**spec["point"], "runs": tuple(tuple(x) for x in spec["point"]["runs"])})
    workdir = Path(spec["workdir"])
    cfg, loaded = make_config(D, pt, spec["n"], spec["n_batches"], spec["budget"], spec["seed"], workdir,
                              spec["cache"], spec.get("table_id"))  # fmt: skip
    import warp as wp

    if pt.backend != "python":
        wp.init()  # kernel_cache_dir is None until init; the before/after cache counts need it set
    before = cache_entries(getattr(wp.config, "kernel_cache_dir", None)) if pt.backend != "python" else None
    kernel: dict[str, Any] | None = None
    save_s: float | None = None
    bundle_bytes: int | None = None
    t0 = time.perf_counter()
    sim = Simulation(cfg)
    if spec["instrument"]:
        with LaunchTimer(wp) as lt:
            res = sim.run()
        kernel = lt.summary()
    else:
        res = sim.run()
    t1 = time.perf_counter()
    if loaded is not None:
        from ionmc import results

        s0 = time.perf_counter()
        results.save(res, workdir / "bundle", manifest=loaded.manifest, persist_batches=loaded.output.persist_batches)
        save_s = time.perf_counter() - s0
        bundle_bytes = sum(f.stat().st_size for f in (workdir / "bundle").rglob("*") if f.is_file())
    transport_wall = t1 - t0  # Simulation(cfg) + run(); equals wall_seconds for every non-INF point
    wall = transport_wall + (save_s or 0.0)  # A-10 clarification 1 (6): the influence workload includes results.save
    tim = dict(res.timings)
    compile_s = float(tim.get("compile", 0.0))
    timings_transport = float(tim.get("transport", transport_wall))
    runner = timings_transport - compile_s
    if res.grids and pt.workload != "INF":
        g = res.grids[0]
        acc = accuracy(g.dose_gy, g.dose_std_gy, g.defined_mask, spec["n"])
    else:
        acc = {"reason": "influence output; no dose grid"}
    eff = res.effective_config
    tal = eff.summary().get("tallies") or {}
    out = {"wall_seconds": wall, "timings": tim, "compile_seconds": compile_s, "transport_seconds": transport_wall,
           "timings_transport_seconds": timings_transport,
           "histories_per_second_runner": spec["n"] / runner if runner > 0 else None, "valid": bool(res.valid),
           "n_histories": spec["n"], "n_batches": spec["n_batches"], "eff_digest": D.eff_digest(eff),
           "accumulator_bytes": tal.get("memory_bytes"), "thread_probe": probe0, "threads_after": _threads(),
           "kernel": kernel, "save_seconds": save_s, "bundle_bytes": bundle_bytes, "accuracy": acc,
           "warp_cache_entries_before": before,
           "warp_cache_entries_after": cache_entries(getattr(wp.config, "kernel_cache_dir", None)) if pt.backend != "python" else None}  # fmt: skip
    print("#PERFCAL " + dumps(out).replace("\n", " "), flush=True)
    return 0


def measured_child(argv: Sequence[str], log: Path, env: dict[str, str], timeout: float) -> dict[str, Any]:
    """Run one child with ``wait4``: external wall and ``ru_maxrss`` (KiB on Linux)."""
    t0 = time.perf_counter()
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "ab") as fh:
        proc = subprocess.Popen(list(argv), cwd=REPO, env=env, stdout=fh, stderr=subprocess.STDOUT)  # noqa: S603
        timer = threading.Timer(max(timeout, 1.0), proc.kill)
        timer.start()
        _, status, ru = os.wait4(proc.pid, 0)
        timer.cancel()
    return {"code": os.waitstatus_to_exitcode(status), "wall_s": time.perf_counter() - t0,
            "host_peak_mib": ru.ru_maxrss / 1024.0}  # fmt: skip


def parse_perfcal(log: Path) -> dict[str, Any] | None:
    lines = [ln for ln in log.read_text(errors="replace").splitlines() if ln.startswith("#PERFCAL ")]
    return json.loads(lines[-1][len("#PERFCAL "):]) if lines else None


# -- job driver --------------------------------------------------------------------------------------
@dataclasses.dataclass
class Ctx:
    D: Any
    cache: str
    workroot: Path
    table_id: str | None
    refs: list[dict[str, Any]]


def load_refs(records_dir: Path, notes: list[str] | None = None, host_records: Path | None = None,
              trust: dict[str, Any] | None = None) -> list[dict[str, Any]]:  # fmt: skip
    """Measured ``(key, n, wall)`` from the BOUND records of the tracked results dir only (A-10 clarification 2
    (2)): a record without ``run_id``/``host_record_sha256``, or one that does not re-verify against its
    materialized signed host-run record, is never a reference; the reason is appended to ``notes``."""
    refs: list[dict[str, Any]] = []
    for f in sorted(records_dir.glob("J*.json")) if records_dir.is_dir() else []:
        if not RECORD_RE.fullmatch(f.name):
            continue
        rec = json.loads(f.read_text())
        try:
            verify_bound(rec, host_records, trust)
        except SystemExit as exc:
            if notes is not None:
                notes.append(f"{f.name}: not used as a reference: {exc}")
            continue
        for pt in rec.get("points", []):
            w = (pt.get("metrics") or {}).get("wall_seconds")
            if pt.get("status") == "RECORDED" and w:
                refs.append({"key": [pt["workload"], pt["backend"], pt["precision"], pt["variant"]],
                             "n": pt["run"]["n"], "wall": w, "grid_mm": pt["geometry"]["scoring_grid_mm"],
                             "n_batches": pt["run"]["n_batches"], "origin": "measured"})  # fmt: skip
    return refs


def b1_refs() -> list[dict[str, Any]]:
    """Committed host-record rates as projection references for the first cell of a (workload, backend)
    (A-10 clarification 1 (2)): the B1 PERF rates (CF nuclear-on C400, python and warp-cpu). For INF warp-cpu no
    committed record exists (the V3-007 PERF-1/PERF-2 records are warp-cuda), so that first cell has none."""
    out = []
    for kind, backend in (("python", "python"), ("warp", "warp-cpu")):
        f = REPO / B1_REL / f"perf-{kind}-c400-attempt-1.json"
        try:
            rate = float(json.loads(f.read_text())["median_hist_s"])
        except (OSError, KeyError, ValueError):
            continue
        for wl in ("CF-DL", "CF-D"):
            out.append({"key": [wl, backend, "float64", ""], "n": 1, "wall": 1.0 / rate, "grid_mm": None,
                        "n_batches": None, "origin": "host-record"})  # fmt: skip
    return out


def point_record(pt: Point, ctx_info: dict[str, Any], res: dict[str, Any], runs: list[dict[str, Any]],
                 status: str, table_id: str | None, driver_table_id: str | None) -> dict[str, Any]:  # fmt: skip
    d = describe(pt, table_id, driver_table_id)
    n = res["n"]
    acc = next((r.get("accuracy") for r in reversed(runs) if r.get("accuracy")), None)
    rec = {"p": pt.p, "workload": pt.workload, "variant": pt.variant, "backend": pt.backend, "precision": pt.precision,
           "label": pt.label, **d,
           "run": {"n": n, "n_batches": res["n_batches"], "hist_per_batch": res.get("histories_per_batch"),
                   "memory_budget_bytes": res["budget"], "accumulator_bytes": res["accumulator_bytes"],
                   "batches_fallback": res["batches_fallback"], "batches_rule": res["batches_rule"],
                   "nbeamlets": pt.nbeamlets},
           "eff_digest": res["eff_digest"], "status": status, "refusal": res["refusal"], "runs": runs,
           "cv": cv_block(runs), "metrics": point_metrics(runs, pt.backend) if runs else None,
           "accuracy": acc, "projected_s": res["projected_s"], "frozen": dataclasses.asdict(pt),
           **ctx_info}  # fmt: skip
    return rec


def run_point_runs(ctx: Ctx, job: int, pt: Point, res: dict[str, Any], attempt: int, workdir: Path,
                   deadline: float) -> tuple[list[dict[str, Any]], str]:  # fmt: skip
    runs: list[dict[str, Any]] = []
    status = "RECORDED"
    for r, kind in pt.runs:
        s = seed(job, pt.p, r, attempt)
        wd = workdir / f"p{pt.p}r{r}"
        wd.mkdir(parents=True, exist_ok=True)
        spec = {"job": job, "point": dataclasses.asdict(pt), "r": r, "kind": kind, "attempt": attempt, "seed": s,
                "n": res["n"], "n_batches": res["n_batches"], "budget": res["budget"], "cache": ctx.cache,
                "table_id": ctx.table_id, "instrument": kind == "instrumented", "workdir": str(wd)}  # fmt: skip
        (wd / "spec.json").write_text(dumps(spec))
        run: dict[str, Any] = {"r": r, "seed": s, "kind": kind, "status": "consumed",
                               "cache_state": "n/a (python)" if pt.backend == "python" else ("cold" if kind == "cold" else "warm")}  # fmt: skip
        try:
            env, cold_dir = child_env(dict(os.environ), kind, pt.backend, wd)
        except ColdCacheNotEmpty as e:
            run.update(exit_code=None, error=str(e))
            runs.append(run)
            status = "FAILED"
            continue
        m = measured_child([sys.executable, str(SELF), "_child", "--spec", str(wd / "spec.json")], wd / "child.log",
                           env, deadline - time.perf_counter())  # fmt: skip
        out = parse_perfcal(wd / "child.log") if m["code"] == 0 else None
        run.update(exit_code=m["code"], process_wall_seconds=m["wall_s"], host_peak_mib=m["host_peak_mib"])
        if out is None:
            run["error"] = "child failed or timed out; see child.log"
            status = "FAILED"
        else:
            probe_ok = out["thread_probe"].get("threads") == 1
            n = res["n"]
            before, after = out["warp_cache_entries_before"], out["warp_cache_entries_after"]
            run.update(wall_seconds=out["wall_seconds"], histories_per_second=n / out["wall_seconds"],
                       histories_per_second_runner=out["histories_per_second_runner"],
                       compilation_seconds=out["compile_seconds"], transport_seconds=out["transport_seconds"],
                       save_seconds=out["save_seconds"], bundle_bytes=out.get("bundle_bytes"), threads=out["thread_probe"].get("threads"),
                       threads_after=out["threads_after"], kernel=out["kernel"], accuracy=out["accuracy"],
                       warp_cache_entries_before=before, warp_cache_entries_after=after,
                       warm_cache_compiled=(kind != "cold" and before is not None and after is not None and after > before),
                       cold_valid=(None if cold_dir is None else bool(after)), valid=out["valid"],
                       eff_digest=out["eff_digest"])  # fmt: skip
            if not probe_ok or not out["valid"]:
                run["error"] = "thread probe != 1 or result invalid"
                status = "FAILED"
        if cold_dir is not None:
            import shutil

            shutil.rmtree(cold_dir, ignore_errors=True)
        runs.append(run)
        if status == "FAILED":
            break
    return runs, status


def base_record(job: str, attempt: int, args: argparse.Namespace, D: Any, sha: str, dirty: bool, tree: str,
                table_id: str | None, inputs: list[dict[str, str]]) -> dict[str, Any]:  # fmt: skip
    return {"schema": SCHEMA, "step": STEP, "amendment": "A-10", "job": job, "attempt": attempt, "label": LABEL,
            "code_sha": sha, "dirty": dirty, "src_ionmc_tree": tree, "provenance": "git",
            "table_id": D.EVIDENCE_TABLE_ID, "proton_table_id": table_id, "hardware": hardware(),
            "versions": versions(), "host_env": D.observed_host_env(), "host_env_before_numpy": ENV_BEFORE_NUMPY,
            "thread_probe": D.thread_probe(), "cpu_workers": 1, "device": "cpu", "argv": list(sys.argv),
            "inputs": inputs, "cumulative_hours_in": args.cumulative_hours, "budget_hours": args.budget_hours,
            "cumulative_hours_supplied": args.cumulative_hours,
            "cumulative_hours_derived": getattr(args, "cumulative_hours_derived", None),
            "host_runs_total": getattr(args, "host_runs_total", None),
            "inventory_id": getattr(args, "inventory", None),
            "inventory_sha256": getattr(args, "inventory_sha256", None),
            "host_run_ids_seen": getattr(args, "host_run_ids_seen", None), "footer": FOOTER}  # fmt: skip


def j0_derive(driver: Any, cache: str, workroot: Path, table_id: str | None) -> dict[str, Any]:
    """J0 bisections of h* (2 mm over 150-199, 4 mm over 100-249) and B_max (2^31, 2^33)."""
    probes: list[dict[str, Any]] = []
    cf_dl = Point(0, "CF-DL", "warp-cpu", "", "float64", 0, 2.0, 2, "33", ())

    def acc(grid: float, n: int, b: int, bud: int, tag: str) -> bool:
        pt = dataclasses.replace(cf_dl, grid_mm=grid)
        v = make_validate_fn(driver, pt, seed(2, 0, 0), workroot, cache, table_id)(n, b, bud)
        probes.append({"probe": tag, "n": n, "n_batches": b, "budget": bud, "accepted": v["accepted"],
                       "class": v.get("class")})  # fmt: skip
        return bool(v["accepted"])

    h2, f2 = bisect_largest(lambda h: acc(2.0, 2 * h, 2, 2**33, "h_star_2mm"), 150, 199)
    h4, f4 = bisect_largest(lambda h: acc(4.0, 2 * h, 2, 2**33, "h_star_4mm"), 100, 249)
    b31, _ = bisect_largest(lambda b: acc(2.0, 50 * b, b, 2**31, "b_max_31"), 2, 128)
    b33, _ = bisect_largest(lambda b: acc(2.0, 50 * b, b, 2**33, "b_max_33"), 2, 128)
    nm = n_max(b33, h2) if b33 and h2 else None
    return {"h_star_2mm": h2, "h_star_2mm_flag": f2, "h_star_4mm": h4, "h_star_4mm_flag": f4, "b_max_31": b31,
            "b_max_33": b33, "n_max": nm, "expected_by_A10": {"b_max_33": 48, "b_max_31": 12}, "probes": probes}  # fmt: skip


SMOKE_N = 40
SMOKE_BATCHES = 2
SMOKE_GRID_MM = 4.0
SMOKE_BUDGET = "33"


def smoke_point(pt: Point) -> Point:
    """Sandbox smoke variant of a frozen point: histories capped at 40 (the beamlet count if larger), 2 batches, 4 mm
    grid, budget 2^33, one run per distinct kind. A new object; the frozen JOBS data are never modified."""
    runs: list[tuple[int, str]] = []
    for r, k in pt.runs:
        if k not in {x[1] for x in runs}:
            runs.append((r, k))
    n = max(SMOKE_N, pt.nbeamlets)
    n -= n % max(pt.nbeamlets, 1)
    return dataclasses.replace(pt, n=n, n_batches=SMOKE_BATCHES, budget=SMOKE_BUDGET, runs=tuple(runs),
                               grid_mm=None if pt.grid_mm is None else SMOKE_GRID_MM)  # fmt: skip


def run_job(args: argparse.Namespace) -> int:
    job = int(args.job[1:])
    smoke = bool(getattr(args, "smoke", False))
    if smoke:
        if job in (0, 1, 9):
            raise SystemExit("refused: --smoke supports J2..J8 only")
        if args.point is None or not 0 <= args.point < len(JOBS[job]):
            raise SystemExit(f"refused: --smoke needs --point P with 0 <= P < {len(JOBS[job])} for {args.job}")
        if (REPO / RESULTS_REL).resolve() in (Path(args.out).resolve(), *Path(args.out).resolve().parents):
            raise SystemExit("refused: --smoke into a calibration results directory")
    D = load_driver()
    out_dir = Path(args.out).resolve()
    sha, dirty = git_state()
    tree = src_tree()
    probe = D.thread_probe()
    if not args.validate_only and probe.get("threads") != 1:
        raise SystemExit(f"refused: thread probe shows {probe.get('threads')} threads (B1 clarification 1 (2))")
    cache = os.environ["IONMC_CACHE_DIR"]
    table_id = proton_table_id(cache)
    name = record_name(args.job, args.attempt).removesuffix(".json")
    if smoke:
        name += f"-smoke-p{args.point}"
    final = out_dir / (name + (".validate-only" if args.validate_only else "") + ".json")
    if final.exists():
        raise SystemExit(f"refused: {final} exists (write-once)")
    partial = out_dir / f"{args.job}.partial.json"
    # A-10 clarification 2 (3) / REVIEW-6ca2893f F2: on the host path the cumulative hours are DERIVED from the
    # signed durations of the bound tracked records (``main`` checked the supplied argv value against it)
    derived_h = getattr(args, "cumulative_hours_derived", None)
    cum_h = float(derived_h) if derived_h is not None else float(args.cumulative_hours)
    if job != 0 and cum_h + JOB_PROJECTION_H.get(job, 0.0) > args.budget_hours:
        print("refused: cumulative + projection exceeds the step budget (stop rule (i))", file=sys.stderr)
        return 3
    inputs = [{"path": str(SELF.relative_to(REPO)), "sha256": sha256_file(SELF)},
              {"path": str(INF7_CASES.relative_to(REPO)), "sha256": sha256_file(INF7_CASES)}]  # fmt: skip
    records_dir = Path(args.records_dir) if os.path.isabs(args.records_dir) else REPO / args.records_dir
    mtree = measurement_tree("HEAD")
    if not smoke:  # clarification 2 (1): one measurement tree across the step
        check_prior_trees(records_dir, mtree)
    j0doc: dict[str, Any] | None = None
    if args.j0:
        p = REPO / args.j0 if not os.path.isabs(args.j0) else Path(args.j0)
        if not smoke:  # clarification 2 (2): the J0 reference is a BOUND record of the tracked dir
            j0doc = load_bound_j0(args.j0, records_dir)
        else:
            j0doc = json.loads(p.read_text())
        inputs.append({"path": str(args.j0), "sha256": sha256_file(p)})
    derived = (j0doc or {}).get("j0_derived")
    if job in (2, 6) and not derived and not smoke:
        raise SystemExit(f"refused: {args.job} needs --j0 (h*, B_max)")
    refs_refused: list[str] = []
    ctx = Ctx(D, cache, out_dir / f"{args.job}-work", table_id, [*b1_refs(), *load_refs(records_dir, refs_refused)])
    rec = base_record(args.job, args.attempt, args, D, sha, dirty, tree, table_id, inputs)
    rec["scripts_tree_sha256"] = mtree["scripts_tree_sha256"]
    rec["j0_path"] = args.j0
    rec["refs_refused"] = refs_refused  # tracked records not used as projection references, with the reason
    rec["cap_h"] = JOB_CAP_H_J0 if job == 0 else JOB_CAP_H.get(job)
    rec["projection_h"] = JOB_PROJECTION_H.get(job)
    rec["validate_only"] = bool(args.validate_only)
    if smoke:
        rec["smoke"] = True
        rec["label"] = LABEL + "; SANDBOX SMOKE, NOT A CALIBRATION RECORD"
    t_start = time.perf_counter()
    points: list[dict[str, Any]] = []
    seeds: list[dict[str, Any]] = []
    rec["points"], rec["seeds"] = points, seeds
    if job == 0:
        derived = j0_derive(D, cache, ctx.workroot, table_id)
        rec["j0_derived"] = derived
        cells = [(j, pt) for j in J0_JOBS for pt in JOBS[j]] + [(2, pt) for pt in J0_COVERAGE]
    else:
        if job == 1:
            raise SystemExit("J1 runs with benchmarks/transport/bench_ion_nuclear.py")
        cells = [(job, pt) for pt in JOBS[job]]
        if smoke:
            cells = [(job, smoke_point(JOBS[job][args.point]))]
    cap_s = (JOB_CAP_H_J0 if job == 0 else (JOB_CAP_H.get(job) or J9_CAP_MAX_H)) * 3600
    if job == 9:  # unreachable for --smoke (refused above)
        rate = next((r for r in ctx.refs if r["key"] == ["CF-D", "warp-cpu", "float64", ""] and r["n"] == 10**5), None)
        ok, why = j9_allowed(cum_h, (rate["n"] / rate["wall"]) if rate else None)
        rec["j9_gate"] = {"allowed": ok, "reason": why}
        if not ok:
            cells = []
            rec["status"] = "NOT_RUNNABLE"
    deadline = t_start + cap_s
    any_failed = False
    for j, pt0 in cells:
        pt = resolve_point(pt0, derived)
        info = {"job": f"J{j}", **({"coverage": True} if pt.label == LABEL_COVERAGE else {})} if job == 0 else {}
        if not isinstance(pt.n, int) or (pt.n_batches == "BMAX"):
            res: dict[str, Any] = {"n": pt.n, "n_batches": None, "budget": None, "accumulator_bytes": None, "batches_fallback": None,
                   "batches_rule": None, "eff_digest": None, "projected_s": None,
                   "refusal": {"rule": "a", "class": "NotResolved", "message": "J0 value unavailable (h* or B_max null)"}}  # fmt: skip
            points.append(point_record(pt, info, res, [], "NOT_RUNNABLE", table_id, D.EVIDENCE_TABLE_ID))
            continue
        wd = ctx.workroot / f"j{j}p{pt.p}"
        vf = make_validate_fn(D, pt, seed(j, pt.p, pt.runs[0][0] if pt.runs else 0), wd, cache, table_id)
        refs = list(ctx.refs)

        def rate_fn(q: Point, refs: list[dict[str, Any]] = refs) -> float | None:
            return projected_wall(q, refs)

        res = runnable(pt, vf, rate_fn if job != 0 else None,
                       max(deadline - time.perf_counter(), 0.0),
                       (args.budget_hours - cum_h) * 3600 - (time.perf_counter() - t_start))  # fmt: skip
        if not res["runnable"]:
            points.append(point_record(pt, info, res, [], "NOT_RUNNABLE", table_id, D.EVIDENCE_TABLE_ID))
        elif job == 0:
            points.append(point_record(pt, info, res, [], "VALIDATE_OK", table_id, D.EVIDENCE_TABLE_ID))
        else:
            pres = dataclasses.replace(pt, n_batches=res["n_batches"])
            runs, status = run_point_runs(ctx, job, pres, res, args.attempt, wd, deadline)
            any_failed |= status == "FAILED"
            points.append(point_record(pres, info, res, runs, status, table_id, D.EVIDENCE_TABLE_ID))
            for r in runs:
                seeds.append({"p": pt.p, "r": r["r"], "attempt": args.attempt, "seed": r["seed"], "kind": r["kind"],
                              "status": "smoke-not-consumed" if smoke else "consumed"})  # fmt: skip
            for r in runs:
                if r.get("wall_seconds"):
                    ctx.refs.append({"key": [pt.workload, pt.backend, pt.precision, pt.variant], "n": res["n"],
                                     "wall": r["wall_seconds"], "grid_mm": pt.grid_mm, "n_batches": res["n_batches"],
                                     "origin": "measured"})  # fmt: skip
        out_dir.mkdir(parents=True, exist_ok=True)
        write_partial(partial, {**rec, "partial": True})
    rec["job_wall_seconds"] = time.perf_counter() - t_start
    proj = rec["projection_h"]
    rec["ratio_to_projection"] = (rec["job_wall_seconds"] / 3600 / proj) if proj else None
    if "status" not in rec:
        rec["status"] = "FAILED-SMOKE" if smoke else ("FAILED" if any_failed else "RECORDED")  # a smoke is never RECORDED
        rec["smoke_child_failed"] = any_failed if smoke else None
    write_once(final, rec)
    partial.unlink(missing_ok=True)
    print(f"{args.job}: {rec['status']} in {rec['job_wall_seconds']:.1f} s -> {final}  {FOOTER}")
    if job == 0:
        print(json.dumps({k: v for k, v in (derived or {}).items() if k != "probes"}))
    return 0


# -- ledger / summarize --------------------------------------------------------------------------------
def planned_ledger() -> dict[str, Any]:
    return {"schema": "ionmc-perf-calib-ledger-1", "family": "perfcal1", "base": SEED_BASE,
            "rule": "seed = base + 1000 j + 10 p + r; retry r + 5",
            "validate_only": "J0 draws no seed: a validate-only config carries the seed of the cell it checks, "
            "validate consumes no randomness, so that seed is NOT drawn (validate-only, not drawn)",
            "entries": [{**e, "status": "planned", "run_id": None, "record": None} for e in all_seeds()],
            "footer": FOOTER}  # fmt: skip


# -- measurement tree, signed host-run records, bind (A-10 clarification 2) -------------------------------
def _git(*args: str) -> bytes:
    """Read-only git in the repository; refuses on a non-zero exit."""
    r = subprocess.run(["git", *args], cwd=REPO, capture_output=True, check=False)
    if r.returncode != 0:
        raise SystemExit(f"refused: git {' '.join(args)} failed: {r.stderr.decode(errors='replace').strip()}")
    return r.stdout


def measurement_tree(rev: str = "HEAD") -> dict[str, str]:
    """The measurement-tree digests of commit ``rev`` (clarification 2 (1)): ``src_ionmc_tree`` = the git tree
    id of ``src/ionmc``; ``scripts_tree_sha256`` = sha256 over the lines ``f"{path}\\0{sha256(blob)}\\n"`` of
    the committed bytes of ``SCRIPT_RELS`` in sorted path order."""
    h = hashlib.sha256()
    for rel in sorted(SCRIPT_RELS):
        h.update(f"{rel}\0{hashlib.sha256(_git('show', f'{rev}:{rel}')).hexdigest()}\n".encode())
    return {"src_ionmc_tree": _git("rev-parse", f"{rev}:src/ionmc").decode().strip(),
            "scripts_tree_sha256": h.hexdigest()}  # fmt: skip


def _tree_of(rec: dict[str, Any]) -> dict[str, Any]:
    return {"src_ionmc_tree": rec.get("src_ionmc_tree"), "scripts_tree_sha256": rec.get("scripts_tree_sha256")}


def check_prior_trees(records_dir: Path, current: dict[str, str]) -> None:
    """Refuse when any bound record (success or FAILED attempt) of the tracked dir states measurement-tree digests
    other than ``current``."""
    for f in sorted(records_dir.glob("J*.json")) if records_dir.is_dir() else []:
        if not (RECORD_RE.fullmatch(f.name) or FAILED_RE.fullmatch(f.name)):
            continue
        rec = json.loads(f.read_text())
        if rec.get("run_id") and _tree_of(rec) != current:
            raise SystemExit(f"refused: bound record {f.name} has measurement tree {_tree_of(rec)}, the current "
                             f"one is {current} (A-10 clarification 2 (1); the step is void)")  # fmt: skip


# Every field ``bind`` adds to the published record; the tracked record without them is byte-identical (``dumps``)
# to the published record whose digest the signed output manifest attests (REVIEW-6ca2893f F3).
BIND_FIELDS = ("run_id", "host_record_sha256", "signed_duration_seconds", "published_sha256", "output_manifest_sha256",
               "published_manifest", "bind_inventory_id", "bind_inventory_sha256")  # fmt: skip
CUM_TOL_H = 0.005 + 1e-9  # the %.2f rounding of --cumulative-hours in the canonical argv


def body_sha256(rec: dict[str, Any]) -> str:
    """sha256 of ``dumps`` of ``rec`` with ``BIND_FIELDS`` removed: the bytes of the published record it was
    bound from (``dumps`` is the serialization that wrote it)."""
    return hashlib.sha256(dumps({k: v for k, v in rec.items() if k not in BIND_FIELDS}).encode()).hexdigest()


def manifest_digest(entries: dict[str, str]) -> str:
    """The host runner's ``output_manifest_sha256`` reproduced from a published-manifest entry map alone
    (``{"<root>/<path in the run dir>": file sha256}``, as ``r2_io.published_manifest`` returns it): sha256 over the
    sorted lines ``"<path>\\0<sha256>\\n"`` (``host_runner.output_manifest_sha256``; the published path is the
    ``outputs/`` path under its publish root). ``bind`` cross-checks it against ``r2_io.published_manifest``."""
    lines = "".join(f"{rel}\0{entries[rel]}\n" for rel in sorted(entries))
    return hashlib.sha256(lines.encode("utf-8")).hexdigest()


def _manifest_map_ok(pm: Any) -> bool:
    return (isinstance(pm, dict) and bool(pm) and all(isinstance(k, str) and isinstance(v, str)
            and re.fullmatch(r"[0-9a-f]{64}", v) for k, v in pm.items()))  # fmt: skip


def pinned_trust() -> dict[str, dict[str, str]]:
    """The committed trust file at HEAD, after checking that the verifier modules on disk equal their HEAD
    blobs (as ``v3009_driver.pinned_trust`` of the B1 flow)."""
    for rel in VERIFIER_RELS:
        if (REPO / rel).read_bytes() != _git("show", f"HEAD:{rel}"):
            raise SystemExit(f"refused: verifier module {rel} differs from its HEAD blob")
    data = json.loads(_git("show", f"HEAD:{TRUST_REL}"))
    return {sg: {e["key_id"]: e["public_key"] for e in ents} for sg, ents in data.items()}


def _hrr() -> Any:
    if str(REPO) not in sys.path:
        sys.path.insert(0, str(REPO))
    return importlib.import_module("infrastructure.validation.host_run_records")


def _r2_io() -> Any:
    return _load_path("r2_io", REPO / "validation" / "scripts" / "ion_em" / "r2_io.py")


def _is_pos_finite(x: Any) -> bool:
    return isinstance(x, int | float) and not isinstance(x, bool) and math.isfinite(x) and x > 0


def check_host_record(hr: dict[str, Any], run_id: str, code_sha: str, argv: list[str], trust: dict[str, Any],
                      manifest_sha256: str | None) -> float:  # fmt: skip
    """Every clarification-2 (1) check of one signed host-run record; returns its signed ``duration_seconds``.

    Attestation against ``trust`` bound to (task, sha, run id[, output manifest]) through
    ``host_run_records.verify_run_record``; ``argv`` exactly equal (interpreter, script, subcommand included);
    exit code 0; succeeded; not timed out; clean before and after; committed state unchanged; ``sha`` and
    ``sha_after`` equal to the job's commit; a positive finite duration. Refuses with SystemExit."""
    status, why = _hrr().verify_run_record(hr, TASK_ID, code_sha, run_id, trust,
                                           expected_output_manifest_sha256=manifest_sha256)  # fmt: skip
    if status != "verified":
        raise SystemExit(f"refused: host-run record {run_id} is {status}: {why}")
    if hr.get("argv") != argv:
        raise SystemExit(f"refused: host run {run_id} argv {hr.get('argv')} is not exactly the canonical {argv}")
    code = hr.get("exit_code")
    checks = (("exit_code == 0", code == 0 and not isinstance(code, bool)), ("succeeded", hr.get("succeeded") is True),
              ("not timed_out", hr.get("timed_out") is False), ("dirty_before false", hr.get("dirty_before") is False),
              ("dirty_after false", hr.get("dirty_after") is False),
              ("committed_state_unchanged", hr.get("committed_state_unchanged") is True),
              ("sha == sha_after == code_sha", hr.get("sha") == code_sha and hr.get("sha_after") == code_sha))  # fmt: skip
    for what, ok in checks:
        if not ok:
            raise SystemExit(f"refused: host run {run_id} fails {what}")
    dur = hr.get("duration_seconds")
    if not _is_pos_finite(dur):
        raise SystemExit(f"refused: host run {run_id} duration_seconds {dur!r} is not positive and finite")
    return float(dur)  # type: ignore[arg-type]  # _is_pos_finite checked it


def derived_cumulative_hours(records_dir: Path, host_records: Path | None = None,
                             trust: dict[str, Any] | None = None) -> float:  # fmt: skip
    """The step's cumulative signed host hours: the sum of ``signed_duration_seconds`` of every bound tracked
    record of ``records_dir``, FAILED attempts included (each re-verified by ``verify_bound`` /
    ``verify_failed_bound``) / 3600. Refuses an unbound or misnamed record and a run id bound twice (A-10 (6),
    clarification 2 (3); REVIEW-6ca2893f F2, REVIEW-b9828aea F2)."""
    trust = trust if trust is not None else pinned_trust()
    total, rids = 0.0, set()
    for f in sorted(records_dir.glob("J*.json")) if records_dir.is_dir() else []:
        if f.name.endswith((".partial.json", ".validate-only.json")):
            continue
        rec = json.loads(f.read_text())
        if FAILED_RE.fullmatch(f.name):
            if f.name != failed_name(str(rec.get("job")), rec.get("attempt", 0)) or rec.get("run_id") in rids:
                raise SystemExit(f"refused: {f.name} is misnamed or its run id is bound twice")
            total += verify_failed_bound(rec, host_records, trust)["signed_duration_seconds"]
            rids.add(rec["run_id"])
            continue
        if not RECORD_RE.fullmatch(f.name) or f.name != record_name(str(rec.get("job")), rec.get("attempt", 0)):
            raise SystemExit(f"refused: {f.name} is not a <job>-attempt-<n>.json record of its own (job, attempt)")
        if rec.get("run_id") in rids:
            raise SystemExit(f"refused: run id {rec.get('run_id')} is bound twice")
        res = verify_bound(rec, host_records, trust)
        rids.add(rec["run_id"])
        total += res["signed_duration_seconds"]
    return total / 3600


def check_cumulative(supplied: float, records_dir: Path, host_records: Path | None = None,
                     trust: dict[str, Any] | None = None) -> float:  # fmt: skip
    """Refuse unless the supplied ``--cumulative-hours`` equals the derived value up to its %.2f rounding;
    returns the derived value (the one the ceiling, the J9 rule and the cap projections use)."""
    derived = derived_cumulative_hours(records_dir, host_records, trust)
    if not (isinstance(supplied, int | float) and abs(float(supplied) - derived) <= CUM_TOL_H):
        raise SystemExit(f"refused: --cumulative-hours {supplied!r} differs from the derived signed cumulative hours "
                         f"{derived:.6f} (pass {derived:.2f}; A-10 clarification 2 (3))")  # fmt: skip
    return derived


def canonical_argv_of(rec: dict[str, Any]) -> list[str]:
    """The canonical invocation a job record implies (job, attempt, cumulative hours in, J0 path)."""
    try:
        return expected_argv(str(rec["job"]), int(rec["attempt"]), float(rec["cumulative_hours_in"]), rec.get("j0_path"),
                             rec["host_runs_total"], rec["inventory_id"])  # fmt: skip
    except (KeyError, TypeError, ValueError) as exc:
        raise SystemExit(f"refused: record {rec.get('job')}/{rec.get('attempt')} has no canonical argv: {exc}") from exc


def verify_bound(rec: dict[str, Any], host_records: Path | None = None, trust: dict[str, Any] | None = None,
                 samples_root: Path | None = None) -> dict[str, Any]:  # fmt: skip
    """Re-verify a tracked bound record against its materialized signed host-run record
    (``<host_records>/<run_id>.json``; refused when missing): file digest = ``host_record_sha256``, every check
    of ``check_host_record`` (with the stored ``output_manifest_sha256`` as the signed manifest identity) and
    signed duration = ``signed_duration_seconds``. The seal (REVIEW-6ca2893f F3, REVIEW-b9828aea F1): (a)
    ``body_sha256(rec)`` = ``published_sha256``; (b) the retained ``published_manifest`` entry of the record path =
    ``published_sha256`` and ``manifest_digest(published_manifest)`` = ``output_manifest_sha256`` = the signed
    record's ``output_manifest_sha256`` (so the seal needs no generated RUN directory); (c) in addition, when the
    published outputs of the run are reachable under ``samples_root`` (default the repository), their manifest
    equals the retained one. Returns ``{"host_record", "signed_duration_seconds", "manifest_seal"}``."""
    rid, hsha = rec.get("run_id"), rec.get("host_record_sha256")
    if not (isinstance(rid, str) and RUN_ID_RE.fullmatch(rid) and isinstance(hsha, str)):
        raise SystemExit("refused: record has no binding (run_id / host_record_sha256)")
    psha, msha = rec.get("published_sha256"), rec.get("output_manifest_sha256")
    if not all(isinstance(x, str) and re.fullmatch(r"[0-9a-f]{64}", x) for x in (psha, msha)):
        raise SystemExit(f"refused: binding of {rid} has no published_sha256 / output_manifest_sha256")
    if body_sha256(rec) != psha:
        raise SystemExit(f"refused: the tracked record bound to {rid} differs from its published record "
                         "(published_sha256 seal)")  # fmt: skip
    pm: Any = rec.get("published_manifest")
    name = record_name(str(rec.get("job")), rec.get("attempt", 0))
    if not _manifest_map_ok(pm):
        raise SystemExit(f"refused: binding of {rid} retains no published_manifest entry map")
    if pm.get(f"{DEFAULT_OUT_REL}/{name}") != psha:
        raise SystemExit(f"refused: the retained published_manifest entry of {name} differs from published_sha256 "
                         f"(manifest entry mismatch, {rid})")  # fmt: skip
    if manifest_digest(pm) != msha:
        raise SystemExit(f"refused: the retained published_manifest of {rid} does not reproduce "
                         "output_manifest_sha256 (manifest digest mismatch)")  # fmt: skip
    f = (host_records or HOST_RECORDS) / f"{rid}.json"
    if not f.is_file():
        raise SystemExit(f"refused: the signed host-run record of {rid} is not materialized at {f}")
    if sha256_file(f) != hsha:
        raise SystemExit(f"refused: {f.name} does not match host_record_sha256 of the binding")
    hr = json.loads(f.read_text())
    dur = check_host_record(hr, rid, str(rec.get("code_sha")), canonical_argv_of(rec),
                            trust if trust is not None else pinned_trust(), msha)  # fmt: skip
    if dur != rec.get("signed_duration_seconds"):
        raise SystemExit(f"refused: signed_duration_seconds of the binding differs from the signed record of {rid}")
    root = samples_root or REPO
    if any((root / r / rid).exists() or (root / r / rid).is_symlink()
           for r in ("validation/generated", "benchmarks/generated")):  # fmt: skip
        try:
            digest, files = _r2_io().published_manifest(root, rid)
        except Exception as exc:  # noqa: BLE001  (RecordError of the reproducer)
            raise SystemExit(f"refused: published outputs of {rid} unreadable: {exc}") from exc
        if digest != msha or files != pm:
            raise SystemExit(f"refused: the published outputs of {rid} do not match the binding's manifest seal")
        seal = "retained manifest reproduces the signed digest; published outputs reachable and equal"
    else:
        seal = (f"retained manifest reproduces the signed digest; published outputs of {rid} not reachable under "
                f"{root}")  # fmt: skip
    return {"host_record": hr, "signed_duration_seconds": dur, "manifest_seal": seal}


def load_bound_j0(j0_path: str, records_dir: Path, host_records: Path | None = None,
                  trust: dict[str, Any] | None = None) -> dict[str, Any]:  # fmt: skip
    """The J0 reference of J2/J6/J9: ``<RESULTS_REL>/J0-attempt-<n>.json`` in the tracked dir, bound."""
    name = Path(j0_path).name
    if j0_path != f"{RESULTS_REL}/{name}" or not re.fullmatch(r"J0-attempt-[12]\.json", name):
        raise SystemExit(f"refused: --j0 must be {RESULTS_REL}/J0-attempt-<n>.json (got {j0_path})")
    f = records_dir / name
    if not f.is_file():
        raise SystemExit(f"refused: the J0 record {f} is not in the tracked results dir")
    doc = json.loads(f.read_text())
    verify_bound(doc, host_records, trust)
    return doc  # type: ignore[no-any-return]


# -- FAILED attempts (A-10 (6)(ii), clarification 2 (3); REVIEW-b9828aea F2) --------------------------------------
def failed_name(job: str, attempt: int) -> str:
    """``<job>-attempt-<n>.failed.json``: the tracked binding of a FAILED attempt (no metrics; signed time only)."""
    return f"{job}-attempt-{attempt}.failed.json"


def check_failed_host_record(hr: dict[str, Any], run_id: str, code_sha: str, argvs: list[list[str]],
                             trust: dict[str, Any]) -> float:  # fmt: skip
    """The checks of a signed host-run record of a FAILED attempt; returns its signed ``duration_seconds``.

    Attestation bound to (task, sha, run id) as ``check_host_record`` (no output manifest: a failed run may publish
    none); ``argv`` exactly equal to one of the canonical ``argvs``; a failure (exit code nonzero, timed out, or not
    succeeded); clean before; ``sha`` = ``code_sha``; a positive finite duration. Refuses with SystemExit."""
    status, why = _hrr().verify_run_record(hr, TASK_ID, code_sha, run_id, trust)
    if status != "verified":
        raise SystemExit(f"refused: host-run record {run_id} is {status}: {why}")
    if hr.get("argv") not in argvs:
        raise SystemExit(f"refused: host run {run_id} argv {hr.get('argv')} is not exactly a canonical {argvs}")
    code = hr.get("exit_code")
    failed = ((isinstance(code, int) and not isinstance(code, bool) and code != 0) or hr.get("timed_out") is True
              or hr.get("succeeded") is False)  # fmt: skip
    if not failed:
        raise SystemExit(f"refused: host run {run_id} is not a failure (exit 0, succeeded, not timed out): use `bind`")
    if hr.get("dirty_before") is not False:
        raise SystemExit(f"refused: host run {run_id} fails dirty_before false")
    if hr.get("sha") != code_sha:
        raise SystemExit(f"refused: host run {run_id} sha {hr.get('sha')} is not the measurement commit {code_sha}")
    dur = hr.get("duration_seconds")
    if not _is_pos_finite(dur):
        raise SystemExit(f"refused: host run {run_id} duration_seconds {dur!r} is not positive and finite")
    return float(dur)  # type: ignore[arg-type]  # _is_pos_finite checked it


def _stderr_tail(hr: dict[str, Any]) -> str:
    s = hr.get("stderr")
    return s[-STDERR_TAIL_CHARS:] if isinstance(s, str) else ""


def verify_failed_bound(rec: dict[str, Any], host_records: Path | None = None,
                        trust: dict[str, Any] | None = None) -> dict[str, Any]:  # fmt: skip
    """Re-verify a tracked FAILED-attempt binding (``verify_bound`` minus the success and manifest checks): schema,
    status FAILED, no metrics, file digest = ``host_record_sha256``, ``check_failed_host_record`` against the
    canonical argv the record implies, and the copied signed fields (duration, exit code, timed out, succeeded,
    stderr tail) equal to the signed record's. Returns ``{"host_record", "signed_duration_seconds"}``."""
    rid, hsha = rec.get("run_id"), rec.get("host_record_sha256")
    if not (isinstance(rid, str) and RUN_ID_RE.fullmatch(rid) and isinstance(hsha, str)):
        raise SystemExit("refused: failed-attempt record has no binding (run_id / host_record_sha256)")
    if rec.get("schema") != FAILED_SCHEMA or rec.get("status") != "FAILED" or "points" in rec or "metrics" in rec:
        raise SystemExit(f"refused: the failed-attempt binding of {rid} is not a {FAILED_SCHEMA} FAILED record")
    f = (host_records or HOST_RECORDS) / f"{rid}.json"
    if not f.is_file():
        raise SystemExit(f"refused: the signed host-run record of {rid} is not materialized at {f}")
    if sha256_file(f) != hsha:
        raise SystemExit(f"refused: {f.name} does not match host_record_sha256 of the failed-attempt binding")
    hr = json.loads(f.read_text())
    dur = check_failed_host_record(hr, rid, str(rec.get("code_sha")), [canonical_argv_of(rec)],
                                   trust if trust is not None else pinned_trust())  # fmt: skip
    if dur != rec.get("signed_duration_seconds"):
        raise SystemExit(f"refused: signed_duration_seconds of the failed binding differs from the signed record of {rid}")
    for k in ("exit_code", "timed_out", "succeeded"):
        if rec.get(k) != hr.get(k):
            raise SystemExit(f"refused: {k} of the failed binding differs from the signed record of {rid}")
    if rec.get("stderr_tail") != _stderr_tail(hr):
        raise SystemExit(f"refused: stderr_tail of the failed binding differs from the signed record of {rid}")
    return {"host_record": hr, "signed_duration_seconds": dur}


def check_attempt(job: str, attempt: int, records_dir: Path, host_records: Path | None = None,
                  trust: dict[str, Any] | None = None) -> None:  # fmt: skip
    """A-10 (6)(ii): at most two attempts per job; attempt 2 only after a BOUND failed attempt 1 (re-verified);
    an attempt already bound (success or failure) is never run or bound again."""
    if attempt not in (1, 2) or isinstance(attempt, bool):
        raise SystemExit(f"refused: {job} attempt {attempt}: at most two attempts per job (A-10 (6)(ii))")
    for nm in (record_name(job, attempt), failed_name(job, attempt)):
        if (records_dir / nm).exists():
            raise SystemExit(f"refused: {job} attempt {attempt} is already bound ({nm})")
    if attempt == 2:
        f1 = records_dir / failed_name(job, 1)
        if not f1.is_file():
            raise SystemExit(f"refused: {job} attempt 2 needs a bound failed attempt 1 ({f1.name}; A-10 (6)(ii))")
        verify_failed_bound(json.loads(f1.read_text()), host_records, trust)


def _bound_run_ids(records_dir: Path) -> set[str]:
    out = set()
    for f in sorted(records_dir.glob("J*.json")) if records_dir.is_dir() else []:
        rid = json.loads(f.read_text()).get("run_id")
        if isinstance(rid, str):
            out.add(rid)
    return out


def _is_calibration_argv(argv: Any) -> bool:
    """An argv that runs a calibration script of this step (``run`` of ``CAL_SCRIPT_RELS``)."""
    return isinstance(argv, list) and "run" in argv and any(isinstance(a, str) and a.endswith(CAL_SCRIPT_RELS)
                                                            for a in argv)  # fmt: skip


def _attest_mod() -> Any:
    """The shared attestation module (``infrastructure/experiment_v3/attest.py``, pinned to its HEAD blob by
    ``pinned_trust``): ``classify_record`` verifies the canonical JSON of a record without its ``attestation``."""
    if str(REPO) not in sys.path:
        sys.path.insert(0, str(REPO))
    return importlib.import_module("infrastructure.experiment_v3.attest")


def host_inventory(host_records: Path | None = None, trust: dict[str, Any] | None = None) -> dict[str, dict[str, Any]]:
    """The materialized signed host-run records keyed by run id, EVERY one verified before use (clarification 3 (3),
    REVIEW-be2a56b9 F2): the pinned ``host_run_records.verify_run_record`` against ``trust`` (default: the committed
    trust) with task id V3-009, run id = the file stem and the record's own signed ``sha``; no duplicate run ids. An
    unreadable or unverifiable record refuses the step with its reason."""
    hosts = host_records or HOST_RECORDS
    files = sorted(hosts.glob("*.json")) if hosts.is_dir() else []
    if not files:
        return {}
    trust = trust if trust is not None else pinned_trust()
    out: dict[str, dict[str, Any]] = {}
    for f in files:
        try:
            hr = json.loads(f.read_text())
        except (OSError, ValueError) as exc:
            raise SystemExit(f"refused: materialized host-run record {f.name} is unreadable: {exc}") from exc
        if not isinstance(hr, dict) or not RUN_ID_RE.fullmatch(f.stem):
            raise SystemExit(f"refused: materialized host-run record {f.name} is not a <run_id>.json record object")
        status, why = _attest_mod().classify_record(hr, trust, _hrr().SIGNER)  # the attestation reason first
        if status == "verified":
            status, why = _hrr().verify_run_record(hr, TASK_ID, str(hr.get("sha")), f.stem, trust)
        if status != "verified":
            raise SystemExit(f"refused: materialized host-run record {f.name} is {status}: {why}")
        if f.stem in out:  # unreachable for distinct file names; kept as the stated rule
            raise SystemExit(f"refused: run id {f.stem} is materialized twice")
        out[f.stem] = hr
    return out


def argv_host_runs_total(argv: Any) -> int | None:
    """The ``--host-runs-total`` value of a signed argv (None when absent or not a decimal integer)."""
    if not isinstance(argv, list) or "--host-runs-total" not in argv:
        return None
    i = argv.index("--host-runs-total")
    v = argv[i + 1] if i + 1 < len(argv) else None
    return int(v) if isinstance(v, str) and re.fullmatch(r"0|[1-9][0-9]*", v) else None


def argv_inventory_id(argv: Any) -> str | None:
    """The ``--inventory`` validation id of a signed argv (None when absent or malformed)."""
    if not isinstance(argv, list) or "--inventory" not in argv:
        return None
    i = argv.index("--inventory")
    v = argv[i + 1] if i + 1 < len(argv) else None
    return v if isinstance(v, str) and VAL_ID_RE.fullmatch(v) else None


def _head_sha() -> str:
    return _git("rev-parse", "HEAD").decode().strip()


def load_inventory(validation_id: str, root: Path | None = None, trust: dict[str, Any] | None = None) -> dict[str, Any]:
    """Load and verify the signed inventory ``<root>/<validation_id>.json`` (default root ``INVENTORY_DIR``;
    clarification 3 (1)): attestation by signer validation-manager against ``trust`` (default: the committed trust)
    through the shared ``attest.classify_record``; ``validation_id``, ``task_id`` V3-009, suite
    ``v3-009-perfcal-inventory``, status passed, a 40-hex ``git_sha``; ``details.inventory`` = ``total_runs`` (int
    >= 0) and ``records`` = ``[[run_id, record_sha256], ...]`` strictly sorted by run id, ``total_runs`` = their
    number. Returns ``{"validation_id", "inventory_sha256" (file bytes), "git_sha", "recorded_at_utc",
    "total_runs", "records" ({run_id: record_sha256})}``. Refuses with SystemExit."""
    if not (isinstance(validation_id, str) and VAL_ID_RE.fullmatch(validation_id)):
        raise SystemExit(f"refused: --inventory {validation_id!r} is not a VAL-... validation id")
    f = (root or INVENTORY_DIR) / f"{validation_id}.json"
    if not f.is_file():
        raise SystemExit(f"refused: the signed inventory {validation_id} is not at {f} (copy the record there)")
    raw = f.read_bytes()
    try:
        rec = json.loads(raw)
    except ValueError as exc:
        raise SystemExit(f"refused: inventory {validation_id} is unreadable: {exc}") from exc
    if not isinstance(rec, dict):
        raise SystemExit(f"refused: inventory {validation_id} is not a record object")
    status, why = _attest_mod().classify_record(rec, trust if trust is not None else pinned_trust(), INVENTORY_SIGNER)
    if status != "verified":
        raise SystemExit(f"refused: inventory {validation_id} is {status}: {why}")
    for field, want in (("validation_id", validation_id), ("task_id", TASK_ID), ("suite", INVENTORY_SUITE),
                        ("status", "passed")):  # fmt: skip
        if rec.get(field) != want:
            raise SystemExit(f"refused: inventory {validation_id} {field} is {rec.get(field)!r}, expected {want!r}")
    sha = rec.get("git_sha")
    if not (isinstance(sha, str) and re.fullmatch(r"[0-9a-f]{40}", sha)):
        raise SystemExit(f"refused: inventory {validation_id} git_sha {sha!r} is not a 40-hex commit")
    det = rec.get("details")
    inv = det.get("inventory") if isinstance(det, dict) else None
    total = inv.get("total_runs") if isinstance(inv, dict) else None
    pairs = inv.get("records") if isinstance(inv, dict) else None
    if not (isinstance(total, int) and not isinstance(total, bool) and total >= 0 and isinstance(pairs, list)):
        raise SystemExit(f"refused: inventory {validation_id} details.inventory has no total_runs / records")
    ok = all(isinstance(p, list) and len(p) == 2 and isinstance(p[0], str) and RUN_ID_RE.fullmatch(p[0])
             and isinstance(p[1], str) and re.fullmatch(r"[0-9a-f]{64}", p[1]) for p in pairs)  # fmt: skip
    if not ok or any(a[0] >= b[0] for a, b in zip(pairs, pairs[1:], strict=False)):
        raise SystemExit(f"refused: inventory {validation_id} records are not strictly sorted [run_id, sha256] pairs")
    if total != len(pairs):
        raise SystemExit(f"refused: inventory {validation_id} count mismatch: total_runs {total}, {len(pairs)} listed")
    return {"validation_id": validation_id, "inventory_sha256": hashlib.sha256(raw).hexdigest(), "git_sha": sha,
            "recorded_at_utc": rec.get("recorded_at_utc"), "total_runs": total, "records": {p[0]: p[1] for p in pairs}}  # fmt: skip


def check_inventory(inv: dict[str, Any], host_records: Path | None, expected_sha: str,
                    trust: dict[str, Any] | None = None) -> dict[str, dict[str, Any]]:  # fmt: skip
    """Clarification 3 (2): the inventory was recorded at ``expected_sha`` (HEAD of the step / the run's
    ``code_sha``); ``total_runs`` = the listed pairs = the materialized records (each verified by ``host_inventory``);
    the materialized set = the listed set; every materialized file's sha256(bytes) = its listed digest. Returns the
    verified materialized records."""
    vid = inv["validation_id"]
    if inv["git_sha"] != expected_sha:
        raise SystemExit(f"refused: inventory {vid} was recorded at {inv['git_sha']}, the step's commit is {expected_sha}")
    hosts = host_records or HOST_RECORDS
    mat = host_inventory(hosts, trust)
    listed = inv["records"]
    missing, extra = sorted(set(listed) - set(mat)), sorted(set(mat) - set(listed))
    if missing:
        raise SystemExit(f"refused: archive not fully materialized: inventory {vid} lists {missing}, not materialized")
    if extra:
        raise SystemExit(f"refused: inventory stale: materialized {extra} not listed in inventory {vid}")
    if not inv["total_runs"] == len(listed) == len(mat):
        raise SystemExit(f"refused: inventory {vid} count mismatch: total_runs {inv['total_runs']}, "
                         f"{len(listed)} listed, {len(mat)} materialized")  # fmt: skip
    for rid, want in listed.items():
        if sha256_file(hosts / f"{rid}.json") != want:
            raise SystemExit(f"refused: materialized {rid}.json digest mismatch with inventory {vid}")
    return mat


def check_superset(newer: dict[str, Any], older: dict[str, Any]) -> None:
    """Monotone inventories (clarification 3 (2)): every (run_id, record_sha256) of ``older`` is in ``newer``."""
    lost = sorted(r for r, d in older["records"].items() if newer["records"].get(r) != d)
    if lost:
        raise SystemExit(f"refused: inventory {newer['validation_id']} is not a superset of the earlier inventory "
                         f"{older['validation_id']} (missing or changed: {lost})")  # fmt: skip


def referenced_inventories(records_dir: Path, root: Path | None = None,
                           trust: dict[str, Any] | None = None) -> list[dict[str, Any]]:  # fmt: skip
    """Every inventory referenced by a bound record of ``records_dir`` (``inventory_id`` of the run,
    ``bind_inventory_id`` of the binding), loaded and verified; each stored digest must equal the file's."""
    out: dict[str, dict[str, Any]] = {}
    for f in sorted(records_dir.glob("J*.json")) if records_dir.is_dir() else []:
        if f.name.endswith((".partial.json", ".validate-only.json")):
            continue
        rec = json.loads(f.read_text())
        if not rec.get("run_id"):
            continue  # unbound: refused by every consumer of bound records
        for idk, shak in (("inventory_id", "inventory_sha256"), ("bind_inventory_id", "bind_inventory_sha256")):
            vid = rec.get(idk)
            inv = out.get(vid) if isinstance(vid, str) else None
            inv = inv or load_inventory(str(vid), root, trust)
            if inv["inventory_sha256"] != rec.get(shak):
                raise SystemExit(f"refused: {f.name} {shak} differs from the signed inventory {vid}")
            out[inv["validation_id"]] = inv
    return list(out.values())


def check_bind_inventory(run_id: str, host_runs_total: Any, seen: Any, run_inventory_id: Any, run_inventory_sha: Any,
                         bind_inventory_id: str, results: Path, host_records: Path | None, trust: dict[str, Any],
                         inventory_root: Path | None, head: str,
                         run_sha: str) -> tuple[dict[str, Any], dict[str, Any]]:  # fmt: skip
    """``bind``/``bind-failed`` (clarification 3 (2)): the run's own inventory verifies, was recorded at the run's
    exact clean commit ``run_sha`` (the signed host record's ``sha``), states N =
    ``host_runs_total``, does not list the run and (success) lists exactly ``seen``; the bind inventory verifies at
    ``head`` against the materialized records, lists the run (recorded after it) and is a superset of the run's and
    of every inventory referenced by the bound records. Returns (run inventory, bind inventory)."""
    if not (isinstance(host_runs_total, int) and not isinstance(host_runs_total, bool) and host_runs_total >= 0):
        raise SystemExit(f"refused: the run of {run_id} states no host_runs_total ({host_runs_total!r})")
    run_inv = load_inventory(run_inventory_id, inventory_root, trust)
    if run_inventory_sha is not None and run_inv["inventory_sha256"] != run_inventory_sha:
        raise SystemExit(f"refused: inventory_sha256 of {run_id} differs from the signed inventory {run_inventory_id}")
    if run_inv["git_sha"] != run_sha:
        raise SystemExit(f"refused: inventory {run_inventory_id} of {run_id} was recorded at {run_inv['git_sha']}, "
                         f"not at the run's commit {run_sha}")  # fmt: skip
    if run_inv["total_runs"] != host_runs_total:
        raise SystemExit(f"refused: host_runs_total {host_runs_total} of {run_id} differs from total_runs of its "
                         f"inventory {run_inventory_id}")  # fmt: skip
    if run_id in run_inv["records"]:
        raise SystemExit(f"refused: run {run_id} is among the host runs its own job saw before it started")
    if seen is not None:
        if not (isinstance(seen, list) and all(isinstance(x, str) for x in seen) and seen == sorted(set(seen))
                and len(seen) == host_runs_total):  # fmt: skip
            raise SystemExit(f"refused: host_run_ids_seen of {run_id} is not {host_runs_total} sorted distinct ids")
        if run_id in seen:
            raise SystemExit(f"refused: run {run_id} is among the host runs its own job saw before it started")
        if seen != sorted(run_inv["records"]):
            raise SystemExit(f"refused: host_run_ids_seen of {run_id} differs from its inventory {run_inventory_id}")
    bind_inv = load_inventory(bind_inventory_id, inventory_root, trust)
    if run_id not in bind_inv["records"]:
        raise SystemExit(f"refused: run {run_id} is not listed in inventory {bind_inventory_id} (record the inventory "
                         "after the run)")  # fmt: skip
    check_inventory(bind_inv, host_records, head, trust)
    for older in (run_inv, *referenced_inventories(results, inventory_root, trust)):
        check_superset(bind_inv, older)
    return run_inv, bind_inv


def unbound_calibration_runs(host_records: Path | None = None, records_dir: Path | None = None,
                             trust: dict[str, Any] | None = None) -> list[str]:  # fmt: skip
    """Run ids of the materialized (verified) signed host-run records of this task whose argv runs a calibration
    script of this step (``run`` of ``CAL_SCRIPT_RELS``) but that are bound neither as success nor as failure in
    ``records_dir``: signed time the 8.0 h ceiling would not count (A-10 (6), clarification 2 (3))."""
    bound = _bound_run_ids(records_dir or RESULTS)
    return [rid for rid, hr in host_inventory(host_records, trust).items()
            if _is_calibration_argv(hr.get("argv")) and rid not in bound]  # fmt: skip


def host_preflight(job: str, attempt: int, records_dir: Path, host_records: Path | None = None,
                   trust: dict[str, Any] | None = None, *, host_runs_total: Any, inventory_id: Any,
                   inventory_root: Path | None = None, head: str | None = None) -> tuple[list[str], dict[str, Any]]:  # fmt: skip
    """Before a host calibration job starts (clarification 3 (2)): the signed inventory FIRST (``load_inventory``),
    ``--host-runs-total`` N = its ``total_runs``, ``check_inventory`` at HEAD (every materialized record verified,
    sets and digests equal), monotone over every inventory of the bound records; then the attempt rule and no
    unaccounted signed calibration time. Returns (the sorted run ids seen, the inventory)."""
    if not (isinstance(host_runs_total, int) and not isinstance(host_runs_total, bool) and host_runs_total >= 0):
        raise SystemExit(f"refused: --host-runs-total {host_runs_total!r} is required (the authoritative V3-009 "
                         "host-run count from list_host_run_records)")  # fmt: skip
    trust = trust if trust is not None else pinned_trust()
    inv = load_inventory(inventory_id, inventory_root, trust)
    if host_runs_total != inv["total_runs"]:
        raise SystemExit(f"refused: --host-runs-total {host_runs_total} differs from total_runs {inv['total_runs']} "
                         f"of inventory {inventory_id}")  # fmt: skip
    mat = check_inventory(inv, host_records, head or _head_sha(), trust)
    for older in referenced_inventories(records_dir, inventory_root, trust):
        check_superset(inv, older)
    check_attempt(job, attempt, records_dir, host_records, trust)
    bad = unbound_calibration_runs(host_records, records_dir, trust)
    if bad:
        raise SystemExit(f"refused: signed calibration host runs bound neither as success nor as failure: {bad} "
                         "(`bind` or `bind-failed` them first; A-10 (6))")  # fmt: skip
    return sorted(mat), inv


def bind_failed(job: str, attempt: int, run_id: str, results: Path | None = None, host_records: Path | None = None,
                trust: dict[str, Any] | None = None, head: str | None = None, *, inventory_id: str,
                inventory_root: Path | None = None) -> Path:  # fmt: skip
    """Bind the signed host-run record of a FAILED attempt into the tracked ``<job>-attempt-<n>.failed.json`` (status
    FAILED, run id, host record digest, signed duration, exit code / timed out / succeeded, stderr tail; no metrics)
    and mark the attempt's planned seeds consumed. The run's SHA must be HEAD (the measurement commit) and its argv
    exactly the canonical invocation at the derived cumulative hours and its signed ``--host-runs-total`` N (the
    bound J0 record for J2/J6/J9) with its signed ``--inventory``; ``inventory_id`` is the bind inventory
    (``check_bind_inventory``; clarification 3). J0 draws no seeds: its failed binding needs no ledger entry and
    states ``seeds: []``, ``seedless: true`` (REVIEW-467ac7ec F2)."""
    results = results or RESULTS
    host_records = host_records or HOST_RECORDS
    if not RUN_ID_RE.fullmatch(run_id):
        raise SystemExit(f"refused: invalid run id {run_id!r}")
    trust = trust if trust is not None else pinned_trust()
    name = failed_name(job, attempt)
    dest = results / name
    check_attempt(job, attempt, results, host_records, trust)
    ledger_path = results / LEDGER_NAME
    if not ledger_path.is_file():
        raise SystemExit(f"refused: no tracked seed ledger {ledger_path} (create it with `ledger --out`)")
    ledger = json.loads(ledger_path.read_text())
    if run_id in _bound_run_ids(results) or any(e.get("run_id") == run_id for e in ledger["entries"]):
        raise SystemExit(f"refused: run id {run_id} is already bound")
    hr_file = host_records / f"{run_id}.json"
    if not hr_file.is_file():
        raise SystemExit(f"refused: the signed host-run record of {run_id} is not materialized at {hr_file}")
    hr = json.loads(hr_file.read_text())
    head = head or _git("rev-parse", "HEAD").decode().strip()
    derived = derived_cumulative_hours(results, host_records, trust)
    j0s: list[str | None] = [None]
    if job in ("J2", "J6", "J9"):
        j0s = [f"{RESULTS_REL}/J0-attempt-{n}.json" for n in (1, 2) if (results / f"J0-attempt-{n}.json").is_file()]
    n_total, run_inv_id = argv_host_runs_total(hr.get("argv")), argv_inventory_id(hr.get("argv"))
    if n_total is None or run_inv_id is None:
        raise SystemExit(f"refused: host run {run_id} argv carries no canonical --host-runs-total / --inventory")
    argvs = [expected_argv(job, attempt, derived, j0, n_total, run_inv_id) for j0 in j0s]
    dur = check_failed_host_record(hr, run_id, head, argvs, trust)
    run_inv, bind_inv = check_bind_inventory(run_id, n_total, None, run_inv_id, None, inventory_id, results,
                                             host_records, trust, inventory_root, head, hr["sha"])  # fmt: skip
    j0 = j0s[argvs.index(hr["argv"])]
    if j0 is not None:
        load_bound_j0(j0, results, host_records, trust)
    tree = measurement_tree(head)
    check_prior_trees(results, tree)
    hits = [e for e in ledger["entries"] if e["job"] == job and e["attempt"] == attempt]
    seedless = job == "J0"  # J0 draws no seed (A-10 (3)): no ledger entry exists or is required
    if seedless and hits:
        raise SystemExit(f"refused: the seed ledger lists seeds for {job}, which draws none")
    if not seedless and (not hits or any(e["status"] != "planned" for e in hits)):
        raise SystemExit(f"refused: the planned seeds of {job} attempt {attempt} are absent or already consumed")
    out = {"schema": FAILED_SCHEMA, "step": STEP, "job": job, "attempt": attempt, "status": "FAILED", "smoke": False,
           "dirty": False, "code_sha": head, **tree, "cumulative_hours_in": float(f"{derived:.2f}"),
           "cumulative_hours_derived": derived, "host_runs_total": n_total, "inventory_id": run_inv_id,
           "inventory_sha256": run_inv["inventory_sha256"], "bind_inventory_id": inventory_id,
           "bind_inventory_sha256": bind_inv["inventory_sha256"], "j0_path": j0, "run_id": run_id,
           "seeds": [{k: e[k] for k in ("p", "r", "attempt", "seed")} for e in hits], "seedless": seedless,
           "host_record_sha256": sha256_file(hr_file), "signed_duration_seconds": dur,
           "exit_code": hr.get("exit_code"), "timed_out": hr.get("timed_out"), "succeeded": hr.get("succeeded"),
           "stderr_tail": _stderr_tail(hr), "label": "FAILED attempt; signed time counted; no metrics; never a target "
           "input", "footer": FOOTER}  # fmt: skip
    write_once(dest, out)
    for e in hits:
        e.update(status="consumed", run_id=run_id, record=name, record_sha256=sha256_file(dest))
    ledger_path.write_text(dumps(ledger))
    return dest


def bind(job: str, attempt: int, run_id: str, results: Path | None = None, host_records: Path | None = None,
         samples_root: Path | None = None, trust: dict[str, Any] | None = None,
         current_tree: dict[str, str] | None = None, *, inventory_id: str, inventory_root: Path | None = None,
         head: str | None = None) -> Path:  # fmt: skip
    """A-10 clarification 2 (1): bind (job, attempt) to the signed host run ``run_id`` and copy its published
    record ``benchmarks/generated/<run_id>/perf-calibration-1/<job>-attempt-<n>.json`` (bytes equal to the
    published-manifest entry the signed record attests) to the tracked ``<results>/<job>-attempt-<n>.json``
    with ``run_id``, ``host_record_sha256``, ``signed_duration_seconds``, ``published_sha256``; write-once; marks
    the record's seeds consumed in the tracked seed ledger. ``inventory_id`` = the signed inventory recorded at HEAD
    after the run (``check_bind_inventory``; stored as ``bind_inventory_id`` / ``bind_inventory_sha256``;
    clarification 3). Nothing is written unless every check passes."""
    results = results or RESULTS
    host_records = host_records or HOST_RECORDS
    root = samples_root or REPO
    if not RUN_ID_RE.fullmatch(run_id):
        raise SystemExit(f"refused: invalid run id {run_id!r}")
    name = record_name(job, attempt)
    dest = results / name
    if dest.exists():
        raise SystemExit(f"refused: {dest} exists (write-once)")
    ledger_path = results / LEDGER_NAME
    if not ledger_path.is_file():
        raise SystemExit(f"refused: no tracked seed ledger {ledger_path} (create it with `ledger --out`)")
    ledger = json.loads(ledger_path.read_text())
    for f in sorted(results.glob("J*.json")):
        if json.loads(f.read_text()).get("run_id") == run_id:
            raise SystemExit(f"refused: run id {run_id} is already bound ({f.name})")
    if any(e.get("run_id") == run_id for e in ledger["entries"]):
        raise SystemExit(f"refused: run id {run_id} is already used in the seed ledger")
    trust = trust if trust is not None else pinned_trust()
    check_attempt(job, attempt, results, host_records, trust)
    pub = root / "benchmarks" / "generated" / run_id / STEP / name
    if not pub.is_file():
        raise SystemExit(f"refused: the published record {pub} is missing")
    try:
        digest, files = _r2_io().published_manifest(root, run_id)
    except Exception as exc:  # noqa: BLE001  (RecordError of the reproducer)
        raise SystemExit(f"refused: published outputs of {run_id} unreadable: {exc}") from exc
    content_sha = sha256_file(pub)
    if manifest_digest(files) != digest:
        raise SystemExit(f"refused: manifest_digest does not reproduce r2_io.published_manifest for {run_id}")
    if files.get(f"{DEFAULT_OUT_REL}/{name}") != content_sha:
        raise SystemExit(f"refused: {name} differs from (or is absent in) the published manifest of {run_id}")
    rec = json.loads(pub.read_text())
    if (rec.get("schema") != SCHEMA or rec.get("job") != job or rec.get("attempt") != attempt or rec.get("smoke")
            or rec.get("dirty") is not False or not re.fullmatch(r"[0-9a-f]{40}", str(rec.get("code_sha")))):
        raise SystemExit(f"refused: {name} is not a clean {SCHEMA} record of {job} attempt {attempt}")  # fmt: skip
    hr_file = host_records / f"{run_id}.json"
    if not hr_file.is_file():
        raise SystemExit(f"refused: the signed host-run record of {run_id} is not materialized at {hr_file}")
    hr = json.loads(hr_file.read_text())
    dur = check_host_record(hr, run_id, rec["code_sha"], canonical_argv_of(rec), trust, digest)
    _, bind_inv = check_bind_inventory(run_id, rec.get("host_runs_total"), rec.get("host_run_ids_seen"),
                                       rec.get("inventory_id"), rec.get("inventory_sha256"), inventory_id, results,
                                       host_records, trust, inventory_root, head or _head_sha(),
                                       hr["sha"])  # fmt: skip
    derived = check_cumulative(rec.get("cumulative_hours_in"), results, host_records, trust)
    rd = rec.get("cumulative_hours_derived")
    if not (isinstance(rd, int | float) and not isinstance(rd, bool) and abs(rd - derived) <= 1e-9):
        raise SystemExit(f"refused: {name} states cumulative_hours_derived {rd!r}, the bound records give {derived}")
    tree = _tree_of(rec)
    if tree != measurement_tree(rec["code_sha"]):
        raise SystemExit(f"refused: {name} states measurement tree {tree}, its commit has another")
    if tree != (current_tree if current_tree is not None else measurement_tree("HEAD")):
        raise SystemExit(f"refused: {name} measurement tree differs from the current commit's")
    check_prior_trees(results, tree)
    if rec.get("j0_path") is not None:
        load_bound_j0(rec["j0_path"], results, host_records, trust)
        ins = {i.get("path"): i.get("sha256") for i in rec.get("inputs", [])}
        if ins.get(rec["j0_path"]) != sha256_file(results / Path(rec["j0_path"]).name):
            raise SystemExit(f"refused: {name} declares a J0 input digest other than the tracked J0 record's")
    drawn = {(s["p"], s["r"], s["attempt"]): s["seed"] for s in rec.get("seeds", []) if s.get("status") == "consumed"}
    hits = [e for e in ledger["entries"] if e["job"] == job and (e["p"], e["r"], e["attempt"]) in drawn]
    if len(hits) != len(drawn) or any(drawn[(e["p"], e["r"], e["attempt"])] != e["seed"] for e in hits):
        raise SystemExit(f"refused: the seeds of {name} are not the planned ledger seeds")
    if any(e["status"] != "planned" for e in hits):
        raise SystemExit(f"refused: a seed of {name} is already consumed in the ledger")
    out = {**rec, "run_id": run_id, "host_record_sha256": sha256_file(hr_file), "signed_duration_seconds": dur,
           "published_sha256": content_sha, "output_manifest_sha256": digest, "published_manifest": dict(files),
           "bind_inventory_id": inventory_id, "bind_inventory_sha256": bind_inv["inventory_sha256"]}  # fmt: skip
    if set(out) - set(rec) != set(BIND_FIELDS) or body_sha256(out) != content_sha:
        raise SystemExit(f"refused: {name} already carries binding fields or does not reserialize to its bytes")
    write_once(dest, out)
    for e in hits:
        e.update(status="consumed", run_id=run_id, record=name, record_sha256=sha256_file(dest))
    ledger_path.write_text(dumps(ledger))
    return dest


def not_measured_entries(records: Path, host_records: Path | None = None,
                         trust: dict[str, Any] | None = None) -> list[dict[str, Any]]:  # fmt: skip
    """Explicit not-measured python points N >= 1e5 (clarification 1 (3)): a labelled projection from the measured
    python rate of the same (workload, backend) only; no target, no seed."""
    refs = load_refs(records, None, host_records, trust)
    out = []
    for wl, variant, n in NOT_MEASURED_PY:
        pt = Point(0, wl, "python", variant, "float64", n, 2.0, None, "31|33", ((1, "single"),))
        proj = projected_wall(pt, refs)
        out.append({"workload": wl, "backend": "python", "variant": variant, "n": n, "status": "NOT_MEASURED",
                    "target": None, "projected_wall_seconds": proj,
                    "projection_label": ("projection from the measured python rate of this step; not measured; "
                                         "never feeds a target" if proj is not None else
                                         "no measured python rate of this workload in this step; no projection"),
                    "reason": "python points at N >= 1e5 are not measured (A-10 (3))"})  # fmt: skip
    return out


def summarize(records: Path, host_records: Path | None = None, trust: dict[str, Any] | None = None,
              generated: Path | None = None, *, inventory_id: str, inventory_root: Path | None = None,
              head: str | None = None) -> dict[str, Any]:  # fmt: skip
    """A-10 clarification 2 (3): the step summary from the tracked BOUND records only. Each record is re-verified
    against its materialized signed host-run record; only the signed ``duration_seconds`` enter the cumulative
    hours; refuses an unbound record, a run id bound twice, and any job record of the step (generated dir or
    published host outputs under ``generated``) that has no tracked binding. REVIEW-467ac7ec F1: the bound
    records' ``host_runs_total`` are non-decreasing in start order (increasing derived cumulative hours) and every
    materialized calibration run is seen by a bound job or bound itself; stores ``host_runs_total_final``.
    Clarification 3 (2): the final signed inventory ``inventory_id`` verifies at HEAD against the materialized
    records, is a superset of every inventory the bound records reference and lists every bound run; stores
    ``inventory_final_id`` / ``inventory_final_sha256``."""
    trust = trust if trust is not None else pinned_trust()
    jobs, nr, cum = [], [], 0.0
    failed: list[dict[str, Any]] = []
    rids: dict[str, str] = {}
    order: list[tuple[float, int, str]] = []  # (cumulative_hours_derived, host_runs_total, file) per bound record
    seen_ids: set[str] = set()
    for f in sorted(records.glob("J*.json")):
        if f.name.endswith((".partial.json", ".validate-only.json")):
            continue
        rec = json.loads(f.read_text())
        if FAILED_RE.fullmatch(f.name):  # a bound FAILED attempt: its signed time counts (A-10 (6))
            if f.name != failed_name(str(rec.get("job")), rec.get("attempt", 0)):
                raise SystemExit(f"refused: {f.name} is not the failed-attempt binding of its own (job, attempt)")
            if rec.get("run_id") in rids:
                raise SystemExit(f"refused: run id {rec.get('run_id')} is bound twice ({rids[rec['run_id']]}, {f.name})")
            dur = verify_failed_bound(rec, host_records, trust)["signed_duration_seconds"]
            rids[rec["run_id"]] = f.name
            order.append((float(rec.get("cumulative_hours_derived", -1.0)), rec["host_runs_total"], f.name))
            cum += dur / 3600
            failed.append({"job": rec["job"], "attempt": rec["attempt"], "run_id": rec["run_id"],
                           "host_record_sha256": rec["host_record_sha256"], "signed_duration_seconds": dur,
                           "host_wall_h": dur / 3600, "status": "FAILED", "exit_code": rec.get("exit_code"),
                           "host_runs_total": rec["host_runs_total"],
                           "timed_out": rec.get("timed_out"), "succeeded": rec.get("succeeded"),
                           "code_sha": rec.get("code_sha"), **_tree_of(rec), "record_sha256": sha256_file(f)})  # fmt: skip
            continue
        if rec.get("smoke"):
            raise SystemExit(f"refused: {f.name} is a sandbox smoke record, not a calibration record")
        if not RECORD_RE.fullmatch(f.name) or f.name != record_name(str(rec.get("job")), rec.get("attempt", 0)):
            raise SystemExit(f"refused: {f.name} is not a <job>-attempt-<n>.json record of its own (job, attempt)")
        if not rec.get("run_id"):
            raise SystemExit(f"refused: {f.name} has no binding (run `bind` first)")
        if rec["run_id"] in rids:
            raise SystemExit(f"refused: run id {rec['run_id']} is bound twice ({rids[rec['run_id']]}, {f.name})")
        rids[rec["run_id"]] = f.name
        verify_bound(rec, host_records, trust)
        seen = rec.get("host_run_ids_seen")
        if not (isinstance(seen, list) and all(isinstance(x, str) for x in seen)):
            raise SystemExit(f"refused: {f.name} states no host_run_ids_seen (REVIEW-467ac7ec F1)")
        if rec["run_id"] in seen or len(set(seen)) != rec.get("host_runs_total"):
            raise SystemExit(f"refused: {f.name} host_run_ids_seen contradicts its run id or host_runs_total")
        seen_ids.update(seen)
        order.append((float(rec.get("cumulative_hours_derived", -1.0)), rec["host_runs_total"], f.name))
        h = float(rec["signed_duration_seconds"]) / 3600  # the signed wall only
        cum += h
        pts = rec.get("points", [])
        for pt in pts:
            if pt["status"] == "NOT_RUNNABLE" and pt.get("refusal"):
                nr.append({"job": rec["job"], "p": pt["p"], **pt["refusal"]})
        jobs.append({"job": rec["job"], "attempt": rec["attempt"], "run_id": rec["run_id"],
                     "host_record_sha256": rec["host_record_sha256"], "signed_duration_seconds": rec["signed_duration_seconds"],
                     "host_wall_h": h, "status": rec["status"], "code_sha": rec.get("code_sha"), **_tree_of(rec),
                     "host_runs_total": rec["host_runs_total"],
                     "n_recorded": sum(p["status"] == "RECORDED" for p in pts),
                     "n_not_runnable": sum(p["status"] == "NOT_RUNNABLE" for p in pts),
                     "n_failed": sum(p["status"] == "FAILED" for p in pts), "record_sha256": sha256_file(f)})  # fmt: skip
    gen = generated if generated is not None else GEN_ROOT
    bound = {f"{j['job']}-attempt-{j['attempt']}.json" for j in (*jobs, *failed)}
    for f in sorted([*gen.glob(f"{STEP}/J*.json"), *gen.glob(f"RUN-*/{STEP}/J*.json")]):
        if RECORD_RE.fullmatch(f.name) and f.name not in bound and not json.loads(f.read_text()).get("smoke"):
            raise SystemExit(f"refused: job record {f} has no tracked binding (clarification 2 (3))")
    if len({json.dumps(_tree_of(j), sort_keys=True) for j in (*jobs, *failed)}) > 1:
        raise SystemExit("refused: the bound records state more than one measurement tree (the step is void)")
    order.sort()
    for (_, n0, f0), (_, n1, f1) in zip(order, order[1:], strict=False):
        if n1 < n0:
            raise SystemExit(f"refused: host_runs_total decreases in start order ({f0}: {n0}, {f1}: {n1}); "
                             "inventory stale")  # fmt: skip
    final = load_inventory(inventory_id, inventory_root, trust)
    inv = check_inventory(final, host_records, head or _head_sha(), trust)
    for older in referenced_inventories(records, inventory_root, trust):
        check_superset(final, older)
    unlisted = sorted(set(rids) - set(final["records"]))
    if unlisted:
        raise SystemExit(f"refused: bound runs not listed in the final inventory {inventory_id}: {unlisted}")
    missing = sorted(r for r, hr in inv.items() if _is_calibration_argv(hr.get("argv")) and r not in seen_ids | set(rids))
    if missing:
        raise SystemExit(f"refused: materialized calibration host runs neither seen by a bound job nor bound: {missing}")
    return {"schema": "ionmc-perf-calib-summary-1", "jobs": jobs, "failed_attempts": failed,
            "cumulative_host_h": cum, "host_runs_total_final": len(inv), "inventory_final_id": inventory_id,
            "inventory_final_sha256": final["inventory_sha256"], "not_runnable": nr,
            "not_measured": not_measured_entries(records, host_records, trust), "label": LABEL, "footer": FOOTER}  # fmt: skip


# -- CLI ------------------------------------------------------------------------------------------------
def dry_run_lines() -> Iterator[str]:
    yield "J0 validate-only probe (no transport, no seed drawn): cells below + bisections h*_2mm, h*_4mm, B_max_31, B_max_33"
    for j in J0_JOBS:
        for pt in JOBS[j]:
            yield f"J0 validate J{j}p{pt.p} {pt.workload} {pt.backend} {pt.variant or '-'} n={pt.n} B={pt.n_batches}"
    for pt in J0_COVERAGE:
        yield f"J0 validate J2p{pt.p} {pt.workload} {pt.backend} n={pt.n} B={pt.n_batches} (coverage; validate-only, outcome recorded; no seed)"
    for wl, var, n in NOT_MEASURED_PY:
        yield f"summary not-measured: {wl} python {var or '-'} n={n} (projection only; no target; no seed)"
    for j, pts in JOBS.items():
        for pt in pts:
            runs = " ".join(f"r{r}:{k}:{seed(j, pt.p, r)}" for r, k in pt.runs)
            yield (f"J{j} p{pt.p} {pt.workload} {pt.backend} {pt.precision} variant={pt.variant or '-'} n={pt.n} "
                   f"grid={pt.grid_mm} B={pt.n_batches} budget={pt.budget} gated={pt.j0_gated} runs=[{runs}]")  # fmt: skip


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--job", choices=[f"J{j}" for j in range(10)])
    r.add_argument("--attempt", type=int, choices=(1, 2), default=1)
    r.add_argument("--out", default=DEFAULT_OUT_REL)
    r.add_argument("--cumulative-hours", type=float, default=0.0)
    r.add_argument("--host-runs-total", type=int, default=None,
                   help="required on the host: the authoritative V3-009 host-run count before this job "
                   "(list_host_run_records), all of them materialized (REVIEW-467ac7ec F1)")
    r.add_argument("--inventory", default=None,
                   help="required on the host: validation id of the signed inventory recorded before this job "
                   "(.ionmc-cache/perfcal-inventory/<id>.json; A-10 clarification 3)")
    r.add_argument("--budget-hours", type=float, default=STEP_BUDGET_H)
    r.add_argument("--j0")
    r.add_argument("--records-dir", default=RESULTS_REL)
    r.add_argument("--cache-dir")
    r.add_argument("--validate-only", action="store_true")
    r.add_argument("--dry-run", action="store_true")
    r.add_argument("--smoke", action="store_true",
                   help="sandbox smoke; histories capped at 40, batches 2, grid 4 mm, one repeat per kind; record "
                   "status FAILED-SMOKE and smoke: true so it can never be mistaken for a calibration record; "
                   "refused when --out is a calibration results dir")
    r.add_argument("--point", type=int, help="with --smoke: index p of the frozen point of --job")
    c = sub.add_parser("_child")
    c.add_argument("--spec", required=True)
    lg = sub.add_parser("ledger")
    lg.add_argument("--out", required=True)
    bd = sub.add_parser("bind", help="verify the signed host-run record of one (job, attempt) and copy its record "
                        "into the tracked results dir (A-10 clarification 2 (1))")
    bd.add_argument("--job", required=True, choices=[f"J{j}" for j in range(10)])
    bd.add_argument("--attempt", type=int, choices=(1, 2), required=True)
    bd.add_argument("--run-id", required=True)
    bd.add_argument("--inventory", required=True, help="signed inventory recorded after the run (clarification 3)")
    bf = sub.add_parser("bind-failed", help="verify the signed host-run record of a FAILED attempt and bind its "
                        "signed time into the tracked <job>-attempt-<n>.failed.json (A-10 (6)(ii))")
    bf.add_argument("--job", required=True, choices=[f"J{j}" for j in range(10)])
    bf.add_argument("--attempt", type=int, choices=(1, 2), required=True)
    bf.add_argument("--run-id", required=True)
    bf.add_argument("--inventory", required=True, help="signed inventory recorded after the run (clarification 3)")
    cu = sub.add_parser("cumulative", help="print the derived signed cumulative hours of the bound records (the "
                        "--cumulative-hours value of the next job's canonical argv)")
    cu.add_argument("--records", default=RESULTS_REL)
    sm = sub.add_parser("summarize")
    sm.add_argument("--records", default=RESULTS_REL)
    sm.add_argument("--out", default=f"{RESULTS_REL}/summary.json")
    sm.add_argument("--inventory", required=True, help="the final signed inventory (clarification 3)")
    a = ap.parse_args(argv)
    if a.cmd == "_child":
        return child_main(a.spec)
    if a.cmd == "ledger":
        write_once(Path(a.out), planned_ledger())
        return 0
    if a.cmd == "bind":
        dest = bind(a.job, a.attempt, a.run_id, inventory_id=a.inventory)
        print(f"bound {a.job} attempt {a.attempt} to {a.run_id} -> {dest.relative_to(REPO)}  {FOOTER}")
        return 0
    if a.cmd == "bind-failed":
        dest = bind_failed(a.job, a.attempt, a.run_id, inventory_id=a.inventory)
        print(f"bound FAILED {a.job} attempt {a.attempt} to {a.run_id} -> {dest.relative_to(REPO)}  {FOOTER}")
        return 0
    if a.cmd == "cumulative":
        h = derived_cumulative_hours(REPO / a.records)
        print(json.dumps({"cumulative_hours_derived": h, "argv_value": f"{h:.2f}"}))
        return 0
    if a.cmd == "summarize":
        write_once(REPO / a.out, summarize(REPO / a.records, inventory_id=a.inventory))
        return 0
    if a.dry_run:
        print("\n".join(dry_run_lines()))
        print(FOOTER)
        return 0
    if a.job is None:
        raise SystemExit("refused: --job is required")
    if a.budget_hours > STEP_BUDGET_H:
        raise SystemExit("refused: --budget-hours above the 8.0 h ceiling")
    out = (REPO / a.out).resolve() if not os.path.isabs(a.out) else Path(a.out).resolve()
    if GEN_ROOT.resolve() not in (out, *out.parents):
        raise SystemExit(f"refused: --out must be under {GEN_ROOT}")
    a.out = str(out)
    if a.cache_dir:
        os.environ["IONMC_CACHE_DIR"] = str(Path(a.cache_dir).resolve())
    a.cumulative_hours_derived, a.host_run_ids_seen, a.inventory_sha256 = None, None, None
    if not a.validate_only and not a.smoke:  # a smoke runs in the sandbox on a dirty tree; its record says so
        host_gate()
        rd = Path(a.records_dir) if os.path.isabs(a.records_dir) else REPO / a.records_dir
        a.host_run_ids_seen, inv = host_preflight(a.job, a.attempt, rd, host_runs_total=a.host_runs_total,
                                                  inventory_id=a.inventory)  # fmt: skip
        a.inventory_sha256 = inv["inventory_sha256"]
        a.cumulative_hours_derived = check_cumulative(a.cumulative_hours, rd)
    return run_job(a)


if __name__ == "__main__":
    raise SystemExit(main())
