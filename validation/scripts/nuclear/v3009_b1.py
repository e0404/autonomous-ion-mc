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
import re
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
# A-13 item (12) / clarification 3: B1-R re-qualification of the rows that PASSED at attempt 1 on the M_K arm.
ION_CANDIDATES = ("none", "a12-k")
B1R_ROWS = (14, 17, 18, 19, 20)  # rows 15/16 (superseded PAR-STAT) are not re-run
B1R_SRC_TREE = "f272f9f96a68b1c45bab835561b75fe80cb76a0c"  # git rev-parse 5a0435ad:src/ionmc (clarification 3 (a))
B1R_SRC_CHANGE = "ea14b449..5a0435ad"
B1R_CAUSE = "A-13 selector commit, A-8 (d) condition (1)"
B1R_BUDGET_H = 4.0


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


def cause_path(attempt: int, root: Path) -> Path:
    return root / f"b1r-cause-attempt-{attempt}.json"


def ledger_doc(existing: dict[str, Any] | None = None, attempt: int = 1, root: Path | None = None,
               b1r: bool = False, ledger: LedgerSnapshot | None = None) -> dict[str, Any]:  # fmt: skip
    """Appends the planned entries of ``attempt`` (idempotent).  Attempt A > 1 only when the committed
    records show a FAIL of attempt A - 1 for at least one row.  ``b1r`` (A-13 item (12)) plans rows 14, 17,
    18, 19, 20 only (never the superseded rows 15/16): attempt 2 needs the committed cause record
    ``b1r-cause-attempt-2.json``; attempt A >= 3 (the failure-only gate, unchanged) needs that attempt-2 cause
    file and plans exactly the rows whose attempt-(A-1) a12-k record FAILED (rows that PASSED are not re-planned),
    none of which may have an attempt-A record."""
    root = B1_DIR if root is None else root
    if not 1 <= attempt <= MAX_ATTEMPT:
        raise SystemExit(f"refused: attempt {attempt} is outside 1..{MAX_ATTEMPT}")
    if b1r:
        if attempt < 2:
            raise SystemExit("refused: B1-R seeds start at attempt 2")
        if attempt == 2:
            if not cause_path(attempt, root).is_file():
                raise SystemExit(f"refused: no committed {cause_path(attempt, root).name}; B1-R seeds are not planned")
            rows = set(B1R_ROWS)
        else:
            rows = _b1r_retry_rows(attempt, root, ledger)
        new = [x for x in [*planned_entries(attempt), *planned_entries_b(attempt)] if x["r"] in rows]
    else:
        if attempt > 1 and cause_path(attempt, root).is_file():
            raise SystemExit(f"refused: {cause_path(attempt, root).name} exists; plan the seeds with --b1r")
        gate = ledger or LedgerSnapshot(root)
        if attempt > 1 and not any(attempt_failed(r, attempt - 1, root, gate) for r in ROWS):
            raise SystemExit(f"refused: no committed attempt-{attempt - 1} FAIL record of any row; "
                             f"attempt {attempt} seeds are not planned")  # fmt: skip
        new = [*planned_entries(attempt), *(planned_entries_b(attempt) if attempt == 1 else [])]
    entries = list(existing["entries"]) if existing else []
    have = {(x["seed"], x["attempt"]) for x in entries}
    for x in new:
        if (x["seed"], x["attempt"]) not in have:
            entries.append(x)
    return {"schema": 1, "family": "frag9", "base": BASE, "rows": [*ROWS, *ROWS_B], "entries": entries}


def cmd_ledger(attempt: int = 1, b1r: bool = False) -> int:
    if attempt > B1_CLOSED_ATTEMPT:
        raise SystemExit(f"refused: no seeds for attempt {attempt}: {B1_CLOSED}")
    ledger = LedgerSnapshot(B1_DIR)  # the one read of the committed ledger: pinned before it is extended
    ex = None
    if LEDGER_B1.is_file():
        try:
            ex = {"entries": ledger.entries()}
        except ValueError as e:
            raise SystemExit(f"refused: {e}") from None
    text = dumps(ledger_doc(ex, attempt, B1_DIR, b1r, ledger))
    # only the pinned bytes are ever written, also when no ledger file exists; checked before any write
    if sha256_bytes(text.encode()) != B1_LEDGER_SHA256:
        raise SystemExit(f"refused: this would write a seed ledger other than the pinned one: {B1_CLOSED}")
    B1_DIR.mkdir(parents=True, exist_ok=True)
    LEDGER_B1.write_text(text)
    print(f"wrote {B1_REL}/seed-ledger-b1.json (attempt {attempt})")
    return 0


def require_planned(row: int, attempt: int, seeds: list[int]) -> None:
    """Every seed a host command is about to use must be a planned entry of the committed ledger (the
    untimed PERF warm-up seed is shared by all attempts: any attempt's entry counts)."""
    if not LEDGER_B1.is_file():
        raise SystemExit("refused: no committed B1 seed ledger")
    try:
        ents = LedgerSnapshot(LEDGER_B1.parent).entries()  # pinned bytes only
    except ValueError as e:
        raise SystemExit(f"refused: {e}") from None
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
    cand = ["--ion-candidate", str(entry["ion_candidate"])] if entry.get("ion_candidate") else []
    if cmd == "par-fn-record":
        return [*base, "--attempt", a, *cand]
    if cmd == "par-hist":
        return [*base, "--case", entry["case"], "--attempt", a, *cand]
    if cmd == "par-stat":
        tail = ["--control", CONTROL] if entry.get("control") else []
        if entry.get("variant") == "b":
            tail = ["--variant", "b", *tail]
        return [*base, "--side", entry["side"], "--attempt", a, *tail, *cand]
    if cmd == "perf":
        return [*base, "--side", entry["side"], "--case", entry["case"], "--attempt", a, *cand]
    raise SystemExit(f"refused: {cmd!r} is not a host subcommand")


def src_tree(rev: str = "HEAD") -> str:
    r = subprocess.run(["git", "rev-parse", f"{rev}:src/ionmc"], cwd=ROOT, capture_output=True,
                       text=True, check=False)  # fmt: skip
    return r.stdout.strip()


# sha256 of the committed B1 files for which the seed ledger holds no digest: the perf-python records
# (their seed entries carry the perf-warp digest) and the grade files.
B1_PINNED_SHA256: dict[str, str] = {
    "perf-python-c400-attempt-1.json":
        "c6336bb0ca6da471e68460f8d63c6e788ba0bb200e7d9ba5d18b56efedd27904",
    "perf-python-he220-attempt-1.json":
        "2565e756b1d724323c6d72c7463c905d6f24a3580c15338c25d017aa39413096",
    "perf-python-o400-attempt-1.json":
        "81b3f7f5c5c72a282bf8403a50946d5dc4e20e8541c800bb3412c9c5ee584702",
    "perf-python-c400-attempt-2.json":
        "407efbe0eeef652a13f6870f728c810e2174f152bf4c6be77c286714eb6e3d5b",
    "perf-python-he220-attempt-2.json":
        "9676aac639fd885a9700c025477ae4a2a40a7542ade518bfc787471fc5f0fb40",
    "perf-python-o400-attempt-2.json":
        "1f265bc654dd1c68232b2c648662e0d3b8a7d2940ecf9eb64bfce17057db03f8",
    "par-stat-grade-attempt-1.json":
        "bc5139ffda767b2676d0c715f98a130354b49c062df6ff6745f03456d1ff30b9",
    "par-stat-b-grade-attempt-1.json":
        "8f0adf2f1a341c04fa9af2e1dee9a847e02291b5b412cf26e55cdadf1650633f",
    "par-stat-b-grade-attempt-2.json":
        "c8b8866f848f64858cb58ff6b3d0e45291b7d373f959093a955180b27a5899e2",
    "perf-grade-attempt-1.json":
        "0c2ff5ab5066bd382b6019879e20c1cae1f347cf4d3b2f72a3de258058c45645",
    "perf-grade-attempt-2.json":
        "672f145d7cb59cb8acdd6eeac92c197617bf871289818d161d1bd919ae2e9862",
}


_RECORD_NAME = re.compile(r"(par-hist|par-stat-b|par-stat|perf-python|perf-warp|par-fn)"
                          r"(?:-(he150|c250|o300|he220|c400|o400|python|warp-control|warp))?-attempt-(\d+)\.json")  # fmt: skip


# sha256 of the committed seed-ledger-b1.json (B1 closed at attempt 2; also bound by the campaign-3 PAR-HIST
# seed ledger).  Reopening B1 needs a dated plan amendment updating this value and ``B1_PINNED_SHA256``.
B1_LEDGER_SHA256 = "bef4deb31b80d9cc5c581290aeea8991fe559bcf68f4a2e162adcf66ce424132"
B1_CLOSED_ATTEMPT = 2  # the last attempt of the closed campaign
B1_CLOSED = ("the B1 campaign is closed at attempt 2; reopening B1 requires a dated plan amendment updating "
             "B1_LEDGER_SHA256 and B1_PINNED_SHA256")


class LedgerSnapshot:
    """One read of the seed ledger under ``root`` per operation: its bytes must hash to
    ``B1_LEDGER_SHA256`` before any entry is used; every check of the operation uses these entries."""

    def __init__(self, root: Path) -> None:
        self.root = root
        self._entries: list[Any] | None = None

    def entries(self) -> list[Any]:
        """The authenticated entries (read once); ``ValueError`` naming the defect otherwise."""
        if self._entries is None:
            bad = f"the seed ledger {LEDGER_B1.name} is missing or malformed"
            try:
                raw = (self.root / LEDGER_B1.name).read_bytes()
            except OSError:
                raise ValueError(bad) from None
            if sha256_bytes(raw) != B1_LEDGER_SHA256:
                raise ValueError(f"the seed ledger {LEDGER_B1.name} differs from B1_LEDGER_SHA256")
            try:
                got = json.loads(raw)["entries"]
            except (ValueError, KeyError, TypeError):
                raise ValueError(bad) from None
            if not isinstance(got, list):
                raise ValueError(bad)
            self._entries = got
        return self._entries

    def problem(self, name: str, raw: bytes) -> str | None:
        """``_ledger_problem`` of the record bytes ``raw`` against this snapshot."""
        try:
            entries = self.entries()
        except ValueError as e:
            return f"record {name}: {e}"
        return _ledger_problem(entries, name, raw)


def _ledger_problem(entries: list[Any], name: str, raw: bytes) -> str | None:
    """None if ``raw``, the bytes of record ``name`` that the caller is about to use, are the bytes the
    consumed ``entries`` of the authenticated seed ledger record (``record_sha256``), else the defect.  The
    ledger entries of a record are those of its row, attempt, case and control arm.  A ``perf-python``
    record shares its entries with the ``perf-warp`` record of the same case, whose digest they hold, so
    its consumed entries are required and its bytes must hash to its ``B1_PINNED_SHA256`` entry."""
    m = _RECORD_NAME.fullmatch(name)
    if m is None:
        return f"record {name} is not a B1 record name of the seed ledger"
    kind, part, attempt = m.group(1), m.group(2), int(m.group(3))
    case = part if kind == "par-hist" or kind.startswith("perf-") else None
    control = part == "warp-control"
    if kind.startswith("par-stat"):
        py_row, warp_row = (19, 20) if kind == "par-stat-b" else (15, 16)
        row = py_row if part == "python" else warp_row
    else:
        row = {"par-hist": 14, "par-fn": 18}.get(kind, 17)
    try:
        mine = [e for e in entries if e["r"] == row and e["attempt"] == attempt
                and (case is None or e["case"] == case)
                and (not kind.startswith("par-stat") or (e["control"] is not None) == control)]  # fmt: skip
    except (KeyError, TypeError):
        return f"record {name}: the seed ledger {LEDGER_B1.name} is missing or malformed"
    if not mine or any(e.get("status") != "consumed" for e in mine):
        return f"record {name} has no consumed seed-ledger entry"
    if kind == "perf-python":
        if name not in B1_PINNED_SHA256:
            return f"record {name} has no pinned sha256"
        if sha256_bytes(raw) != B1_PINNED_SHA256[name]:
            return f"record {name} differs from its pinned sha256"
        return None
    if any(e.get("record_sha256") != sha256_bytes(raw) for e in mine):
        return f"record {name} differs from the seed ledger record_sha256"
    return None


def _bound_json(root: Path, name: str, ledger: LedgerSnapshot | None = None) -> Any:
    """The record ``name`` parsed from one read whose bytes match the seed ledger; refused otherwise."""
    raw = (root / name).read_bytes()
    problem = (ledger or LedgerSnapshot(root)).problem(name, raw)
    if problem is not None:
        raise SystemExit(f"refused: {problem}")
    return json.loads(raw)


def _records_of(row: int, attempt: int, root: Path,
                ledger: LedgerSnapshot | None = None) -> list[dict[str, Any]]:  # fmt: skip
    ledger = ledger or LedgerSnapshot(root)
    recs = [_bound_json(root, f.name, ledger) for f in sorted(root.glob(f"{ROW_FILES[row]}*attempt-{attempt}.json"))
            if not f.name.endswith("grade-attempt-" + str(attempt) + ".json")]  # fmt: skip
    return [r for r in recs if r.get("row", row) == row]  # rows 15/16 share the par-stat- prefix


GRADE_FILES = {15: "par-stat-grade-attempt-{a}.json", 16: "par-stat-grade-attempt-{a}.json",
               17: "perf-grade-attempt-{a}.json", 19: "par-stat-b-grade-attempt-{a}.json",
               20: "par-stat-b-grade-attempt-{a}.json"}  # fmt: skip


# rows that share one grade file: the grade is validated against the records of BOTH rows
SHARED_GRADE_ROWS = {15: (15, 16), 16: (15, 16), 19: (19, 20), 20: (19, 20)}


def attempt_failed(row: int, attempt: int, root: Path,
                   ledger: LedgerSnapshot | None = None) -> bool:  # fmt: skip
    """FAIL of ``row`` at ``attempt``: rows 15/16/17/19/20 carry verdict RECORDED in the host records, the
    PASS/FAIL is in the committed grade record, read only after ``_evidence_problem`` (records AND the grade
    bound to them) is None; rows 14 and 18 carry it in the host record."""
    ledger = ledger or LedgerSnapshot(root)
    if row in GRADE_FILES:
        problem, grade = _evidence_gate(row, attempt, root, ledger)  # verdict of the checked bytes
        return problem is None and grade.get("verdict") == "FAIL"
    return any(r.get("verdict") == "FAIL" for r in _records_of(row, attempt, root, ledger))


def _grade_of(row: int, attempt: int, root: Path) -> dict[str, Any]:
    g = json.loads((root / GRADE_FILES[row].format(a=attempt)).read_text())
    assert isinstance(g, dict)
    return g


def _grade_binding_problem(row: int, attempt: int, root: Path,
                           ledger: LedgerSnapshot | None = None) -> str | None:  # fmt: skip
    """None if the grade file of ``row`` at ``attempt`` parses to an object bound to EVERY planned host record
    of the row, else the first defect naming the grade file and the field.  The bound keys are those the real
    writers emit: ``attempt`` and ``verdict`` (PASS/FAIL) for all; ``variant`` ("b" for rows 19/20, absent
    for 15/16/17); PAR-STAT rows: ``provenance`` code_sha / src_ionmc_tree / table_id equal to the records',
    ``provenance.ion_candidate`` equal to the records' arm (absent for arm none), ``provenance.eff_digest``
    equal to the python/warp records' and ``provenance.eff_digest_control`` to the control record's;
    PERF row 17: ``code_sha`` equal to the records' and ``cases`` keyed by exactly PERF_CASES, and
    ``provenance`` {src_ionmc_tree, table_id, ion_candidate ("none" for the default arm), code_sha,
    eff_digest {case: {python, warp}}} equal to EVERY planned PERF record.  Pre-B1-R schema exception: the
    committed attempt-1 PERF grade predates ``provenance`` (immutable); a grade WITHOUT it is accepted only at
    attempt 1 AND with every planned PERF record on arm "none" and ``table_id == D.EVIDENCE_TABLE_ID``
    (code_sha binds as above); at attempt >= 2 it is refused ("provenance missing").
    The grade shared by rows 15/16 (and by 19/20) is validated on EVERY read against the union of the
    planned records of both rows of the pair (python, warp, control), all of which must exist."""
    problem, g = _read_grade(row, attempt, root)
    return problem if problem is not None else _binding_of(row, attempt, root, g, ledger)


def _read_grade(row: int, attempt: int, root: Path) -> tuple[str | None, dict[str, Any]]:
    """One read of the grade file of ``row``: ``(problem, grade)``."""
    gname = GRADE_FILES[row].format(a=attempt)
    try:
        g = json.loads((root / gname).read_bytes())
    except (OSError, ValueError):
        return f"grade record {gname} is not valid JSON", {}
    if not isinstance(g, dict):
        return f"grade record {gname} is not a JSON object", {}
    return None, g


def _binding_of(row: int, attempt: int, root: Path, g: dict[str, Any],
                ledger: LedgerSnapshot | None = None) -> str | None:  # fmt: skip
    """The binding checks of ``_grade_binding_problem`` on the grade ``g`` already read."""
    ledger = ledger or LedgerSnapshot(root)
    gname = GRADE_FILES[row].format(a=attempt)
    if g.get("attempt") != attempt:
        return f"grade record {gname} field attempt is {g.get('attempt')!r}, expected {attempt!r}"
    want_variant = "b" if row in (19, 20) else None
    if g.get("variant") != want_variant:
        return f"grade record {gname} field variant is {g.get('variant')!r}, expected {want_variant!r}"
    if g.get("verdict") not in ("PASS", "FAIL"):
        return f"grade record {gname} field verdict is {g.get('verdict')!r}, expected 'PASS' or 'FAIL'"
    recs: dict[str, dict[str, Any]] = {}
    trees: set[str] = set()
    for r_of, n in [(r, m) for r in SHARED_GRADE_ROWS.get(row, (row,)) for m in planned_record_names(r, attempt)]:
        try:
            raw = (root / n).read_bytes()
            rec = json.loads(raw)
        except (OSError, ValueError):
            return f"grade record {gname} is bound to record {n}, which is missing or not valid JSON"
        problem = ledger.problem(n, raw)
        if problem is not None:
            return f"grade record {gname} is bound to record {n}: {problem}"
        if not isinstance(rec, dict):
            return f"grade record {gname} is bound to record {n}, which is not a JSON object"
        # every union member (both rows of a shared pair), not only the asking row's records
        for key, want in (("row", r_of), ("attempt", attempt)):
            if rec.get(key) != want:
                return f"grade record {gname} is bound to record {n} whose field {key} is {rec.get(key)!r}, expected {want!r}"
        tree = rec.get("src_ionmc_tree")
        if not isinstance(tree, str) or not tree:
            return f"grade record {gname} is bound to record {n} whose field src_ionmc_tree is {tree!r}"
        trees.add(tree)
        recs[n] = rec
    if len(trees) != 1:
        return f"grade record {gname} is bound to records carrying different src_ionmc_tree fields {sorted(trees)}"
    if row == 17:
        if not isinstance(g.get("cases"), dict) or sorted(g["cases"]) != sorted(PERF_CASES):
            return f"grade record {gname} field cases must have exactly the keys {sorted(PERF_CASES)}"
        for n, r in recs.items():
            if not isinstance(g.get("code_sha"), str) or g.get("code_sha") != r.get("code_sha"):
                return f"grade record {gname} field code_sha {g.get('code_sha')!r} != record {n} {r.get('code_sha')!r}"
        prov = g.get("provenance")
        if prov is None:
            legacy = attempt == 1 and all(
                arm_name(r) == "none" and r.get("table_id") == D.EVIDENCE_TABLE_ID for r in recs.values()
            )
            return None if legacy else f"grade record {gname} field provenance missing"
        if not isinstance(prov, dict):
            return f"grade record {gname} field provenance is not an object"
        for n, r in recs.items():
            for key in PROVENANCE_KEYS:
                if not isinstance(prov.get(key), str) or prov.get(key) != r.get(key):
                    return f"grade record {gname} field provenance.{key} {prov.get(key)!r} != record {n} {r.get(key)!r}"
            if prov.get("ion_candidate") != arm_name(r):
                return (f"grade record {gname} field provenance.ion_candidate {prov.get('ion_candidate')!r} "
                        f"!= record {n} arm {arm_name(r)!r}")  # fmt: skip
        effs = prov.get("eff_digest")
        for c in PERF_CASES:
            pair = effs.get(c) if isinstance(effs, dict) else None
            for side in ("python", "warp"):
                got = pair.get(side) if isinstance(pair, dict) else None
                want_d = recs[f"perf-{side}-{c}-attempt-{attempt}.json"].get("eff_digest")
                if not isinstance(got, str) or got != want_d:
                    return f"grade record {gname} field provenance.eff_digest.{c}.{side} {got!r} != record eff_digest {want_d!r}"
        return None
    prov = g.get("provenance")
    if not isinstance(prov, dict):
        return f"grade record {gname} field provenance is not an object"
    for n, r in recs.items():
        for key in PROVENANCE_KEYS:
            if not isinstance(prov.get(key), str) or prov.get(key) != r.get(key):
                return f"grade record {gname} field provenance.{key} {prov.get(key)!r} != record {n} {r.get(key)!r}"
        arm = arm_name(r)
        if prov.get("ion_candidate", "none") != arm:
            return (f"grade record {gname} field provenance.ion_candidate {prov.get('ion_candidate', 'none')!r} "
                    f"!= record {n} arm {arm!r}")  # fmt: skip
        dkey = "eff_digest_control" if "control" in n else "eff_digest"
        if not isinstance(prov.get(dkey), str) or prov.get(dkey) != r.get("eff_digest"):
            return f"grade record {gname} field provenance.{dkey} {prov.get(dkey)!r} != record {n} {r.get('eff_digest')!r}"
    return None


def _recompute_grade(row: int, attempt: int, root: Path,
                     ledger: LedgerSnapshot | None = None) -> dict[str, Any]:  # fmt: skip
    """The grade of ``row`` at ``attempt`` re-derived from the planned host records under ``root`` by the SAME
    grading function the CLI uses (``par_stat_grade`` for rows 15/16 (variant a) and 19/20 (variant b), over
    the union python / warp / warp-control; ``perf_grade`` for row 17), shaped as the committed grade file
    (``{"attempt", ["variant"], **grade}``) and JSON-normalised by ``dumps``.  Raises ``SystemExit`` (grader
    refusal) or a data error on records the grader cannot grade.  The only run-time input of the grader, the
    rebuild of the effective-configuration digest (needs the LV cache), is answered from the records' own
    ``eff_digest``; that digest is bound separately to the grade provenance by ``_grade_binding_problem``."""
    ledger = ledger or LedgerSnapshot(root)
    def load(n: str) -> dict[str, Any]:
        d = _bound_json(root, n, ledger)
        assert isinstance(d, dict)
        return d
    if row == 17:
        out = perf_grade({(s, c): load(f"perf-{s}-{c}-attempt-{attempt}.json")
                          for c in PERF_CASES for s in ("python", "warp")})  # fmt: skip
        full = {"attempt": attempt, **out}
    else:
        pre = "par-stat-b-" if row in (19, 20) else "par-stat-"
        py, w, c = (load(f"{pre}{s}-attempt-{attempt}.json") for s in ("python", "warp", "warp-control"))
        out = par_stat_grade(py, w, c, rebuild=lambda control: (c if control == CONTROL else py)["eff_digest"])
        full = {"attempt": attempt, **({"variant": "b"} if row in (19, 20) else {}), **out}
    norm = json.loads(dumps(full))
    assert isinstance(norm, dict)
    return norm


def _first_diff(a: Any, b: Any, path: str) -> str | None:
    """First key path at which ``a`` and ``b`` (JSON values) differ, else None."""
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b), key=str):
            if k not in a or k not in b:
                return f"{path}.{k}"
            d = _first_diff(a[k], b[k], f"{path}.{k}")
            if d:
                return d
        return None
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b)):
            d = _first_diff(x, y, f"{path}[{i}]")
            if d:
                return d
        return None
    return None if (type(a) is type(b) and a == b) else path


GRADE_IGNORED_KEYS = frozenset({"footer"})  # run-time text, not a result


def _grade_problem(row: int, attempt: int, root: Path,
                   ledger: LedgerSnapshot | None = None) -> str | None:  # fmt: skip
    """``_grade_binding_problem`` (grade bound to the provenance of EVERY union record, each validated for its
    row, attempt and src_ionmc_tree) and then the grade <-> result binding: the stored grade must equal the
    grade RE-DERIVED from the records (``_recompute_grade``) on every key but ``footer`` (exact equality after a
    JSON round trip: verdict, main, power_control, control_pair, ratio_min, cases, report_only, variant,
    attempt, status, code_sha, provenance).  ``provenance`` is not compared only for the pre-B1-R attempt-1
    PERF grade that has none.  Any difference refuses, naming the first differing key path."""
    return _graded(row, attempt, root, ledger)[0]


def _graded(row: int, attempt: int, root: Path,
            ledger: LedgerSnapshot | None = None) -> tuple[str | None, dict[str, Any]]:  # fmt: skip
    """``(_grade_problem, grade)`` from one read of the grade file: the checked grade is the used one."""
    ledger = ledger or LedgerSnapshot(root)
    problem, stored = _read_grade(row, attempt, root)
    if problem is None:
        problem = _binding_of(row, attempt, root, stored, ledger)
    if problem is None:
        problem = _rederivation_problem(row, attempt, root, stored, ledger)
    return problem, stored


def _rederivation_problem(row: int, attempt: int, root: Path, stored: dict[str, Any],
                          ledger: LedgerSnapshot | None = None) -> str | None:  # fmt: skip
    gname = GRADE_FILES[row].format(a=attempt)
    try:
        fresh = _recompute_grade(row, attempt, root, ledger)
    except (SystemExit, Exception) as e:  # grader refusal or unreadable record: fail closed
        return f"grade record {gname} cannot be re-derived from its records: {e}"
    ignore = set(GRADE_IGNORED_KEYS)
    if row == 17 and "provenance" not in stored and attempt == 1:
        ignore.add("provenance")  # documented legacy schema exception
    diff = _first_diff({k: v for k, v in stored.items() if k not in ignore},
                       {k: v for k, v in fresh.items() if k not in ignore}, "")  # fmt: skip
    if diff:
        return f"grade record {gname} differs from the grade recomputed from its records at key {diff.lstrip('.')}"
    return None


def _evidence_problem(row: int, attempt: int, root: Path,
                      ledger: LedgerSnapshot | None = None) -> str | None:  # fmt: skip
    """None if the evidence of ``row`` at ``attempt`` is COMPLETE, else the first defect (naming the record or
    field): every record of ``planned_record_names`` exists, parses, carries the row, the attempt and one
    ``src_ionmc_tree`` equal across the row, and, for the rows in GRADE_FILES, the grade file
    exists and is bound to the records (``_grade_problem``)."""
    return _evidence_gate(row, attempt, root, ledger)[0]


def _evidence_gate(row: int, attempt: int, root: Path,
                   ledger: LedgerSnapshot | None = None) -> tuple[str | None, dict[str, Any]]:  # fmt: skip
    """``(_evidence_problem, grade)``: the grade is the one that was checked ({} for ungraded rows)."""
    ledger = ledger or LedgerSnapshot(root)
    trees: set[Any] = set()
    for name in planned_record_names(row, attempt):
        f = root / name
        if not f.is_file():
            return f"record {name} is missing", {}
        raw = f.read_bytes()
        try:
            rec = json.loads(raw)
        except ValueError:
            return f"record {name} is not valid JSON", {}
        problem = ledger.problem(name, raw)
        if problem is not None:
            return problem, {}
        if not isinstance(rec, dict):
            return f"record {name} is not a JSON object", {}
        for key, want in (("row", row), ("attempt", attempt)):
            if rec.get(key) != want:
                return f"record {name} field {key} is {rec.get(key)!r}, expected {want!r}", {}
        tree = rec.get("src_ionmc_tree")
        if not isinstance(tree, str) or not tree:
            return f"record {name} field src_ionmc_tree is {tree!r}", {}
        trees.add(tree)
    if len(trees) != 1:
        return f"records of row {row} carry different src_ionmc_tree fields {sorted(trees)}", {}
    if row in GRADE_FILES:
        if not (root / GRADE_FILES[row].format(a=attempt)).is_file():
            return f"grade record {GRADE_FILES[row].format(a=attempt)} is missing", {}
        return _graded(row, attempt, root, ledger)
    return None, {}


def attempt_passed(row: int, attempt: int, root: Path,
                   ledger: LedgerSnapshot | None = None) -> bool:  # fmt: skip
    """PASS of ``row`` at ``attempt`` with COMPLETE evidence (``_evidence_problem``), read where
    ``attempt_failed`` reads the FAIL: the committed grade record for the rows in GRADE_FILES (the row-20
    control FAIL is encoded in that grade), else every host record of the row."""
    ledger = ledger or LedgerSnapshot(root)
    problem, grade = _evidence_gate(row, attempt, root, ledger)
    if problem is not None:
        return False
    if row in GRADE_FILES:
        return grade.get("verdict") == "PASS"
    return all(r.get("verdict") == "PASS" for r in _records_of(row, attempt, root, ledger))


def _b1r_failed(row: int, attempt: int, root: Path,
                ledger: LedgerSnapshot | None = None) -> bool:  # fmt: skip
    """FAIL of a B1-R row at ``attempt`` with COMPLETE a12-k evidence (the retry rule of clarification 3 (d))."""
    ledger = ledger or LedgerSnapshot(root)
    return (_evidence_problem(row, attempt, root, ledger) is None and attempt_failed(row, attempt, root, ledger)
            and all(arm_name(x) == "a12-k" for x in _records_of(row, attempt, root, ledger)))  # fmt: skip


def _b1r_retry_rows(attempt: int, root: Path,
                    ledger: LedgerSnapshot | None = None) -> set[int]:  # fmt: skip
    """B1-R attempt A >= 3 (clarification 3 (d): failure-only gate): the rows to plan are those whose
    attempt-(A-1) a12-k record FAILED; the attempt-2 cause file must exist; no planned row may already have an
    attempt-A record."""
    ledger = ledger or LedgerSnapshot(root)
    cf = cause_path(2, root)
    if not cf.is_file():
        raise SystemExit(f"refused: no committed {cf.name}; B1-R attempt {attempt} is not planned")
    _validate_b1r_cause(json.loads(cf.read_text()), root, attempt=attempt, current_tree_rule="lineage",
                        ledger=ledger)  # fmt: skip
    rows = {r for r in B1R_ROWS if _b1r_failed(r, attempt - 1, root, ledger)}
    if not rows:
        raise SystemExit(f"refused: no committed B1-R attempt-{attempt - 1} FAIL record of rows {B1R_ROWS}; "
                         f"attempt {attempt} seeds are not planned")  # fmt: skip
    done = sorted(r for r in rows if _records_of(r, attempt, root, ledger))
    if done:
        raise SystemExit(f"refused: rows {done} already have an attempt-{attempt} record")
    return rows


def _check_ion_candidate(candidate: str) -> None:
    if candidate not in ION_CANDIDATES:
        raise SystemExit(f"refused: --ion-candidate must be one of {ION_CANDIDATES}, got {candidate!r}")


def _validate_b1r_cause(doc: dict[str, Any], root: Path, *, attempt: int, current_tree_rule: str,
                        ledger: LedgerSnapshot | None = None) -> None:  # fmt: skip
    """Exact validation of the B1-R attempt-2 cause record for the B1-R attempt ``attempt``; every refusal
    names the offending field.  The invariant fields (phase, amendment, attempt == 2, src_change, cause text,
    attempt1_trees complete and equal to the attempt-1 records, attempt-1 PASS evidence complete) are checked
    identically for every attempt.  ``current_tree_rule`` binds the source tree: "equal" (attempt 2): the cause
    tree == current tree == B1R_SRC_TREE; "lineage" (attempt >= 3): the cause tree is the tree of every
    attempt-2 record, and the current tree differs from it and equals B1R_SRC_TREE (amendment re-pin)."""
    ledger = ledger or LedgerSnapshot(root)
    name = cause_path(2, root).name
    tree = src_tree()
    checks = (("phase", "B1-R"), ("amendment", "A-13 (12)"), ("attempt", 2),
              ("src_change", B1R_SRC_CHANGE), ("cause", B1R_CAUSE))  # fmt: skip
    for key, want in checks:
        if doc.get(key) != want:
            raise SystemExit(f"refused: {name} field {key} is {doc.get(key)!r}, expected {want!r}")
    if current_tree_rule == "equal":
        if doc.get("src_ionmc_tree") != tree or tree != B1R_SRC_TREE:
            raise SystemExit(f"refused: src/ionmc tree {tree} is not the B1-R tree {B1R_SRC_TREE}; "
                             f"{name} field src_ionmc_tree is {doc.get('src_ionmc_tree')!r}")  # fmt: skip
    elif current_tree_rule == "lineage":
        cause_tree = doc.get("src_ionmc_tree")
        for row in B1R_ROWS:
            for rec in _records_of(row, 2, root, ledger):
                if rec.get("src_ionmc_tree") != cause_tree:
                    raise SystemExit(f"refused: {name} field src_ionmc_tree {cause_tree!r} is not the src/ionmc "
                                     f"tree of the attempt-2 record(s) of row {row}")  # fmt: skip
        if tree == cause_tree:
            raise SystemExit("refused: src/ionmc is unchanged since the failed attempt (the current tree equals "
                             f"the {name} field src_ionmc_tree)")  # fmt: skip
        if tree != B1R_SRC_TREE:
            raise SystemExit(f"refused: src/ionmc tree {tree} is not the B1-R tree {B1R_SRC_TREE}")
    else:
        raise SystemExit(f"refused: unknown current_tree_rule {current_tree_rule!r}")
    if current_tree_rule == "equal":
        for row in B1R_ROWS:
            if any(r.get("src_ionmc_tree") == tree for r in _records_of(row, 1, root, ledger)):
                raise SystemExit("refused: src/ionmc is unchanged since the attempt-(A-1) records (no re-run on "
                                 "an unchanged tree)")  # fmt: skip
    trees = doc.get("attempt1_trees")
    if not isinstance(trees, dict) or sorted(trees) != sorted(str(r) for r in B1R_ROWS):
        raise SystemExit(f"refused: {name} field attempt1_trees must have exactly the keys "
                         f"{[str(r) for r in B1R_ROWS]}")  # fmt: skip
    for row in B1R_ROWS:
        problem = _evidence_problem(row, 1, root, ledger)
        if problem is not None or not attempt_passed(row, 1, root, ledger):
            raise SystemExit(f"refused: {name} requires a complete PASS attempt-1 evidence of row {row} "
                             f"(attempt1_trees): {problem or 'verdict is not PASS'}")  # fmt: skip
        if {r.get("src_ionmc_tree") for r in _records_of(row, 1, root, ledger)} != {trees[str(row)]}:
            raise SystemExit(f"refused: {name} field attempt1_trees[{row}] is not the src/ionmc tree of the "
                             f"attempt-1 record(s) of row {row}")  # fmt: skip


def _require_b1r_cause(row: int, attempt: int, root: Path,
                       ledger: LedgerSnapshot | None = None) -> None:  # fmt: skip
    """A-8 (d) conditions (1)-(3) of the B1-R re-qualification re-run (attempt 2) of a row that has
    attempt-(A-1) records: the committed cause record validated exactly (``_validate_b1r_cause``: phase,
    amendment, attempt, src_change, cause text, src_ionmc_tree == current tree == B1R_SRC_TREE, attempt1_trees
    equal to the trees of the PASS attempt-1 records of rows 14, 17, 18, 19, 20), no attempt-A record."""
    ledger = ledger or LedgerSnapshot(root)
    if not _records_of(row, attempt - 1, root, ledger):
        raise SystemExit(f"refused: row {row} has no attempt-{attempt - 1} record to re-qualify")
    cf = cause_path(attempt, root)
    if not cf.is_file():
        raise SystemExit(f"refused: no committed cause record {cf.name} (B1-R re-qualification of row {row})")
    _validate_b1r_cause(json.loads(cf.read_text()), root, attempt=attempt, current_tree_rule="equal",
                        ledger=ledger)  # fmt: skip
    if _records_of(row, attempt, root, ledger):
        raise SystemExit(f"refused: row {row} already has an attempt-{attempt} record")


def require_attempt(row: int, attempt: int, root: Path | None = None, candidate: str = "none") -> None:
    """Rule (d), per ROW (clarification 1, point 3).  ``candidate`` = "a12-k" is the B1-R arm (A-13 item
    (12), clarification 3 (d)): only rows 14, 17, 18, 19, 20 and attempts >= 2; attempt 2 is admitted by the
    committed, exactly validated cause record; attempt A >= 3 is the unchanged failure-only gate: the row's
    attempt-(A-1) a12-k record FAILED, the src/ionmc tree differs from the failed attempt's and equals
    B1R_SRC_TREE (which is re-pinned only by a dated amendment, as clarification 3 (d) requires for a retry),
    and no attempt-A record exists; no attempt-A cause file is needed.  The arm "none" is
    refused at an attempt whose B1-R cause record exists."""
    root = B1_DIR if root is None else root
    ledger = LedgerSnapshot(root)  # one ledger read for the whole decision
    _check_ion_candidate(candidate)
    if row not in ROW_FILES:
        raise SystemExit(f"refused: row {row} is not a B1 row")
    if attempt < 1:
        raise SystemExit("refused: attempt must be >= 1")
    if attempt > MAX_ATTEMPT:
        raise SystemExit(f"STOP (4th failure): row {row} has no further attempt")
    if candidate == "a12-k":
        if row not in B1R_ROWS:
            raise SystemExit(f"refused: row {row} is not a B1-R row (rows {B1R_ROWS}; PAR-STAT rows 15/16 are superseded)")
        if attempt == 1:
            raise SystemExit("refused: the a12-k arm is B1-R only (attempt >= 2)")
        if attempt == 2:
            _require_b1r_cause(row, attempt, root, ledger)
            return
        cf = cause_path(2, root)
        if not cf.is_file():
            raise SystemExit(f"refused: no committed {cf.name}; B1-R attempt {attempt} refused")
        _validate_b1r_cause(json.loads(cf.read_text()), root, attempt=attempt, current_tree_rule="lineage",
                            ledger=ledger)  # fmt: skip
        if not _b1r_failed(row, attempt - 1, root, ledger):
            raise SystemExit(f"refused: B1-R attempt {attempt} of row {row} needs a committed B1-R (a12-k) "
                             f"attempt-{attempt - 1} FAIL record of that row (complete evidence)")  # fmt: skip
        if _records_of(row, attempt, root, ledger):
            raise SystemExit(f"refused: row {row} already has an attempt-{attempt} record")
        return
    elif attempt >= 2 and cause_path(attempt, root).is_file():
        raise SystemExit(f"refused: {cause_path(attempt, root).name} exists: attempt {attempt} is a B1-R attempt "
                         "and needs --ion-candidate a12-k")  # fmt: skip
    if attempt == 1:
        if _records_of(row, 1, root, ledger):
            raise SystemExit(f"refused: row {row} already has an attempt-1 record")
        return
    prev = _records_of(row, attempt - 1, root, ledger)
    if not prev or not attempt_failed(row, attempt - 1, root, ledger):
        raise SystemExit(f"refused: attempt {attempt} of row {row} needs a committed attempt-{attempt - 1} FAIL record")
    fix = root / f"attempt-record-row{row}-attempt-{attempt}.json"
    if not fix.is_file():
        raise SystemExit(f"refused: no committed attempt record {fix.name} naming the src change and its cause")
    doc = json.loads(fix.read_text())
    if not (doc.get("src_change") and doc.get("cause")):
        raise SystemExit(f"refused: {fix.name} must name src_change and cause")
    if any(r.get("src_ionmc_tree") == src_tree() for r in prev):
        raise SystemExit("refused: src/ionmc is unchanged since the failed attempt (no re-run on an unchanged tree)")
    if _records_of(row, attempt, root, ledger):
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


def arm_fields(eff: Any, candidate: str) -> dict[str, Any]:
    """Provenance of the B1-R arm (empty for "none", so attempt-1 records keep their keys): the effective
    ``nuclear.ion_candidate`` block, the table's ``npz_sha256`` and ``phase`` "B1-R"."""
    if candidate == "none":
        return {}
    s = eff.ion_nuclear.summary()
    return {"ion_candidate": s["ion_candidate"], "npz_sha256": s["npz_sha256"], "phase": "B1-R"}


def common(cmd: str, row: int, sha: str, tree: str, attempt: int, *, eff: Any = None,
           candidate: str = "none", **kw: Any) -> dict[str, Any]:  # fmt: skip
    probe = D.thread_probe()
    table_id = D.EVIDENCE_TABLE_ID if eff is None else eff.ion_nuclear.table.table_id
    return {"schema": SCHEMA, "row": row, "cmd": cmd, "attempt": attempt, "code_sha": sha,
            "dirty": False, "src_ionmc_tree": tree, "table_id": table_id,
            "host_env": D.observed_host_env(), "host_env_before_numpy": ENV_BEFORE_NUMPY,
            "thread_probe": probe, "versions": versions(), "hardware": hardware(),
            "precision": "float64", "device": "cpu", "cpu_workers": 1,
            "backend_qualification": "b1-unqualified", "footer": FOOTER,
            **(arm_fields(eff, candidate) if eff is not None else {}), **kw}  # fmt: skip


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


def arm_of(candidate: str) -> tuple[str, dict[str, Any]]:
    """``(table_id, physics_extra)`` of the arm.  "none" is the campaign-2 evidence arm (attempt 1);
    "a12-k" is M_K (A-13 clarification 3 (b)): the A-12 candidate table id and ``nuclear_ion_candidate``
    passed through the frozen driver's ``physics_extra``."""
    _check_ion_candidate(candidate)
    if candidate == "none":
        return D.EVIDENCE_TABLE_ID, D.EVIDENCE_PHYSICS_EXTRA
    from ionmc import config as cfg

    return cfg.A13_CANDIDATE_TABLE_ID, {**D.EVIDENCE_PHYSICS_EXTRA, "nuclear_ion_candidate": "a12-k"}


def make_eff(case: tuple[str, float, int], n: int, n_batches: int, seed: int, *, control: str = "none",
             diag: bool = False, trace: int = 0, memory_budget: int | None = None,
             candidate: str = "none") -> Any:  # fmt: skip
    """``validate(build_config(...))`` of the campaign main geometry (backend python); diagnostics
    on request; ``candidate`` selects the arm (``arm_of``)."""
    from ionmc import config as cfg

    table_id, extra = arm_of(candidate)
    c = D.build_config({"ion": case[0], "e_per_u": case[1], "thin": False, "nuclear": True,
                        "control": control}, n, n_batches, seed, table_id, extra)  # fmt: skip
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


def candidate_provenance(eff: Any, load_candidate: Any = None, load_default: Any = None) -> dict[str, Any]:
    """A-13 clarification 3 (f): the table behind the PAR-FN host pack is the candidate (id and npz sha256
    equal to ``load_candidate_a12``'s) and its 12C (6, 12) per-projectile arrays equal the candidate's
    bitwise and differ from the default table's (non-vacuity: the pack came from K, not from B)."""
    import numpy as np

    from ionmc import config as cfg
    from ionmc.nuclear.ion_a12_candidate import load_candidate_a12
    from ionmc.nuclear.ion_tables import NuclearIonTable

    cand = (load_candidate or (lambda: load_candidate_a12(None, cfg.A13_CANDIDATE_TABLE_ID,
                                                          allow_a12_candidate=True)))()  # fmt: skip
    base = (load_default or (lambda: NuclearIonTable.load(D.EVIDENCE_TABLE_ID)))()
    tab = eff.ion_nuclear.table
    out: dict[str, Any] = {"table_id": tab.table_id, "npz_sha256": tab.info["npz_sha256"],
                           "candidate_table_id": cand.table_id, "candidate_npz_sha256": cand.info["npz_sha256"],
                           "default_table_id": base.table_id}  # fmt: skip
    out["id_and_sha_equal_candidate"] = bool(tab.table_id == cand.table_id == cfg.A13_CANDIDATE_TABLE_ID
                                             and out["npz_sha256"] == out["candidate_npz_sha256"])  # fmt: skip
    ip, ib = tab.projectiles.index((6, 12)), base.projectiles.index((6, 12))
    ic = cand.projectiles.index((6, 12))
    n_p, equal, differ, names = len(tab.projectiles), [], [], []
    for name in sorted(tab.arrays):
        a = tab.arrays[name]
        if a.ndim < 2 or a.shape[0] != n_p:
            continue
        names.append(name)
        equal.append(bool(np.array_equal(a[ip], cand.arrays[name][ic])))
        b = base.arrays.get(name)
        differ.append(b is None or b[ib].shape != a[ip].shape or not np.array_equal(a[ip], b[ib]))
    out["c12_arrays"] = names
    out["c12_equal_candidate_bitwise"] = bool(names and all(equal))
    out["c12_differs_from_default"] = bool(any(differ))
    out["pass"] = bool(out["id_and_sha_equal_candidate"] and out["c12_equal_candidate_bitwise"]
                       and out["c12_differs_from_default"])  # fmt: skip
    return out


# -- host commands -------------------------------------------------------------------------------
def host_par_fn(attempt: int, candidate: str = "none") -> int:
    sha, tree = host_gate()
    require_attempt(18, attempt, candidate=candidate)
    require_planned(18, attempt, [seed_of(18, k_par_fn(i, attempt)) for _, _, i in PC.values()])
    t0 = time.perf_counter()
    seeds = {c: seed_of(18, k_par_fn(PC[c][2], attempt)) for c in PC}
    body = par_fn_records(attempt, {c: (lambda n, c=c: make_eff(PC[c], n, 10, seeds[c], candidate=candidate))
                                    for c in PC})  # fmt: skip
    cases = {c: make_eff(PC[c], body["n_rec"], 10, seeds[c], candidate=candidate) for c in PC}
    extra: dict[str, Any] = {}
    ok = bool(body["pass"])
    if candidate != "none":
        prov = {c: candidate_provenance(e) for c, e in cases.items()}
        extra["candidate_provenance"] = prov
        ok = ok and all(p["pass"] for p in prov.values())
    rec = common("par-fn-record", 18, sha, tree, attempt, eff=cases["he150"], candidate=candidate, seeds=seeds,
                 n=body["n_rec"], n_batches=10, eff_digest={c: D.eff_digest(e) for c, e in cases.items()},
                 wall_s=time.perf_counter() - t0, verdict="PASS" if ok else "FAIL", **extra, **body)  # fmt: skip
    print(write_record(18, f"par-fn-attempt-{attempt}", rec), rec["verdict"])
    return 0  # a scientific FAIL is a successfully written record (verdict in the JSON), exit 0


def host_par_hist(case: str, attempt: int, candidate: str = "none") -> int:
    sha, tree = host_gate()
    require_attempt(14, attempt, candidate=candidate)
    seed = seed_of(14, k_par_hist(PC[case][2], attempt))
    require_planned(14, attempt, [seed])
    t0 = time.perf_counter()
    ed = make_eff(PC[case], PAR_HIST_N, PAR_HIST_B, seed, diag=True, trace=PAR_HIST_N, candidate=candidate)
    ep = make_eff(PC[case], PAR_HIST_N, PAR_HIST_B, seed, candidate=candidate)
    body = measure_par_hist(ed, ep, PAR_HIST_N)
    rec = common("par-hist", 14, sha, tree, attempt, eff=ed, candidate=candidate, case=case, seeds=[seed], n_batches=PAR_HIST_B,
                 eff_digest=D.eff_digest(ed), wall_s=time.perf_counter() - t0,
                 verdict="PASS" if body["pass"] else "FAIL", **body)  # fmt: skip
    print(write_record(14, f"par-hist-{case}-attempt-{attempt}", rec), rec["verdict"])
    return 0  # a scientific FAIL is a successfully written record (verdict in the JSON), exit 0


def host_par_stat(side: str, attempt: int, control: str | None, variant: str = "a",
                  candidate: str = "none") -> int:  # fmt: skip
    sha, tree = host_gate()
    row = (16 if side == "warp" else 15) + (4 if variant == "b" else 0)
    require_attempt(row, attempt, candidate=candidate)
    if control and side != "warp":
        raise SystemExit("refused: --control is valid only with --side warp")
    k = k_par_stat(side, attempt, bool(control))
    seed = seed_of(row, k)
    require_planned(row, attempt, [seed])
    t0 = time.perf_counter()
    n = (PAR_STAT_B_N if variant == "b" else PAR_STAT_N)[side]
    nb = batches_for(n)
    eff = make_eff(PC["c250"], n, nb, seed, control=control or "none", memory_budget=PAR_STAT_MEMORY_BUDGET,
                   candidate=candidate)  # fmt: skip
    z_p = 6
    body = measure_par_stat(eff, side, z_p, n, nb)
    stem = f"par-stat-{'b-' if variant == 'b' else ''}{side}{'-control' if control else ''}-attempt-{attempt}"
    extra = {"variant": "b"} if variant == "b" else {}
    rec = common("par-stat", row, sha, tree, attempt, eff=eff, candidate=candidate, case="c250", side=side, control=control, seeds=[seed],
                 eff_digest=D.eff_digest(eff), wall_s=time.perf_counter() - t0, verdict="RECORDED",
                 **extra, **body)  # fmt: skip
    print(write_record(row, stem, rec))
    return 0


def cold_compile_seconds(case: str, seed: int, candidate: str = "none") -> dict[str, Any]:
    """Report-only: compile of the no-diag kernel with an EMPTY temporary Warp kernel cache (subprocess)."""
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        r = subprocess.run([sys.executable, str(HERE / Path(SELF_REL).name), "cold-compile", "--case", case,
                            "--seed", str(seed), "--cache", tmp,
                            *(["--ion-candidate", candidate] if candidate != "none" else [])],
                           capture_output=True, text=True,
                           check=False, cwd=ROOT)  # fmt: skip
    try:
        return {"compile_cold_s": float(json.loads(r.stdout.strip().splitlines()[-1])["compile_s"])}
    except (ValueError, IndexError, KeyError):
        return {"compile_cold_error": (r.stderr or r.stdout)[-300:]}


def host_cold_compile(case: str, seed: int, cache: str, candidate: str = "none") -> int:
    import warp as wp

    wp.config.kernel_cache_dir = cache
    from ionmc.transport import warp_ion_nuclear as WN

    eff = make_eff(PERF_CASES[case], PERF_WARM_N, batches_for(PERF_WARM_N), seed, candidate=candidate)
    print(json.dumps({"compile_s": WN.IonNuclearWarpRunner(eff).compile_s}))
    return 0


def host_perf(side: str, case: str, attempt: int, candidate: str = "none") -> int:
    sha, tree = host_gate()
    require_attempt(17, attempt, candidate=candidate)
    ion, e, i = PERF_CASES[case]
    seeds = {r: seed_of(17, k_perf(i, attempt, r)) for r in range(0, PERF_REPEATS + 1)}
    require_planned(17, attempt, list(seeds.values()))
    t0 = time.perf_counter()
    n = PERF_N[side]
    cold = cold_compile_seconds(case, seeds[0], candidate) if side == "warp" else {}

    def make(nn: int, seed: int) -> Any:
        return make_eff(PERF_CASES[case], nn, batches_for(nn), seed, candidate=candidate)

    def sim_run() -> float:
        from ionmc.simulation import Simulation

        table_id, extra = arm_of(candidate)
        cfg = D.build_config({"ion": ion, "e_per_u": e, "thin": False, "nuclear": True, "control": "none"},
                             300, batches_for(300), seeds[1], table_id, extra)  # fmt: skip
        t = time.perf_counter()
        Simulation(cfg).run()
        return time.perf_counter() - t

    body = measure_perf(side, make, seeds, n, PERF_WARM_N, sim_run if side == "python" else None)
    body.update(cold)
    eff = make(n, seeds[1])
    rec = common("perf", 17, sha, tree, attempt, eff=eff, candidate=candidate, case=case, side=side, n=n, n_batches=batches_for(n),
                 seeds=[{"r": r, "k": k_perf(i, attempt, r), "seed": s} for r, s in seeds.items()],
                 eff_digest=D.eff_digest(eff), wall_s=time.perf_counter() - t0, verdict="RECORDED",
                 gating_threads={"device": "cpu", "cpu_workers": 1, "single_process": True}, **body)  # fmt: skip
    print(write_record(17, f"perf-{side}-{case}-attempt-{attempt}", rec))
    return 0


# -- grading (sandbox) -------------------------------------------------------------------------
PROVENANCE_KEYS = ("code_sha", "src_ionmc_tree", "table_id")


def arm_name(rec: dict[str, Any]) -> str:
    """The arm a record was produced on: ``ion_candidate.name`` (B1-R) or "none" (attempt 1)."""
    ic = rec.get("ion_candidate")
    return str(ic["name"]) if isinstance(ic, dict) else "none"


def require_same_arm(recs: dict[str, dict[str, Any]]) -> str:
    arms = {n: (arm_name(r), r.get("table_id")) for n, r in recs.items()}
    if len(set(arms.values())) != 1:
        raise SystemExit(f"refused: records mix arms (ion_candidate, table_id): {arms}")
    return next(iter(arms.values()))[0]


def rebuild_digest(control: str, seed: int, candidate: str = "none") -> str:
    """``eff_digest(validate(build_config(C250 nominal / control)))`` at grading time (the digest excludes
    seed, n_histories and n_batches but keeps the histories per batch, hence ``REBUILD_N`` = 100 with
    ``batches_for(100)`` = 2, i.e. the 50 per batch of every PAR-STAT record).  Needs the LV cache."""
    if not os.environ.get("IONMC_CACHE_DIR"):
        raise SystemExit("refused: IONMC_CACHE_DIR is unset; the grader rebuilds the effective configuration")
    return str(D.eff_digest(make_eff(PC["c250"], REBUILD_N, batches_for(REBUILD_N), seed, control=control,
                                 memory_budget=PAR_STAT_MEMORY_BUDGET,
                                     candidate=candidate)))


def par_stat_grade(py: dict[str, Any], warp: dict[str, Any], ctl: dict[str, Any],
                   rebuild: Any = None) -> dict[str, Any]:  # fmt: skip
    """Refuses (no grade) unless the three records share code_sha, src_ionmc_tree, table_id, the hardware
    fingerprint, and python/warp share ``eff_digest`` (the control's digest differs by the control only;
    it is recorded)."""
    recs = {"python": py, "warp": warp, "warp-control": ctl}
    arm = require_same_arm(recs)
    for key in PROVENANCE_KEYS:
        vals = {n: r.get(key) for n, r in recs.items()}
        if len(set(map(str, vals.values()))) != 1 or None in vals.values():
            raise SystemExit(f"refused: PAR-STAT records disagree on {key}: {vals}")
    if len({json.dumps(r.get("hardware"), sort_keys=True) for r in recs.values()}) != 1:
        raise SystemExit("refused: PAR-STAT records come from different hardware fingerprints")
    if py.get("eff_digest") is None or py.get("eff_digest") != warp.get("eff_digest"):
        raise SystemExit("refused: PAR-STAT python and warp records have different eff_digest")
    rb = rebuild if rebuild is not None else (lambda control: rebuild_digest(control, int(py.get("seeds", [1])[0]),
                                                           *([arm] if arm != "none" else [])))  # fmt: skip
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
                       "eff_digest_control": ctl.get("eff_digest"),
                       **({} if arm == "none" else {"ion_candidate": arm})},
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
    arm = require_same_arm({f"{s}-{c}": r for (s, c), r in recs.items()})
    trees = {r.get("src_ionmc_tree") for r in recs.values()}
    if len(trees) != 1 or not isinstance(next(iter(trees)), str):
        raise SystemExit(f"refused: perf records carry different or missing src_ionmc_tree fields {trees}")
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
            "provenance": {"src_ionmc_tree": next(iter(trees)), "table_id": next(iter(recs.values()))["table_id"],
                           "ion_candidate": arm, "code_sha": next(iter(shas)),
                           "eff_digest": {c: {s: recs[(s, c)].get("eff_digest") for s in ("python", "warp")}
                                          for c in PERF_CASES}},
            "report_only": {"expected_ratio": "45-65x", "campaign2_equivalent_h": CAMPAIGN2_PYTHON_H / rmin,
                            "campaign2_equivalent_h_n2e4": CAMPAIGN2_PYTHON_H / rmin * 20000 / 3000},
            "footer": FOOTER}  # fmt: skip


def _load_b1(name: str, ledger: LedgerSnapshot | None = None) -> dict[str, Any]:
    f = B1_DIR / name
    if not f.is_file():
        raise SystemExit(f"refused: no committed record {name}")
    return _bound_json(B1_DIR, name, ledger)  # type: ignore[no-any-return]


def _refuse_existing_grade(dest: Path) -> None:
    """A grade file is a historical record: it is never replaced, at any attempt."""
    if dest.exists():
        raise SystemExit(f"refused: {dest.name} already exists (no overwrite of a grade): {B1_CLOSED}")


def _write_pinned_grade(dest: Path, text: str) -> None:
    """Writes a missing grade file only if its bytes are the ``B1_PINNED_SHA256`` entry of its name, with
    exclusive creation."""
    data = text.encode()
    if B1_PINNED_SHA256.get(dest.name) != sha256_bytes(data):
        raise SystemExit(f"refused: {dest.name} differs from (or has no) B1_PINNED_SHA256 entry: {B1_CLOSED}")
    try:
        with dest.open("xb") as fh:
            fh.write(data)
    except FileExistsError:
        raise SystemExit(f"refused: {dest.name} already exists (no overwrite of a grade): {B1_CLOSED}") from None


def cmd_par_stat_grade(attempt: int, variant: str = "a") -> int:
    pre = "par-stat-b-" if variant == "b" else "par-stat-"
    ledger = LedgerSnapshot(B1_DIR)
    py, w, c = (_load_b1(f"{pre}{s}-attempt-{attempt}.json", ledger)
                for s in ("python", "warp", "warp-control"))  # fmt: skip
    dest = B1_DIR / f"{pre}grade-attempt-{attempt}.json"
    _refuse_existing_grade(dest)  # before grading
    out = par_stat_grade(py, w, c)
    extra = {"variant": "b"} if variant == "b" else {}
    _write_pinned_grade(dest, dumps({"attempt": attempt, **extra, **out}))
    print(out["verdict"], out.get("status", ""))
    return 0 if out["verdict"] == "PASS" else 1


def cmd_perf_grade(attempt: int) -> int:
    ledger = LedgerSnapshot(B1_DIR)
    recs = {(s, c): _load_b1(f"perf-{s}-{c}-attempt-{attempt}.json", ledger)
            for c in PERF_CASES for s in ("python", "warp")}  # fmt: skip
    dest = B1_DIR / f"perf-grade-attempt-{attempt}.json"
    _refuse_existing_grade(dest)  # before grading
    out = perf_grade(recs)
    _write_pinned_grade(dest, dumps({"attempt": attempt, **out}))
    print(out["verdict"])
    return 0 if out["verdict"] == "PASS" else 1


# -- bind (sandbox) ---------------------------------------------------------------------------
def entry_of(rec: dict[str, Any]) -> dict[str, Any]:
    out = {"cmd": rec["cmd"], "attempt": rec["attempt"], "case": rec.get("case"),
           "side": rec.get("side"), "control": rec.get("control")}  # fmt: skip
    if rec.get("variant"):
        out["variant"] = rec["variant"]
    if arm_name(rec) != "none":
        out["ion_candidate"] = arm_name(rec)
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


def _canonical_bytes(dest: Path, held: bytes | None = None) -> bytes:
    """The committed bytes with every bare ``NaN`` value token (the legacy records written before the
    strict writer; bound evidence bytes, never rewritten) replaced by ``null`` and nothing else changed:
    formatting, line endings, key order, ``Infinity`` tokens, string contents or any other byte
    difference still make the committed file differ from its null-writing reconstruction."""
    return _nan_to_null(dest.read_bytes() if held is None else held)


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
    verified against its signed host run and equal its published-manifest entry; nothing is overwritten.
    Only records of the pinned seed ledger are written (``_ledger_problem``)."""
    names = planned_record_names(row, attempt)
    gen = D.generated_dir()
    host_records = D.host_records_dir()
    plan: list[tuple[Path, bytes, bytes | None, dict[str, Any], str]] = []
    for name in names:
        hits = sorted(gen.glob(f"RUN-*/v3009b1/{row}/{name}"))
        if not hits:
            raise SystemExit(f"refused: missing host artifact {name} (row {row} attempt {attempt})")
        if len(hits) > 1:
            raise SystemExit(f"refused: duplicate host runs; operator decision required: {name} in "
                             f"{[h.parents[2].name for h in hits]}")  # fmt: skip
        f = hits[0]
        raw = f.read_bytes()  # one read: the parsed record and its digest are the same bytes
        rec = json.loads(raw)
        if rec.get("attempt") != attempt or rec.get("row") != row:
            raise SystemExit(f"refused: {name} does not carry row {row} attempt {attempt}")
        rid = f.parents[2].name
        files, host_sha = D.verify_host_run(rid, gen, host_records, rec["code_sha"],
                                            executed_argv(rid, host_records, expected_argv_b1(entry_of(rec))))  # fmt: skip
        content_sha = sha256_bytes(raw)
        pub_sha = files.get(f"validation/generated/v3009b1/{f.parent.name}/{f.name}")
        if pub_sha is None or pub_sha != content_sha:
            raise SystemExit(f"refused: {name} differs from (or is absent in) the published manifest of {rid}")
        out = {**rec, "run_id": rid, "host_record_sha256": host_sha, "published_sha256": pub_sha,
               "content_sha256": content_sha}  # fmt: skip
        dest = B1_DIR / name
        data = dumps(out).encode()
        held = dest.read_bytes() if dest.exists() else None  # one read: compared and recorded
        if held is not None and _canonical_bytes(dest, held) != data:
            raise SystemExit(f"refused: {dest.name} is already committed and differs from the record "
                             "reconstructed from the verified artifact")  # fmt: skip
        plan.append((dest, data, held, rec, rid))
    ledger_raw = LEDGER_B1.read_bytes()  # one read: pinned, then extended in memory
    if sha256_bytes(ledger_raw) != B1_LEDGER_SHA256:
        raise SystemExit(f"refused: the seed ledger {LEDGER_B1.name} differs from B1_LEDGER_SHA256: {B1_CLOSED}")
    ledger = json.loads(ledger_raw)
    for dest, data, held, _rec, _rid in plan:  # the ledger holds the perf-warp digest only
        if dest.name.startswith("perf-python-"):
            if B1_PINNED_SHA256.get(dest.name) != sha256_bytes(data if held is None else held):
                raise SystemExit(f"refused: {dest.name} differs from (or has no) B1_PINNED_SHA256 entry: "
                                 f"{B1_CLOSED}")  # fmt: skip
    for _dest, data, held, rec, rid in plan:  # the ledger after this bind, in memory
        dest_sha = sha256_bytes(data if held is None else held)  # never a later read of the path
        seeds = [s["seed"] if isinstance(s, dict) else s
                 for s in (rec["seeds"].values() if isinstance(rec["seeds"], dict) else rec["seeds"])]  # fmt: skip
        for x in ledger["entries"]:
            if x["seed"] in seeds and x["attempt"] == attempt:
                x["status"], x["run_id"], x["record_sha256"] = "consumed", rid, dest_sha
    ledger_text = dumps(ledger)
    if sha256_bytes(ledger_text.encode()) != B1_LEDGER_SHA256:  # before any write
        raise SystemExit(f"refused: this bind would change the seed ledger away from B1_LEDGER_SHA256: {B1_CLOSED}")
    # ``ledger`` is now the pinned ledger: every record must be one of its consumed records (a row or
    # attempt without entries changes nothing above and is refused here, before any write)
    for dest, data, held, _rec, _rid in plan:
        problem = _ledger_problem(ledger["entries"], dest.name, data if held is None else held)
        if problem is not None:
            raise SystemExit(f"refused: {problem}: {B1_CLOSED}")
    B1_DIR.mkdir(parents=True, exist_ok=True)
    for dest, data, held, _rec, _rid in plan:
        if held is None:
            try:
                with dest.open("xb") as fh:  # exclusive: nothing is overwritten
                    fh.write(data)
            except FileExistsError:
                raise SystemExit(f"refused: {dest.name} appeared after the comparison; it is neither "
                                 "compared nor written") from None  # fmt: skip
    for dest, data, held, _rec, _rid in plan:  # check only: the recorded digest stays the snapshot's
        try:
            now = dest.read_bytes()
        except OSError:
            raise SystemExit(f"refused: {dest.name} cannot be read after the comparison") from None
        if now != (data if held is None else held):
            raise SystemExit(f"refused: {dest.name} changed after the comparison")
    LEDGER_B1.write_text(ledger_text)
    print(f"bound {len(plan)} record(s) of row {row} attempt {attempt}")
    return 0


# -- B1-R cause record (sandbox) ----------------------------------------------------------------
def cmd_b1r_cause(attempt: int, root: Path | None = None) -> int:
    """Writes ``b1r-cause-attempt-<A>.json`` once (refuses if present): the committed cause record that
    admits the B1-R re-qualification re-run (A-8 (d) condition (1); A-13 item (12), clarification 3 (d)).
    Refuses a dirty tree other than its own output, an unchanged tree and a tree other than 5a0435ad's."""
    root = B1_DIR if root is None else root
    if attempt != 2:
        raise SystemExit("refused: B1-R attempt must be 2 (the cause record admits only the re-qualification re-run)")
    dest = cause_path(attempt, root)
    if dest.exists():
        raise SystemExit(f"refused: {dest.name} already exists")
    st = subprocess.run(["git", "status", "--porcelain"], cwd=ROOT, capture_output=True, text=True, check=False)
    own = str(dest.relative_to(ROOT)) if dest.is_relative_to(ROOT) else dest.name
    dirty = [ln for ln in st.stdout.splitlines() if ln[3:].strip() != own]
    if st.returncode != 0 or dirty:
        raise SystemExit(f"refused: the working tree is dirty ({len(dirty)} path(s)) or git failed")
    tree = src_tree()
    if tree != B1R_SRC_TREE:
        raise SystemExit(f"refused: src/ionmc tree {tree} is not the B1-R tree {B1R_SRC_TREE}")
    ledger = LedgerSnapshot(root)
    trees = {str(row): sorted({r["src_ionmc_tree"] for r in _records_of(row, attempt - 1, root, ledger)
                               if r.get("src_ionmc_tree")}) for row in B1R_ROWS}  # fmt: skip
    if not any(trees.values()):
        raise SystemExit(f"refused: no committed attempt-{attempt - 1} record of rows {B1R_ROWS}")
    if any(tree in v for v in trees.values()):
        raise SystemExit("refused: src/ionmc is unchanged since the attempt-(A-1) records")
    for row in B1R_ROWS:
        if len(trees[str(row)]) != 1:
            raise SystemExit(f"refused: row {row} needs one attempt-{attempt - 1} src/ionmc tree, got {trees[str(row)]}")
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True, check=False)
    doc = {"phase": "B1-R", "amendment": "A-13 (12)", "attempt": attempt, "src_change": B1R_SRC_CHANGE,
           "src_ionmc_tree": tree, "attempt1_trees": {k: v[0] for k, v in trees.items()}, "cause": B1R_CAUSE,
           "code_sha": head.stdout.strip(), "footer": FOOTER}  # fmt: skip
    _validate_b1r_cause(doc, root, attempt=attempt, current_tree_rule="equal", ledger=ledger)
    root.mkdir(parents=True, exist_ok=True)
    dest.write_text(dumps(doc))
    print(f"wrote {dest.name}")
    return 0


# -- summary (sandbox) -------------------------------------------------------------------------
def render_summary(recs: dict[str, dict[str, Any]], ledger: dict[str, Any],
                   grades: dict[str, dict[str, Any]] | None = None,
                   nonstd: dict[str, int] | None = None) -> str:  # fmt: skip
    """Deterministic README of the committed B1 JSON only."""
    lines = ["# V3-009 B1 host qualification (committed records)", ""]
    walls = 0.0
    walls_r = 0.0
    for name in sorted(recs):
        r = recs[name]
        v = r.get("verdict", "")
        seeds = r.get("seeds", "")
        lines.append(f"- `{name}`: row {r.get('row', '')}, case {r.get('case', '')}, side {r.get('side', '')}, "
                     f"attempt {r.get('attempt', '')}, seeds {json.dumps(seeds, sort_keys=True)}, "
                     f"N {r.get('n', '')}, verdict {v}"
                     + (f", variant {r.get('variant', 'a')}" if r.get("cmd") == "par-stat" else ""))  # fmt: skip
        if r.get("phase") == "B1-R":  # B1-R walls never count against the B1 cap
            walls_r += float(r.get("wall_s", 0.0) or 0.0)
        else:
            walls += float(r.get("wall_s", 0.0) or 0.0)
    cons = [x for x in ledger["entries"] if x["status"] == "consumed"]
    hours = walls / 3600.0
    lines += ["", f"Seeds: {len(ledger['entries'])} planned, {len(cons)} consumed.",
              f"Cumulative B1 host wall of the bound records: {hours:.3f} h of the {CAP_HOURS:.0f} h cap."]  # fmt: skip
    if hours > CAP_HOURS:
        lines.append("STOP: the 6 h B1 host-time cap is exceeded.")
    if any(r.get("phase") == "B1-R" for r in recs.values()):
        hours_r = walls_r / 3600.0
        lines.append(f"Cumulative B1-R host wall of the bound records: {hours_r:.3f} h of the "
                     f"{B1R_BUDGET_H:.1f} h phase budget (logged host-run elapsed is counted by the orchestrator).")  # fmt: skip
        if hours_r > B1R_BUDGET_H:
            lines.append("STOP: the 4.0 h B1-R host-time budget is exceeded.")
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
    raws = {f.name: f.read_bytes() for f in files}
    ledger = LedgerSnapshot(B1_DIR)  # one read: checks the records and is what the summary counts
    try:
        entries = ledger.entries()
    except ValueError as e:
        raise SystemExit(f"refused: {e}") from None
    for name, raw in raws.items():
        problem = ledger.problem(name, raw)
        if problem is not None:
            raise SystemExit(f"refused: {problem}")
    recs = {n: json.loads(raw) for n, raw in raws.items()}
    nonstd = {n: _strict_token_count(raw.decode()) for n, raw in raws.items()}
    graw = {f.name: f.read_bytes() for f in sorted(B1_DIR.glob("*grade-attempt-*.json"))}
    for name, raw in graw.items():
        if name not in B1_PINNED_SHA256 or sha256_bytes(raw) != B1_PINNED_SHA256[name]:
            raise SystemExit(f"refused: grade record {name} has no pinned sha256 or differs from it")
    grades = {n: json.loads(raw) for n, raw in graw.items()}
    # the summary is written only from the complete closed campaign: every planned record of every
    # (row, attempt) of the pinned ledger and every pinned grade
    planned = {n for r, a in {(e["r"], e["attempt"]) for e in entries} for n in planned_record_names(r, a)}
    pinned_grades = {n for n in B1_PINNED_SHA256 if "-grade-attempt-" in n}
    missing = sorted((planned - set(raws)) | (pinned_grades - set(graw)))
    extra = sorted(set(raws) - planned)
    if missing or extra:
        raise SystemExit(f"refused: the B1 files are not the planned ones: missing {missing}, unplanned {extra}")
    (B1_DIR / "README.md").write_text(render_summary(recs, {"entries": entries}, grades, nonstd))
    return 0


# -- CLI -----------------------------------------------------------------------------------------
def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="v3009_b1.py", description="V3-009 B1 host qualification driver")
    sub = ap.add_subparsers(dest="cmd", required=True)
    att: dict[str, Any] = {"type": int, "required": True}
    cand: dict[str, Any] = {"choices": ION_CANDIDATES, "default": "none"}
    p = sub.add_parser("par-fn-record")
    p.add_argument("--attempt", **att)
    p.add_argument("--ion-candidate", **cand)
    p = sub.add_parser("par-hist")
    p.add_argument("--case", choices=sorted(PC), required=True)
    p.add_argument("--attempt", **att)
    p.add_argument("--ion-candidate", **cand)
    p = sub.add_parser("par-stat")
    p.add_argument("--ion-candidate", **cand)
    p.add_argument("--side", choices=("python", "warp"), required=True)
    p.add_argument("--attempt", **att)
    p.add_argument("--control", choices=(CONTROL,))
    p.add_argument("--variant", choices=("a", "b"), default="a")
    p = sub.add_parser("perf")
    p.add_argument("--side", choices=("python", "warp"), required=True)
    p.add_argument("--case", choices=sorted(PERF_CASES), required=True)
    p.add_argument("--attempt", **att)
    p.add_argument("--ion-candidate", **cand)
    p = sub.add_parser("ledger")
    p.add_argument("--attempt", type=int, default=1)
    p.add_argument("--b1r", action="store_true")
    p = sub.add_parser("b1r-cause")
    p.add_argument("--attempt", **att)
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
    p.add_argument("--ion-candidate", **cand)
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
        return host_par_fn(a.attempt, a.ion_candidate)
    if a.cmd == "par-hist":
        return host_par_hist(a.case, a.attempt, a.ion_candidate)
    if a.cmd == "par-stat":
        return host_par_stat(a.side, a.attempt, a.control, a.variant, a.ion_candidate)
    if a.cmd == "perf":
        return host_perf(a.side, a.case, a.attempt, a.ion_candidate)
    if a.cmd == "cold-compile":
        return host_cold_compile(a.case, a.seed, a.cache, a.ion_candidate)
    if a.cmd == "ledger":
        return cmd_ledger(a.attempt, a.b1r)
    if a.cmd == "b1r-cause":
        return cmd_b1r_cause(a.attempt)
    if a.cmd == "bind":
        return cmd_bind(a.row, a.attempt)
    if a.cmd == "par-stat-grade":
        return cmd_par_stat_grade(a.attempt, a.variant)
    if a.cmd == "perf-grade":
        return cmd_perf_grade(a.attempt)
    return cmd_summary()


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
