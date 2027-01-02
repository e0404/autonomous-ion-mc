"""V3-009 campaign 3 (plan amendment A-13, clarifications 2 and 4): ``seeds`` (``--par-hist``),
``predicates`` and the host subcommands ``rehearse`` and ``run`` (``--unit`` / ``--par-hist``).

- ``seeds``: reserves ONCE the campaign-3 seeds in ``c3/seed-ledger-c3.json``: frag9 rows 35-44
  (``seed = 20900000 + 100 r + k``, ``k = 10 (i - 1) + shard``, shards 0-based), the rehearsal base
  20906000 with its 56 derived seeds, and the TOPAS seeds ``20907000 + 100 part + case`` (cases
  22-27, parts 0-3), under the SEED-1 collision guard extended to every committed ledger and to the
  campaign-1/2 TOPAS seeds rebuilt from the frozen bundle names.
- ``predicates``: the table-only a-priori predicate of A-13 item (6) in ``c3/predicates.json``: for
  every component the unperturbed CSDA primary path (nominal E0, stated R80 proxy), the exact
  first-collision expectation of the baseline table B and of the K candidate table, the relative
  difference Delta, the predicted sign, the single-arm statistics (clarification 2 (c)) and the
  DISCRIMINATING label.  No transport, no sampling, no seed.

- ``rehearse`` / ``run`` (host jobs, clarification 4): the hold marker of item (13), the host gates,
  warp-cpu float64 transport of the 56 rehearsal shards (one job) or of one unit's two evidence
  shards (28 jobs), and the six PAR-HIST-at-S jobs (b1's measurement kernels imported read-only).
  Host jobs tolerate no dirty path; the hold marker is evaluated before any transport import.
- ``seeds --par-hist``: reserves ONCE the six frag9 row-45 PAR-HIST seeds in
  ``c3/seed-ledger-c3-parhist.json`` under the same collision guard.

The sandbox subcommands refuse a tree that is dirty outside ``C3_RECORD_NAMES`` and the write-once
names of ``C3_WRITE_ONCE_NAMES`` (exit 2) and an existing output (written once, never overwritten).  The helpers of ``v3009_b2.py`` are imported READ-ONLY
by path; ``v3009_driver.py``, ``v3009_b1.py``, ``v3009_b2.py`` and ``v3009_grade.py`` are not edited.

Seal order (A-13 clarification 5, addendum 3, clarification 9): the postprocessing commit P (S -> P
obeys ``POSTPROC_RULE``; S is the evidence commit named by the records) -> ``seal --bind`` at P (one
unit at a time, bounded memory; ``--probe-unit`` first) -> commit T (single parent P) -> witness W_T at T (declares the closure) ->
materialize -> closure probe W_P (the ``witness`` argv at T, refused by W_T's closure) -> materialize ->
``seal`` at HEAD = P3 (T itself, or a later commit obeying ``POSTPROC2_RULE``: clarifications 10 and
11) -> commit U (single parent P3: the manifest, the five forced-path copies and the exact
``.pre-commit-config.yaml`` substitution of clarification 11), then ``seal --verify`` at U.
The real chain is S = 87b9f250 -> P = bf38cfc6 -> T = 8e52a05c -> P2 = 9846cc94 -> P3 = 9a1f11a3 -> U
= 89fbfaae.  ``seal`` binds W_T (closure, registry entry, runner at or after the
V3-INFRA-010 merge) and W_P (its signed inventory is the seal-time snapshot); refusal records
(``launched`` false) are never witnesses, campaign runs or late C3 records.
Not a clinical claim.
"""

from __future__ import annotations

import argparse
import ast
import copy
import gc
import hashlib
import importlib.util
import json
import math
import os
import re
import subprocess
import sys
import time
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

HOST_CMDS = frozenset({"rehearse", "run", "witness"})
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
if __name__ == "__main__":  # the data cache lives under the worktree, as for the b2 script
    _root = Path(__file__).resolve().parents[3]
    os.environ["IONMC_CACHE_DIR"] = str(_root / ".ionmc-cache" / "ionmc-data")
    os.environ["IONMC_REQUIRE_DATA"] = "1"
    _first = next((t for t in sys.argv[1:] if not t.startswith("-")), None)
    if _first in HOST_CMDS and "--bind" not in sys.argv:  # host jobs: thread limits and single process BEFORE numpy is imported
        for _k, _v in _BOOT_ENV.items():
            os.environ[_k] = os.environ[_k] if _k == "IONMC_CACHE_DIR" else _v
        ENV_BEFORE_NUMPY = "numpy" not in sys.modules

import numpy as np  # noqa: E402

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SELF_REL = "validation/scripts/nuclear/v3009_c3.py"
PLAN_REL = "validation/plans/v3-009-acceptance.md"
C3_REL = "validation/results/nuclear/v3-009/c3"
LEDGER_NAME = "seed-ledger-c3.json"
PRED_NAME = "predicates.json"
C3_RECORD_NAMES = (LEDGER_NAME, PRED_NAME)
REHEARSAL_NAME = "rehearsal-c3.json"
REHEARSAL_HOST_RECORD_NAME = "rehearsal-host-record.json"
BINDING_NAME = "seed-binding-c3.json"
PARHIST_LEDGER_NAME = "seed-ledger-c3-parhist.json"
SEAL_STOP_NAME = "seal-stop.json"
SEAL_MANIFEST_NAME = "seal-manifest.json"
C3_WRITE_ONCE_NAMES = (REHEARSAL_NAME, REHEARSAL_HOST_RECORD_NAME, BINDING_NAME, PARHIST_LEDGER_NAME, SEAL_STOP_NAME,
                       SEAL_MANIFEST_NAME)  # plus summary-<unit>.json and par-hist-<case>-<arm>.json
FOOTER = "Not a clinical claim."
# --- A-13 clarification 4 literals (frozen; a change needs a dated clarification) ---------------
C3_SRC_TREE = "f272f9f96a68b1c45bab835561b75fe80cb76a0c"  # the B1-R src/ionmc tree
C3_DRIVER_SHA256 = "37b8b8eda3b92ac82cc689b9c36efc90365afc43e061a17e29d4d9a1be1018c4"
"""sha256 of ``v3009_driver.py`` (not edited in campaign 3, A-10); required by ``require_c3_frozen``."""
C3_LEDGER_SHA256 = "0c470112fab29f41f9135949caa2a21831a09ae2c1083ab7cde598f329569d2c"
A13_HASH_EXPECTED = "12640639e116a4117afdf3b31129ff8751b940895786e8fc12385bc32e2d672d"
REH_HIST_PER_BATCH = 50
REH_BATCHES = 2
# clarification 4 (e): one memory budget for every unit in both modes, recorded in every record;
# the per-batch accumulators of the 2 x 10 000-history depth units need 2.19e9 B at 200 batches,
# above the default 2**31 (pre-flight log 20261221T063950Z-w17-c3-preflight); not in eff_digest
C3_MEMORY_BUDGET = 2**33
HOLD_IR = "IR-20261220-163255-DFBCA9"
HOLD_LITERAL = "A-13 item (13) hold cleared"
HOLD_EARLIEST = "2026-12-23T16:32:55Z"
GENERATED_SUBDIR = {"rehearsal": "c3-rehearsal", "evidence": "c3-evidence"}
WITNESS_SUBDIR = "c3-witness"  # the terminal witness's published directory (not a unit / rehearsal mode)
WITNESS_NAME = "witness.json"
SCHEMA_WITNESS = "ionmc-c3-witness-1"
WITNESS_NOTE = "terminal witness: archive finality"
NO_WITNESS_MSG = ("no terminal witness run: run `witness` at S after the last PAR-HIST job and "
                  "materialize its record")  # fmt: skip
PARHIST_ROW = 45
PARHIST_CASES = ("he150", "c250", "o300")  # i = 1, 2, 3 (b1.PC)
PARHIST_ARMS = ("B", "K")  # a = 0, 1
EXIT_REFUSED = 2
EXIT_STOP = 3
# --- A-13 clarification 9: bounded-memory `seal --bind` / `seal` / `seal --verify` (procedural recovery) ----
SEAL_PEAK_BUDGET = 20 * 2**30  # clarification 9 (e): VmHWM refusal threshold of the per-unit passes
SEAL_RLIMIT_AS = 24 * 2**30  # soft RLIMIT_AS of the sandbox seal commands (MemoryError instead of an OOM kill)
SEAL_MIN_AVAILABLE = SEAL_RLIMIT_AS  # refuse to start with less MemAvailable than the address-space limit
PROBE_UNIT_DEFAULT = "c3-case24-B"  # informational: `--probe-unit` takes any unit
POSTPROC_ALLOWED: tuple[tuple[str, str], ...] = (  # (path or regex, allowed statuses); D is never allowed
    (SELF_REL, "M"), ("validation/scripts/nuclear/bounded_memory.py", "A"),
    (r"tests/ionmc/test_v3_009_c3_[a-z0-9_]+\.py", "AM"), ("tests/ionmc/test_bounded_memory.py", "A"),
    ("tests/ionmc/data/v3009_c3_at_87b9f250.py.txt", "A"), (PLAN_REL, "M"))  # fmt: skip
POSTPROC_RULE = (  # clarification 9 (b), byte-exact (a test pins it to the plan paragraph)
    'The diff `git diff --no-renames --name-status S P` may contain only these entries: M `validation/scripts/nuclear/v3009_c3.py`; A `validation/scripts/nuclear/bounded_memory.py`; A or M `tests/ionmc/test_v3_009_c3_*.py`; A `tests/ionmc/test_bounded_memory.py`; A `tests/ionmc/data/v3009_c3_at_87b9f250.py.txt` (the byte copy of the S script, sha256 20a44ec4…); M `validation/plans/v3-009-acceptance.md`. The plan change must be insertion-only (`git diff --numstat S P` shows 0 deleted lines for the plan).'
)
POSTPROC2_ALLOWED: tuple[tuple[str, str], ...] = (  # clarification 10 (b): T -> P2; D is never allowed
    (SELF_REL, "M"), (r"tests/ionmc/test_v3_009_c3_[a-z0-9_]+\.py", "AM"), (PLAN_REL, "M"))  # fmt: skip
SEAL_DEFS_ALLOWED: tuple[str, ...] = ("seal_witness", "build_manifest", "_seal_check", "cmd_seal")
POSTPROC2_RULE = (  # clarification 10 (b), byte-exact (a test pins it to the plan paragraph)
    'The diff `git diff --no-renames --name-status T P2` may contain only these entries: M `validation/scripts/nuclear/v3009_c3.py`; A or M `tests/ionmc/test_v3_009_c3_*.py`; M `validation/plans/v3-009-acceptance.md`. The plan change must be insertion-only (`git diff --numstat T P2` shows 0 deleted lines for the plan), no commit in T..P2 has more than one parent, and in `v3009_c3.py` (module docstring excepted) no top-level definition of T is removed and only `seal_witness`, `build_manifest`, `_seal_check` and `cmd_seal` may differ in their syntax trees (new top-level definitions and new imports are allowed; a new top-level assignment contains no call, lambda, walrus or await; no changed or new definition uses `global` or `nonlocal` or calls `setattr`, `delattr`, `globals`, `vars`, `exec`, `eval` or `__import__`).'
)
DRIVER_REL = "validation/scripts/nuclear/v3009_driver.py"


def _load_by_path(name: str, path: Path) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


B = _load_by_path("v3009_b2", HERE / "v3009_b2.py")  # READ-ONLY helpers (OPEN-1: imported)
D = B.D  # the driver, imported read-only by b2
assert D.HOST_ENV == _BOOT_ENV, "the bootstrap environment differs from the driver's HOST_ENV"
GRADE = _load_by_path("v3009_grade", HERE / "v3009_grade.py")  # tolerances and the ATT formula
MEM = _load_by_path("bounded_memory", HERE / "bounded_memory.py")  # A-13 clarification 9: memory monitor, budget, RLIMIT_AS

# --- frozen A-13 literals ---------------------------------------------------------------------
SCHEMA_LEDGER = 1
FAMILY = "frag9"
BASE = 20900000
SCHEMA_PRED = "ionmc-v3009-c3-predicates-1"
RULE_HEADER = "**[2026-12-20, A-13: campaign 3."
RULE_END = "(c) Statistical resolution of the two-arm comparison"
DEFAULT_TABLE_ID = "d882c587a07ef61e31aa60e1f979604066df15ab12256c363c3203a6b556d095"
CANDIDATE_TABLE_ID = "d89fb4213fd1bfdb78f5b6d662fa7b2a5877002ce60c2b75fca3202d95587f8a"
STOPPING_ID = "bethe-ionmc-v3"
M_U_MEV = 931.494
PROJ: dict[str, tuple[int, int]] = {"He": (2, 4), "C": (6, 12), "O": (8, 16)}
SPECIES = {"He": "alpha", "C": "carbon12", "O": "oxygen16"}
CASES_DEPTH: dict[int, tuple[str, float, int]] = {22: ("He", 200.0, 1), 23: ("C", 350.0, 2),
                                                  24: ("O", 350.0, 3)}  # fmt: skip
CASES_THIN: dict[int, tuple[str, float, int]] = {25: ("He", 200.0, 1), 26: ("C", 350.0, 2),
                                                 27: ("O", 350.0, 3)}  # fmt: skip
K_ARM_CASES = (23, 24, 26, 27)
ROWS = {35: "depth-B", 36: "depth-K", 37: "thin-B", 38: "thin-K", 39: "att-ctl",
        40: "buildz-ctl", 41: "dist-ctl", 42: "lat-ctl", 43: "tdfulln-ctl", 44: "thin-ctl"}  # fmt: skip
RESERVED_ROWS = (45, 46, 47, 48, 49)
TOPAS_BASE = 20907000
TOPAS_PARTS = (0, 1, 2, 3)
TOPAS_CASES = (22, 23, 24, 25, 26, 27)
N_TOPAS_PART = 5000
TOPAS_RANGE = (20907000, 20909999)
REHEARSAL3_BASE = 20906000
REHEARSAL_WINDOW = (20905000, 20906999)
B2DIAG_RANGE = (30092000, 30092599)
THIN_SLAB_MM = 20.0
X_STAR_FRAC = 0.9
PLANES = (0.25, 0.5, 0.75, 0.95)
N_FROZEN = {"depth": 20000, "thin": 20000}
T_MID = {200.0: 48.73, 350.0: 83.74}
N_GRID = {"depth": 20000, "thin": 4000}  # trapezoid intervals per component integral
CONV_TOL = 1e-6
SQRT2 = math.sqrt(2.0)
MB_MM2 = 1e-25  # 1 mb = 1e-27 cm2 = 1e-25 mm2
WATER_ELEMENTS = ("H", "O")
ATT_CONTROLS = ("sigma_r_x1p10", "partial_zpm1_x1p5", "fragments_local", "zero_widths", "nuclear-off")
# (frag9 ledger, cap-probe, b1, b2diag, perfcal1): relative to ROOT; read at call time
LEDGER_SOURCES = (
    "validation/results/nuclear/v3-009/seed-ledger.json",
    "validation/results/nuclear/v3-009/cap-probe-ledger.json",
    "validation/results/nuclear/v3-009/b1/seed-ledger-b1.json",
    "validation/results/nuclear/v3-009/b2/seed-ledger.json",
    "benchmarks/results/perf-calibration-1/seed-ledger.json",
)
TOPAS_MANIFESTS = (
    ("validation/results/nuclear/v3-009/topas-frozen-bundles.json", "v3009"),
    ("validation/results/nuclear/v3-009/topas-frozen-bundles-c2.json", "v3009c2"),
)
QUOTED_TOL: dict[str, dict[str, float]] = {  # A-13 item (6), verbatim
    "calibrated": {"buildz_light": 0.25, "buildz_heavy": 0.40, "dist_rel": 0.20, "thin": 0.35},
    "uncalibrated": {"buildz_light": 0.40, "buildz_heavy": 0.50, "dist_rel": 0.30, "thin": 0.50},
}
QUOTED_ATT = 0.06
QUOTED_TOL_SET = {"He": "calibrated", "C": "calibrated", "O": "uncalibrated"}
LABEL_DISC = "DISCRIMINATING"
LABEL_BELOW = "non-discriminating (below threshold)"
LABEL_HE = "non-discriminating for K (He: M_K = M_B, item (2))"
LABEL_O = "cannot support K (O: first collision bitwise; second-generation 12C not predicted)"
LABEL_NOPRED = "non-discriminating for K (no a-priori predictor)"
DOMAIN_DISCLOSURE = (
    "K2 evidenced at 113-241 MeV/u only; the C 350 MeV/u entrance path is a K extrapolation "
    "(A-13 (6))"
)


def refuse(msg: str) -> SystemExit:
    print(f"refused: {msg}", file=sys.stderr)
    return SystemExit(2)


# --- plan text hash ----------------------------------------------------------------------------
def a13_rule_text(plan_text: str) -> str:
    """The A-13 text from its header line through the clarification 1 (c) line (markers, each
    exactly once; clarification 2 is excluded), joined by newlines plus one final newline."""
    lines = plan_text.splitlines()
    starts = [i for i, ln in enumerate(lines) if ln.startswith(RULE_HEADER)]
    ends = [i for i, ln in enumerate(lines) if ln.startswith(RULE_END)]
    if len(starts) != 1:
        raise refuse(f"the A-13 header occurs {len(starts)} times in the plan")
    if len(ends) != 1 or ends[0] < starts[0]:
        raise refuse(f"the clarification 1 (c) line occurs {len(ends)} times (or before A-13)")
    return "\n".join(lines[starts[0] : ends[0] + 1]) + "\n"


def a13_rule_text_sha256(plan_path: Path | None = None) -> str:
    p = plan_path or ROOT / PLAN_REL
    return str(B.sha256_bytes(a13_rule_text(p.read_text(encoding="utf-8")).encode("utf-8")))


# --- tree / identity ---------------------------------------------------------------------------
def _git(*args: str) -> str:
    r = subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=False)
    if r.returncode != 0:
        raise refuse(f"git {' '.join(args)} failed: {r.stderr.strip()}")
    return r.stdout


def git_status_entries() -> list[tuple[str, tuple[str, ...]]]:
    return list(B.parse_porcelain_z(_git("status", "--porcelain=v1", "-z", "--untracked-files=all")))


def write_once_name_ok(name: str) -> bool:
    """A name under ``C3_REL`` that a SANDBOX subcommand may leave dirty (clarification 4 (c))."""
    if name in C3_RECORD_NAMES or name in C3_WRITE_ONCE_NAMES:
        return True
    if name.startswith("summary-") and name.endswith(".json"):
        return name[len("summary-") : -len(".json")] in {u["unit"] for u in c3_units()}
    if name.startswith("par-hist-") and name.endswith(".json"):
        return name[len("par-hist-") : -len(".json")] in {
            f"{c}-{a}" for c in PARHIST_CASES for a in PARHIST_ARMS}  # fmt: skip
    return False


def require_clean_tree(mode: str = "sandbox") -> None:
    """Exit 2 unless the tree is clean EXCEPT, in ``mode`` "sandbox", ``C3_RECORD_NAMES`` and the
    write-once names (``write_once_name_ok``) directly under ``C3_REL`` (both paths of a rename /
    copy must be allowed).  ``mode`` "host" tolerates nothing."""
    if mode not in ("sandbox", "host"):
        raise ValueError(mode)
    prefix = f"{C3_REL}/"

    def ok(p: str) -> bool:
        return (mode == "sandbox" and p.startswith(prefix) and "/" not in p[len(prefix) :]
                and write_once_name_ok(p[len(prefix) :]))  # fmt: skip

    bad = [f"{xy} {' <- '.join(ps)}" for xy, ps in git_status_entries()
           if not all(ok(p) for p in ps)]  # fmt: skip
    if bad:
        print("refused: the working tree is dirty outside the C3 record set:"
              if mode == "sandbox" else "refused: a host job requires a clean working tree:",
              *bad[:20], sep="\n  ", file=sys.stderr)  # fmt: skip
        raise SystemExit(EXIT_REFUSED)


def code_identity() -> dict[str, str]:
    sha = _git("rev-parse", "HEAD").strip()
    if not re.fullmatch(r"[0-9a-f]{40}", sha):
        raise refuse(f"HEAD {sha!r} is not a 40-hex commit")
    return {"code_sha": sha, "src_ionmc_tree": _git("rev-parse", f"{sha}:src/ionmc").strip()}


def canonical_c3_dir() -> Path:
    return (ROOT / C3_REL).resolve()


def _refuse_existing(path: Path) -> None:
    if path.exists():
        raise refuse(f"{path} already exists (a C3 record is written once, never overwritten)")


# --- A-13 tolerances (imported, never retyped) -------------------------------------------------
def check_tolerances(grade: Any = None) -> dict[str, Any]:
    """Refuse (exit 2) unless the grader's TOL / TOL_SET / ATT_MU_REL and its section B.5 formula
    equal the numbers quoted in A-13 item (6); return the imported numbers."""
    g = grade or GRADE
    for name in ("TOL", "TOL_SET", "ATT_MU_REL", "att_se_rel"):
        if not hasattr(g, name):
            raise refuse(f"v3009_grade.py does not provide {name}")
    for tset, want in QUOTED_TOL.items():
        have = g.TOL.get(tset, {})
        for key, val in want.items():
            if have.get(key) != val:
                raise refuse(f"grader TOL[{tset!r}][{key!r}] = {have.get(key)!r} != A-13 {val}")
    if dict(g.TOL_SET) != QUOTED_TOL_SET:
        raise refuse(f"grader TOL_SET {dict(g.TOL_SET)} != A-13 {QUOTED_TOL_SET}")
    if g.ATT_MU_REL != QUOTED_ATT:
        raise refuse(f"grader ATT_MU_REL {g.ATT_MU_REL!r} != A-13 {QUOTED_ATT}")
    s, n = 0.5, 10000  # section B.5: sqrt((1 - S) / (N S)) / ln(1 / S)
    want_se = math.sqrt((1.0 - s) / (n * s)) / math.log(1.0 / s)
    if not math.isclose(g.att_se_rel(s, n), want_se, rel_tol=1e-12):
        raise refuse("grader att_se_rel does not equal the section B.5 formula")
    return {"TOL": {k: {kk: float(vv) for kk, vv in v.items() if kk in QUOTED_TOL[k]}
                    for k, v in g.TOL.items()},
            "TOL_SET": dict(g.TOL_SET), "ATT_MU_REL": float(g.ATT_MU_REL)}  # fmt: skip


# =============================================================================================
# (A) seeds
# =============================================================================================
def c3_units() -> list[dict[str, Any]]:
    """The 28 campaign-3 units in frozen order (rows 35-44), each with its two shards (A-13 item
    (7): arms and ATT control 2 x 10 000, other controls 2 x 5000).  Model rule of item (5): M_K at
    C and O, M_B at He (He K arm does not exist)."""
    units: list[dict[str, Any]] = []

    def add(row: int, case: int, case_tab: dict[int, tuple[str, float, int]], arm: str | None,
            control: str, n: int) -> None:  # fmt: skip
        proj, e, i = case_tab[case]
        model = "M_K" if (arm == "K" or (arm is None and proj != "He")) else "M_B"
        name = f"c3-case{case}-{arm}" if arm else f"c3-{ROWS[row].split('-')[0]}-{proj}"
        units.append({"row": row, "row_name": ROWS[row], "case": case, "proj": proj, "e_per_u": e,
                      "i": i, "arm": arm, "model": model, "control": control, "n": n,
                      "unit": name, "thin": case in CASES_THIN})  # fmt: skip

    for row, tab, arm, cases in ((35, CASES_DEPTH, "B", (22, 23, 24)), (36, CASES_DEPTH, "K", (23, 24)),
                                 (37, CASES_THIN, "B", (25, 26, 27)), (38, CASES_THIN, "K", (26, 27))):  # fmt: skip
        for case in cases:
            add(row, case, tab, arm, "none", 10000)
    for row, control, n in zip((39, 40, 41, 42, 43), ATT_CONTROLS,
                               (10000, 5000, 5000, 5000, 5000), strict=True):  # fmt: skip
        for case in (22, 23, 24):
            add(row, case, CASES_DEPTH, None, control, n)
    for case in (25, 26, 27):
        add(44, case, CASES_THIN, None, "partial_zpm1_x1p5", 5000)
    return units


def evidence_entries() -> list[dict[str, Any]]:
    out = []
    for u in c3_units():
        for shard in range(2):
            k = 10 * (u["i"] - 1) + shard
            out.append({"seed": D.evidence_seed(u["row"], k), "r": u["row"], "k": k, "i": u["i"],
                        "case": u["case"], "unit": u["unit"], "shard": shard, "n": u["n"],
                        "arm": u["arm"], "model": u["model"],
                        "table_id": DEFAULT_TABLE_ID if u["model"] == "M_B" else CANDIDATE_TABLE_ID,
                        "control": u["control"], "row_name": u["row_name"],
                        "purpose": "A-13 campaign-3 evidence" if u["arm"]
                        else "A-13 campaign-3 negative control",
                        "status": "planned", "run_id": None, "record_sha256": None})  # fmt: skip
    return out


def rehearsal_entries() -> list[dict[str, Any]]:
    """One seed per (unit, shard), consecutive from ``REHEARSAL3_BASE`` in unit order."""
    out = []
    for j, (u, shard) in enumerate((u, s) for u in c3_units() for s in range(2)):
        out.append({"seed": REHEARSAL3_BASE + j, "r": None, "k": None, "i": u["i"],
                    "case": u["case"], "unit": u["unit"], "shard": shard, "n": None,
                    "arm": u["arm"], "model": u["model"], "control": u["control"],
                    "row_name": u["row_name"], "purpose": "rehearsal", "status": "planned",
                    "run_id": None, "record_sha256": None})  # fmt: skip
    return out


def topas_block() -> dict[str, Any]:
    entries = []
    for case in TOPAS_CASES:
        proj, e, _ = (CASES_DEPTH | CASES_THIN)[case]
        for part in TOPAS_PARTS:
            entries.append({"case": case, "part": part, "seed": TOPAS_BASE + 100 * part + case,
                            "bundle": f"v3009c3-{case}-p{part}",
                            "kind": "depth" if case in CASES_DEPTH else "thin", "proj": proj,
                            "e_per_u": e, "status": "planned"})  # fmt: skip
    return {"rule": "seed = 20907000 + 100 part + case", "n_per_part": N_TOPAS_PART,
            "entries": entries}  # fmt: skip


def topas_bundle_seed(name: str) -> int:
    m = re.fullmatch(r"v3009(?:c2)?-(\d+)-p(\d+)", name)
    if m is None:
        raise refuse(f"unrecognised TOPAS bundle name {name!r}")
    case, part = int(m.group(1)), int(m.group(2))
    if not (0 <= part <= 19 and 1 <= case <= 40):
        raise refuse(f"TOPAS bundle {name!r} outside the seed_of domain")
    return TOPAS_BASE + 100 * part + case


def collision_guard(evidence: Sequence[Mapping[str, Any]], rehearsal: Sequence[Mapping[str, Any]],
                    topas: Sequence[Mapping[str, Any]], root: Path | None = None,
                    parhist: Sequence[Mapping[str, Any]] = ()) -> dict[str, Any]:  # fmt: skip
    """SEED-1: exit 2 listing every hit.  Returns the ``guard`` record block.  ``parhist`` is the
    clarification 4 (g) supplement (frag9 row 45), checked as its own group against every other."""
    root = root or ROOT
    hits: list[str] = []
    sources: list[dict[str, Any]] = []
    committed: dict[int, str] = {}
    for rel in LEDGER_SOURCES:
        path = root / rel
        if not path.is_file():
            raise refuse(f"collision guard cannot read {path}")
        raw = path.read_bytes()  # one read: the parsed and the hashed ledger are the same bytes
        ents = list(json.loads(raw.decode("utf-8")).get("entries", []))
        sources.append({"path": rel, "sha256": B.sha256_bytes(raw),
                        "n_seeds": sum(1 for e in ents if e.get("seed") is not None)})  # fmt: skip
        for e in ents:
            if e.get("seed") is not None:
                committed.setdefault(int(e["seed"]), rel)
            if isinstance(e.get("r"), int) and 35 <= e["r"] <= 49:
                hits.append(f"row {e['r']} (seed {e.get('seed')}) already in {rel}")
    for sd, why in list(D.SMOKE_CONSUMED.items()):
        committed.setdefault(int(sd), f"driver SMOKE_CONSUMED ({why[:30]})")
    for rec in (*D.CANONICAL_SEEDS_EVIDENCE, *D.CANONICAL_SEEDS_REHEARSAL):
        committed.setdefault(int(rec[-1]), "driver CANONICAL_SEEDS")
    manifests = []
    topas_old: dict[int, str] = {}
    for rel, _prefix in TOPAS_MANIFESTS:
        path = root / rel
        if not path.is_file():
            raise refuse(f"collision guard cannot read {path}")
        raw = path.read_bytes()
        bundles = json.loads(raw.decode("utf-8")).get("bundles", {})
        manifests.append({"path": rel, "sha256": B.sha256_bytes(raw),
                          "n_bundles": len(bundles)})  # fmt: skip
        for name in bundles:
            topas_old.setdefault(topas_bundle_seed(name), name)
    seen: dict[int, str] = {}
    groups: tuple[tuple[str, Sequence[Mapping[str, Any]]], ...] = (
        ("frag9", evidence), ("rehearsal", rehearsal), ("topas", topas),
        ("parhist", parhist))  # fmt: skip
    for kind, grp in groups:
        for e in grp:
            sd = int(e["seed"])
            tag = f"{kind} seed {sd}"
            if sd in seen:
                hits.append(f"{tag} duplicates {seen[sd]}")
            seen[sd] = tag
            if sd in committed:
                hits.append(f"{tag} already in {committed[sd]}")
            if B2DIAG_RANGE[0] <= sd <= B2DIAG_RANGE[1]:
                hits.append(f"{tag} in the b2diag range")
            in_topas = TOPAS_RANGE[0] <= sd <= TOPAS_RANGE[1]
            if kind == "topas":
                if not in_topas:
                    hits.append(f"{tag} outside the TOPAS range")
                if sd in topas_old:
                    hits.append(f"{tag} equals the campaign-1/2 TOPAS seed of {topas_old[sd]}")
            elif in_topas:
                hits.append(f"{tag} inside the TOPAS range")
            if kind == "frag9" and not (isinstance(e.get("r"), int) and 35 <= e["r"] <= 44
                                        and 0 <= e["k"] <= 99):  # fmt: skip
                hits.append(f"{tag} has row/k outside 35..44 / 0..99")
            if kind == "parhist" and not (e.get("r") == PARHIST_ROW and isinstance(e.get("k"), int)
                                          and 0 <= e["k"] <= 99):  # fmt: skip
                hits.append(f"{tag} has row/k outside row {PARHIST_ROW} / 0..99")
            if kind == "rehearsal" and not (REHEARSAL3_BASE <= sd <= REHEARSAL_WINDOW[1]):
                hits.append(f"{tag} outside the rehearsal window above {REHEARSAL3_BASE}")
    c2_rehearsal_max = max((s for s in committed if REHEARSAL_WINDOW[0] <= s < REHEARSAL3_BASE),
                           default=REHEARSAL_WINDOW[0])  # fmt: skip
    if REHEARSAL3_BASE <= c2_rehearsal_max:
        hits.append("campaign-2 rehearsal seeds reach the campaign-3 rehearsal base")
    if any(REHEARSAL3_BASE <= s <= REHEARSAL_WINDOW[1] for s in committed):
        hits.append("a committed seed lies in the campaign-3 rehearsal window")
    if hits:
        print("refused: campaign-3 seed collision (renumber by clarification):", *hits,
              sep="\n  ", file=sys.stderr)  # fmt: skip
        raise SystemExit(2)
    return {"sources": sources, "topas_manifests": manifests,
            "campaign2_rehearsal_max": c2_rehearsal_max, "checked": True}  # fmt: skip


def ledger_doc(guard: Mapping[str, Any], ident: Mapping[str, str], plan_path: Path) -> dict[str, Any]:
    return {"schema": SCHEMA_LEDGER, "family": FAMILY, "base": BASE, "rows": list(ROWS),
            "reserved_rows": list(RESERVED_ROWS),
            "rule": "seed = 20900000 + 100 r + k; k = 10 (i - 1) + shard, shards 0-based "
                    "(A-13 item (8), clarification 2 (b))",
            "rehearsal_base": REHEARSAL3_BASE, "rehearsal_window": list(REHEARSAL_WINDOW),
            **ident, "plan_rel": PLAN_REL, "plan_sha256": B.sha256_bytes(plan_path.read_bytes()),
            "a13_rule_text_sha256": a13_rule_text_sha256(plan_path), "guard": dict(guard),
            "entries": [*evidence_entries(), *rehearsal_entries()], "topas": topas_block(),
            "not_a_clinical_claim": True, "footer": FOOTER}  # fmt: skip


def _strip(entries: Iterable[Mapping[str, Any]]) -> list[dict[str, Any]]:
    return [{k: v for k, v in e.items() if k not in ("status", "run_id", "record_sha256")}
            for e in entries]  # fmt: skip


def ledger_validate_c3(doc: Mapping[str, Any]) -> str | None:
    """None if ``doc`` is a well-formed campaign-3 ledger, else the reason (same rules as
    ``v3009_b2.ledger_validate``)."""
    if doc.get("schema") != SCHEMA_LEDGER or doc.get("family") != FAMILY or doc.get("base") != BASE:
        return "ledger header (schema / family / base) differs from the c3 ledger"
    entries = doc.get("entries")
    if not isinstance(entries, list) or not all(isinstance(e, Mapping) for e in entries):
        return "ledger entries missing or malformed"
    if _strip(entries) != _strip([*evidence_entries(), *rehearsal_entries()]):
        return "ledger entries differ from the complete planned set"
    for e in entries:
        st, rid = e.get("status"), e.get("run_id")
        if st == "consumed":
            if not isinstance(rid, str) or not rid:
                return f"consumed entry (seed {e.get('seed')}) lacks a run_id"
        elif st == "planned":
            if rid is not None:
                return f"planned entry (seed {e.get('seed')}) carries a run_id"
        else:
            return f"entry (seed {e.get('seed')}) has status {st!r}"
    return None


def cmd_seeds(out: Path, plan_path: Path | None = None) -> int:
    require_clean_tree()
    path = out / LEDGER_NAME
    _refuse_existing(path)
    plan = plan_path or ROOT / PLAN_REL
    ident = code_identity()
    ev, rh, tp = evidence_entries(), rehearsal_entries(), topas_block()["entries"]
    guard = collision_guard(ev, rh, tp)
    B.write_json(path, ledger_doc(guard, ident, plan))
    return 0


# =============================================================================================
# (B) predicates
# =============================================================================================
def t_mid_mev_u(e0: float) -> float:
    gamma0 = 1.0 + e0 / M_U_MEV
    return M_U_MEV * (math.sqrt((1.0 + gamma0) / 2.0) - 1.0)


def load_tables() -> tuple[Any, Any]:
    """B (default table) and K (A-12 candidate, loader opt-in) by the frozen loaders."""
    from ionmc.nuclear.ion_a12_candidate import load_candidate_a12  # noqa: PLC0415
    from ionmc.nuclear.ion_tables import NuclearIonTable  # noqa: PLC0415

    tab_b = NuclearIonTable.load(DEFAULT_TABLE_ID)
    tab_k = load_candidate_a12(None, CANDIDATE_TABLE_ID, allow_a12_candidate=True)
    return tab_b, tab_k


def load_stopping() -> tuple[dict[str, Any], Any, dict[str, Any]]:
    """The ``bethe-ionmc-v3`` water tables of the three projectiles (the Python reference's
    registered source), the water Material and the stopping identity (spec sha256)."""
    from ionmc.materials import WATER  # noqa: PLC0415
    from ionmc.physics import stopping_models as sm  # noqa: PLC0415
    from ionmc.species import species_by_name  # noqa: PLC0415

    src = sm.resolve(STOPPING_ID)
    tabs = {p: src.table(WATER, species_by_name(SPECIES[p]).projectile) for p in PROJ}  # type: ignore[arg-type]
    return tabs, WATER, {"model": STOPPING_ID,
                         "spec_sha256": sm.spec_sha256(sm.STOPPING_MODELS[STOPPING_ID])}  # fmt: skip


def check_table(tab: Any, want_id: str, candidate: bool) -> dict[str, Any]:
    if tab.table_id != want_id:
        raise refuse(f"table id {tab.table_id} != {want_id}")
    flag = tab.info.get("a12_candidate")
    if candidate and flag is not True:
        raise refuse("the K table lacks a12_candidate: true")
    if not candidate and flag is True:
        raise refuse("the B table carries a12_candidate: true")
    rec = {"table_id": tab.table_id, "npz_sha256": tab.info.get("npz_sha256"),
           "npz_file_sha256": B.sha256_bytes(Path(tab.npz_path).read_bytes())
           if getattr(tab, "npz_path", None) else None}  # fmt: skip
    if rec["npz_file_sha256"] is not None and rec["npz_file_sha256"] != rec["npz_sha256"]:
        raise refuse(f"table {want_id}: npz file sha256 differs from the sidecar npz_sha256")
    if candidate:
        rec |= {"a12_candidate": True, "labels": ["single-node", "same-technique"],
                "k1_status": "UNVALIDATED"}  # fmt: skip
    return rec


def _node_arrays(grid: np.ndarray, e: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Bracketing node and the linear-in-ln(E/A) weight (the table's own rule, vectorised);
    off-grid is refused, never clipped (rounding of the path inversion is tolerated at 1e-9)."""
    if e.min() < grid[0] * (1.0 - 1e-9) or e.max() > grid[-1] * (1.0 + 1e-9):
        raise refuse(f"E/A {e.min()}..{e.max()} outside the table grid {grid[0]}..{grid[-1]}")
    e = np.clip(e, grid[0], grid[-1])
    i = np.clip(np.searchsorted(grid, e, side="right") - 1, 0, grid.size - 2)
    return i, np.log(e / grid[i]) / np.log(grid[i + 1] / grid[i])


class Quant:
    """Per (table, projectile) node quantities of the water targets H, O (axis T = (H, O))."""

    def __init__(self, tab: Any, proj: str, n_t: np.ndarray) -> None:
        z_p, a_p = PROJ[proj]
        self.proj, self.z_p = proj, z_p
        p = tab.projectiles.index((z_p, a_p))
        self.t_ix = [tab.elements.index(el) for el in WATER_ELEMENTS]
        a = tab.arrays
        self.grid = np.asarray(a["grid_e_per_u"], dtype=np.float64)
        self.n_t = n_t * MB_MM2  # [1/mm3] x [mb -> mm2]
        self.sig = np.asarray(a["chan_sigma_mb"][p][self.t_ix], dtype=np.float64)  # [T,G,C]
        self.w = np.asarray(a["part_w"][p][self.t_ix], dtype=np.float64)  # [T,G,C,J]
        self.cnt = np.asarray(a["part_counts"][p][self.t_ix], dtype=np.float64)  # [T,G,C,J,6]
        za = np.asarray(a["chan_za"][p])
        self.zf, self.af = za[:, 0], za[:, 1]
        cdf = np.asarray(a["chan_cdf"][p][self.t_ix], dtype=np.float64)
        tot = self.sig.sum(-1)
        ok = tot > 0.0  # OPEN-12: chan_cdf is the normalised cumulative of chan_sigma_mb
        ref = np.cumsum(self.sig, -1) / np.where(ok, tot, 1.0)[..., None]
        if not np.allclose(cdf[ok], ref[ok], rtol=0.0, atol=1e-12):
            raise refuse(f"chan_cdf of {proj} is not the normalised cumulative of chan_sigma_mb")
        self.sigcc = (self.sig * (self.zf < z_p)).sum(-1)  # [T,G] retained Delta Z >= 1

    def nu(self, z: int) -> np.ndarray:
        """nu_Z(ch) [T,G,C]: Z_F = Z residual plus the light fragments (p + d + t for Z = 1,
        3He + alpha for Z = 2) weighted by part_w."""
        c = self.cnt
        extra = (c[..., 1] + c[..., 2] + c[..., 3]) if z == 1 else (
            c[..., 4] + c[..., 5] if z == 2 else 0.0)  # fmt: skip
        return np.asarray((self.w * ((self.zf == z)[None, None, :, None] + extra)).sum(-1))

    def nucleons(self) -> np.ndarray:
        """Charged-fragment nucleon weight sum_{Z<Z_P} A_Z nu_Z(ch) [T,G,C] (OPEN-13 reading:
        the residual counts with A_F when Z_F < Z_P; neutrons excluded)."""
        c = self.cnt
        light = c[..., 1] + 2.0 * c[..., 2] + 3.0 * c[..., 3] + 3.0 * c[..., 4] + 4.0 * c[..., 5]
        res = (self.af * (self.zf < self.z_p))[None, None, :, None]
        return (self.w * (res + light)).sum(-1)

    def moments(self, kind: str, z: int | None) -> tuple[np.ndarray, np.ndarray]:
        """(sum_ch sigma w, sum_ch sigma w^2) [T,G]: BUILD-Z / THIN use w = nu_Z (the count of the
        channel's own fragments, first moment = second moment weight 1 per clarification 2 (c));
        DIST uses the nucleon weight."""
        if kind == "count":
            assert z is not None
            f = (self.sig * self.nu(z)).sum(-1)
            return f, f
        wt = self.nucleons()
        return (self.sig * wt).sum(-1), (self.sig * wt * wt).sum(-1)


class PrimaryPath:
    """Unperturbed CSDA primary path at the nominal E0 (E(x) from the stopping table)."""

    def __init__(self, stop: Any, rho: float, e0: float, e_min_grid: float) -> None:
        self.stop, self.rho, self.e0 = stop, rho, e0
        self.r0 = float(np.asarray(stop.range_at(e0)))  # g/cm2
        self.r_floor = float(np.asarray(stop.range_at(e_min_grid)))
        self.r80_mm = self.r0 * 10.0 / rho
        self.x_grid_mm = (self.r0 - self.r_floor) * 10.0 / rho
        self.e_min_grid = e_min_grid

    def energy(self, x_mm: np.ndarray) -> np.ndarray:
        r = np.maximum(self.r0 - x_mm * self.rho / 10.0, self.r_floor)
        return np.maximum(np.asarray(self.stop.energy_from_range(r), dtype=np.float64),
                          self.e_min_grid)  # fmt: skip


def integrate(q: Quant, path: PrimaryPath, upper_mm: float, n: int,
              comp: tuple[np.ndarray, np.ndarray] | None) -> dict[str, float]:  # fmt: skip
    """Trapezoid on ``n`` uniform intervals over [0, upper]: S(upper), and for a count component
    m = int sum_t n_t F1_t(E) S dx and M2 (same with F2)."""
    x = np.linspace(0.0, upper_mm, n + 1)
    h = upper_mm / n
    i, w = _node_arrays(q.grid, path.energy(x))

    def lerp(a: np.ndarray) -> np.ndarray:  # a [T,G] -> sum_t n_t lerp [npts]
        return np.asarray(sum(q.n_t[t] * ((1.0 - w) * a[t][i] + w * a[t][i + 1])
                              for t in range(a.shape[0])))  # fmt: skip

    sc = lerp(q.sigcc)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * h * (sc[1:] + sc[:-1]))])
    surv = np.exp(-cum)
    out = {"S": float(surv[-1]), "h_mm": h}
    if comp is not None:
        for key, a in (("m", comp[0]), ("M2", comp[1])):
            f = lerp(a) * surv
            out[key] = float(h * (f.sum() - 0.5 * (f[0] + f[-1])))
    return out


def converged(q: Quant, path: PrimaryPath, upper_mm: float, n: int,
              comp: tuple[np.ndarray, np.ndarray] | None) -> tuple[dict[str, float], float]:  # fmt: skip
    """The result at ``n`` intervals and the maximum relative change versus 2 n intervals; a change
    above ``CONV_TOL`` is refused."""
    a = integrate(q, path, upper_mm, n, comp)
    b = integrate(q, path, upper_mm, 2 * n, comp)
    rel = max(abs(a[k] - b[k]) / abs(b[k]) if b[k] != 0.0 else abs(a[k]) for k in a if k != "h_mm")
    if rel > CONV_TOL:
        raise refuse(f"depth integral not converged: relative change {rel:.3e} > {CONV_TOL}")
    return a, rel


def tolerance(tols: Mapping[str, Any], family: str, proj: str, z: int | None) -> float:
    t = tols["TOL"][tols["TOL_SET"][proj]]
    if family == "ATT":
        return float(tols["ATT_MU_REL"])
    if family == "DIST":
        return float(t["dist_rel"])
    if family.startswith("THIN"):
        return float(t["thin"])
    assert z is not None
    return float(t["buildz_light" if z <= 2 else "buildz_heavy"])


def sign_of(ratio: float) -> int:
    return 0 if ratio == 1.0 else (1 if ratio > 1.0 else -1)


def judge(proj: str, family: str, delta: float, se_pred: float | None, tol: float) -> tuple[str, float | None]:  # fmt: skip
    """(label, threshold) of item (6) as corrected by clarification 1 (c)."""
    if proj == "He":
        return LABEL_HE, None
    if proj == "O":
        return LABEL_O, None
    thr = max(tol / 2.0, 3.0 * se_pred) if se_pred is not None else tol / 2.0
    return (LABEL_DISC if delta >= thr else LABEL_BELOW), thr


def compute_predicates(tab_b: Any, tab_k: Any, stops: Mapping[str, Any], water: Any,
                       tols: Mapping[str, Any]) -> dict[str, Any]:  # fmt: skip
    """Components, cases and summary of the predicate.  Pure table + stopping arithmetic."""
    from ionmc.materials import ELEMENTS, N_A  # noqa: PLC0415

    rho = float(water.density_g_cm3)
    n_t = np.array([N_A * rho * water.mass_fractions[el] / ELEMENTS[el].A_g_mol * 1e-3
                    for el in WATER_ELEMENTS])  # [1/mm3]; sigma [mb] -> mm2 in Quant  # fmt: skip
    e_floor = max(float(tab_b.arrays["grid_e_per_u"][0]), float(tab_k.arrays["grid_e_per_u"][0]))
    comps: list[dict[str, Any]] = []
    cases: dict[str, Any] = {}
    max_rel = 0.0
    h_rec: dict[str, float] = {}
    for case, (proj, e0, _i) in sorted((CASES_DEPTH | CASES_THIN).items()):
        thin = case in CASES_THIN
        z_p = PROJ[proj][0]
        grid_max = float(min(tab_b.arrays["grid_e_per_u"][-1], tab_k.arrays["grid_e_per_u"][-1]))
        if not (e_floor <= e0 <= grid_max):
            raise refuse(f"nominal E0 {e0} of case {case} outside the table grid")
        path = PrimaryPath(stops[proj], rho, e0, e_floor)
        qb, qk = Quant(tab_b, proj, n_t), Quant(tab_k, proj, n_t)
        n_int = N_GRID["thin" if thin else "depth"]
        n_frozen = N_FROZEN["thin" if thin else "depth"]
        cinfo: dict[str, Any] = {"proj": proj, "e_per_u": e0, "e0_mev_u": e0,
                                 "r80_csda_mm": path.r80_mm, "x_grid_mm": path.x_grid_mm,
                                 "e_min_grid_mev_u": e_floor, "kind": "thin" if thin else "depth",
                                 "stopping_range_e0_g_cm2": path.r0}  # fmt: skip
        if thin:
            tm = t_mid_mev_u(e0)
            if abs(tm - T_MID[e0]) > 0.01:
                raise refuse(f"T_mid({e0}) = {tm:.4f} differs from the frozen {T_MID[e0]}")
            cinfo |= {"t_mid_mev_u": tm, "planes_mm": [THIN_SLAB_MM]}
        else:
            cinfo |= {"x_star_mm": X_STAR_FRAC * path.r80_mm,
                      "planes_mm": [f * path.r80_mm for f in PLANES]}  # fmt: skip
        cases[str(case)] = cinfo

        def comp_rec(family: str, z: int | None, limit: float, plane: dict[str, Any],
                     kind: str | None, _case: int = case, _proj: str = proj, _qb: Quant = qb,
                     _qk: Quant = qk, _path: PrimaryPath = path, _n: int = n_int, _nf: int = n_frozen,
                     _thin: bool = thin) -> None:  # fmt: skip
            nonlocal max_rel
            u = min(limit, _path.x_grid_mm)
            mm: dict[str, float] = {}
            res: dict[str, dict[str, float]] = {}
            for arm, q in (("B", _qb), ("K", _qk)):
                comp = q.moments(kind, z) if kind else None
                r, rel = converged(q, _path, u, _n, comp)
                max_rel = max(max_rel, rel)
                res[arm] = r
                h_rec[f"case{_case}"] = r["h_mm"]
                if family == "ATT":
                    mm[arm] = -math.log(r["S"]) / u
                else:
                    mm[arm] = r["m"]
            ident = [family, _proj] if family in ("ATT", "DIST") else [family, _proj, f"z{z}"]
            if family == "BUILD-Z":
                ident.append(f"p{plane['plane_frac']}")
            rec: dict[str, Any] = {"id": "-".join(ident), "row": family, "case": _case,
                                   "proj": _proj, "z": z, **plane, "x_max_mm": u,
                                   "truncated": bool(limit > u), "e_min_grid_mev_u": e_floor,
                                   "n": _nf}  # fmt: skip
            if mm["B"] == 0.0:  # no production predicted by B: Delta is defined only if K agrees
                if mm["K"] != 0.0:
                    raise refuse(f"{rec['id']}: m_B = 0 but m_K = {mm['K']!r} (ratio undefined)")
                ratio = 1.0
            else:
                ratio = mm["K"] / mm["B"]
            delta = abs(ratio - 1.0)
            if _proj in ("He", "O") and mm["K"] != mm["B"]:  # item (15): an implementation finding
                raise refuse(f"DEFECT: {rec['id']} m_K != m_B bitwise at {_proj} (Delta {delta:.3e})")
            if family == "ATT":
                se1_b = float(GRADE.att_se_rel(res["B"]["S"], _nf))
                se1_k = float(GRADE.att_se_rel(res["K"]["S"], _nf))
                se_pred = math.hypot(se1_b, se1_k)  # section B.5 per arm, in quadrature
                rec |= {"S_B": res["B"]["S"], "S_K": res["K"]["S"]}
            else:
                m1, m2 = res["B"]["m"], res["B"]["M2"]
                se1_b = math.sqrt(m2) / m1 / math.sqrt(_nf) if m1 > 0.0 else float("nan")
                k1, k2 = res["K"]["m"], res["K"]["M2"]
                se1_k = math.sqrt(k2) / k1 / math.sqrt(_nf) if k1 > 0.0 else float("nan")
                se_pred = SQRT2 * se1_b
            tol = tolerance(tols, family, _proj, z)
            label, thr = judge(_proj, family, delta, se_pred if math.isfinite(se_pred) else None, tol)
            rec |= {"m_B": mm["B"], "m_K": mm["K"], "ratio": ratio, "delta": delta,
                    "predicted_sign": sign_of(ratio), "se_pred": se_pred,
                    "se_pred_single_B": se1_b, "se_pred_single_K": se1_k, "tol": tol,
                    "threshold": thr, "label": label,
                    "k_evidence_eligible": bool(_proj == "C" and label == LABEL_DISC),
                    "can_contradict_K": _proj in ("C", "O"),
                    "tolerance_set": tols["TOL_SET"][_proj]}  # fmt: skip
            comps.append(rec)

        if thin:
            for z in (z_p - 1, z_p - 2):
                if z < 1:
                    continue
                for fam in ("THIN", "THIN-PA", "THIN-PV"):
                    comp_rec(fam, z, THIN_SLAB_MM, {"plane_mm": THIN_SLAB_MM}, "count")
            continue
        comp_rec("ATT", z_p, X_STAR_FRAC * path.r80_mm,
                 {"plane_mm": X_STAR_FRAC * path.r80_mm, "plane_frac": X_STAR_FRAC}, None)
        for z in range(1, z_p):
            for f in PLANES:
                comp_rec("BUILD-Z", z, f * path.r80_mm,
                         {"plane_mm": f * path.r80_mm, "plane_frac": f}, "count")
        comp_rec("DIST", None, path.r80_mm, {"plane_mm": path.r80_mm, "plane_frac": 1.0}, "dist")
        for fam in ("LAT-FRAG", "TD-FULL-N"):
            comps.append({"id": f"{fam}-{proj}", "row": fam, "case": case, "proj": proj, "z": None,
                          "m_B": None, "m_K": None, "ratio": None, "delta": None,
                          "predicted_sign": None, "se_pred": None, "threshold": None,
                          "label": LABEL_NOPRED, "k_evidence_eligible": False,
                          "can_contradict_K": False})  # fmt: skip
        if proj == "C":
            qb, qk = Quant(tab_b, "C", n_t), Quant(tab_k, "C", n_t)
            ratio_g = (qk.sigcc * qk.n_t[:, None]).sum(0) / (qb.sigcc * qb.n_t[:, None]).sum(0)
            cases[str(case)]["sigma_cc_water_ratio_K_over_B_grid"] = {
                "min": float(ratio_g.min()), "max": float(ratio_g.max())}  # fmt: skip
    att_c = next(c for c in comps if c["id"] == "ATT-C")
    if att_c["predicted_sign"] != -1:  # A-13 (6): K2 lowers sigma_cc,water -> S^K > S^B, mu^K < mu^B
        raise refuse("DEFECT: the predicted ATT-C sign is not -1 (K2 should lower sigma_cc,water)")
    disc = [c["id"] for c in comps if c["label"] == LABEL_DISC]
    return {"components": comps, "cases": cases,
            "grid": {"h_mm": h_rec, "n_intervals": N_GRID, "convergence_max_rel": max_rel,
                     "convergence_tol": CONV_TOL},  # fmt: skip
            "summary": {"discriminating": disc, "c_discriminating_count": len(disc)}}


def _walk_no_source(obj: Any) -> None:
    if isinstance(obj, Mapping):
        if "source" in obj:
            raise refuse("a record key named 'source' is forbidden")
        for v in obj.values():
            _walk_no_source(v)
    elif isinstance(obj, list):
        for v in obj:
            _walk_no_source(v)


def cmd_predicates(out: Path, plan_path: Path | None = None) -> int:
    require_clean_tree()
    path = out / PRED_NAME
    _refuse_existing(path)
    plan = plan_path or ROOT / PLAN_REL
    tols = check_tolerances()
    ident = code_identity()
    tab_b, tab_k = load_tables()
    tabs = {"B": check_table(tab_b, DEFAULT_TABLE_ID, False),
            "K": check_table(tab_k, CANDIDATE_TABLE_ID, True)}  # fmt: skip
    stops, water, stop_id = load_stopping()
    body = compute_predicates(tab_b, tab_k, stops, water, tols)
    from ionmc.materials import ELEMENTS, N_A  # noqa: PLC0415

    rho = float(water.density_g_cm3)
    doc = {"schema": SCHEMA_PRED, **ident, "dirty": False, "plan_rel": PLAN_REL,
           "plan_sha256": B.sha256_bytes(plan.read_bytes()),
           "a13_rule_text_sha256": a13_rule_text_sha256(plan), "tables": tabs,
           "stopping": stop_id,
           "water": {"density_g_cm3": rho,
                     **{f"n_{el}_per_mm3": N_A * rho * water.mass_fractions[el]
                        / ELEMENTS[el].A_g_mol * 1e-3 for el in WATER_ELEMENTS}},  # fmt: skip
           "n_frozen": N_FROZEN,
           "tolerances": {**tols, "grader_sha256": B.sha256_bytes(
               (HERE / "v3009_grade.py").read_bytes())},  # fmt: skip
           "rule": "DISCRIMINATING iff delta >= max(tol/2, 3 SE_pred); SE_pred = sqrt(2) x "
                   "single-arm compound-Poisson relative SE (ATT: section B.5 per arm in "
                   "quadrature) (A-13 (6), clarification 1 (c), clarification 2 (c)); "
                   "R80_CSDA = CSDA range at the nominal E0 (stated proxy, clarification 2 (a))",
           **body, "domain_disclosure": DOMAIN_DISCLOSURE, "labels": ["single-node", "same-technique"],
           "not_a_clinical_claim": True, "footer": FOOTER}  # fmt: skip
    _walk_no_source(doc)
    B.write_json(path, doc)
    return 0


# =============================================================================================
# (C) seeds --par-hist: the six PAR-HIST-at-S seeds (clarification 4 (g))
# =============================================================================================
SCHEMA_PARHIST_LEDGER = 1
PARHIST_N = 200  # histories per case and arm (b1.PAR_HIST_N, asserted equal on the host)


def parhist_entries() -> list[dict[str, Any]]:
    """frag9 row 45: ``seed = 20900000 + 100 * 45 + k``, ``k = 10 (i - 1) + a``, i = 1..3 for He 150,
    C 250, O 300 and a = 0 (B), 1 (K)."""
    out = []
    for i, case in enumerate(PARHIST_CASES, start=1):
        for a, arm in enumerate(PARHIST_ARMS):
            k = 10 * (i - 1) + a
            out.append({"seed": BASE + 100 * PARHIST_ROW + k, "r": PARHIST_ROW, "k": k, "i": i,
                        "case": case, "arm": arm, "n": PARHIST_N,
                        "candidate": "a12-k" if arm == "K" else "none",
                        "purpose": "A-13 PAR-HIST at the evidence SHA", "status": "planned",
                        "run_id": None, "record_sha256": None})  # fmt: skip
    return out


def parhist_doc(guard: Mapping[str, Any], ident: Mapping[str, str], plan_path: Path) -> dict[str, Any]:
    return {"schema": SCHEMA_PARHIST_LEDGER, "family": FAMILY, "base": BASE, "row": PARHIST_ROW,
            "rule": "seed = 20900000 + 100 * 45 + k; k = 10 (i - 1) + a; i = 1, 2, 3 for He 150, "
                    "C 250, O 300; a = 0 (B), 1 (K) (A-13 clarification 4 (g), item (8))",
            **ident, "plan_rel": PLAN_REL, "plan_sha256": B.sha256_bytes(plan_path.read_bytes()),
            "a13_rule_text_sha256": a13_rule_text_sha256(plan_path), "guard": dict(guard),
            "entries": parhist_entries(), "not_a_clinical_claim": True, "footer": FOOTER}  # fmt: skip


def parhist_validate(doc: Mapping[str, Any]) -> str | None:
    if (doc.get("schema") != SCHEMA_PARHIST_LEDGER or doc.get("family") != FAMILY
            or doc.get("base") != BASE or doc.get("row") != PARHIST_ROW):  # fmt: skip
        return "PAR-HIST ledger header differs"
    entries = doc.get("entries")
    if not isinstance(entries, list) or not all(isinstance(e, Mapping) for e in entries):
        return "PAR-HIST ledger entries missing or malformed"
    if _strip(entries) != _strip(parhist_entries()):
        return "PAR-HIST ledger entries differ from the complete planned set"
    for e in entries:
        if e.get("status") not in ("planned", "consumed"):
            return f"PAR-HIST entry (seed {e.get('seed')}) has status {e.get('status')!r}"
    return None


def cmd_seeds_parhist(out: Path, plan_path: Path | None = None) -> int:
    require_clean_tree()
    path = out / PARHIST_LEDGER_NAME
    _refuse_existing(path)
    plan = plan_path or ROOT / PLAN_REL
    ident = code_identity()
    ev, rh, tp = evidence_entries(), rehearsal_entries(), topas_block()["entries"]
    ph = parhist_entries()
    guard = collision_guard(ev, rh, tp, parhist=ph)
    B.write_json(path, parhist_doc(guard, ident, plan))
    return 0


# =============================================================================================
# (D) host subcommands: hold marker, gates, argv, arms, transport (clarification 4)
# =============================================================================================
SCHEMA_RUN = "ionmc-v3009-c3-run-1"
SCHEMA_PARHIST = "ionmc-v3009-c3-par-hist-1"
HOLD_ANSWERED = "answered by the operator; no model change"
_HOLD_DEFAULT_RE = re.compile(r"default \(B\) recorded at (\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z)")
_ISO_Z = "%Y-%m-%dT%H:%M:%SZ"
THREAD_VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")


def _hold_lines(plan_text: str) -> list[str]:
    return [ln for ln in plan_text.splitlines()
            if ln.startswith("- 2026-12-") and HOLD_LITERAL in ln and HOLD_IR in ln]  # fmt: skip


HOLD_IR_DIR = f"reference_requests/interventions/{HOLD_IR}"
HOLD_REQUEST_REL = f"{HOLD_IR_DIR}/request.json"
HOLD_RESPONSE_REL = f"{HOLD_IR_DIR}/response.json"
_HOLD_SHA_RE = re.compile(r"response sha256 ([0-9a-f]{64})(?![0-9a-f])")
HOLD_OUTCOMES = ("default-B", "answered")
HOLD_KEYS = ("hold_outcome", "hold_response_sha256", "hold_disposition_sha256", "hold_amendment_heading")


def head_blob(rel: str, rev: str = "HEAD") -> bytes | None:
    """The COMMITTED blob ``<rev>:<rel>`` (never the working tree); ``None`` if it is not there."""
    r = _git_raw("show", f"{rev}:{rel}")
    return r.stdout if r.returncode == 0 else None


def _json_obj(raw: bytes | None) -> dict[str, Any] | None:
    if raw is None:
        return None
    try:
        doc = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, ValueError):
        return None
    return doc if isinstance(doc, dict) else None


HOLD_DISPOSITION_NAME = "hold-disposition.json"
HOLD_DISPOSITION_REL = f"validation/results/nuclear/v3-009/c3/{HOLD_DISPOSITION_NAME}"
SCHEMA_HOLD_DISPOSITION = "ionmc-c3-hold-disposition-1"
HOLD_DISPOSITIONS = ("no_model_change", "model_changed")
_HOLD_DISP_SHA_RE = re.compile(r"disposition sha256 ([0-9a-f]{64})(?![0-9a-f])")
_HOLD_DISP_KEYS = frozenset({"schema", "request_id", "response_sha256", "disposition", "amendment_heading",
                             "amendment_text_sha256", "review_id", "recorded_at_utc"})  # fmt: skip
_REVIEW_ID_RE = re.compile(r"REVIEW-[0-9a-f]{32}")
_HOLD_HEX64 = re.compile(r"[0-9a-f]{64}")


def plan_section_bytes(plan_text: str, heading: str) -> bytes | None:
    """The plan section that starts at the line equal to ``heading`` and runs up to (not including)
    the next line that starts with ``## `` or ``### ``; ``None`` unless the heading line occurs exactly
    once.  Bytes are the UTF-8 encoding of the lines with their original line endings."""
    lines = plan_text.splitlines(keepends=True)
    at = [i for i, ln in enumerate(lines) if ln.rstrip("\r\n") == heading]
    if len(at) != 1:
        return None
    end = len(lines)
    for j in range(at[0] + 1, len(lines)):
        if lines[j].startswith(("## ", "### ")):
            end = j
            break
    return "".join(lines[at[0]:end]).encode("utf-8")


def hold_disposition_load(blob: bytes | None) -> dict[str, Any]:
    """Parse and validate the committed hold-disposition record (a HEAD blob); refuses (exit 2) on any
    schema, field, type or format problem.  Exactly the eight keys of ``_HOLD_DISP_KEYS``."""
    doc = _json_obj(blob)
    if doc is None:
        raise refuse(f"{HOLD_DISPOSITION_REL} is not committed at HEAD as a JSON object")
    if set(doc) != _HOLD_DISP_KEYS:
        raise refuse(f"{HOLD_DISPOSITION_NAME} keys differ from the schema: "
                     f"{sorted(set(doc) ^ _HOLD_DISP_KEYS)}")  # fmt: skip
    if doc["schema"] != SCHEMA_HOLD_DISPOSITION:
        raise refuse(f"{HOLD_DISPOSITION_NAME} schema is not {SCHEMA_HOLD_DISPOSITION}")
    if doc["request_id"] != HOLD_IR:
        raise refuse(f"{HOLD_DISPOSITION_NAME} request_id is not {HOLD_IR}")
    for k in ("response_sha256", "amendment_text_sha256"):
        if not isinstance(doc[k], str) or not _HOLD_HEX64.fullmatch(doc[k]):
            raise refuse(f"{HOLD_DISPOSITION_NAME} {k} is not a sha256")
    if doc["disposition"] not in HOLD_DISPOSITIONS:
        raise refuse(f"{HOLD_DISPOSITION_NAME} disposition is not one of {HOLD_DISPOSITIONS}")
    if not isinstance(doc["amendment_heading"], str) or not doc["amendment_heading"].startswith("#"):
        raise refuse(f"{HOLD_DISPOSITION_NAME} amendment_heading is not a plan heading line")
    if not isinstance(doc["review_id"], str) or not _REVIEW_ID_RE.fullmatch(doc["review_id"]):
        raise refuse(f"{HOLD_DISPOSITION_NAME} review_id is not REVIEW-<32 hex>")
    try:
        at = datetime.fromisoformat(str(doc["recorded_at_utc"]).replace("Z", "+00:00"))
    except ValueError:
        raise refuse(f"{HOLD_DISPOSITION_NAME} recorded_at_utc is not ISO-8601") from None
    if at.tzinfo is None:
        raise refuse(f"{HOLD_DISPOSITION_NAME} recorded_at_utc is not timezone-aware")
    return doc


def _answered_problem(ln: str, plan_text: str, now_utc: datetime, blob: Callable[[str], bytes | None]
                      ) -> tuple[str | None, dict[str, Any]]:  # fmt: skip
    """The 'answered' outcome is bound to the committed intervention resolution record AND to a
    committed write-once disposition record (the response PROVIDES data; only a prospective amendment
    clears the hold).  Required: request.json resolved; response.json for the same request id with a
    parseable ``resolved_at_utc`` <= now; the marker line quotes ``response sha256 <hex>`` of the
    committed response.json bytes and ``disposition sha256 <hex>`` of the committed
    ``hold-disposition.json`` bytes; that record names the same request and response sha256, has
    disposition ``no_model_change`` (``model_changed`` leaves the hold in force: B1-R re-run
    required), its amendment heading occurs exactly once in the plan and the sha256 of that section
    equals ``amendment_text_sha256``; and now >= ``recorded_at_utc``.  Returns ``(reason, extra)``."""
    none: dict[str, Any] = {}
    req_raw, resp_raw = blob(HOLD_REQUEST_REL), blob(HOLD_RESPONSE_REL)
    req, resp = _json_obj(req_raw), _json_obj(resp_raw)
    if req is None or req.get("status") != "resolved" or req.get("request_id") != HOLD_IR:
        return f"{HOLD_REQUEST_REL} is not committed at HEAD as a resolved request of {HOLD_IR}", none
    if resp is None or resp.get("request_id") != HOLD_IR:
        return f"{HOLD_RESPONSE_REL} is not committed at HEAD for {HOLD_IR}", none
    try:
        at = datetime.fromisoformat(str(resp.get("resolved_at_utc")))
    except ValueError:
        return "the committed response.json has no parseable resolved_at_utc", none
    if at.tzinfo is None:
        return "the committed response.json resolved_at_utc is not timezone-aware", none
    m = _HOLD_SHA_RE.search(ln)
    got = _sha(resp_raw or b"")
    if m is None or m.group(1) != got:
        return ("the marker line does not quote `response sha256 <sha256 of the committed "
                f"response.json>` ({got})"), none  # fmt: skip
    if now_utc < at:
        return f"the host clock is before the intervention resolution {at.isoformat()}", none
    disp_raw = blob(HOLD_DISPOSITION_REL)
    if disp_raw is None:
        return (f"{HOLD_DISPOSITION_REL} is not committed at HEAD (the committed response provides data; "
                "only a committed disposition bound to a prospective amendment clears the hold)"), none  # fmt: skip
    try:
        disp = hold_disposition_load(disp_raw)
    except SystemExit:
        return f"{HOLD_DISPOSITION_NAME} is invalid (see the message above)", none
    if disp["response_sha256"] != got:
        return f"{HOLD_DISPOSITION_NAME} response_sha256 differs from the committed response.json", none
    if disp["disposition"] != "no_model_change":
        return "the amendment changed the model: B1-R re-run required", none
    section = plan_section_bytes(plan_text, disp["amendment_heading"])
    if section is None:
        return f"the amendment heading {disp['amendment_heading']!r} is not exactly once in the plan", none
    if _sha(section) != disp["amendment_text_sha256"]:
        return "the amendment section sha256 differs from amendment_text_sha256 of the disposition", none
    dsha = _sha(disp_raw)
    dm = _HOLD_DISP_SHA_RE.search(ln)
    if dm is None or dm.group(1) != dsha:
        return ("the marker line does not quote `disposition sha256 <sha256 of the committed "
                f"hold-disposition.json>` ({dsha})"), none  # fmt: skip
    rec_at = datetime.fromisoformat(str(disp["recorded_at_utc"]).replace("Z", "+00:00"))
    if now_utc < rec_at:
        return f"the host clock is before the disposition record {rec_at.isoformat()}", none
    return None, {"hold_response_sha256": got, "hold_disposition_sha256": dsha,
                  "hold_amendment_heading": disp["amendment_heading"]}  # fmt: skip


def hold_evaluate(plan_text: str, now_utc: datetime, *, blob: Callable[[str], bytes | None] | None = None
                  ) -> tuple[str | None, dict[str, Any]]:  # fmt: skip
    """Item (13) hold marker (clarification 4 (a)): ``(reason, info)``; ``reason is None`` = cleared.
    Exactly one plan line starting ``- 2026-12-`` with the literals ``A-13 item (13) hold cleared``
    and the IR id, and exactly one outcome:

    - ``answered by the operator; no model change`` plus ``response sha256 <64 hex>`` and
      ``disposition sha256 <64 hex>``: bound to the committed ``request.json`` (resolved),
      ``response.json`` and the write-once ``hold-disposition.json`` (see ``_answered_problem``);
    - ``default (B) recorded at <ISO-8601 Z>`` (instant >= ``HOLD_EARLIEST``, <= ``now_utc``), valid
      only while the IR has no committed ``response.json`` and is not resolved.

    ``blob(rel)`` returns the committed HEAD blob (default ``head_blob``).  ``info`` carries
    ``hold_outcome`` ("default-B" | "answered"), ``hold_response_sha256``, ``hold_disposition_sha256``
    and ``hold_amendment_heading`` (the last three None for default-B)."""
    if now_utc.tzinfo is None:
        raise ValueError("now_utc must be timezone-aware")
    blob = blob or head_blob
    info: dict[str, Any] = {"hold_outcome": None, "hold_response_sha256": None,
                            "hold_disposition_sha256": None, "hold_amendment_heading": None}  # fmt: skip
    lines = _hold_lines(plan_text)
    if len(lines) != 1:
        return f"{len(lines)} hold-marker lines in the plan (exactly one is required)", info
    ln = lines[0]
    answered = HOLD_ANSWERED in ln
    default = "default (B) recorded at" in ln
    if answered == default:
        return "the marker line has neither or both of the two allowed outcomes", info
    if answered:
        why, extra = _answered_problem(ln, plan_text, now_utc, blob)
        if why is None:
            info = {"hold_outcome": "answered", **extra}
        return why, info
    m = _HOLD_DEFAULT_RE.search(ln)
    if m is None:
        return "the default (B) instant is not an ISO-8601 UTC time (YYYY-MM-DDTHH:MM:SSZ)", info
    instant = datetime.strptime(m.group(1), _ISO_Z).replace(tzinfo=UTC)
    if instant < datetime.strptime(HOLD_EARLIEST, _ISO_Z).replace(tzinfo=UTC):
        return f"the default (B) instant {m.group(1)} is earlier than {HOLD_EARLIEST}", info
    if now_utc < instant:
        return f"the host clock is before the recorded instant {m.group(1)}", info
    req = _json_obj(blob(HOLD_REQUEST_REL))
    if blob(HOLD_RESPONSE_REL) is not None or (req or {}).get("status") == "resolved":
        return ("the default (B) path is closed: the intervention has a committed response.json or "
                "is resolved (a dated amendment / clarification must handle it)"), info  # fmt: skip
    info["hold_outcome"] = "default-B"
    return None, info


def hold_cleared(plan_text: str, now_utc: datetime, *, blob: Callable[[str], bytes | None] | None = None
                 ) -> str | None:  # fmt: skip
    """``None`` = cleared, else the reason (see ``hold_evaluate``)."""
    return hold_evaluate(plan_text, now_utc, blob=blob)[0]


def require_hold_info(now_utc: datetime | None = None, *, blob: Callable[[str], bytes | None] | None = None
                      ) -> dict[str, Any]:  # fmt: skip
    """Refuse (exit 2) unless the hold marker of the plan at ``ROOT`` holds (bound to the committed
    intervention record); returns ``{hold_marker_sha256, hold_outcome, hold_response_sha256}``.
    Called by ``rehearse`` / ``run`` before any transport module is imported."""
    text = (ROOT / PLAN_REL).read_text(encoding="utf-8")
    why, info = hold_evaluate(text, now_utc or datetime.now(UTC), blob=blob)
    if why is not None:
        raise refuse(f"the hold of A-13 item (13) is not cleared: {why}")
    return {"hold_marker_sha256": str(B.sha256_bytes(_hold_lines(text)[0].encode("utf-8"))), **info}


def require_hold_cleared(now_utc: datetime | None = None) -> str:
    """The sha256 of the marker line (see ``require_hold_info``)."""
    return str(require_hold_info(now_utc)["hold_marker_sha256"])


def host_thread_probe() -> dict[str, Any]:
    return dict(D.thread_probe())


def c3_host_gate(mode: str) -> dict[str, Any]:
    """Gates of every host job (clarification 4 (d)); exit 2 on any failure.  Returns the identity
    context written into the records."""
    if mode not in GENERATED_SUBDIR:
        raise ValueError(mode)
    require_clean_tree("host")
    ident = code_identity()
    obs = D.observed_host_env()
    if os.environ.get("IONMC_SINGLE_PROCESS") != "1" or any(obs.get(k) != "1" for k in THREAD_VARS):
        raise refuse("IONMC_SINGLE_PROCESS=1 and every thread limit = 1 are required")
    if not ENV_BEFORE_NUMPY:
        raise refuse("the host environment was not applied before numpy")
    if ident["src_ionmc_tree"] != C3_SRC_TREE:
        raise refuse(f"HEAD:src/ionmc {ident['src_ionmc_tree']} != frozen C3_SRC_TREE {C3_SRC_TREE}")
    plan = ROOT / PLAN_REL
    a13 = a13_rule_text_sha256(plan)
    if a13 != A13_HASH_EXPECTED:
        raise refuse(f"a13 rule text sha256 {a13} != {A13_HASH_EXPECTED}")
    lpath, ppath = ROOT / C3_REL / LEDGER_NAME, ROOT / C3_REL / PRED_NAME
    if not lpath.is_file():
        raise refuse(f"{lpath} is missing")
    raw = lpath.read_bytes()
    lsha = B.sha256_bytes(raw)
    if lsha != C3_LEDGER_SHA256:
        raise refuse(f"ledger sha256 {lsha} != frozen C3_LEDGER_SHA256")
    doc = json.loads(raw.decode("utf-8"))
    why = ledger_validate_c3(doc)
    if why is not None:
        raise refuse(f"ledger invalid: {why}")
    if doc.get("a13_rule_text_sha256") != A13_HASH_EXPECTED:
        raise refuse("the ledger's a13 hash differs from the frozen one")
    if not ppath.is_file():
        raise refuse(f"{ppath} is missing")
    probe = host_thread_probe()
    if probe != D.FROZEN_THREAD_PROBE:
        raise refuse(f"thread probe {probe} != frozen {D.FROZEN_THREAD_PROBE}")
    return {**ident, "mode": mode, "a13_rule_text_sha256": a13, "ledger_sha256": lsha,
            "ledger_doc": doc, "predicates_sha256": B.sha256_bytes(ppath.read_bytes()),
            "plan_sha256": B.sha256_bytes(plan.read_bytes()), "thread_probe": probe,
            "hold_marker_sha256": None, "hold_outcome": None, "hold_response_sha256": None,
            "hold_disposition_sha256": None, "hold_amendment_heading": None}  # fmt: skip


def unit_by_name(name: str) -> dict[str, Any]:
    for u in c3_units():
        if u["unit"] == name:
            return u
    raise refuse(f"{name!r} is not one of the 28 campaign-3 units")


def check_pairing(u: Mapping[str, Any]) -> None:
    """Item (5) / clarification 4 (d): K only at cases 23, 24, 26, 27; the model follows the arm
    (arm-less controls: M_K at C and O, M_B at He)."""
    if u["arm"] == "K":
        ok = u["case"] in K_ARM_CASES and u["model"] == "M_K"
    elif u["arm"] == "B":
        ok = u["model"] == "M_B"
    else:
        ok = u["model"] == ("M_B" if u["proj"] == "He" else "M_K")
    if not ok:
        raise refuse(f"arm/case/model pairing violated for {u['unit']}")


def expected_argv_c3(entry: Mapping[str, Any]) -> list[str]:
    """The planned host argv (a pure function; no run id, output or table option, S7a fix 5)."""
    base = [D.HOST_PYTHON, SELF_REL]
    cmd = entry.get("cmd")
    if cmd == "rehearse":
        return [*base, "rehearse"]
    if cmd == "witness":
        return [*base, "witness"]
    if cmd == "run" and entry.get("par_hist"):
        if entry.get("case") not in PARHIST_CASES or entry.get("arm") not in PARHIST_ARMS:
            raise refuse(f"PAR-HIST entry {dict(entry)} is not one of the six planned jobs")
        return [*base, "run", "--par-hist", "--case", entry["case"], "--arm", entry["arm"]]
    if cmd == "run":
        return [*base, "run", "--unit", unit_by_name(str(entry.get("unit")))["unit"]]
    raise refuse(f"{cmd!r} is not a host subcommand")


def arm_config(u: Mapping[str, Any]) -> tuple[str | None, dict[str, Any], bool]:
    """``(table_id, physics_extra, nuclear)`` of a unit (mirror of b1 ``arm_of``).  The nuclear-off
    controls run without table and selector whatever the ledger model says (clarification 4 (f);
    the selector is refused without nuclear and M_K = M_B for EM only)."""
    if u["control"] == "nuclear-off":
        return None, {}, False
    if u["model"] == "M_K":
        from ionmc import config as cfg  # noqa: PLC0415

        if cfg.A13_CANDIDATE_TABLE_ID != CANDIDATE_TABLE_ID:
            raise refuse("the engine's candidate table id differs from the c3 constant")
        return CANDIDATE_TABLE_ID, {**D.EVIDENCE_PHYSICS_EXTRA, "nuclear_ion_candidate": "a12-k"}, True
    if u["model"] != "M_B":
        raise refuse(f"unknown model {u['model']!r}")
    return D.EVIDENCE_TABLE_ID, dict(D.EVIDENCE_PHYSICS_EXTRA), True


def unit_plan(unit: str | Mapping[str, Any], shard: int, mode: str) -> dict[str, Any]:
    """The shard plan ``p`` (driver convention) of one (unit, shard) in ``mode``: seed from the
    ledger's planned entries; rehearsal N = 2 batches x 50, evidence N = the unit's n, batches n/50."""
    if mode not in GENERATED_SUBDIR or shard not in (0, 1):
        raise ValueError((mode, shard))
    u = unit_by_name(unit) if isinstance(unit, str) else dict(unit)
    ents = evidence_entries() if mode == "evidence" else rehearsal_entries()
    ent = next(e for e in ents if e["unit"] == u["unit"] and e["shard"] == shard)
    if mode == "rehearsal":
        n, batches = REH_HIST_PER_BATCH * REH_BATCHES, REH_BATCHES
    else:
        n = int(u["n"])
        batches = int(D.campaign2_batches(n))
    return {"unit": u["unit"], "shard": shard, "seed": int(ent["seed"]), "n": n, "batches": batches,
            "ion": u["proj"], "e_per_u": u["e_per_u"], "thin": u["thin"],
            "nuclear": u["control"] != "nuclear-off", "control": u["control"], "row": u["row"],
            "arm": u["arm"], "model": u["model"], "case": u["case"], "mode": mode}  # fmt: skip


def build_eff(p: Mapping[str, Any]) -> Any:
    """``D._validate`` of the driver configuration with the backend swapped to warp-cpu (float64,
    one worker); the nuclear-off controls carry the plain ``control`` "none"."""
    import dataclasses  # noqa: PLC0415

    table_id, extra, nuclear = arm_config(p)
    q = {"ion": p["ion"], "e_per_u": p["e_per_u"], "thin": p["thin"], "nuclear": nuclear,
         "control": p["control"] if nuclear else "none"}  # fmt: skip
    c = D.build_config(q, int(p["n"]), int(p["batches"]), int(p["seed"]), table_id or "", extra)
    c = dataclasses.replace(c, run=dataclasses.replace(
        c.run, backend="warp-cpu", memory_budget_bytes=C3_MEMORY_BUDGET))
    return D._validate(c)


def versions() -> dict[str, str]:
    wp = importlib.import_module("warp")
    return {"python": sys.version.split()[0], "numpy": np.__version__, "warp": wp.config.version}


def hardware() -> dict[str, Any]:
    import platform  # noqa: PLC0415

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


def host_common(ctx: Mapping[str, Any], eff: Any, backend: str) -> dict[str, Any]:
    """Provenance shared by every host record (identity, environment, table, ledger, plan, marker)."""
    s = eff.ion_nuclear.summary() if eff.ion_nuclear is not None else None
    out: dict[str, Any] = {
        "code_sha": ctx["code_sha"], "dirty": False, "src_ionmc_tree": ctx["src_ionmc_tree"],
        "host_env": D.observed_host_env(), "host_env_before_numpy": ENV_BEFORE_NUMPY,
        "thread_probe": ctx["thread_probe"], "versions": versions(), "hardware": hardware(),
        "backend": backend, "precision": "float64", "cpu_workers": 1,
        "table_id": None if eff.ion_nuclear is None else str(eff.ion_nuclear.table.table_id),
        "npz_sha256": None if s is None else s.get("npz_sha256"),
        "ledger_sha256": ctx["ledger_sha256"], "predicates_sha256": ctx["predicates_sha256"],
        "a13_rule_text_sha256": ctx["a13_rule_text_sha256"], "plan_sha256": ctx["plan_sha256"],
        "hold_marker_sha256": ctx["hold_marker_sha256"], "hold_outcome": ctx["hold_outcome"],
        "hold_response_sha256": ctx["hold_response_sha256"],
        "hold_disposition_sha256": ctx["hold_disposition_sha256"],
        "hold_amendment_heading": ctx["hold_amendment_heading"], "not_a_clinical_claim": True,
        "footer": FOOTER}  # fmt: skip
    if s is not None and "ion_candidate" in s:  # K arm: name, table id, labels, K1 status, class
        out["ion_candidate"] = s["ion_candidate"]
    return out


def shard_record(p: Mapping[str, Any], eff: Any, part: Any, res: Any, wall: float,
                 ctx: Mapping[str, Any], extra: Mapping[str, Any]) -> dict[str, Any]:  # fmt: skip
    table_id, physics_extra, _ = arm_config(p)
    rec: dict[str, Any] = {
        "schema": SCHEMA_RUN, "mode": p["mode"], "row": p["row"], "plan": dict(p), "n": p["n"],
        "batches": p["batches"], "wall_s": wall, "hist_per_s": p["n"] / wall,
        "initial_mev": float(res.energy_balance.initial_mev), "valid": bool(res.valid),
        "sig": D._sig(eff), "accounting": D._accounting(res), "table_request": table_id,
        "eff_digest": D.eff_digest(eff), "physics_extra": physics_extra,
        "effective_control": (res.effective_config.summary().get("nuclear") or {}).get(
            "nuclear_control", "none"),
        "backend_qualification": part.meta.get("backend_qualification"),
        "memory_budget_bytes": int(eff.run.memory_budget_bytes),
        "ledger_model": p["model"], "ledger_control": p["control"],
        **host_common(ctx, eff, "warp-cpu"), **extra}  # fmt: skip
    if p["control"] == "nuclear-off":
        rec["note"] = "nuclear off: no nuclear table; M_K = M_B"
    if p["model"] == "M_K" and p["control"] != "nuclear-off":
        rec["labels"] = ["single-node", "same-technique"]
        rec["domain_disclosure"] = DOMAIN_DISCLOSURE
    _walk_no_source(rec)
    return rec


def out_dir_of(mode: str) -> Path:
    return ROOT / "validation" / "generated" / "v3009" / GENERATED_SUBDIR[mode]


def require_c3_frozen(what: str) -> None:
    """Campaign-3 freeze (A-13 clarification 8 (c)): the A-7 generation cap and the B1-R source tree
    ``C3_SRC_TREE``.  The campaign-2 probe binding is not a campaign-3 gate."""
    reference = importlib.import_module("ionmc.transport.reference")  # no static transport import (AST test)
    cap = D.frozen_cap()
    if cap is None or reference.ION_GENERATION_CAP != cap:
        raise refuse(f"{what}: A-7 is not frozen (cap) or the generation cap is not the frozen {cap}")
    tree = D.git_src_tree()
    if tree != C3_SRC_TREE:
        raise refuse(f"{what}: src/ionmc tree {tree} != frozen C3_SRC_TREE {C3_SRC_TREE}")
    dsha = B.sha256_bytes((ROOT / "validation/scripts/nuclear/v3009_driver.py").read_bytes())
    if dsha != C3_DRIVER_SHA256:
        raise refuse(f"{what}: v3009_driver.py sha256 {dsha} != frozen C3_DRIVER_SHA256 {C3_DRIVER_SHA256}")


def run_shard_c3(p: Mapping[str, Any], mode: str, ctx: Mapping[str, Any],
                 extra: Mapping[str, Any] | None = None) -> tuple[Path, dict[str, Any]]:  # fmt: skip
    """Transport histories ``[0, n)`` of one shard on warp-cpu float64 and write the partial (json +
    pkl) through the driver's ``write_partial``.  The transport module is imported here, after the
    hold marker and the gates (the AST of the file names no transport import)."""
    require_c3_frozen("c3 shard")
    eff = build_eff(p)
    run_range = importlib.import_module("ionmc.transport.run").run_range
    t0 = time.perf_counter()
    part = run_range(eff, 0, int(p["n"]))
    wall = time.perf_counter() - t0
    res = D._finish(eff, [part])
    rec = shard_record(p, eff, part, res, wall, ctx, extra or {})
    return D.write_partial(rec, part, rehearsal=(mode == "rehearsal"), out_dir=out_dir_of(mode)), rec


def cons5_status(u: Mapping[str, Any], recs: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    """Per-unit CONS-5 from the shard partials' counters, RECOMPUTED against the grader's frozen
    bounds (``recompute_violations``; ``unit_status`` is not used: it exempts the campaign-2 names
    only).  Units without counters are exempt iff their control is ``nuclear-off``."""
    nuclear_off = u["control"] == "nuclear-off"
    blocks = [(r.get("accounting") or {}).get("cons5") for r in recs]
    if all(b is None for b in blocks):
        return {"nuclear_off": nuclear_off, "has_counters": False,
                "violations": [] if nuclear_off else ["no_counters"]}  # fmt: skip
    viol: set[str] = set()
    for r, b in zip(recs, blocks, strict=True):
        if b is None:
            viol.add("no_counters")
            continue
        try:
            viol.update(GRADE.recompute_violations(b, f"{u['unit']}-s{r['plan']['shard']}"))
        except GRADE.GradeError as exc:
            viol.add(f"malformed: {exc}")
    return {"nuclear_off": False, "has_counters": True, "violations": sorted(viol)}


def cons5_line(u: Mapping[str, Any], recs: Sequence[Mapping[str, Any]]) -> str:
    st = cons5_status(u, recs)
    n = sum(int(r["n"]) for r in recs)
    if st["nuclear_off"]:
        what = "nuclear-off (no counters, exempt)"
    elif st["violations"]:
        what = "VIOLATION " + ", ".join(st["violations"])
    else:
        what = "within bounds"
    return f"CONS-5 {u['unit']}: n={n} {what}"


def _published(mode: str, pattern: str) -> list[Path]:
    return sorted((ROOT / "validation" / "generated").glob(f"RUN-*/v3009/{GENERATED_SUBDIR[mode]}/{pattern}"))


def _existing_outputs(mode: str, pattern: str) -> list[Path]:
    d = out_dir_of(mode)
    return [*sorted(d.glob(pattern)), *_published(mode, pattern)]


def _bound_units(path: Path) -> set[str]:
    if not path.is_file():
        return set()
    doc = json.loads(path.read_text(encoding="utf-8"))
    ents = doc.get("entries", []) if isinstance(doc, Mapping) else []
    return {str(e.get("unit")) for e in ents if isinstance(e, Mapping)}


def require_rehearsal_unconsumed(ctx: Mapping[str, Any]) -> None:
    ents = [e for e in ctx["ledger_doc"]["entries"] if e["purpose"] == "rehearsal"]
    if len(ents) != 56 or any(e["status"] != "planned" for e in ents):
        raise refuse("every one of the 56 rehearsal ledger entries must be planned")
    if (ROOT / C3_REL / REHEARSAL_NAME).exists() or _existing_outputs("rehearsal", "*"):
        raise refuse("a rehearsal record or a published / local rehearsal artifact already exists")


def cmd_rehearse_gates() -> int:
    """Sandbox pre-flight (A-13 clarification 8 (c)): every host gate and all 56 rehearsal unit plans,
    without transport; writes nothing."""
    ctx = c3_host_gate("rehearsal")
    ctx.update(require_hold_info())
    require_rehearsal_unconsumed(ctx)
    require_c3_frozen("c3 shard")
    importlib.import_module("ionmc.transport.run")
    n = 0
    for u in c3_units():
        for sh in (0, 1):
            build_eff(unit_plan(u, sh, "rehearsal"))
            n += 1
    print(f"gates OK ({n} unit plans)", flush=True)
    return 0


def cmd_rehearse() -> int:
    ctx = c3_host_gate("rehearsal")
    ctx.update(require_hold_info())
    require_rehearsal_unconsumed(ctx)
    for u in c3_units():
        recs = [run_shard_c3(unit_plan(u, sh, "rehearsal"), "rehearsal", ctx)[1] for sh in (0, 1)]
        print(cons5_line(u, recs), flush=True)
    return 0  # a scientific outcome never sets a non-zero exit


def _git_ok(*args: str) -> bool:
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, check=False).returncode == 0


def _verify_run_record(*args: Any, **kw: Any) -> tuple[str, str]:
    """The signed-record verifier of ``infrastructure/validation/host_run_records`` (indirection)."""
    status, why = D._host_modules()[1].verify_run_record(*args, **kw)
    return str(status), str(why)


REH_STAGE_REL = ".ionmc-cache/v3009-c3-rehearsal-stage"
"""Write-once copy of the 112 published rehearsal artifacts (and nothing else), laid out as
``<RUN>/v3009/c3-rehearsal/<name>``.  The controlled host runner snapshots the ignored
``.ionmc-cache`` tree as inputs while ``validation/generated`` is fresh and empty, so ``run --unit``
recomputes the rehearsal record from this stage."""

REHEARSAL_POST_FIELDS: frozenset[str] = frozenset()
"""Keys the COMMITTED rehearsal record may add after ``compute_rehearsal_record``.  The set is empty on
purpose: ``rehearse --bind`` writes ``_dump_rehearsal(compute_rehearsal_record(...))`` verbatim (no
timestamp, no reviewer field, no post-hoc annotation), and the signed host record is a separate
file.  Hence ``run --unit`` and ``seal --bind`` both require full equality; any key a future step adds
after computation must be listed here with its justification."""


REHEARSAL_VOID_RUNS: tuple[str, ...] = ("RUN-20261222T133002Z-60888a08", "RUN-20261222T181932Z-d00b2039")
"""Host runs declared VOID by A-13 clarification 7 (2026-12-22): the first rehearsal job failed at
``D.require_a7_frozen`` with ``ModuleNotFoundError: ionmc`` (no ``src`` on ``sys.path``) before any
history was transported, so it observed nothing and consumes no seed.  The second (A-13
clarification 8) failed at the campaign-2 ``D.require_a7_frozen`` tree check, also before transport.
Exactly these two runs; any later rehearsal attempt that prints a CONS-5 line or publishes an
artifact consumes the seeds."""

REHEARSAL_VOID_SHA: dict[str, str] = {
    "RUN-20261222T133002Z-60888a08": "f7848e64e0625904fa42f54b090da2ca5c6db09b",
    "RUN-20261222T181932Z-d00b2039": "c5e2c17d6775e13160f8b911c65caa8a29d7b0ce"}
"""Code sha of each void run (``sha`` == ``sha_after``)."""
REHEARSAL_VOID_RECORD_SHA256: dict[str, str] = {
    "RUN-20261222T133002Z-60888a08": "79f8151ffe4421ec389ba0120a6432b7fef5d47738457c0510802171ed7b6e71",
    "RUN-20261222T181932Z-d00b2039": "b39203a1dec74d1e4d8df6f1e3cbd2876d8c3dcb36cb726cb5a9c9140649e189"}
"""sha256 of the signed record bytes of each void run (A-13 clarification 7 (a))."""


def void_rehearsal_problem(rid: str, rec: Mapping[str, Any], raw: bytes) -> str | None:
    """``None`` if (``rec``, ``raw``) is the VOID rehearsal run of A-13 clarification 7, else the first
    reason it is not.  ``raw`` are the verified record bytes: their sha256 is pinned in
    ``REHEARSAL_VOID_RECORD_SHA256``; the field checks are cross-checks (launched, exit 1, empty
    stdout, nothing published, sha == sha_after == R).  ``output_paths`` is NOT required empty: it
    lists the two runner-created (empty) publication directories; ``output_manifest_sha256`` is null."""
    if (rid not in REHEARSAL_VOID_RUNS or rid not in REHEARSAL_VOID_RECORD_SHA256
            or rid not in REHEARSAL_VOID_SHA):  # fmt: skip
        return f"{rid} is not in REHEARSAL_VOID_RUNS"
    if B.sha256_bytes(raw) != REHEARSAL_VOID_RECORD_SHA256[rid]:
        return "the record bytes differ from the pinned void-record sha256"
    if rec.get("argv") != expected_argv_c3({"cmd": "rehearse"}):
        return "argv is not the planned rehearse command"
    checks = (("launched", True), ("exit_code", 1), ("succeeded", False), ("timed_out", False),
              ("stdout_total_chars", 0), ("stdout_truncated", False), ("stderr_truncated", False),
              ("output_manifest_sha256", None), ("output_publication_error", None),
              ("sha", REHEARSAL_VOID_SHA[rid]), ("sha_after", REHEARSAL_VOID_SHA[rid]),
              ("committed_state_unchanged", True))  # fmt: skip
    for key, want in checks:
        got = rec.get(key, "<absent>")
        if got != want or type(got) is not type(want):
            return f"{key} is {got!r}, not {want!r}"
    if rec.get("stdout") not in ("", None):
        return "stdout is not empty (a CONS-5 line may have been printed)"
    return None


def void_rehearsal_runs_present(host_records: Path) -> list[str]:
    """Sorted ids of ``REHEARSAL_VOID_RUNS`` whose record file is in ``host_records``; a present
    record that fails ``void_rehearsal_problem`` raises a refusal."""
    out: list[str] = []
    for rid in REHEARSAL_VOID_RUNS:
        path = host_records / f"{rid}.json"
        if not path.is_file():
            continue
        raw = path.read_bytes()
        why = void_rehearsal_problem(rid, json.loads(raw.decode("utf-8")), raw)
        if why is not None:
            raise refuse(f"void rehearsal run {rid} is not acceptable: {why}")
        out.append(rid)
    return sorted(out)


def _rehearsal_recompute_problem(doc: Mapping[str, Any], stage: Path | None,
                                 host_records: Path | None,
                                 evidence_sha: str | None = None) -> str | None:  # fmt: skip
    """Recompute the rehearsal record from the STAGED signed artifacts (``REH_STAGE_REL``, the
    ``.ionmc-cache`` copy the controlled host job sees; ``validation/generated`` is empty there) and
    return the first differing key path, else ``None``."""
    stage = stage if stage is not None else ROOT / REH_STAGE_REL
    host_records = host_records if host_records is not None else ROOT / ".ionmc-cache" / "host-run-records"
    want = json.loads(_dump_rehearsal(compute_rehearsal_record(stage, host_records, manifest_from_stage=True,
                                                         evidence_sha=evidence_sha)))
    have = {k: v for k, v in doc.items() if k not in REHEARSAL_POST_FIELDS}
    return _first_diff(want, have)


def require_rehearsal_pass(ctx: Mapping[str, Any],
                           blob: Callable[[str], bytes | None] | None = None,
                           stage: Path | None = None,
                           host_records: Path | None = None,
                           evidence_sha: str | None = None) -> tuple[dict[str, Any], str]:  # fmt: skip
    """Read the rehearsal record and the signed host-record copy as HEAD blobs, validate them
    completely (``rehearsal_validate_c3``: signed record, manifest, structure, CONS-5, projection),
    RECOMPUTE the record from the staged signed artifacts (``compute_rehearsal_record(stage,
    host_records, manifest_from_stage=True)``; the stage ``ROOT/REH_STAGE_REL`` is what the host job
    sees, so the canonical argv needs no option) and require equality on every key except
    ``REHEARSAL_POST_FIELDS`` (a fabricated but self-consistent PASS differs), and check that the
    code between the rehearsed commit and HEAD is unchanged.  ``evidence_sha`` (clarification 9 (c),
    ``seal --bind`` only) evaluates that clause at the evidence commit S and the S -> HEAD
    postprocessing rule instead of R -> HEAD."""
    blob = blob or head_blob
    rel = f"{C3_REL}/{REHEARSAL_NAME}"
    raw = blob(rel)
    hraw = blob(f"{C3_REL}/{REHEARSAL_HOST_RECORD_NAME}")
    if raw is None:
        raise refuse(f"no committed {REHEARSAL_NAME}: the rehearsal has not passed")
    if hraw is None:
        raise refuse(f"no committed {REHEARSAL_HOST_RECORD_NAME}: the rehearsal run is not bound")
    doc = _json_obj(raw)
    if doc is None:
        raise refuse(f"the committed {REHEARSAL_NAME} is not a JSON object")
    if doc.get("verdict") != "PASS":
        raise refuse(f"the rehearsal record verdict is {doc.get('verdict')!r}, not PASS")
    r = doc.get("code_sha")
    if not isinstance(r, str) or not re.fullmatch(r"[0-9a-f]{40}", r):
        raise refuse("the rehearsal record carries no 40-hex code_sha")
    if doc.get("src_ionmc_tree") != ctx["src_ionmc_tree"]:
        raise refuse("the rehearsal src/ionmc tree differs from HEAD's")
    ledger = _json_obj(blob(f"{C3_REL}/{LEDGER_NAME}"))
    if ledger is None:
        raise refuse("the committed c3 ledger is unreadable")
    why = rehearsal_validate_c3(doc, hraw, ledger, trust=D.pinned_trust())
    if why is not None:
        raise refuse(f"the rehearsal record is not valid: {why}")
    diff = _rehearsal_recompute_problem(doc, stage, host_records, evidence_sha)
    if diff is not None:
        raise refuse(f"the committed rehearsal record differs from its recomputation from the signed "
                     f"artifacts (first differing key path: {diff})")  # fmt: skip
    if evidence_sha is None:
        if not _git_ok("diff", "--quiet", r, "HEAD", "--", "src", "validation/scripts", "infrastructure",
                       "tests"):  # fmt: skip
            raise refuse(f"src / validation/scripts / infrastructure / tests differ between the "
                         f"rehearsed commit {r[:12]} and HEAD (the evidence code must be the rehearsed code)")
    elif not _repo_code_ok(r, evidence_sha):
        raise refuse(f"R..S code or the S -> HEAD postprocessing diff is not allowed (clarification 9 (c); "
                     f"R {r[:12]}, S {evidence_sha[:12]})")  # fmt: skip
    return doc, B.sha256_bytes(raw)


def require_unit_unconsumed(u: Mapping[str, Any], ctx: Mapping[str, Any]) -> None:
    """Ledger entries planned with the planned seed and n; one-shot (no local, published or bound
    evidence partial of the unit)."""
    want = {(e["shard"], e["seed"], e["n"]) for e in evidence_entries() if e["unit"] == u["unit"]}
    have = [e for e in ctx["ledger_doc"]["entries"] if e["unit"] == u["unit"]
            and e["purpose"] != "rehearsal"]  # fmt: skip
    if {(e["shard"], e["seed"], e["n"]) for e in have} != want or any(
            e["status"] != "planned" for e in have):  # fmt: skip
        raise refuse(f"the ledger entries of {u['unit']} are not the planned seeds / n / status")
    if (_existing_outputs("evidence", f"{u['unit']}-s*")
            or u["unit"] in _bound_units(ROOT / C3_REL / BINDING_NAME)):  # fmt: skip
        raise refuse(f"an evidence partial of {u['unit']} already exists or is bound (one-shot)")


def cmd_run_unit(unit: str, stage: Path | None = None, host_records: Path | None = None) -> int:
    u = unit_by_name(unit)
    check_pairing(u)
    ctx = c3_host_gate("evidence")
    ctx.update(require_hold_info())
    reh, reh_sha = require_rehearsal_pass(ctx, None, stage, host_records)
    require_unit_unconsumed(u, ctx)
    want = ((reh.get("units") or {}).get(u["unit"]) or {}).get("eff_digest")
    plans = [unit_plan(u, sh, "evidence") for sh in (0, 1)]
    for p in plans:  # validate-only digest check at the evidence N, before any history
        if D.eff_digest(build_eff(p)) != want:
            raise refuse(f"the evidence eff_digest of {p['unit']}-s{p['shard']} differs from the "
                         "rehearsal digest of the unit")  # fmt: skip
    ents = {e["shard"]: e for e in evidence_entries() if e["unit"] == u["unit"]}
    for p in plans:
        run_shard_c3(p, "evidence", ctx, {"rehearsal_record_sha256": reh_sha,
                                           "ledger_entry": ents[p["shard"]]})  # fmt: skip
    return 0


def cmd_witness() -> int:
    """Witness host run (archive finality): the same host gate as ``run --unit`` (clean HEAD,
    hold cleared, ledger hash, A-13 hash, src tree), NO transport; writes ONE small published artifact
    ``v3009/c3-witness/witness.json`` per run.  Two witnesses close the archive: W_S at S after the
    last PAR-HIST job (S-like: no seed binding committed) and W_T at the seal commit T (T-like: the
    binding is committed, the committed manifest does not yet carry ``seal_witness``); the signed
    record of W_T carries the archive inventory of every run launched before it.  Membership in these
    signed inventories (not run-id order, not the clean-HEAD rule) is the "launched before" relation
    (A-13 clarification 5, addendum 2).  W_T (phase T: the binding is committed at HEAD; never W_S at S)
    also writes ``validation/generated/host-closure.json`` (addendum 3 (b)): the host runner embeds it in
    W_T's signed record and refuses every later launch of task V3-009 whose argv begins with
    ``CLOSURE_PREFIX`` (a refusal record, ``launched`` false).  Refused at U (a committed manifest that already carries
    ``seal_witness``).

    There is deliberately NO job-level "artifact already exists" guard: under the real runner every
    job gets a fresh, empty ``validation/generated``, so such a guard is inert (finding 2 of the
    independent finality review).  Uniqueness (one W_S inside W_T's inventory, one W_T outside W_S's
    inventory) is enforced on the seal side by ``lv_inventory`` / ``seal_witness``."""
    ctx = c3_host_gate("evidence")
    ctx.update(require_hold_info())
    man = _json_obj(head_blob(f"{C3_REL}/{SEAL_MANIFEST_NAME}"))
    if man is not None and "seal_witness" in man:
        raise refuse("the committed manifest already carries seal_witness: no further witness run")
    out = ROOT / "validation" / "generated" / "v3009" / WITNESS_SUBDIR / WITNESS_NAME
    rec = {"schema": SCHEMA_WITNESS, "code_sha": ctx["code_sha"],
           "utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
           "ledger_sha256": ctx["ledger_sha256"], "a13_hash": ctx["a13_rule_text_sha256"],
           "note": WITNESS_NOTE}  # fmt: skip
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n")
    if head_blob(f"{C3_REL}/{BINDING_NAME}") is not None:  # phase T (binding committed), never at S
        closure = {"schema": CLOSURE_SCHEMA, "task_id": "V3-009", "argv_prefixes": [list(CLOSURE_PREFIX)],
                   "shas": [], "reason": CLOSURE_REASON}  # fmt: skip
        (ROOT / "validation" / "generated" / CLOSURE_NAME).write_text(
            json.dumps(closure, indent=2, sort_keys=True) + "\n")
    print(out.name, "witness")
    return 0


def cmd_run_parhist(case: str, arm: str) -> int:
    if case not in PARHIST_CASES or arm not in PARHIST_ARMS:
        raise refuse(f"PAR-HIST needs --case in {PARHIST_CASES} and --arm in {PARHIST_ARMS}")
    ctx = c3_host_gate("evidence")
    ctx.update(require_hold_info())
    path = ROOT / C3_REL / PARHIST_LEDGER_NAME
    if not path.is_file():
        raise refuse(f"{path} is missing (run `seeds --par-hist` first)")
    raw = path.read_bytes()
    doc = json.loads(raw.decode("utf-8"))
    why = parhist_validate(doc)
    if why is not None:
        raise refuse(f"PAR-HIST ledger invalid: {why}")
    ent = next(e for e in doc["entries"] if e["case"] == case and e["arm"] == arm)
    if ent["status"] != "planned":
        raise refuse(f"the PAR-HIST entry {case}-{arm} is {ent['status']!r}, not planned")
    out = out_dir_of("evidence") / f"par-hist-{case}-{arm}.json"
    if out.exists() or _published("evidence", out.name):
        raise refuse(f"{out.name} already exists (one-shot)")
    b1 = _load_by_path("v3009_b1", HERE / "v3009_b1.py")  # READ-ONLY (its host_gate is not used)
    if b1.PAR_HIST_N != PARHIST_N:
        raise refuse("b1.PAR_HIST_N differs from the c3 PAR-HIST N")
    cand = ent["candidate"]
    n, nb, seed = b1.PAR_HIST_N, b1.PAR_HIST_B, int(ent["seed"])
    t0 = time.perf_counter()
    ed = b1.make_eff(b1.PC[case], n, nb, seed, diag=True, trace=n, candidate=cand)
    ep = b1.make_eff(b1.PC[case], n, nb, seed, candidate=cand)
    body = b1.measure_par_hist(ed, ep, n)
    rec = {"schema": SCHEMA_PARHIST, "cmd": "par-hist", "row": 14, "seed_row": PARHIST_ROW,
           "mode": "evidence", "case": case, "arm": arm, "candidate": cand, "seeds": [seed],
           "n_batches": nb, "eff_digest": D.eff_digest(ed), "wall_s": time.perf_counter() - t0,
           "verdict": "PASS" if body["pass"] else "FAIL", "parhist_ledger_sha256": B.sha256_bytes(raw),
           "ledger_entry": ent, "gate": "A-13 clarification 4 (g); not a B1 attempt",
           **host_common(ctx, ed, "python-vs-warp-cpu"), **body}  # fmt: skip
    _walk_no_source(rec)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(b1.dumps(rec))
    print(out.name, rec["verdict"])
    return 0  # a scientific FAIL is a written record (verdict in the JSON), exit 0


# =============================================================================================
# (C) sandbox side, part 1 (clarification 4 (b), (c), (i)): c3_combine, the CONS-5 table, the
#     rehearsal binding / projection record and the seed-binding validator
# =============================================================================================
SCHEMA_REHEARSAL = "ionmc-v3009-c3-rehearsal-1"
PARHIST_PROJECTED_S = 875.0  # item (7) / clarification 4 (g): 6 PAR-HIST jobs, both arms (B1-R walls)
PROJ_CAP_H = 16.0  # the section F cap
PROJ_STOP_H = 8.0  # the item (7) rehearsal-projection STOP
N_REHEARSAL_ARTIFACTS = 112  # 56 json + 56 pkl
_SHARD_UNIFORM = ("table_id", "table_request", "code_sha", "eff_digest", "dirty", "physics_extra",
                  "src_ionmc_tree", "sig", "ledger_sha256", "a13_rule_text_sha256",
                  "plan_sha256", "predicates_sha256", "hold_marker_sha256", "hold_outcome",
                  "hold_response_sha256", "hold_disposition_sha256", "hold_amendment_heading",
                  "ion_candidate")  # fmt: skip


def _as_refusal(fn: Callable[..., Any], *args: Any, **kw: Any) -> Any:
    """Call a driver helper that exits with a message string; map it to a c3 refusal (exit 2)."""
    try:
        return fn(*args, **kw)
    except SystemExit as exc:
        if isinstance(exc.code, str):
            raise refuse(exc.code) from exc
        raise


def _unit_cons5_violations(u: Mapping[str, Any], acc: Mapping[str, Any] | None) -> list[str]:
    """CONS-5 violations of one combined unit from its accounting block, RECOMPUTED against the
    grader's frozen bounds.  Counters may be absent ONLY for ``control == "nuclear-off"`` (and then
    must be absent); every other unit without counters is a violation.  ``unit_status`` is not used."""
    block = None if acc is None else acc.get("cons5")
    if u["control"] == "nuclear-off":
        return ["unexpected_counters"] if block is not None else []
    if block is None:
        return ["no_counters"]
    try:
        return list(GRADE.recompute_violations(block, str(u["unit"])))
    except GRADE.GradeError as exc:
        return [f"malformed: {exc}"]


def c3_combine(parts: Sequence[tuple[Mapping[str, Any], Any]], mode: str, *,
               run_ids: Mapping[int, str] | None = None,
               planned: Callable[[Mapping[str, Any], int, str], Mapping[str, Any]] | None = None,
               ) -> dict[str, Any]:  # fmt: skip
    """Exact combine of the two shards of ONE c3 unit (mirror of the driver's ``combine``: same
    ``_embed`` / ``_finish`` concatenation).  Refuses (exit 2) on a missing or surplus shard, a plan
    that differs from ``unit_plan`` (unit / arm / model / case / control / n / batches / seed = the
    ledger seed), mixed table id / eff digest / code sha / src tree / provenance, an arm-unaware
    table or physics (``arm_config``) and a combined configuration that differs from the shards'.
    CONS-5 is RECOMPUTED on the combined counters: in ``rehearsal`` mode a violation is printed as a
    warning, in ``evidence`` mode ``fail_closed`` is True (the caller writes seal-stop, exit 3);
    the violation list is returned in both modes (``cons5_violations``)."""
    if mode not in GENERATED_SUBDIR:
        raise ValueError(mode)
    plan_of = planned or unit_plan
    recs = [dict(r) for r, _ in parts]
    if not recs:
        raise refuse("c3_combine: no shards")
    name = recs[0].get("plan", {}).get("unit")
    if any(r.get("plan", {}).get("unit") != name for r in recs):
        raise refuse("c3_combine: the shards belong to different units")
    u = unit_by_name(str(name))
    shards = sorted(int(r["plan"]["shard"]) for r in recs)
    if shards != [0, 1]:
        raise refuse(f"c3_combine {name}: the shard set {shards} is not the planned [0, 1] (missing shard)")
    for k in _SHARD_UNIFORM:  # mixed table / digest / code sha / tree come before the arm check
        if any(r.get(k) != recs[0].get(k) for r in recs):
            raise refuse(f"c3_combine {name}: the shards differ in {k}")
    if not re.fullmatch(r"[0-9a-f]{40}", str(recs[0].get("code_sha"))):
        raise refuse(f"c3_combine {name}: code_sha is not a 40-hex commit")
    table, extra, nuclear = arm_config(u)
    for r in recs:
        sh = int(r["plan"]["shard"])
        exp = dict(plan_of(u, sh, mode))
        if r["plan"] != exp:
            diff = sorted(k for k in exp if r["plan"].get(k) != exp[k])
            why = " (the seed is not the ledger entry's)" if "seed" in diff else ""
            raise refuse(f"c3_combine {name}: shard {sh} differs from the plan in {diff}{why}")
        bad = [k for k, want in (("mode", mode), ("table_request", table), ("table_id", table),
                                 ("physics_extra", extra), ("ledger_model", u["model"]),
                                 ("ledger_control", u["control"]),
                                 ("effective_control", u["control"] if nuclear else "none"))
               if r.get(k) != want]  # fmt: skip
        if bad or r["plan"]["nuclear"] is not nuclear or not D.host_env_ok(r):
            raise refuse(f"c3_combine {name}: shard {sh} is not the arm's frozen configuration "
                         f"(table {table!r}, physics {extra}, nuclear {nuclear}; differs in {bad})")  # fmt: skip
        cand = r.get("ion_candidate")
        if (u["model"] == "M_K" and nuclear) != (cand is not None) or (
                cand is not None and cand.get("table_id") != CANDIDATE_TABLE_ID):  # fmt: skip
            raise refuse(f"c3_combine {name}: the ion_candidate block does not match the arm")
    n, b_s, n_sh = int(recs[0]["n"]), int(recs[0]["plan"]["batches"]), len(recs)
    plan = {**recs[0]["plan"], "n": n * n_sh, "batches": b_s * n_sh}
    eff = build_eff(plan)
    if D._loaded_table_id(eff) != recs[0]["table_id"] or D.eff_digest(eff) != recs[0]["eff_digest"]:
        raise refuse(f"c3_combine {name}: the combined run's table id / configuration digest differ "
                     "from the shards'")  # fmt: skip
    if D._sig(eff) != recs[0]["sig"]:
        raise refuse(f"c3_combine {name}: the combined run's channel plan differs from the shards'")
    by_slot = sorted(zip(recs, [pt for _, pt in parts], strict=True),
                     key=lambda x: int(x[0]["plan"]["shard"]))  # fmt: skip
    res = D._finish(eff, [D._embed(pt, j, n, b_s, b_s * n_sh) for j, (_, pt) in enumerate(by_slot)])
    acc = D._accounting(res)
    viol = _unit_cons5_violations(u, acc)
    if viol and mode == "rehearsal":
        print(f"WARNING (rehearsal, not refused): unit {name} violates CONS-5: {viol}", file=sys.stderr)
    ordered = [r for r, _ in by_slot]
    meta = {
        "unit": name, "mode": mode, "n": plan["n"], "shards": n_sh, "plan": plan,
        "seeds": [r["plan"]["seed"] for r in ordered],
        "run_ids": None if run_ids is None else [run_ids[int(r["plan"]["shard"])] for r in ordered],
        "combine_rule": D.COMBINE_RULE,
        "input_partial_digests": {r["pkl"]: r["pkl_sha256"] for r in ordered if "pkl" in r},
        "table_id": recs[0]["table_id"], "code_sha": recs[0]["code_sha"],
        "src_ionmc_tree": recs[0].get("src_ionmc_tree"), "eff_digest": recs[0]["eff_digest"],
        "ion_candidate": recs[0].get("ion_candidate"), "initial_mev": float(res.energy_balance.initial_mev),
        "valid": bool(res.valid), "wall_s": float(sum(r["wall_s"] for r in ordered)),
        "hist_per_s": float(plan["n"] / sum(r["wall_s"] for r in ordered)),
        "effective_control": recs[0]["effective_control"], "accounting": acc,
    }  # fmt: skip
    return {"arrays": D.arrays_of(res), "meta": meta, "result": res, "cons5_violations": viol,
            "fail_closed": bool(viol) and mode == "evidence"}  # fmt: skip


def cons5_table(units: Mapping[str, Mapping[str, Any]]) -> dict[str, dict[str, Any]]:
    """Per unit {counters, fractions, within_bounds, violations, nuclear_off} from the combined
    units (``meta.accounting.cons5``), via ``GRADE.recompute_violations`` with the grader's frozen
    bounds (imported, never copied).  The ONLY exemption is ``control == "nuclear-off"``."""
    out: dict[str, dict[str, Any]] = {}
    for name, comb in units.items():
        u = unit_by_name(name)
        acc = (comb.get("meta") or {}).get("accounting")
        block = None if acc is None else acc.get("cons5")
        viol = _unit_cons5_violations(u, acc)
        off = u["control"] == "nuclear-off"
        out[name] = {"counters": None if block is None else dict(block.get("counts", {})),
                     "fractions": None if block is None else dict(block.get("fractions", {})),
                     "n_histories": None if block is None else block.get("n_histories"),
                     "within_bounds": None if (off and not viol) else not viol,
                     "violations": viol, "nuclear_off": off}  # fmt: skip
    return out


def project_c3(rates: Mapping[str, float]) -> dict[str, Any]:
    """LV projection from the measured rehearsal hist/s: per unit evidence seconds
    ``2 x n / rate`` (two shards of ``n``), their sum plus the six PAR-HIST jobs (875 s), against
    the 16 h cap and the 8 h rehearsal-projection STOP (item (7))."""
    per_unit: dict[str, float] = {}
    for u in c3_units():
        rate = rates.get(u["unit"])
        if not isinstance(rate, (int, float)) or isinstance(rate, bool) or not rate > 0:
            raise refuse(f"no positive measured rate for {u['unit']}")
        per_unit[u["unit"]] = 2 * int(u["n"]) / float(rate)
    total = sum(per_unit.values()) + PARHIST_PROJECTED_S
    return {"per_unit_s": per_unit, "total_s": total, "parhist_s": PARHIST_PROJECTED_S,
            "cap_h": PROJ_CAP_H, "stop_h": PROJ_STOP_H, "total_h": total / 3600.0,
            "within_cap": total / 3600.0 <= PROJ_CAP_H,
            "within_stop": total / 3600.0 <= PROJ_STOP_H}  # fmt: skip


def format_cons5_table(rows: Sequence[Mapping[str, Any]]) -> str:
    lines = [f"{'unit':<22}{'n':>7}{'hist/s':>10}  CONS-5"]
    for r in rows:
        what = ("nuclear-off (no counters, exempt)" if r["nuclear_off"] and not r["violations"]
                else "VIOLATION " + ", ".join(r["violations"]) if r["violations"] else "within bounds")
        lines.append(f"{r['unit']:<22}{r['n']:>7}{r['hist_per_s']:>10.1f}  {what}")
    return "\n".join(lines)


def _repo_code_ok(r: str, evidence_sha: str | None = None) -> bool:
    """``R`` is HEAD or an ancestor of it with only records between (clarification 4 (c)).  With
    ``evidence_sha`` = S (``seal --bind`` / ``seal`` / ``seal --verify`` only, clarification 9 (c)):
    ``R`` is an ancestor of S, ``R..S`` has no code difference, and the ``S -> HEAD`` diff obeys the
    postprocessing rule (``_postproc_diff_problem``).  The host gates never pass ``evidence_sha``."""
    if evidence_sha is None:
        return _git_ok("merge-base", "--is-ancestor", r, "HEAD") and _git_ok(
            "diff", "--quiet", r, "HEAD", "--", "src", "validation/scripts", "infrastructure", "tests")
    if not (_git_ok("merge-base", "--is-ancestor", r, evidence_sha) and _git_ok(
            "diff", "--quiet", r, evidence_sha, "--", "src", "validation/scripts", "infrastructure", "tests")):
        return False  # fmt: skip
    try:
        return _postproc_diff_problem(evidence_sha, _rev("HEAD")) is None
    except _Problem:
        return False


def _manifest_digest(files: Mapping[str, str]) -> str:
    """The host runner's ``output_manifest_sha256`` rule (r2_io ``published_manifest``): sha256 over
    the sorted lines ``f"{rel}\\0{sha}\\n"``."""
    lines = "".join(f"{rel}\0{files[rel]}\n" for rel in sorted(files))
    return hashlib.sha256(lines.encode("utf-8")).hexdigest()


def _rehearsal_names() -> list[str]:
    return [f"{u['unit']}-s{sh}.{ext}" for u in c3_units() for sh in (0, 1) for ext in ("json", "pkl")]


def _rehearsal_keys() -> set[str]:
    return {f"validation/generated/v3009/{GENERATED_SUBDIR['rehearsal']}/{n}" for n in _rehearsal_names()}


def _duration_of(host_rec: Mapping[str, Any]) -> float:
    d = host_rec.get("duration_seconds")
    if isinstance(d, bool) or not isinstance(d, (int, float)) or not math.isfinite(d) or d < 0:
        raise refuse(f"the host-run record has no finite non-negative duration_seconds ({d!r})")
    return float(d)


def _stage_files(stage_root: Path, rid: str) -> dict[str, str]:
    """{published-manifest key: sha256} of the staged files of ``rid``; refuses a symlink, a missing or
    an extra file (exactly the 112 planned rehearsal artifacts)."""
    top = stage_root / rid
    sub = GENERATED_SUBDIR["rehearsal"]
    if top.is_symlink() or not top.is_dir():
        raise refuse(f"no staged rehearsal artifacts of {rid} under {REH_STAGE_REL} "
                     "(run `rehearse --bind` first)")  # fmt: skip
    files: dict[str, str] = {}
    for p in sorted(top.rglob("*")):
        if p.is_symlink() or not (p.is_file() or p.is_dir()):
            raise refuse(f"the rehearsal stage holds a link or special entry: {p}")
        if p.is_file():
            rel = p.relative_to(top).as_posix()
            files[f"validation/generated/{rel}"] = _sha(p.read_bytes())
    if set(files) != _rehearsal_keys():
        extra, missing = sorted(set(files) - _rehearsal_keys()), sorted(_rehearsal_keys() - set(files))
        raise refuse(f"the rehearsal stage of {rid} is not exactly the 112 planned artifacts "
                     f"(extra {extra[:2]}, missing {missing[:2]}; dir v3009/{sub})")  # fmt: skip
    return files


def stage_verify(stage_root: Path, rid: str, host_record_bytes: bytes, trust: Mapping[str, Any],
                 sha: str | None = None) -> dict[str, str]:  # fmt: skip
    """List the staged files of ``rid``, recompute the host runner's published-manifest digest from
    their bytes and require it to equal the ``output_manifest_sha256`` of the verified signed host
    record (``sha`` = the commit the record is verified at, default its own ``sha_after``).  Returns
    {artifact name: sha256}; refuses on a missing / extra / altered file."""
    files = _stage_files(stage_root, rid)
    digest = _manifest_digest(files)
    rec = json.loads(host_record_bytes.decode("utf-8"))
    status, why = _verify_run_record(rec, "V3-009", sha or rec.get("sha_after"), rid, trust,
                                     expected_output_manifest_sha256=digest)  # fmt: skip
    if status != "verified":
        raise refuse(f"the staged artifacts of {rid} do not match the signed record: {why}")
    if rec.get("output_manifest_sha256") != digest:
        raise refuse(f"the staged manifest digest differs from the signed output_manifest_sha256 of {rid}")
    return {k.rsplit("/", 1)[1]: v for k, v in files.items()}


def _stage_host_run(rid: str, stage: Path, host_records: Path, sha: str,
                    argv: list[str]) -> tuple[dict[str, str], str]:  # fmt: skip
    """``D.verify_host_run`` on the stage: ``stage_verify`` plus the driver's argv / clean-success checks."""
    f = host_records / f"{rid}.json"
    if not f.is_file():
        raise refuse(f"no host-run record for {rid}")
    raw = f.read_bytes()
    stage_verify(stage, rid, raw, D.pinned_trust(), sha)
    rec = json.loads(raw.decode("utf-8"))
    if rec.get("argv") != argv:
        raise refuse(f"host run {rid} did not execute the planned command {argv}")
    ok = (rec.get("sha_after") == sha and rec.get("succeeded") is True and rec.get("exit_code") == 0
          and rec.get("timed_out") is False and rec.get("dirty_before") is False
          and rec.get("dirty_after") is False and rec.get("committed_state_unchanged") is True)  # fmt: skip
    if not ok:
        raise refuse(f"host run {rid} did not succeed cleanly on {sha[:12]}")
    return _stage_files(stage, rid), _sha(raw)


def compute_rehearsal_record(generated: Path, host_records: Path, *,
                             manifest_from_stage: bool = False,
                             evidence_sha: str | None = None) -> dict[str, Any]:  # fmt: skip
    """Bind the 112 rehearsal artifacts to ONE verified signed host run, combine per unit, evaluate
    CONS-5, project the LV time and return the rehearsal record (nothing is written).  Used by
    ``rehearse --bind`` and recomputed by ``seal --bind``; refuses (exit 2) on any inconsistency.
    ``manifest_from_stage``: ``generated`` is the ``REH_STAGE_REL`` stage (``<RUN>/v3009/...``), the
    published-manifest digest is recomputed from it by ``stage_verify`` (``run --unit``)."""
    plan_path, c3dir = ROOT / PLAN_REL, ROOT / C3_REL
    a13 = a13_rule_text_sha256(plan_path)
    if a13 != A13_HASH_EXPECTED:
        raise refuse(f"a13 rule text sha256 {a13} != {A13_HASH_EXPECTED}")
    lraw = (c3dir / LEDGER_NAME).read_bytes() if (c3dir / LEDGER_NAME).is_file() else b""
    if B.sha256_bytes(lraw) != C3_LEDGER_SHA256:
        raise refuse("the c3 ledger sha256 differs from C3_LEDGER_SHA256")
    sub = GENERATED_SUBDIR["rehearsal"]
    items: list[tuple[Path, str]] = []
    where: dict[tuple[str, int], tuple[Path, Path]] = {}
    for u in c3_units():
        for sh in (0, 1):
            jp, rid = _as_refusal(D.discover, generated, True, f"{u['unit']}-s{sh}.json", sub)
            pkl_name = json.loads(jp.read_text(encoding="utf-8")).get("pkl")
            if not isinstance(pkl_name, str):
                raise refuse(f"{jp.name} names no pickle")
            pp, rid2 = _as_refusal(D.discover, generated, True, pkl_name, sub)
            if rid2 != rid:
                raise refuse(f"{jp.name} and {pkl_name} come from different runs")
            items += [(jp, rid), (pp, rid)]
            where[(u["unit"], sh)] = (jp, pp)
    rids = sorted({rid for _, rid in items})
    if len(items) != N_REHEARSAL_ARTIFACTS or len(rids) != 1:
        raise refuse(f"the rehearsal artifacts must come from ONE run (found {len(rids)}: {rids})")
    if len(list(generated.glob(f"RUN-*/v3009/{sub}/*"))) != N_REHEARSAL_ARTIFACTS:
        raise refuse("a published rehearsal directory holds artifacts beyond the 112 planned ones")
    rid = rids[0]
    r_sha = json.loads(where[(c3_units()[0]["unit"], 0)][0].read_text(encoding="utf-8")).get("code_sha")
    if not isinstance(r_sha, str) or not re.fullmatch(r"[0-9a-f]{40}", r_sha):
        raise refuse("the first rehearsal record carries no 40-hex code_sha")
    argv = expected_argv_c3({"cmd": "rehearse"})
    if manifest_from_stage:
        files0, fsha0 = _stage_host_run(rid, generated, host_records, r_sha, argv)
        for path, _r in items:
            if files0.get(_pkey(path.name)) != _sha(path.read_bytes()):
                raise refuse(f"{path.name} differs from the staged manifest of {rid}")
        rsha = {rid: fsha0}
    else:
        rsha = _as_refusal(D.bind_artifacts, items, True, generated, host_records, r_sha, argv, sub)
    if not _repo_code_ok(r_sha, evidence_sha):
        raise refuse(f"HEAD is not the rehearsed commit {r_sha[:12]} or a records-only descendant "
                     "(src / validation/scripts / infrastructure / tests differ)")  # fmt: skip
    if manifest_from_stage:
        files, fsha = _stage_host_run(rid, generated, host_records, r_sha, argv)
    else:
        files, fsha = _as_refusal(D.verify_host_run, rid, generated, host_records, r_sha, argv)
    hrec_path = host_records / f"{rid}.json"
    hbytes = hrec_path.read_bytes() if hrec_path.is_file() else b""
    if fsha != rsha[rid] or B.sha256_bytes(hbytes) != rsha[rid]:
        raise refuse("the signed host-run record file differs from the verified record")
    if set(files) != _rehearsal_keys():
        raise refuse("the signed run's published files are not exactly the 112 planned rehearsal "
                     "artifacts")  # fmt: skip
    hjson = json.loads(hbytes.decode("utf-8"))
    duration = _duration_of(hjson)
    stage_digest = _manifest_digest(files)
    if hjson.get("output_manifest_sha256") != stage_digest:
        raise refuse("the recomputed published-manifest digest differs from the signed output_manifest_sha256")
    # one unit at a time (clarification 9): only compact per-unit values survive a unit
    firsts: list[dict[str, Any]] = []  # the first shard record of the first unit (small JSON dict)
    seed_of: dict[tuple[str, int], int] = {}
    rows, units_rec = [], {}
    rates: dict[str, float] = {}

    def check_records(recs: Sequence[Mapping[str, Any]]) -> None:
        for key, want in (("code_sha", r_sha), ("src_ionmc_tree", C3_SRC_TREE),
                          ("ledger_sha256", C3_LEDGER_SHA256), ("a13_rule_text_sha256", A13_HASH_EXPECTED)):  # fmt: skip
            if any(r.get(key) != want for r in recs):
                raise refuse(f"a rehearsal record's {key} is not {want}")
        for key in ("plan_sha256", "predicates_sha256", "hold_marker_sha256"):
            if any(r.get(key) != first.get(key) for r in recs) or not first.get(key):
                raise refuse(f"the rehearsal records differ in (or lack) {key}")
        for key in ("hold_outcome", "hold_response_sha256", "hold_disposition_sha256",
                    "hold_amendment_heading"):  # fmt: skip
            if any(r.get(key) != first.get(key) for r in recs):
                raise refuse(f"the rehearsal records differ in {key}")

    first: dict[str, Any] = {}

    def work(u: dict[str, Any]) -> None:
        nonlocal first
        nm = u["unit"]
        pair = [_as_refusal(D.load_partial, where[(nm, sh)][0], files) for sh in (0, 1)]
        if not firsts:
            first = pair[0][0]
            firsts.append(first)
            check_records([r for r, _ in pair])
            bad_hold = _hold_fields_problem(first.get("hold_outcome"), first.get("hold_response_sha256"),
                                            first.get("hold_disposition_sha256"), first.get("hold_amendment_heading"))  # fmt: skip
            if bad_hold:
                raise refuse(f"the rehearsal records' hold outcome is invalid: {bad_hold}")
            pred = c3dir / PRED_NAME
            if pred.is_file() and B.sha256_bytes(pred.read_bytes()) != first["predicates_sha256"]:
                raise refuse("the records' predicates sha256 differs from the committed predicates.json")
        else:
            check_records([r for r, _ in pair])
        for sh in (0, 1):
            seed_of[(nm, sh)] = int(pair[sh][0]["plan"]["seed"])
        c = c3_combine(pair, "rehearsal", run_ids={0: rid, 1: rid})
        t = cons5_table({nm: c})[nm]
        m = c["meta"]
        rates[nm] = float(m["hist_per_s"])
        ent: dict[str, Any] = {
            "seeds": list(m["seeds"]), "n": m["n"], "batches": m["plan"]["batches"],
            "eff_digest": m["eff_digest"], "table_id": m["table_id"], "counters": t["counters"],
            "fractions": t["fractions"], "n_histories": t["n_histories"],
            "within_bounds": t["within_bounds"], "violations": t["violations"],
            "nuclear_off": t["nuclear_off"], "hist_per_s": rates[nm], "wall_s": m["wall_s"],
            "n_evidence_total": 2 * int(u["n"]),
            "artifact_sha256": [{"shard": sh, "json": files[_pkey(where[(nm, sh)][0].name)],
                                 "pkl": files[_pkey(where[(nm, sh)][1].name)]} for sh in (0, 1)]}  # fmt: skip
        if m["ion_candidate"] is not None:
            ent["ion_candidate"] = m["ion_candidate"]
        units_rec[nm] = copy.deepcopy(ent)
        rows.append(copy.deepcopy({"unit": nm, "n": m["n"], "hist_per_s": rates[nm],
                                   "nuclear_off": t["nuclear_off"], "within_bounds": t["within_bounds"],
                                   "violations": t["violations"], "counters": t["counters"]}))  # fmt: skip
        del pair, c, t, m, ent  # release the partials and the combined unit before the next one
        gc.collect()

    MEM.sequential(c3_units(), work, MEM.Monitor("rehearsal-recompute", len(c3_units()), SEAL_PEAK_BUDGET),
                   name=lambda u: str(u["unit"]))  # fmt: skip
    proj = project_c3(rates)
    stop = [r["unit"] for r in rows if r["violations"]]
    verdict = "STOP" if stop or not proj["within_cap"] or not proj["within_stop"] else "PASS"
    consumed = []
    for u in c3_units():
        for sh in (0, 1):
            jp = where[(u["unit"], sh)][0]
            consumed.append({"seed": seed_of[(u["unit"], sh)], "unit": u["unit"], "shard": sh,
                             "run_id": rid, "host_record_sha256": rsha[rid], "code_sha": r_sha,
                             "record_sha256": files[_pkey(jp.name)]})  # verified by load_partial  # fmt: skip
    rec = {"schema": SCHEMA_REHEARSAL, "verdict": verdict, "stop_units": stop, "code_sha": r_sha,
           "src_ionmc_tree": C3_SRC_TREE, "run_id": rid, "host_record_sha256": rsha[rid],
           "duration_seconds": duration, "published_manifest": dict(sorted(files.items())),
           "output_manifest_sha256": stage_digest, "stage_manifest_sha256": stage_digest,
           "a13_rule_text_sha256": A13_HASH_EXPECTED, "ledger_sha256": C3_LEDGER_SHA256,
           "predicates_sha256": first["predicates_sha256"], "plan_sha256": first["plan_sha256"],
           "hold_marker_line_sha256": first["hold_marker_sha256"],
           "hold_outcome": first.get("hold_outcome"),
           "hold_response_sha256": first.get("hold_response_sha256"),
           "hold_disposition_sha256": first.get("hold_disposition_sha256"),
           "hold_amendment_heading": first.get("hold_amendment_heading"), "units": units_rec,
           "cons5_table": rows, "projection": proj, "consumed_seeds": consumed,
           "void_rehearsal_runs": void_rehearsal_runs_present(host_records),
           "not_a_clinical_claim": True, "footer": FOOTER}  # fmt: skip
    _walk_no_source(rec)
    return rec


def _pkey(name: str) -> str:
    return f"validation/generated/v3009/{GENERATED_SUBDIR['rehearsal']}/{name}"


def _hold_fields_problem(outcome: Any, sha: Any, disp: Any = None, heading: Any = None) -> str | None:
    if outcome == "default-B":
        if sha is not None or disp is not None or heading is not None:
            return "hold_response_sha256 / hold_disposition_sha256 / hold_amendment_heading must be null for default-B"
        return None
    if outcome == "answered":
        if not (isinstance(sha, str) and _HEX64.fullmatch(sha)):
            return "hold_response_sha256 is not a sha256"
        if not (isinstance(disp, str) and _HEX64.fullmatch(disp)):
            return "hold_disposition_sha256 is not a sha256"
        if not (isinstance(heading, str) and heading.startswith("#")):
            return "hold_amendment_heading is not a plan heading line"
        return None
    return f"hold_outcome {outcome!r} is not one of {HOLD_OUTCOMES}"


def stage_rehearsal(generated: Path, rec: Mapping[str, Any], host_record_bytes: bytes,
                    stage_root: Path | None = None) -> Path:  # fmt: skip
    """Copy the 112 published rehearsal artifacts of the bound run into the write-once stage
    ``ROOT/REH_STAGE_REL/<RUN>/v3009/c3-rehearsal/<name>`` (each copy checked against the published
    manifest of the verified record; an existing different byte refuses, identical bytes are fine),
    then re-verify the stage with ``stage_verify``."""
    stage_root = stage_root if stage_root is not None else ROOT / REH_STAGE_REL
    rid, sub = str(rec["run_id"]), GENERATED_SUBDIR["rehearsal"]
    manifest: Mapping[str, str] = rec["published_manifest"]
    for key in sorted(manifest):
        name = key.rsplit("/", 1)[1]
        src = generated / rid / "v3009" / sub / name
        data = src.read_bytes()
        if _sha(data) != manifest[key]:
            raise refuse(f"{name} differs from the published manifest of {rid} (staging)")
        dst = stage_root / rid / "v3009" / sub / name
        if dst.exists():
            if dst.read_bytes() != data:
                raise refuse(f"the rehearsal stage already holds different bytes for {name} (write-once)")
            continue
        dst.parent.mkdir(parents=True, exist_ok=True)
        with dst.open("xb") as fh:
            fh.write(data)
    stage_verify(stage_root, rid, host_record_bytes, D.pinned_trust(), str(rec["code_sha"]))
    return stage_root


def cmd_rehearse_bind(generated: Path | None = None, host_records: Path | None = None) -> int:
    """Sandbox: bind the 112 rehearsal artifacts to ONE verified signed host run, combine per unit,
    evaluate CONS-5, project the LV time and write ONCE ``c3/rehearsal-c3.json`` and the verbatim
    signed host-run record ``c3/rehearsal-host-record.json``.  Exit 0 on PASS, ``EXIT_STOP`` on a
    STOP verdict (records written), 2 on a refusal."""
    require_clean_tree("sandbox")
    out = ROOT / C3_REL / REHEARSAL_NAME
    hout = ROOT / C3_REL / REHEARSAL_HOST_RECORD_NAME
    _refuse_existing(out)
    _refuse_existing(hout)
    generated = generated if generated is not None else D.generated_dir()
    host_records = host_records if host_records is not None else D.host_records_dir()
    _mem_preflight()
    with MEM.address_space_limit(SEAL_RLIMIT_AS):
        try:
            rec = compute_rehearsal_record(generated, host_records)
        except (MemoryError, MEM.BudgetExceeded) as exc:
            raise _mem_refusal(exc) from exc
    rows, proj, verdict = rec["cons5_table"], rec["projection"], rec["verdict"]
    print(format_cons5_table(rows))
    print(f"projection: {proj['total_h']:.2f} h (cap {PROJ_CAP_H:g} h, STOP {PROJ_STOP_H:g} h); verdict {verdict}")
    out.parent.mkdir(parents=True, exist_ok=True)
    hbytes = (host_records / f"{rec['run_id']}.json").read_bytes()
    if _sha(hbytes) != rec["host_record_sha256"]:
        raise refuse("the host-record file differs from the verified record of the rehearsal run")
    stage_rehearsal(generated, rec, hbytes)  # before any record: a refusal here writes nothing else
    with hout.open("xb") as fh:  # the verbatim signed record, written once
        fh.write(hbytes)
    with out.open("x", encoding="utf-8") as fh:  # written once, never overwritten
        fh.write(_dump_rehearsal(rec))
    return EXIT_STOP if verdict == "STOP" else 0


def _dump_rehearsal(rec: Mapping[str, Any]) -> str:
    return json.dumps(rec, indent=1, sort_keys=True, default=float) + "\n"


def _rehearsal_problem(rec: Mapping[str, Any], hbytes: bytes, ledger: Mapping[str, Any],
                       trust: Mapping[str, Any]) -> str | None:  # fmt: skip
    for key in ("schema", "verdict", "code_sha", "run_id", "published_manifest", "units",
                "consumed_seeds", "projection", "cons5_table", "stop_units"):  # fmt: skip
        if key not in rec:
            return f"the rehearsal record lacks {key}"
    # (f) identity constants
    if rec["schema"] != SCHEMA_REHEARSAL:
        return "the rehearsal record schema differs"
    if "source" in _walk_keys(rec) or "source" in rec:
        return "the rehearsal record carries a `source` key"
    if rec.get("footer") != FOOTER or rec.get("not_a_clinical_claim") is not True:
        return "the rehearsal record footer is missing"
    r_sha = rec["code_sha"]
    if not isinstance(r_sha, str) or not _HEX40.fullmatch(r_sha):
        return "code_sha is not a 40-hex commit"
    if rec.get("src_ionmc_tree") != C3_SRC_TREE:
        return "src_ionmc_tree differs from the frozen C3_SRC_TREE"
    if rec.get("ledger_sha256") != C3_LEDGER_SHA256:
        return "ledger_sha256 differs from the frozen C3_LEDGER_SHA256"
    if rec.get("a13_rule_text_sha256") != A13_HASH_EXPECTED:
        return "a13_rule_text_sha256 differs from the frozen hash"
    for key in ("plan_sha256", "predicates_sha256", "hold_marker_line_sha256"):
        if not _HEX64.fullmatch(str(rec.get(key))):
            return f"{key} is not a sha256"
    why = _hold_fields_problem(rec.get("hold_outcome"), rec.get("hold_response_sha256"),
                               rec.get("hold_disposition_sha256"), rec.get("hold_amendment_heading"))  # fmt: skip
    if why is not None:
        return why
    why = ledger_validate_c3(ledger)
    if why is not None:
        return f"ledger invalid: {why}"
    # (a) the signed host-run record, the published manifest and the output digest
    pm = rec["published_manifest"]
    if not isinstance(pm, dict) or any(not isinstance(v, str) or not _HEX64.fullmatch(v) for v in pm.values()):
        return "published_manifest is not {path: sha256}"
    digest = _manifest_digest(pm)
    if rec.get("output_manifest_sha256") != digest:
        return "output_manifest_sha256 differs from the digest recomputed from published_manifest"
    hrec = json.loads(hbytes.decode("utf-8"))
    if not isinstance(hrec, dict):
        return "the host-run record is not a JSON object"
    status, why2 = _verify_run_record(hrec, "V3-009", r_sha, rec["run_id"], trust,
                                      expected_output_manifest_sha256=digest)  # fmt: skip
    if status != "verified":
        return f"the host-run record is {status}: {why2}"
    if hrec.get("argv") != expected_argv_c3({"cmd": "rehearse"}):
        return "the host run did not execute the planned rehearse command"
    ok = (hrec.get("succeeded") is True and hrec.get("exit_code") == 0
          and hrec.get("timed_out") is False and hrec.get("dirty_before") is False
          and hrec.get("dirty_after") is False and hrec.get("committed_state_unchanged") is True
          and hrec.get("sha") == r_sha and hrec.get("sha_after") == r_sha)  # fmt: skip
    if not ok:
        return "the host run did not succeed cleanly on the rehearsed commit"
    if _sha(hbytes) != rec.get("host_record_sha256"):
        return "host_record_sha256 differs from the sha256 of the host-record copy"
    if hrec.get("output_manifest_sha256") != rec.get("output_manifest_sha256"):
        return "the host record's output_manifest_sha256 differs from the rehearsal record's"
    dur = hrec.get("duration_seconds")
    if rec.get("duration_seconds") != dur or isinstance(dur, bool) or not isinstance(
            dur, (int, float)) or not math.isfinite(dur) or dur < 0:  # fmt: skip
        return "duration_seconds differs from the signed record or is not finite non-negative"
    # (b) the 112 published artifacts
    if set(pm) != _rehearsal_keys() or len(pm) != N_REHEARSAL_ARTIFACTS:
        return "published_manifest is not exactly the 112 planned rehearsal artifacts"
    # (c) structure
    unit_names = [u["unit"] for u in c3_units()]
    units = rec["units"]
    if not isinstance(units, dict) or sorted(units) != sorted(unit_names):
        return "the units are not exactly the 28 planned units"
    seeds = {(e["unit"], e["shard"]): e["seed"] for e in ledger["entries"] if e["purpose"] == "rehearsal"}
    rates: dict[str, float] = {}
    viol_units: list[str] = []
    for u in c3_units():
        nm, ent = u["unit"], units[u["unit"]]
        want_seeds = [seeds[(nm, 0)], seeds[(nm, 1)]]
        if ent.get("seeds") != want_seeds:
            return f"{nm}: seeds differ from the ledger's rehearsal entries"
        if ent.get("n") != 2 * REH_HIST_PER_BATCH * REH_BATCHES or ent.get("batches") != 2 * REH_BATCHES:
            return f"{nm}: n / batches differ from the rehearsal plan"
        if not _HEX64.fullmatch(str(ent.get("eff_digest"))):
            return f"{nm}: eff_digest is not a sha256"
        rate = ent.get("hist_per_s")
        if isinstance(rate, bool) or not isinstance(rate, (int, float)) or not rate > 0 or not math.isfinite(rate):
            return f"{nm}: hist_per_s is not positive"
        rates[nm] = float(rate)
        off = u["control"] == "nuclear-off"
        if ent.get("nuclear_off") is not off:
            return f"{nm}: nuclear_off is not {off}"
        cnt, frac = ent.get("counters"), ent.get("fractions")
        if (cnt is None or frac is None) != off or (off and (cnt is not None or frac is not None)):
            return f"{nm}: counters / fractions presence differs from the nuclear-off rule"
        arts = ent.get("artifact_sha256")
        want_arts = [{"shard": sh, "json": pm[_pkey(f"{nm}-s{sh}.json")], "pkl": pm[_pkey(f"{nm}-s{sh}.pkl")]}
                     for sh in (0, 1)]  # fmt: skip
        if arts != want_arts:
            return f"{nm}: artifact_sha256 differs from the published manifest"
        # (d) CONS-5 recomputed from the stored counters / fractions
        block = None if off else {"bounds": GRADE.FROZEN_STORED_BOUNDS, "n_histories": ent.get("n_histories"),
                                  "counts": cnt, "fractions": frac}  # fmt: skip
        if block is not None and ent["n_histories"] != ent["n"]:
            return f"{nm}: n_histories differs from n"
        viol = _unit_cons5_violations(u, None if block is None else {"cons5": block})
        within = None if (off and not viol) else not viol
        if ent.get("violations") != viol or ent.get("within_bounds") != within:
            return f"{nm}: stored within_bounds / violations differ from the recomputed CONS-5 rule"
        if viol:
            viol_units.append(nm)
    if viol_units:
        return f"CONS-5 violated in {viol_units[:3]}"
    if rec["verdict"] != "PASS" or rec["stop_units"] != []:
        return "the verdict is not PASS with no stop units"
    consumed = rec["consumed_seeds"]
    want_keys = [(u["unit"], sh) for u in c3_units() for sh in (0, 1)]
    if not isinstance(consumed, list) or [(c.get("unit"), c.get("shard")) for c in consumed] != want_keys:
        return "consumed_seeds are not the 56 planned (unit, shard) entries"
    for c in consumed:
        if (c["seed"] != seeds[(c["unit"], c["shard"])] or c.get("run_id") != rec["run_id"]
                or c.get("host_record_sha256") != rec["host_record_sha256"]
                or c.get("code_sha") != r_sha or not _HEX64.fullmatch(str(c.get("record_sha256")))):  # fmt: skip
            return f"consumed seed of {c['unit']}-s{c['shard']} differs from the ledger / run"
    # (e) projection
    proj = project_c3(rates)
    if json.loads(json.dumps(proj)) != rec["projection"]:
        return "the stored projection differs from the one recomputed from the stored rates"
    if proj["within_cap"] is not True or proj["within_stop"] is not True:
        return "the recomputed projection is beyond the cap or the 8 h STOP"
    table = rec["cons5_table"]
    if not isinstance(table, list) or [r.get("unit") for r in table] != unit_names or any(
            r.get("violations") != units[r["unit"]]["violations"]
            or r.get("within_bounds") != units[r["unit"]]["within_bounds"] for r in table):  # fmt: skip
        return "the cons5_table differs from the unit records"
    return None


def rehearsal_validate_c3(record: Mapping[str, Any], host_record_bytes: bytes,
                          ledger: Mapping[str, Any], *, trust: Mapping[str, Any],
                          now: datetime | None = None) -> str | None:  # fmt: skip
    """``None`` iff the rehearsal record is a self-authenticating, fully validated PASS: the signed
    host-run record (verified against ``trust``, the planned argv, a clean successful run at the
    rehearsed commit, its output digest equal to the digest recomputed from the record's
    ``published_manifest``), the 112 artifact digests, the 28 units / 56 ledger seeds, CONS-5
    recomputed from the stored counters and fractions, and the LV projection recomputed from the
    stored rates.  Pure; returns the first problem.  ``now`` is accepted for interface stability
    (no clock rule applies)."""
    del now
    try:
        return _rehearsal_problem(record, host_record_bytes, ledger, trust)
    except SystemExit as exc:
        return str(exc.code) if isinstance(exc.code, str) else f"refused (exit {exc.code})"
    except (KeyError, TypeError, ValueError, IndexError, AttributeError) as exc:
        return f"malformed rehearsal record: {type(exc).__name__}: {exc}"


_HEX64 = re.compile(r"[0-9a-f]{64}")
_HEX40 = re.compile(r"[0-9a-f]{40}")


def binding_validate_c3(ledger: Mapping[str, Any], binding: Mapping[str, Any],
                        parhist: Mapping[str, Any] | None = None) -> str | None:
    """``None`` iff every evidence entry of the c3 ledger is bound EXACTLY ONCE, with matching
    (unit, shard, seed), to a verified run (run id, 64-hex host-record and record sha256, 40-hex
    code sha; one evidence code sha), and the same holds for the PAR-HIST supplement entries
    (matched by case, arm, seed) when ``parhist`` is given; no surplus bound entry."""

    def bad(e: Mapping[str, Any]) -> bool:
        return not (isinstance(e.get("run_id"), str) and e["run_id"]
                    and _HEX64.fullmatch(str(e.get("host_record_sha256")))
                    and _HEX64.fullmatch(str(e.get("record_sha256")))
                    and _HEX40.fullmatch(str(e.get("code_sha"))))  # fmt: skip

    def check(want: Sequence[Mapping[str, Any]], got: Sequence[Mapping[str, Any]],
              keys: tuple[str, ...], what: str) -> str | None:  # fmt: skip
        idx: dict[tuple[Any, ...], list[Mapping[str, Any]]] = {}
        for e in got:
            idx.setdefault(tuple(e.get(k) for k in keys), []).append(e)
        for w in want:
            k = tuple(w.get(x) for x in keys)
            hit = idx.pop(k, [])
            if len(hit) != 1:
                return f"{what} entry {dict(zip(keys, k, strict=True))} is bound {len(hit)} times"
            if bad(hit[0]):
                return f"{what} entry {dict(zip(keys, k, strict=True))} is not bound to a verified run"
        if idx:
            return f"{what}: surplus bound entries {sorted(map(str, idx))[:3]}"
        return None

    ev = [e for e in ledger.get("entries", []) if e.get("purpose") != "rehearsal"]
    got = list(binding.get("entries", []))
    why = check(ev, got, ("unit", "shard", "seed"), "evidence")
    if why is None and parhist is not None:
        why = check(list(parhist.get("entries", [])), list(binding.get("parhist_entries", [])),
                    ("case", "arm", "seed"), "PAR-HIST")  # fmt: skip
    if why is None and len({e.get("code_sha") for e in got}) > 1:
        why = "the bound evidence entries carry more than one code sha"
    return why


# =============================================================================================
# (C2) sandbox side, part 2 (clarification 4 (g), (h)): seal --bind, seal, seal_problem
# =============================================================================================
SCHEMA_BINDING = "ionmc-v3009-c3-seed-binding-1"
SCHEMA_SUMMARY = "ionmc-v3009-c3-summary-1"
SCHEMA_PARHIST_COPY = "ionmc-v3009-c3-par-hist-record-1"
SCHEMA_SEAL_STOP = "ionmc-v3009-c3-seal-stop-1"
SCHEMA_SEAL = "ionmc-v3009-c3-seal-manifest-1"
SB_B = 10  # clarification 1 (c): B = 10 batches per arm
N_EVIDENCE_ARTIFACTS = 112  # 28 units x 2 shards x (json + pkl)
N_PARHIST = 6
B1_REL = "validation/results/nuclear/v3-009/b1"
LABELS = ["single-node", "same-technique"]
K1_STATUS = "UNVALIDATED"
ITEM10_READING = "TOPAS agreement is not data validation"
SEEN_ADJACENT = "seen-adjacent reference (V3-008 r2 case 8 / V3-013 EM-only IDD)"
SB_RULE = (
    "the combined run's batches regrouped into B = 10 contiguous super-batches of equal size; per "
    "super-batch, the estimators below computed with the observable functions of "
    "``D.summarise`` on the batch-sliced tallies (fluence and lateral quantities through the "
    "engine's own channel reduction ``_grid_quantities`` on the sliced accumulators, the depth "
    "curve as the mean of the sliced per-batch energies); mean = average of the super-batch "
    "values, se = std(ddof=1) / sqrt(n_valid)"
)
SB_ANCHOR = (
    "plane / tail / survival / lateral estimators are anchored at the super-batch's OWN R80, as "
    "in ``D.summarise``; the per-super-batch curves are stored so that R80_T-anchored values can "
    "be evaluated with the same observable functions"
)
INFRA010_MERGE_SHA = "dd00c1491b01f0857042d349a687bfdeb1081b5c"  # V3-INFRA-010 (v3/develop, PR #99)
CLOSURE_PREFIX = [D.HOST_PYTHON, SELF_REL]  # the same constants as ``expected_argv_c3``
CLOSURE_NAME = "host-closure.json"
CLOSURE_SCHEMA = "ionmc-host-closure-1"
CLOSURE_REASON = (
    "Campaign 3 of V3-009 is closed by the seal witness W_T (A-13 clarification 5, addendum 3): no "
    "further host run of V3-009 whose argv begins with this script path may execute; a later campaign "
    "needs a new script path and a dated amendment."
)
FINALITY_DISCLOSURE = (  # A-13 clarification 5, addendum 3 (e), byte-exact
    "After the seal witness W_T, the host runner refused every campaign-3 launch of task V3-009 (closure declared by W_T, probe W_P); runs launched while W_T executed are classified through W_P's signed inventory. Other argv spellings, other tasks, TOPAS reference runs and the seal-time CI, PAR-HIST-log and validation inputs are outside the host-run archive closure."
)
H1_CAVEAT = (  # A-15 (4) (c), byte-exact (a test pins it to the plan section)
    "H1-12C FIRED and uncorrected (A-14, A-15; 12C only; 4He and 16O NOT_EVALUABLE): the ion model's alpha/proton split of 12C fragmentation deviates from held-out thin-target data (EXFOR O2170, 94.6 MeV/u; too alpha-rich on carbon, too proton-rich on oxygen), and campaign-3 verdicts apply to the uncorrected model. K-arm differences in BUILD-Z-C Z = 1, 2 components are not evidence on alpha/p and cannot support the A-13 (11) default switch (A-15 (5))."
)
# A-15 (5): BUILD-Z-C components at Z = 1, 2 never count toward A-13 (11) (a) or (b)
A15_SWITCH_SUPPORT_EXCLUDED = (("BUILD-Z", "C", 1), ("BUILD-Z", "C", 2))
ALLOWED_DIFF_RULE = (  # clarification 9 (c), byte-exact (a test pins it to the plan paragraph)
    "The seal's diff rule of clarification 4 (h) becomes: S -> P as in (b); P -> T contains only A lines, exactly the binding, the 28 summaries and the six PAR-HIST copies (the rule formerly applied to S -> T); T -> U unchanged."
)


class _Problem(Exception):
    """A verification failure with its reason (``seal_problem`` returns the text)."""


def _need(cond: bool, msg: str) -> None:
    if not cond:
        raise _Problem(msg)


def _write_once(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8") as fh:  # written once, never overwritten
        fh.write(text)


def _obs() -> Any:
    return _load_by_path("v3009_observables", HERE / "v3009_observables.py")


def _sha_file(path: Path) -> str:
    """sha256 of a file streamed in 1 MiB blocks (the digest is that of ``path.read_bytes()``; no
    transient copy of a multi-GB pickle, clarification 9 (e))."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _sha(data: bytes) -> str:
    return str(B.sha256_bytes(data))


def _walk_keys(obj: Any) -> set[str]:
    if isinstance(obj, Mapping):
        return {str(k) for k in obj} | {x for v in obj.values() for x in _walk_keys(v)}
    if isinstance(obj, (list, tuple)):
        return {x for v in obj for x in _walk_keys(v)}
    return set()


# --- super-batches (clarification 1 (c), 4 (h)) ------------------------------------------------
def _sub_quantities(res: Any, gi: int, sl: slice) -> dict[str, np.ndarray]:
    """Quantity means of grid ``gi`` from the channel accumulators of the batches ``sl`` only: the
    engine's own ``_grid_quantities`` (the function ``_assemble`` calls) on sliced accumulators."""
    import dataclasses  # noqa: PLC0415
    from types import SimpleNamespace  # noqa: PLC0415

    sim = importlib.import_module("ionmc.simulation")
    ch = res.channel_raw
    sub = SimpleNamespace(channels=dataclasses.replace(ch, acc=ch.acc[sl]))
    q = sim._grid_quantities(gi, res.effective_config, sub)
    return {qn: np.asarray(v.mean, dtype=np.float64) for qn, v in q.items()}


def _slice_arrays(res: Any, sl: slice, nuclear: bool) -> dict[str, np.ndarray]:
    """``arrays_of``-style arrays of the batches ``sl`` (the arrays ``_estimators`` reads)."""
    a: dict[str, np.ndarray] = {}
    eff = res.effective_config
    used = set() if eff.channels is None else {c.grid for c in eff.channels.channels}
    for gi, g in enumerate(res.grids):
        if g.name == "idd":
            be = np.asarray(g.batch_energy_mev, dtype=np.float64)[sl]
            a["idd__energy"] = be.mean(axis=0)
            a["idd__batch_energy"] = be
        elif nuclear and g.name in ("flu", "lat") and gi in used:
            for qn, mean in _sub_quantities(res, gi, sl).items():
                a[f"{g.name}__q__{qn}__mean"] = mean
    return a


def _ftag(f: float) -> str:
    return f"{f:g}".replace(".", "p")


def _estimators(a: Mapping[str, np.ndarray], ion: str, nuclear: bool
                ) -> tuple[dict[str, float], dict[str, list[float]]]:  # fmt: skip
    """Scalar scored estimators and their curves from the arrays of ONE (sub)run, with the observable
    functions and the plane rules ``D.summarise`` uses (own-R80 anchor)."""
    o = _obs()
    nz = a["idd__energy"].shape[-1]
    z = o.centres(nz, 1.0)
    curve = o.idd(a["idd__energy"])
    r80, _r20, _w = o.r80_r20(z, curve)
    out: dict[str, float] = {"r80_mm": float(r80)}
    curves: dict[str, list[float]] = {"idd_mev_per_primary_1mm": curve.tolist()}
    tails = o.tail_fractions(z, curve, r80) if r80 == r80 else [float("nan")] * len(o.TAIL_BINS_CM)
    for k, v in zip(o.TAIL_BINS_CM, tails, strict=True):
        out[f"tail_fraction_r80_plus_{k}cm"] = float(v)
    if not nuclear:
        return out, curves
    zp = PROJ[ion][0]
    flu = {zz: o.idd(a[f"flu__q__fz{zz}__mean"]) for zz in range(1, zp + 1)}
    r80f = r80 if r80 == r80 else 0.0
    for zz, v in flu.items():
        curves[f"fluence_z{zz}_2mm"] = v.tolist()
        for f, val in zip(o.PLANE_FRACTIONS, o.plane_values(v, r80f, 2.0), strict=True):
            out[f"plane_fluence_z{zz}_at_{_ftag(f)}_r80"] = float(val)
    surv = o.survival(flu[zp])
    curves["survival_primary_zp"] = surv.tolist()
    out["survival_primary_zp_at_0p9_r80"] = float(surv[o.plane_index(r80f, X_STAR_FRAC, 2.0, surv.size)])
    ent = float(np.mean(flu[zp][:3]))
    for zz in (zp - 1, zp - 2):
        if zz >= 1:  # THIN partial over the entrance fluence (He: Z_P - 2 = 0 is not scored)
            out[f"thin_partial_z{zz}"] = float(flu[zz][-1] / ent) if ent > 0.0 else float("nan")
    x = o.centres(20, 5.0) - 50.0
    for zz in (1, 2):
        m2 = o.lateral_second_moment(a[f"lat__q__lz{zz}__mean"], x, x)
        curves[f"lateral_second_moment_mm2_z{zz}"] = m2.tolist()
        for f in (0.5, 0.95):
            out[f"lateral_second_moment_mm2_z{zz}_at_{_ftag(f)}_r80"] = float(
                m2[o.plane_index(r80f, f, 2.0, m2.size)])  # fmt: skip
    return out, curves


def _finite_list(v: Sequence[float]) -> list[float | None]:
    return [None if (isinstance(x, float) and not math.isfinite(x)) else float(x) for x in v]


def _stat(name: str, values: Sequence[float], combined: float) -> dict[str, Any]:
    o = _obs()
    v = np.asarray(values, dtype=np.float64)
    fin = v[~np.isnan(v)]
    sem, nv = o.nan_sem(v)
    return {"name": name, "values": _finite_list(list(v)),
            "mean": float(np.mean(fin)) if fin.size else None,
            "se": float(sem) if sem == sem else None, "n_valid": int(nv),
            "combined": None if combined != combined else float(combined)}  # fmt: skip


def super_batches(comb: Mapping[str, Any], b: int = SB_B) -> dict[str, Any]:
    """The ``super_batches`` block of a summary: the combined run's batches regrouped into ``b``
    contiguous super-batches of equal size; per super-batch every scored estimator (see
    ``SB_RULE``).  Refuses (exit 2) when the batch count is not divisible by ``b``.  Estimators
    that have no per-batch representation are never approximated: they are listed under
    ``unavailable`` with the reason (nuclear-off units have no fluence / lateral tallies)."""
    res, meta = comb["result"], comb["meta"]
    p = meta["plan"]
    nb = int(res.n_batches)
    if b < 1 or nb % b:
        raise refuse(f"super_batches: {nb} batches are not divisible into {b} equal super-batches")
    per, nuclear, ion = nb // b, bool(p["nuclear"]), str(p["ion"])
    whole, whole_curves = _estimators(comb["arrays"], ion, nuclear)
    sbs = [_estimators(_slice_arrays(res, slice(k * per, (k + 1) * per), nuclear), ion, nuclear)
           for k in range(b)]  # fmt: skip
    ests = [_stat(nm, [s[0][nm] for s in sbs], whole[nm]) for nm in whole]
    curves = {nm: [s[1][nm] for s in sbs] for nm in whole_curves}
    unavailable = []
    if not nuclear:
        why = "nuclear off: no fluence / lateral tallies exist for this unit (not approximated)"
        unavailable = [{"name": g, "values": None, "mean": None, "se": None, "reason": why}
                       for g in ("plane_fluence_per_z", "survival_primary_zp_at_0p9_r80",
                                 "thin_partial", "lateral_second_moment")]  # fmt: skip
    return {"B": b, "batches_per_super_batch": per, "histories_per_super_batch": int(meta["n"]) // b,
            "rule": SB_RULE, "anchor": SB_ANCHOR, "estimators": ests, "curves": _clean(curves),
            "unavailable": unavailable}  # fmt: skip


def _clean(obj: Any) -> Any:
    return json.loads(B.dumps(obj))


# --- seen-adjacent, summary --------------------------------------------------------------------
def seen_adjacent_for(u: Mapping[str, Any]) -> dict[str, Any] | None:
    """Item (1): TD-FULL-N, DIST and LAT-FRAG at O 350 and TD-FULL-N at He 200 are seen-adjacent
    (V3-008 r2 case 8 / V3-013 EM-only IDD): every depth-type unit (rows 35, 36, 39-43) of those
    cases carries the label; THIN units do not."""
    if u["thin"] or u["row"] in (37, 38, 44):
        return None
    if u["proj"] == "O" and u["e_per_u"] == 350.0:
        return {"label": SEEN_ADJACENT, "observables": ["TD-FULL-N", "DIST", "LAT-FRAG"]}
    if u["proj"] == "He" and u["e_per_u"] == 200.0:
        return {"label": SEEN_ADJACENT, "observables": ["TD-FULL-N"]}
    return None


def unit_summary(u: Mapping[str, Any], comb: Mapping[str, Any],
                 shards: Sequence[tuple[Mapping[str, Any], str]], rid: str, host_sha: str,
                 row: Mapping[str, Any], b: int = SB_B) -> dict[str, Any]:  # fmt: skip
    """``c3/summary-<unit>.json``: ``D.summarise`` of the exactly combined unit plus the c3 fields
    (aggregates only, REG-4) and the ``super_batches`` block."""
    recs = [r for r, _ in shards]
    meta = {**comb["meta"], "dirty": bool(recs[0].get("dirty", False)),
            "per_shard_cons5": [r["accounting"]["cons5"] for r in recs if r.get("accounting")]}  # fmt: skip
    base = D.summarise({"arrays": comb["arrays"], "meta": meta})
    sm: dict[str, Any] = {
        **base, "schema": SCHEMA_SUMMARY, "row": u["row"], "row_name": u["row_name"],
        "arm": u["arm"], "model": u["model"], "ledger_model": recs[0]["ledger_model"],
        "case": u["case"], "proj": u["proj"], "e_per_u": u["e_per_u"], "control": u["control"],
        "n": meta["n"], "batches": meta["plan"]["batches"], "seeds": list(meta["seeds"]),
        "eff_digest": meta["eff_digest"], "table_id": meta["table_id"],
        "npz_sha256": recs[0].get("npz_sha256"), "src_ionmc_tree": recs[0]["src_ionmc_tree"],
        "code_sha": recs[0]["code_sha"], "run_id": rid, "host_record_sha256": host_sha,
        "shards": [{"shard": int(r["plan"]["shard"]), "seed": int(r["plan"]["seed"]),
                    "json_sha256": jsha, "pkl": r["pkl"], "pkl_sha256": r["pkl_sha256"],
                    "content_sha256": r["content_sha256"]} for r, jsha in shards],
        "cons5": {"counters": row["counters"], "fractions": row.get("fractions"),
                  "n_histories": row.get("n_histories"), "within_bounds": row["within_bounds"],
                  "violations": row["violations"], "nuclear_off": row["nuclear_off"]},
        "super_batches": super_batches(comb, b), "not_a_clinical_claim": True, "footer": FOOTER,
    }  # fmt: skip
    cand = recs[0].get("ion_candidate")
    if cand is not None:
        sm["ion_candidate"] = cand
        sm["labels"] = list(LABELS)
        if u["proj"] == "C" and u["e_per_u"] == 350.0:
            sm["domain_disclosure"] = DOMAIN_DISCLOSURE
    adj = seen_adjacent_for(u)
    if adj is not None:
        sm["seen_adjacent"] = adj
    _walk_no_source(sm)
    return sm


# --- seal --bind -------------------------------------------------------------------------------
def _dump(obj: Any) -> str:
    return str(B.dumps(obj))


def _constants_gate() -> tuple[Path, Path, bytes]:
    plan_path, c3dir = ROOT / PLAN_REL, ROOT / C3_REL
    a13 = a13_rule_text_sha256(plan_path)
    if a13 != A13_HASH_EXPECTED:
        raise refuse(f"a13 rule text sha256 {a13} != {A13_HASH_EXPECTED}")
    lraw = (c3dir / LEDGER_NAME).read_bytes() if (c3dir / LEDGER_NAME).is_file() else b""
    if _sha(lraw) != C3_LEDGER_SHA256:
        raise refuse("the c3 ledger sha256 differs from C3_LEDGER_SHA256")
    return plan_path, c3dir, lraw


def _bound_record(src: Mapping[str, Any], **keys: Any) -> dict[str, Any]:
    return {**keys, "run_id": src["run_id"], "host_record_sha256": src["host_record_sha256"],
            "code_sha": src["code_sha"], "record_sha256": src["record_sha256"]}  # fmt: skip


@dataclass(frozen=True)
class UnitBound:
    """What ``seal --bind`` keeps of one unit after its partials are released (compact items only,
    clarification 9 (e)): the bound record sha256 values, seeds, run id, host-record sha256, the CONS-5
    row, ``n``, ``hist_per_s`` and the serialised summary (or the deferred refusal text)."""

    unit: str
    run_id: str
    host_sha: str
    rec_sha: tuple[str, str]
    seeds: tuple[int, int]
    row: dict[str, Any]
    n: int
    hist_per_s: float
    summary_text: str | None
    deferred: str | None


def _bind_unit(u: Mapping[str, Any], run_id: str, generated: Path, host_records: Path,
               reh: Mapping[str, Any], s_sha: str, live: Mapping[str, Any], want_host_sha: str,
               want_rec_sha: tuple[str, str]) -> UnitBound:  # fmt: skip
    """One unit at bounded memory (clarification 9 (d), (e)): the same primitives as
    ``rebuild_unit_summary`` (``D.verify_host_run``, ``D.load_partial``, ``c3_combine``,
    ``cons5_table``, ``unit_summary``), but ONLY this unit's two partials are alive, and only compact
    data is returned.  A summary refusal is deferred so that a STOP elsewhere still wins (as at S)."""
    nm, sub = u["unit"], GENERATED_SUBDIR["evidence"]
    files, host_sha = _as_refusal(D.verify_host_run, run_id, generated, host_records, s_sha,
                                  expected_argv_c3({"cmd": "run", "unit": nm}))  # fmt: skip
    if host_sha != want_host_sha:
        raise refuse(f"{nm}: the host record of {run_id} changed between the checks")
    want_dig = ((reh.get("units") or {}).get(nm) or {}).get("eff_digest")
    parts: list[tuple[dict[str, Any], Any]] = []
    shards: list[tuple[dict[str, Any], str]] = []
    seeds: list[int] = []
    for sh in (0, 1):
        jp = generated / run_id / "v3009" / sub / f"{nm}-s{sh}.json"
        if not jp.is_file():
            raise refuse(f"{nm}: the published shard {sh} is missing")
        jsha = _sha_file(jp)
        if files.get(_gkey(sub, jp.name)) != jsha or jsha != want_rec_sha[sh]:
            raise refuse(f"{nm}: shard {sh} json differs from the signed run's manifest or the bound digest")
        rec, part = _as_refusal(D.load_partial, jp, files)
        if not (isinstance(rec.get("pkl"), str)
                and files.get(_gkey(sub, rec["pkl"])) == _sha_file(jp.parent / rec["pkl"])):  # fmt: skip
            raise refuse(f"{nm}: shard {sh} pickle differs from the signed run's manifest")
        bad = [k for k, want in live.items() if rec.get(k) != want]
        if bad or rec.get("mode") != "evidence" or rec.get("dirty") is not False:
            raise refuse(f"{jp.name}: provenance differs from the rehearsal / live values in "
                         f"{bad or ['mode / dirty']}")  # fmt: skip
        if rec.get("eff_digest") != want_dig:
            raise refuse(f"{jp.name}: eff_digest differs from the rehearsal digest of the unit")
        parts.append((rec, part))
        shards.append((rec, files[_gkey(sub, jp.name)]))
        seeds.append(int(rec["plan"]["seed"]))
        del rec, part
    comb = c3_combine(parts, "evidence", run_ids={0: run_id, 1: run_id})
    del parts
    gc.collect()
    row = cons5_table({nm: comb})[nm]
    summary_text: str | None = None
    deferred: str | None = None
    try:
        summary_text = _dump(unit_summary(u, comb, shards, run_id, host_sha, row))
    except SystemExit as exc:
        deferred = str(exc.code) if isinstance(exc.code, str) else f"refused (exit {exc.code})"
    n, hps = int(comb["meta"]["n"]), float(comb["meta"]["hist_per_s"])
    del comb, shards
    return UnitBound(nm, run_id, host_sha, (want_rec_sha[0], want_rec_sha[1]), (seeds[0], seeds[1]),
                     row, n, hps, summary_text, deferred)  # fmt: skip


def _mem_preflight() -> None:
    """Refuse (exit 2) when the budget cannot be enforced or too little memory is available."""
    try:
        MEM.read_status()
        avail = MEM.mem_available()
    except OSError as exc:
        raise refuse(f"memory: /proc is unreadable ({exc}); the peak budget cannot be enforced "
                     "(clarification 9 (e))") from exc  # fmt: skip
    if avail < SEAL_MIN_AVAILABLE:
        raise refuse(f"memory: MemAvailable {avail / MEM.GIB:.1f} GiB is below the required "
                     f"{SEAL_MIN_AVAILABLE / MEM.GIB:.0f} GiB (clarification 9 (e)); close other heavy "
                     "processes")  # fmt: skip


def _mem_refusal(exc: BaseException) -> SystemExit:
    return refuse(f"memory: {type(exc).__name__}: {exc} (clarification 9 (e)); nothing written")


def cmd_seal_bind(generated: Path | None = None, host_records: Path | None = None,
                  probe_unit: str | None = None) -> int:  # fmt: skip
    """Sandbox, HEAD = P (clarification 9; P = S or a descendant obeying the S -> P rule): bind the
    112 evidence artifacts and the six PAR-HIST records to 34 verified signed runs at the evidence
    commit S, combine ONE UNIT AT A TIME (CONS-5 fail-closed, bounded memory), and write ONCE the seed
    binding, the six PAR-HIST copies and the 28 summaries.  A CONS-5 violation or a PAR-HIST FAIL
    writes ONCE ``c3/seal-stop.json`` and exits ``EXIT_STOP`` (nothing else is written).
    ``probe_unit``: process only that unit, write nothing, print memory and timing only."""
    require_clean_tree("sandbox")
    ident = code_identity()
    p_sha = ident["code_sha"]
    plan_path, c3dir, lraw = _constants_gate()
    for nm in (BINDING_NAME, SEAL_STOP_NAME, SEAL_MANIFEST_NAME):
        _refuse_existing(c3dir / nm)
    old = [p.name for p in (*c3dir.glob("summary-*.json"), *c3dir.glob("par-hist-*.json"))]
    if old:
        raise refuse(f"seal --bind already wrote records ({old[:3]}); written once, never overwritten")
    if ident["src_ionmc_tree"] != C3_SRC_TREE:
        raise refuse(f"HEAD:src/ionmc {ident['src_ionmc_tree']} != frozen C3_SRC_TREE")
    hold = require_hold_info()
    if probe_unit is not None and probe_unit not in {u["unit"] for u in c3_units()}:
        raise refuse(f"--probe-unit {probe_unit!r} is not a campaign-3 unit")
    _mem_preflight()
    with MEM.address_space_limit(SEAL_RLIMIT_AS):
        try:
            return _seal_bind_body(ident, p_sha, c3dir, lraw, hold, generated, host_records, probe_unit)
        except (MemoryError, MEM.BudgetExceeded) as exc:
            raise _mem_refusal(exc) from exc
        except _Problem as exc:
            raise refuse(str(exc)) from exc


def _seal_bind_body(ident: Mapping[str, str], p_sha: str, c3dir: Path, lraw: bytes,
                    hold: Mapping[str, Any], generated: Path | None, host_records: Path | None,
                    probe_unit: str | None) -> int:  # fmt: skip
    hold_sha = hold["hold_marker_sha256"]
    ph_path = c3dir / PARHIST_LEDGER_NAME
    if not ph_path.is_file():
        raise refuse(f"{PARHIST_LEDGER_NAME} is missing")
    ph_raw = ph_path.read_bytes()
    ph_doc = json.loads(ph_raw.decode("utf-8"))
    why = parhist_validate(ph_doc)
    if why is not None:
        raise refuse(f"PAR-HIST ledger invalid: {why}")
    ledger = json.loads(lraw.decode("utf-8"))
    generated = generated if generated is not None else D.generated_dir()
    host_records = host_records if host_records is not None else D.host_records_dir()
    sub = GENERATED_SUBDIR["evidence"]

    def find(name: str) -> tuple[Path, str]:
        return _as_refusal(D.discover, generated, False, name, sub)  # type: ignore[no-any-return]

    # -- phase 1 (JSON only: no pickle is opened or loaded) -------------------------------------
    unit_files: dict[str, tuple[dict[int, tuple[Path, Path]], str]] = {}
    ph_files: dict[tuple[str, str], tuple[Path, str]] = {}
    first: dict[Path, Any] = {}  # each JSON record is read once ...
    first_sha: dict[Path, str] = {}  # ... and this is the digest of the bytes parsed into ``first``

    def read_record(p: Path) -> Any:
        raw = p.read_bytes()
        first[p], first_sha[p] = json.loads(raw.decode("utf-8")), _sha(raw)
        return first[p]

    for u in c3_units():
        by_shard: dict[int, tuple[Path, Path]] = {}
        rids = set()
        for sh in (0, 1):
            jp, rid = find(f"{u['unit']}-s{sh}.json")
            pkl_name = read_record(jp).get("pkl")
            if not isinstance(pkl_name, str):
                raise refuse(f"{jp.name} names no pickle")
            pp, rid2 = find(pkl_name)
            rids |= {rid, rid2}
            by_shard[sh] = (jp, pp)
        if len(rids) != 1:
            raise refuse(f"the four artifacts of {u['unit']} come from {len(rids)} runs, not one")
        unit_files[u["unit"]] = (by_shard, next(iter(rids)))
    for case in PARHIST_CASES:
        for arm in PARHIST_ARMS:
            ph_files[(case, arm)] = find(f"par-hist-{case}-{arm}.json")
    total = len(list(generated.glob(f"RUN-*/v3009/{sub}/*")))
    if total != N_EVIDENCE_ARTIFACTS + N_PARHIST:
        raise refuse(f"the published evidence directories hold {total} artifacts, not the planned "
                     f"{N_EVIDENCE_ARTIFACTS + N_PARHIST}")  # fmt: skip
    # -- one evidence sha S for all 34 runs; HEAD = P obeys the S -> P rule (clarification 9 (b), (c))
    for jp, _rid in ph_files.values():
        read_record(jp)
    shas = {r.get("code_sha") for r in first.values()}
    if len(shas) != 1:
        raise refuse(f"the 34 runs carry {len(shas)} different code shas (one S is required)")
    s_sha = next(iter(shas))
    if not (isinstance(s_sha, str) and _HEX40.fullmatch(s_sha)):
        raise refuse(f"the evidence sha {s_sha!r} is not a 40-hex commit")
    why = _postproc_diff_problem(s_sha, p_sha)
    if why is not None:
        raise refuse(f"HEAD {p_sha[:12]} is not the evidence sha {s_sha[:12]} or an allowed "
                     f"postprocessing descendant (`seal --bind` runs at HEAD = P): {why}")  # fmt: skip
    reh, reh_sha = require_rehearsal_pass(ident, None, None, host_records, evidence_sha=s_sha)
    # the committed rehearsal record is RECOMPUTED from the signed rehearsal artifacts (all keys)
    want_reh = json.loads(_dump_rehearsal(compute_rehearsal_record(generated, host_records,
                                                                   evidence_sha=s_sha)))  # fmt: skip
    for k in sorted({*want_reh, *reh} - REHEARSAL_POST_FIELDS):
        if want_reh.get(k) != reh.get(k):
            raise refuse(f"the committed rehearsal record differs from its recomputation from the "
                         f"signed artifacts (first differing key: {k})")  # fmt: skip
    del want_reh
    gc.collect()
    if tuple(reh.get(k) for k in HOLD_KEYS) != tuple(hold[k] for k in HOLD_KEYS):
        raise refuse("the live hold outcome differs from the rehearsal record's")
    host_sha: dict[str, str] = {}
    published: dict[str, dict[str, str]] = {}  # verified manifest of each signed run

    def bind(items: list[tuple[Path, str]], argv: list[str]) -> None:
        found: dict[str, dict[str, str]] = {}  # fresh per call: every call verifies its own argv
        host_sha.update(_as_refusal(D.bind_artifacts, items, False, generated, host_records, s_sha,
                                    argv, sub, found))  # fmt: skip
        published.update(found)

    def signed_digest(jp: Path, rid: str) -> str:
        want = published[rid].get(_gkey(sub, jp.name))
        if want is None or first_sha[jp] != want:
            raise refuse(f"{jp.name}: the bytes read differ from the signed run's manifest")
        return want

    for u in c3_units():
        by_shard, rid = unit_files[u["unit"]]
        items = [(jp, rid) for jp, _pp in by_shard.values()]  # JSON items; pickles are checked per unit
        bind(items, expected_argv_c3({"cmd": "run", "unit": u["unit"]}))
    for (case, arm), (jp, rid) in ph_files.items():
        argv = expected_argv_c3({"cmd": "run", "par_hist": True, "case": case, "arm": arm})
        bind([(jp, rid)], argv)
    duration: dict[str, float] = {}  # actual LV seconds of each signed run (the verified record files)
    for rid in host_sha:
        hb = (host_records / f"{rid}.json").read_bytes()
        if _sha(hb) != host_sha[rid]:
            raise refuse(f"the host-record file of {rid} differs from the verified record")
        duration[rid] = _duration_of(json.loads(hb.decode("utf-8")))
    try:
        rehearsal_stage_block(reh, host_records, sorted(host_sha), host_sha=host_sha)
    except _Problem as exc:
        raise refuse(str(exc)) from exc
    # -- uniform provenance equal to the rehearsal record's (the plan: the plan blob at S, the plan of every record)
    plan_sha_s = _sha(_show(s_sha, PLAN_REL))
    live = {"src_ionmc_tree": C3_SRC_TREE, "ledger_sha256": C3_LEDGER_SHA256,
            "a13_rule_text_sha256": A13_HASH_EXPECTED, "plan_sha256": plan_sha_s,
            "predicates_sha256": reh["predicates_sha256"], "hold_marker_sha256": hold_sha,
            **{k: hold[k] for k in HOLD_KEYS}}  # fmt: skip
    if reh["hold_marker_line_sha256"] != hold_sha:
        raise refuse("the live hold-marker line differs from the rehearsal record's")
    rec_sha: dict[tuple[str, int], str] = {}
    for u in c3_units():
        by_shard, rid = unit_files[u["unit"]]
        for sh, (jp, _pp) in by_shard.items():
            rec = first[jp]
            rec_sha[(u["unit"], sh)] = signed_digest(jp, rid)
            bad = [k for k, want in live.items() if rec.get(k) != want]
            if bad or rec.get("mode") != "evidence" or rec.get("dirty") is not False:
                raise refuse(f"{jp.name}: provenance differs from the rehearsal / live values in "
                             f"{bad or ['mode / dirty']}")  # fmt: skip
            want_dig = ((reh.get("units") or {}).get(u["unit"]) or {}).get("eff_digest")
            if rec.get("eff_digest") != want_dig:
                raise refuse(f"{jp.name}: eff_digest differs from the rehearsal digest of the unit")
    ph_recs: dict[tuple[str, str], dict[str, Any]] = {}
    ph_ent = {(e["case"], e["arm"]): e for e in ph_doc["entries"]}
    ph_sha: dict[tuple[str, str], str] = {}
    for key, (jp, rid) in ph_files.items():
        ph_sha[key] = signed_digest(jp, rid)  # verified before any field is used (probe, STOP)
        rec = first[jp]
        bad = [k for k, want in live.items() if rec.get(k) != want]
        ent = ph_ent[key]
        if (bad or rec.get("seeds") != [ent["seed"]] or rec.get("case") != key[0]
                or rec.get("arm") != key[1] or rec.get("parhist_ledger_sha256") != _sha(ph_raw)
                or rec.get("verdict") not in ("PASS", "FAIL")):  # fmt: skip
            raise refuse(f"{jp.name}: provenance / seed / verdict field differs from the ledger "
                         f"({bad})")  # fmt: skip
        ph_recs[key] = rec
    seed_of = {(u["unit"], sh): int(first[unit_files[u["unit"]][0][sh][0]]["plan"]["seed"])
               for u in c3_units() for sh in (0, 1)}  # fmt: skip
    del first
    gc.collect()
    st1 = MEM.read_status()
    print(f"[seal-bind phase 1] rss {st1['VmRSS'] / MEM.GIB:.2f} GiB peak {st1['VmHWM'] / MEM.GIB:.2f} GiB "
          f"budget {SEAL_PEAK_BUDGET / MEM.GIB:.2f} GiB (JSON checks, rehearsal recomputation)",
          file=sys.stderr, flush=True)  # fmt: skip
    if st1["VmHWM"] > SEAL_PEAK_BUDGET:
        raise MEM.BudgetExceeded(f"phase 1: VmHWM {st1['VmHWM'] / MEM.GIB:.2f} GiB exceeds the budget")

    # -- phase 2: one unit at a time; only compact UnitBound items survive a unit --------------
    todo = [u for u in c3_units() if probe_unit is None or u["unit"] == probe_unit]
    mon = MEM.Monitor("seal-bind", len(todo), SEAL_PEAK_BUDGET)

    def work(u: dict[str, Any]) -> UnitBound:
        nm = u["unit"]
        rid = unit_files[nm][1]
        return _bind_unit(u, rid, generated, host_records, reh, s_sha, live, host_sha[rid],
                          (rec_sha[(nm, 0)], rec_sha[(nm, 1)]))  # fmt: skip

    bounds = MEM.sequential(todo, work, mon, name=lambda u: str(u["unit"]))
    if probe_unit is not None:  # feasibility probe: nothing written, nothing of the unit's content printed
        peak = max(mon.peak, st1["VmHWM"])
        note = " (the unit's summary was refused; text withheld)" if bounds[0].deferred else ""
        print(f"probe OK: unit {probe_unit} VmHWM {peak / MEM.GIB:.2f} GiB <= "
              f"{SEAL_PEAK_BUDGET / MEM.GIB:.2f} GiB{note}")  # fmt: skip
        return 0
    bu = {b.unit: b for b in bounds}

    # -- phase 3: assemble, stop rule, write (everything is built in memory before the first write) --
    table = {nm: bu[nm].row for nm in (u["unit"] for u in c3_units())}  # == cons5_table(combined)
    rows = [{"unit": nm, "n": bu[nm].n, "hist_per_s": bu[nm].hist_per_s,
             "nuclear_off": t["nuclear_off"], "within_bounds": t["within_bounds"],
             "violations": t["violations"], "counters": t["counters"]}
            for nm, t in table.items()]  # fmt: skip
    print(format_cons5_table(rows))
    viol = {nm: t["violations"] for nm, t in table.items() if t["violations"]}
    ph_fail = [{"case": c, "arm": a, "verdict": r["verdict"]} for (c, a), r in ph_recs.items()
               if r["verdict"] != "PASS"]  # fmt: skip
    if viol or ph_fail:
        stop = {"schema": SCHEMA_SEAL_STOP, "verdict": "STOP", "code_sha": s_sha,
                "src_ionmc_tree": C3_SRC_TREE, "units_with_violations": viol,
                "par_hist_not_pass": ph_fail, "cons5_table": table,
                "reason": "CONS-5 violation (item (15))" if viol else "PAR-HIST FAIL (item (15))",
                "not_a_clinical_claim": True, "footer": FOOTER}  # fmt: skip
        _walk_no_source(stop)
        _write_once(c3dir / SEAL_STOP_NAME, _dump(stop))
        print(f"STOP: {'; '.join(sorted(viol)) or 'PAR-HIST FAIL'} (seal-stop.json written)")
        return EXIT_STOP
    entries = []
    for u in c3_units():
        b = bu[u["unit"]]
        for sh in (0, 1):
            src = {"run_id": b.run_id, "host_record_sha256": host_sha[b.run_id], "code_sha": s_sha,
                   "record_sha256": rec_sha[(u["unit"], sh)]}  # fmt: skip
            entries.append(_bound_record(src, seed=seed_of[(u["unit"], sh)], unit=u["unit"], shard=sh,
                                         duration_seconds=duration[b.run_id]))
    ph_entries, ph_copies = [], {}
    for (case, arm), (jp, rid) in ph_files.items():
        rsha = ph_sha[(case, arm)]
        ph_entries.append(_bound_record({"run_id": rid, "host_record_sha256": host_sha[rid],
                                         "code_sha": s_sha, "record_sha256": rsha},
                                        seed=int(ph_recs[(case, arm)]["seeds"][0]), case=case, arm=arm,
                                        duration_seconds=duration[rid]))
        ph_copies[(case, arm)] = {**ph_recs[(case, arm)], "schema_copy": SCHEMA_PARHIST_COPY,
                                  "bound_run_id": rid, "host_record_sha256": host_sha[rid],
                                  "published_record_sha256": rsha}  # fmt: skip
    binding = {"schema": SCHEMA_BINDING, "code_sha": s_sha, "src_ionmc_tree": C3_SRC_TREE,
               "ledger_sha256": C3_LEDGER_SHA256, "parhist_ledger_sha256": _sha(ph_raw),
               "rehearsal_record_sha256": reh_sha, "rehearsal_code_sha": reh["code_sha"],
               "a13_rule_text_sha256": A13_HASH_EXPECTED, "plan_sha256": plan_sha_s,
               "hold_marker_line_sha256": hold_sha, **{k: hold[k] for k in HOLD_KEYS},
               "entries": entries,
               "parhist_entries": ph_entries, "not_a_clinical_claim": True, "footer": FOOTER}  # fmt: skip
    why = binding_validate_c3(ledger, binding, ph_doc)
    if why is not None:
        raise refuse(f"the seed binding is not valid: {why}")
    for nm in table:  # a deferred summary refusal (never masks a STOP, which returned above)
        if bu[nm].deferred is not None:
            raise refuse(str(bu[nm].deferred))
    _walk_no_source(binding)
    for cp in ph_copies.values():
        _walk_no_source(cp)
    _write_once(c3dir / BINDING_NAME, _dump(binding))
    for (case, arm), cp in ph_copies.items():
        _write_once(c3dir / f"par-hist-{case}-{arm}.json", _dump(cp))
    for nm in table:
        _write_once(c3dir / f"summary-{nm}.json", str(bu[nm].summary_text))
    print(f"seal --bind: wrote {BINDING_NAME}, {len(ph_copies)} PAR-HIST records and "
          f"{len(table)} summaries at S = {s_sha[:12]} (postprocessing P = {p_sha[:12]})")  # fmt: skip
    return 0


# --- seal / seal_problem ------------------------------------------------------------------------
def _git_raw(*args: str) -> subprocess.CompletedProcess[bytes]:
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, check=False)


def _show(rev: str, rel: str) -> bytes:
    r = _git_raw("show", f"{rev}:{rel}")
    _need(r.returncode == 0, f"{rel} is not readable at {rev[:12]}")
    return r.stdout


def _rev(spec: str) -> str:
    r = _git_raw("rev-parse", "--verify", spec)
    _need(r.returncode == 0, f"{spec} is not a git revision")
    return r.stdout.decode().strip()


def _is_ancestor(a: str, b: str) -> bool:
    return _git_raw("merge-base", "--is-ancestor", a, b).returncode == 0


def _diff_status(a: str, b: str) -> list[tuple[str, str]]:
    r = _git_raw("diff", "--no-renames", "--name-status", a, b)
    _need(r.returncode == 0, f"git diff {a[:12]} {b[:12]} failed")
    out = []
    for line in r.stdout.decode().splitlines():
        if line:
            st, *ps = line.split("\t")
            out.append((st, "\t".join(ps)))
    return out


def _ls_names(rev: str, rel: str) -> list[str]:
    r = _git_raw("ls-tree", "-r", "--name-only", rev, "--", rel)
    _need(r.returncode == 0, f"git ls-tree {rel} at {rev[:12]} failed")
    return [ln for ln in r.stdout.decode().splitlines() if ln]


def _bind_paths() -> set[str]:
    p = f"{C3_REL}/"
    return ({p + BINDING_NAME}
            | {f"{p}summary-{u['unit']}.json" for u in c3_units()}
            | {f"{p}par-hist-{c}-{a}.json" for c in PARHIST_CASES for a in PARHIST_ARMS})  # fmt: skip


def _diff_rule_problem(p_sha: str, t_sha: str) -> None:
    """P -> T (clarification 9 (c)): only ``A`` lines, exactly the binding, the 28 summaries and the six
    PAR-HIST copies."""
    diff = _diff_status(p_sha, t_sha)
    bad = [f"{st} {p}" for st, p in diff if st != "A" or p not in _bind_paths()]
    _need(not bad, f"P -> T changes more than the allowed additions: {bad[:5]}")
    _need({p for _, p in diff} == _bind_paths(),
          "P -> T does not add exactly the binding, 28 summaries and 6 PAR-HIST records")  # fmt: skip


def _postproc_allowed(st: str, path: str) -> bool:
    return any((path == pat or ("[" in pat and re.fullmatch(pat, path) is not None)) and st in sts
               for pat, sts in POSTPROC_ALLOWED)  # fmt: skip


def _postproc_diff_problem(s_sha: str, p_sha: str) -> str | None:
    """The S -> P rule of clarification 9 (b), (c): ``None`` or the first reason.  P descends from S
    (or is S); only the ``POSTPROC_ALLOWED`` paths with their statuses (D never); the plan change is
    insertion-only; ``src`` and ``infrastructure`` are unchanged; ``P:src/ionmc`` is ``C3_SRC_TREE`` and
    the driver is the pinned file."""
    try:
        if not _is_ancestor(s_sha, p_sha):
            return f"S {s_sha[:12]} is not an ancestor of (or equal to) P {p_sha[:12]}"
        bad = [f"{st} {p}" for st, p in _diff_status(s_sha, p_sha) if not _postproc_allowed(st, p)]
        if bad:
            return f"S -> P changes more than the allowed postprocessing paths: {bad[:5]}"
        ns = _git_raw("diff", "--numstat", s_sha, p_sha, "--", PLAN_REL)
        if ns.returncode != 0:
            return "git diff --numstat of the plan failed"
        for line in ns.stdout.decode().splitlines():
            if line.split("\t")[1] != "0":
                return "S -> P deletes plan lines (the plan change must be insertion-only)"
        if not _git_ok("diff", "--quiet", s_sha, p_sha, "--", "src", "infrastructure"):
            return "src / infrastructure differ between S and P"
        if _rev(f"{p_sha}:src/ionmc") != C3_SRC_TREE:
            return "P:src/ionmc is not the frozen C3_SRC_TREE"
        if _sha(_show(p_sha, DRIVER_REL)) != C3_DRIVER_SHA256:
            return "the driver at P is not the pinned file (C3_DRIVER_SHA256)"
    except _Problem as exc:
        return str(exc)
    return None


def _post_of(t_sha: str) -> str:
    """The postprocessing commit P = the single parent of the bind commit T."""
    r = _git_raw("rev-list", "--parents", "-n", "1", t_sha)
    _need(r.returncode == 0, f"git rev-list of {t_sha[:12]} failed")
    parts = r.stdout.decode().split()
    _need(len(parts) == 2 and parts[0] == t_sha,
          f"the bind commit T {t_sha[:12]} must have exactly one parent P (found {max(len(parts) - 1, 0)})")  # fmt: skip
    return parts[1]


def _a13_of(plan_bytes: bytes) -> str:
    try:
        return _sha(a13_rule_text(plan_bytes.decode("utf-8")).encode("utf-8"))
    except SystemExit as exc:
        raise _Problem("the A-13 rule text cannot be located in the plan") from exc


def _allowed_in(table: Sequence[tuple[str, str]], st: str, path: str) -> bool:
    """``_postproc_allowed`` parameterised by the table (clarification 10 (b))."""
    return any((path == pat or ("[" in pat and re.fullmatch(pat, path) is not None)) and st in sts
               for pat, sts in table)  # fmt: skip


def _bind_commit_of(rev: str) -> str:
    """T (clarification 10 (a)) = the unique first-parent commit of ``rev`` that ADDS the seed binding;
    no merge commit lies between T and ``rev``."""
    r = _git_raw("log", "--first-parent", "--no-renames", "--diff-filter=A", "--format=%H", rev, "--",
                 f"{C3_REL}/{BINDING_NAME}")  # fmt: skip
    found = r.stdout.decode().split() if r.returncode == 0 else []
    _need(r.returncode == 0 and len(found) == 1,
          f"exactly one commit must add the seed binding (found {len(found)})")  # fmt: skip
    t = found[0]
    m = _git_raw("rev-list", "--min-parents=2", f"{t}..{rev}")
    _need(m.returncode == 0 and not m.stdout.strip(), "a merge commit lies between T and HEAD")
    return t


def _seal_parse(blob: bytes) -> tuple[dict[str, str], set[str], list[str], dict[str, ast.stmt]]:
    """Top-level syntax of the script: name -> ``ast.dump`` of every function, class and single-name
    assignment (a bare string statement right after one is its docstring and is part of its dump), the
    set of import dumps, the ordered dumps of every other statement (module docstring skipped), and
    name -> node.  A syntax error or a duplicate name raises ``_Problem``."""
    try:
        tree = ast.parse(blob.decode("utf-8"))
    except (SyntaxError, ValueError) as exc:
        raise _Problem(f"the script does not parse: {exc}") from exc
    defs: dict[str, str] = {}
    nodes: dict[str, ast.stmt] = {}
    imports: set[str] = set()
    others: list[str] = []
    last: str | None = None
    for i, node in enumerate(tree.body):
        name: str | None = None
        if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef):
            name = node.name
        elif isinstance(node, ast.Assign) and len(node.targets) == 1 \
                and isinstance(node.targets[0], ast.Name):  # fmt: skip
            name = node.targets[0].id
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            name = node.target.id
        is_str = (isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant)
                  and isinstance(node.value.value, str))  # fmt: skip
        if name is not None:
            _need(name not in defs, f"duplicate top-level name {name}")
            defs[name], nodes[name], last = ast.dump(node), node, name
            continue
        if is_str and i == 0:
            continue  # the module docstring
        if is_str and last is not None:
            defs[last] += "|docstring:" + ast.dump(node)
            last = None
            continue
        last = None
        if isinstance(node, ast.Import | ast.ImportFrom):
            imports.add(ast.dump(node))
        else:
            others.append(ast.dump(node))
    return defs, imports, others, nodes


def _seal_defs(blob: bytes) -> tuple[dict[str, str], set[str], list[str]]:
    """``_seal_parse`` without the nodes (clarification 10 (b))."""
    defs, imports, others, _ = _seal_parse(blob)
    return defs, imports, others


_SEAL_FORBIDDEN_CALLS = ("setattr", "delattr", "globals", "vars", "exec", "eval", "__import__")


def _seal_def_misuse(name: str, node: ast.AST, new_assign: bool) -> str | None:
    """Reason a changed or new definition breaks clarification 10 (b), else ``None``."""
    if new_assign and isinstance(node, ast.Assign | ast.AnnAssign) and node.value is not None:
        for sub in ast.walk(node.value):
            if isinstance(sub, ast.Call | ast.Lambda | ast.NamedExpr | ast.Await):
                return f"the new top-level assignment {name} contains a call, lambda, walrus or await"
    for sub in ast.walk(node):
        if isinstance(sub, ast.Global | ast.Nonlocal):
            return f"the changed or new definition {name} uses global or nonlocal"
        if (isinstance(sub, ast.Call) and isinstance(sub.func, ast.Name)
                and sub.func.id in _SEAL_FORBIDDEN_CALLS):  # fmt: skip
            return f"the changed or new definition {name} calls {sub.func.id}"
    return None


def _seal_defs_problem(t_blob: bytes, p2_blob: bytes) -> tuple[str | None, list[str], list[str]]:
    """The definition-level freeze of ``v3009_c3.py`` between T and P2 (clarification 10 (b)):
    ``(reason or None, changed names, added names)``.  No top-level definition of T is removed, only
    the ``SEAL_DEFS_ALLOWED`` names may change their syntax tree, no T import is removed, the other
    top-level statements are identical, and the misuse checks of ``_seal_def_misuse`` hold."""
    try:
        t_defs, t_imp, t_oth, _ = _seal_parse(t_blob)
        p_defs, p_imp, p_oth, p_nodes = _seal_parse(p2_blob)
    except _Problem as exc:
        return str(exc), [], []
    missing = sorted(set(t_defs) - set(p_defs))
    changed = sorted(n for n in t_defs if n in p_defs and t_defs[n] != p_defs[n])
    added = sorted(set(p_defs) - set(t_defs))
    why: str | None = None
    if missing:
        why = f"a top-level definition of T is removed: {missing[:5]}"
    elif [n for n in changed if n not in SEAL_DEFS_ALLOWED]:
        why = ("a frozen top-level definition changes its syntax tree: "
               f"{[n for n in changed if n not in SEAL_DEFS_ALLOWED][:5]}")  # fmt: skip
    elif t_imp - p_imp:
        why = "an import of T is removed"
    elif t_oth != p_oth:
        why = "the other top-level statements differ between T and P2"
    else:
        for n in (*changed, *added):
            why = _seal_def_misuse(n, p_nodes[n], n in added)
            if why is not None:
                break
    return why, changed, added


def _seal_diff_problem(t_sha: str, p2_sha: str) -> str | None:
    """The T -> P2 rule of clarification 10 (b): ``None`` or the first reason (P2 = T is allowed)."""
    if p2_sha == t_sha:
        return None
    try:
        if not _is_ancestor(t_sha, p2_sha):
            return f"T {t_sha[:12]} is not an ancestor of P2 {p2_sha[:12]}"
        mg = _git_raw("rev-list", "--min-parents=2", f"{t_sha}..{p2_sha}")
        if mg.returncode != 0 or mg.stdout.strip():
            return "a merge commit lies between T and P2"
        bad = [f"{st} {p}" for st, p in _diff_status(t_sha, p2_sha)
               if not _allowed_in(POSTPROC2_ALLOWED, st, p)]  # fmt: skip
        if bad:
            return f"T -> P2 changes more than the allowed paths: {bad[:5]}"
        ns = _git_raw("diff", "--numstat", t_sha, p2_sha, "--", PLAN_REL)
        if ns.returncode != 0:
            return "git diff --numstat of the plan failed"
        for line in ns.stdout.decode().splitlines():
            if line.split("\t")[1] != "0":
                return "T -> P2 deletes plan lines (the plan change must be insertion-only)"
        if not _git_ok("diff", "--quiet", t_sha, p2_sha, "--", "src", "infrastructure"):
            return "src / infrastructure differ between T and P2"
        if _rev(f"{p2_sha}:src/ionmc") != C3_SRC_TREE:
            return "P2:src/ionmc is not the frozen C3_SRC_TREE"
        if _sha(_show(p2_sha, DRIVER_REL)) != C3_DRIVER_SHA256:
            return "the driver at P2 is not the pinned file (C3_DRIVER_SHA256)"
        why, _, _ = _seal_defs_problem(_show(t_sha, SELF_REL), _show(p2_sha, SELF_REL))
        if why is not None:
            return f"v3009_c3.py: {why}"
    except _Problem as exc:
        return str(exc)
    return None


def _void_ids(reh: Mapping[str, Any], recs: Mapping[str, tuple[dict[str, Any], bytes]],
              inv_w_s: Iterable[str]) -> list[str]:
    """The VOID rehearsal runs the rehearsal record lists (clarification 10 (c)): a sorted list of
    ``REHEARSAL_VOID_RUNS`` ids, each materialized, passing ``void_rehearsal_problem`` and inside W_S's
    inventory."""
    ids: Any = reh.get("void_rehearsal_runs")
    _need(isinstance(ids, list) and all(isinstance(r, str) for r in ids) and ids == sorted(set(ids)),
          "the rehearsal record's void_rehearsal_runs is not a sorted list of run ids")  # fmt: skip
    inv = set(inv_w_s)
    for r in ids:
        _need(r in REHEARSAL_VOID_RUNS, f"void rehearsal run {r} is not acceptable: not in REHEARSAL_VOID_RUNS")
        _need(r in recs, f"materialize_host_run_records: {r}")
        why = void_rehearsal_problem(r, *recs[r])
        _need(why is None, f"void rehearsal run {r} is not acceptable: {why}")
        _need(r in inv, f"void rehearsal run {r} is not acceptable: not in the campaign witness inventory")
    return list(ids)


def _topas_problem(rev: str) -> None:
    names = [n for n in _ls_names(rev, C3_REL) if "topas" in n.lower()]
    _need(not names, f"a c3 TOPAS bundle / record exists at {rev[:12]}: {names[:3]}")
    on_disk = [p.name for p in (ROOT / C3_REL).glob("*") if "topas" in p.name.lower()]
    _need(not on_disk, f"a c3 TOPAS file exists in the working tree: {on_disk[:3]}")


def _b1r_names(rev: str) -> list[str]:
    return sorted(Path(n).name for n in _ls_names(rev, B1_REL) if n.endswith("-attempt-2.json"))


LV_CAP_S = int(PROJ_CAP_H * 3600)  # the section F cap on the actual LV duration (16 h)


def _lv_run(run_id: Any, kind: str, dur: Any) -> dict[str, Any]:
    _need(isinstance(run_id, str) and bool(run_id), f"{kind}: a run id is missing")
    _need(not isinstance(dur, bool) and isinstance(dur, (int, float)) and math.isfinite(dur)
          and dur >= 0, f"{kind} run {run_id}: duration_seconds {dur!r} is missing or not a "
          "finite non-negative number")  # fmt: skip
    return {"run_id": run_id, "kind": kind, "duration_seconds": float(dur)}


def _c3_argv_kinds() -> dict[tuple[str, ...], tuple[str, str]]:
    """Every planned C3 host argv -> (kind, key): the rehearsal, 28 ``run --unit``, the six PAR-HIST and
    the terminal ``witness``."""
    out = {tuple(expected_argv_c3({"cmd": "rehearse"})): ("rehearse", "rehearsal"),
           tuple(expected_argv_c3({"cmd": "witness"})): ("witness", "witness")}  # fmt: skip
    for u in c3_units():
        out[tuple(expected_argv_c3({"cmd": "run", "unit": u["unit"]}))] = ("unit", u["unit"])
    for c in PARHIST_CASES:
        for a in PARHIST_ARMS:
            ent = {"cmd": "run", "par_hist": True, "case": c, "arm": a}
            out[tuple(expected_argv_c3(ent))] = ("par-hist", f"{c}-{a}")
    return out


def _binding_run_ids(binding: Mapping[str, Any]) -> list[str]:
    return sorted({str(e["run_id"]) for e in [*binding["entries"], *binding["parhist_entries"]]})


def _binding_host_shas(binding: Mapping[str, Any]) -> dict[str, str]:
    """The host-record digest the committed binding records for each of its runs."""
    return {str(e["run_id"]): str(e["host_record_sha256"])
            for e in [*binding["entries"], *binding["parhist_entries"]]}  # fmt: skip


def rehearsal_stage_block(reh: Mapping[str, Any], host_records: Path,
                          run_ids: Sequence[str], *,
                          host_sha: Mapping[str, str]) -> dict[str, Any]:  # fmt: skip
    """Prove that every host job of ``run_ids`` (the 28 unit and six PAR-HIST runs) SAW the genuine
    rehearsal artifacts: its materialized input manifest ``<RUN>.inputs.json`` (sandbox tool
    ``materialize_host_input_manifest``) must hash to the signed record's ``input_manifest_sha256``
    and list every staged file ``REH_STAGE_REL/<rehearsal run>/v3009/c3-rehearsal/<name>`` with the
    sha256 of the rehearsal artifact (``reh["published_manifest"]``).  ``host_sha`` holds the
    verified host-record digest of every run: the signed record is read once and only those bytes,
    hashing to that digest, are parsed.  Returns the manifest block."""
    rrid, sub = str(reh["run_id"]), GENERATED_SUBDIR["rehearsal"]
    pub: Mapping[str, str] = reh["published_manifest"]
    want = {f"{REH_STAGE_REL}/{rrid}/{k.split('/', 2)[2]}": v for k, v in pub.items()}
    _need(len(want) == N_REHEARSAL_ARTIFACTS and all(
        f"/v3009/{sub}/" in k for k in want), "the rehearsal record's published manifest is not the 112 artifacts")  # fmt: skip
    for rid in run_ids:
        hint = f"{rid}: run materialize_host_input_manifest"
        f, g = host_records / f"{rid}.inputs.json", host_records / f"{rid}.json"
        _need(f.is_file(), f"no materialized input manifest of host run {hint}")
        _need(g.is_file(), f"no signed host-run record of {rid}")
        raw = f.read_bytes()
        hb = g.read_bytes()  # one read: the checked and the parsed record are the same bytes
        _need(_sha(hb) == host_sha.get(rid),
              f"the host-record file of {rid} differs from the verified record")  # fmt: skip
        signed = json.loads(hb.decode("utf-8")).get("input_manifest_sha256")
        _need(isinstance(signed, str) and _sha(raw) == signed,
              f"the input manifest of {hint} does not hash to the signed input_manifest_sha256")  # fmt: skip
        try:
            doc = json.loads(raw.decode("utf-8"))
            have = {e["path"]: e.get("sha256") for e in doc["entries"] if e.get("type") == "file"}
        except (ValueError, KeyError, TypeError, AttributeError) as exc:
            raise _Problem(f"the input manifest of {hint} is malformed: {exc}") from exc
        bad = sorted(k for k, v in want.items() if have.get(k) != v)
        _need(not bad, f"the input manifest of {hint} lacks / differs on {len(bad)} staged rehearsal "
              f"artifact(s), first {bad[0] if bad else ''}")  # fmt: skip
    return {"stage_rel": REH_STAGE_REL, "rehearsal_run_id": rrid,
            "stage_manifest_sha256": reh.get("stage_manifest_sha256"),
            "verified_in_inputs_of": sorted(run_ids)}


def _is_c3_rec(rec: Mapping[str, Any], kinds: Mapping[tuple[str, ...], Any]) -> bool:
    """A LAUNCHED C3-argv record of task V3-009 (a record that names no task is read as this task's).
    A refusal record (``launched`` false) is never a C3 run, witness or late record (addendum 3)."""
    return (tuple(rec.get("argv") or ()) in kinds and rec.get("task_id", "V3-009") == "V3-009"
            and rec.get("launched") is not False)  # fmt: skip


def _is_witness_rec(rec: Mapping[str, Any], kinds: Mapping[tuple[str, ...], Any]) -> bool:
    return _is_c3_rec(rec, kinds) and kinds[tuple(rec["argv"])][0] == "witness"


def _try_inventory(rec: Mapping[str, Any]) -> dict[str, str | None] | None:
    try:
        return dict(D._host_modules()[1].inventory_entries(dict(rec)))
    except Exception:  # noqa: BLE001  (ArchiveInventoryError: no usable signed inventory)
        return None


def lv_inventory(host_records: Path, reh_run_id: str, t_sha: str | None = None,
                 s_sha: str | None = None) -> dict[str, Any]:  # fmt: skip
    """The campaign window from the signed archive inventory of the CAMPAIGN WITNESS W_S, selected by
    MEMBERSHIP (A-13 clarification 5, addendum 2 (c)); run-id order is never a gate.

    W_S is the unique ``witness``-argv record at S (``s_sha``; without it every witness not at ``t_sha``)
    that is inside W_T's inventory (W_T = the unique witness-argv record at T that is not inside the
    inventory of an S witness; if W_T or its inventory is not available, the unique S witness): none ->
    refusal ``no terminal witness run``; more than one -> refusal.  W_S is verified (signature and
    identity against the pinned trust map) and so is every record of its inventory that is
    materialized (the others are reported as missing by ``lv_accounting``).  A materialized C3 record
    outside the inventories is not in the window: ``seal_witness`` refuses a launched one at any sha
    (addendum 3 (d)); a refusal record (``launched`` false) is never a witness.  The ``reh_run_id`` argument is kept
    for the call signature only.  Returns ``{source, window, inventory, records: {run_id: (record,
    raw_bytes)}, id_order_note}``; the window is EVERY run id of the W_S inventory (also those
    before the rehearsal: a consumed attempt can hide there) plus W_S itself."""
    hrr = D._host_modules()[1]
    trust = D.pinned_trust()
    kinds = _c3_argv_kinds()
    raws: dict[str, tuple[dict[str, Any], bytes]] = {}
    for f in sorted(host_records.glob("*.json")):
        if hrr.ARCHIVED_RUN_PATTERN.fullmatch(f.stem):
            raw = f.read_bytes()
            raws[f.stem] = (json.loads(raw.decode("utf-8")), raw)
    wits = {r: rec for r, (rec, _) in raws.items() if _is_witness_rec(rec, kinds)}
    at_t = sorted(r for r, rec in wits.items() if t_sha is not None and rec.get("sha") == t_sha)
    cand = sorted(r for r, rec in wits.items() if r not in at_t
                  and (s_sha is None or rec.get("sha") == s_sha))  # fmt: skip
    w_t: str | None = None
    if len(at_t) >= 1 and cand:
        invs = {c: _try_inventory(raws[c][0]) for c in cand}  # W_T is outside every S witness's inventory
        outside = [b for b in at_t if not any(i is not None and b in i for i in invs.values())]
        w_t = outside[0] if len(outside) == 1 else None
    w_inv = _try_inventory(raws[w_t][0]) if w_t is not None else None
    if w_inv is not None:  # W_S: the unique S witness inside W_T's inventory
        cand = [c for c in cand if c in w_inv]
    _need(bool(cand), NO_WITNESS_MSG)
    _need(len(cand) == 1, f"more than one terminal witness run: {', '.join(cand)}")
    src = cand[0]
    recs: dict[str, tuple[dict[str, Any], bytes]] = {}

    def load(stem: str, task: str | None) -> None:
        rec, raw = raws[stem]  # the bytes already read: no second read
        status, why = _verify_run_record(rec, task or rec.get("task_id"), rec.get("sha"), stem, trust)
        _need(status == "verified", f"host-run record {stem} is not verified: {why}")
        recs[stem] = (rec, raw)

    load(src, "V3-009")
    try:
        inv = hrr.inventory_entries(recs[src][0])
    except Exception as exc:  # noqa: BLE001  (ArchiveInventoryError)
        raise _Problem(f"the terminal witness {src} has no usable archive inventory: {exc}") from exc
    for r in sorted(inv):
        if r not in recs and r in raws:
            load(r, None)
    window: dict[str, str | None] = dict(inv)
    window.setdefault(src, None)
    note = (f"information only, never a gate: W_T {w_t} sorts "
            + ("after" if w_t is not None and w_t > src else "before") + f" W_S {src}") if w_t else None
    return {"source": src, "window": window, "inventory": inv, "records": recs, "id_order_note": note}


def _rehearsal_prelaunch_ids(rec: Mapping[str, Any]) -> set[str]:
    """Run ids archived when the bound rehearsal was launched: the membership of the signed
    ``archive_inventory`` block of its host record (V3-INFRA-009).  Missing / malformed -> refusal."""
    try:
        return set(D._host_modules()[1].inventory_entries(dict(rec)))
    except Exception as exc:  # noqa: BLE001  (ArchiveInventoryError)
        raise _Problem("the bound rehearsal record has no usable pre-launch archive inventory "
                       f"(pre-rehearsal membership cannot be decided): {exc}") from exc


def lv_accounting(binding: Mapping[str, Any], reh: Mapping[str, Any],
                  host_rec: Mapping[str, Any], host_records: Path | None = None,
                  t_sha: str | None = None) -> dict[str, Any]:  # fmt: skip
    """Actual LV duration of EVERY host run in the campaign window against the 16 h cap.

    The 28 evidence-unit runs, the six PAR-HIST runs and the rehearsal run are bound from the
    binding / rehearsal record (durations of the signed records).  In addition the window is taken
    from the signed ``archive_inventory`` of the terminal witness record (``lv_inventory``): every
    window run id must have a verified signed record file (else refusal ``materialize_host_run_records:
    <ids>``) whose sha256 equals the inventory digest and whose argv is a C3 argv (else "foreign host
    run in the campaign window"); each unit / PAR-HIST job has exactly one attempt ("one-shot
    violated"), and a failed or timed-out attempt is a campaign STOP (A-13 item (15): no re-run).  The
    durations of ALL window runs are summed.  EVERY run id of the inventory is classified (rehearsal /
    unit / par-hist / other): any rehearsal attempt other than the bound one, or any C3 unit /
    PAR-HIST run anywhere in the inventory (also before the rehearsal run), counts; non-C3 runs
    before the bound rehearsal are outside the cap and only counted (``pre_rehearsal_other_runs``);
    "before" is MEMBERSHIP in the pre-launch ``archive_inventory`` of the bound rehearsal's signed
    record (``_rehearsal_prelaunch_ids``, fail closed), never run-id order (ids are non-authoritative);
    any other non-C3 run (up to the witness) is refused.  Recorded: ``inventory_total_runs``, ``classified``, ``inventory_source_run_id``,
    ``window_run_ids`` (sorted) and ``extra_runs`` (window runs beyond the 35 bound ones: the witness).

    Terminal witness (membership, A-13 clarification 5, addendum 2): the inventory source is W_S, the
    one signed ``witness`` host run at S (exit 0) inside W_T's inventory; every campaign run (28 + 6
    + rehearsal) must be inside W_S's inventory, its duration counts toward the cap (it is an extra
    run) and the manifest records ``terminal_witness``.  Run-id order is not used.  A C3 record that
    W_S's inventory does not list is not in the window: ``seal_witness`` decides it (a materialized
    record at R/S/T/U is a late-record refusal, one inside W_T's inventory is foreign).  P1: every
    host run that ``seal --bind`` could accept and that was launched before W_T is listed in W_T's
    inventory, materialized and classified.  P2: no host run launched after W_T can enter, replace or
    alter the sealed evidence.  Runs never materialized that the witness inventory lists, or that
    have no ``record.json`` (inventory digest ``None``), are reported by
    ``materialize_host_run_records``; the host-runner archive stays authoritative, and
    ``inventory_source_run_id`` lets a reviewer re-list it.

    ``t_sha`` (the seal commit): the SEAL witness (the ``witness`` run at T, see ``seal_witness``)
    is outside this window and outside the campaign cap: it is excluded here (its duration is
    recorded in the manifest's ``seal_witness`` block).
    """
    runs: dict[str, dict[str, Any]] = {}
    for e in binding["entries"]:
        r = _lv_run(e.get("run_id"), "evidence", e.get("duration_seconds"))
        _need(runs.setdefault(r["run_id"], r) == r, f"unit run {r['run_id']}: shard durations differ")
    for e in binding["parhist_entries"]:
        r = _lv_run(e.get("run_id"), "par-hist", e.get("duration_seconds"))
        _need(runs.setdefault(r["run_id"], r) == r, f"PAR-HIST run {r['run_id']}: durations differ")
    r = _lv_run(reh.get("run_id"), "rehearsal", host_rec.get("duration_seconds"))
    _need(reh.get("duration_seconds") == r["duration_seconds"],
          "the rehearsal duration differs between its record and the signed host record")  # fmt: skip
    _need(r["run_id"] not in runs, "the rehearsal run id is also an evidence run id")
    runs[r["run_id"]] = r
    _need(len(runs) == 28 + N_PARHIST + 1, f"{len(runs)} LV runs, not {28 + N_PARHIST + 1}")
    hrdir = host_records if host_records is not None else D.host_records_dir()
    inv = lv_inventory(hrdir, str(reh["run_id"]), t_sha, str(binding.get("code_sha")))
    if t_sha is not None:  # the seal witness (at T) is not part of the campaign window
        sw = {r for r, (rc, _) in inv["records"].items() if rc.get("sha") == t_sha
              and _c3_argv_kinds().get(tuple(rc.get("argv") or ()), ("",))[0] == "witness"}  # fmt: skip
        inv = {**inv, "records": {r: v for r, v in inv["records"].items() if r not in sw},
               "window": {r: v for r, v in inv["window"].items() if r not in sw},
               "inventory": {r: v for r, v in inv["inventory"].items() if r not in sw}}  # fmt: skip
    window, recs = inv["window"], inv["records"]
    reh_id = str(reh["run_id"])
    _need(reh_id in recs, f"the bound rehearsal record {reh_id} is not materialized in the window")
    pre_reh = _rehearsal_prelaunch_ids(recs[reh_id][0])  # membership, never run-id order
    missing = sorted((set(window) - set(recs)) | {r for r, d in inv["inventory"].items() if d is None})
    _need(not missing, "materialize_host_run_records: " + ", ".join(missing))
    _need(set(runs) <= set(inv["inventory"]), "a bound run is absent from the W_S archive inventory: "
          + ", ".join(sorted(set(runs) - set(inv["inventory"]))))  # fmt: skip
    kinds = _c3_argv_kinds()
    wid = str(inv["source"])  # the terminal witness (archive finality)
    wits = sorted(r for r, (rc, _) in recs.items() if rc.get("launched") is not False
                  and kinds.get(tuple(rc.get("argv") or ()), ("",))[0] == "witness")  # fmt: skip
    _need(bool(wits), NO_WITNESS_MSG)
    _need(len(wits) == 1, f"more than one terminal witness run: {', '.join(wits)}")
    wrec, wraw = recs[wid]
    _need(wits == [wid], "the inventory source is not the terminal witness run")
    _need(wrec.get("sha") == binding.get("code_sha"),
          f"the terminal witness {wid} ran at {wrec.get('sha')}, not at S {binding.get('code_sha')}")  # fmt: skip
    _need(wrec.get("succeeded") is True and wrec.get("exit_code") == 0 and wrec.get("timed_out") is False,
          f"the terminal witness {wid} did not succeed (exit 0)")  # fmt: skip
    c3_recs = sorted(r for r, (rc, _) in recs.items() if tuple(rc.get("argv") or ()) in kinds
                     and rc.get("launched") is not False)  # fmt: skip
    unlisted = sorted(r for r in c3_recs if r != wid and r not in inv["inventory"])
    _need(not unlisted, "the witness inventory does not contain every materialized C3 record: "
          + ", ".join(unlisted))  # fmt: skip
    try:
        w_inv = D._host_modules()[1].inventory_entries(wrec)
        w_dig = wrec["archive_inventory"]["digest"]
        w_total = wrec["archive_inventory"]["total_runs"]
    except Exception:  # noqa: BLE001  (stubbed inventories carry no signed block)
        w_dig, w_total = None, len(inv["inventory"])
        w_inv = None
    _need(w_inv is None or set(w_inv) == set(inv["inventory"]), "the witness inventory is inconsistent")
    witness_block = {"run_id": wid, "record_sha256": _sha(wraw), "archive_digest": w_dig,
                     "total_runs": w_total}  # fmt: skip
    attempts: dict[str, list[str]] = {}
    extras: list[dict[str, Any]] = []
    classified = {"rehearsal": 0, "rehearsal_void": 0, "unit": 0, "par-hist": 0, "witness": 0, "other": 0}
    pre_other: list[str] = []
    c3_ids: list[str] = []
    for rid in sorted(window):
        rec, raw = recs[rid]
        dig = inv["inventory"].get(rid)
        _need(dig == _sha(raw) or (dig is None and rid == wid),
              f"host-run record {rid}: sha256 differs from the inventory digest")  # fmt: skip
        kind = None if rec.get("launched") is False else kinds.get(tuple(rec.get("argv") or ()))
        if kind is None:
            _need(rid in pre_reh, f"foreign host run in the campaign window: {rid} argv {rec.get('argv')!r}"
                  " (not in the bound rehearsal's pre-launch archive inventory)")  # fmt: skip
            classified["other"] += 1
            pre_other.append(rid)  # before the bound rehearsal: not a C3 job, outside the cap
            continue
        if kind[0] == "rehearse" and rid != reh_id:
            why = void_rehearsal_problem(rid, rec, raw)
            _need(why is None,
                  f"a rehearsal attempt other than the bound run exists ({rid}): the plan requires a "
                  f"prospective amendment (seeds consumed); not a void run: {why}")  # fmt: skip
            classified["rehearsal_void"] += 1  # A-13 clarification 7: counted in the cap, not an attempt
            extras.append({"run_id": rid, "argv_kind": "rehearsal_void", "unit": kind[1],
                           "succeeded": rec.get("succeeded"), "exit_code": rec.get("exit_code"),
                           "timed_out": rec.get("timed_out"),
                           "duration_seconds": _lv_run(rid, "extra", rec.get("duration_seconds"))["duration_seconds"]})  # fmt: skip
            continue
        classified[{"rehearse": "rehearsal"}.get(kind[0], kind[0])] += 1
        c3_ids.append(rid)
        attempts.setdefault(kind[1], []).append(rid)  # EVERY C3 run counts, wherever it sits
        if rid not in runs:
            extras.append({"run_id": rid, "argv_kind": kind[0], "unit": kind[1],
                           "succeeded": rec.get("succeeded"), "exit_code": rec.get("exit_code"),
                           "timed_out": rec.get("timed_out"),
                           "duration_seconds": _lv_run(rid, "extra", rec.get("duration_seconds"))["duration_seconds"]})  # fmt: skip
    for key, ids in sorted(attempts.items()):
        _need(len(ids) == 1, f"one-shot violated: {key} has {len(ids)} attempts ({', '.join(ids)})")
    bad = [rid for rid in c3_ids if not (recs[rid][0].get("succeeded") is True
           and recs[rid][0].get("exit_code") == 0 and recs[rid][0].get("timed_out") is False)]  # fmt: skip
    _need(not bad, "a failed unit attempt exists: campaign STOP per A-13 item (15) (" + ", ".join(bad) + ")")
    _need(len(attempts) == 28 + N_PARHIST + 2 and [x["run_id"] for x in extras if x["argv_kind"] != "rehearsal_void"] == [wid],
          "the campaign window is not exactly the 28 unit, six PAR-HIST, one rehearsal and one "
          "terminal witness run")  # fmt: skip
    return _lv_block(list(runs.values()), extras, inv["source"], sorted(window),
                     inventory_total_runs=len(window), classified=classified,
                     pre_rehearsal_other_runs=len(pre_other), terminal_witness=witness_block)  # fmt: skip


NO_SEAL_WITNESS_MSG = ("no seal witness run: run `witness` at the seal commit T (HEAD == T, before `seal`) "
                       "and materialize its record")  # fmt: skip


def _witness_inventory(rec: Mapping[str, Any]) -> dict[str, str | None]:
    """The archive membership embedded in a signed run record (indirection of ``hrr.inventory_entries``)."""
    try:
        return dict(D._host_modules()[1].inventory_entries(dict(rec)))
    except Exception as exc:  # noqa: BLE001  (ArchiveInventoryError)
        raise _Problem(f"the seal witness has no usable archive inventory: {exc}") from exc


LATE_MSG = "a launched campaign-3 record exists outside the closure: runner bypass or dated amendment required"
WINDOW_LAUNCH_MSG = "a host run was launched while the seal witness executed: dated amendment required"
_SHA256_HEX = re.compile(r"[0-9a-f]{64}")


def _has_closure_prefix(rec: Mapping[str, Any]) -> bool:
    """Task V3-009 and an argv beginning with ``CLOSURE_PREFIX``: exactly what the server closure
    covers (any spelling, not only the planned argv of ``_c3_argv_kinds``)."""
    argv = rec.get("argv")
    return (rec.get("task_id", "V3-009") == "V3-009" and isinstance(argv, list)
            and list(argv[:len(CLOSURE_PREFIX)]) == list(CLOSURE_PREFIX))  # fmt: skip


def _late_scan(recs: Mapping[str, tuple[Mapping[str, Any], bytes]], kinds: Mapping[Any, Any],
               known: set[str]) -> list[str]:  # fmt: skip
    """Materialized launched records of task V3-009 whose argv begins with ``CLOSURE_PREFIX`` (any
    spelling) that are not in ``known`` (W_T, W_T's and W_P's inventories) at ANY sha: under the closure
    such a record can exist only if the runner was bypassed (addendum 3 (d)).  A record is launched
    unless ``launched`` is false; refusal records are never late records.  ``kinds`` is kept for the
    call signature."""
    del kinds
    return sorted(r for r in recs if r not in known and _has_closure_prefix(recs[r][0])
                  and recs[r][0].get("launched") is not False)  # fmt: skip


def _runner_problem(what: str, rec: Mapping[str, Any]) -> str | None:
    """A runner not provably at or after the V3-INFRA-010 merge (addendum 3 (a)), else None."""
    sha = rec.get("runner_checkout_sha")
    if not (isinstance(sha, str) and _HEX40.fullmatch(sha) and _is_ancestor(INFRA010_MERGE_SHA, sha)):
        return (f"the {what} runner_checkout_sha {sha!r} does not have the V3-INFRA-010 merge "
                f"{INFRA010_MERGE_SHA[:12]} as an ancestor")  # fmt: skip
    if rec.get("runner_checkout_dirty") is not False:
        return f"the {what} runner checkout was dirty (runner_checkout_dirty is not false)"
    return None


def _closure_probe(recs: Mapping[str, tuple[Mapping[str, Any], bytes]], kinds: Mapping[Any, Any],
                   tid: str, t_sha: str, winv: Mapping[str, str | None]) -> dict[str, Any]:  # fmt: skip
    """The closure probe W_P (addendum 3 (c)): the unique materialized, verified refusal record of
    task V3-009 at T with the witness argv, declared by W_T and matching ``CLOSURE_PREFIX``, whose runner
    is at or after V3-INFRA-010; its signed inventory minus (W_T's inventory and W_T) is the window
    (every member materialized with the inventory digest, then classified)."""
    hrr = D._host_modules()[1]
    wit = [r for r, (rc, _) in recs.items() if rc.get("launched") is False
           and rc.get("task_id", "V3-009") == "V3-009"
           and tuple(rc.get("argv") or ()) in kinds and kinds[tuple(rc["argv"])][0] == "witness"]  # fmt: skip
    _need(bool(wit), NO_PROBE_MSG)
    at_t = sorted(r for r in wit if recs[r][0].get("sha") == t_sha)
    _need(bool(at_t), f"the closure probe ran at {recs[sorted(wit)[0]][0].get('sha')!r}, not at T {t_sha}")
    _need(len(at_t) == 1, f"more than one closure probe at T: {', '.join(at_t)}")
    pid = at_t[0]
    prec, praw = recs[pid]
    status, why = _verify_run_record(prec, "V3-009", t_sha, pid, D.pinned_trust())
    _need(status == "verified", f"the closure probe {pid} is not verified: {why}")
    _need(hrr.is_refusal(dict(prec)), f"the closure probe {pid} is not a closure refusal record")
    block = prec["refused_by_closure"]
    _need(block.get("declared_by") == tid,
          f"the closure probe {pid} was refused by {block.get('declared_by')!r}, not by the seal witness {tid}")  # fmt: skip
    _need(block.get("matched_prefix") == CLOSURE_PREFIX,
          f"the closure probe {pid} matched prefix {block.get('matched_prefix')!r}, not {CLOSURE_PREFIX!r}")  # fmt: skip
    esha = block.get("registry_entry_sha256")
    _need(isinstance(esha, str) and bool(_SHA256_HEX.fullmatch(esha)),
          f"the closure probe {pid} carries no 64-hex registry_entry_sha256")  # fmt: skip
    bad = _runner_problem(f"closure probe {pid}", prec)
    _need(bad is None, str(bad))
    pinv = _witness_inventory(prec)
    _need(tid in pinv and set(winv) <= set(pinv),
          f"the closure probe {pid} inventory does not list the seal witness and its inventory")  # fmt: skip
    window = sorted(set(pinv) - set(winv) - {tid})
    unusable = sorted({r for r in window if pinv[r] is None or r not in recs})
    _need(not unusable, "materialize_host_run_records: " + ", ".join(unusable))
    refused, other = [], []
    for r in window:
        rc, raw = recs[r]
        _need(pinv[r] == _sha(raw), f"host-run record {r}: sha256 differs from the closure probe inventory digest")
        if not _has_closure_prefix(rc):
            other.append(r)
        elif rc.get("launched") is False:
            by = (rc.get("refused_by_closure") or {}).get("declared_by") if hrr.is_refusal(dict(rc)) else None
            _need(by == tid, f"host-run record {r}: a refusal not declared by the seal witness {tid}")
            refused.append(r)
        else:
            raise _Problem(f"{WINDOW_LAUNCH_MSG} ({r})")
    try:
        p_dig = prec["archive_inventory"]["digest"]
    except (KeyError, TypeError):  # stubbed inventories carry no signed block
        p_dig = None
    return {"run_id": pid, "registry_entry_sha256": esha, "record_sha256": _sha(praw), "archive_digest": p_dig,
            "known": set(pinv), "refused": refused, "other": other}  # fmt: skip


NO_PROBE_MSG = ("no closure probe: after W_T's record is materialized launch the `witness` argv once more at T "
                "(it must be refused by W_T's closure) and materialize its record")  # fmt: skip


def seal_witness(binding: Mapping[str, Any], reh: Mapping[str, Any], host_records: Path | None,
                 t_sha: str, u_sha: str | None = None,
                 refused_log: list[str] | None = None,
                 generated: Path | None = None) -> dict[str, Any]:  # fmt: skip
    """The second terminal witness W_T and the closure probe W_P (archive finality, Codex
    REVIEW-350fdeca, REVIEW-3cce2426 and REVIEW-ca69e4dc; A-13 clarification 5, addenda 2 and 3).
    Order: commit T -> W_T at T -> materialize -> W_P -> materialize -> ``seal`` at T -> commit U.
    W_T is the unique LAUNCHED ``witness``-argv record at T that is NOT inside W_S's inventory (a
    refusal record, ``launched`` false, is never a witness); its signed inventory lists every run
    launched before it (membership, not run-id order).  P1: every host run that ``seal --bind`` could
    accept and that was launched before W_T is in W_T's inventory, materialized and classified.  Required
    (exactly one, materialized, verified): sha == T, ``launched`` true, succeeded with exit 0; the
    closure of W_T equals ``CLOSURE_PREFIX`` / ``[]`` and is declared by W_T (``hrr.check_closure``), its
    registry entry is ``published`` without warning, the published ``host-closure.json`` (when present)
    has the sha256 of ``closure.file_sha256``, and the runner is at or after the V3-INFRA-010 merge with a
    clean checkout; its inventory lists every known campaign run and no other C3 argv run (one not in
    W_S's inventory: "a C3 attempt was launched after the campaign witness: dated amendment required").
    W_P (``_closure_probe``) is the unique refusal record at T declared by W_T; its signed inventory is
    the authoritative seal-time snapshot: every member outside W_T's inventory and W_T is materialized
    (digest equal) and is a refusal declared by W_T (``refused_after_closure``), a non-C3-prefix run
    (``window_other_runs``) or a refusal ("a host run was launched while the seal witness executed").  A
    materialized launched C3-argv record of V3-009 outside W_T's inventory, W_P's inventory and W_T is a
    refusal at ANY sha (``LATE_MSG``); a materialized refusal declared by W_T is disclosure only and is
    appended to ``refused_log`` (never part of the manifest).  Returns the manifest block; the duration of
    W_T is recorded and is NOT part of ``lv_accounting``.  The VOID rehearsal runs listed by the
    rehearsal record (``void_rehearsal_runs``, each in ``REHEARSAL_VOID_RUNS``, pinned, in W_S's
    inventory) are known campaign runs (clarification 10 (c)); the block lists them."""
    hrr = D._host_modules()[1]
    hrdir = host_records if host_records is not None else D.host_records_dir()
    inv = lv_inventory(hrdir, str(reh["run_id"]), t_sha, str(binding["code_sha"]))
    wid = str(inv["source"])
    recs: dict[str, tuple[dict[str, Any], bytes]] = dict(inv["records"])
    for f in sorted(hrdir.glob("*.json")):  # every materialized record, also outside W_S's window
        if f.name.endswith(".inputs.json") or f.stem in recs:
            continue
        try:
            raw = f.read_bytes()
            doc = json.loads(raw.decode("utf-8"))
        except (OSError, ValueError):
            continue
        if isinstance(doc, dict):
            recs[f.stem] = (doc, raw)
    kinds = _c3_argv_kinds()
    wt = sorted(r for r, (rc, _) in recs.items() if _is_witness_rec(rc, kinds)
                and rc.get("sha") == t_sha and r not in inv["inventory"])  # fmt: skip
    _need(bool(wt), NO_SEAL_WITNESS_MSG)
    _need(len(wt) == 1, f"more than one seal witness run at T: {', '.join(wt)}")
    tid = wt[0]
    trec, traw = recs[tid]
    status, why = _verify_run_record(trec, "V3-009", t_sha, tid, D.pinned_trust())
    _need(status == "verified", f"the seal witness {tid} is not verified: {why}")
    _need(trec.get("sha") == t_sha, f"the seal witness {tid} ran at {trec.get('sha')}, not at T {t_sha}")
    _need(trec.get("launched") is True, f"the seal witness {tid} is not a launched run (launched is not true)")
    _need(trec.get("succeeded") is True and trec.get("exit_code") == 0 and trec.get("timed_out") is False,
          f"the seal witness {tid} did not succeed (exit 0)")  # fmt: skip
    ok, why = hrr.check_closure(dict(trec), task_id="V3-009", argv_prefixes=[list(CLOSURE_PREFIX)], shas=[])
    _need(ok, f"the seal witness {tid} does not carry the expected closure: {why}")
    closure = trec["closure"]
    entry: Any = trec.get("closure_registry_entry")
    _need(isinstance(entry, dict) and entry.get("status") == "published"
          and trec.get("closure_registry_warning") is None
          and isinstance(entry.get("sha256"), str) and bool(_SHA256_HEX.fullmatch(entry["sha256"])),
          f"the seal witness {tid} closure registry entry is not published without warning")  # fmt: skip
    _need(closure.get("declared_by") == tid, f"the seal witness {tid} closure was declared by {closure.get('declared_by')!r}")  # fmt: skip
    pub = (generated if generated is not None else D.generated_dir()) / tid / CLOSURE_NAME
    _need(not pub.is_file() or _sha_file(pub) == closure["file_sha256"],
          f"the published {CLOSURE_NAME} of the seal witness {tid} differs from closure.file_sha256")  # fmt: skip
    bad = _runner_problem(f"seal witness {tid}", trec)
    _need(bad is None, str(bad))
    winv = _witness_inventory(trec)
    unusable = sorted({r for r, d in winv.items() if d is None} | {r for r in winv if r not in recs})
    _need(not unusable, "materialize_host_run_records: " + ", ".join(unusable))
    void = _void_ids(reh, recs, inv["inventory"])  # clarification 10 (c): the VOID rehearsal runs
    known = {*_binding_run_ids(binding), str(reh["run_id"]), wid, *void}
    foreign = sorted(r for r in winv if _is_c3_rec(recs[r][0], kinds) and r not in known)
    after_s = [r for r in foreign if r not in inv["inventory"]]
    _need(not after_s, "a C3 attempt was launched after the campaign witness: dated amendment required ("
          + ", ".join(after_s) + ")")  # fmt: skip
    _need(not foreign, "the seal witness inventory lists a C3 run outside the campaign: " + ", ".join(foreign))
    refused_in = sorted(r for r in winv if _has_closure_prefix(recs[r][0])
                        and recs[r][0].get("launched") is False)  # fmt: skip
    _need(not refused_in, "a refusal declared by W_T inside W_T's own inventory (closure refusals cannot "
          "precede W_T): " + ", ".join(refused_in))  # fmt: skip
    unbound = sorted(r for r in winv if _has_closure_prefix(recs[r][0])
                     and (r not in known or not _is_c3_rec(recs[r][0], kinds)))  # fmt: skip
    _need(not unbound, "a campaign-3 prefix record in the seal witness inventory is not a bound campaign "
          "record: " + ", ".join(unbound))  # fmt: skip
    lacking = sorted(known - set(winv))
    _need(not lacking, "the seal witness inventory lacks known campaign runs: " + ", ".join(lacking))
    for r, dig in sorted(winv.items()):
        _need(dig == _sha(recs[r][1]),
              f"host-run record {r}: sha256 differs from the seal witness inventory digest")  # fmt: skip
    probe = _closure_probe(recs, kinds, tid, t_sha, winv)
    _need(probe["registry_entry_sha256"] == entry["sha256"],
          f"the closure probe {probe['run_id']} was refused by a registry entry other than the seal witness's")  # fmt: skip
    late = _late_scan(recs, kinds, {tid, *winv, *probe["known"]})
    _need(not late, LATE_MSG + " (" + ", ".join(late) + ")")
    if refused_log is not None:  # disclosure only: every materialized refusal declared by W_T, any time
        refused_log.extend(sorted(r for r, (rc, _) in recs.items() if hrr.is_refusal(dict(rc))
                                  and rc["refused_by_closure"]["declared_by"] == tid))  # fmt: skip
    try:
        w_dig, w_total = trec["archive_inventory"]["digest"], trec["archive_inventory"]["total_runs"]
    except (KeyError, TypeError):  # stubbed inventories carry no signed block
        w_dig, w_total = None, len(winv)
    return {"run_id": tid, "record_sha256": _sha(traw), "archive_digest": w_dig, "total_runs": w_total,
            "sha": t_sha, "duration_seconds": _lv_run(tid, "seal-witness", trec.get("duration_seconds"))["duration_seconds"],
            "id_order_note": f"information only, never a gate: W_T {tid} sorts "
                             + ("after" if tid > wid else "before") + f" W_S {wid}",
            "closure_registry_entry_sha256": entry["sha256"],
            "probe_registry_entry_sha256": probe["registry_entry_sha256"],
            "closure_file_sha256": closure["file_sha256"],
            "closure_argv_prefixes": closure["argv_prefixes"], "closure_shas": closure["shas"],
            "runner_checkout_sha": trec["runner_checkout_sha"],
            "probe_run_id": probe["run_id"], "probe_record_sha256": probe["record_sha256"],
            "probe_archive_digest": probe["archive_digest"],
            "refused_after_closure": probe["refused"], "window_other_runs": probe["other"],
            "rehearsal_void_runs": sorted(void)}  # fmt: skip


def _lv_block(runs: list[dict[str, Any]], extras: Sequence[Mapping[str, Any]] = (),
              source: str | None = None, window_ids: Sequence[str] = (),
              **more: Any) -> dict[str, Any]:  # fmt: skip
    total = math.fsum([r["duration_seconds"] for r in runs] + [x["duration_seconds"] for x in extras])
    _need(total <= LV_CAP_S, f"the actual LV duration {total:.1f} s exceeds the {LV_CAP_S} s cap")
    return {"runs": runs, "total_seconds": total, "cap_seconds": LV_CAP_S, "within_cap": True,
            "inventory_source_run_id": source, "window_run_ids": list(window_ids),
            "extra_runs": [dict(x) for x in extras], **more}


# --- seal: recomputation from the signed partials, bound forced-path CI evidence ----------------
CI_NAME = "ci-at-S.json"
PARHIST_CI_DIR = "parhist-ci-at-S"
PARHIST_CI_FILES = ("log.txt", "meta.json", "command.txt")
PARHIST_TEST_REL = "tests/ionmc/test_v3_009_b1_par_hist.py"
CI_PR_NUMBER = 97
VAL_NAME = "val-at-S.json"
C3_FORCED_PATH_SUITE = "v3-009-c3-forced-path"
CI_WORKFLOW_NAME = "CI"
CI_REQUIRED_JOBS = frozenset({"pre-commit", "tests (0)", "tests (1)", "tests (2)", "tests", "docs"})  # ci.yml
VAL_SIGNER = "validation-manager"


def _gkey(subdir: str, name: str) -> str:
    return f"validation/generated/v3009/{subdir}/{name}"


def _first_diff(a: Any, b: Any, path: str = "") -> str | None:
    """Path of the first difference between two parsed JSON values (NaN-safe via ``_dump``)."""
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted({*a, *b}, key=str):
            if k not in a or k not in b:
                return f"{path}/{k}"
            d = _first_diff(a[k], b[k], f"{path}/{k}")
            if d is not None:
                return d
        return None
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b, strict=True)):
            d = _first_diff(x, y, f"{path}[{i}]")
            if d is not None:
                return d
        return None
    return None if _dump(a) == _dump(b) else (path or "/")


def _compare_rebuilt(label: str, rebuilt: Mapping[str, Any], committed: bytes) -> str:
    """The rebuilt record (parsed after the ``B.dumps`` round trip) must equal the committed one in
    every key; returns the sha256 of the rebuilt serialisation (``_Problem`` naming the key)."""
    text = _dump(rebuilt)
    d = _first_diff(json.loads(text), json.loads(committed), "")
    _need(d is None, f"{label}: the committed file differs from its rebuild from the signed "
                     f"partials at {d}")  # fmt: skip
    return _sha(text.encode("utf-8"))


def rebuild_unit_summary(u: Mapping[str, Any], run_id: str, generated: Path, host_records: Path,
                         rehearsal_record: Mapping[str, Any], s_sha: str) -> dict[str, Any]:  # fmt: skip
    """Finding 3: ``D.verify_host_run`` of the unit's run, the bound ``json`` + ``pkl`` of both
    shards loaded with ``D.load_partial`` (digests against the signed manifest), the exact
    ``c3_combine`` in evidence mode and ``unit_summary`` -- everything the committed summary holds
    (CONS-5 counters, ``super_batches``, estimators) recomputed from the signed artifacts."""
    nm, sub = u["unit"], GENERATED_SUBDIR["evidence"]
    files, host_sha = D.verify_host_run(run_id, generated, host_records, s_sha,
                                        expected_argv_c3({"cmd": "run", "unit": nm}))  # fmt: skip
    shards: list[tuple[dict[str, Any], str]] = []
    parts: list[tuple[dict[str, Any], Any]] = []
    for sh in (0, 1):
        jp = generated / run_id / "v3009" / sub / f"{nm}-s{sh}.json"
        _need(jp.is_file(), f"{nm}: the published shard {sh} is missing")
        _need(files.get(_gkey(sub, jp.name)) == _sha_file(jp),
              f"{nm}: shard {sh} json differs from the signed run's manifest")  # fmt: skip
        rec, part = D.load_partial(jp, files)
        _need(isinstance(rec.get("pkl"), str)
              and files.get(_gkey(sub, rec["pkl"])) == _sha_file(jp.parent / rec["pkl"]),
              f"{nm}: shard {sh} pickle differs from the signed run's manifest")  # fmt: skip
        _need(rec.get("mode") == "evidence" and rec.get("dirty") is False
              and rec.get("code_sha") == s_sha, f"{nm}: shard {sh} is not a clean evidence record at S")
        want_dig = ((rehearsal_record.get("units") or {}).get(nm) or {}).get("eff_digest")
        _need(rec.get("eff_digest") == want_dig, f"{nm}: eff_digest differs from the rehearsal's")
        parts.append((rec, part))
        shards.append((rec, files[_gkey(sub, jp.name)]))  # the bytes load_partial verified
    comb = c3_combine(parts, "evidence", run_ids={0: run_id, 1: run_id})
    row = cons5_table({nm: comb})[nm]
    return unit_summary(u, comb, shards, run_id, host_sha, row)


def rebuild_parhist_copy(case: str, arm: str, run_id: str, generated: Path, host_records: Path,
                         s_sha: str) -> dict[str, Any]:  # fmt: skip
    """The committed ``par-hist-<case>-<arm>.json`` rebuilt from the signed published record."""
    sub = GENERATED_SUBDIR["evidence"]
    argv = expected_argv_c3({"cmd": "run", "par_hist": True, "case": case, "arm": arm})
    files, host_sha = D.verify_host_run(run_id, generated, host_records, s_sha, argv)
    jp = generated / run_id / "v3009" / sub / f"par-hist-{case}-{arm}.json"
    _need(jp.is_file(), f"PAR-HIST {case}-{arm}: the published record is missing")
    raw = jp.read_bytes()  # read once: hashed and parsed
    rsha = _sha(raw)
    _need(files.get(_gkey(sub, jp.name)) == rsha,
          f"PAR-HIST {case}-{arm}: the record differs from the signed run's manifest")  # fmt: skip
    rec = json.loads(raw.decode("utf-8"))
    cp = {**rec, "schema_copy": SCHEMA_PARHIST_COPY, "bound_run_id": run_id,
          "host_record_sha256": host_sha, "published_record_sha256": rsha}  # fmt: skip
    _walk_no_source(cp)
    return cp


def rebuild_all(binding: Mapping[str, Any], reh: Mapping[str, Any], read: Callable[[str], bytes],
                generated: Path, host_records: Path, s_sha: str,
                monitor: Any = None) -> dict[str, Any]:  # fmt: skip
    """All 28 summaries and 6 PAR-HIST copies rebuilt from the signed partials and compared with
    the committed files (``read(name)``); returns the per-file rebuilt sha256 digests.  ``monitor``
    (a ``bounded_memory.Monitor``, optional; clarification 9 (e)): one progress line and budget check
    per unit and per copy."""
    run_of = {e["unit"]: e["run_id"] for e in binding["entries"]}
    units: dict[str, str] = {}
    i = 0
    for u in c3_units():
        nm = u["unit"]
        _need(nm in run_of, f"{nm}: the binding names no run")
        i += 1
        if monitor is not None:
            monitor.start_unit()
        sm = rebuild_unit_summary(u, run_of[nm], generated, host_records, reh, s_sha)
        units[nm] = _compare_rebuilt(f"summary-{nm}", sm, read(f"summary-{nm}.json"))
        del sm
        if monitor is not None:
            monitor.done(i, nm)
    par: dict[str, str] = {}
    for e in binding["parhist_entries"]:
        key = f"{e['case']}-{e['arm']}"
        i += 1
        if monitor is not None:
            monitor.start_unit()
        cp = rebuild_parhist_copy(e["case"], e["arm"], e["run_id"], generated, host_records, s_sha)
        par[key] = _compare_rebuilt(f"par-hist-{key}", cp, read(f"par-hist-{key}.json"))
        if monitor is not None:
            monitor.done(i, f"par-hist-{key}")
    return {"units": units, "par_hist": par}


def _collect_parhist_nodes() -> list[str]:
    """The forced-path node set: ``pytest --collect-only -q`` of the PAR-HIST test file at HEAD."""
    r = subprocess.run([sys.executable, "-m", "pytest", "--collect-only", "-q", "-p", "no:cacheprovider",
                        PARHIST_TEST_REL], cwd=ROOT, capture_output=True, text=True, check=False)  # fmt: skip
    nodes = sorted({ln.strip() for ln in r.stdout.splitlines() if "::test_par_hist" in ln})
    _need(r.returncode == 0 and bool(nodes), "the PAR-HIST node collection failed or is empty")
    return nodes


def ci_block(raw: bytes, s_sha: str) -> dict[str, Any]:
    """Validate the verbatim ``inspect_task_ci`` JSON for S (``_Problem``) and return the block.
    Besides head_sha == S: every workflow run is at S and completed / success, and the runs named
    ``CI_WORKFLOW_NAME`` carry EXACTLY the job set ``CI_REQUIRED_JOBS`` (each once), all success."""
    try:
        doc = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, ValueError) as exc:
        raise _Problem(f"the CI json does not parse: {exc}") from exc
    _need(isinstance(doc, dict), "the CI json is not an object")
    _need(doc.get("head_sha") == s_sha, "the CI json head_sha is not S")
    _need(doc.get("pr_number") == CI_PR_NUMBER, f"the CI json pr_number is not {CI_PR_NUMBER}")
    runs = doc.get("workflow_runs")
    _need(isinstance(runs, list) and bool(runs), "the CI json has no workflow runs")
    jobs: dict[str, str] = {}
    ci_jobs: list[str] = []
    run_ids: list[Any] = []
    for r in runs:
        _need(isinstance(r, dict) and r.get("head_sha") == s_sha,
              "a CI workflow run is not at S")  # fmt: skip
        _need(r.get("status") == "completed" and r.get("conclusion") == "success",
              f"CI run {r.get('id')} is not completed / success")  # fmt: skip
        rj = r.get("jobs")
        _need(isinstance(rj, list) and bool(rj), f"CI run {r.get('id')} lists no jobs")
        for j in rj:
            _need(isinstance(j, dict) and j.get("conclusion") == "success",
                  f"CI job {j.get('name') if isinstance(j, dict) else j!r} is not success")  # fmt: skip
            jobs[f"{r.get('id')}/{j.get('name')}"] = "success"
            if r.get("name") == CI_WORKFLOW_NAME:
                ci_jobs.append(str(j.get("name")))
        if r.get("name") == CI_WORKFLOW_NAME:
            run_ids.append(r.get("id"))
    _need(bool(run_ids), f"the CI json has no workflow named {CI_WORKFLOW_NAME!r}")
    _need(sorted(ci_jobs) == sorted(CI_REQUIRED_JOBS),
          f"the {CI_WORKFLOW_NAME} jobs {sorted(ci_jobs)} are not exactly {sorted(CI_REQUIRED_JOBS)}")  # fmt: skip
    return {"run_id": runs[0].get("id"), "html_url": runs[0].get("html_url"), "head_sha": s_sha,
            "run_ids": run_ids, "jobs": jobs, "file_sha256": _sha(raw)}  # fmt: skip


def parhist_block(logdir_name: str, log_raw: bytes, meta_raw: bytes, s_sha: str,
                  nodes: Sequence[str], cmd_raw: bytes = b"") -> dict[str, Any]:  # fmt: skip
    """Validate the logged local ``-rA`` run of the PAR-HIST test file at S (``_Problem``): the
    command names ``pytest``, the test file and ``-rA``; meta commit == S, clean, exit 0; every
    collected node PASSED; the final summary reports ``<N> passed`` with N == len(nodes) and no
    failed / error."""
    toks = cmd_raw.decode("utf-8", "replace").split()
    for need in ("pytest", PARHIST_TEST_REL, "-rA"):
        _need(need in toks, f"the PAR-HIST command.txt lacks the token {need!r}")
    try:
        meta = json.loads(meta_raw.decode("utf-8"))
    except (UnicodeDecodeError, ValueError) as exc:
        raise _Problem(f"the PAR-HIST log meta.json does not parse: {exc}") from exc
    _need(isinstance(meta, dict) and meta.get("commit") == s_sha,
          "the PAR-HIST log was not run at S (meta commit)")  # fmt: skip
    _need(meta.get("git_status") == "", "the PAR-HIST log was run on a dirty tree")
    _need(meta.get("exit_code") == 0, "the PAR-HIST log exit_code is not 0")
    _need(bool(nodes), "the required PAR-HIST node set is empty")
    lines = [ln.strip() for ln in log_raw.decode("utf-8", "replace").splitlines()]
    for n in nodes:
        pat = re.compile(rf"(PASSED {re.escape(n)}|{re.escape(n)} PASSED(\s+\[\s*\d+%\])?)")
        bad = re.compile(rf"((SKIPPED|FAILED|ERROR|XFAIL|XPASS)\b.*{re.escape(n)}|{re.escape(n)} "
                         r"(SKIPPED|FAILED|ERROR|XFAIL|XPASS))")  # fmt: skip
        _need(not any(bad.match(ln) for ln in lines), f"required node {n} is not PASSED")
        _need(any(pat.fullmatch(ln) for ln in lines), f"required node {n} has no PASSED line")
    summ = [ln for ln in lines if re.search(r"\b\d+ passed\b", ln) and re.search(r" in [\d.]+s", ln)]
    _need(bool(summ), "the PAR-HIST log has no final summary line")
    last = summ[-1]
    _need(not re.search(r"\b(failed|errors?)\b", last, re.IGNORECASE),
          "the PAR-HIST summary line reports a failure / error")  # fmt: skip
    npass = int(re.search(r"\b(\d+) passed\b", last).group(1))  # type: ignore[union-attr]
    _need(npass == len(nodes), f"the PAR-HIST summary reports {npass} passed, not {len(nodes)}")
    return {"logdir_name": logdir_name, "commit": s_sha, "nodes": list(nodes),
            "n_nodes": len(nodes), "log_sha256": _sha(log_raw), "meta_sha256": _sha(meta_raw),
            "command_sha256": _sha(cmd_raw)}  # fmt: skip


def _val_pick(doc: Any) -> dict[str, Any]:
    """The one forced-path validation record of a saved ``record_local_validation`` /
    ``inspect_local_validation`` output (the record itself, ``{"validation": rec}`` or
    ``{"records": [rec, ...]}``)."""
    cands: list[Any]
    if isinstance(doc, dict) and isinstance(doc.get("records"), list):
        cands = doc["records"]
    elif isinstance(doc, dict) and isinstance(doc.get("validation"), dict):
        cands = [doc["validation"]]
    else:
        cands = [doc]
    sel = [r for r in cands if isinstance(r, dict) and r.get("suite") == C3_FORCED_PATH_SUITE]
    _need(len(sel) == 1, f"the validation json has {len(sel)} records of suite {C3_FORCED_PATH_SUITE!r} "
                         "(exactly one is required)")  # fmt: skip
    return dict(sel[0])


def val_block(raw: bytes, s_sha: str, ci_raw: bytes, logdir_name: str, log_raw: bytes, meta_raw: bytes,
              cmd_raw: bytes, nodes: Sequence[str]) -> dict[str, Any]:  # fmt: skip
    """Verify the signed ``validation-manager`` record of the forced-path evidence (``_Problem``):
    attestation against the pinned trust map, identity (task, S, passed, suite) and the details that
    bind it to the supplied CI json and PAR-HIST log directory (digests, run ids, node ids)."""
    try:
        rec = _val_pick(json.loads(raw.decode("utf-8")))
    except (UnicodeDecodeError, ValueError) as exc:
        raise _Problem(f"the validation record does not parse: {exc}") from exc
    try:
        D._host_modules()[0].verify_record(rec, D.pinned_trust(), VAL_SIGNER)
    except SystemExit:
        raise
    except Exception as exc:  # noqa: BLE001  (AttestationError and subclasses)
        raise _Problem(f"the forced-path validation record is not validly signed: {exc}") from exc
    _need(rec.get("task_id") == "V3-009" and rec.get("git_sha") == s_sha
          and rec.get("status") == "passed" and rec.get("suite") == C3_FORCED_PATH_SUITE,
          "the validation record is not a passed V3-009 forced-path record at S")  # fmt: skip
    det = rec.get("details")
    _need(isinstance(det, dict), "the validation record has no details")
    assert isinstance(det, dict)
    ci_ids = ci_block(ci_raw, s_sha)["run_ids"]
    want = {"ci_json_sha256": _sha(ci_raw), "ci_head_sha": s_sha, "ci_run_ids": ci_ids,
            "parhist_logdir": logdir_name, "parhist_log_sha256": _sha(log_raw),
            "parhist_meta_sha256": _sha(meta_raw), "parhist_command_sha256": _sha(cmd_raw),
            "parhist_nodes": sorted(nodes)}  # fmt: skip
    for k, v in want.items():
        _need(det.get(k) == v, f"the validation record details {k} differ from the supplied evidence")
    _need(isinstance(det.get("ci_run_ids"), list) and bool(det["ci_run_ids"]), "ci_run_ids is empty")
    att = rec["attestation"]
    return {"validation_id": rec.get("validation_id"), "key_id": att.get("key_id"),
            "suite": C3_FORCED_PATH_SUITE, "git_sha": s_sha, "sha256": _sha(raw)}  # fmt: skip


def forced_path_inputs(ci_json: Path | None, parhist_log: Path | None, s_sha: str,
                       val_json: Path | None = None
                       ) -> tuple[dict[str, bytes], dict[str, Any], dict[str, Any], dict[str, Any]]:  # fmt: skip
    """Read once and validate the three REQUIRED inputs of ``seal``: returns the files to copy
    (relative to ``C3_REL``) and the three manifest blocks (``_Problem`` on any failure).  The
    verified validation record is stored (canonical JSON) as ``val-at-S.json``."""
    _need(ci_json is not None and ci_json.is_file(), "seal needs --ci-json <inspect_task_ci output file>")
    _need(parhist_log is not None and parhist_log.is_dir(),
          "seal needs --parhist-log <logged -rA run directory of the PAR-HIST tests>")  # fmt: skip
    _need(val_json is not None and val_json.is_file(),
          "seal needs --val-json <saved record_local_validation / inspect_local_validation output>")  # fmt: skip
    assert ci_json is not None and parhist_log is not None and val_json is not None
    raw = ci_json.read_bytes()
    pfiles = {}
    for nm in PARHIST_CI_FILES:
        _need((parhist_log / nm).is_file(), f"the PAR-HIST log directory lacks {nm}")
        pfiles[nm] = (parhist_log / nm).read_bytes()
    try:
        rec = _val_pick(json.loads(val_json.read_bytes().decode("utf-8")))
    except (UnicodeDecodeError, ValueError) as exc:
        raise _Problem(f"the validation json does not parse: {exc}") from exc
    files = {CI_NAME: raw, VAL_NAME: (json.dumps(rec, indent=1, sort_keys=True) + "\n").encode("utf-8"),
             **{f"{PARHIST_CI_DIR}/{nm}": b for nm, b in pfiles.items()}}
    blocks = _forced_blocks(lambda rel: files[rel], s_sha, parhist_log.name)
    return files, blocks[0], blocks[1], blocks[2]


def _forced_names() -> list[str]:
    return [CI_NAME, VAL_NAME, *(f"{PARHIST_CI_DIR}/{n}" for n in PARHIST_CI_FILES)]


def _forced_blocks(read: Callable[[str], bytes], s_sha: str, logdir_name: str
                   ) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:  # fmt: skip
    nodes = _collect_parhist_nodes()
    ci = ci_block(read(CI_NAME), s_sha)
    lg, mt, cm = (read(f"{PARHIST_CI_DIR}/{n}") for n in PARHIST_CI_FILES)
    ph = parhist_block(logdir_name, lg, mt, s_sha, nodes, cm)
    val = val_block(read(VAL_NAME), s_sha, read(CI_NAME), logdir_name, lg, mt, cm, nodes)
    return ci, ph, val


def build_manifest(t_sha: str, s_sha: str, c3dir_rel: str = C3_REL, *, rebuilt: Mapping[str, Any],
                   ci: Mapping[str, Any], parhist: Mapping[str, Any],
                   validation: Mapping[str, Any], seal_sha: str, host_records: Path | None = None,
                   generated: Path | None = None) -> dict[str, Any]:  # fmt: skip
    """The seal manifest of memo section 3, read from the blobs at ``T`` (raises ``_Problem``);
    ``rebuilt`` the per-file digests of ``rebuild_all`` (finding 3), ``ci`` / ``parhist`` the two
    validated forced-path blocks (finding 4).  ``seal_sha`` is P2 (clarification 10): the commit the
    seal runs at (``t_sha`` itself when P2 = T); the records are read at ``t_sha``, the plan and the
    script at ``seal_sha``."""
    show = lambda rel: _show(t_sha, f"{c3dir_rel}/{rel}")  # noqa: E731
    ledger_raw, bind_raw, reh_raw = show(LEDGER_NAME), show(BINDING_NAME), show(REHEARSAL_NAME)
    hrec_raw = show(REHEARSAL_HOST_RECORD_NAME)
    ph_raw = show(PARHIST_LEDGER_NAME)
    binding = json.loads(bind_raw)
    reh = json.loads(reh_raw)
    ledger = json.loads(ledger_raw)
    p_sha = _post_of(t_sha)  # clarification 9: T has exactly one parent, the postprocessing commit P
    plan_s, plan_p, plan_t = _show(s_sha, PLAN_REL), _show(p_sha, PLAN_REL), _show(t_sha, PLAN_REL)
    plan_p2 = _show(seal_sha, PLAN_REL)
    lines = _hold_lines(plan_p2.decode("utf-8"))
    _need(len(lines) == 1, f"{len(lines)} hold-marker lines in the plan")
    units: dict[str, Any] = {}
    npz: dict[str, set[Any]] = {"M_B": set(), "M_K": set()}
    for u in c3_units():
        nm = u["unit"]
        raw = show(f"summary-{nm}.json")
        sm = json.loads(raw)
        ents = {e["shard"]: e for e in binding["entries"] if e["unit"] == nm}
        _need(sorted(ents) == [0, 1], f"{nm}: the binding does not hold both shards")
        ent: dict[str, Any] = {
            "row": u["row"], "arm": u["arm"], "model": u["model"], "ledger_model": sm["ledger_model"],
            "case": u["case"], "control": u["control"], "seeds": sm["seeds"], "n": sm["n"],
            "shards": 2, "batches": sm["batches"], "eff_digest": sm["eff_digest"],
            "table_id": sm["table_id"], "npz_sha256": sm["npz_sha256"], "run_id": sm["run_id"],
            "host_record_sha256": sm["host_record_sha256"],
            "published": [{"shard": s["shard"], "json": f"{nm}-s{s['shard']}.json",
                           "json_sha256": s["json_sha256"], "pkl": s["pkl"],
                           "pkl_sha256": s["pkl_sha256"], "content_sha256": s["content_sha256"]}
                          for s in sm["shards"]],
            "summary": f"{c3dir_rel}/summary-{nm}.json", "summary_sha256": _sha(raw),
            "summary_rebuilt_sha256": rebuilt["units"][nm],
            "cons5_within_bounds": sm["cons5"]["within_bounds"]}  # fmt: skip
        if "ion_candidate" in sm:
            ent["ion_candidate"] = sm["ion_candidate"]
        if sm["table_id"] is not None:
            npz[u["model"]].add(sm["npz_sha256"])
        units[nm] = ent
    par = []
    for e in binding["parhist_entries"]:
        raw = show(f"par-hist-{e['case']}-{e['arm']}.json")
        cp = json.loads(raw)
        par.append({"case": e["case"], "arm": e["arm"], "seed": e["seed"], "run_id": e["run_id"],
                    "host_record_sha256": e["host_record_sha256"],
                    "record_sha256": e["record_sha256"], "copy_sha256": _sha(raw),
                    "copy_rebuilt_sha256": rebuilt["par_hist"][f"{e['case']}-{e['arm']}"],
                    "verdict": cp["verdict"]})  # fmt: skip
    par.sort(key=lambda r: (PARHIST_CASES.index(r["case"]), r["arm"]))
    b1r = {n: _sha(_show(t_sha, f"{B1_REL}/{n}")) for n in _b1r_names(t_sha)}
    _need(bool(b1r), "no b1 attempt-2 record is committed")
    topas = {**ledger["topas"], "no_topas_bundles": True, "no_topas_records": True}
    lv = lv_accounting(binding, reh, json.loads(hrec_raw), host_records, t_sha)
    why2, changed, added = (None, [], []) if seal_sha == t_sha else _seal_defs_problem(
        _show(t_sha, SELF_REL), _show(seal_sha, SELF_REL))  # fmt: skip
    _need(why2 is None, f"T -> P2: {why2}")
    _need(len(npz["M_B"]) == 1 and len(npz["M_K"]) == 1, "the npz sha256 of a table is not unique")
    return {
        "schema": SCHEMA_SEAL, "evidence_sha": s_sha, "bind_sha": t_sha,
        "postprocessing_sha": p_sha, "postprocessing_script_sha256": _sha(_show(p_sha, SELF_REL)),
        "postprocessing_rule": POSTPROC_RULE,
        "seal_sha": seal_sha, "seal_script_sha256": _sha(_show(seal_sha, SELF_REL)),
        "seal_rule": POSTPROC2_RULE, "seal_changed_defs": changed, "seal_added_defs": added,
        "rehearsal_sha": reh["code_sha"], "src_ionmc_tree": C3_SRC_TREE, "plan_rel": PLAN_REL,
        "plan_sha256_at_S": _sha(plan_s), "plan_sha256_at_P": _sha(plan_p), "plan_sha256_at_T": _sha(plan_t),
        "plan_sha256_at_P2": _sha(plan_p2),
        "a13_rule_text_sha256": _a13_of(plan_p2), "a13_rule_text_sha256_at_S": _a13_of(plan_s),
        "hold_marker_line": lines[0], "hold_marker_line_sha256": _sha(lines[0].encode("utf-8")),
        **{k: binding.get(k) for k in HOLD_KEYS},
        "lv_accounting": lv,
        "seal_witness": seal_witness(binding, reh, host_records, t_sha, generated=generated),
        "rehearsal_stage": rehearsal_stage_block(
            reh, host_records if host_records is not None else D.host_records_dir(), _binding_run_ids(binding),
            host_sha=_binding_host_shas(binding)),
        "tables": {"baseline": {"table_id": DEFAULT_TABLE_ID, "npz_sha256": next(iter(npz["M_B"]))},
                   "candidate": {"table_id": CANDIDATE_TABLE_ID, "npz_sha256": next(iter(npz["M_K"]))}},
        "ledger_sha256": _sha(ledger_raw),
        "files_sha256": {LEDGER_NAME: _sha(ledger_raw), PRED_NAME: _sha(show(PRED_NAME)),
                         REHEARSAL_NAME: _sha(reh_raw), BINDING_NAME: _sha(bind_raw),
                         REHEARSAL_HOST_RECORD_NAME: _sha(hrec_raw),
                         PARHIST_LEDGER_NAME: _sha(ph_raw)},
        "rehearsal_run_id": reh["run_id"], "rehearsal_host_record_sha256": reh["host_record_sha256"],
        "units": units, "par_hist": par, "summaries_rebuilt": True,
        "ci_forced_path": dict(ci), "parhist_forced_path": dict(parhist),
        "forced_path_validation": dict(validation), "finality_disclosure": FINALITY_DISCLOSURE, "h1_caveat": H1_CAVEAT,
        "b1r_attempt2_records": b1r, "topas": topas, "labels": list(LABELS),
        "k1_status": K1_STATUS, "domain_disclosure": DOMAIN_DISCLOSURE,
        "seen_adjacent": {"label": SEEN_ADJACENT, "cases": {"O 350 MeV/u": ["TD-FULL-N", "DIST", "LAT-FRAG"],
                                                           "He 200 MeV/u": ["TD-FULL-N"]}},
        "item10_reading": ITEM10_READING, "allowed_diff_rule": ALLOWED_DIFF_RULE,
        "not_a_clinical_claim": True, "footer": FOOTER,
    }  # fmt: skip


PRECOMMIT_REL = ".pre-commit-config.yaml"
# A-13 clarification 11 (b): the two whole-line substitutions of the P3 -> U configuration change
# (literals only; eight leading spaces; single backslashes in the file).
PRECOMMIT_U_SUBST: tuple[tuple[bytes, bytes], ...] = (
    (b"        exclude: ^experiment/prompts/prepare-v2\\.md$",
     b"        exclude: ^(?:experiment/prompts/prepare-v2\\.md$|validation/results/nuclear/v3-009/c3/parhist-ci-at-S/)"),
    (b"        exclude: ^(?:\\.claude/(?:agents|hooks)/|\\.claude/settings\\.json$|\\.mcp\\.json$)",
     b"        exclude: ^(?:\\.claude/(?:agents|hooks)/|\\.claude/settings\\.json$|\\.mcp\\.json$"
     b"|validation/results/nuclear/v3-009/c3/parhist-ci-at-S/)"),
)  # fmt: skip


def _precommit_u_problem(p3: str, u: str, diff: list[tuple[str, str]]) -> str | None:
    """Clarification 11 (b): the `.pre-commit-config.yaml` entry rule of P3 -> U; None when it holds."""
    entries = [e for e in diff if e[1] == PRECOMMIT_REL]
    if _git_raw("cat-file", "-e", f"{p3}:{PRECOMMIT_REL}").returncode != 0:
        return None if not entries else f"P3 -> U: {PRECOMMIT_REL} is absent at P3 and U may carry no entry for it"
    old = _git_raw("show", f"{p3}:{PRECOMMIT_REL}").stdout
    lines = old.split(b"\n")
    if not all(lines.count(a) == 1 for a, _ in PRECOMMIT_U_SUBST):
        return None if not entries else f"P3 -> U: {PRECOMMIT_REL} lacks the two target lines once each, so no entry is allowed"
    if entries != [("M", PRECOMMIT_REL)]:
        return f"P3 -> U: {PRECOMMIT_REL} must have exactly one M entry, got {entries}"
    want = [dict(PRECOMMIT_U_SUBST).get(ln, ln) for ln in lines]
    new = _git_raw("show", f"{u}:{PRECOMMIT_REL}").stdout
    if new != b"\n".join(want):
        return f"P3 -> U: {PRECOMMIT_REL} at U is not P3's blob with exactly the two whole-line substitutions"
    return None


def _seal_check(m: Mapping[str, Any], head: str, generated: Path | None,
                host_records: Path | None, verify_runs: bool,
                pending: Mapping[str, bytes] | None = None, monitor: Any = None) -> None:  # fmt: skip
    _need(m.get("schema") == SCHEMA_SEAL, "the manifest schema differs")
    _need("source" not in _walk_keys(m), "the manifest carries a `source` key")
    _need(m.get("footer") == FOOTER and m.get("not_a_clinical_claim") is True, "footer missing")
    s_sha, t_sha, r_sha = m["evidence_sha"], m["bind_sha"], m["rehearsal_sha"]
    p2 = m["seal_sha"]  # clarification 10: the commit the seal ran at (P2; T itself when P2 = T)
    for nm, v in (("evidence_sha", s_sha), ("bind_sha", t_sha), ("rehearsal_sha", r_sha),
                  ("seal_sha", p2)):  # fmt: skip
        _need(isinstance(v, str) and bool(_HEX40.fullmatch(v)), f"{nm} is not a 40-hex commit")
    head_rev = _rev(head)
    _need(_bind_commit_of(head_rev) == t_sha, "bind_sha is not the commit that adds the seed binding")
    mrel = f"{C3_REL}/{SEAL_MANIFEST_NAME}"
    p_sha = _post_of(t_sha)  # exactly one parent (clarification 9 (b)); a merge is refused
    _need(isinstance(m.get("postprocessing_sha"), str) and _HEX40.fullmatch(m["postprocessing_sha"]) is not None
          and m["postprocessing_sha"] == p_sha, "postprocessing_sha is not T's single parent")  # fmt: skip
    _need(m.get("postprocessing_script_sha256") == _sha(_show(p_sha, SELF_REL)),
          "postprocessing_script_sha256 differs from the script at P")  # fmt: skip
    _need(m.get("postprocessing_rule") == POSTPROC_RULE, "the postprocessing rule text differs")
    _need(_is_ancestor(s_sha, p_sha) and _is_ancestor(p_sha, t_sha) and p_sha != t_sha
          and s_sha != t_sha, "S is not an ancestor of (or equal to) P, or P is not a proper ancestor of T")  # fmt: skip
    _need(_is_ancestor(r_sha, s_sha), "R is not an ancestor of S")
    _need(m.get("seal_script_sha256") == _sha(_show(p2, SELF_REL)),
          "seal_script_sha256 differs from the script at P2")  # fmt: skip
    _need(m.get("seal_rule") == POSTPROC2_RULE, "the T -> P2 rule text differs")
    why2 = _seal_diff_problem(t_sha, p2)
    _need(why2 is None, f"T -> P2: {why2}")
    _need(_is_ancestor(t_sha, p2) and _is_ancestor(p2, head_rev), "P2 is not between T and HEAD")
    if p2 == t_sha:
        want_defs: tuple[list[str], list[str]] = ([], [])
    else:
        _, want_ch, want_ad = _seal_defs_problem(_show(t_sha, SELF_REL), _show(p2, SELF_REL))
        want_defs = (want_ch, want_ad)
    _need((m.get("seal_changed_defs"), m.get("seal_added_defs")) == want_defs,
          "seal_changed_defs / seal_added_defs differ from the recomputed definition diff")  # fmt: skip
    if head_rev != p2:  # P2 -> U adds only the manifest
        parents = _git_raw("rev-list", "--parents", "-n", "1", head_rev).stdout.decode().split()
        _need(parents[1:] == [p2], f"U must be a single commit whose sole parent is P3 ({p2[:12]}); "
                                   f"HEAD {head_rev[:12]} has parents {[x[:12] for x in parents[1:]]}")  # fmt: skip
        diff = sorted(_diff_status(p2, head_rev))
        want_u = sorted(("A", p) for p in (mrel, *(f"{C3_REL}/{n}" for n in _forced_names())))
        why_c = _precommit_u_problem(p2, head_rev, diff)
        _need(why_c is None, str(why_c))
        diff = [e for e in diff if e[1] != PRECOMMIT_REL]
        _need(diff == want_u, "P2 -> U is not exactly the addition of the manifest and its forced-path "
                              f"evidence files: {diff[:6]}")  # fmt: skip
        _need(json.loads(_show(head_rev, mrel)) == dict(m), "the committed manifest differs")
    why_p = _postproc_diff_problem(s_sha, p_sha)
    _need(why_p is None, f"S -> P: {why_p}")
    _diff_rule_problem(p_sha, t_sha)
    _need(_rev(f"{s_sha}:src/ionmc") == C3_SRC_TREE == m["src_ionmc_tree"],
          "HEAD:src/ionmc at S is not the frozen C3_SRC_TREE")  # fmt: skip
    # plan, a13, hold marker
    plan_s, plan_p, plan_t, plan_p2, plan_h = (
        _show(r, PLAN_REL) for r in (s_sha, p_sha, t_sha, p2, head_rev))  # fmt: skip
    _need(_sha(plan_s) == m["plan_sha256_at_S"]
          == json.loads(_show(head_rev, f"{C3_REL}/{BINDING_NAME}")).get("plan_sha256"),
          "the plan blob at S differs from the manifest or the binding")  # fmt: skip
    _need(_sha(plan_p) == _sha(plan_t) == m["plan_sha256_at_P"] == m["plan_sha256_at_T"],
          "the plan blob differs between P, T or the manifest")  # fmt: skip
    _need(_sha(plan_p2) == _sha(plan_h) == m["plan_sha256_at_P2"],
          "the plan blob differs between P2, HEAD or the manifest")  # fmt: skip
    for what, pb in (("S", plan_s), ("P", plan_p), ("T", plan_t), ("P2", plan_p2), ("HEAD", plan_h)):
        _need(_a13_of(pb) == A13_HASH_EXPECTED == m["a13_rule_text_sha256"]
              == m["a13_rule_text_sha256_at_S"], f"the a13 hash at {what} differs")  # fmt: skip
    text = plan_h.decode("utf-8")
    lines = _hold_lines(text)
    _need(_hold_lines(plan_s.decode("utf-8")) == lines, "the hold-marker line at S differs from HEAD's")
    _need(len(lines) == 1 and lines[0] == m["hold_marker_line"]
          and _sha(lines[0].encode("utf-8")) == m["hold_marker_line_sha256"],
          "the hold-marker line differs from the manifest's")  # fmt: skip
    why, hinfo = hold_evaluate(text, datetime.now(UTC), blob=lambda rel: head_blob(rel, head_rev))
    _need(why is None, f"the hold of item (13) is not cleared: {why}")
    _need(tuple(m.get(k) for k in HOLD_KEYS) == tuple(hinfo[k] for k in HOLD_KEYS),
          "the manifest's hold outcome differs from the committed intervention resolution")  # fmt: skip
    # tracked records at HEAD
    blob = lambda name: _show(head_rev, f"{C3_REL}/{name}")  # noqa: E731
    fs = m["files_sha256"]
    for name in (LEDGER_NAME, PRED_NAME, REHEARSAL_NAME, REHEARSAL_HOST_RECORD_NAME, BINDING_NAME,
                 PARHIST_LEDGER_NAME):  # fmt: skip
        _need(_sha(blob(name)) == fs.get(name), f"sha256 of {name} at HEAD differs from the manifest")
    _need(fs[LEDGER_NAME] == m["ledger_sha256"] == C3_LEDGER_SHA256, "the ledger sha256 differs")
    ledger, binding = json.loads(blob(LEDGER_NAME)), json.loads(blob(BINDING_NAME))
    ph_doc, reh = json.loads(blob(PARHIST_LEDGER_NAME)), json.loads(blob(REHEARSAL_NAME))
    why = binding_validate_c3(ledger, binding, ph_doc)
    _need(why is None, f"the seed binding is not valid: {why}")
    _need(binding["code_sha"] == s_sha and reh["verdict"] == "PASS" and reh["code_sha"] == r_sha,
          "binding / rehearsal record disagree with S / R / PASS")  # fmt: skip
    _need(reh["hold_marker_line_sha256"] == m["hold_marker_line_sha256"], "marker differs from R's")
    _need(tuple(reh.get(k) for k in HOLD_KEYS) == tuple(binding.get(k) for k in HOLD_KEYS)
          == tuple(hinfo[k] for k in HOLD_KEYS),
          "the hold outcome differs between the rehearsal record, the binding and the live marker")  # fmt: skip
    # actual LV duration against the 16 h cap, recomputed from the binding and the rehearsal records
    lv = m.get("lv_accounting")
    hrdir = host_records if host_records is not None else D.host_records_dir()
    want_lv = lv_accounting(binding, reh, json.loads(blob(REHEARSAL_HOST_RECORD_NAME)), hrdir, t_sha)
    _need("seal_witness" in m, "the manifest carries no seal_witness (the witness run at T is required)")
    _need(m["seal_witness"] == seal_witness(binding, reh, hrdir, t_sha, head_rev, generated=generated),
          "the manifest's seal_witness differs from the recomputed witness run at T")  # fmt: skip
    _need(isinstance(lv, dict) and lv.get("within_cap") is True and lv.get("cap_seconds") == LV_CAP_S
          and lv.get("total_seconds") == want_lv["total_seconds"]
          and sorted(lv.get("runs", []), key=lambda r: r["run_id"])
          == sorted(want_lv["runs"], key=lambda r: r["run_id"])
          and all(lv.get(k) == want_lv[k] for k in ("inventory_source_run_id", "window_run_ids", "extra_runs",
                                   "inventory_total_runs", "classified", "pre_rehearsal_other_runs",
                                   "terminal_witness")),
          "the manifest's lv_accounting differs from the recomputed actual LV duration")  # fmt: skip
    # every evidence host job saw the genuine staged rehearsal artifacts
    _need(m.get("rehearsal_stage") == rehearsal_stage_block(
        reh, host_records if host_records is not None else D.host_records_dir(), _binding_run_ids(binding),
        host_sha=_binding_host_shas(binding)),
        "the manifest's rehearsal_stage differs from the recomputed input-manifest proof")  # fmt: skip
    # per unit
    _need(set(m["units"]) == {u["unit"] for u in c3_units()}, "the manifest units are not the 28")
    by_unit = {(e["unit"], e["shard"]): e for e in binding["entries"]}
    tabs = {"M_B": DEFAULT_TABLE_ID, "M_K": CANDIDATE_TABLE_ID}
    for u in c3_units():
        nm, ent = u["unit"], m["units"][u["unit"]]
        raw = blob(f"summary-{nm}.json")
        sm = json.loads(raw)
        _need(_sha(raw) == ent["summary_sha256"], f"{nm}: summary sha256 differs")
        _need("source" not in _walk_keys(sm) and sm.get("footer") == FOOTER, f"{nm}: summary T14")
        cons = sm["cons5"]
        _need(cons["within_bounds"] is not False and not cons["violations"], f"{nm}: CONS-5 violated")
        _need(cons["nuclear_off"] == (u["control"] == "nuclear-off"), f"{nm}: nuclear-off flag")
        for key in ("run_id", "host_record_sha256", "eff_digest", "seeds", "n", "batches", "table_id",
                    "npz_sha256"):
            _need(sm.get(key) == ent.get(key), f"{nm}: {key} differs between summary and manifest")
        _need((sm["row"], sm["case"], sm["control"], sm["model"], sm["arm"])
              == (u["row"], u["case"], u["control"], u["model"], u["arm"]), f"{nm}: plan fields")
        want_tab = None if u["control"] == "nuclear-off" else tabs[u["model"]]
        _need(sm["table_id"] == want_tab, f"{nm}: table id is not the arm's")
        _need(sm["code_sha"] == s_sha and sm["src_ionmc_tree"] == C3_SRC_TREE, f"{nm}: S / tree")
        want_dig = ((reh.get("units") or {}).get(nm) or {}).get("eff_digest")
        _need(sm["eff_digest"] == want_dig, f"{nm}: eff_digest differs from the rehearsal's")
        for sh in (0, 1):
            b = by_unit[(nm, sh)]
            s = sm["shards"][sh]
            _need(b["run_id"] == sm["run_id"] and b["host_record_sha256"] == sm["host_record_sha256"]
                  and b["record_sha256"] == s["json_sha256"] and b["seed"] == sm["seeds"][sh],
                  f"{nm}: shard {sh} differs between summary and binding")  # fmt: skip
        _need(ent["published"] == [{"shard": s["shard"], "json": f"{nm}-s{s['shard']}.json",
                                    "json_sha256": s["json_sha256"], "pkl": s["pkl"],
                                    "pkl_sha256": s["pkl_sha256"],
                                    "content_sha256": s["content_sha256"]} for s in sm["shards"]],
              f"{nm}: the published digests differ")  # fmt: skip
        _need(ent.get("ion_candidate") == sm.get("ion_candidate"), f"{nm}: candidate block differs")
    for name, key in (("baseline", DEFAULT_TABLE_ID), ("candidate", CANDIDATE_TABLE_ID)):
        _need(m["tables"][name]["table_id"] == key, f"the {name} table id differs")
    # PAR-HIST
    _need(len(m["par_hist"]) == N_PARHIST, "the manifest does not list six PAR-HIST records")
    bound_ph = {(e["case"], e["arm"]): e for e in binding["parhist_entries"]}
    for e in m["par_hist"]:
        raw = blob(f"par-hist-{e['case']}-{e['arm']}.json")
        cp = json.loads(raw)
        b = bound_ph[(e["case"], e["arm"])]
        _need(_sha(raw) == e["copy_sha256"], f"par-hist-{e['case']}-{e['arm']}: copy sha256 differs")
        _need(e["verdict"] == cp.get("verdict") == "PASS", "a PAR-HIST verdict is not PASS (item (15))")
        _need(cp.get("bound_run_id") == e["run_id"] == b["run_id"]
              and e["host_record_sha256"] == b["host_record_sha256"] == cp.get("host_record_sha256")
              and e["record_sha256"] == b["record_sha256"] == cp.get("published_record_sha256")
              and cp.get("code_sha") == s_sha and "source" not in _walk_keys(cp),
              f"par-hist-{e['case']}-{e['arm']}: the copy differs from the binding")  # fmt: skip
    # B1-R attempt-2 records, TOPAS, labels
    names = _b1r_names(head_rev)
    _need(sorted(m["b1r_attempt2_records"]) == names and bool(names), "b1 attempt-2 file set differs")
    for n, sha in m["b1r_attempt2_records"].items():
        _need(_sha(_show(head_rev, f"{B1_REL}/{n}")) == sha, f"b1 record {n} differs")
    tp = m["topas"]
    _need(tp.get("no_topas_bundles") is True and tp.get("no_topas_records") is True,
          "the TOPAS assertion flags are not set")  # fmt: skip
    _need({k: v for k, v in tp.items() if not k.startswith("no_topas")} == ledger["topas"],
          "the TOPAS block differs from the ledger's")  # fmt: skip
    _topas_problem(head_rev)
    _need(m["labels"] == LABELS and m["k1_status"] == K1_STATUS
          and m["domain_disclosure"] == DOMAIN_DISCLOSURE and m["item10_reading"] == ITEM10_READING
          and m["allowed_diff_rule"] == ALLOWED_DIFF_RULE
          and m.get("finality_disclosure") == FINALITY_DISCLOSURE
          and m.get("h1_caveat") == H1_CAVEAT, "labels / disclosures differ")  # fmt: skip
    # the bound exact-SHA forced-path evidence (clarification 3 (e), 4 (g)): copied files re-validated
    _need("ci_forced_path_run_id" not in m and m.get("summaries_rebuilt") is True,
          "the manifest is not the schema with rebuilt summaries and bound CI evidence")  # fmt: skip
    extra = dict(pending or {})

    def forced(rel: str) -> bytes:
        return extra[rel] if rel in extra else _show(head_rev, f"{C3_REL}/{rel}")

    ci_m, ph_m = m.get("ci_forced_path"), m.get("parhist_forced_path")
    _need(isinstance(ci_m, dict) and isinstance(ph_m, dict), "a forced-path evidence block is missing")
    want_ci, want_ph, want_val = _forced_blocks(forced, s_sha, str((ph_m or {}).get("logdir_name")))
    _need(m.get("forced_path_validation") == want_val,
          "the manifest's forced_path_validation differs from the copied, re-verified signed record")  # fmt: skip
    _need(ci_m == want_ci, "the manifest's ci_forced_path differs from the copied CI evidence")
    _need(ph_m == want_ph, "the manifest's parhist_forced_path differs from the copied PAR-HIST log")
    if not verify_runs:
        return
    gen = generated if generated is not None else D.generated_dir()
    hrs = host_records if host_records is not None else D.host_records_dir()
    sub = GENERATED_SUBDIR["evidence"]

    def pkey(subdir: str, name: str) -> str:
        return f"validation/generated/v3009/{subdir}/{name}"

    for nm, ent in m["units"].items():
        files, hsha = D.verify_host_run(ent["run_id"], gen, hrs, s_sha,
                                        expected_argv_c3({"cmd": "run", "unit": nm}))  # fmt: skip
        _need(hsha == ent["host_record_sha256"], f"{nm}: host-record sha256 differs")
        for p in ent["published"]:
            _need(files.get(pkey(sub, p["json"])) == p["json_sha256"]
                  and files.get(pkey(sub, p["pkl"])) == p["pkl_sha256"],
                  f"{nm}: a published artifact differs from the signed run's manifest")  # fmt: skip
    for e in m["par_hist"]:
        argv = expected_argv_c3({"cmd": "run", "par_hist": True, "case": e["case"], "arm": e["arm"]})
        files, hsha = D.verify_host_run(e["run_id"], gen, hrs, s_sha, argv)
        _need(hsha == e["host_record_sha256"]
              and files.get(pkey(sub, f"par-hist-{e['case']}-{e['arm']}.json")) == e["record_sha256"],
              f"PAR-HIST {e['case']}-{e['arm']}: signed run differs")  # fmt: skip
    # finding 3: every summary and PAR-HIST copy rebuilt from the signed partials equals the committed
    rb = rebuild_all(binding, reh, blob, gen, hrs, s_sha, monitor=monitor)
    for nm, ent in m["units"].items():
        _need(ent.get("summary_rebuilt_sha256") == rb["units"][nm],
              f"{nm}: the manifest's summary_rebuilt_sha256 differs from the rebuild")  # fmt: skip
    for e in m["par_hist"]:
        _need(e.get("copy_rebuilt_sha256") == rb["par_hist"][f"{e['case']}-{e['arm']}"],
              f"PAR-HIST {e['case']}-{e['arm']}: copy_rebuilt_sha256 differs from the rebuild")  # fmt: skip
    _files, hsha = D.verify_host_run(m["rehearsal_run_id"], gen, hrs, r_sha,
                                     expected_argv_c3({"cmd": "rehearse"}))  # fmt: skip
    _need(hsha == m["rehearsal_host_record_sha256"], "the rehearsal host-record sha256 differs")
    why = rehearsal_validate_c3(reh, blob(REHEARSAL_HOST_RECORD_NAME), ledger, trust=D.pinned_trust())
    _need(why is None, f"the committed rehearsal record is not valid: {why}")
    signed: list[dict[str, Any]] = []  # durations re-read from the signed record files
    lvd: dict[str, Any] = lv or {}
    want = _binding_host_shas(binding)
    want[str(m["rehearsal_run_id"])] = str(m["rehearsal_host_record_sha256"])
    tw = lvd.get("terminal_witness") or {}
    want[str(tw.get("run_id"))] = str(tw.get("record_sha256"))
    for rid, pin in REHEARSAL_VOID_RECORD_SHA256.items():
        want.setdefault(rid, pin)

    def duration(run_id: str) -> Any:
        hb = hrs / f"{run_id}.json"
        _need(hb.is_file(), f"no host-run record file for {run_id}")
        raw = hb.read_bytes()  # one read: the checked and the parsed record are the same bytes
        _need(_sha(raw) == want.get(run_id),
              f"the host-record file of {run_id} differs from its recorded digest (or none is recorded)")  # fmt: skip
        return json.loads(raw.decode("utf-8")).get("duration_seconds")

    for r in lvd["runs"]:
        signed.append(_lv_run(r["run_id"], r["kind"], duration(r["run_id"])))
    sig_extra: list[dict[str, Any]] = []  # the witness (extra run): duration re-read from its record
    for x in lvd.get("extra_runs", []):
        sig_extra.append(_lv_run(x["run_id"], "extra", duration(x["run_id"])))
    _need(_lv_block(sorted(signed, key=lambda r: r["run_id"]), sig_extra)["total_seconds"] == lvd["total_seconds"]
          and sorted(signed, key=lambda r: r["run_id"]) == sorted(lvd["runs"], key=lambda r: r["run_id"]),
          "the manifest's LV durations differ from the signed host-run records")  # fmt: skip


def seal_verdict(manifest: Mapping[str, Any], head: str, *, generated: Path | None = None,
                 host_records: Path | None = None, verify_runs: bool = True,
                 pending: Mapping[str, bytes] | None = None, monitor: Any = None) -> dict[str, Any]:  # fmt: skip
    """``{"problem": None | reason, "rebuilt": bool}``: ``rebuilt`` is True only when the 28
    summaries and 6 PAR-HIST copies were rebuilt from the signed partials (``verify_runs``)."""
    try:
        _seal_check(manifest, head, generated, host_records, verify_runs, pending, monitor)
        why = None
    except _Problem as exc:
        why = str(exc)
    except SystemExit as exc:  # a driver refusal carries its message
        why = str(exc.code) if isinstance(exc.code, str) else f"refused (exit {exc.code})"
    except (KeyError, TypeError, ValueError, IndexError, AttributeError) as exc:
        why = f"malformed manifest or record: {type(exc).__name__}: {exc}"
    return {"problem": why, "rebuilt": bool(verify_runs)}


def seal_problem(manifest: Mapping[str, Any], head: str, *, generated: Path | None = None,
                 host_records: Path | None = None, verify_runs: bool = True,
                 pending: Mapping[str, bytes] | None = None, monitor: Any = None) -> str | None:  # fmt: skip
    """Pure verifier of a seal manifest at ``head`` (U, whose single parent is the sealing commit P3; or
the sealing commit itself before the manifest commit): ``None`` or
    the first reason.  Recomputes every digest against the ``head`` blobs, re-runs
    ``D.verify_host_run`` for the 28 + 6 + 1 runs (roots default to the repository's), REBUILDS the
    28 summaries and 6 PAR-HIST copies from the signed partials and requires equality with the
    committed files, re-validates the bound CI / PAR-HIST forced-path evidence, applies the S -> P,
    P -> T, T -> P3 (``POSTPROC2_RULE``) and P3 -> U diff rules (clarifications 9, 10, 11) and compares the a13 hash, the hold marker and the TOPAS absence.
    ``verify_runs=False`` is the digest-only mode: no rebuild (``seal_verdict`` reports
    ``rebuilt: false``; a reason then ends with the marker ``[digest-only, not rebuilt]``)."""
    v = seal_verdict(manifest, head, generated=generated, host_records=host_records,
                     verify_runs=verify_runs, pending=pending, monitor=monitor)  # fmt: skip
    if v["problem"] is not None and not v["rebuilt"]:
        return f"{v['problem']} [digest-only, not rebuilt]"
    return v["problem"]  # type: ignore[no-any-return]


def refused_after_closure(t_sha: str, head: str, host_records: Path | None) -> list[str]:
    """Every materialized refusal record declared by W_T (disclosure only, any time; NOT part of the
    manifest, so a refusal after W_P or after U cannot alter it; addendum 3 (d))."""
    binding = json.loads(_show(t_sha, f"{C3_REL}/{BINDING_NAME}"))
    reh = json.loads(_show(t_sha, f"{C3_REL}/{REHEARSAL_NAME}"))
    out: list[str] = []
    seal_witness(binding, reh, host_records, t_sha, head if head != t_sha else None, out)
    return out


def _print_refused(t_sha: str, head: str, hrs: Path | None) -> None:
    try:
        out = refused_after_closure(t_sha, head, hrs)
    except (_Problem, KeyError, TypeError, ValueError):
        return  # the seal check has already refused or reported
    print("refused_after_closure:", json.dumps(out, sort_keys=True))


def cmd_seal(generated: Path | None = None, host_records: Path | None = None,
             ci_json: Path | None = None, parhist_log: Path | None = None,
             val_json: Path | None = None) -> int:  # fmt: skip
    """Sandbox, HEAD = P3 (clarifications 10 and 11: T itself, or a later commit obeying the T -> P3 rule,
    ``POSTPROC2_RULE``; T is the unique first-parent commit that adds the seed binding): write ONCE ``c3/seal-manifest.json`` (and the copied forced-path evidence
    ``c3/ci-at-S.json``, ``c3/parhist-ci-at-S/``) after the allowed-diff rule S -> T, the hold
    marker, the a13 hash, the digests, the REBUILD of every summary / PAR-HIST copy from the signed
    partials and the validation of the two REQUIRED inputs (``--ci-json``, ``--parhist-log``).
    Order (addendum 3, clarifications 9-11): commit T -> witness W_T at T -> materialize -> closure
    probe W_P (the witness argv at T; refused by W_T's closure) -> materialize -> ``seal`` at HEAD = P3
    -> commit U (single parent P3) -> ``seal --verify`` at U."""
    require_clean_tree("sandbox")
    c3dir = ROOT / C3_REL
    out = c3dir / SEAL_MANIFEST_NAME
    _refuse_existing(out)
    for rel in _forced_names():
        _refuse_existing(c3dir / rel)
    _mem_preflight()
    try:
        with MEM.address_space_limit(SEAL_RLIMIT_AS):
            try:
                head = _rev("HEAD")  # P2 (clarification 10); T itself when P2 = T
                t_sha = _bind_commit_of(head)
                _topas_problem(head)
                binding = json.loads(_show(t_sha, f"{C3_REL}/{BINDING_NAME}"))
                s_sha = str(binding["code_sha"])
                p_sha = _post_of(t_sha)
                _need(bool(_HEX40.fullmatch(s_sha)) and _is_ancestor(s_sha, p_sha),
                      "S (the binding's code sha) is not an ancestor of (or equal to) P")  # fmt: skip
                _need(p_sha != t_sha and _is_ancestor(p_sha, t_sha), "P is not a proper ancestor of T")
                why_p = _postproc_diff_problem(s_sha, p_sha)
                _need(why_p is None, f"S -> P: {why_p}")
                _diff_rule_problem(p_sha, t_sha)
                why2 = _seal_diff_problem(t_sha, head)  # before any rebuild: a violation costs none
                _need(why2 is None, f"T -> P2: {why2}")
                files, ci, ph, val = forced_path_inputs(ci_json, parhist_log, s_sha, val_json)
                gen = generated if generated is not None else D.generated_dir()
                hrs = host_records if host_records is not None else D.host_records_dir()
                reh = json.loads(_show(t_sha, f"{C3_REL}/{REHEARSAL_NAME}"))
                mon = MEM.Monitor("seal-rebuild", len(c3_units()) + len(binding["parhist_entries"]),
                                  SEAL_PEAK_BUDGET)  # fmt: skip
                rebuilt = rebuild_all(binding, reh, lambda n: _show(t_sha, f"{C3_REL}/{n}"), gen, hrs,
                                      s_sha, monitor=mon)  # fmt: skip
                manifest = build_manifest(t_sha, s_sha, rebuilt=rebuilt, ci=ci, parhist=ph,
                                          validation=val, seal_sha=head, host_records=hrs,
                                          generated=gen)  # fmt: skip
            except _Problem as exc:
                raise refuse(str(exc)) from exc
            except (KeyError, TypeError, ValueError) as exc:
                raise refuse(f"malformed record: {type(exc).__name__}: {exc}") from exc
            why = seal_problem(manifest, head, generated=generated, host_records=host_records,
                               pending=files, monitor=MEM.Monitor(
                                   "seal-check", len(c3_units()) + len(binding["parhist_entries"]),
                                   SEAL_PEAK_BUDGET))  # fmt: skip
            if why is not None:
                raise refuse(why)
    except (MemoryError, MEM.BudgetExceeded) as exc:
        raise _mem_refusal(exc) from exc
    for rel, data in files.items():  # copied ONCE, before the manifest
        p = c3dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        with p.open("xb") as fh:
            fh.write(data)
    _write_once(out, _dump(manifest))
    _print_refused(t_sha, head, hrs)
    print(f"seal: wrote {SEAL_MANIFEST_NAME} and {len(files)} forced-path evidence files "
          f"(S {s_sha[:12]}, T {t_sha[:12]}, P2 {head[:12]}); commit it as U")  # fmt: skip
    return 0


def cmd_seal_verify(generated: Path | None = None, host_records: Path | None = None) -> int:
    """``seal --verify`` at HEAD = U (single parent P3): print OK, or the reason (exit 2; a manifest that
    is not valid JSON is a refusal naming the manifest)."""
    _mem_preflight()
    try:
        head = _rev("HEAD")
        manifest = json.loads(_show(head, f"{C3_REL}/{SEAL_MANIFEST_NAME}"))
    except _Problem as exc:
        raise refuse(str(exc)) from exc
    except ValueError as exc:  # json.JSONDecodeError is a ValueError
        raise refuse(f"{SEAL_MANIFEST_NAME} at HEAD is not valid JSON: {exc}") from exc
    try:
        with MEM.address_space_limit(SEAL_RLIMIT_AS):
            n_items = len(c3_units()) + N_PARHIST  # the planned count (a malformed manifest is seal_problem's)
            why = seal_problem(manifest, head, generated=generated, host_records=host_records,
                               monitor=MEM.Monitor("seal-verify", n_items, SEAL_PEAK_BUDGET))
    except (MemoryError, MEM.BudgetExceeded) as exc:
        raise _mem_refusal(exc) from exc
    if why is not None:
        raise refuse(why)
    print("OK")
    print(f"h1_caveat: {manifest['h1_caveat']}")
    _print_refused(str(manifest["bind_sha"]), head, host_records)
    return 0


# --- CLI ---------------------------------------------------------------------------------------
def main(argv: Sequence[str] | None = None) -> int:
    # The controlled host venv has no installed ``ionmc`` (A-13 clarification 7): put ``src`` first on
    # sys.path before any ionmc import (the imports are inside functions), as v3009_b1.main does.
    src = str(ROOT / "src")
    if src in sys.path:
        sys.path.remove(src)
    sys.path.insert(0, src)
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=("seeds", "predicates", "rehearse", "run", "seal", "witness"))
    ap.add_argument("--out", type=Path, default=ROOT / C3_REL)
    ap.add_argument("--unit")
    ap.add_argument("--par-hist", action="store_true")
    ap.add_argument("--case")
    ap.add_argument("--arm")
    ap.add_argument("--bind", action="store_true")
    ap.add_argument("--gates", action="store_true")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--generated", type=Path)
    ap.add_argument("--host-records", type=Path)
    ap.add_argument("--ci-json", type=Path)
    ap.add_argument("--parhist-log", type=Path)
    ap.add_argument("--val-json", type=Path)
    ap.add_argument("--probe-unit")  # `seal --bind` only: process one unit, write nothing (clarification 9 (e))
    a = ap.parse_args(argv)
    if a.gates:  # sandbox pre-flight: validated before ANY dispatch; bare `rehearse`, every other option default
        defaults = vars(ap.parse_args(["rehearse"]))
        raw = list(argv if argv is not None else sys.argv[1:])  # option PRESENCE is the authority
        if (len(raw) != 2 or set(raw) != {"rehearse", "--gates"} or a.cmd != "rehearse"
                or {**vars(a), "gates": False} != {**defaults, "gates": False}):  # fmt: skip
            raise refuse("--gates belongs to a bare `rehearse` only (no other option)")
        return cmd_rehearse_gates()  # host env applied at import; no transport; writes nothing
    if a.cmd == "rehearse" and a.bind:  # sandbox: bind the published rehearsal (not a host job)
        if a.out.resolve() != canonical_c3_dir() or a.unit or a.par_hist or a.case or a.arm or a.probe_unit:
            raise refuse("rehearse --bind takes only --generated and --host-records")
        return cmd_rehearse_bind(a.generated, a.host_records)
    if a.cmd == "seal":  # sandbox: `seal --bind`, `seal`, `seal --verify` (HEAD = S, T, U)
        if (a.out.resolve() != canonical_c3_dir() or a.unit or a.par_hist or a.case or a.arm
                or (a.bind and a.verify)):  # fmt: skip
            raise refuse("seal takes only --bind | --verify, --generated, --host-records and, "
                         "for the manifest, --ci-json, --parhist-log and --val-json")  # fmt: skip
        if (a.bind or a.verify) and (a.ci_json or a.parhist_log or a.val_json):
            raise refuse("--ci-json, --parhist-log and --val-json belong to the manifest-writing `seal` only")
        if a.probe_unit is not None and not a.bind:
            raise refuse("--probe-unit belongs to `seal --bind` only")
        if a.bind:
            return cmd_seal_bind(a.generated, a.host_records, a.probe_unit)
        if a.verify:
            return cmd_seal_verify(a.generated, a.host_records)
        return cmd_seal(a.generated, a.host_records, a.ci_json, a.parhist_log, a.val_json)
    if a.probe_unit is not None:
        raise refuse("--probe-unit belongs to `seal --bind` only")
    if a.bind or a.verify or a.ci_json or a.parhist_log or a.val_json or a.generated or a.host_records:
        raise refuse("--bind, --verify, --generated and --host-records belong to `rehearse --bind` "
                     "and `seal` only (the host argv is canonical)")  # fmt: skip
    if a.cmd in HOST_CMDS:  # host jobs: no output / table option (S7a fix 5)
        if a.out != ROOT / C3_REL:
            raise refuse("host subcommands accept no --out")
        if a.cmd == "rehearse":
            if a.unit or a.par_hist or a.case or a.arm:
                raise refuse("rehearse takes no options")
            return cmd_rehearse()
        if a.cmd == "witness":
            if a.unit or a.par_hist or a.case or a.arm:
                raise refuse("witness takes no options")
            return cmd_witness()
        if a.par_hist:
            if a.unit or not (a.case and a.arm):
                raise refuse("run --par-hist needs --case and --arm and no --unit")
            return cmd_run_parhist(a.case, a.arm)
        if not a.unit or a.case or a.arm:
            raise refuse("run needs --unit U, or --par-hist --case C --arm A")
        return cmd_run_unit(a.unit)
    if a.out.resolve() != canonical_c3_dir():
        raise refuse(f"--out must be the canonical {C3_REL} (a test-only option otherwise)")
    if a.unit or a.case or a.arm or (a.par_hist and a.cmd != "seeds"):
        raise refuse(f"{a.cmd} does not take that option")
    if a.cmd == "seeds" and a.par_hist:
        return cmd_seeds_parhist(a.out)
    fn: Callable[[Path], int] = cmd_seeds if a.cmd == "seeds" else cmd_predicates
    return fn(a.out)


if __name__ == "__main__":
    sys.exit(main())
