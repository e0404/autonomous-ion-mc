"""V3-009 S7a evidence driver: frozen case table, seed rule, shard / combine / summarise / manifest
/ prof1 / project subcommands (plan sections B, C; DECIDED 2026-12-05).

Aggregates only: partials live under ``.ionmc-cache/v3009-partials`` (never in Git); the summaries
under ``validation/results/nuclear/v3-009`` hold aggregates.  Usable through ``run_host_validation``
argv.  Per-shard raw int64 accumulators and a combined schema-1.2 bundle are NOT produced here: the
partial holds the per-batch energy rows and the quantity means/stds of the shard result, the combine
concatenates the batch rows in shard order and re-averages by histories.

No step needs an externally set cache directory: for EVERY subcommand the bootstrap below freezes
``IONMC_CACHE_DIR`` (``<worktree>/.ionmc-cache/ionmc-data``) and ``IONMC_REQUIRE_DATA=1`` before any
``ionmc`` import; shard / prof1 additionally freeze the whole ``HOST_ENV`` (single process, one BLAS
thread) before numpy and record the thread probe.  Not a clinical claim."""

from __future__ import annotations

import argparse
import cProfile
import datetime
import difflib
import hashlib
import importlib.util
import inspect
import io
import json
import math
import os
import pstats
import re
import subprocess
import sys
import tempfile
import time
from collections.abc import Callable, Mapping
from pathlib import Path
from types import SimpleNamespace
from typing import Any

# --- bootstrap: the frozen host environment must be set BEFORE numpy (BLAS / OpenMP pools) is
# imported, so it is applied here, at module level, when the file runs as a host subcommand.
HOST_ENV: dict[str, str] = {
    "IONMC_CACHE_DIR": ".ionmc-cache/ionmc-data",  # relative to the worktree root
    "IONMC_REQUIRE_DATA": "1",
    "IONMC_SINGLE_PROCESS": "1",
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
}
"""The frozen host environment of a shard / PROF-1 run (the host sandbox has no shell and no venv
activation, so the driver sets it itself); the cache dir is relative so records are
location-independent.  Persisted as ``host_env`` and required equal by combine and the seal."""


HOST_ENV_APPLIED_BEFORE_NUMPY: bool = False
"""True iff ``HOST_ENV`` was applied by this module's bootstrap before numpy was imported."""


def _is_host_subcommand(argv: list[str]) -> bool:
    """``shard`` / ``prof1`` (or the hidden ``env-probe shard|prof1``) as the first positionals."""
    tok = [t for t in argv[1:] if not t.startswith("-")]
    return tok[:1] in (["shard"], ["prof1"], ["capprobe"]) or tok[:2] in (
        ["env-probe", "shard"], ["env-probe", "prof1"], ["env-probe", "capprobe"])  # fmt: skip


def _apply_host_env_early() -> None:
    global HOST_ENV_APPLIED_BEFORE_NUMPY
    root = Path(__file__).resolve().parents[3]
    for k, v in HOST_ENV.items():
        os.environ[k] = str(root / v) if k == "IONMC_CACHE_DIR" else v
    HOST_ENV_APPLIED_BEFORE_NUMPY = "numpy" not in sys.modules


def _apply_cache_env_early() -> None:
    """Every subcommand: the data cache lives under the worktree (no external setting needed)."""
    root = Path(__file__).resolve().parents[3]
    os.environ["IONMC_CACHE_DIR"] = str(root / HOST_ENV["IONMC_CACHE_DIR"])
    os.environ["IONMC_REQUIRE_DATA"] = "1"


if __name__ == "__main__":
    _apply_cache_env_early()
    if _is_host_subcommand(sys.argv):
        _apply_host_env_early()

import numpy as np  # noqa: E402

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RESULTS = ROOT / "validation" / "results" / "nuclear" / "v3-009"
LEDGER = RESULTS / "seed-ledger.json"
LEDGER_REL = "validation/results/nuclear/v3-009/seed-ledger.json"
CACHE = ROOT / ".ionmc-cache"
BASE = 20900000
REHEARSAL_BASE = 20905004  # window 20905000-20906999; 20905001-20905003 are the LET-3 fixture
REHEARSAL2_BASE = 20905100
"""Campaign-2 rehearsal seeds (non-evidence window): campaign 1 consumed 20905004-20905063 and the
smokes of ``SMOKE_CONSUMED``; the campaign-2 rehearsal (including the blind units) starts here."""
CAMPAIGN1_TABLE_ID = "ca653279b480d10806985603705784b31a602298be45d8557dd56238bbc74706"
CAMPAIGN1_STOPPING_ID = "bethe-ionmc-v2"
CAMPAIGN2_TABLE_ID = "d882c587a07ef61e31aa60e1f979604066df15ab12256c363c3203a6b556d095"
EVIDENCE_TABLE_ID = CAMPAIGN2_TABLE_ID  # the table of NEW runs (campaign 2, bethe-ionmc-v3)
CAMPAIGN = 2
"""1 only for the verification of the sealed campaign-1 records (``--campaign 1`` of ``manifest``,
``combine``, ``summarise``, ``ledger-bind``): the sealed pair (stopping v2, table ca653279) is
loaded read-only and recomputes the digests (``validate(..., purpose="verify-sealed")``); campaign 1
can never run (shard / prof1 / capprobe refuse it)."""
EVIDENCE_PHYSICS_EXTRA: dict[str, Any] = {}
"""The frozen evidence configuration: the host-built table id and NO physics option beyond the
defaults (serialised as ``{}`` everywhere).  There is no CLI or caller input for either; tests
patch these module constants."""
REPO_ROOT = HERE.parents[2]  # the code (imports); ``ROOT`` is the worktree the artifacts live in
R1 = {"main": 1, "held": 2, "att": 3, "dist": 4, "lat": 5, "thin": 6, "mem": 7, "prof1": 8,
     "conv": 9, "buildz": 10, "tdfulln": 11, "thinctl": 12}  # fmt: skip
R = R1  # campaign-1 rows (the sealed verification path); ``shard_plan`` picks R1 / R2 by campaign
R2 = {k: v + 20 for k, v in R1.items()}  # campaign 2: rows 21-32 mirror rows 1-12 (same k rules)
R_BLIND_MAIN, R_BLIND_THIN = 33, 34  # campaign 2: blind cases 16-18 / THIN blind cases 19-21
ION = {"He": "alpha", "C": "carbon12", "O": "oxygen16"}
CASES: dict[int, tuple[str, float]] = {
    1: ("He", 120.0), 2: ("He", 220.0), 3: ("C", 200.0), 4: ("C", 400.0), 5: ("O", 150.0),
    6: ("O", 300.0), 7: ("O", 400.0), 8: ("He", 180.0), 9: ("C", 300.0), 10: ("O", 250.0),
    11: ("He", 220.0), 12: ("C", 400.0), 13: ("O", 400.0),
}  # fmt: skip
BLIND_CASES: dict[int, tuple[str, float]] = {
    16: ("He", 150.0), 17: ("C", 250.0), 18: ("O", 200.0),
    19: ("He", 150.0), 20: ("C", 250.0), 21: ("O", 200.0),
}  # fmt: skip
"""Campaign-2 blind cases (plan section B): 16-18 full depth, 19-21 the 2 cm THIN slab; no
controls.  They exist only in the campaign-2 plans."""
BLIND_UNITS = frozenset(f"case{c}" for c in BLIND_CASES)
N_SHARD_MAIN, N_SHARD_THIN = 1500, 5000
# controls: (unit, r-row, ion, E/u, control, nuclear, thin, shards, n per shard).  ATT is the
# highest main energy per ion (rule recorded; gating is S8b's), fragments transported as in the
# main runs.
CONTROLS: tuple[tuple[str, str, str, float, str, bool, bool, int, int], ...] = (
    ("att-He", "att", "He", 220.0, "sigma_r_x1p10", True, False, 2, 2000),
    ("att-C", "att", "C", 400.0, "sigma_r_x1p10", True, False, 2, 2000),
    ("att-O", "att", "O", 400.0, "sigma_r_x1p10", True, False, 2, 2000),
    ("dist-C", "dist", "C", 400.0, "fragments_local", True, False, 1, 2000),
    ("dist-O", "dist", "O", 400.0, "fragments_local", True, False, 1, 2000),
    ("lat-O", "lat", "O", 400.0, "zero_widths", True, False, 1, 1000),
    ("buildz-He", "buildz", "He", 220.0, "partial_zpm1_x1p5", True, False, 1, 1000),
    ("buildz-C", "buildz", "C", 400.0, "partial_zpm1_x1p5", True, False, 1, 1000),
    ("buildz-O", "buildz", "O", 400.0, "partial_zpm1_x1p5", True, False, 1, 1000),
    ("tdfulln-C", "tdfulln", "C", 400.0, "none", False, False, 2, 1500),
    ("tdfulln-O", "tdfulln", "O", 400.0, "none", False, False, 2, 1500),
    ("thinctl-He", "thinctl", "He", 220.0, "partial_zpm1_x1p5", True, True, 1, 1000),
    ("thinctl-C", "thinctl", "C", 400.0, "partial_zpm1_x1p5", True, True, 1, 1000),
    ("thinctl-O", "thinctl", "O", 400.0, "partial_zpm1_x1p5", True, True, 1, 1000),
)  # fmt: skip
CAMPAIGN2_HISTORIES_PER_BATCH = 50
"""A-7(iii) (cap 6): the fixed histories per batch of every campaign-2 unit and of the cap probe, the
largest sweep-grid value (300, 150, 100, 75, 50) that passes the LS2 precision floor for every frozen
and blind case at cap 6 AND divides every planned N (75 passes the floor but divides neither 5000
nor 10000).  ``n_batches = N / hpb``; campaign 1 (verification only) keeps its sealed 300."""


def campaign2_batches(n: int) -> int:
    """``n / CAMPAIGN2_HISTORIES_PER_BATCH``; refuses a non-divisible ``n``."""
    if n % CAMPAIGN2_HISTORIES_PER_BATCH:
        raise ValueError(f"n = {n} is not divisible by {CAMPAIGN2_HISTORIES_PER_BATCH} per batch")
    return n // CAMPAIGN2_HISTORIES_PER_BATCH


def campaign2_shards(n_unit: int, thin: bool) -> list[int]:
    """Histories of each shard of a unit of ``n_unit`` histories: full shards of ``N_SHARD_MAIN``
    (1500; full-depth cases) or ``N_SHARD_THIN`` (5000; THIN slab) and one remainder shard if
    ``n_unit`` is not a multiple (it must divide into batches of ``CAMPAIGN2_HISTORIES_PER_BATCH``).
    ``shard_plan`` is this rule at the planned N = 3000 (10 000 THIN)."""
    per = N_SHARD_THIN if thin else N_SHARD_MAIN
    out = [per] * (n_unit // per)
    if n_unit % per:
        campaign2_batches(n_unit % per)  # refuses a remainder that is not whole batches
        out.append(n_unit % per)
    return out


EXTRA_UNITS_PREFIX = ("buildz", "tdfulln", "thinctl")  # the controls after ATT, DIST, LAT


SMOKE_CONSUMED: dict[int, str] = {
    20905004: "CI test seed of tests/ionmc/test_v3_009_driver.py (synthetic table)",
    20905005: "CI test seed of tests/ionmc/test_v3_009_driver.py (synthetic table)",
    20905028: "local smoke: case3 shard 0, real table, 10 histories (S7a, code f56e177 + worktree)",
    20905029: "local smoke: case3 shard 1, real table, 10 histories (S7a, code f56e177 + worktree)",
    20905058: "local smoke: prof1 --rehearsal --n 4, real table (S7a, code f56e177 + worktree)",
}  # fmt: skip
SMOKE_LOG_DIR = "telemetry/test-logs (S7a local runs, 2026-12-05)"


def evidence_seed(r: int, k: int) -> int:
    assert 0 <= r <= 49 and 0 <= k <= 99
    return BASE + 100 * r + k


# A-7 re-binding freeze expectation (round 3): the EXACT canonical blind-unit plans, pure literals.
# Blind cases 16-18 are full depth (2 shards x 1500 histories x 30 batches), 19-21 the THIN slab
# (2 shards x 5000 x 100); the rehearsal runs the same six units as 2 shards x 2 batches (30 / 100
# histories).  The first re-binding link must add exactly these entries; the run-time gate re-checks.
CANONICAL_BLIND_EVIDENCE: tuple[tuple[Any, ...], ...] = (  # (unit, shard, ion, e_per_u, control, nuclear, thin, n, batches)
    ("case16", 0, "He", 150.0, "none", True, False, 1500, 30),
    ("case16", 1, "He", 150.0, "none", True, False, 1500, 30),
    ("case17", 0, "C", 250.0, "none", True, False, 1500, 30),
    ("case17", 1, "C", 250.0, "none", True, False, 1500, 30),
    ("case18", 0, "O", 200.0, "none", True, False, 1500, 30),
    ("case18", 1, "O", 200.0, "none", True, False, 1500, 30),
    ("case19", 0, "He", 150.0, "none", True, True, 5000, 100),
    ("case19", 1, "He", 150.0, "none", True, True, 5000, 100),
    ("case20", 0, "C", 250.0, "none", True, True, 5000, 100),
    ("case20", 1, "C", 250.0, "none", True, True, 5000, 100),
    ("case21", 0, "O", 200.0, "none", True, True, 5000, 100),
    ("case21", 1, "O", 200.0, "none", True, True, 5000, 100),
)  # fmt: skip
CANONICAL_BLIND_REHEARSAL: tuple[tuple[Any, ...], ...] = (  # (unit, shard, ion, e_per_u, control, nuclear, thin, n, batches)
    ("case16", 0, "He", 150.0, "none", True, False, 30, 2),
    ("case16", 1, "He", 150.0, "none", True, False, 30, 2),
    ("case17", 0, "C", 250.0, "none", True, False, 30, 2),
    ("case17", 1, "C", 250.0, "none", True, False, 30, 2),
    ("case18", 0, "O", 200.0, "none", True, False, 30, 2),
    ("case18", 1, "O", 200.0, "none", True, False, 30, 2),
    ("case19", 0, "He", 150.0, "none", True, True, 100, 2),
    ("case19", 1, "He", 150.0, "none", True, True, 100, 2),
    ("case20", 0, "C", 250.0, "none", True, True, 100, 2),
    ("case20", 1, "C", 250.0, "none", True, True, 100, 2),
    ("case21", 0, "O", 200.0, "none", True, True, 100, 2),
    ("case21", 1, "O", 200.0, "none", True, True, 100, 2),
)  # fmt: skip
CANONICAL_SEEDS_EVIDENCE: tuple[tuple[Any, ...], ...] = (  # (unit, shard, r, k, seed) of the current shard_plan()
    ('att-C', 0, 23, 10, 20902310),
    ('att-C', 1, 23, 11, 20902311),
    ('att-He', 0, 23, 0, 20902300),
    ('att-He', 1, 23, 1, 20902301),
    ('att-O', 0, 23, 20, 20902320),
    ('att-O', 1, 23, 21, 20902321),
    ('buildz-C', 0, 30, 10, 20903010),
    ('buildz-He', 0, 30, 0, 20903000),
    ('buildz-O', 0, 30, 20, 20903020),
    ('case1', 0, 21, 0, 20902100),
    ('case1', 1, 21, 1, 20902101),
    ('case10', 0, 22, 20, 20902220),
    ('case10', 1, 22, 21, 20902221),
    ('case11', 0, 26, 0, 20902600),
    ('case11', 1, 26, 1, 20902601),
    ('case12', 0, 26, 10, 20902610),
    ('case12', 1, 26, 11, 20902611),
    ('case13', 0, 26, 20, 20902620),
    ('case13', 1, 26, 21, 20902621),
    ('case16', 0, 33, 0, 20903300),
    ('case16', 1, 33, 1, 20903301),
    ('case17', 0, 33, 10, 20903310),
    ('case17', 1, 33, 11, 20903311),
    ('case18', 0, 33, 20, 20903320),
    ('case18', 1, 33, 21, 20903321),
    ('case19', 0, 34, 0, 20903400),
    ('case19', 1, 34, 1, 20903401),
    ('case2', 0, 21, 10, 20902110),
    ('case2', 1, 21, 11, 20902111),
    ('case20', 0, 34, 10, 20903410),
    ('case20', 1, 34, 11, 20903411),
    ('case21', 0, 34, 20, 20903420),
    ('case21', 1, 34, 21, 20903421),
    ('case3', 0, 21, 20, 20902120),
    ('case3', 1, 21, 21, 20902121),
    ('case4', 0, 21, 30, 20902130),
    ('case4', 1, 21, 31, 20902131),
    ('case5', 0, 21, 40, 20902140),
    ('case5', 1, 21, 41, 20902141),
    ('case6', 0, 21, 50, 20902150),
    ('case6', 1, 21, 51, 20902151),
    ('case7', 0, 21, 60, 20902160),
    ('case7', 1, 21, 61, 20902161),
    ('case8', 0, 22, 0, 20902200),
    ('case8', 1, 22, 1, 20902201),
    ('case9', 0, 22, 10, 20902210),
    ('case9', 1, 22, 11, 20902211),
    ('dist-C', 0, 24, 0, 20902400),
    ('dist-O', 0, 24, 10, 20902410),
    ('lat-O', 0, 25, 0, 20902500),
    ('prof1', 0, 28, 0, 20902800),
    ('tdfulln-C', 0, 31, 0, 20903100),
    ('tdfulln-C', 1, 31, 1, 20903101),
    ('tdfulln-O', 0, 31, 10, 20903110),
    ('tdfulln-O', 1, 31, 11, 20903111),
    ('thinctl-C', 0, 32, 10, 20903210),
    ('thinctl-He', 0, 32, 0, 20903200),
    ('thinctl-O', 0, 32, 20, 20903220),
)  # fmt: skip
CANONICAL_SEEDS_REHEARSAL: tuple[tuple[Any, ...], ...] = (  # (unit, shard, r, k, seed) of the current rehearsal_plan()
    ('att-C', 0, None, None, 20905100),
    ('att-C', 1, None, None, 20905101),
    ('att-He', 0, None, None, 20905102),
    ('att-He', 1, None, None, 20905103),
    ('att-O', 0, None, None, 20905104),
    ('att-O', 1, None, None, 20905105),
    ('buildz-C', 0, None, None, 20905106),
    ('buildz-C', 1, None, None, 20905107),
    ('buildz-He', 0, None, None, 20905108),
    ('buildz-He', 1, None, None, 20905109),
    ('buildz-O', 0, None, None, 20905110),
    ('buildz-O', 1, None, None, 20905111),
    ('case1', 0, None, None, 20905112),
    ('case1', 1, None, None, 20905113),
    ('case10', 0, None, None, 20905114),
    ('case10', 1, None, None, 20905115),
    ('case11', 0, None, None, 20905116),
    ('case11', 1, None, None, 20905117),
    ('case12', 0, None, None, 20905118),
    ('case12', 1, None, None, 20905119),
    ('case13', 0, None, None, 20905120),
    ('case13', 1, None, None, 20905121),
    ('case16', 0, None, None, 20905122),
    ('case16', 1, None, None, 20905123),
    ('case17', 0, None, None, 20905124),
    ('case17', 1, None, None, 20905125),
    ('case18', 0, None, None, 20905126),
    ('case18', 1, None, None, 20905127),
    ('case19', 0, None, None, 20905128),
    ('case19', 1, None, None, 20905129),
    ('case2', 0, None, None, 20905130),
    ('case2', 1, None, None, 20905131),
    ('case20', 0, None, None, 20905132),
    ('case20', 1, None, None, 20905133),
    ('case21', 0, None, None, 20905134),
    ('case21', 1, None, None, 20905135),
    ('case3', 0, None, None, 20905136),
    ('case3', 1, None, None, 20905137),
    ('case4', 0, None, None, 20905138),
    ('case4', 1, None, None, 20905139),
    ('case5', 0, None, None, 20905140),
    ('case5', 1, None, None, 20905141),
    ('case6', 0, None, None, 20905142),
    ('case6', 1, None, None, 20905143),
    ('case7', 0, None, None, 20905144),
    ('case7', 1, None, None, 20905145),
    ('case8', 0, None, None, 20905146),
    ('case8', 1, None, None, 20905147),
    ('case9', 0, None, None, 20905148),
    ('case9', 1, None, None, 20905149),
    ('dist-C', 0, None, None, 20905150),
    ('dist-C', 1, None, None, 20905151),
    ('dist-O', 0, None, None, 20905152),
    ('dist-O', 1, None, None, 20905153),
    ('lat-O', 0, None, None, 20905154),
    ('lat-O', 1, None, None, 20905155),
    ('prof1', 0, None, None, 20905166),
    ('tdfulln-C', 0, None, None, 20905156),
    ('tdfulln-C', 1, None, None, 20905157),
    ('tdfulln-O', 0, None, None, 20905158),
    ('tdfulln-O', 1, None, None, 20905159),
    ('thinctl-C', 0, None, None, 20905160),
    ('thinctl-C', 1, None, None, 20905161),
    ('thinctl-He', 0, None, None, 20905162),
    ('thinctl-He', 1, None, None, 20905163),
    ('thinctl-O', 0, None, None, 20905164),
    ('thinctl-O', 1, None, None, 20905165),
)  # fmt: skip

CANONICAL_BLIND_SEEDS_EVIDENCE: tuple[tuple[Any, ...], ...] = tuple(
    e for e in CANONICAL_SEEDS_EVIDENCE if e[0] in BLIND_UNITS)  # fmt: skip
CANONICAL_BLIND_SEEDS_REHEARSAL: tuple[tuple[Any, ...], ...] = tuple(
    e for e in CANONICAL_SEEDS_REHEARSAL if e[0] in BLIND_UNITS)  # fmt: skip


def _seed_map(plan: list[dict[str, Any]]) -> list[tuple[Any, ...]]:
    """The complete (unit, shard, r, k, seed) map of a plan, sorted by (unit, shard)."""
    return sorted(((p["unit"], p["shard"], p["r"], p["k"], p["seed"]) for p in plan),
                  key=lambda e: (e[0], e[1]))  # fmt: skip


def seed_maps_sha256(evidence: Any, rehearsal: Any) -> str:
    """sha256 of the evidence and rehearsal (unit, shard, r, k, seed) maps (canonical JSON)."""
    blob = json.dumps([list(map(list, evidence)), list(map(list, rehearsal))], sort_keys=True)
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


CANONICAL_SEED_MAPS_SHA256 = seed_maps_sha256(CANONICAL_SEEDS_EVIDENCE, CANONICAL_SEEDS_REHEARSAL)


def shard_plan() -> list[dict[str, Any]]:
    """Every planned shard in ledger order: unit, shard, r, k, seed, n, batches, ion, e_per_u,
    control, nuclear, thin."""
    out: list[dict[str, Any]] = []
    rows = R1 if CAMPAIGN == 1 else R2  # campaign 2: rows 21-32 (R2)

    def add(unit: str, r: int, k: int, s: int, n: int, ion: str, e: float, ctl: str,
            nuc: bool = True, thin: bool = False) -> None:  # fmt: skip
        out.append({"unit": unit, "shard": s, "r": r, "k": k, "seed": evidence_seed(r, k),
                    "n": n, "batches": 5, "ion": ion, "e_per_u": e, "control": ctl,
                    "nuclear": nuc, "thin": thin})  # fmt: skip

    for case, (ion, e) in CASES.items():
        if case <= 7:
            for s in range(2):
                add(f"case{case}", rows["main"], 10 * (case - 1) + s, s, N_SHARD_MAIN, ion, e, "none")
        elif case <= 10:
            for s in range(2):
                add(f"case{case}", rows["held"], 10 * (case - 8) + s, s, N_SHARD_MAIN, ion, e, "none")
        else:
            for s in range(2):
                add(f"case{case}", rows["thin"], 10 * (case - 11) + s, s, N_SHARD_THIN, ion, e,
                    "none", thin=True)  # fmt: skip
    for unit, rk, ion, e, ctl, nuc, thin, n_sh, n in CONTROLS:
        same = [c[0] for c in CONTROLS if c[1] == rk]
        for s in range(n_sh):
            add(unit, rows[rk], 10 * same.index(unit) + s, s, n, ion, e, ctl, nuc, thin)
    if CAMPAIGN == 2:  # blind units: row 33 (16-18, main type), row 34 (19-21, THIN type)
        for case, (ion, e) in BLIND_CASES.items():
            thin = case >= 19
            i = case - (18 if thin else 15)  # 1..3
            for s in range(2):
                add(f"case{case}", R_BLIND_THIN if thin else R_BLIND_MAIN, 10 * (i - 1) + s, s,
                    N_SHARD_THIN if thin else N_SHARD_MAIN, ion, e, "none", thin=thin)  # fmt: skip
    n_shards: dict[str, int] = {}
    for q in out:
        n_shards[q["unit"]] = n_shards.get(q["unit"], 0) + 1
    for q in out:  # B = 10 batches in every unit's COMBINED run (the frozen batch-SE rule)
        q["batches"] = (
            campaign2_batches(q["n"]) if CAMPAIGN == 2 else 10 // n_shards[q["unit"]]
        )
    out.append({"unit": "prof1", "shard": 0, "r": rows["prof1"], "k": 0,
                "seed": evidence_seed(rows["prof1"], 0), "n": 50, "batches": 2, "ion": "O",
                "e_per_u": 400.0, "control": "none", "nuclear": True, "thin": False})  # fmt: skip
    return out


THIN_CASE_UNITS = ("case11", "case12", "case13", *(f"case{c}" for c in BLIND_CASES if c >= 19))


def rehearsal_base() -> int:
    """First rehearsal seed: ``REHEARSAL_BASE`` (campaign 1) or ``REHEARSAL2_BASE`` (campaign 2)."""
    return REHEARSAL_BASE if CAMPAIGN == 1 else REHEARSAL2_BASE


def rehearsal_plan() -> list[dict[str, Any]]:
    """The rehearsal: every unit (not prof1; campaign 2 includes the blind units), 2 shards x 2
    batches x 15 histories (THIN cases 2 x 2 x 50), seeds from ``rehearsal_base()`` in unit order;
    then prof1 on the next seed.  2 batches of
    at most ``CAMPAIGN2_HISTORIES_PER_BATCH`` histories (smaller batches only lower the LS2 floor)."""
    by_unit: dict[str, dict[str, Any]] = {}
    for p in shard_plan():
        by_unit.setdefault(p["unit"], p)
    out, nxt = [], rehearsal_base()

    def free() -> int:
        nonlocal nxt
        while nxt in SMOKE_CONSUMED:  # seeds are single-use: the next free k
            nxt += 1
        nxt += 1
        return nxt - 1

    for u in sorted(by_unit):
        if u == "prof1":
            continue
        p = by_unit[u]
        n_sh = 50 if p["unit"] in THIN_CASE_UNITS else 15
        for s in range(2):
            out.append({**p, "shard": s, "seed": free(), "n": 2 * n_sh, "batches": 2, "r": None,
                        "k": None})  # fmt: skip
    out.append({**by_unit["prof1"], "seed": free(), "r": None, "k": None})
    return out


def ledger() -> dict[str, Any]:
    entries: list[dict[str, Any]] = [
        {"seed": s, "r": None, "k": None, "unit": "let3-fixture", "shard": 0,
         "purpose": "LET-3 fixture (non-evidence)", "status": "consumed", "run_id": None}
        for s in (20905001, 20905002, 20905003)
    ]  # fmt: skip
    for sd, why in SMOKE_CONSUMED.items():
        entries.append({"seed": sd, "r": None, "k": None, "unit": "smoke", "shard": 0,
                        "purpose": "local smoke, non-evidence: " + why, "status": "consumed",
                        "run_id": None, "log_dir": SMOKE_LOG_DIR})  # fmt: skip
    for p in shard_plan():
        entries.append({"seed": p["seed"], "r": p["r"], "k": p["k"], "unit": p["unit"],
                        "shard": p["shard"], "purpose": f"evidence {p['control']}"
                        + ("" if p["nuclear"] else " nuclear-off"),
                        "status": "planned", "run_id": None})  # fmt: skip
    for p in rehearsal_plan():
        entries.append({"seed": p["seed"], "r": None, "k": None, "unit": p["unit"],
                        "shard": p["shard"], "purpose": "rehearsal (non-evidence)",
                        "status": "planned", "run_id": None})  # fmt: skip
    return {"schema": 1, "family": "frag9", "base": BASE, "entries": entries}


def merged_ledger(existing: dict[str, Any]) -> dict[str, Any]:
    """``existing`` (the committed ledger; campaign-1 entries stay as they are, consumed) plus the
    ``ledger()`` entries of the active campaign whose seed it does not list yet (appended in plan
    order).  The ``ledger`` subcommand writes this, never a bare ``ledger()``."""
    doc = json.loads(json.dumps(existing))
    have = {e["seed"] for e in doc["entries"]}
    doc["entries"] += [e for e in ledger()["entries"] if e["seed"] not in have]
    return doc


# ----------------------------------------------------------------------------- running a shard
def _evidence_table() -> str:
    """The table request of the active campaign (campaign 1 = the sealed id, verification only)."""
    return CAMPAIGN1_TABLE_ID if CAMPAIGN == 1 else EVIDENCE_TABLE_ID


def _require_run_campaign(what: str) -> None:
    if CAMPAIGN != 2:
        raise SystemExit(f"{what} refused: campaign 1 is verification-only (sealed records); "
                         "new runs use --campaign 2")  # fmt: skip


def _validate(cfg: Any) -> Any:
    """``validate`` with the purpose of the active campaign: campaign-1 ion + nuclear entries are
    the sealed pair (purpose ``verify-sealed``, non-runnable); everything else is a ``run``."""
    from ionmc.config import validate

    purpose = "verify-sealed" if CAMPAIGN == 1 and cfg.physics.nuclear else "run"
    if CAMPAIGN == 1:  # the sealed campaign-1 records were produced at the cap-3 engine
        with forced_cap_override(FROZEN_GENERATION_CAP):
            return validate(cfg, purpose=purpose)
    return validate(cfg, purpose=purpose)


def build_config(p: dict[str, Any], n: int, n_batches: int, seed: int, table_id: str,
                 physics_extra: dict[str, Any] | None = None) -> Any:  # fmt: skip
    """Water box 10 x 10 x 40 cm (THIN: 2 cm), sigma_lat 3 mm, sigma_E 0.5 %; tallies: dose / LET on
    a 1 mm depth grid, per-Z fluence (Z = 1..Z_P) on 2 mm planes, Z = 1, 2 lateral fluence on a
    5 mm x 2 mm grid."""
    from ionmc import config as cfg
    from ionmc.geometry import BoxPhantom
    from ionmc.materials import WATER
    from ionmc.scoring import ScoringGrid, TallyRequest, z_slice_fluence_request
    from ionmc.sources import PencilBeamSource
    from ionmc.species import species_by_name

    sp = species_by_name(ION[p["ion"]]).projectile
    assert sp is not None
    e_tot = p["e_per_u"] * sp.a
    depth = 20.0 if p["thin"] else 400.0
    nz = int(depth)
    grids = (
        ScoringGrid((-50.0, -50.0, 0.0), (100.0, 100.0, 1.0), (1, 1, nz), "idd"),
        ScoringGrid((-50.0, -50.0, 0.0), (100.0, 100.0, 2.0), (1, 1, nz // 2), "flu"),
        ScoringGrid((-50.0, -50.0, 0.0), (5.0, 5.0, 2.0), (20, 20, nz // 2), "lat"),
    )
    tallies = [TallyRequest(q, "idd", q) for q in ("dose", "let_t", "let_d", "let_d_eps")]
    if p["nuclear"]:
        tallies += [z_slice_fluence_request(f"fz{z}", "flu", z, sp) for z in range(1, sp.z + 1)]
        tallies += [z_slice_fluence_request(f"lz{z}", "lat", z, sp) for z in (1, 2)]
    # A-7: ion + nuclear runs use bethe-ionmc-v3 (an explicit v2 is refused); the nuclear-off
    # controls keep v2 (accepted for nuclear-off ion runs; their tables are bitwise v3's on the v2 domain)
    model = "bethe-ionmc-v3" if p["nuclear"] and CAMPAIGN == 2 else CAMPAIGN1_STOPPING_ID
    kw: dict[str, Any] = {"nuclear": bool(p["nuclear"]), "stopping_model": model,
                          "nuclear_table_id": table_id if p["nuclear"] else None,
                          "nuclear_control": p["control"]}  # fmt: skip
    kw.update(physics_extra or {})
    return cfg.SimulationConfig(
        PencilBeamSource(sp, (0.0, 0.0, -5.0), (0.0, 0.0, 1.0), e_tot, 0.005 * e_tot, 3.0),
        BoxPhantom((-50.0, -50.0, 0.0), (100.0, 100.0, depth), WATER),
        grids,
        cfg.PhysicsOptions(**kw),
        cfg.RunOptions("python", "float64", seed, n, n_batches=n_batches, cpu_workers=1),
        cfg.DiagnosticsOptions(),
        tuple(tallies),
    )


COMBINE_RULE = "exact-int-concat-v1"
"""Combine rule: the shards' PartialTransport integer accumulators (grid quanta, channel
accumulators with their per-species LS2 sub-accumulators, species slices) are embedded at the batch
rows ``[j B_s, (j + 1) B_s)`` of a combined run, the history ranges are rebased to tile
``[0, sum n_j)``, and the combined :class:`RawTransport` goes through ``merge_partials`` and
``_assemble`` exactly as a single run: every ratio is formed once from the summed integers."""


DIRTY_PATHS = ("src", "validation/scripts", "infrastructure", "tests/ionmc")
TRUST_REL = "infrastructure/keys/trusted_attestation_keys.json"
VERIFIER_RELS = (
    "infrastructure/experiment_v3/attest.py",
    "infrastructure/validation/host_run_records.py",
    "validation/scripts/ion_em/r2_io.py",
)
HOST_PYTHON = (
    "python"  # the interpreter element of run_host_validation argv (host-records convention)
)
DRIVER_REL = "validation/scripts/nuclear/v3009_driver.py"


def apply_host_env() -> None:
    """Set every ``HOST_ENV`` key unconditionally (the cache dir under ``ROOT``)."""
    for k, v in HOST_ENV.items():
        os.environ[k] = str(ROOT / v) if k == "IONMC_CACHE_DIR" else v


THREAD_PROBE_METHOD = "proc-status-threads-after-blas-matmul-v1"
FROZEN_THREAD_PROBE = {"method": THREAD_PROBE_METHOD, "threads": 1, "blas_shape": [512, 512]}


def thread_probe() -> dict[str, Any]:
    """Dependency-free: a 512 x 512 float64 matmul (starts the BLAS pool), then the process's
    thread count from ``/proc/self/status``."""
    a = np.ones((512, 512))
    float((a @ a)[0, 0])
    n = -1
    try:
        for line in Path("/proc/self/status").read_text().splitlines():
            if line.startswith("Threads:"):
                n = int(line.split()[1])
    except OSError:
        pass
    return {"method": THREAD_PROBE_METHOD, "threads": n, "blas_shape": [512, 512]}


THREAD_PROBE: dict[str, Any] | None = None
"""Set by the bootstrap right after ``import numpy`` of a host subcommand (None otherwise)."""
if __name__ == "__main__" and _is_host_subcommand(sys.argv):
    THREAD_PROBE = thread_probe()


def host_env_ok(r: dict[str, Any]) -> bool:
    return (r.get("host_env") == HOST_ENV and r.get("host_env_before_numpy") is True
            and r.get("thread_probe") == FROZEN_THREAD_PROBE)  # fmt: skip


def observed_host_env() -> dict[str, str | None]:
    """The environment the process actually runs with, in the relative form of ``HOST_ENV``."""
    out: dict[str, str | None] = {}
    for k in HOST_ENV:
        v = os.environ.get(k)
        if k == "IONMC_CACHE_DIR" and v is not None:
            try:
                v = Path(v).relative_to(ROOT).as_posix()
            except ValueError:
                pass
        out[k] = v
    return out


def expected_argv(entry: dict[str, Any], rehearsal: bool) -> list[str]:
    """The canonical host invocation of a planned shard or of PROF-1 (signed in the run record)."""
    if entry["unit"] == "prof1":
        a = [HOST_PYTHON, DRIVER_REL, "prof1"]
    else:
        a = [HOST_PYTHON, DRIVER_REL, "shard", "--unit", entry["unit"], "--shard",
             str(entry["shard"])]  # fmt: skip
    return a + (["--rehearsal"] if rehearsal else [])


def _git_show(rel: str) -> bytes:
    """The bytes of ``rel`` at HEAD (never the worktree file)."""
    r = subprocess.run(["git", "show", f"HEAD:{rel}"], cwd=REPO_ROOT, capture_output=True,
                       check=False)  # fmt: skip
    if r.returncode != 0:
        raise SystemExit(f"refused: {rel} is not readable at HEAD")
    return r.stdout


def pinned_trust() -> dict[str, dict[str, str]]:
    """The trust map of the committed trust file at HEAD, and the check that the verifier modules
    on disk equal their HEAD blobs (so the verification is not run by edited code)."""
    for rel in VERIFIER_RELS:
        if (REPO_ROOT / rel).read_bytes() != _git_show(rel):
            raise SystemExit(f"refused: verifier module {rel} differs from its HEAD blob")
    data = json.loads(_git_show(TRUST_REL))
    return {sg: {e["key_id"]: e["public_key"] for e in ents} for sg, ents in data.items()}


def git_state() -> tuple[str, bool]:
    """``(HEAD sha, dirty)``; dirty = uncommitted changes under the code, the driver and the
    verification infrastructure (``DIRTY_PATHS``)."""
    sha = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True,
                         check=False).stdout.strip()  # fmt: skip
    st = subprocess.run(
        ["git", "status", "--porcelain", "--", *DIRTY_PATHS],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    ).stdout
    return sha, bool(st.strip())


def eff_digest(eff: Any) -> str:
    """sha256 of the FULL effective configuration summary (physics_extra, control, tallies, ...)
    without the keys that legitimately differ between a shard and the combined run (seed,
    n_histories, n_batches and the B-derived ``tallies.memory_bytes``)."""
    import copy

    d = copy.deepcopy(eff.summary())
    run = d.get("run")
    if isinstance(run, dict):
        for k in ("seed", "n_histories", "n_batches"):
            run.pop(k, None)
    for k in ("n_histories", "n_batches", "seed"):
        d.pop(k, None)
    if isinstance(d.get("tallies"), dict):  # derived from the batch count B
        d["tallies"].pop("memory_bytes", None)
    return hashlib.sha256(json.dumps(d, sort_keys=True, default=str).encode()).hexdigest()


def _loaded_table_id(eff: Any) -> str | None:
    return None if eff.ion_nuclear is None else str(eff.ion_nuclear.table.table_id)


def _sig(eff: Any) -> Any:
    """Channel-plan identity (kind, k, quantum, offset, size per channel) of a run."""
    plan = eff.channels
    if plan is None:
        return None
    return [[c.kind, int(c.k), repr(c.quantum), int(c.offset), int(c.size)] for c in plan.channels]


def _finish(eff: Any, parts: list[Any]) -> Any:
    """``run_transport``'s reduction of ``parts`` (tiling ``[0, N)``) and ``_assemble``."""
    import dataclasses

    from ionmc.simulation import _assemble
    from ionmc.transport.run import channel_columns, checked_merge_partials
    from ionmc.transport.tally import build_diagnostics

    sp = [p.meta["species_edep"] for p in parts if "species_edep" in p.meta]
    clean = [dataclasses.replace(p, meta={k: v for k, v in p.meta.items() if k != "species_edep"})
             for p in parts]  # fmt: skip
    raw = checked_merge_partials(
        clean, clean[-1].h1, len(eff.requested.scoring), channel_columns(eff),
        eff.nuclear is not None or eff.ion_nuclear is not None, eff.is_ion,
        eff.ion_nuclear is not None,
    )  # fmt: skip
    raw.diagnostics = build_diagnostics(clean, False, False, 0)
    raw.meta = {"workers": 1, "partials": [dict(p.meta) for p in clean]}
    if sp:
        raw.meta["species_edep"] = [sum(g) for g in zip(*sp, strict=True)]
    return _assemble(eff, raw)


def arrays_of(res: Any) -> dict[str, np.ndarray]:
    a: dict[str, np.ndarray] = {}
    for g in res.grids:
        a[f"{g.name}__energy"] = np.asarray(g.energy_mev, dtype=np.float64)
        a[f"{g.name}__batch_energy"] = np.asarray(g.batch_energy_mev, dtype=np.float64)
        for qn, q in g.quantities.items():
            a[f"{g.name}__q__{qn}__mean"] = np.asarray(q.mean, dtype=np.float64)
            a[f"{g.name}__q__{qn}__std"] = np.asarray(q.std, dtype=np.float64)
    return a


def _accounting(res: Any) -> dict[str, Any] | None:
    from ionmc import results

    if res.effective_config.ion_nuclear is None:
        return None
    acc = results._ion_nuclear_accounting(res)
    return {k: v for k, v in acc.items() if k != "path_terms"}


def run_shard(p: dict[str, Any], *, _unplanned_table: str | None = None,
              _unplanned_physics: dict[str, Any] | None = None,
              ) -> tuple[dict[str, Any], Any]:  # fmt: skip
    """Run one shard as the history range ``[0, n)`` of its own seed; ``(record, partial)``.  The
    table and physics are the frozen evidence configuration; the two underscore keywords exist for
    TESTS ONLY (to produce a consistently wrong record that the seal must refuse)."""
    from ionmc.config import validate
    from ionmc.transport import reference
    from ionmc.transport.run import run_range

    _require_run_campaign("shard")
    if frozen_cap() is None or reference.ION_GENERATION_CAP != frozen_cap():
        # the probe cap is capprobe-only; campaign 2 runs only after the A-7 freeze
        raise SystemExit("run_shard refused: A-7 is not frozen (cap) or the generation cap is not "
                         f"the frozen {frozen_cap()} (the probe override is reachable only "
                         "through `capprobe`)")  # fmt: skip
    require_a7_src_tree("run_shard")
    _require_run_campaign("shard")
    table_id = _unplanned_table or EVIDENCE_TABLE_ID
    physics_extra = dict(
        EVIDENCE_PHYSICS_EXTRA if _unplanned_physics is None else _unplanned_physics
    )
    cfg = build_config(p, p["n"], p["batches"], p["seed"], table_id, physics_extra)
    eff = validate(cfg)
    t0 = time.perf_counter()
    part = run_range(eff, 0, p["n"])
    wall = time.perf_counter() - t0
    res = _finish(eff, [part])
    eb = res.energy_balance
    rec: dict[str, Any] = {
        "plan": p, "n": p["n"], "wall_s": wall, "hist_per_s": p["n"] / wall,
        "initial_mev": float(eb.initial_mev), "valid": bool(res.valid), "sig": _sig(eff),
        "accounting": _accounting(res), "table_request": table_id,
        "table_id": _loaded_table_id(eff), "eff_digest": eff_digest(eff),
        "code_sha": git_state()[0], "dirty": git_state()[1],
        "physics_extra": physics_extra, "host_env": observed_host_env(),
        "host_env_before_numpy": HOST_ENV_APPLIED_BEFORE_NUMPY, "thread_probe": THREAD_PROBE,
        "effective_control": (res.effective_config.summary().get("nuclear") or {}).get(
            "nuclear_control", "none"),
    }  # fmt: skip
    return rec, part


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _mode(rehearsal: bool) -> str:
    return "rehearsal" if rehearsal else "evidence"


def generated_dir() -> Path:
    return ROOT / "validation" / "generated"


def host_records_dir() -> Path:
    return ROOT / ".ionmc-cache" / "host-run-records"


def partial_dir(rehearsal: bool) -> Path:
    """Where a host run writes its outputs (published by the runner to ``generated/RUN-*/``)."""
    return generated_dir() / "v3009" / _mode(rehearsal)


def summary_dir(rehearsal: bool) -> Path:
    return (
        (ROOT / ".ionmc-cache" / "v3009-rehearsal")
        if rehearsal
        else (ROOT / "validation" / "results" / "nuclear" / "v3-009")
    )


def write_partial(rec: dict[str, Any], part: Any, rehearsal: bool, out_dir: Path | None = None
                  ) -> Path:  # fmt: skip
    import pickle

    d = out_dir if out_dir is not None else partial_dir(rehearsal)
    d.mkdir(parents=True, exist_ok=True)
    p = rec["plan"]
    stem = f"{p['unit']}-s{p['shard']}"
    pkl = d / f"{stem}.pkl"
    pkl.write_bytes(pickle.dumps(part, protocol=4))  # trusted local data; digest-checked on load
    rec = {**rec, "pkl": pkl.name, "pkl_sha256": _sha(pkl)}
    rec["content_sha256"] = hashlib.sha256(
        json.dumps(rec, sort_keys=True, default=str).encode()
    ).hexdigest()
    (d / f"{stem}.json").write_text(json.dumps(rec, indent=1, default=str) + "\n")
    return d / f"{stem}.json"


def load_partial(
    path: Path, manifest: Mapping[str, str] | None = None
) -> tuple[dict[str, Any], Any]:
    """Load one partial.  The JSON and the pickle are each read ONCE; every comparison is made on
    these bytes, and only the same bytes are then parsed / deserialised.

    ``manifest``: the verified published manifest of the signed run, ``{key: sha256}`` with keys
    ``validation/generated/v3009/<directory of path>/<file name>``.  When given, both files must
    have their entry there.  Without it (local unsigned partials) only the record's digests apply."""
    import pickle

    def entry(name: str, data: bytes) -> None:
        if manifest is None:
            return
        key = f"validation/generated/v3009/{path.parent.name}/{name}"
        if manifest.get(key) != hashlib.sha256(data).hexdigest():
            raise SystemExit(f"partial {name}: sha256 differs from the signed run's manifest")

    raw = path.read_bytes()
    entry(path.name, raw)
    rec = json.loads(raw.decode("utf-8"))
    name = rec["pkl"]
    if manifest is not None and not (
        isinstance(name, str) and name not in ("", ".", "..") and Path(name).name == name
    ):
        raise SystemExit(f"partial {path.name}: the pickle name is not a plain file name")
    pkl = path.parent / name
    payload = pkl.read_bytes()
    entry(pkl.name, payload)
    if hashlib.sha256(payload).hexdigest() != rec["pkl_sha256"]:
        raise SystemExit(f"partial {pkl.name}: sha256 differs from its record (tampered)")
    body = {k: v for k, v in rec.items() if k != "content_sha256"}
    want = hashlib.sha256(json.dumps(body, sort_keys=True, default=str).encode()).hexdigest()
    if want != rec["content_sha256"]:
        raise SystemExit(f"partial {path.name}: record digest differs (tampered)")
    return rec, pickle.loads(payload)  # noqa: S301


def _embed(part: Any, j: int, n: int, b_s: int, b_t: int) -> Any:
    import dataclasses

    def pad(a: np.ndarray) -> np.ndarray:
        out = np.zeros((b_t, *a.shape[1:]), dtype=a.dtype)
        out[j * b_s : (j + 1) * b_s] = a
        return out

    meta = dict(part.meta)
    if "species_edep" in meta:
        meta["species_edep"] = [pad(x) for x in meta["species_edep"]]
    return dataclasses.replace(
        part, h0=j * n, h1=(j + 1) * n, edep=[pad(e) for e in part.edep], meta=meta,
        channel_acc=None if part.channel_acc is None else pad(part.channel_acc),
    )  # fmt: skip


def planned_unit(unit: str, rehearsal: bool) -> list[dict[str, Any]]:
    """The complete planned shard set of ``unit`` in slot order."""
    ps = sorted((p for p in (rehearsal_plan() if rehearsal else shard_plan()) if p["unit"] == unit),
                key=lambda p: p["shard"])  # fmt: skip
    if not ps:
        raise SystemExit(f"combine refused: unit {unit!r} is not in the plan")
    return ps


CONTRACT_PATHS = ("validation/plans", "decisions", "docs", "README.md")
PLAN_REL = "validation/plans/v3-009-acceptance.md"
DECISION_REL = "decisions/0047-ion-nuclear-fragmentation.md"
RESULTS_REL = "validation/results/nuclear/v3-009/"


def _git_is_ancestor(a: str, b: str) -> bool:
    return subprocess.run(["git", "merge-base", "--is-ancestor", a, b], cwd=ROOT,
                          capture_output=True, check=False).returncode == 0  # fmt: skip


def _git_diff_status(a: str, b: str, paths: tuple[str, ...] = ()) -> list[tuple[str, list[str]]]:
    """``git diff --no-renames --name-status a b`` as (status, [paths]) (no rename detection:
    a rename is a D plus an A)."""
    cmd = ["git", "diff", "--no-renames", "--name-status", a, b]
    if paths:
        cmd += ["--", *paths]
    r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=False)
    if r.returncode != 0:
        raise SystemExit(f"refused: git diff {a[:12]} {b[:12]} failed")
    out = []
    for line in r.stdout.splitlines():
        if line:
            st, *ps = line.split("\t")
            out.append((st, ps))
    return out


def _git_status(untracked: bool) -> list[str]:
    """``git status --porcelain`` lines: tracked changes only, or everything not ignored."""
    flag = "--untracked-files=all" if untracked else "--untracked-files=no"
    r = subprocess.run(["git", "status", "--porcelain", flag], cwd=ROOT, capture_output=True,
                       text=True, check=False)  # fmt: skip
    if r.returncode != 0:
        raise SystemExit("refused: git status failed")
    return [ln for ln in r.stdout.splitlines() if ln]


def _git_blob(sha: str, rel: str) -> str:
    r = subprocess.run(["git", "rev-parse", f"{sha}:{rel}"], cwd=ROOT, capture_output=True,
                       text=True, check=False)  # fmt: skip
    if r.returncode != 0:
        raise SystemExit(f"refused: {rel} does not exist at {sha[:12]}")
    return r.stdout.strip()


def _allowed_post_evidence(name: str, units: set[str], rehearsal: bool) -> bool:
    """Exactly the machine-generated artifacts: the ledger; in evidence mode the summaries of the
    planned units, the seal manifest and PROF-1 (rehearsal summaries / manifest live in
    ``.ionmc-cache`` and are never committed)."""
    ok = {LEDGER_REL}
    if not rehearsal:
        ok |= {f"{RESULTS_REL}summary-{u}.json" for u in units}
        ok |= {f"{RESULTS_REL}seal-manifest.json", f"{RESULTS_REL}prof1.json"}
    return name in ok


def check_seal_head(evidence_sha: str, what: str, units: set[str] | None = None,
                    rehearsal: bool = False) -> str:  # fmt: skip
    """Sealing needs the WHOLE tracked tree clean and no untracked file outside
    ``validation/generated/``; HEAD H must be the evidence sha S, or S an ancestor of H with
    ``git diff --no-renames --name-status S H`` limited to A / M / D of the allowed generated
    artifacts and the scientific contract (plans, decisions, docs, README) untouched.  Returns H."""
    head, dirty = git_state()
    tracked = _git_status(False)
    untracked = [ln[3:] for ln in _git_status(True) if ln.startswith("?? ")]
    stray = [q for q in untracked if not q.startswith("validation/generated/")]
    if dirty or tracked or stray:
        raise SystemExit(f"{what} refused: the tree is not clean "
                         f"({(tracked + stray)[:5] or 'code paths'})")  # fmt: skip
    if evidence_sha != head:
        if not _git_is_ancestor(evidence_sha, head):
            raise SystemExit(f"{what} refused: the evidence sha {evidence_sha[:12]} is not an "
                             f"ancestor of HEAD {head[:12]}")  # fmt: skip
        if units is None:
            units = {p["unit"] for p in (rehearsal_plan() if rehearsal else shard_plan())}
        bad = []
        for st, paths in _git_diff_status(evidence_sha, head):
            if st not in ("A", "M", "D") or not all(
                _allowed_post_evidence(q, units, rehearsal) for q in paths
            ):
                bad.append(f"{st} {' '.join(paths)}")
        if bad or _git_diff_status(evidence_sha, head, CONTRACT_PATHS):
            raise SystemExit(f"{what} refused: HEAD differs from the evidence sha outside the "
                             f"allowed generated artifacts: {bad[:5]}")  # fmt: skip
    return head


def check_clean_head(recs: list[dict[str, Any]], what: str, rehearsal: bool = False,
                     units: set[str] | None = None) -> str:  # fmt: skip
    """Every record carries the same clean evidence sha S; returns S after ``check_seal_head``."""
    shas = {r.get("code_sha") for r in recs}
    if len(shas) != 1 or any(r.get("dirty") for r in recs) or None in shas:
        raise SystemExit(f"{what} refused: the records differ in code sha / dirty flag")
    sha = next(iter(shas))
    check_seal_head(sha, what, units, rehearsal)  # units None: the COMPLETE plan of the mode
    return sha  # type: ignore[no-any-return]


def claimed_evidence_sha(plan: list[dict[str, Any]], rehearsal: bool, generated: Path) -> str:
    """The evidence sha the first planned artifact claims (the signed host record then has to
    agree with it, and every other artifact with the same one)."""
    first = next(p for p in plan if p["unit"] != "prof1")
    jp, _ = discover(generated, rehearsal, f"{first['unit']}-s{first['shard']}.json")
    sha = json.loads(jp.read_text()).get("code_sha")
    if not isinstance(sha, str) or len(sha) != 40:
        raise SystemExit("refused: the first partial carries no code sha")
    return sha


def _host_modules() -> tuple[Any, Any, Any]:
    for q in (REPO_ROOT, REPO_ROOT / "validation" / "scripts" / "ion_em"):
        if str(q) not in sys.path:
            sys.path.insert(0, str(q))
    import r2_io

    from infrastructure.experiment_v3 import attest
    from infrastructure.validation import host_run_records as hrr

    return attest, hrr, r2_io


def discover(generated: Path, rehearsal: bool, name: str,
             subdir: str | None = None) -> tuple[Path, str]:  # fmt: skip
    """The one published artifact ``generated/RUN-*/v3009/<mode>/<name>`` and its RUN id."""
    hits = sorted(generated.glob(f"RUN-*/v3009/{subdir or _mode(rehearsal)}/{name}"))
    if len(hits) != 1:
        what = "missing" if not hits else f"ambiguous ({len(hits)} runs)"
        raise SystemExit(f"refused: published artifact {name} is {what}")
    return hits[0], hits[0].relative_to(generated).parts[0]


def verify_host_run(rid: str, generated: Path, host_records: Path, sha: str,
                    argv: list[str]) -> tuple[dict[str, str], str]:  # fmt: skip
    """The signed host-run record of ``rid`` against the committed trust file and the published
    outputs; returns (published manifest files, sha256 of the record file)."""
    trust = pinned_trust()  # also pins the verifier modules to HEAD, before they are imported
    attest, hrr, r2_io = _host_modules()
    f = host_records / f"{rid}.json"
    if not f.is_file():
        raise SystemExit(f"refused: no host-run record for {rid}")
    raw = f.read_bytes()  # read once: the digest returned is of the bytes that are verified
    rec = json.loads(raw)
    try:
        digest, files = r2_io.published_manifest(generated.parent.parent, rid)
    except Exception as exc:  # noqa: BLE001  (RecordError of the reproducer)
        raise SystemExit(f"refused: published outputs of {rid} unreadable: {exc}") from exc
    del attest
    status, why = hrr.verify_run_record(rec, "V3-009", sha, rid, trust,
                                        expected_output_manifest_sha256=digest)  # fmt: skip
    if status != "verified":
        raise SystemExit(f"refused: host-run record {rid} is {status}: {why}")
    if rec.get("argv") != argv:
        raise SystemExit(f"refused: host run {rid} did not execute the planned command {argv}")
    ok = (rec.get("sha_after") == sha and rec.get("succeeded") is True
          and rec.get("exit_code") == 0 and rec.get("timed_out") is False
          and rec.get("dirty_before") is False and rec.get("dirty_after") is False
          and rec.get("committed_state_unchanged") is True)  # fmt: skip
    if not ok:
        raise SystemExit(f"refused: host run {rid} did not succeed cleanly on {sha[:12]}")
    return files, hashlib.sha256(raw).hexdigest()


def bind_artifacts(items: list[tuple[Path, str]], rehearsal: bool, generated: Path,
                   host_records: Path, sha: str, argv: list[str],
                   subdir: str | None = None,
                   manifests: dict[str, dict[str, str]] | None = None) -> dict[str, str]:  # fmt: skip
    """Every artifact's bytes equal its published-manifest entry of a verified signed run;
    returns {RUN id: sha256 of its record file}.  ``manifests``, if given, receives the verified
    published manifest of each run."""
    out: dict[str, str] = {}
    cache: dict[str, dict[str, str]] = {} if manifests is None else manifests
    for path, rid in items:
        if rid not in cache:
            cache[rid], out[rid] = verify_host_run(rid, generated, host_records, sha, argv)
        key = f"validation/generated/v3009/{subdir or _mode(rehearsal)}/{path.name}"
        if cache[rid].get(key) != _sha(path):
            raise SystemExit(f"refused: {path.name} differs from the published manifest of {rid}")
    return out


def load_shard(p: dict[str, Any], rehearsal: bool, generated: Path, host_records: Path,
               sha: str, verified: dict[str, str] | None = None,
               ) -> tuple[dict[str, Any], Any, str, dict[str, str]]:  # fmt: skip
    """Discover, bind (json AND pkl) and load the partial of planned shard ``p``.  ``verified``, if
    given, receives {file name: the manifest entry the loaded bytes of json and pkl equal}."""
    jp, rid = discover(generated, rehearsal, f"{p['unit']}-s{p['shard']}.json")
    pkl_name = json.loads(jp.read_text()).get("pkl")
    if not isinstance(pkl_name, str):
        raise SystemExit(f"refused: {jp.name} names no pickle")
    pp, rid2 = discover(generated, rehearsal, pkl_name)
    if rid2 != rid:
        raise SystemExit(f"refused: {jp.name} and {pkl_name} come from different runs")
    manifests: dict[str, dict[str, str]] = {}
    recs = bind_artifacts(
        [(jp, rid), (pp, rid)], rehearsal, generated, host_records, sha, expected_argv(p, rehearsal),
        manifests=manifests,
    )  # fmt: skip
    rec, part = load_partial(jp, manifests[rid])
    if verified is not None:
        for name in (jp.name, rec["pkl"]):  # both compared with these entries by load_partial
            verified[name] = manifests[rid][f"validation/generated/v3009/{jp.parent.name}/{name}"]
    return rec, part, rid, recs


def combine_unit(unit: str, rehearsal: bool = False, generated: Path | None = None,
                 host_records: Path | None = None,
                 planned: Callable[[str, bool], list[dict[str, Any]]] | None = None,
                 ) -> dict[str, Any]:  # fmt: skip
    """Bind the unit's planned partials to signed host runs, then combine them."""
    generated = generated if generated is not None else generated_dir()
    host_records = host_records if host_records is not None else host_records_dir()
    unit_plan = (planned or planned_unit)(unit, rehearsal)
    sha = claimed_evidence_sha(unit_plan, rehearsal, generated)
    gl = {p["unit"] for p in (rehearsal_plan() if rehearsal else shard_plan())} | {unit}
    check_seal_head(sha, "combine", gl, rehearsal)
    loaded, run_ids = [], {}
    for p in unit_plan:
        rec, part, rid, _ = load_shard(p, rehearsal, generated, host_records, sha)
        loaded.append((rec, part))
        run_ids[p["shard"]] = rid
    return combine(loaded, rehearsal, planned or planned_unit, run_ids, units=gl)


def combine(loaded: list[tuple[dict[str, Any], Any]], rehearsal: bool = False,
            planned: Callable[[str, bool], list[dict[str, Any]]] = planned_unit,
            run_ids: dict[int, str] | None = None, units: set[str] | None = None,
            ) -> dict[str, Any]:  # fmt: skip
    """Exact combine of the shards of one unit (``COMBINE_RULE``); ``run_ids`` (shard -> RUN id of
    the verified signed host run, from ``combine_unit``) is required.  Fail-closed: the shard set
    must equal the complete planned set of the unit (count and slots), every record's whole plan
    must equal its planned shard, the current clean HEAD must be the code sha of every record, and
    the table id, effective-configuration digest, physics options, channel-plan quanta / k and the
    combined run must agree."""
    from ionmc.config import validate

    recs = [r for r, _ in loaded]
    if not recs:
        raise SystemExit("combine refused: no shards")
    if (
        not run_ids
        or sorted(run_ids) != sorted(r["plan"]["shard"] for r in recs)
        or not all(isinstance(v, str) and v for v in run_ids.values())
    ):
        raise SystemExit("combine refused: the partials are not bound to signed host runs")
    if any(r["table_request"] != _evidence_table() or r["physics_extra"] != EVIDENCE_PHYSICS_EXTRA
           or not host_env_ok(r) for r in recs):  # fmt: skip
        raise SystemExit("combine refused: table request / physics options / host environment are "
                         "not the frozen evidence configuration")  # fmt: skip
    want = planned(recs[0]["plan"]["unit"], rehearsal)
    if sorted(r["plan"]["shard"] for r in recs) != [p["shard"] for p in want]:
        raise SystemExit(f"combine refused: the shard set is not the complete planned set "
                         f"({len(recs)} of {len(want)})")  # fmt: skip
    for r in recs:
        exp = want[r["plan"]["shard"]]
        if r["plan"] != exp:
            diff = sorted(k for k in exp if r["plan"].get(k) != exp[k])
            raise SystemExit(
                f"combine refused: shard {exp['shard']} differs from the plan in {diff}"
            )
        if r["effective_control"] != r["plan"]["control"]:
            raise SystemExit("combine refused: effective control differs from the plan's control")
    check_clean_head(recs, "combine", rehearsal, units)
    for k in ("table_id", "table_request", "code_sha", "eff_digest", "dirty", "physics_extra"):
        if any(r.get(k) != recs[0].get(k) for r in recs):
            raise SystemExit(f"combine refused: shards differ in {k}")
    if any(r["sig"] != recs[0]["sig"] for r in recs):
        raise SystemExit("combine refused: shards differ in channel-plan quanta / k")
    n, b_s, n_sh = recs[0]["n"], recs[0]["plan"]["batches"], len(recs)
    plan = {**recs[0]["plan"], "n": n * n_sh, "batches": b_s * n_sh}
    eff = _validate(build_config(plan, plan["n"], plan["batches"], recs[0]["plan"]["seed"],
                                 _evidence_table(), EVIDENCE_PHYSICS_EXTRA))  # fmt: skip
    if _loaded_table_id(eff) != recs[0]["table_id"] or eff_digest(eff) != recs[0]["eff_digest"]:
        raise SystemExit("combine refused: the combined run's table id / effective configuration "
                         "differ from the shards'")  # fmt: skip
    if _sig(eff) != recs[0]["sig"]:
        raise SystemExit(
            "combine refused: the combined run's channel plan differs from the shards'"
        )
    by_slot = sorted(loaded, key=lambda x: x[0]["plan"]["shard"])
    res = _finish(eff, [_embed(pt, j, n, b_s, b_s * n_sh) for j, (_, pt) in enumerate(by_slot)])
    cons5_gate(plan["unit"], _accounting(res), rehearsal)  # 0047 section 6: fail closed
    meta = {
        "n": plan["n"], "shards": n_sh, "plan": plan, "seeds": [r["plan"]["seed"] for r in recs],
        "run_ids": [run_ids[r["plan"]["shard"]] for r in recs], "combine_rule": COMBINE_RULE,
        "input_partial_digests": {r["pkl"]: r["pkl_sha256"] for r in recs},
        "table_id": recs[0]["table_id"], "code_sha": recs[0]["code_sha"],
        "dirty": recs[0]["dirty"], "eff_digest": recs[0]["eff_digest"],
        "initial_mev": float(res.energy_balance.initial_mev), "valid": bool(res.valid),
        "per_shard_counters": [r["accounting"]["cons5"]["counts"] for r in recs if r["accounting"]],
        "per_shard_cons5": [r["accounting"]["cons5"] for r in recs if r["accounting"]],
        "wall_s": float(sum(r["wall_s"] for r in recs)),
        "hist_per_s": float(plan["n"] / sum(r["wall_s"] for r in recs)),
        "effective_control": recs[0]["effective_control"], "accounting": _accounting(res),
    }  # fmt: skip
    return {"arrays": arrays_of(res), "meta": meta, "result": res}


def cons5_gate(unit: str, accounting: dict[str, Any] | None, rehearsal: bool) -> None:
    """Decision 0047 section 6: an evidence run fails closed on the CONS-5 counter bounds.  A unit
    whose assembled ``counters_summary.combined.within_bounds`` is False is refused (``combine`` and
    therefore ``ledger-bind``, before any summary is written); the rehearsal only prints the
    violations.  Units without counters (nuclear off) pass."""
    if accounting is None:
        return
    c = accounting["cons5"]
    if c["within_bounds"]:
        return
    msg = (f"unit {unit} violates the CONS-5 counter bounds (decision 0047 section 6): "
           + json.dumps(c["violations"], default=float))  # fmt: skip
    if rehearsal:
        print(f"WARNING (rehearsal, not refused): {msg}", file=sys.stderr)
        return
    raise SystemExit(f"combine refused: {msg}")


def summarise(comb: dict[str, Any]) -> dict[str, Any]:
    """Case summary (s7-design section 3), aggregates only, from the exactly combined result."""
    sys.path.insert(0, str(HERE))
    import v3009_observables as O  # noqa: N812

    a, m = comb["arrays"], comb["meta"]
    p = m["plan"]
    nz = a["idd__energy"].shape[-1]
    z = O.centres(nz, 1.0)
    curve = O.idd(a["idd__energy"])
    be = a["idd__batch_energy"]
    rows = be.reshape(be.shape[0], -1, be.shape[-1]).sum(axis=1)
    r80, r20, width = O.r80_r20(z, curve)
    r80_b = [O.distal_depth(z, r, 0.8) for r in rows]
    r80_sem, r80_nv = O.nan_sem(np.asarray(r80_b))
    out: dict[str, Any] = {
        "unit": p["unit"], "ion": p["ion"], "e_per_u": p["e_per_u"], "control": p["control"],
        "nuclear": p["nuclear"], "n": m["n"], "seeds": m["seeds"], "table_id": m["table_id"],
        "code_sha": m["code_sha"], "dirty": m["dirty"], "eff_digest": m["eff_digest"],
        "run_ids": m["run_ids"], "combine_rule": m["combine_rule"],
        "input_partial_digests": m["input_partial_digests"],
        "effective_control": m["effective_control"], "valid": m["valid"],
        "path_terms_rule": (m["accounting"] or {}).get("path_terms_rule"),
        "idd_mev_per_primary_1mm": curve.tolist(), "peak_mm": float(z[int(np.argmax(curve))]),
        "r80_mm": r80, "r20_mm": r20, "r20_minus_r80_mm": width,
        "r80_batch_se_mm": r80_sem,  # std(ddof=1) / sqrt(n_valid); NaN for n_valid < 2
        "r80_n_valid_batches": r80_nv,
        "tail_fractions_r80_plus_1_to_10cm": O.tail_fractions(z, curve, r80)
        if r80 == r80 else None,
        "throughput_hist_per_s": m["hist_per_s"], "wall_s": m["wall_s"],
    }  # fmt: skip
    for q in ("let_t", "let_d", "let_d_eps"):
        out[f"{q}_depth_curve_kev_um"] = _let5(a, q)
    if p["nuclear"]:
        zp = {"He": 2, "C": 6, "O": 8}[p["ion"]]
        flu = {zz: O.idd(a[f"flu__q__fz{zz}__mean"]) for zz in range(1, zp + 1)}
        out["fluence_per_z_2mm"] = {str(k): v.tolist() for k, v in flu.items()}
        out["survival_primary_zp"] = O.survival(flu[zp]).tolist()
        r80f = r80 if r80 == r80 else 0.0
        out["planes_per_z"] = {str(k): O.plane_values(v, r80f, 2.0) for k, v in flu.items()}
        x = O.centres(20, 5.0) - 50.0
        lat = {}
        for zz in (1, 2):
            m2 = O.lateral_second_moment(a[f"lat__q__lz{zz}__mean"], x, x)
            lat[str(zz)] = [float(m2[O.plane_index(r80f, f, 2.0, m2.size)]) for f in (0.5, 0.95)]
        out["lateral_second_moment_mm2_z1_z2_at_0p5_0p95_r80"] = lat
        acc = m["accounting"]
        out["sr1"] = {k: acc[k] for k in ("kappa_z1", "M_p_estimate", "M_d_estimate",
                                          "M_t_estimate", "M_estimate")}  # fmt: skip
        out["counters_summary"] = {"combined": acc["cons5"], "per_shard": m["per_shard_cons5"]}
    return out


def _let5(a: dict[str, np.ndarray], q: str) -> list[float]:
    sys.path.insert(0, str(HERE))
    import warnings

    from let5_curve import let_d_depth_curve

    g = SimpleNamespace(quantities={q: SimpleNamespace(mean=a[f"idd__q__{q}__mean"])})
    with warnings.catch_warnings():  # a depth bin without a positive voxel is NaN by definition
        warnings.filterwarnings("ignore", message="Mean of empty slice", category=RuntimeWarning)
        return [float(v) for v in let_d_depth_curve(SimpleNamespace(grids=[g]), q, 0)]


# ---------------------------------------------------------------------------------- subcommands
def _find(unit: str) -> list[dict[str, Any]]:
    ps = [p for p in shard_plan() if p["unit"] == unit]
    if not ps:
        raise SystemExit(f"unknown unit {unit!r}")
    return ps


def _unit_plan(unit: str, shard: int, rehearsal: bool, n: int | None) -> dict[str, Any]:
    if rehearsal:
        ps = [p for p in rehearsal_plan() if p["unit"] == unit and p["shard"] == shard]
        if not ps:
            raise SystemExit(f"rehearsal: no shard {shard} of unit {unit!r}")
        p = dict(ps[0])
    else:
        ps = [p for p in _find(unit) if p["shard"] == shard]
        if not ps:
            raise SystemExit(f"{unit}: shard {shard} is not planned")
        p = dict(ps[0])
    if n is not None:
        p["n"] = n
    if p["n"] % p["batches"]:
        p["batches"] = 1 if p["n"] % 2 else 2
    return p


REHEARSAL_STEPS = (
    "shard --unit <u> --shard <i> --rehearsal (every unit, both shards)",
    "combine --unit <u> --rehearsal (every unit; writes summary-<u>.json; no step needs an "
    "externally set cache directory: the driver freezes IONMC_CACHE_DIR under the worktree)",
    "prof1 --rehearsal (the planned workload; seed of the last entry)",
    "ledger-bind --rehearsal (at the evidence sha S: verifies the runs, writes the ledger and "
    "the summaries; commit -> T)",
    "manifest --rehearsal (at T: whole tree clean, S an ancestor of T, only the ledger (and, in "
    "evidence mode, the planned summaries, seal manifest and prof1.json) changed since S; plans, "
    "decisions and docs untouched; records evidence_sha = S, seal_sha = T; commit it)",
    "project --rehearsal-summaries summary-*.json",
)
PROF1_KEYS = ("plan", "seed", "n", "code_sha", "dirty", "table_request", "table_id", "eff_digest",
              "physics_extra", "host_env", "host_env_before_numpy", "thread_probe", "wall_s",
              "hist_per_s", "total_s",
              "top25_cumulative")  # fmt: skip


def prof1_record(rec: dict[str, Any], rows: list[dict[str, Any]], total_s: float,
                 phases: dict[str, float]) -> dict[str, Any]:  # fmt: skip
    """``prof1.json``: the planned entry and the full lineage of the profiled run plus the
    measured fields."""
    out = {k: rec[k] for k in ("plan", "code_sha", "dirty", "table_request", "table_id",
                               "eff_digest", "physics_extra", "host_env", "host_env_before_numpy",
                               "thread_probe", "wall_s",
                               "hist_per_s")}  # fmt: skip
    out.update(seed=rec["plan"]["seed"], n=rec["plan"]["n"], unit="O 400 main-run tallies",
               total_s=total_s, top25_cumulative=rows, phase_tottime_s_of_top25=phases)  # fmt: skip
    return out


LINEAGE_KEYS = (
    "table_id",
    "code_sha",
    "eff_digest",
    "dirty",
    "plan",
    "pkl",
    "pkl_sha256",
    "host_env",
    "host_env_before_numpy",
    "thread_probe",
)


def ledger_bind(rehearsal: bool, plan: list[dict[str, Any]] | None = None,
                generated: Path | None = None, host_records: Path | None = None,
                ledger_path: Path | None = None) -> dict[str, Any]:  # fmt: skip
    """At a clean HEAD after the host runs: the ledger with every planned shard and PROF-1 seed
    marked ``consumed`` with the RUN id, host-record digest and code sha of its VERIFIED run (the
    same chain as the seal).  Returns the new document; the CLI rewrites the file."""
    plan = plan if plan is not None else (rehearsal_plan() if rehearsal else shard_plan())
    generated = generated if generated is not None else generated_dir()
    host_records = host_records if host_records is not None else host_records_dir()
    ledger_path = ledger_path if ledger_path is not None else ROOT / LEDGER_REL
    sha, dirty = git_state()
    if dirty:
        raise SystemExit("ledger-bind refused: the tree is dirty")
    doc = json.loads(ledger_path.read_text())
    by_seed = {e["seed"]: e for e in doc["entries"]}
    for p in plan:
        name = "prof1.json" if p["unit"] == "prof1" else f"{p['unit']}-s{p['shard']}.json"
        jp, rid = discover(generated, rehearsal, name)
        items = [(jp, rid)]
        if p["unit"] != "prof1":
            pkl = json.loads(jp.read_text()).get("pkl")
            if not isinstance(pkl, str):
                raise SystemExit(f"ledger-bind refused: {name} names no pickle")
            pp, rid2 = discover(generated, rehearsal, pkl)
            if rid2 != rid:
                raise SystemExit(f"ledger-bind refused: {name} and {pkl} come from different runs")
            items.append((pp, rid))
        rsha = bind_artifacts(items, rehearsal, generated, host_records, sha,
                              expected_argv(p, rehearsal))  # fmt: skip
        e = by_seed.get(p["seed"])
        if e is None or e.get("unit") != p["unit"] or e.get("shard") != p["shard"]:
            raise SystemExit(f"ledger-bind refused: seed {p['seed']} is not a ledger entry of "
                             f"{p['unit']} shard {p['shard']}")  # fmt: skip
        e.update(status="consumed", run_id=rid, host_record_sha256=rsha[rid], code_sha=sha)
    return doc


def check_ledger(plan: list[dict[str, Any]], run_ids: dict[str, str]) -> str:
    """The seed ledger AT HEAD (the on-disk bytes must equal it) must list every planned shard and
    PROF-1 seed as consumed by the verified run; returns the sha256 of the HEAD blob."""
    head = _git_show(LEDGER_REL)
    if (ROOT / LEDGER_REL).read_bytes() != head:
        raise SystemExit("manifest refused: the seed ledger on disk differs from HEAD")
    by_seed = {e["seed"]: e for e in json.loads(head)["entries"]}
    for p in plan:
        key = "prof1" if p["unit"] == "prof1" else f"{p['unit']}-s{p['shard']}"
        e = by_seed.get(p["seed"])
        if (e is None or e.get("status") != "consumed" or e.get("unit") != p["unit"]
                or e.get("shard") != p["shard"]
                or e.get("run_id") != run_ids.get(key)):  # fmt: skip
            raise SystemExit(f"manifest refused: seed {p['seed']} ({key}) is not consumed by the "
                             "verified run in the committed ledger")  # fmt: skip
    return hashlib.sha256(head).hexdigest()


def make_manifest(
    rehearsal: bool,
    plan: list[dict[str, Any]] | None = None,
    generated: Path | None = None,
    host_records: Path | None = None,
    summaries: Path | None = None,
) -> dict[str, Any]:
    """Fail-closed seal manifest.  The inventory is the plan: every planned shard is DISCOVERED as
    ``generated/RUN-*/v3009/<mode>/<unit>-s<i>.{json,pkl}`` (exactly one run), its bytes bound to
    the published manifest of a signed, verified host-run record of the current clean HEAD
    (``verify_host_run``), loaded with ``load_partial`` (pkl sha256 and record digest), checked for
    lineage (whole plan equal to the planned shard; table request, physics options, effective
    configuration digest and loaded table id equal to the frozen evidence configuration RECOMPUTED
    from the planned entry); every unit needs a summary that agrees with its partials (input
    digests, seeds, table id, code sha, digest, ``valid`` present); PROF-1 needs the same binding
    and its own planned-entry checks.  Anything missing, ambiguous or unsigned refuses."""
    from ionmc.config import validate

    plan = plan if plan is not None else (rehearsal_plan() if rehearsal else shard_plan())
    generated = generated if generated is not None else generated_dir()
    host_records = host_records if host_records is not None else host_records_dir()
    summaries = summaries if summaries is not None else summary_dir(rehearsal)
    shards = [p for p in plan if p["unit"] != "prof1"]
    prof = [p for p in plan if p["unit"] == "prof1"]
    sha = claimed_evidence_sha(plan, rehearsal, generated)  # S; the signed records must agree
    seal_sha = check_seal_head(sha, "manifest", {p["unit"] for p in shards}, rehearsal)  # H
    digests: dict[str, tuple[str, str | None]] = {}

    def expect(p: dict[str, Any]) -> tuple[str, str | None]:
        """Recompute (eff digest, loaded table id) of a planned entry (cached: seed-independent)."""
        key = json.dumps({k: v for k, v in p.items() if k not in ("shard", "seed", "k")},
                         sort_keys=True)  # fmt: skip
        if key not in digests:
            eff = _validate(build_config(p, p["n"], p["batches"], p["seed"], _evidence_table(),
                                         EVIDENCE_PHYSICS_EXTRA))  # fmt: skip
            digests[key] = (eff_digest(eff), _loaded_table_id(eff))
        return digests[key]

    def bound(what: str, r: dict[str, Any], p: dict[str, Any]) -> None:
        dg, tid = expect(p)
        if (r.get("table_request") != _evidence_table()
                or r.get("physics_extra") != EVIDENCE_PHYSICS_EXTRA
                or not host_env_ok(r)
                or r.get("eff_digest") != dg or r.get("table_id") != tid):  # fmt: skip
            raise SystemExit(f"manifest refused: {what} differs from the recomputed frozen "
                             "evidence configuration (table / physics options / effective "
                             "configuration)")  # fmt: skip

    recs: dict[tuple[str, int], dict[str, Any]] = {}
    parts: dict[tuple[str, int], Any] = {}
    recorded: dict[str, str] = {}  # digests of the verified bytes (never a later read)
    run_ids: dict[str, str] = {}
    host: dict[str, str] = {}
    for p in shards:
        entries: dict[str, str] = {}
        rec, _part, rid, rsha = load_shard(
            p, rehearsal, generated, host_records, sha, verified=entries
        )
        name = f"{p['unit']}-s{p['shard']}"
        if any(k not in rec for k in LINEAGE_KEYS) or rec["plan"] != p:
            raise SystemExit(f"manifest refused: {name}.json lacks lineage fields or its plan "
                             "differs from the planned shard")  # fmt: skip
        bound(f"{name}.json", rec, p)
        recs[(p["unit"], p["shard"])] = rec
        parts[(p["unit"], p["shard"])] = _part
        run_ids[name] = rid
        host.update(rsha)
        recorded.update({f"{rid}/{n}": v for n, v in entries.items()})
    if any(r.get("dirty") or r.get("code_sha") != sha for r in recs.values()):
        raise SystemExit("manifest refused: a record's code sha / dirty flag differs from the "
                         f"evidence sha {sha[:12]}")  # fmt: skip
    tids = {r["table_id"] for r in recs.values() if r["plan"]["nuclear"]}
    if len(tids) > 1:
        raise SystemExit(f"manifest refused: partials differ in table id {sorted(tids)}")
    for u in sorted({p["unit"] for p in shards}):
        f = summaries / f"summary-{u}.json"
        if not f.is_file():
            raise SystemExit(f"manifest refused: missing summary {f.name}")
        raw = f.read_bytes()  # read once: compared and recorded
        sm = json.loads(raw)
        ids = {q["shard"]: run_ids[f"{u}-s{q['shard']}"] for q in shards if q["unit"] == u}
        comb = combine(
            [(recs[(u, q)], parts[(u, q)]) for q in sorted(ids)], rehearsal,
            lambda unit, _r: sorted((q for q in shards if q["unit"] == unit),
                                    key=lambda q: q["shard"]), ids,
            {q["unit"] for q in shards})  # fmt: skip
        canon = lambda d: json.dumps(d, sort_keys=True, default=float)  # noqa: E731
        sm_new = summarise(comb)
        if sm_new.get("valid") is not True or sm.get("valid") is not True:
            raise SystemExit(f"manifest refused: unit {u} is not valid (the seal carries no "
                             "invalid evidence)")  # fmt: skip
        if canon(sm) != canon(sm_new):
            raise SystemExit(f"manifest refused: summary {f.name} differs from the summary "
                             "recomputed from the verified partials")  # fmt: skip
        recorded[f"summary/{f.name}"] = hashlib.sha256(raw).hexdigest()
    seeds = [r["plan"]["seed"] for r in recs.values()]
    if prof:
        pp, rid = discover(generated, rehearsal, "prof1.json")
        manifests: dict[str, dict[str, str]] = {}
        host.update(
            bind_artifacts(
                [(pp, rid)],
                rehearsal,
                generated,
                host_records,
                sha,
                expected_argv(prof[0], rehearsal),
                manifests=manifests,
            )
        )
        raw = pp.read_bytes()  # read once: compared with the entry and parsed
        entry = manifests[rid].get(f"validation/generated/v3009/{_mode(rehearsal)}/{pp.name}")
        if entry != hashlib.sha256(raw).hexdigest():
            raise SystemExit(f"manifest refused: {pp.name} differs from the published manifest")
        pj = json.loads(raw)
        if (any(k not in pj for k in PROF1_KEYS) or pj["plan"] != prof[0]
                or pj["seed"] != prof[0]["seed"] or pj["n"] != prof[0]["n"]
                or pj["dirty"] or pj["code_sha"] != sha or not pj["eff_digest"]
                or (tids and {pj["table_id"]} != tids)):  # fmt: skip
            raise SystemExit("manifest refused: prof1.json is not bound to the planned PROF-1 "
                             "entry and the current clean code / table")  # fmt: skip
        bound("prof1.json", pj, prof[0])
        run_ids["prof1"] = rid
        recorded[f"{rid}/prof1.json"] = entry
        seeds.append(prof[0]["seed"])
    if seeds != [p["seed"] for p in plan if p["unit"] != "prof1"] + [p["seed"] for p in prof]:
        raise SystemExit("manifest refused: the verified seeds differ from the plan's")
    return {
        "code_sha": sha,
        "evidence_sha": sha,
        "seal_sha": seal_sha,
        "plan_blob": _git_blob(sha, PLAN_REL),
        "decision_blob": _git_blob(sha, DECISION_REL),
        "dirty": False,
        "table_id": next(iter(tids)) if tids else None,
        "table_request": _evidence_table(),
        "seeds": seeds,
        "run_ids": run_ids,
        "host_records": host,
        "ledger_sha256": check_ledger(plan, run_ids),
        "digests": dict(sorted(recorded.items())),
    }


def write_summary(unit: str, rehearsal: bool, generated: Path | None = None,
                  host_records: Path | None = None) -> Path:  # fmt: skip
    """Combine the unit's verified partials and write ``summary-<unit>.json``."""
    sm = summarise(combine_unit(unit, rehearsal, generated, host_records))
    out_dir = summary_dir(rehearsal)
    out_dir.mkdir(parents=True, exist_ok=True)
    f = out_dir / f"summary-{unit}.json"
    f.write_text(json.dumps(sm, indent=1, default=float) + "\n")
    return f


# ------------------------------------------------------------------------- A-7(iii) cap probe
FROZEN_GENERATION_CAP = 3
"""The frozen ``reference.ION_GENERATION_CAP`` of the campaign-1 (sealed, verification-only)
records; the campaign-2 value is ``A7_FROZEN_CAP`` (see ``frozen_cap``)."""
A7_PARTITION_FEASIBILITY_BUILDER: str | None = "ionmc-nuclear-ion-builder-5"
"""``ion_build.BUILDER_VERSION`` of the A-7(ii) partition-feasibility commit (set by that commit);
``capprobe`` refuses until it equals ``ionmc.nuclear.ion_build.BUILDER_VERSION``."""
A7_FROZEN_CAP: int | None = 6
"""The campaign-2 generation cap, entered by the dated A-7 freeze note after the probe; campaign-2
``shard`` / ``prof1`` refuse until it is set and equals ``reference.ION_GENERATION_CAP``."""
A7_FROZEN_SRC_TREE: str | None = "2bcd4b15918a8fb567dbc4c53e5b6c338983b793"
"""``git rev-parse HEAD:src/ionmc`` of the probed code, entered with ``A7_FROZEN_CAP`` by the dated
A-7 freeze note; campaign-2 ``shard`` / ``prof1`` refuse unless both are set and the tree equals
HEAD's (any transport-code change after the probe requires a new probe)."""
A7_FROZEN_PROBE_SHA256: str | None = "d4aab598687c8e47fe145ac923aca1a71ba8ff7cf3e8b96d4ef72a1273c638a1"
"""sha256 of the committed ``cap-probe.json`` (``CAPPROBE_SUMMARY_REL``), entered by the dated A-7
freeze note; campaign-2 ``shard`` / ``prof1`` refuse unless it is set and matches the file."""
A7_FROZEN_INPUTS_SHA256: str | None = "773a0554a4543426d79713b460c0efff15c770b332d6a630c28b38affe0c02a5"
"""``driver_inputs_digest()`` of the probed driver inputs, entered by the dated A-7 freeze note;
campaign-2 ``shard`` / ``prof1`` refuse unless it is set and equals the digest recomputed now and
the committed summary's ``inputs_digest``."""
A7_FROZEN_REBIND_SHA256: str | None = "8fb8fe26c7182cfecf4cece5d140ef6fd0eb9d362e67a8ca1f8529e40d700a14"
"""sha256 of the committed ``cap-probe-rebinding.json`` (``REBIND_REL``): set only when the driver
inputs digest changed after the probe by a dated re-binding transition (decision 0047 (iii), A-7
re-binding).  Then ``A7_FROZEN_INPUTS_SHA256`` is the digest ending the chain."""
REBIND_REL = "validation/results/nuclear/v3-009/cap-probe-rebinding.json"
CAPPROBE_ROW = 13
CAPPROBE_N = 10_000
CAPPROBE_SHARDS = 4  # per case; all required, summed per case (memory budget at 50 per batch)
CAPPROBE_N_SHARD = CAPPROBE_N // CAPPROBE_SHARDS  # 2500 histories = 50 batches per shard
CAPPROBE_SHARD_K_STRIDE = 20  # shard s: k + 20 s (k = 20 + i + 20 s <= 98 < 100)
CAPPROBE_CAP_K_STRIDE = 20  # cap c: k = i + 20 (c - 5); the seed formula is kept for cap 6
CAPPROBE_K_CAP_BASE = 5
CAPPROBE_CHOICES = (6,)  # revision 2: the genealogy maximum only
CAPPROBE_BOUND = 1e-3  # = CONS5_BOUNDS["generation_cap_overflow"] (asserted in the tests)
CAPPROBE_POINT_MARGIN = 5e-4  # the mean must be <= half the CONS-5 bound
CAPPROBE_SIZING_NS = (3000, 5000, 10000, 20000)
CAPPROBE_SIZING_REPLICATES = 2000
CAPPROBE_SIZING_SEED = 20901300
CAPPROBE_SIZING_PMAX = 0.01
CAPPROBE_CASES: tuple[tuple[int, str, float, bool], ...] = (
    *((c, ion, e, c >= 11) for c, (ion, e) in CASES.items()),
    (16, "He", 150.0, False), (17, "C", 250.0, False), (18, "O", 200.0, False),
    (19, "He", 150.0, True), (20, "C", 250.0, True), (21, "O", 200.0, True),
)  # fmt: skip
"""Every frozen case 1-13 and the blind cases 16-21 (19-21 on the 2 cm slab), index i = list
position."""
CAPPROBE_LEDGER_REL = "validation/results/nuclear/v3-009/cap-probe-ledger.json"
CAPPROBE_SUMMARY_REL = "validation/results/nuclear/v3-009/cap-probe.json"
_CAPPROBE_ACTIVE = False


def frozen_cap() -> int | None:
    """The generation cap a ``run_shard`` must run at: ``FROZEN_GENERATION_CAP`` for campaign 1
    (verification only) and ``A7_FROZEN_CAP`` (None until the A-7 freeze) for campaign 2."""
    return FROZEN_GENERATION_CAP if CAMPAIGN == 1 else A7_FROZEN_CAP


def require_a7_frozen(what: str) -> None:
    """Campaign-2 ``shard`` / ``prof1`` refuse until the A-7 cap is frozen in this module and is
    the engine's cap (fail closed)."""
    from ionmc.transport import reference

    cap = frozen_cap()
    if cap is None or reference.ION_GENERATION_CAP != cap:
        raise SystemExit(f"{what} refused: A-7 is not frozen (cap)")
    require_a7_src_tree(what)
    require_a7_probe_binding(what, cap)


_FROZEN_LINE = re.compile(r"^(A7_FROZEN_\w+)(\s*:[^=\n]*)?=.*$", re.MULTILINE)


def normalized_driver_source(text: str) -> str:
    """``text`` with the value of every module-level ``A7_FROZEN_*`` assignment replaced by a
    placeholder, so that entering the four freeze constants does not change the digest."""
    return _FROZEN_LINE.sub(lambda m: f"{m.group(1)}{m.group(2) or ''}= <FROZEN>", text)


def _ns(mod: Any) -> dict[str, Any]:
    """The namespace of ``mod`` (a driver module, e.g. the driver at the probe SHA) or this one."""
    return vars(mod) if mod is not None else globals()


def driver_inputs_digest(mod: Any = None, tree: str | None = None) -> str:
    """sha256 of the canonical JSON of the complete normalized driver source and the canonical
    campaign plans.  It binds the complete normalized driver source and the canonical campaign
    plans (controls, nuclear/thin modes, history plans, seeds); any driver change after the probe
    other than entering the freeze constants invalidates the freeze and requires a new probe or
    the dated re-binding transition (``physics_inputs_digest``, ``capprobe_rebind``).  ``mod``
    selects another driver module (its own source and plans); the ``src/ionmc`` tree is HEAD's
    unless ``tree`` names another one (the source-transition verification of a from-SHA)."""
    g = _ns(mod)
    text = Path(g["__file__"]).read_text(encoding="utf-8")
    doc = {"driver_source": g["normalized_driver_source"](text),
           "shard_plan": g["shard_plan"](), "rehearsal_plan": g["rehearsal_plan"](),
           "capprobe_plan": g["capprobe_plan"](), "table": g["EVIDENCE_TABLE_ID"],
           "physics_extra": g["EVIDENCE_PHYSICS_EXTRA"], "stopping": "bethe-ionmc-v3",
           "src_ionmc_tree": tree or git_src_tree()}  # fmt: skip
    blob = json.dumps(doc, sort_keys=True, default=str)
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


def _unit_physics(plan: list[dict[str, Any]]) -> list[list[Any]]:
    """The physics tuple of every planned shard (seed, row and k excluded), sorted; EVERY unit,
    the blind ones included (no unit filter: a later change of a blind unit's histories, batches,
    energy, control, nuclear mode or slab changes the digest)."""
    rows = [[p["unit"], p["ion"], p["e_per_u"], p["control"], p["nuclear"], p["thin"], p["n"],
             p["batches"]] for p in plan]  # fmt: skip
    return sorted(rows, key=repr)


def _units_physics(plan: list[dict[str, Any]]) -> dict[str, list[list[Any]]]:
    """``_unit_physics`` grouped by unit."""
    out: dict[str, list[list[Any]]] = {}
    for row in _unit_physics(plan):
        out.setdefault(row[0], []).append(row)
    return out


def core_physics_digest(mod: Any = None, tree: str | None = None) -> str:
    """sha256 of the canonical JSON of every non-plan PHYSICS input: the ``src/ionmc`` tree, table
    id, physics options, stopping id, ``build_config`` source, the geometry/case constants and
    the complete cap-probe plan.  ``mod`` and ``tree`` as in ``driver_inputs_digest``."""
    g = _ns(mod)
    geometry = {k: g[k] for k in ("ION", "CASES", "CONTROLS", "N_SHARD_MAIN", "N_SHARD_THIN",
                                  "CAMPAIGN2_HISTORIES_PER_BATCH")}  # fmt: skip
    doc = {"src_ionmc_tree": tree or git_src_tree(), "table": g["EVIDENCE_TABLE_ID"],
           "physics_extra": g["EVIDENCE_PHYSICS_EXTRA"], "stopping": "bethe-ionmc-v3",
           "build_config_source": inspect.getsource(g["build_config"]), "geometry": geometry,
           "capprobe_plan": g["capprobe_plan"]()}  # fmt: skip
    blob = json.dumps(doc, sort_keys=True, default=str)
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


def physics_inputs_digest(mod: Any = None, tree: str | None = None) -> str:
    """sha256 of the canonical JSON of every PHYSICS input of the campaign-2 runs and of the cap
    probe: the ``core_physics_digest`` and the per-unit physics tuples (ion, E/u, control,
    nuclear, thin, N, batches) of EVERY unit of the evidence and rehearsal plans, blind units
    included.  Seeds, rows and k are excluded (a seed-row correction is not a physics change).
    ``mod`` and ``tree`` as in ``driver_inputs_digest``."""
    g = _ns(mod)
    doc = {"core": core_physics_digest(mod, tree),
           "evidence_physics": _unit_physics(g["shard_plan"]()),
           "rehearsal_physics": _unit_physics(g["rehearsal_plan"]())}  # fmt: skip
    blob = json.dumps(doc, sort_keys=True, default=str)
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


def _plan_entries(plan: list[dict[str, Any]]) -> list[tuple[Any, ...]]:
    """Every planned shard as its full physics entry (unit, shard, ion, e_per_u, control, nuclear,
    thin, n, batches), sorted; the multiset the re-binding validator compares."""
    return sorted(((p["unit"], p["shard"], p["ion"], p["e_per_u"], p["control"], p["nuclear"],
                    p["thin"], p["n"], p["batches"]) for p in plan), key=repr)  # fmt: skip


def _full_entries(plan: list[dict[str, Any]]) -> list[tuple[Any, ...]]:
    """Every planned shard as (unit, shard, r, k, seed, ion, e_per_u, control, nuclear, thin, n,
    batches), sorted; seeds, rows and k included (the seed-complete re-binding comparison)."""
    return sorted(((p["unit"], p["shard"], p["r"], p["k"], p["seed"], p["ion"], p["e_per_u"],
                    p["control"], p["nuclear"], p["thin"], p["n"], p["batches"])
                   for p in plan), key=repr)  # fmt: skip


def _blind_seeds(plan: list[dict[str, Any]]) -> list[tuple[Any, ...]]:
    """The blind units' (unit, shard, r, k, seed) tuples, sorted by repr."""
    return sorted(((p["unit"], p["shard"], p["r"], p["k"], p["seed"]) for p in plan
                   if p["unit"] in BLIND_UNITS), key=repr)  # fmt: skip


def _blind_entries(plan: list[dict[str, Any]]) -> list[tuple[Any, ...]]:
    """``_plan_entries`` restricted to the blind units."""
    return [e for e in _plan_entries(plan) if e[0] in BLIND_UNITS]


def _require_canonical_blind(what: str, plan: list[dict[str, Any]],
                             rehearsal: list[dict[str, Any]]) -> None:  # fmt: skip
    """The blind units of the evidence and rehearsal plans equal the frozen canonical sets exactly
    (all six units, shard counts, histories, batches, physics)."""
    if _blind_entries(plan) != sorted(CANONICAL_BLIND_EVIDENCE, key=repr) \
            or _blind_entries(rehearsal) != sorted(CANONICAL_BLIND_REHEARSAL, key=repr):  # fmt: skip
        raise SystemExit(f"{what} refused: the blind units differ from the frozen canonical blind "
                         "plans (units, shard counts, histories, batches)")  # fmt: skip
    if _blind_seeds(plan) != sorted(CANONICAL_BLIND_SEEDS_EVIDENCE, key=repr) \
            or _blind_seeds(rehearsal) != sorted(CANONICAL_BLIND_SEEDS_REHEARSAL, key=repr):  # fmt: skip
        raise SystemExit(f"{what} refused: the blind units' (row, k, seed) differ from the frozen "
                         "canonical blind seeds")  # fmt: skip
    if _seed_map(plan) != list(CANONICAL_SEEDS_EVIDENCE) \
            or _seed_map(rehearsal) != list(CANONICAL_SEEDS_REHEARSAL):  # fmt: skip
        raise SystemExit(f"{what} refused: the plan seeds differ from the frozen canonical seed "
                         "maps")  # fmt: skip


def require_a7_probe_binding(what: str, cap: int, summary_path: Path | None = None,
                             rebind_path: Path | None = None) -> None:  # fmt: skip
    """Campaign 2 only: the committed ``cap-probe.json`` is the frozen one (sha256), carries the
    frozen cap and ``src/ionmc`` tree (also HEAD's), and the driver inputs are bound: EITHER its
    ``inputs_digest`` equals ``A7_FROZEN_INPUTS_SHA256`` and the digest recomputed now, OR
    ``A7_FROZEN_REBIND_SHA256`` pins the committed re-binding chain, which starts at the probe's
    digest, is continuous, ends at the frozen and recomputed digest, and whose every link carries
    the physics digest recomputed now (no physics input changed since the probe)."""
    if CAMPAIGN == 1:
        return
    if A7_FROZEN_PROBE_SHA256 is None or A7_FROZEN_INPUTS_SHA256 is None:
        raise SystemExit(f"{what} refused: A-7 is not frozen (probe summary / inputs digest)")
    path = summary_path if summary_path is not None else ROOT / CAPPROBE_SUMMARY_REL
    if not path.is_file():
        raise SystemExit(f"{what} refused: the committed cap-probe.json is missing")
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != A7_FROZEN_PROBE_SHA256:
        raise SystemExit(f"{what} refused: cap-probe.json differs from the frozen sha256")
    doc = json.loads(raw)
    if not (doc.get("n_cap") == A7_FROZEN_CAP == cap):
        raise SystemExit(f"{what} refused: cap-probe.json n_cap differs from the frozen cap")
    now = driver_inputs_digest()
    if not (doc.get("inputs_digest") == A7_FROZEN_INPUTS_SHA256 == now):
        _require_rebind_chain(what, doc.get("inputs_digest"), now,
                              rebind_path)  # fmt: skip
    if not (doc.get("src_ionmc_tree") == A7_FROZEN_SRC_TREE == git_src_tree()):
        raise SystemExit(f"{what} refused: cap-probe.json src/ionmc tree differs from the frozen "
                         "tree / HEAD")  # fmt: skip
    _require_canonical_blind(what, shard_plan(), rehearsal_plan())


def _require_rebind_chain(what: str, probe_digest: str | None, now: str,
                          rebind_path: Path | None) -> None:  # fmt: skip
    """The re-binding branch of ``require_a7_probe_binding`` (fail closed)."""
    bad = f"{what} refused: driver inputs changed since the cap probe"
    if A7_FROZEN_REBIND_SHA256 is None:
        raise SystemExit(bad)
    path = rebind_path if rebind_path is not None else ROOT / REBIND_REL
    if not path.is_file():
        raise SystemExit(f"{bad} (the re-binding record is missing)")
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != A7_FROZEN_REBIND_SHA256:
        raise SystemExit(f"{bad} (the re-binding record differs from the frozen sha256)")
    rdoc = json.loads(raw)
    chain = rdoc.get("chain") or []
    if rdoc.get("schema") != 2:
        raise SystemExit(f"{bad} (the re-binding record is not schema 2: its links were not "
                         "verified against the frozen canonical seed maps)")  # fmt: skip
    ver = rdoc.get("verified_links")
    if not isinstance(ver, list) or len(ver) != len(chain) or any(
            not isinstance(v, dict) or (v.get("index"), v.get("from_sha"), v.get("to_sha"))
            != (i, link.get("from_sha"), link.get("to_sha"))
            for i, (v, link) in enumerate(zip(ver, chain, strict=False))):  # fmt: skip
        raise SystemExit(f"{bad} (verified_links missing or not one per chain link)")
    if any(v.get("to_seed_maps_sha256") != CANONICAL_SEED_MAPS_SHA256 for v in ver):
        raise SystemExit(f"{bad} (a verified link ends at a plan whose seeds differ from the "
                         "frozen canonical seed maps)")  # fmt: skip
    if not chain or chain[0].get("from_inputs_digest") != probe_digest:
        raise SystemExit(f"{bad} (the re-binding chain does not start at the probe digest)")
    for prev, link in zip(chain, chain[1:], strict=False):
        if link.get("from_inputs_digest") != prev.get("to_inputs_digest"):
            raise SystemExit(f"{bad} (the re-binding chain is not continuous)")
    if chain[-1].get("to_seed_maps_sha256") != CANONICAL_SEED_MAPS_SHA256:
        raise SystemExit(f"{bad} (the last link does not end at the frozen canonical seed maps)")
    flags = [_is_transition(link) for link in chain]
    first_t = flags.index(True) if any(flags) else len(chain)
    if first_t == 0 or any(not f for f in flags[first_t:]):
        raise SystemExit(f"{bad} (a source-transition link starts the chain or a schema 1/2 "
                         "link follows one)")  # fmt: skip
    base, trans = chain[:first_t], chain[first_t:]
    if not (base[-1].get("to_inputs_digest") == A7_FROZEN_INPUTS_SHA256
            and chain[-1].get("to_inputs_digest") == now
            and (trans or now == A7_FROZEN_INPUTS_SHA256)):  # fmt: skip
        raise SystemExit(f"{bad} (the chain does not end at the frozen / recomputed digest)")
    for prev, link in zip(chain, chain[1:], strict=False):
        if link.get("from_physics_digest") != prev.get("to_physics_digest"):
            raise SystemExit(f"{bad} (the physics digests of the chain are not continuous)")
    if chain[-1].get("to_physics_digest") != physics_inputs_digest():
        raise SystemExit(f"{bad} (a physics input differs from the last link's: a unit or a "
                         "physics input changed after it)")  # fmt: skip
    core = core_physics_digest()
    if not trans:
        if any(link.get("core_physics_digest") != core for link in chain):
            raise SystemExit(f"{bad} (a core physics input differs from the probe's)")
        return
    # A-8 addendum 1: the core digest in force before the first source transition is the frozen
    # one (every schema 1/2 link carries it); each schema-3 link chains from the previous
    # to-values and the last link ends at the recomputed core digest and HEAD's src/ionmc tree.
    in_force, tree = base[-1].get("core_physics_digest"), A7_FROZEN_SRC_TREE
    if any(link.get("core_physics_digest") != in_force for link in base):
        raise SystemExit(f"{bad} (a core physics input differs from the probe's)")
    for i, link in enumerate(trans):
        if _transition_shape_problem(link):
            raise SystemExit(f"{bad} (source-transition link {i}: {_transition_shape_problem(link)})")
        if link["from_core_physics_digest"] != in_force or link["from_src_ionmc_tree"] != tree:
            raise SystemExit(f"{bad} (source-transition link {i} does not chain from the "
                             "core digest / src/ionmc tree in force)")  # fmt: skip
        in_force, tree = link["to_core_physics_digest"], link["to_src_ionmc_tree"]
        if link["core_physics_digest"] != in_force:
            raise SystemExit(f"{bad} (source-transition link {i}: core_physics_digest is not "
                             "its to-value)")  # fmt: skip
    if in_force != core or tree != git_src_tree():
        raise SystemExit(f"{bad} (a core physics input or the src/ionmc tree differs from the "
                         "last source-transition link's)")  # fmt: skip
    for key, rel in (("pin_file_sha256", PYREF_PIN_REL), ("snapshot_sha256", PYREF_SNAPSHOT_REL)):
        if trans[-1]["pyref"][key] != hashlib.sha256((ROOT / rel).read_bytes()).hexdigest():
            raise SystemExit(f"{bad} ({rel} differs from the last source-transition link's "
                             f"{key}: it may change only with a new link)")  # fmt: skip


TRANSITION_FIELDS = ("from_sha", "to_sha", "from_src_ionmc_tree", "to_src_ionmc_tree",
                     "from_core_physics_digest", "to_core_physics_digest", "from_physics_digest",
                     "to_physics_digest", "from_inputs_digest", "to_inputs_digest",
                     "core_physics_digest", "evidence_units", "pyref")  # fmt: skip
PYREF_PIN_TEST = "tests/ionmc/test_v3_009_pyref_pin.py"
PYREF_PIN_REL = "tests/ionmc/data/v3_009_pyref_pin.json"
PYREF_SNAPSHOT_REL = "tests/ionmc/data/reference_pre_b1_27a426e4.py.txt"


def _is_transition(link: dict[str, Any]) -> bool:
    return link.get("kind") == "source-transition" or link.get("schema") == 3


def _transition_shape_problem(link: dict[str, Any]) -> str:
    """'' when ``link`` is a well-formed schema-3 source-transition link, else the problem."""
    if link.get("kind") != "source-transition" or link.get("schema") != 3:
        return "kind / schema is not source-transition / 3"
    if any(not isinstance(link.get(k), (str, dict)) for k in TRANSITION_FIELDS):
        return "a required field is missing"
    ev, py = link["evidence_units"], link["pyref"]
    if ev != {"added": [], "added_entries": 0}:
        return "the evidence units are not unchanged"
    if not (isinstance(py, dict) and py.get("exit_code") == 0 and not isinstance(
            py.get("exit_code"), bool) and py.get("log_commit") == link["to_sha"]
            and all(isinstance(py.get(k), str) and py[k] for k in ("log_dir", "summary_line"))):  # fmt: skip
        return "the PY-REF record is incomplete / not an exit-0 run at the link's to_sha"
    nodes = py.get("nodes")
    want = expected_pyref_nodes()
    if not (isinstance(nodes, list) and sorted(nodes) == want and len(set(nodes)) == len(nodes)):
        return "the PY-REF nodes are not exactly the expected pin-test nodes"
    if py.get("n_passed") != len(want) or isinstance(py.get("n_passed"), bool):
        return "the PY-REF n_passed is not the expected node count"
    if "command" in py:
        if not isinstance(py["command"], str) or _pyref_command_problem(py["command"]):
            return "the PY-REF command is not an unfiltered -rA run of the pin test"
    elif hashlib.sha256(json.dumps(link, sort_keys=True, separators=(",", ":"))
                        .encode()).hexdigest() != A8_LEGACY_TRANSITION_SHA256:  # fmt: skip
        return "the PY-REF command is missing (only the pinned legacy link 7 may lack it)"
    sm = _PYREF_SUMMARY.fullmatch(str(py["summary_line"]))
    if not sm or int(sm.group(1)) != len(want):
        return "the PY-REF summary line is not exactly 'N passed in T s' with N = 19"
    if not all(isinstance(py.get(k), str) and re.fullmatch(r"[0-9a-f]{64}", py[k])
               for k in ("pin_file_sha256", "snapshot_sha256")):  # fmt: skip
        return "the PY-REF pin / snapshot sha256 is not a 64-hex digest"
    return ""


def _driver_source_at(sha: str) -> str:
    """The driver source as committed at ``sha`` (``git show``)."""
    r = subprocess.run(["git", "show", f"{sha}:{DRIVER_REL}"], cwd=ROOT, capture_output=True,
                       text=True, check=False)  # fmt: skip
    if r.returncode != 0:
        raise SystemExit(f"capprobe-rebind refused: the driver is not readable at {sha}")
    return r.stdout


def _load_driver_at(from_sha: str) -> tuple[Any, str]:
    """Execute the driver committed at ``from_sha`` (campaign 2); return the module and its text."""
    old_text = _driver_source_at(from_sha)
    saved = dict(os.environ)
    td = tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR"))  # lives as long as the module
    try:
        f = Path(td.name) / "w" / "validation" / "scripts" / "nuclear" / "v3009_driver_old.py"
        f.parent.mkdir(parents=True)
        f.write_text(old_text, encoding="utf-8")
        spec = importlib.util.spec_from_file_location("_v3009_driver_old", f)
        assert spec is not None and spec.loader is not None
        old: Any = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(old)
    finally:
        os.environ.clear()
        os.environ.update(saved)
    old._source_tmpdir = td  # the module's source file is re-read later (digests, diff)
    old.CAMPAIGN = 2
    return old, old_text


def capprobe_rebind(from_sha: str, out_path: Path | None = None) -> dict[str, Any]:
    """The dated A-7 re-binding transition (records-only; the CLI writes the returned document).
    Loads the driver as committed at ``from_sha`` (campaign 2), recomputes both inputs digests and
    both physics digests, and REFUSES unless the tree is clean, the old inputs digest is the one
    the freeze binds (the probe's, or the last chain link's), the physics digests are EQUAL, the
    src/ionmc tree is the frozen one and HEAD's, and the added evidence units are exactly blind
    units whose physics equals the probed cases.  Appends one link to the chain at ``out_path``."""
    to_sha, dirty = git_state()
    if dirty:
        raise SystemExit("capprobe-rebind refused: the tree is dirty")
    out_path = out_path if out_path is not None else ROOT / REBIND_REL
    doc = json.loads(out_path.read_text()) if out_path.is_file() else None
    chain: list[dict[str, Any]] = list(doc["chain"]) if doc else []
    if any(_is_transition(link) for link in chain):
        raise SystemExit("capprobe-rebind refused: the chain holds a source-transition link "
                         "(schema 3); further links are written by capprobe-source-transition")  # fmt: skip
    probe = json.loads((ROOT / CAPPROBE_SUMMARY_REL).read_text())
    want_from = chain[-1]["to_inputs_digest"] if chain else probe.get("inputs_digest")
    old, old_text = _load_driver_at(from_sha)
    old_inputs, old_phys = driver_inputs_digest(old), physics_inputs_digest(old)
    old_core = core_physics_digest(old)
    old_plan, old_rehearsal = old.shard_plan(), old.rehearsal_plan()
    new_inputs, new_phys = driver_inputs_digest(), physics_inputs_digest()
    new_core = core_physics_digest()
    if not (old_inputs == want_from == A7_FROZEN_INPUTS_SHA256):
        raise SystemExit("capprobe-rebind refused: the driver at the from-SHA does not have the "
                         "frozen inputs digest")  # fmt: skip
    if old_core != new_core:
        raise SystemExit("capprobe-rebind refused: a core physics input differs from the "
                         "from-SHA's")  # fmt: skip
    if chain and chain[-1].get("to_physics_digest") != old_phys:
        raise SystemExit("capprobe-rebind refused: the from-SHA's physics digest is not the "
                         "last link's")  # fmt: skip
    if not (probe.get("src_ionmc_tree") == A7_FROZEN_SRC_TREE == git_src_tree()):
        raise SystemExit("capprobe-rebind refused: the src/ionmc tree is not the frozen one")
    new_plan, new_rehearsal = shard_plan(), rehearsal_plan()
    old_u, new_u = _units_physics(old_plan), _units_physics(new_plan)
    old_r, new_r = _units_physics(old_rehearsal), _units_physics(new_rehearsal)
    added = sorted(set(new_u) - set(old_u))
    removed = sorted((set(old_u) - set(new_u)) | (set(old_r) - set(new_r)))
    changed = sorted({u for u in set(old_u) & set(new_u) if old_u[u] != new_u[u]}
                     | {u for u in set(old_r) & set(new_r) if old_r[u] != new_r[u]})  # fmt: skip
    probed = {f"case{c}": (ion, e, thin) for c, ion, e, thin in CAPPROBE_CASES}
    if removed or changed or not set(added) <= BLIND_UNITS \
            or not set(new_r) - set(old_r) <= set(added):  # fmt: skip
        raise SystemExit("capprobe-rebind refused: evidence units removed / changed / not blind: "
                         f"{removed} {changed} {sorted(set(added) - BLIND_UNITS)}")  # fmt: skip
    for u in added:
        for q in (p for p in new_plan if p["unit"] == u):
            n_std = N_SHARD_THIN if q["thin"] else N_SHARD_MAIN
            if (q["ion"], q["e_per_u"], q["thin"]) != probed[u] or not q["nuclear"] \
                    or q["control"] != "none":  # fmt: skip
                raise SystemExit(f"capprobe-rebind refused: added unit {u} differs from its "
                                 "probed case")  # fmt: skip
            if q["n"] != n_std or q["batches"] != campaign2_batches(n_std):
                raise SystemExit(f"capprobe-rebind refused: added unit {u} is not at the "
                                 "campaign-2 standard histories / batches")  # fmt: skip
        for r in new_r.get(u, []):
            if (r[1], r[2], r[5]) != probed[u] or r[3] != "none" or not r[4]:
                raise SystemExit(f"capprobe-rebind refused: added rehearsal unit {u} differs "
                                 "from its probed case")  # fmt: skip
    from collections import Counter

    n_added = 0
    for label, o_pl, n_pl, canon, canon_seeds in (
            ("evidence", old_plan, new_plan, CANONICAL_BLIND_EVIDENCE,
             CANONICAL_BLIND_SEEDS_EVIDENCE),
            ("rehearsal", old_rehearsal, new_rehearsal, CANONICAL_BLIND_REHEARSAL,
             CANONICAL_BLIND_SEEDS_REHEARSAL)):  # fmt: skip
        o_c, n_c = Counter(_plan_entries(o_pl)), Counter(_plan_entries(n_pl))
        if any(n_c[e] != c for e, c in o_c.items()):
            raise SystemExit(f"capprobe-rebind refused: a from-SHA {label} entry is missing, "
                             "changed or duplicated in the new plan")  # fmt: skip
        extra = n_c - o_c
        if not added:
            if extra:
                raise SystemExit("capprobe-rebind refused: a link that adds no evidence unit "
                                 f"must keep the {label} entries identical")  # fmt: skip
        elif sorted(extra.elements(), key=repr) != sorted(canon, key=repr):
            raise SystemExit(f"capprobe-rebind refused: the added {label} entries are not exactly "
                             "the frozen canonical blind plans (all six units, shard counts, "
                             "histories, batches)")  # fmt: skip
        o_f, n_f = Counter(_full_entries(o_pl)), Counter(_full_entries(n_pl))
        # The rehearsal seeds run consecutively in unit order, so inserting the blind units
        # necessarily shifts the later units' seeds: an ADDING link keeps only the evidence
        # entries' seeds; the rehearsal is then checked through the pinned blind seeds.
        shifts = label == "rehearsal" and bool(added)
        if not shifts and any(n_f[e] != c for e, c in o_f.items()):
            raise SystemExit(f"capprobe-rebind refused: a from-SHA {label} entry changed its "
                             "seed / row / k")  # fmt: skip
        extra_f = n_f - o_f
        if not added:
            if n_f != o_f:
                raise SystemExit("capprobe-rebind refused: a link that adds no evidence unit "
                                 f"must keep the {label} entries identical (seeds, rows, k "
                                 "included)")  # fmt: skip
        elif sorted(((e[0], e[1], e[2], e[3], e[4]) for e in extra_f.elements()
                     if not shifts or e[0] in BLIND_UNITS),
                    key=repr) != sorted(canon_seeds, key=repr):  # fmt: skip
            raise SystemExit(f"capprobe-rebind refused: the added {label} seeds are not the "
                             "frozen canonical blind seeds")  # fmt: skip
        if label == "evidence":
            n_added = sum((n_c - o_c).values())
    new_maps = seed_maps_sha256(_seed_map(new_plan), _seed_map(new_rehearsal))
    if new_maps != CANONICAL_SEED_MAPS_SHA256 or _seed_map(new_plan) != list(
            CANONICAL_SEEDS_EVIDENCE) or _seed_map(new_rehearsal) != list(
            CANONICAL_SEEDS_REHEARSAL):  # fmt: skip
        raise SystemExit("capprobe-rebind refused: the new plans' seeds differ from the frozen "
                         "canonical seed maps")  # fmt: skip
    old_maps = seed_maps_sha256(_seed_map(old_plan), _seed_map(old_rehearsal))
    cache: dict[str, Any] = {}

    def maps_at(sha: str) -> tuple[Any, str]:
        """(driver module, seed-maps sha256) of the driver committed at ``sha`` (cached)."""
        if sha not in cache:
            mod = _load_driver_at(sha)[0]
            cache[sha] = (mod, seed_maps_sha256(_seed_map(mod.shard_plan()),
                                                _seed_map(mod.rehearsal_plan())))  # fmt: skip
        return cache[sha]

    verified: list[dict[str, Any]] = []
    now_utc = datetime.datetime.now(datetime.UTC).isoformat()
    for i, link in enumerate(chain):
        f_mod, f_maps = maps_at(link["from_sha"])
        t_mod, t_maps = maps_at(link["to_sha"])
        if t_maps != CANONICAL_SEED_MAPS_SHA256:
            raise SystemExit(f"capprobe-rebind refused: the stored link {i} ends at a plan whose "
                             "seeds differ from the frozen canonical seed maps")  # fmt: skip
        recomputed = sum((Counter(_plan_entries(t_mod.shard_plan()))
                          - Counter(_plan_entries(f_mod.shard_plan()))).values())  # fmt: skip
        verified.append({"index": i, "from_sha": link["from_sha"], "to_sha": link["to_sha"],
                         "from_seed_maps_sha256": f_maps, "to_seed_maps_sha256": t_maps,
                         "added_entries_recomputed": recomputed, "verified_at_utc": now_utc})  # fmt: skip
    verified.append({"index": len(chain), "from_sha": from_sha, "to_sha": to_sha,
                     "from_seed_maps_sha256": old_maps, "to_seed_maps_sha256": new_maps,
                     "added_entries_recomputed": n_added, "verified_at_utc": now_utc})  # fmt: skip
    new_norm = normalized_driver_source(Path(__file__).read_text(encoding="utf-8"))
    diff = "".join(difflib.unified_diff(
        old.normalized_driver_source(old_text).splitlines(keepends=True),
        new_norm.splitlines(keepends=True), f"driver@{from_sha}", f"driver@{to_sha}"))
    chain.append({"from_sha": from_sha, "to_sha": to_sha, "from_inputs_digest": old_inputs,
                  "to_inputs_digest": new_inputs, "from_physics_digest": old_phys,
                  "to_physics_digest": new_phys, "core_physics_digest": new_core,
                  "from_seed_maps_sha256": old_maps, "to_seed_maps_sha256": new_maps,
                  "schema": 2, "normalized_source_diff": diff,
                  "evidence_units": {"added": added, "removed": removed, "physics_changed": changed,
                                     "added_entries": n_added, "canonical_blind_match": True},
                  "written_at_utc": now_utc})  # fmt: skip
    return {"schema": 2, "kind": "a7-rebinding-chain", "chain": chain, "verified_links": verified,
            "legacy_added_entries_note": (
                "schema-1 links recorded added_entries as the total number of blind entries of "
                "the new plan; added_entries_recomputed in verified_links is the count added by "
                "the link")}  # fmt: skip


def _src_tree_at(sha: str) -> str:
    """``git rev-parse <sha>:src/ionmc`` ('' when unreadable)."""
    r = subprocess.run(["git", "rev-parse", f"{sha}:src/ionmc"], cwd=ROOT, capture_output=True,
                       text=True, check=False)  # fmt: skip
    return r.stdout.strip() if r.returncode == 0 else ""


def _same_sha(a: str, b: str) -> bool:
    """Equal commit ids, the shorter possibly abbreviated (at least 7 hex digits)."""
    short, long_ = sorted((a, b), key=len)
    return len(short) >= 7 and long_.startswith(short)


PYREF_PIN_CONFIG_REL = "tests/ionmc/_v3_009_pyref_pin.py"
_PYREF_SUMMARY = re.compile(r"(\d+) passed in [0-9.]+s( \([0-9:]+\))?")
A8_LEGACY_TRANSITION_SHA256 = "8a4aaccdcb93a8d36fa98052d45af1ec4ebe74f5effe3ff55ba9c4ab257eaf56"
"""sha256 of the canonical JSON (``sort_keys``, compact separators) of source-transition link 7
(3e3082e6 to 5ea34fdb): it predates the ``pyref.command`` field and is accepted only byte for byte;
every other schema-3 link must carry ``command``."""
_PYREF_RESULT = re.compile(r"^(PASSED|FAILED|SKIPPED|XFAIL|XPASS|ERROR)\b\s*(\S*)", re.MULTILINE)


def expected_pyref_nodes() -> list[str]:
    """Every node of ``tests/ionmc/test_v3_009_pyref_pin.py`` that must PASS (the LV-tier P9 nodes
    included), derived from the pin configurations ``CONFIGS`` of the pin fixture module."""
    spec = importlib.util.spec_from_file_location("_v3009_pyref_cfg", ROOT / PYREF_PIN_CONFIG_REL)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    t = f"{PYREF_PIN_TEST}::"
    nodes = [f"{t}test_pin_file_is_complete_and_annotated"]
    for name in mod.CONFIGS:
        if name == "P9":
            nodes += [f"{t}test_pyref_pin_p9_campaign_main",
                      f"{t}test_refactor_matches_pre_b1_snapshot_p9"]  # fmt: skip
        else:
            nodes += [f"{t}test_pyref_pin[{name}]", f"{t}test_refactor_matches_pre_b1_snapshot[{name}]"]
    return sorted(nodes)


def _pyref_command_problem(command: str) -> str:
    """'' when the logged command is an unfiltered ``-rA`` run of exactly the pin test file."""
    import shlex

    toks = shlex.split(command)
    if "pytest" not in toks:
        return "is not a pytest invocation"
    toks = toks[toks.index("pytest") + 1:]  # (the options of pytest, not of python)
    if "::" in command:
        return "names a node-id suffix"
    for t in toks:
        short = re.fullmatch(r"-[A-Za-z]+", t)
        if t in ("-k", "-m", "-x") or t.startswith(("-k", "-m", "--deselect", "--maxfail", "--lf",
                                                    "--ff", "--last-failed", "--failed-first",
                                                    "--exitfirst", "--co", "--collect-only")) \
                or (short and "x" in t[1:] and not t.startswith("-r")):  # fmt: skip
            return f"uses the selection / stopping option {t}"
    if not any(re.fullmatch(r"-[A-Za-z]*rA[A-Za-z]*", t) for t in toks):
        return "lacks -rA (no per-node outcome lines)"
    paths = [t for t in toks if t.startswith("tests") or t.endswith(".py")]
    if paths != [PYREF_PIN_TEST]:
        return f"does not name exactly {PYREF_PIN_TEST} ({paths})"
    return ""


def _pyref_record(pyref_log: Path, head: str) -> dict[str, Any]:
    """The PY-REF evidence of a source transition (fail closed): the telemetry test-log directory
    ``pyref_log`` is an unfiltered ``-rA`` run of ``tests/ionmc/test_v3_009_pyref_pin.py`` (LV
    tier) at the clean HEAD that exited 0, and whose per-node outcome lines are exactly the
    expected nodes, all PASSED (no SKIPPED / FAILED / ERROR / XFAIL / XPASS)."""
    what = "capprobe-source-transition refused: the PY-REF log"
    files = {n: pyref_log / n for n in ("meta.json", "log.txt", "command.txt")}
    if not all(f.is_file() for f in files.values()):
        raise SystemExit(f"{what} {pyref_log} lacks meta.json / log.txt / command.txt")
    meta = json.loads(files["meta.json"].read_text(encoding="utf-8"))
    if meta.get("commit") != head:
        raise SystemExit(f"{what} was not run at HEAD ({meta.get('commit')} != {head})")
    if meta.get("git_status"):
        raise SystemExit(f"{what} was run on a dirty tree")
    if meta.get("exit_code") != 0 or isinstance(meta.get("exit_code"), bool):
        raise SystemExit(f"{what} exit code is not 0 ({meta.get('exit_code')!r})")
    problem = _pyref_command_problem(files["command.txt"].read_text(encoding="utf-8"))
    if problem:
        raise SystemExit(f"{what} command {problem}")
    text = files["log.txt"].read_text(encoding="utf-8", errors="replace")
    if "passed" not in text:
        raise SystemExit(f"{what} reports no passed test")
    if "failed" in re.sub(r"(?<![\d.])0 failed", "", text):
        raise SystemExit(f"{what} reports a failure")
    results = _PYREF_RESULT.findall(text)
    bad = sorted({f"{o} {n}".strip() for o, n in results if o != "PASSED"})
    if bad:
        raise SystemExit(f"{what} has non-PASSED outcome lines: {bad}")
    got, want = sorted(n for _o, n in results), expected_pyref_nodes()
    if got != want:
        raise SystemExit(f"{what} PASSED nodes differ from the expected set (missing "
                         f"{sorted(set(want) - set(got))}, extra {sorted(set(got) - set(want))}, "
                         f"duplicates {len(got) - len(set(got))})")  # fmt: skip
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    sm = _PYREF_SUMMARY.fullmatch(lines[-1]) if lines else None
    if sm is None or int(sm.group(1)) != len(got):
        raise SystemExit(f"{what} has no clean pytest summary line (only 'N passed in T s')")
    summary = [lines[-1]]
    sha = {rel: hashlib.sha256((ROOT / rel).read_bytes()).hexdigest()
           for rel in (PYREF_PIN_REL, PYREF_SNAPSHOT_REL)}  # fmt: skip
    return {"log_dir": pyref_log.name, "log_commit": meta["commit"], "exit_code": 0,
            "summary_line": summary[-1], "n_passed": len(got), "nodes": got,
            "command": files["command.txt"].read_text(encoding="utf-8").strip(),
            "pin_file_sha256": sha[PYREF_PIN_REL], "snapshot_sha256": sha[PYREF_SNAPSHOT_REL]}  # fmt: skip


def capprobe_source_transition(from_sha: str, pyref_log: Path,
                               out_path: Path | None = None) -> dict[str, Any]:  # fmt: skip
    """The prospective A-7 binding across a B1 source transition (plan A-8 addendum 1; records
    only).  Appends one schema-3 ``source-transition`` link to the chain at ``out_path``: the
    ``src/ionmc`` tree (hence the core / physics / inputs digests) changed from the chain's current
    one to HEAD's by a result-neutral refactor, evidenced by the PY-REF pin log ``pyref_log`` of
    this clean HEAD.  REFUSES unless the tree is clean, the PY-REF log is a clean exit-0 run of the
    pin test at HEAD, ``from_sha`` is the chain's current ``to_sha`` and its ``src/ionmc`` tree and
    digests are the chain's current ones (recomputed from the driver committed at ``from_sha``),
    every core / physics input other than the tree is unchanged (the old digests recomputed at
    HEAD's tree equal the new ones), and the evidence units and blind seeds are unchanged.  A
    schema-3 link is not evidence of a physics change: a model change needs a new probe."""
    to_sha, dirty = git_state()
    if dirty:
        raise SystemExit("capprobe-source-transition refused: the tree is dirty")
    pyref = _pyref_record(pyref_log, to_sha)
    out_path = out_path if out_path is not None else ROOT / REBIND_REL
    doc = json.loads(out_path.read_text()) if out_path.is_file() else None
    if not doc or not doc.get("chain") or doc.get("schema") != 2:
        raise SystemExit("capprobe-source-transition refused: no schema-2 re-binding chain")
    chain: list[dict[str, Any]] = list(doc["chain"])
    last = chain[-1]
    if not _same_sha(from_sha, last["to_sha"]):
        raise SystemExit("capprobe-source-transition refused: the from-SHA is not the chain's "
                         "current to_sha")  # fmt: skip
    if _is_transition(last):
        want_tree, want_core = last["to_src_ionmc_tree"], last["to_core_physics_digest"]
    else:
        want_tree, want_core = A7_FROZEN_SRC_TREE, last["core_physics_digest"]
    if _src_tree_at(from_sha) != want_tree:
        raise SystemExit("capprobe-source-transition refused: the from-SHA's src/ionmc tree is "
                         "not the chain's last to_src_ionmc_tree (the frozen tree for the first "
                         "schema-3 link)")  # fmt: skip
    old, old_text = _load_driver_at(from_sha)
    to_tree = git_src_tree()
    old_in = driver_inputs_digest(old, want_tree)
    old_phys, old_core = physics_inputs_digest(old, want_tree), core_physics_digest(old, want_tree)
    if (old_in, old_phys, old_core) != (last["to_inputs_digest"], last["to_physics_digest"],
                                        want_core):  # fmt: skip
        raise SystemExit("capprobe-source-transition refused: the driver at the from-SHA does not "
                         "reproduce the chain's last digests")  # fmt: skip
    new_in, new_phys, new_core = (driver_inputs_digest(), physics_inputs_digest(),
                                  core_physics_digest())  # fmt: skip
    if (physics_inputs_digest(old, to_tree), core_physics_digest(old, to_tree)) != (new_phys,
                                                                                    new_core):
        raise SystemExit("capprobe-source-transition refused: a core / physics input other than "
                         "the src/ionmc tree differs from the from-SHA's")  # fmt: skip
    new_plan, new_rehearsal = shard_plan(), rehearsal_plan()
    for label, o_pl, n_pl in (("evidence", old.shard_plan(), new_plan),
                              ("rehearsal", old.rehearsal_plan(), new_rehearsal)):  # fmt: skip
        if _full_entries(o_pl) != _full_entries(n_pl):
            raise SystemExit(f"capprobe-source-transition refused: the {label} units / seeds "
                             "differ from the from-SHA's")  # fmt: skip
    try:
        _require_canonical_blind("capprobe-source-transition", new_plan, new_rehearsal)
    except SystemExit as e:
        raise SystemExit(f"capprobe-source-transition refused: blind seeds changed ({e})") from e
    maps = seed_maps_sha256(_seed_map(new_plan), _seed_map(new_rehearsal))
    if maps != CANONICAL_SEED_MAPS_SHA256:
        raise SystemExit("capprobe-source-transition refused: the seeds differ from the frozen "
                         "canonical seed maps")  # fmt: skip
    now_utc = datetime.datetime.now(datetime.UTC).isoformat()
    new_norm = normalized_driver_source(Path(__file__).read_text(encoding="utf-8"))
    diff = "".join(difflib.unified_diff(
        old.normalized_driver_source(old_text).splitlines(keepends=True),
        new_norm.splitlines(keepends=True), f"driver@{from_sha}", f"driver@{to_sha}"))
    chain.append({"from_sha": from_sha, "to_sha": to_sha, "schema": 3,
                  "kind": "source-transition", "from_src_ionmc_tree": want_tree,
                  "to_src_ionmc_tree": to_tree, "from_core_physics_digest": want_core,
                  "to_core_physics_digest": new_core, "from_physics_digest": old_phys,
                  "to_physics_digest": new_phys, "from_inputs_digest": old_in,
                  "to_inputs_digest": new_in, "core_physics_digest": new_core,
                  "from_seed_maps_sha256": maps, "to_seed_maps_sha256": maps,
                  "evidence_units": {"added": [], "added_entries": 0}, "pyref": pyref,
                  "normalized_source_diff": diff, "written_at_utc": now_utc})  # fmt: skip
    verified = [*doc.get("verified_links", []),
                {"index": len(chain) - 1, "from_sha": from_sha, "to_sha": to_sha,
                 "from_seed_maps_sha256": maps, "to_seed_maps_sha256": maps,
                 "added_entries_recomputed": 0, "verified_at_utc": now_utc}]  # fmt: skip
    return {**doc, "chain": chain, "verified_links": verified}


def git_src_tree() -> str:
    """``git rev-parse HEAD:src/ionmc`` (the transport-code tree of the committed HEAD)."""
    r = subprocess.run(["git", "rev-parse", "HEAD:src/ionmc"], cwd=ROOT, capture_output=True,
                       text=True, check=False)  # fmt: skip
    return r.stdout.strip()


def require_a7_src_tree(what: str) -> None:
    """Campaign 2 only: ``A7_FROZEN_SRC_TREE`` is set and equals HEAD's ``src/ionmc`` tree."""
    if CAMPAIGN == 1:
        return
    if A7_FROZEN_SRC_TREE is None:
        raise SystemExit(f"{what} refused: A-7 is not frozen (src/ionmc tree)")
    if A7_FROZEN_SRC_TREE != git_src_tree():
        raise SystemExit(f"{what} refused: src/ionmc changed since the cap probe (A-7 freeze)")


def require_capprobe_ready() -> None:
    """``capprobe`` refuses until the A-7(ii) partition-feasibility builder is committed."""
    from ionmc.nuclear import ion_build

    if (A7_PARTITION_FEASIBILITY_BUILDER is None
            or A7_PARTITION_FEASIBILITY_BUILDER != ion_build.BUILDER_VERSION):  # fmt: skip
        raise SystemExit("capprobe refused: A-7(ii) partition feasibility is not committed")


def capprobe_dir() -> Path:
    return generated_dir() / "v3009" / "capprobe"


def capprobe_entry(case: int, cap: int, shard: int = 0, n: int = CAPPROBE_N_SHARD) -> dict[str, Any]:
    """Plan entry of (case, cap, shard): non-evidence seed of row 13, k = i + 20 (cap - 5) +
    20 shard (cap 6: k = 20 + i + 20 shard <= 98; inside the frag9 family); 2500 histories."""
    if cap not in CAPPROBE_CHOICES or shard not in range(CAPPROBE_SHARDS):
        raise ValueError(f"capprobe entry: cap {cap} / shard {shard} is not planned")
    i, (c, ion, e, thin) = next((j, t) for j, t in enumerate(CAPPROBE_CASES) if t[0] == case)
    k = i + CAPPROBE_CAP_K_STRIDE * (cap - CAPPROBE_K_CAP_BASE) + CAPPROBE_SHARD_K_STRIDE * shard
    return {"unit": f"case{c}-cap{cap}", "case": c, "cap": cap, "shard": shard, "r": CAPPROBE_ROW,
            "k": k, "seed": evidence_seed(CAPPROBE_ROW, k), "n": n, "batches": campaign2_batches(n),
            "ion": ion, "e_per_u": e, "control": "none", "nuclear": True, "thin": thin}  # fmt: skip


def capprobe_plan() -> list[dict[str, Any]]:
    """One entry per (case, cap, shard s = 0..3), cases in ``CAPPROBE_CASES`` order (cap 6)."""
    return [capprobe_entry(c, cap, s) for cap in CAPPROBE_CHOICES for c, *_ in CAPPROBE_CASES
            for s in range(CAPPROBE_SHARDS)]  # fmt: skip


def capprobe_file_name(case: int, cap: int, shard: int) -> str:
    return f"case{case}-cap{cap}-s{shard}.json"


def capprobe_argv(p: dict[str, Any]) -> list[str]:
    """The canonical host invocation of probe entry ``p`` (signed in the run record)."""
    return [HOST_PYTHON, DRIVER_REL, "capprobe", "--case", str(p["case"]), "--cap", str(p["cap"]),
            "--shard", str(p["shard"])]  # fmt: skip


def capprobe_ledger() -> dict[str, Any]:
    """The probe's own ledger (not the evidence ledger): per case and cap four planned shard seeds
    (all required): 76 entries."""
    entries = []
    for cap in CAPPROBE_CHOICES:
        for c, *_ in CAPPROBE_CASES:
            for s in range(CAPPROBE_SHARDS):
                p = capprobe_entry(c, cap, s)
                entries.append({"seed": p["seed"], "r": p["r"], "k": p["k"], "unit": p["unit"],
                                "case": c, "cap": cap, "shard": s,
                                "purpose": "A-7(iii) cap probe (non-evidence)",
                                "status": "planned", "run_id": None})  # fmt: skip
    return {"schema": 1, "family": "frag9", "base": BASE, "row": CAPPROBE_ROW, "entries": entries}


class forced_cap_override:  # noqa: N801  (a context manager used like a function)
    """DIAGNOSTIC-ONLY: ``reference.ION_GENERATION_CAP`` = ``cap`` (a candidate, run EXACTLY: no
    history is inferred from a higher-cap trajectory).  Entered only inside ``capprobe`` or on the
    campaign-1 verification path (cap ``FROZEN_GENERATION_CAP``, the sealed records); refused
    otherwise, in particular for every campaign-2 run; restores the engine cap on exit."""

    def __init__(self, cap: int) -> None:
        self.cap = cap

    def __enter__(self) -> None:
        if not (_CAPPROBE_ACTIVE or (CAMPAIGN == 1 and self.cap == FROZEN_GENERATION_CAP)):
            raise SystemExit(
                "the generation-cap override is reachable only through `capprobe` and the "
                "campaign-1 verification path"
            )
        from ionmc.transport import reference

        self._ref: Any = reference
        self._orig_cap = reference.ION_GENERATION_CAP
        setattr(reference, "ION_GENERATION_CAP", self.cap)

    def __exit__(self, *exc: object) -> None:
        setattr(self._ref, "ION_GENERATION_CAP", self._orig_cap)


def binom_upper(k: int, n: int, conf: float = 0.95) -> float:
    """Exact one-sided Clopper-Pearson upper bound of a Bernoulli probability (k of n); DIAGNOSTIC
    (used for P(X >= 1) only)."""
    if k >= n:
        return 1.0
    lo, hi = 0.0, 1.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        cdf = sum(math.comb(n, j) * mid**j * (1 - mid) ** (n - j) for j in range(k + 1))
        lo, hi = (mid, hi) if cdf > 1 - conf else (lo, mid)
    return hi


def hist_stats(hist: dict[int, int]) -> dict[str, Any]:
    """Statistics of a per-history count histogram ``{count: n_histories}`` (count 0 included):
    n, total, mean, sample SD (ddof = 1), maximum count, n_affected (histories with X >= 1) and the
    DIAGNOSTICS ``p_any_upper95`` (exact one-sided 95 % Clopper-Pearson bound on P(X >= 1)) and
    ``m_times_p_upper`` = max_count * p_any_upper95 (NOT a bound: max_count is observed, not a hard
    bound).  No coverage claim is made for the mean."""
    n = sum(hist.values())
    total = sum(c * m for c, m in hist.items())
    if n < 2:
        raise SystemExit("capprobe: a histogram needs at least two histories")
    mean = total / n
    var = sum(m * (c - mean) ** 2 for c, m in hist.items()) / (n - 1)
    sd = math.sqrt(var)
    mx = max(c for c, m in hist.items() if m)
    aff = sum(m for c, m in hist.items() if c >= 1)
    p_up = binom_upper(aff, n)
    return {"n": n, "total": total, "mean": mean, "sample_sd": sd, "max_count": mx,
            "n_affected": aff, "p_any_upper95": p_up, "m_times_p_upper": mx * p_up}  # fmt: skip


def _hist_from_json(h: dict[str, int]) -> dict[int, int]:
    return {int(c): int(m) for c, m in h.items()}


class _OverflowPerHistory:
    """DIAGNOSTIC-ONLY (inside ``capprobe``): wraps ``_Reference._candidate`` to attribute every
    increment of ``counters["generation_cap_overflow"]`` to its history ``h``; restored on exit."""

    def __init__(self) -> None:
        self.per_h: dict[int, int] = {}

    def __enter__(self) -> _OverflowPerHistory:
        from ionmc.transport import reference

        self._cls: Any = reference._Reference
        self._orig = self._cls._candidate
        orig, per_h = self._orig, self.per_h

        def wrapped(slf: Any, h: int, *a: Any, **k: Any) -> Any:
            before = slf.counters["generation_cap_overflow"]
            out = orig(slf, h, *a, **k)
            d = slf.counters["generation_cap_overflow"] - before
            if d:
                per_h[h] = per_h.get(h, 0) + int(d)
            return out

        setattr(self._cls, "_candidate", wrapped)
        return self

    def __exit__(self, *exc: object) -> None:
        setattr(self._cls, "_candidate", self._orig)

    def histogram(self, n: int) -> dict[int, int]:
        hist: dict[int, int] = {0: n - len(self.per_h)}
        for c in self.per_h.values():
            hist[c] = hist.get(c, 0) + 1
        return {c: m for c, m in sorted(hist.items()) if m}


def run_capprobe(p: dict[str, Any], out_dir: Path | None = None) -> Path:
    """Run probe entry ``p`` at its cap EXACTLY (validation AND transport under the candidate cap)
    and write its JSON record: the full counter set, the result validity and the per-history
    ``generation_cap_overflow`` histogram with its mean, sample SD, maximum, affected-history count
    and the diagnostics of ``hist_stats``."""
    global _CAPPROBE_ACTIVE
    from ionmc.config import validate
    from ionmc.transport.run import run_range

    _require_run_campaign("capprobe")
    if p["cap"] not in CAPPROBE_CHOICES:
        raise SystemExit(f"capprobe refused: cap {p['cap']} is not in {CAPPROBE_CHOICES}")
    from ionmc.transport import reference as _engine

    if p["cap"] != _engine.ION_GENERATION_CAP:
        raise SystemExit(f"capprobe refused: the probe cap {p['cap']} must equal the engine cap "
                         f"{_engine.ION_GENERATION_CAP}")  # fmt: skip
    cfg = build_config(
        p, p["n"], p["batches"], p["seed"], EVIDENCE_TABLE_ID, EVIDENCE_PHYSICS_EXTRA
    )
    _CAPPROBE_ACTIVE = True
    try:
        with forced_cap_override(p["cap"]):
            eff = validate(cfg)  # path terms, capacity and metadata derive from the probed cap
            with _OverflowPerHistory() as ov:
                t0 = time.perf_counter()
                part = run_range(eff, 0, p["n"])
                wall = time.perf_counter() - t0
            res = _finish(eff, [part])
    finally:
        _CAPPROBE_ACTIVE = False
    counters = {k: int(v) for k, v in res.counters.as_dict().items()}
    hist = ov.histogram(p["n"])
    st = hist_stats(hist)
    gco = counters["generation_cap_overflow"]
    assert st["n"] == p["n"] and st["total"] == gco and st["mean"] == gco / p["n"]
    rec = {
        "schema": 3, "kind": "cap-probe", "plan": p, "case": p["case"], "cap": p["cap"],
        "shard": p["shard"], "n": p["n"], "seed": p["seed"], "valid": bool(res.valid),
        "counters": counters,
        "per_history_overflow_histogram": {str(c): m for c, m in hist.items()},
        "mean": st["mean"], "sample_sd": st["sample_sd"], "max_count": st["max_count"],
        "n_affected": st["n_affected"], "p_any_upper95": st["p_any_upper95"],
        "overflow": gco / p["n"], "inputs_digest": driver_inputs_digest(),
        "code_sha": git_state()[0], "dirty": git_state()[1], "table_request": EVIDENCE_TABLE_ID,
        "table_id": _loaded_table_id(eff),
        "stopping_model": str(cfg.physics.stopping_model), "wall_s": wall,
        "hist_per_s": p["n"] / wall, "host_env": observed_host_env(),
        "host_env_before_numpy": HOST_ENV_APPLIED_BEFORE_NUMPY, "thread_probe": THREAD_PROBE,
    }  # fmt: skip
    d = out_dir or capprobe_dir()
    d.mkdir(parents=True, exist_ok=True)
    f = d / capprobe_file_name(p["case"], p["cap"], p["shard"])
    f.write_text(json.dumps(rec, indent=1) + "\n", encoding="utf-8")
    return f


CAPPROBE_RULE = ("empirical margin rule: mean <= 5e-4 at every case at N >= 1e4; no "
                 "finite-sample coverage claim; the fail-closed CONS-5 gate on the campaign-2 "
                 "evidence is the test")  # fmt: skip


def capprobe_choice(cases: dict[int, dict[str, dict[int, int]]]) -> dict[str, Any]:
    """Decision 0047 (iii) revision 3: ``cases[cap][case] = {count: n_histories}`` (the per-history
    ``generation_cap_overflow`` histogram, count 0 included).  N_cap = 6 iff at EVERY case the mean
    is <= 5e-4 (``CAPPROBE_POINT_MARGIN``, N >= 1e4); otherwise ``stop`` True (a criterion / model
    question; the cap is NOT chosen).  An empirical margin rule: no coverage claim."""
    table: dict[str, Any] = {}
    for c in CAPPROBE_CHOICES:
        per = {}
        for name, hist in sorted(cases[c].items()):
            st = hist_stats(hist)
            if st["n"] < CAPPROBE_N:
                raise SystemExit(f"capprobe: {name} has n = {st['n']} < {CAPPROBE_N}")
            per[name] = {**st, "histogram": {str(k): v for k, v in sorted(hist.items())},
                         "meets_point": st["mean"] <= CAPPROBE_POINT_MARGIN}  # fmt: skip
        table[str(c)] = {"cases": per,
                         "max_mean": max(v["mean"] for v in per.values()),
                         "meets_bound": all(v["meets_point"] for v in per.values())}  # fmt: skip
    chosen = next((c for c in CAPPROBE_CHOICES if table[str(c)]["meets_bound"]), None)
    return {"bound": CAPPROBE_BOUND, "point_margin": CAPPROBE_POINT_MARGIN,
            "rule": CAPPROBE_RULE, "coverage_claim": None,
            "candidates": list(CAPPROBE_CHOICES), "n_cap": chosen, "stop": chosen is None,
            "by_cap": table}  # fmt: skip


def capprobe_sizing(hists: dict[str, dict[int, int]]) -> dict[str, Any]:
    """Bootstrap PROJECTION of the campaign-2 N per unit (not a guarantee): per case and N in
    ``CAPPROBE_SIZING_NS`` the probability P(sum_{h <= N} X_h > 1e-3 N) over 2000 replicates drawn
    from the per-history histogram (generator seed 20901300, deterministic) with its Monte-Carlo
    error ``p_fail_se`` = sqrt(p (1 - p) / B); unseen tails have zero bootstrap mass and the control
    units are not probed.  ``n_per_unit`` = the smallest grid N (never below 3000) with p_fail <= 1 %
    at every probed case (None if none)."""
    rng = np.random.default_rng(CAPPROBE_SIZING_SEED)
    reps = CAPPROBE_SIZING_REPLICATES
    probs: dict[str, dict[str, dict[str, float]]] = {}
    for n_h in CAPPROBE_SIZING_NS:
        row: dict[str, dict[str, float]] = {}
        for name, hist in sorted(hists.items()):
            vals = np.array(sorted(hist), dtype=np.int64)
            w = np.array([hist[int(v)] for v in vals], dtype=np.float64)
            draws = rng.multinomial(n_h, w / w.sum(), size=reps)
            sums = draws @ vals
            p = float(np.mean(sums > CAPPROBE_BOUND * n_h))
            row[name] = {"p_fail": p, "p_fail_se": math.sqrt(p * (1 - p) / reps)}
        probs[str(n_h)] = row
    ok = [n_h for n_h in CAPPROBE_SIZING_NS if n_h >= 3000
          and all(v["p_fail"] <= CAPPROBE_SIZING_PMAX for v in probs[str(n_h)].values())]  # fmt: skip
    return {"kind": "projection", "method": "non-parametric bootstrap of the per-history counts",
            "caveats": ["unseen tails have zero bootstrap mass", "control units are not probed",
                        "Monte-Carlo error p_fail_se"],
            "replicates": reps, "generator_seed": CAPPROBE_SIZING_SEED,
            "p_max": CAPPROBE_SIZING_PMAX, "failure_probability": probs,
            "n_per_unit": ok[0] if ok else None}  # fmt: skip


def _capprobe_records(
    generated: Path, case: int, cap: int, head: str
) -> tuple[list[tuple[Path, str, int]], list[dict[str, Any]]]:
    """The published records of (case, cap): exactly one per shard at the aggregation ``head``.

    Records whose ``code_sha`` differs from ``head`` are SUPERSEDED: never used, never deleted,
    returned (second item) so the summary lists them."""
    out: list[tuple[Path, str, int]] = []
    superseded: list[dict[str, Any]] = []
    for s in range(CAPPROBE_SHARDS):
        name = capprobe_file_name(case, cap, s)
        hits = sorted(generated.glob(f"RUN-*/v3009/capprobe/{name}"))
        current = []
        for h in hits:
            rec = json.loads(h.read_text())
            rid = h.relative_to(generated).parts[0]
            if rec.get("code_sha") == head:
                current.append(h)
            else:
                superseded.append({"file": h.relative_to(generated).as_posix(), "run_id": rid,
                                   "code_sha": rec.get("code_sha"), "case": case, "cap": cap,
                                   "shard": s, "seed": rec.get("seed")})  # fmt: skip
        if len(current) != 1:
            what = "missing" if not current else f"ambiguous ({len(current)} runs)"
            raise SystemExit(f"capprobe-summary refused: record {name} is {what} at the "
                             f"aggregation HEAD ({len(hits)} found, superseded excluded)")  # fmt: skip
        out.append((current[0], current[0].relative_to(generated).parts[0], s))
    return out, superseded


def capprobe_summary(generated: Path | None = None,
                     host_records: Path | None = None) -> dict[str, Any]:  # fmt: skip
    """Bind every probe record to its signed host run and to its plan / ledger entry, then
    aggregate (shards summed) into the choice-rule document (refusals are ``SystemExit``)."""
    from ionmc.transport.run import CONS5_EXACT_ZERO

    if any(x is not None for x in (A7_FROZEN_CAP, A7_FROZEN_SRC_TREE, A7_FROZEN_PROBE_SHA256,
                                   A7_FROZEN_INPUTS_SHA256, A7_FROZEN_REBIND_SHA256)):  # fmt: skip
        raise SystemExit("capprobe-summary refused: A-7 is already frozen (the choice precedes it)")
    generated = generated if generated is not None else generated_dir()
    host_records = host_records if host_records is not None else host_records_dir()
    head, dirty = git_state()
    if dirty:
        raise SystemExit("capprobe-summary refused: the aggregation tree is dirty")
    ledger_seeds = {(e["case"], e["cap"], e["shard"]): e["seed"] for e in capprobe_ledger()["entries"]}
    found = {(c, cap): _capprobe_records(generated, c, cap, head)
             for cap in CAPPROBE_CHOICES for c, *_ in CAPPROBE_CASES}  # fmt: skip
    superseded = [x for _, sup in found.values() for x in sup]
    loaded = [(f, rid, s, json.loads(f.read_text())) for fl, _ in found.values()
              for f, rid, s in fl]  # fmt: skip
    shas = {r.get("code_sha") for *_, r in loaded}
    if len(shas) != 1 or None in shas or any(r.get("dirty") is not False for *_, r in loaded):
        raise SystemExit("capprobe-summary refused: the records differ in code sha or are dirty")
    sha = str(next(iter(shas)))
    if sha != head:
        raise SystemExit("capprobe-summary refused: the records' code sha is not the aggregation "
                         "HEAD (the probe runs at the committed HEAD)")  # fmt: skip
    src_tree = git_src_tree()
    digest = driver_inputs_digest()
    seen: set[int] = set()
    rows: dict[tuple[int, int], list[dict[str, Any]]] = {}
    for f, rid, s, r in loaded:
        case, cap = r.get("case"), r.get("cap")
        p = capprobe_entry(case, cap, s) if (
            cap in CAPPROBE_CHOICES and s in range(CAPPROBE_SHARDS)
            and case in {c[0] for c in CAPPROBE_CASES}) else None  # fmt: skip
        if p is None or f.name != capprobe_file_name(case, cap, s) or r.get("shard") != s:
            raise SystemExit(f"capprobe-summary refused: {f.name} is not a planned (case, cap)")
        if (r.get("table_request") != EVIDENCE_TABLE_ID or r.get("table_id") != CAMPAIGN2_TABLE_ID
                or r.get("stopping_model") != "bethe-ionmc-v3" or not host_env_ok(r)):  # fmt: skip
            raise SystemExit(f"capprobe-summary refused: {f.name} table / stopping model / host "
                             "environment differ from campaign 2")  # fmt: skip
        cnt = r.get("counters", {})
        if r.get("valid") is not True or any(cnt.get(k) != 0 for k in CONS5_EXACT_ZERO):
            raise SystemExit(f"capprobe-summary refused: {f.name} is not valid or has a nonzero "
                             "genealogy / queue overflow")  # fmt: skip
        if r.get("inputs_digest") != digest:
            raise SystemExit(f"capprobe-summary refused: {f.name} inputs_digest differs from the "
                             "driver inputs")  # fmt: skip
        if r["plan"] != p or r.get("n") != p["n"]:
            raise SystemExit(f"capprobe-summary refused: {f.name} plan differs from the planned "
                             "entry")  # fmt: skip
        if r.get("seed") != p["seed"] or r["seed"] != ledger_seeds[(case, cap, s)]:
            raise SystemExit(f"capprobe-summary refused: {f.name} seed differs from the ledger")
        if r["seed"] in seen:
            raise SystemExit(f"capprobe-summary refused: seed {r['seed']} appears twice")
        seen.add(r["seed"])
        hist = r.get("per_history_overflow_histogram")
        if not isinstance(hist, dict) or not hist:
            raise SystemExit(f"capprobe-summary refused: {f.name} has no per-history histogram")
        h = _hist_from_json(hist)
        if (sum(h.values()) != r["n"] or any(c < 0 or m < 0 for c, m in h.items())
                or sum(c * m for c, m in h.items()) != cnt.get("generation_cap_overflow")):  # fmt: skip
            raise SystemExit(f"capprobe-summary refused: {f.name} histogram differs from its "
                             "counter / n")  # fmt: skip
        bind_artifacts([(f, rid)], False, generated, host_records, sha, capprobe_argv(p),
                       subdir="capprobe")  # fmt: skip
        rows.setdefault((case, cap), []).append({
            "run_id": rid, "seed": r["seed"], "code_sha": r["code_sha"], "shard": s, "n": r["n"],
            "valid": r["valid"], "counters": r["counters"], "overflow": r["overflow"],
            "histogram": hist})  # fmt: skip
    agg: dict[int, dict[str, dict[int, int]]] = {cap: {} for cap in CAPPROBE_CHOICES}
    for (case, cap), rs in sorted(rows.items()):
        n = sum(x["n"] for x in rs)
        if n != CAPPROBE_N or sorted(x["shard"] for x in rs) != list(range(CAPPROBE_SHARDS)):
            raise SystemExit(f"capprobe-summary refused: case{case} cap {cap} has n = {n} "
                             f"(shards {sorted(x['shard'] for x in rs)})")  # fmt: skip
        tot: dict[int, int] = {}
        for x in rs:  # shards of one case are summed into one histogram
            for c, m in _hist_from_json(x["histogram"]).items():
                tot[c] = tot.get(c, 0) + m
        agg[cap][f"case{case}"] = tot
    prov = {f"case{c}-cap{cap}": rows[(c, cap)] for (c, cap) in sorted(rows)}
    sizing = capprobe_sizing({k: v for cap in CAPPROBE_CHOICES for k, v in agg[cap].items()})
    return {"schema": 3, "kind": "cap-probe-summary", "code_sha": sha, "src_ionmc_tree": src_tree,
            "inputs_digest": digest,
            **capprobe_choice(agg), "sizing": sizing, "records": prov,
            "superseded_records": superseded}  # fmt: skip


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(prog="v3009_driver")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("plan")
    sub.add_parser("ledger")
    sub.add_parser("rehearsal-plan")
    lb = sub.add_parser("ledger-bind")
    lb.add_argument("--rehearsal", action="store_true")
    lb.add_argument("--campaign", type=int, choices=[1, 2], default=2)
    lb.add_argument("--generated", type=Path, default=None)
    lb.add_argument("--host-records", type=Path, default=None)
    probe = sub.add_parser("env-probe", help=argparse.SUPPRESS)
    probe.add_argument("target")  # any subcommand name (the bootstrap is keyed on it)
    for name in ("shard", "combine", "summarise", "prof1"):
        s = sub.add_parser(name)
        s.add_argument("--unit", default="prof1" if name == "prof1" else None)
        s.add_argument("--shard", type=int, default=0)
        s.add_argument("--n", type=int)
        s.add_argument("--rehearsal", action="store_true")
        s.add_argument("--campaign", type=int, choices=[1, 2], default=2)
        if name in ("combine", "summarise"):
            s.add_argument("--generated", type=Path, default=None)
            s.add_argument("--host-records", type=Path, default=None)
    cp = sub.add_parser(
        "capprobe", help="A-7(iii) forced-chain generation-cap probe (non-evidence)"
    )
    cp.add_argument("--case", type=int, required=True, choices=[c[0] for c in CAPPROBE_CASES])
    cp.add_argument("--cap", type=int, required=True, choices=list(CAPPROBE_CHOICES))
    cp.add_argument("--shard", type=int, required=True, choices=list(range(CAPPROBE_SHARDS)))
    cp.add_argument("--n", type=int, default=CAPPROBE_N_SHARD)
    cp.add_argument("--campaign", type=int, choices=[1, 2], default=2)
    sub.add_parser("capprobe-ledger")
    sub.add_parser("capprobe-summary")
    rb = sub.add_parser("capprobe-rebind", help="A-7 re-binding transition (records-only)")
    rb.add_argument("--from", dest="from_sha", required=True)
    stp = sub.add_parser("capprobe-source-transition",
                        help="A-7 binding across a B1 source transition (records-only)")
    stp.add_argument("--from", dest="from_sha", required=True)
    stp.add_argument("--pyref-log", type=Path, required=True,
                    help="telemetry test-logs directory of the PY-REF pin run at this commit")
    mf = sub.add_parser("manifest")
    mf.add_argument("--rehearsal", action="store_true")
    mf.add_argument("--campaign", type=int, choices=[1, 2], default=2)
    mf.add_argument("--generated", type=Path, default=None)
    mf.add_argument("--host-records", type=Path, default=None)
    pj = sub.add_parser("project")
    pj.add_argument("--rehearsal-summaries", nargs="+", required=True)
    pj.add_argument("--cap-h", type=float, default=16.0)
    a = ap.parse_args(argv)
    src = str(REPO_ROOT / "src")  # before any ionmc import (the ionmc imports are in functions)
    if src in sys.path:
        sys.path.remove(src)
    sys.path.insert(0, src)
    global CAMPAIGN
    CAMPAIGN = int(getattr(a, "campaign", 2))
    if a.cmd in ("shard", "prof1", "capprobe"):
        _require_run_campaign(
            a.cmd
        )  # campaign 1 is verification-only (manifest/combine/ledger-bind)
        if a.cmd == "capprobe":
            require_capprobe_ready()
            if A7_FROZEN_CAP is not None:
                raise SystemExit("capprobe refused: A-7 is frozen; a new probe requires a dated "
                                 "re-binding amendment")  # fmt: skip
        else:
            require_a7_frozen(a.cmd)
        apply_host_env()
    if a.cmd == "env-probe":
        if a.target == "capprobe":  # (env-probe shard / prof1 only print the environment)
            require_capprobe_ready()
        print(json.dumps({"host_env_before_numpy": HOST_ENV_APPLIED_BEFORE_NUMPY,
                          "env": {k: os.environ.get(k) for k in HOST_ENV},
                          "thread_probe": THREAD_PROBE}))  # fmt: skip
    elif a.cmd == "ledger-bind":
        doc = ledger_bind(a.rehearsal, generated=a.generated, host_records=a.host_records)
        units = sorted({p["unit"] for p in (rehearsal_plan() if a.rehearsal else shard_plan())
                        if p["unit"] != "prof1"})  # fmt: skip
        # all summaries first (each combine needs a clean tree), then write the files
        sums = {u: summarise(combine_unit(u, a.rehearsal, a.generated, a.host_records))
                for u in units}  # fmt: skip
        (ROOT / LEDGER_REL).write_text(json.dumps(doc, indent=1) + "\n", encoding="utf-8")
        print(ROOT / LEDGER_REL)
        out_dir = summary_dir(a.rehearsal)
        out_dir.mkdir(parents=True, exist_ok=True)
        for u, sm in sums.items():
            (out_dir / f"summary-{u}.json").write_text(
                json.dumps(sm, indent=1, default=float) + "\n"
            )
            print(out_dir / f"summary-{u}.json")
    elif a.cmd == "capprobe":
        print(run_capprobe(capprobe_entry(a.case, a.cap, a.shard, a.n)))
    elif a.cmd == "capprobe-ledger":
        (ROOT / CAPPROBE_LEDGER_REL).write_text(json.dumps(capprobe_ledger(), indent=1) + "\n")
        print(ROOT / CAPPROBE_LEDGER_REL)
    elif a.cmd == "capprobe-rebind":
        doc = capprobe_rebind(a.from_sha)
        (ROOT / REBIND_REL).write_text(json.dumps(doc, indent=1) + "\n", encoding="utf-8")
        print(ROOT / REBIND_REL)
    elif a.cmd == "capprobe-source-transition":
        doc = capprobe_source_transition(a.from_sha, a.pyref_log)
        (ROOT / REBIND_REL).write_text(json.dumps(doc, indent=1) + "\n", encoding="utf-8")
        print(ROOT / REBIND_REL)
    elif a.cmd == "capprobe-summary":
        doc = capprobe_summary()
        (ROOT / CAPPROBE_SUMMARY_REL).write_text(json.dumps(doc, indent=1) + "\n")
        print(ROOT / CAPPROBE_SUMMARY_REL)
        if doc["stop"]:
            print("STOP: cap 6 does not meet the choice rule at every case")
            return 3
    elif a.cmd == "plan":
        print(json.dumps({"evidence": shard_plan(), "rehearsal": rehearsal_plan()}, indent=1))
    elif a.cmd == "ledger":
        base = json.loads(LEDGER.read_text()) if LEDGER.is_file() else {**ledger(), "entries": []}
        LEDGER.write_text(json.dumps(merged_ledger(base), indent=1) + "\n", encoding="utf-8")
    elif a.cmd == "rehearsal-plan":
        doc = {
            "schema": 1,
            "seeds_from": rehearsal_base(),
            "units": rehearsal_plan(),
            "steps": list(REHEARSAL_STEPS),
        }
        (RESULTS / "rehearsal-plan.json").write_text(json.dumps(doc, indent=1) + "\n")
    elif a.cmd == "shard":
        p = _unit_plan(a.unit, a.shard, a.rehearsal, a.n)
        rec, part = run_shard(p)
        print(write_partial(rec, part, a.rehearsal))
        print(f"hist/s {rec['hist_per_s']:.4g}")
    elif a.cmd in ("combine", "summarise"):
        comb = combine_unit(a.unit, a.rehearsal, a.generated, a.host_records)
        sm = summarise(comb)
        out_dir = summary_dir(a.rehearsal)
        out_dir.mkdir(parents=True, exist_ok=True)
        f = out_dir / f"summary-{a.unit}.json"
        f.write_text(json.dumps(sm, indent=1, default=float) + "\n")
        print(f)
    elif a.cmd == "manifest":
        man = make_manifest(a.rehearsal, generated=a.generated, host_records=a.host_records)
        out = summary_dir(a.rehearsal) / "seal-manifest.json"
        out.write_text(json.dumps(man, indent=1) + "\n")
        print(out)
    elif a.cmd == "prof1":
        p = _unit_plan("prof1", 0, a.rehearsal, None)  # the planned workload only
        if a.n is not None and a.n != p["n"]:
            raise SystemExit(f"prof1 refused: --n {a.n} differs from the planned n = {p['n']}")
        if git_state()[1]:
            raise SystemExit("prof1 refused: the tree is dirty")
        pr = cProfile.Profile()
        pr.enable()
        rec, _part = run_shard(p)
        pr.disable()
        st = pstats.Stats(pr, stream=io.StringIO()).sort_stats("cumulative")
        rows = [{"function": f"{k[0].rsplit('/', 1)[-1]}:{k[1]}({k[2]})", "ncalls": v[1],
                 "tottime_s": v[2], "cumtime_s": v[3]}
                for k, v in sorted(st.stats.items(), key=lambda kv: -kv[1][3])[:25]]  # type: ignore[attr-defined]  # fmt: skip
        phases = {
            key: sum(r["tottime_s"] for r in rows if key in r["function"])
            for key in ("reference.py", "tally", "stopping", "ion_events", "numpy")
        }
        d = partial_dir(a.rehearsal)
        d.mkdir(parents=True, exist_ok=True)
        doc = prof1_record(rec, rows, max(r["cumtime_s"] for r in rows), phases)
        (d / "prof1.json").write_text(json.dumps(doc, indent=1) + "\n")
        print(d / "prof1.json")
    else:  # project
        print(
            json.dumps(
                project([json.loads(Path(f).read_text()) for f in a.rehearsal_summaries], a.cap_h),
                indent=1,
            )
        )
    return 0


CONS5_FROZEN_BOUNDS: dict[str, float] = {
    "generation_cap_overflow": 1e-3, "fragment_above_domain": 1e-4, "fragment_untabulated": 1e-4,
    "partition_failure": 1e-4, "fragment_above_domain_energy_fraction": 1e-4,
}  # fmt: skip  (= v3009_grade.FROZEN_BOUNDS = ionmc.transport.run.CONS5_BOUNDS; tested)
CONS5_FROZEN_EXACT_ZERO: tuple[str, ...] = ("queue_overflow", "genealogy_overflow")
CONS5_COUNT_KEYS = ("queue_overflow", "genealogy_overflow", "generation_cap_overflow",
                    "fragment_above_domain", "secondary_proton_above_250", "partition_failure",
                    "fragment_untabulated")  # fmt: skip
CONS5_FRACTION_KEYS = ("generation_cap_overflow", "fragment_above_domain",
                       "secondary_proton_above_250", "partition_failure", "fragment_untabulated",
                       "fragment_above_domain_energy_fraction")  # fmt: skip


def _cons5_check(comb: Any, n: Any) -> tuple[bool, dict[str, float], str | None]:
    """Validate one stored ``counters_summary()["combined"]`` against the exact frozen CONS-5
    schema and recompute the verdict: ``(within_bounds, violations, error)``.  Any schema
    deviation (foreign bounds, key sets, non-finite / negative / non-integer values, a history
    count different from the summary's ``n``, a fraction inconsistent with its count, a missing or
    non-bool ``within_bounds`` or one disagreeing with the recomputation) is an error and
    ``within_bounds`` False; the violations are those of the stored values against the frozen
    bounds."""
    if not isinstance(comb, dict):
        return False, {}, "no combined counters"
    try:
        if comb.get("bounds") != {**CONS5_FROZEN_BOUNDS, "exact_zero": list(CONS5_FROZEN_EXACT_ZERO)}:
            return False, {}, "bounds differ from the frozen CONS-5 bounds"
        counts, fracs, nh = comb.get("counts"), comb.get("fractions"), comb.get("n_histories")
        if not isinstance(counts, dict) or set(counts) != set(CONS5_COUNT_KEYS) or any(
                not isinstance(v, int) or isinstance(v, bool) or v < 0 for v in counts.values()):
            return False, {}, "counts are not the frozen non-negative integer set"
        if not isinstance(fracs, dict) or set(fracs) != set(CONS5_FRACTION_KEYS) or any(
                not isinstance(v, (int, float)) or isinstance(v, bool) or not math.isfinite(v)
                or v < 0 for v in fracs.values()):  # fmt: skip
            return False, {}, "fractions are not the frozen finite non-negative set"
        if not isinstance(n, int) or isinstance(n, bool) or n <= 0:
            return False, {}, "the summary's n is not a positive integer"
        if not isinstance(nh, int) or isinstance(nh, bool) or nh <= 0 or nh != n:
            return False, {}, "n_histories is not the summary's positive n"
        for k, c in counts.items():
            if k in fracs and abs(fracs[k] - c / nh) > 1e-12:
                return False, {}, f"fraction {k} is inconsistent with its count"
        viol: dict[str, float] = {k: fracs[k] for k, b in CONS5_FROZEN_BOUNDS.items()
                                  if fracs[k] > b}  # fmt: skip
        viol.update({k: counts[k] for k in CONS5_FROZEN_EXACT_ZERO if counts[k] > 0})
        within = comb.get("within_bounds")
        if not isinstance(within, bool):
            return False, viol, "within_bounds is missing or not a bool"
        if within != (not viol):
            return False, viol, "within_bounds disagrees with the counters"
        return not viol, viol, None
    except (TypeError, ValueError, KeyError) as exc:  # pragma: no cover (defensive)
        return False, {}, f"malformed counters summary: {exc}"


def project(summaries: list[dict[str, Any]], cap_h: float) -> dict[str, Any]:
    """Pre-evidence REHEARSAL gate: projected LV host time [h] from the rehearsal throughput (hist/s
    per unit), with and without the extra controls (BUILD-Z, TD-FULL-N, THIN control); a unit without
    a rehearsal summary is listed under ``missing``. Only summaries whose ``n`` equals the unit's
    planned rehearsal total are accepted; evidence summaries are refused (graded by v3009_grade.py)."""
    rate = {s["unit"]: s["throughput_hist_per_s"] for s in summaries}
    base_s = extra_s = 0.0
    missing: list[str] = []
    per_unit: dict[str, float] = {}
    for u in sorted({p["unit"] for p in shard_plan() if p["unit"] != "prof1"}):
        n = sum(p["n"] for p in shard_plan() if p["unit"] == u)
        if u not in rate:
            missing.append(u)
            continue
        per_unit[u] = n / rate[u]
        if u.startswith(EXTRA_UNITS_PREFIX):
            extra_s += per_unit[u]
        else:
            base_s += per_unit[u]
    cons5: dict[str, dict[str, Any]] = {}
    planned = {p["unit"]: p["nuclear"] for p in shard_plan() if p["unit"] != "prof1"}
    planned_n: dict[str, int] = {
        u: sum(p["n"] for p in rehearsal_plan() if p["unit"] == u) for u in planned}
    for s in summaries:
        u = s["unit"]
        if u not in planned:
            cons5[u] = {"within_bounds": False, "error": "unplanned unit"}
            continue
        cs, n_s = s.get("counters_summary"), s.get("n")
        if not isinstance(n_s, int) or isinstance(n_s, bool) or n_s != planned_n[u]:
            cons5[u] = {"n": n_s, "within_bounds": False, "error": "the summary's n is not the "
                        "planned rehearsal history total of the unit (project is a pre-evidence "
                        "rehearsal gate; evidence summaries are graded by v3009_grade.py)"}  # fmt: skip
            continue
        if not planned[u]:
            if cs is not None:
                cons5[u] = {"n": n_s, "within_bounds": False, "nuclear_off": True,
                            "error": "unexpected counters_summary for a nuclear-off unit"}  # fmt: skip
            else:
                cons5[u] = {"n": n_s, "within_bounds": None, "nuclear_off": True}
            continue
        if cs is None:
            cons5[u] = {"within_bounds": False,
                        "error": "no counters_summary for a nuclear unit"}
            continue
        within, viol, err = _cons5_check(cs.get("combined") if isinstance(cs, dict) else None,
                                         s.get("n"))  # fmt: skip
        comb = cs.get("combined") if isinstance(cs, dict) else None
        report_only = comb.get("report_only", {}) if isinstance(comb, dict) else {}
        cons5[u] = {"n": s.get("n"), "within_bounds": within, "violations": viol,
                    "report_only": report_only}  # fmt: skip
        if err is not None:
            cons5[u]["error"] = err
    cons5_missing = sorted(u for u in planned if u not in cons5)
    for u in cons5_missing:
        cons5[u] = {"within_bounds": False, "error": "missing summary"}
    return {"hours_without_extra_controls": base_s / 3600.0,
            "hours_with_extra_controls": (base_s + extra_s) / 3600.0, "cap_h": cap_h,
            "within_cap_without": base_s / 3600.0 <= cap_h,
            "within_cap_with": (base_s + extra_s) / 3600.0 <= cap_h,
            "seconds_per_unit": per_unit, "missing": missing,
            "cons5": cons5, "cons5_missing": cons5_missing, "cons5_all_within_bounds": (
                not cons5_missing
                and all(v["within_bounds"] is not False for v in cons5.values()))}  # fmt: skip


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
