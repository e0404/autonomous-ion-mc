"""V3-009 S7a evidence driver: frozen case table, seed rule, shard / combine / summarise / manifest
/ prof1 / project subcommands (plan sections B, C; DECIDED 2026-12-05).

Aggregates only: partials live under ``.ionmc-cache/v3009-partials`` (never in Git); the summaries
under ``validation/results/nuclear/v3-009`` hold aggregates.  Usable through ``run_host_validation``
argv.  Per-shard raw int64 accumulators and a combined schema-1.2 bundle are NOT produced here: the
partial holds the per-batch energy rows and the quantity means/stds of the shard result, the combine
concatenates the batch rows in shard order and re-averages by histories.  Not a clinical claim."""

from __future__ import annotations

import argparse
import cProfile
import hashlib
import io
import json
import os
import pstats
import subprocess
import sys
import time
from collections.abc import Callable
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RESULTS = ROOT / "validation" / "results" / "nuclear" / "v3-009"
LEDGER = RESULTS / "seed-ledger.json"
CACHE = ROOT / ".ionmc-cache"
BASE = 20900000
REHEARSAL_BASE = 20905004  # window 20905000-20906999; 20905001-20905003 are the LET-3 fixture
DEFAULT_TABLE_ID = "ca653279b480d10806985603705784b31a602298be45d8557dd56238bbc74706"
R = {"main": 1, "held": 2, "att": 3, "dist": 4, "lat": 5, "thin": 6, "mem": 7, "prof1": 8,
     "conv": 9, "buildz": 10, "tdfulln": 11, "thinctl": 12}  # fmt: skip
ION = {"He": "alpha", "C": "carbon12", "O": "oxygen16"}
CASES: dict[int, tuple[str, float]] = {
    1: ("He", 120.0), 2: ("He", 220.0), 3: ("C", 200.0), 4: ("C", 400.0), 5: ("O", 150.0),
    6: ("O", 300.0), 7: ("O", 400.0), 8: ("He", 180.0), 9: ("C", 300.0), 10: ("O", 250.0),
    11: ("He", 220.0), 12: ("C", 400.0), 13: ("O", 400.0),
}  # fmt: skip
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


def shard_plan() -> list[dict[str, Any]]:
    """Every planned shard in ledger order: unit, shard, r, k, seed, n, batches, ion, e_per_u,
    control, nuclear, thin."""
    out: list[dict[str, Any]] = []

    def add(unit: str, r: int, k: int, s: int, n: int, ion: str, e: float, ctl: str,
            nuc: bool = True, thin: bool = False) -> None:  # fmt: skip
        out.append({"unit": unit, "shard": s, "r": r, "k": k, "seed": evidence_seed(r, k),
                    "n": n, "batches": 5, "ion": ion, "e_per_u": e, "control": ctl,
                    "nuclear": nuc, "thin": thin})  # fmt: skip

    for case, (ion, e) in CASES.items():
        if case <= 7:
            for s in range(2):
                add(f"case{case}", R["main"], 10 * (case - 1) + s, s, N_SHARD_MAIN, ion, e, "none")
        elif case <= 10:
            for s in range(2):
                add(f"case{case}", R["held"], 10 * (case - 8) + s, s, N_SHARD_MAIN, ion, e, "none")
        else:
            for s in range(2):
                add(f"case{case}", R["thin"], 10 * (case - 11) + s, s, N_SHARD_THIN, ion, e,
                    "none", thin=True)  # fmt: skip
    for unit, rk, ion, e, ctl, nuc, thin, n_sh, n in CONTROLS:
        same = [c[0] for c in CONTROLS if c[1] == rk]
        for s in range(n_sh):
            add(unit, R[rk], 10 * same.index(unit) + s, s, n, ion, e, ctl, nuc, thin)
    out.append({"unit": "prof1", "shard": 0, "r": R["prof1"], "k": 0,
                "seed": evidence_seed(R["prof1"], 0), "n": 50, "batches": 2, "ion": "O",
                "e_per_u": 400.0, "control": "none", "nuclear": True, "thin": False})  # fmt: skip
    return out


def rehearsal_plan() -> list[dict[str, Any]]:
    """The rehearsal: every unit (not prof1), 2 shards x 2 batches x 15 histories (THIN cases
    2 x 2 x 50), seeds from 20905004 in unit order; then prof1 on the next seed."""
    by_unit: dict[str, dict[str, Any]] = {}
    for p in shard_plan():
        by_unit.setdefault(p["unit"], p)
    out, nxt = [], REHEARSAL_BASE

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
        n_sh = 50 if p["unit"] in ("case11", "case12", "case13") else 15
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


# ----------------------------------------------------------------------------- running a shard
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
    kw: dict[str, Any] = {"nuclear": bool(p["nuclear"]), "stopping_model": "bethe-ionmc-v2",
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


def git_state() -> tuple[str, bool]:
    """``(HEAD sha, dirty)``; dirty = uncommitted changes under src/ or validation/scripts/."""
    sha = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True,
                         check=False).stdout.strip()  # fmt: skip
    st = subprocess.run(
        ["git", "status", "--porcelain", "--", "src", "validation/scripts"],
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


def run_shard(p: dict[str, Any], table_id: str, physics_extra: dict[str, Any] | None = None,
              run_id: str | None = None) -> tuple[dict[str, Any], Any]:  # fmt: skip
    """Run one shard as the history range ``[0, n)`` of its own seed; ``(record, partial)``."""
    from ionmc.config import validate
    from ionmc.transport.run import run_range

    cfg = build_config(p, p["n"], p["batches"], p["seed"], table_id, physics_extra)
    eff = validate(cfg)
    t0 = time.perf_counter()
    part = run_range(eff, 0, p["n"])
    wall = time.perf_counter() - t0
    res = _finish(eff, [part])
    eb = res.energy_balance
    rec: dict[str, Any] = {
        "plan": p, "n": p["n"], "wall_s": wall, "hist_per_s": p["n"] / wall, "run_id": run_id,
        "initial_mev": float(eb.initial_mev), "valid": bool(res.valid), "sig": _sig(eff),
        "accounting": _accounting(res), "table_request": table_id,
        "table_id": _loaded_table_id(eff), "eff_digest": eff_digest(eff),
        "code_sha": git_state()[0], "dirty": git_state()[1],
        "physics_extra": physics_extra or {},
        "effective_control": (res.effective_config.summary().get("nuclear") or {}).get(
            "nuclear_control", "none"),
    }  # fmt: skip
    return rec, part


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def partial_dir(rehearsal: bool) -> Path:
    return CACHE / ("v3009-rehearsal" if rehearsal else "v3009-partials")


def write_partial(rec: dict[str, Any], part: Any, rehearsal: bool) -> Path:
    import pickle

    d = partial_dir(rehearsal)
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


def load_partial(path: Path) -> tuple[dict[str, Any], Any]:
    import pickle

    rec = json.loads(path.read_text())
    pkl = path.parent / rec["pkl"]
    if _sha(pkl) != rec["pkl_sha256"]:
        raise SystemExit(f"partial {pkl.name}: sha256 differs from its record (tampered)")
    body = {k: v for k, v in rec.items() if k != "content_sha256"}
    want = hashlib.sha256(json.dumps(body, sort_keys=True, default=str).encode()).hexdigest()
    if want != rec["content_sha256"]:
        raise SystemExit(f"partial {path.name}: record digest differs (tampered)")
    return rec, pickle.loads(pkl.read_bytes())  # noqa: S301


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


def check_clean_head(recs: list[dict[str, Any]], what: str) -> str:
    """The current tree must be clean and its HEAD must be the code sha of every record."""
    sha, dirty = git_state()
    if dirty:
        raise SystemExit(f"{what} refused: the current tree is dirty")
    if any(r.get("dirty") or r.get("code_sha") != sha for r in recs):
        raise SystemExit(f"{what} refused: a record's code sha / dirty flag differs from the "
                         f"current clean HEAD {sha[:12]}")  # fmt: skip
    return sha


def combine(loaded: list[tuple[dict[str, Any], Any]], rehearsal: bool = False,
            planned: Callable[[str, bool], list[dict[str, Any]]] = planned_unit,
            ) -> dict[str, Any]:  # fmt: skip
    """Exact combine of the shards of one unit (``COMBINE_RULE``).  Fail-closed: the shard set must
    equal the complete planned set of the unit (count and slots), every record's whole plan must
    equal its planned shard, the current clean HEAD must be the code sha of every record, and the
    table id, effective-configuration digest, physics options, channel-plan quanta / k and the
    combined run must agree."""
    from ionmc.config import validate

    recs = [r for r, _ in loaded]
    if not recs:
        raise SystemExit("combine refused: no shards")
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
    check_clean_head(recs, "combine")
    for k in ("table_id", "table_request", "code_sha", "eff_digest", "dirty", "physics_extra"):
        if any(r.get(k) != recs[0].get(k) for r in recs):
            raise SystemExit(f"combine refused: shards differ in {k}")
    if any(r["sig"] != recs[0]["sig"] for r in recs):
        raise SystemExit("combine refused: shards differ in channel-plan quanta / k")
    n, b_s, n_sh = recs[0]["n"], recs[0]["plan"]["batches"], len(recs)
    plan = {**recs[0]["plan"], "n": n * n_sh, "batches": b_s * n_sh}
    eff = validate(build_config(plan, plan["n"], plan["batches"], recs[0]["plan"]["seed"],
                                recs[0]["table_request"], recs[0]["physics_extra"]))  # fmt: skip
    if _loaded_table_id(eff) != recs[0]["table_id"] or eff_digest(eff) != recs[0]["eff_digest"]:
        raise SystemExit("combine refused: the combined run's table id / effective configuration "
                         "differ from the shards'")  # fmt: skip
    if _sig(eff) != recs[0]["sig"]:
        raise SystemExit(
            "combine refused: the combined run's channel plan differs from the shards'"
        )
    by_slot = sorted(loaded, key=lambda x: x[0]["plan"]["shard"])
    res = _finish(eff, [_embed(pt, j, n, b_s, b_s * n_sh) for j, (_, pt) in enumerate(by_slot)])
    meta = {
        "n": plan["n"], "shards": n_sh, "plan": plan, "seeds": [r["plan"]["seed"] for r in recs],
        "run_ids": [r.get("run_id") for r in recs], "combine_rule": COMBINE_RULE,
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
        "r80_batch_se_mm": float(np.nanstd(r80_b, ddof=1) / np.sqrt(len(r80_b)))
        if len(r80_b) > 1 else None,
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
    from let5_curve import let_d_depth_curve

    g = SimpleNamespace(quantities={q: SimpleNamespace(mean=a[f"idd__q__{q}__mean"])})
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
    "combine --unit <u> --rehearsal (every unit; writes summary-<u>.json)",
    "prof1 --rehearsal (the planned workload; seed of the last entry)",
    "manifest --rehearsal (needs every partial, summary and prof1.json)",
    "project --rehearsal-summaries summary-*.json",
)
PROF1_KEYS = ("plan", "seed", "n", "code_sha", "dirty", "table_request", "table_id", "eff_digest",
              "physics_extra", "run_id", "wall_s", "hist_per_s", "total_s",
              "top25_cumulative")  # fmt: skip


def prof1_record(rec: dict[str, Any], rows: list[dict[str, Any]], total_s: float,
                 phases: dict[str, float]) -> dict[str, Any]:  # fmt: skip
    """``prof1.json``: the planned entry and the full lineage of the profiled run plus the
    measured fields."""
    out = {k: rec[k] for k in ("plan", "code_sha", "dirty", "table_request", "table_id",
                               "eff_digest", "physics_extra", "run_id", "wall_s",
                               "hist_per_s")}  # fmt: skip
    out.update(seed=rec["plan"]["seed"], n=rec["plan"]["n"], unit="O 400 main-run tallies",
               total_s=total_s, top25_cumulative=rows, phase_tottime_s_of_top25=phases)  # fmt: skip
    return out


LINEAGE_KEYS = ("table_id", "code_sha", "eff_digest", "dirty", "plan", "pkl", "pkl_sha256")


def make_manifest(
    rehearsal: bool,
    plan: list[dict[str, Any]] | None = None,
    d: Path | None = None,
    out_dir: Path | None = None,
    table_request: str = DEFAULT_TABLE_ID,
    physics_extra: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Fail-closed seal manifest.  The inventory is the plan: every planned shard needs a verified
    partial (``load_partial``: pkl sha256 and record digest; lineage fields; whole plan equal to the
    planned shard), every unit a summary that agrees with its partials (input digests, seeds, table
    id, code sha, effective-configuration digest, ``valid`` present), and PROF-1 its output; the
    current clean HEAD must be every record's code sha.  Every partial and PROF-1 must name the
    planned table (``table_request``), the planned physics options (``physics_extra``, default none)
    and a nonempty run id, and its effective-configuration digest and loaded table id must equal
    the ones RECOMPUTED from the planned entry.  Anything missing refuses."""
    plan = plan if plan is not None else (rehearsal_plan() if rehearsal else shard_plan())
    d = d if d is not None else partial_dir(rehearsal)
    out_dir = out_dir if out_dir is not None else (d if rehearsal else RESULTS)
    physics_extra = physics_extra or {}
    shards = [p for p in plan if p["unit"] != "prof1"]
    prof = [p for p in plan if p["unit"] == "prof1"]
    digests: dict[str, tuple[str, str | None]] = {}

    def expect(p: dict[str, Any]) -> tuple[str, str | None]:
        """Recompute (eff digest, loaded table id) of a planned entry (cached: seed-independent)."""
        from ionmc.config import validate

        key = json.dumps({k: v for k, v in p.items() if k not in ("shard", "seed", "k")},
                         sort_keys=True)  # fmt: skip
        if key not in digests:
            eff = validate(build_config(p, p["n"], p["batches"], p["seed"], table_request,
                                        physics_extra))  # fmt: skip
            digests[key] = (eff_digest(eff), _loaded_table_id(eff))
        return digests[key]

    def bound(what: str, r: dict[str, Any], p: dict[str, Any]) -> None:
        dg, tid = expect(p)
        rid = r.get("run_id")
        if (r.get("table_request") != table_request or r.get("physics_extra") != physics_extra
                or r.get("eff_digest") != dg or r.get("table_id") != tid
                or not isinstance(rid, str) or not rid):  # fmt: skip
            raise SystemExit(f"manifest refused: {what} differs from the recomputed effective "
                             "configuration / planned table / physics options, or has "
                             "no run id")  # fmt: skip

    recs: dict[tuple[str, int], dict[str, Any]] = {}
    files: dict[str, Path] = {}
    for p in shards:
        f = d / f"{p['unit']}-s{p['shard']}.json"
        if not f.is_file():
            raise SystemExit(f"manifest refused: missing partial {f.name}")
        rec, _ = load_partial(f)  # pkl sha256 and record digest verified
        if any(k not in rec for k in LINEAGE_KEYS) or rec["plan"] != p:
            raise SystemExit(f"manifest refused: {f.name} lacks lineage fields or its plan "
                             "differs from the planned shard")  # fmt: skip
        bound(f.name, rec, p)
        recs[(p["unit"], p["shard"])] = rec
        files[f.name] = f
        files[rec["pkl"]] = d / rec["pkl"]
    sha = check_clean_head(list(recs.values()), "manifest")
    tids = {r["table_id"] for r in recs.values() if r["plan"]["nuclear"]}
    if len(tids) > 1:
        raise SystemExit(f"manifest refused: partials differ in table id {sorted(tids)}")
    for u in sorted({p["unit"] for p in shards}):
        f = out_dir / f"summary-{u}.json"
        if not f.is_file():
            raise SystemExit(f"manifest refused: missing summary {f.name}")
        sm = json.loads(f.read_text())
        ur = [recs[(u, p["shard"])] for p in sorted((q for q in shards if q["unit"] == u),
                                                   key=lambda q: q["shard"])]  # fmt: skip
        want = {r["pkl"]: _sha(d / r["pkl"]) for r in ur}
        if (sm.get("input_partial_digests") != want
                or sm.get("seeds") != [r["plan"]["seed"] for r in ur]
                or any(sm.get(k) != ur[0][k] for k in ("table_id", "code_sha", "eff_digest"))
                or "valid" not in sm):  # fmt: skip
            raise SystemExit(f"manifest refused: summary {f.name} is stale or disagrees with its "
                             "partials")  # fmt: skip
        files[f.name] = f
    seeds = [r["plan"]["seed"] for r in recs.values()]
    run_prof1 = None
    if prof:
        f = out_dir / "prof1.json"
        if not f.is_file():
            raise SystemExit("manifest refused: missing prof1.json")
        pj = json.loads(f.read_text())
        if (any(k not in pj for k in PROF1_KEYS) or pj["plan"] != prof[0]
                or pj["seed"] != prof[0]["seed"] or pj["n"] != prof[0]["n"]
                or pj["dirty"] or pj["code_sha"] != sha or not pj["eff_digest"]
                or (tids and {pj["table_id"]} != tids)):  # fmt: skip
            raise SystemExit("manifest refused: prof1.json is not bound to the planned PROF-1 "
                             "entry and the current clean code / table")  # fmt: skip
        bound("prof1.json", pj, prof[0])
        files[f.name] = f
        run_prof1 = pj["run_id"]
        seeds.append(prof[0]["seed"])
    if seeds != [p["seed"] for p in plan if p["unit"] != "prof1"] + [p["seed"] for p in prof]:
        raise SystemExit("manifest refused: the verified seeds differ from the plan's")
    return {"code_sha": sha, "dirty": False, "table_id": next(iter(tids)) if tids else None,
            "seeds": seeds, "run_ids": {"host_run_id": None, "prof1": run_prof1,
                        "shards": {f"{u}-s{sh}": r["run_id"] for (u, sh), r in recs.items()}},
            "ledger_sha256": _sha(LEDGER),
            "digests": {n: _sha(f) for n, f in sorted(files.items())}}  # fmt: skip


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(prog="v3009_driver")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("plan")
    sub.add_parser("ledger")
    sub.add_parser("rehearsal-plan")
    for name in ("shard", "combine", "summarise", "prof1"):
        s = sub.add_parser(name)
        s.add_argument("--unit", default="prof1" if name == "prof1" else None)
        s.add_argument("--shard", type=int, default=0)
        s.add_argument("--n", type=int)
        s.add_argument("--rehearsal", action="store_true")
        s.add_argument("--table-id", default=os.environ.get("IONMC_V3009_TABLE", DEFAULT_TABLE_ID))
        s.add_argument("--run-id", default=None, help="host RUN id recorded in the partial")
        s.add_argument("--no-ms", action="store_true", help="test only: multiple scattering off")
    mf = sub.add_parser("manifest")
    mf.add_argument("--rehearsal", action="store_true")
    mf.add_argument("--table-id", default=os.environ.get("IONMC_V3009_TABLE", DEFAULT_TABLE_ID))
    pj = sub.add_parser("project")
    pj.add_argument("--rehearsal-summaries", nargs="+", required=True)
    pj.add_argument("--cap-h", type=float, default=16.0)
    a = ap.parse_args(argv)
    extra = {"multiple_scattering": False} if getattr(a, "no_ms", False) else None
    if a.cmd == "plan":
        print(json.dumps({"evidence": shard_plan(), "rehearsal": rehearsal_plan()}, indent=1))
    elif a.cmd == "ledger":
        LEDGER.write_text(json.dumps(ledger(), indent=1) + "\n", encoding="utf-8")
    elif a.cmd == "rehearsal-plan":
        doc = {
            "schema": 1,
            "seeds_from": REHEARSAL_BASE,
            "units": rehearsal_plan(),
            "steps": list(REHEARSAL_STEPS),
        }
        (RESULTS / "rehearsal-plan.json").write_text(json.dumps(doc, indent=1) + "\n")
    elif a.cmd == "shard":
        p = _unit_plan(a.unit, a.shard, a.rehearsal, a.n)
        rec, part = run_shard(p, a.table_id, extra, a.run_id)
        print(write_partial(rec, part, a.rehearsal))
        print(f"hist/s {rec['hist_per_s']:.4g}")
    elif a.cmd in ("combine", "summarise"):
        d = partial_dir(a.rehearsal)
        files = sorted(d.glob(f"{a.unit}-s*.json"), key=lambda f: int(f.stem.rsplit("-s", 1)[1]))
        if not files:
            raise SystemExit(f"no partials of {a.unit!r} in {d}")
        comb = combine([load_partial(f) for f in files], a.rehearsal)
        sm = summarise(comb)
        out_dir = d if a.rehearsal else RESULTS
        out_dir.mkdir(parents=True, exist_ok=True)
        f = out_dir / f"summary-{a.unit}.json"
        f.write_text(json.dumps(sm, indent=1, default=float) + "\n")
        print(f)
    elif a.cmd == "manifest":
        man = make_manifest(a.rehearsal, table_request=a.table_id)
        d = partial_dir(a.rehearsal)
        out = (d if a.rehearsal else RESULTS) / "seal-manifest.json"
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
        rec, _part = run_shard(p, a.table_id, extra, a.run_id)
        pr.disable()
        st = pstats.Stats(pr, stream=io.StringIO()).sort_stats("cumulative")
        rows = [{"function": f"{k[0].rsplit('/', 1)[-1]}:{k[1]}({k[2]})", "ncalls": v[1],
                 "tottime_s": v[2], "cumtime_s": v[3]}
                for k, v in sorted(st.stats.items(), key=lambda kv: -kv[1][3])[:25]]  # type: ignore[attr-defined]  # fmt: skip
        phases = {
            key: sum(r["tottime_s"] for r in rows if key in r["function"])
            for key in ("reference.py", "tally", "stopping", "ion_events", "numpy")
        }
        d = partial_dir(True) if a.rehearsal else RESULTS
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


def project(summaries: list[dict[str, Any]], cap_h: float) -> dict[str, Any]:
    """Projected LV host time [h] from the rehearsal throughput (hist/s per unit), with and without
    the extra controls (BUILD-Z, TD-FULL-N, THIN control); a unit without a rehearsal summary is
    listed under ``missing``."""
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
    return {"hours_without_extra_controls": base_s / 3600.0,
            "hours_with_extra_controls": (base_s + extra_s) / 3600.0, "cap_h": cap_h,
            "within_cap_without": base_s / 3600.0 <= cap_h,
            "within_cap_with": (base_s + extra_s) / 3600.0 <= cap_h,
            "seconds_per_unit": per_unit, "missing": missing}  # fmt: skip


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
