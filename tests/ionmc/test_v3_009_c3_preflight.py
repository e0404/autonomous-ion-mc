"""V3-009 A-13 clarification 4 (f): validate-only LV pre-flight of the 28 campaign-3 units.

Skips unless ``IONMC_LV_TIER=1`` and ``IONMC_CACHE_DIR`` point to the host data cache.  Every unit
is built in both modes (rehearsal 2 x 50 and evidence n / 50 batches) through ``v3009_c3.build_eff``
(warp-cpu, float64) and validated; nothing is transported, no seed is consumed and nothing is
written.  The warp-cpu admissibility of the three nuclear-off units is recorded, not asserted
(a refusal is the documented outcome that triggers the python-backend amendment).  The six PAR-HIST
configurations are built exactly as ``cmd_run_parhist`` builds them.  Not a clinical claim.
"""

from __future__ import annotations

import importlib.util
import os
import sys
from pathlib import Path
from typing import Any

import pytest

pytestmark = pytest.mark.skipif(
    os.environ.get("IONMC_LV_TIER") != "1" or not os.environ.get("IONMC_CACHE_DIR"),
    reason="LV tier: real tables, validate only (IONMC_LV_TIER=1 and IONMC_CACHE_DIR)",
)

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parents[1] / "validation" / "scripts" / "nuclear"


def _load(name: str, path: Path) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


C3 = _load("v3009_c3", SCRIPTS / "v3009_c3.py")
D = C3.D
Units = list[dict[str, Any]]
Recs = dict[tuple[str, str, int], dict[str, Any]]
MODES = ("rehearsal", "evidence")
SHARDS = (0, 1)


def _accumulator_bytes(eff: Any, n_batches: int) -> int:
    """Mirror of the ``validate`` bound (config.py: n_batches x voxels x 8 x planes x workers)."""
    from ionmc import config as cfg

    voxels = sum(g.n_voxels for g in eff.requested.scoring)
    planes = 1 + (cfg.N_SPECIES if eff.ion_nuclear is not None else 0)
    return int(n_batches * voxels * 8 * planes * eff.run.cpu_workers)


def _build(p: dict[str, Any], budget: int | None) -> Any:
    """``C3.build_eff`` (same steps), optionally with an explicit ``memory_budget_bytes``."""
    import dataclasses

    table_id, extra, nuclear = C3.arm_config(p)
    q = {"ion": p["ion"], "e_per_u": p["e_per_u"], "thin": p["thin"], "nuclear": nuclear,
         "control": p["control"] if nuclear else "none"}  # fmt: skip
    c = D.build_config(q, int(p["n"]), int(p["batches"]), int(p["seed"]), table_id or "", extra)
    run = dataclasses.replace(c.run, backend="warp-cpu")
    if budget is not None:
        run = dataclasses.replace(run, memory_budget_bytes=budget)
    return D._validate(dataclasses.replace(c, run=run))


def _record(u: dict[str, Any], mode: str, shard: int, budget: int | None = None) -> dict[str, Any]:
    p = C3.unit_plan(u, shard, mode)
    rec: dict[str, Any] = {"unit": u["unit"], "mode": mode, "shard": shard, "control": u["control"],
                           "model": u["model"], "arm": u["arm"], "case": u["case"]}  # fmt: skip
    try:
        eff = _build(p, budget)
    except BaseException as exc:  # noqa: BLE001 - a refusal (SystemExit included) is recorded
        rec.update(status="refused", message=f"{type(exc).__name__}: {exc}")
        return rec
    nuc = eff.ion_nuclear
    rec.update(
        status="valid", backend=eff.backend, precision=eff.precision,
        digest=D.eff_digest(eff), has_ion_nuclear=nuc is not None,
        table=nuc.table.table_id if nuc is not None else None,
        selector=nuc.ion_candidate if nuc is not None else None,
        batches=p["batches"], n=p["n"],
        acc_bytes=_accumulator_bytes(eff, p["batches"]), budget=int(eff.run.memory_budget_bytes),
    )  # fmt: skip
    return rec


def _off(u: dict[str, Any]) -> bool:
    return bool(u["control"] == "nuclear-off")


def _line(r: dict[str, Any], tag: str) -> str:
    head = f"{r['unit']:18s} {r['mode']:9s} s{r['shard']} {tag:9s}"
    if r["status"] == "refused":
        return f"{head} warp-cpu/float64 -            -        REFUSED {r['message']}"
    tab = (r["table"] or "-")[:8]
    return (f"{head} {r['backend']}/{r['precision']} {r['digest'][:12]} {tab:8s} "
            f"valid ion_nuclear={r['has_ion_nuclear']} sel={r['selector']} "
            f"batches={r['batches']} acc={r['acc_bytes']} budget={r['budget']}")  # fmt: skip


@pytest.fixture(scope="module")
def units() -> Units:
    us: Units = C3.c3_units()
    assert len(us) == 28
    return us


@pytest.fixture(scope="module")
def recs(units: Units) -> Recs:
    """Default-budget records of every (unit, mode, shard)."""
    out = {(u["unit"], m, s): _record(u, m, s) for u in units for m in MODES for s in SHARDS}
    print("\nC3 PRE-FLIGHT, default memory budget (shard 0; shard 1 differs only in the seed)")
    for (_, _, shard), r in out.items():
        if shard == 0:
            print(_line(r, "default"))
    return out


@pytest.fixture(scope="module")
def over(units: Units, recs: Recs) -> Recs:
    """Records with ``PAR_STAT_MEMORY_BUDGET`` (2**33) for every unit refused at the default
    budget (evidence shard 0 and rehearsal shard 0; the budget is a run option, not seed)."""
    budget = int(C3._load_by_path("v3009_b1", SCRIPTS / "v3009_b1.py").PAR_STAT_MEMORY_BUDGET)
    out: Recs = {}
    for u in units:
        if recs[(u["unit"], "evidence", 0)]["status"] == "refused":
            for m in MODES:
                out[(u["unit"], m, 0)] = _record(u, m, 0, budget)
    print("\nC3 PRE-FLIGHT, memory_budget_bytes = 2**33 (units refused at the default budget)")
    for r in out.values():
        print(_line(r, "2**33"))
    return out


def test_all_units_validate_or_off_outcome_recorded(units: Units, recs: Recs, over: Recs) -> None:
    for u in units:
        for m in MODES:
            r = recs[(u["unit"], m, 0)]
            if _off(u):
                tail = r.get("message") or f"{r['backend']}/{r['precision']} {r['digest'][:12]}"
                print(f"NUCLEAR-OFF {u['unit']} {m}: {r['status']} {tail}")
                continue
            ok = r if r["status"] == "valid" else over[(u["unit"], m, 0)]
            assert ok["status"] == "valid", (u["unit"], m, ok.get("message"))
            assert (ok["backend"], ok["precision"]) == ("warp-cpu", "float64")
            if r["status"] == "refused":  # only the memory bound may refuse (evidence mode)
                assert "memory budget" in r["message"], (u["unit"], m, r["message"])
    for u in units:
        for s in SHARDS:  # shard 1 mirrors shard 0 (the seed only)
            for m in MODES:
                assert recs[(u["unit"], m, s)]["status"] == recs[(u["unit"], m, 0)]["status"]


def test_digest_equalities_and_tables(units: Units, recs: Recs, over: Recs) -> None:
    from ionmc import config as cfg

    eff_dig: dict[str, str] = {}
    for u in units:
        name = u["unit"]
        reh, evi = recs[(name, "rehearsal", 0)], recs[(name, "evidence", 0)]
        if _off(u):
            for r in (reh, evi):
                if r["status"] == "valid":
                    assert r["table"] is None and not r["has_ion_nuclear"]
            if reh["status"] == "valid" and evi["status"] == "valid":
                assert reh["digest"] == evi["digest"]
            continue
        if evi["status"] == "refused":  # memory override: the budget is not part of the physics
            reh2, evi2 = over[(name, "rehearsal", 0)], over[(name, "evidence", 0)]
            assert reh2["digest"] == evi2["digest"], name
            same = reh["digest"] == evi2["digest"]
            print(f"DIGEST {name}: rehearsal(default)==evidence(2**33): {same}")
            evi = evi2
        else:
            assert reh["digest"] == evi["digest"], name
        eff_dig[name] = evi["digest"]
        if u["model"] == "M_K":
            assert evi["table"] == cfg.A13_CANDIDATE_TABLE_ID and evi["table"].startswith(
                "d89fb421"
            )
            assert evi["selector"] == "a12-k"
        else:
            assert evi["table"] == D.EVIDENCE_TABLE_ID and evi["table"].startswith("d882c587")
            assert evi["selector"] in (None, "none"), evi["selector"]
    for case in C3.K_ARM_CASES:
        assert eff_dig[f"c3-case{case}-K"] != eff_dig[f"c3-case{case}-B"], case


def test_memory_at_campaign_batches(units: Units, recs: Recs, over: Recs) -> None:
    need = []
    for u in units:
        r = recs[(u["unit"], "evidence", 0)]
        if r["status"] == "valid":
            assert r["acc_bytes"] <= r["budget"]
            print(f"MEMORY {u['unit']}: {r['batches']} batches {r['acc_bytes']} <= {r['budget']}")
        else:
            o = over[(u["unit"], "evidence", 0)]
            assert o["acc_bytes"] <= o["budget"]
            need.append(u["unit"])
            print(f"MEMORY {u['unit']}: {o['batches']} batches {o['acc_bytes']} > default "
                  f"{2**31}, fits {o['budget']}")  # fmt: skip
    print(f"MEMORY OVERRIDE NEEDED ({len(need)} units): {need}")
    # the depth-geometry units at 200 batches (n = 10000, ion + nuclear: 17 planes) need it;
    # the thin geometry (n = 10000 too) and every 5000-history unit (100 batches) fit the default
    expected = [u["unit"] for u in units if u["n"] == 10000 and not u["thin"]]
    assert need == expected
    assert {u["unit"] for u in units if u["thin"]}.isdisjoint(need)


def test_parhist_configurations_validate() -> None:
    b1 = C3._load_by_path("v3009_b1", SCRIPTS / "v3009_b1.py")
    assert b1.PAR_HIST_N == C3.PARHIST_N == 200 and b1.PAR_HIST_B == 10
    print("PAR-HIST (case, arm, diag digest[:12], plain digest[:12], table[:8])")
    digs: dict[tuple[str, str], str] = {}
    for ent in C3.parhist_entries():
        case, cand, seed = ent["case"], ent["candidate"], int(ent["seed"])
        n, nb = b1.PAR_HIST_N, b1.PAR_HIST_B
        ed = b1.make_eff(b1.PC[case], n, nb, seed, diag=True, trace=n, candidate=cand)
        ep = b1.make_eff(b1.PC[case], n, nb, seed, candidate=cand)
        assert ed.ion_nuclear is not None and ep.ion_nuclear is not None
        want = C3.CANDIDATE_TABLE_ID if cand == "a12-k" else C3.DEFAULT_TABLE_ID
        assert ed.ion_nuclear.table.table_id == ep.ion_nuclear.table.table_id == want
        digs[(case, ent["arm"])] = D.eff_digest(ed)
        dd, dp = digs[(case, ent["arm"])][:12], D.eff_digest(ep)[:12]
        print(f"  {case} {ent['arm']} {dd} {dp} {want[:8]}")
    for case in C3.PARHIST_CASES:
        if case != "he150":
            assert digs[(case, "B")] != digs[(case, "K")]


def test_build_eff_applies_the_uniform_budget(units: Units) -> None:
    """Clarification 4 (e): ``C3.build_eff`` carries ``C3_MEMORY_BUDGET`` (2**33) for every unit in
    both modes, so the eight depth units refused at the default budget validate on the real path."""
    assert C3.C3_MEMORY_BUDGET == 2**33
    for u in units:
        for mode in MODES:
            for shard in (0, 1):
                eff = C3.build_eff(C3.unit_plan(u["unit"], shard, mode))
                assert int(eff.run.memory_budget_bytes) == C3.C3_MEMORY_BUDGET, u["unit"]
                assert eff.backend == "warp-cpu" and eff.run.precision == "float64", u["unit"]
