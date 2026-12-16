"""V3-009 B1 phase 5: the shared strict comparison ``v3009_b1_parity.compare_par_hist`` on the CI
C250 case (K = 8, synthetic world) gives the same verdict as the PAR-HIST test's ``_compare``;
planted 1-ulp edep and event-channel changes fail with the right field; CONS-2 / CONS-5 helpers.
Synthetic fixtures only.  Not a clinical claim."""

from __future__ import annotations

import copy
import importlib.util
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent


def _load_helper() -> Any:
    if "v3009_b1_c250" in sys.modules:
        return sys.modules["v3009_b1_c250"]
    spec = importlib.util.spec_from_file_location("v3009_b1_c250", HERE / "_v3_009_b1_c250.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_b1_c250"] = mod
    spec.loader.exec_module(mod)
    return mod


H = _load_helper()
SCRIPTS, c250, load = H.SCRIPTS, H.c250, H.load

P = load("v3009_b1_parity", SCRIPTS / "v3009_b1_parity.py")


@pytest.fixture(scope="module")
def captures() -> tuple[Any, dict[str, Any], dict[str, Any]]:
    with pytest.MonkeyPatch.context() as mp:
        eff = c250(mp)
        return eff, P.capture(eff, 8, backend="python"), P.capture(eff, 8, backend="warp")


def test_same_verdict_as_the_ci_test(captures: Any) -> None:
    eff, r, w = captures
    v = P.compare_par_hist(r, w)
    assert v["pass"], P.failed_fields(v)
    assert len(r["events"]) > 0 and v["max_rel_dev"] <= 1e-12
    t = load("v3009_b1_par_hist_test", HERE / "test_v3_009_b1_par_hist.py")
    line = t._compare("C250", eff, r, w)  # raises on any mismatch: the same rules, the same verdict
    assert "PAR-HIST C250" in line
    assert v["tally_rows_bitwise"] == ("tally_rows_bitwise=yes" in line)


def test_planted_edep_ulp_fails(captures: Any) -> None:
    _, r, w = captures
    w2 = copy.deepcopy(
        {k: w[k] for k in ("part", "events", "tally_rows", "counter_rows", "counters")}
    )
    w2["col_nt"] = w["col_nt"]
    arr = w2["part"].edep[0]
    j = int(np.flatnonzero(arr)[0])
    arr.flat[j] += 1
    v = P.compare_par_hist(r, w2)
    assert not v["pass"] and "edep" in P.failed_fields(v)
    assert v["edep"]["n_mismatch"] == 1
    assert P.compare_par_hist(r, w)["pass"]


def test_planted_event_channel_fails(captures: Any) -> None:
    _, r, w = captures
    w2 = dict(w)
    ev = copy.deepcopy(w["events"])
    ev[0]["d"][1] = 99
    w2["events"] = ev
    v = P.compare_par_hist(r, w2)
    assert P.failed_fields(v) == ["events"] and "d[1]" in v["events"]["first"]


def test_cons2_and_cons5_helpers() -> None:
    n_cols = len(P.TALLY_NAMES) + 40
    rows = np.zeros((3, n_cols))
    rows[:, P.TALLY_NAMES.index("initial")] = 100.0
    rows[:, P.TALLY_NAMES.index("step_deposit")] = 100.0
    assert P.cons2_per_history(rows, len(P.TALLY_NAMES))["n_violations"] == 0
    rows[1, P.TALLY_NAMES.index("step_deposit")] = 100.0 - 2e-9
    c2 = P.cons2_per_history(rows, len(P.TALLY_NAMES))
    assert c2["n_violations"] == 1 and c2["worst"][0]["history"] == 1
    a = {"x": 100, "y": 0}
    assert P.cons5_z(a, 1000, {"x": 105, "y": 0}, 1000)["pass"]
    z = P.cons5_z(a, 1000, {"x": 200, "y": 0}, 1000)
    assert not z["pass"] and set(z["z"]) == {"x"}


def _pair_fails(cov: dict[str, Any]) -> list[str]:
    return [f for f in cov["failures"] if "neither transport nor sweep" in f]


def test_par_fn_pairs_keyed_by_za_with_sweep_union(monkeypatch: pytest.MonkeyPatch) -> None:
    """Clarification 2: pairs keyed by (Z, A, material); covered = transport + sweep; sweep-only
    pairs listed with species names; a pair in neither fails; the union runs over the cases; the
    (species, element) dimension is recorded with counts; the ladder records itself."""
    with pytest.MonkeyPatch.context() as mp:
        eff = c250(mp, n=8, n_batches=4)
        it = eff.ion_nuclear
        z_a = {(sp.z, sp.a) for s_, sp in it.species.items() if s_ in it.rows}
        base = P.par_fn_case(eff, 8)
        assert {tuple(x[:2]) for x in base["pairs_expected"]} == z_a
        assert all(isinstance(x[2], str) for x in base["pairs_expected"])
        reached = {tuple(x) for x in base["pairs_reached_by_transport"]}
        assert reached < {tuple(x) for x in base["pairs_expected"]}
        # sweep covers the rest: no pair failure, the sweep-only species are listed with names
        cov = P.par_fn_coverage([base])
        assert not _pair_fails(cov) and len(cov["pairs_sweep_only"]) == len(
            base["pairs_expected"]
        ) - len(reached)
        assert all(x["name"] for x in cov["pairs_sweep_only"])
        assert cov[
            "transport_gaps"
        ]  # but transport did not reach them: the ladder keeps escalating
        assert cov["calls_total"]["sweep"] > 0
        # element dimension: counts recorded; no device twin
        ed = base["element_dimension"]
        assert ed["element_rates_twin"] == "host-only (identity-asserted)"
        assert (
            ed["transport"]["evaluated"]
            and ed["transport"]["selected"]
            and ed["sweep"]["evaluated"]
        )
        th = base["thinning"]
        tot = {k: sum(d[k] for d in th["per_species_material"].values())
               for k in ("calls", "accepted", "rejected", "violations")}  # fmt: skip
        assert tot["calls"] == tot["accepted"] + tot["rejected"] + tot["violations"] > 0
        assert (
            th["reconciled"]
            and th["accepted"] == base["n_events"] + th["accepted_suppressed_by_cap"]
        )
        assert th["majorant_check_calls"] > 0  # the per-step check is not counted as a decision
        assert all("/" in k for k in th["per_species_material"])
        # a pair in neither transport nor sweep fails, named by (Z, A, material)
        nosweep = P.par_fn_case(eff, 8, sweep=False)
        miss = _pair_fails(P.par_fn_coverage([nosweep]))
        assert miss and str(sorted(set(map(tuple, base["pairs_expected"])) - reached)[0]) in miss[0]
        # union over two synthetic cases (two seeds)
        eff2 = c250(mp, n=8, n_batches=4, seed=12)
        other = P.par_fn_case(eff2, 8, sweep=False)
        both = P.par_fn_coverage([nosweep, other])
        un = {tuple(x) for x in nosweep["pairs_reached_by_transport"]} | {
            tuple(x) for x in other["pairs_reached_by_transport"]}  # fmt: skip
        assert {tuple(x) for x in both["pairs_reached_by_transport"]} == un
        # the ladder, patched to (8, 16): escalation recorded, no PASS asserted
        mp.setattr(P, "PAR_FN_LADDER", (8, 16))
        out = P.par_fn_ladder({"c250": lambda n: c250(mp, n=n, n_batches=4)})
        assert set(out) >= {"n_rec", "n_rec_ladder", "cases", "coverage", "pass"}
        assert [x["n_rec"] for x in out["n_rec_ladder"]] in ([8], [8, 16])
        assert out["n_rec_ladder"][0]["pairs_unreached_by_transport"] > 0
        assert "pairs_sweep_only" in out["coverage"]


def test_par_fn_element_pair_planted_missing_and_cap_reconciliation() -> None:
    with pytest.MonkeyPatch.context() as mp:
        eff = c250(mp, n=8, n_batches=4)
        base = P.par_fn_case(eff, 8)
        ed = base["element_dimension"]
        assert ed["expected"] and set(ed["sweep"]["selected"]) >= set(ed["expected"])
        assert base["n_elements"] == max(len(me) for me in eff.ion_nuclear.mat_elements)
        # plant: remove every selection (transport and sweep) of one (species, element) target
        target = sorted(ed["expected"])[0]
        cut = {**base, "element_dimension": {**ed, "transport": {**ed["transport"], "selected": {
            k: v for k, v in ed["transport"]["selected"].items() if k != target}},
            "sweep": {**ed["sweep"], "selected": {
                k: v for k, v in ed["sweep"]["selected"].items() if k != target}}}}  # fmt: skip
        fails = P.par_fn_coverage([cut])["failures"]
        assert any("selected in neither transport nor sweep" in f and target in f for f in fails)
        assert target not in P.par_fn_coverage([cut])["elements_sweep_only"]  # in neither list
        assert not any("selected in neither" in f for f in P.par_fn_coverage([base])["failures"])
        # a sweep-only (species, element) is listed, not failed
        cov = P.par_fn_coverage([base])
        assert set(cov["elements_sweep_only"]) == set(ed["expected"]) - set(
            ed["transport"]["selected"]
        )
        # generation cap 0: every accepted candidate is suppressed (no event); counts reconcile
        mp.setattr(P.ref, "ION_GENERATION_CAP", 0)
        capped = P.par_fn_case(eff, 8)
    th = capped["thinning"]
    assert th["accepted_suppressed_by_cap"] > 0 and th["events"] == 0
    assert th["accepted"] == th["accepted_suppressed_by_cap"] and th["reconciled"]
    bad = {**capped, "thinning": {**th, "reconciled": False}}
    assert any("thinning accepted" in f for f in P.par_fn_coverage([bad])["failures"])


def test_par_fn_thinning_twin() -> None:
    """Python thinning decision vs the Warp device function on the recorded inputs, call by call."""
    with pytest.MonkeyPatch.context() as mp:
        eff = c250(mp, n=8, n_batches=4)
        base = P.par_fn_case(eff, 8)
        f = base["functions"]["thinning"]
        assert f["pass"] and f["discrete_mismatch"] == 0 and f["calls_transport"] > 0
        assert f["calls_sweep"] == len(P.THINNING_SWEEP)
        br = base["thinning"]["branches"]
        assert (
            br["violation_sweep"] and not br["violation_transport"]
        )  # violation: sweep-covered only
        assert br["accept_transport"]  # rejects are not guaranteed at 8 synthetic histories
        # planted: a flipped Python output fails, named by index and key
        orig = P.record_calls

        def flipped(e: Any, n: int) -> Any:
            rec, extra = orig(e, n)
            k, u, s1, sh, acc, vio = extra["thinning_calls"][0]
            extra["thinning_calls"][0] = (k, u, s1, sh, 1 - acc, vio)
            return rec, extra

        mp.setattr(P, "record_calls", flipped)
        bad = P.par_fn_case(eff, 8)
        mp.setattr(P, "record_calls", orig)
        nosweep = P.par_fn_case(eff, 8, sweep=False)
    fb = bad["functions"]["thinning"]
    assert (
        not fb["pass"]
        and fb["first_mismatches"][0]["index"] == 0
        and fb["first_mismatches"][0]["key"]
    )
    assert any("function thinning fails" in x for x in P.par_fn_coverage([bad])["failures"])
    assert any("violation branch is not covered by the sweep" in x
               for x in P.par_fn_coverage([nosweep])["failures"])  # fmt: skip
    nb = {"accept_transport": False, "reject_transport": False}
    nb_case = {
        **base,
        "thinning": {**base["thinning"], "branches": {**base["thinning"]["branches"], **nb}},
    }
    msgs = P.par_fn_coverage([nb_case])["failures"]
    assert any("no accepts" in x for x in msgs) and any("no rejects" in x for x in msgs)
