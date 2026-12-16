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


def test_par_fn_pairs_by_transport_and_ladder(monkeypatch: pytest.MonkeyPatch) -> None:
    """Pair coverage is by TRANSPORT-recorded calls (the sweep never supplies pairs); the ladder
    escalates N_rec and records it; classes record transport / sweep reach."""
    with pytest.MonkeyPatch.context() as mp:
        eff = c250(mp, n=8, n_batches=4)
        it = eff.ion_nuclear
        expected = {(s, m) for s in it.rows for m in range(len(it.mat_elements))}
        base = P.par_fn_case(eff, 8)
        reached = set(map(tuple, base["pairs_reached_by_transport"]))
        assert set(map(tuple, base["pairs_missing_transport"])) == expected - reached
        assert len(base["pairs_missing_transport"]) == 15  # no escalation: the missing pairs FAIL
        assert set(map(tuple, base["pairs_reached_by_sweep_report_only"])) == expected
        assert base["calls_sweep"]["sigma"] > 0
        cov = P.par_fn_coverage([base])
        assert not cov["pass"] and any("never called by transport" in f for f in cov["failures"])
        assert cov["calls_total"]["sweep"] > 0
        cr = base["class_reach"]
        assert cr["node"]["below_floor"]["sweep"] and not cr["node"]["below_floor"]["transport"]
        # classes transport can reach must be reached by transport: sweep-only 'interior' fails
        fake = {
            **base,
            "pairs_missing_transport": [],
            "class_reach": {
                "node": {c: {"transport": False, "sweep": True} for c in P.NODE_CLASSES},
                "z1": cr["z1"],
            },
        }
        assert any("class interior not reached by transport" in f
                   for f in P.par_fn_coverage([fake])["failures"])  # fmt: skip
        # dropping one transport-recorded species names its pair
        drop = sorted({p[0] for p in base["pairs_reached_by_transport"]})[0]
        orig = P.record_calls

        def filtered(e: Any, n: int) -> Any:
            rec, extra = orig(e, n)
            rec.sigma = [x for x in rec.sigma if x[0] != drop]
            return rec, extra

        mp.setattr(P, "record_calls", filtered)
        cut = P.par_fn_case(eff, 8)
        mp.setattr(P, "record_calls", orig)
        assert (drop, 0) in [tuple(p) for p in cut["pairs_missing_transport"]]
        assert any(f"({drop}, 0)" in f for f in P.par_fn_coverage([cut])["failures"])
        # the ladder, patched to (8, 16) on the synthetic world
        mp.setattr(P, "PAR_FN_LADDER", (8, 16))
        out = P.par_fn_ladder({"c250": lambda n: c250(mp, n=n, n_batches=4)})
        assert [x["n_rec"] for x in out["n_rec_ladder"]] in ([8], [8, 16]) and out["n_rec"] in (
            8,
            16,
        )
        assert set(out) >= {"n_rec", "n_rec_ladder", "cases", "coverage", "pass"}
        assert out["n_rec_ladder"][0]["transport_coverage_failures"]  # level 8 is not enough
        assert len(out["n_rec_ladder"]) == 2
