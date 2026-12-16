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


def test_par_fn_expected_pairs_cover_every_configured_species(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Review finding 4: expected = all species rows of the ion table x all material nuclides, never
    the pairs the run happened to exercise; dropping a species from the seen set names the pair."""
    with pytest.MonkeyPatch.context() as mp:
        eff = c250(mp, n=8, n_batches=4)
        it = eff.ion_nuclear
        expected = {(s, m) for s in it.rows for m in range(len(it.mat_elements))}
        base = P.par_fn_case(eff, 8)
        assert set(map(tuple, base["pairs_seen"])) == expected and not base["pairs_missing"]
        assert base["calls_sweep"]["sigma"] > 0
        assert len(base["pairs_reached_by_transport"]) < len(expected)
        covb = P.par_fn_coverage([base])
        assert covb["calls_total"]["sweep"] > 0
        assert not any("never called" in f or "class never" in f for f in covb["failures"])
        nosweep = P.par_fn_case(eff, 8, sweep=False)
        assert len(nosweep["pairs_missing"]) == 15
        assert any("never called" in f for f in P.par_fn_coverage([nosweep])["failures"])
        seen = sorted({p[0] for p in base["pairs_reached_by_transport"]})
        drop = seen[0]
        orig = P.record_calls

        def filtered(e: Any, n: int) -> Any:
            rec, extra = orig(e, n)
            rec.sigma = [x for x in rec.sigma if x[0] != drop]
            return rec, extra

        mp.setattr(P, "record_calls", filtered)
        cut = P.par_fn_case(eff, 8, sweep=False)
    assert (drop, 0) in [tuple(p) for p in cut["pairs_missing"]]
    cov = P.par_fn_coverage([cut])
    assert not cov["pass"] and any(f"({drop}, 0)" in f for f in cov["failures"])
