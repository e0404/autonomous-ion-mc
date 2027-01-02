"""V3-009 D5a (plan A-11 (4), clarification 3 (7)): the forced-proton unit check of the
``secondary_proton_*`` controls (script ``v3009_b2.py``: ``d5a_run`` / ``d5a_check``).  Synthetic
tests of the statistic run everywhere; the real runs need the cached data (campaign-2 ion table and
the decision-0041 proton table) and are skipped without it unless ``IONMC_REQUIRE_DATA`` or
``IONMC_LV_TIER`` is 1.  The CI smoke (100 MeV, N = 1 000, k = 4) is not evidence; the full D5a
(3 energies x 2 arms x 20 000, k = 3) is LV tier.  Not a clinical claim."""

from __future__ import annotations

import importlib.util
import os
import sys
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "validation" / "scripts" / "nuclear"
LV = os.environ.get("IONMC_LV_TIER") == "1"
REQUIRED = "1" in (os.environ.get("IONMC_REQUIRE_DATA"), os.environ.get("IONMC_LV_TIER"))


def _load(name: str, path: Path) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


B = _load("v3009_b2", SCRIPTS / "v3009_b2.py")


def _res(energy: float, arm: str, unint: Any, exptau: Any, total: Any, r80: float = 100.0,
         **kw: Any) -> dict[str, Any]:  # fmt: skip
    u = np.asarray(unint, dtype=float)
    return {"energy_mev": energy, "arm": arm, "n": 100 * u.shape[0], "n_batches": u.shape[0],
            "pitch_mm": 2.0, "n_planes": u.shape[1], "r80_mm": r80, "unint": u,
            "exptau": np.asarray(exptau, dtype=float), "total": np.asarray(total, dtype=float),
            "tau_sum": np.zeros_like(u), "sp_track_above_250_mm": 1.0, "valid": True,
            "steps_above_250_checked": 5, "tau_increments_above_250": 0,
            "candidates_checked": 0 if arm == "tau" else 4, "candidates_above_250": 0,
            "counters": dict.fromkeys(B.D5A_COUNTERS, 0), "sp_interactions": 0,
            "guard_planes": 0, "guard_primary_crossings": 0, "guard_primary_tau_nonzero_steps": 0,
            "guard_primary_unint_mismatch": 0, "guard_spy_malformed": 0,
            "guard_product_crossings": 0, "guard_product_tau_sum": 0.0, "events_gen1": 0,
            "event_depth_min_mm": None, "event_depth_min_gen1_mm": None, **kw}  # fmt: skip


def _flat(n_planes: int, value: float, jitter: float, nb: int = 10) -> np.ndarray:
    rng = np.random.default_rng(5)
    return 100.0 * value + jitter * rng.standard_normal((nb, n_planes))


def test_d5a_plane_rounds_down() -> None:
    assert B.d5a_plane(100.0, 0.2, 2.0, 80) == 10  # 20 mm -> plane 10
    assert B.d5a_plane(101.0, 0.2, 2.0, 80) == 10  # 20.2 mm -> down
    assert B.d5a_plane(109.9, 0.2, 2.0, 80) == 10  # 21.98 mm -> down
    assert B.d5a_plane(110.0, 0.2, 2.0, 80) == 11
    assert B.d5a_plane(1e6, 0.95, 2.0, 80) == 79  # clipped
    assert B.d5a_plane(0.5, 0.2, 2.0, 80) == 0


def test_d5a_check_pass_fail_and_depths() -> None:
    npl = 100
    e = _flat(npl, 0.9, 0.2)
    tot = np.full((10, npl), 100.0)
    tau = _res(100.0, "tau", e, e, tot)
    nuc = _res(100.0, "nuclear", e + 0.1, e, tot)
    chk = B.d5a_check(tau, nuc)
    assert chk["pass"] and len(chk["points"]) == 5
    assert [p["plane"] for p in chk["points"]] == [10, 20, 30, 40, 47]
    nuc_bad = _res(100.0, "nuclear", e + 5.0, e, tot)  # 5 per 100 >> 3 SE (SE ~ 0.06)
    chk = B.d5a_check(tau, nuc_bad)
    assert not chk["pass"] and not chk["points_pass"]
    # a wide k passes it; the argument is honoured
    assert B.d5a_check(tau, nuc_bad, k=1000.0)["pass"]
    # the statistic uses the TAU arm's R80 (not the nuclear arm's)
    nuc2 = _res(100.0, "nuclear", e, e, tot, r80=50.0)
    assert B.d5a_check(tau, nuc2)["points"][0]["plane"] == 10
    with pytest.raises(ValueError):
        B.d5a_check(tau, _res(100.0, "nuclear", e[:5], e[:5], tot[:5]))


def _guard_pair(npl: int = 100, z250: float = 100.0, products: bool = False
                ) -> tuple[dict[str, Any], dict[str, Any]]:  # fmt: skip
    """A synthetic 300 MeV pair: planes (2 mm) below 0.90 z250 = 90 mm carry tau = 0 for every
    non-interacted crossing.  ``products``: 100 interacted (product) crossings on guarded planes
    20-29 (total - unint = 1 per batch and plane, tau_sum > 0, exptau between unint and total),
    as in the attempt-1 record (amendment D5a-1)."""
    tot = np.zeros((10, npl))
    tot[:, 1:] = 100.0
    ex = tot.copy()
    ex[:, 50:] *= 0.95  # tau > 0 only from plane 50 (100 mm) on
    kw = {"z250_mm": z250, "sp_track_above_250_mm": z250 * 1000.0}  # N = 1000: z250 per history
    tau = _res(300.0, "tau", tot, ex, tot, **kw)
    tau["unint"] = tot.copy()
    nuc = _res(300.0, "nuclear", ex, ex, tot, event_energy_max_mev=249.0,
               event_energies_checked=7, **kw)  # fmt: skip
    nuc["unint"][:, :48] = tot[:, :48]
    nuc["exptau"] = tot.copy()
    nuc["sp_interactions"] = 7
    nuc["candidates_checked"] = 8  # the nuclear arm evaluates a candidate at every event (>= 7)
    sel = np.arange(npl) * 2.0 < 0.9 * z250
    prim = int(tot[:, sel].sum())
    tau.update(guard_planes=int(sel.sum()), guard_primary_crossings=prim)
    nuc.update(guard_planes=int(sel.sum()), guard_primary_crossings=prim, events_gen1=3,
               event_depth_min_gen1_mm=95.0, event_depth_min_mm=95.0)  # fmt: skip
    if products:
        nuc["total"] = np.asarray(nuc["total"]).copy()
        nuc["total"][:, 20:30] += 1.0
        nuc["exptau"] = np.asarray(nuc["exptau"]).copy()
        nuc["exptau"][:, 20:30] = nuc["unint"][:, 20:30] + 0.4
        nuc["tau_sum"] = np.asarray(nuc["tau_sum"]).copy()
        nuc["tau_sum"][:, 20:30] = 0.3
        nuc.update(guard_product_crossings=100, guard_product_tau_sum=30.0,
                   event_depth_min_mm=10.0)  # fmt: skip
    return tau, nuc


def test_d5a_check_300_guard_whole_segment() -> None:
    tau, nuc = _guard_pair()
    chk = B.d5a_check(tau, nuc)
    g = chk["guard"]
    assert (
        g["z250_mm"] == 100.0
        and g["planes_checked"] == 45
        and g["plane_margin_of_z250"] == 0.90
        and g["events_checked"] == 7
    )
    assert g["event_energy_max_mev"] == 249.0
    assert chk["guard_pass"], g
    bad = dict(nuc, event_energy_max_mev=251.0)  # an interaction above 250 MeV
    assert not B.d5a_check(tau, bad)["guard_pass"]
    for key, val in (("tau_increments_above_250", 1), ("steps_above_250_checked", 0)):
        assert not B.d5a_check(tau, dict(nuc, **{key: val}))["guard_pass"]  # whole-trajectory tau
        assert not B.d5a_check(dict(tau, **{key: val}), nuc)["guard_pass"]
    assert chk["guard"]["tau_increments_above_250"] == 0
    assert chk["guard"]["candidates_checked"] == 8 and chk["guard"]["candidates_above_250"] == 0
    for r in (dict(nuc, candidates_above_250=1), dict(nuc, candidates_checked=-1),
              dict(nuc, candidates_checked=0), dict(nuc, candidates_checked=6)):  # fmt: skip
        assert not B.d5a_check(tau, r)["guard_pass"]  # dead spy / fewer candidates than events
    g7 = B.d5a_check(tau, dict(nuc, candidates_checked=7))["guard"]
    assert g7["pass"] and g7["candidate_spy_live"] and g7["tau_arm_candidates_zero"]
    assert g7["nuclear_candidates_cover_events"]
    g_t = B.d5a_check(dict(tau, candidates_checked=1), nuc)["guard"]  # tau arm saw a candidate
    assert not g_t["pass"] and not g_t["tau_arm_candidates_zero"] and not g_t["candidate_spy_live"]
    assert not B.d5a_check(tau, dict(nuc, candidates_checked=0))["guard"][
        "nuclear_candidates_cover_events"]  # fmt: skip
    assert not B.d5a_check(dict(tau, candidates_above_250=2), nuc)["guard_pass"]
    assert chk["guard"]["steps_above_250_checked"] == 10
    bad = dict(nuc, event_energies_checked=6)  # event records do not match sp_interactions
    assert not B.d5a_check(tau, bad)["guard_pass"]
    bad = dict(tau, tau_sum=np.where(np.arange(100) == 30, 1.0, 0.0) * np.ones((10, 100)))
    assert not B.d5a_check(bad, nuc)["guard_pass"]  # tau accumulated deep inside the guard
    nuc_i = dict(nuc, unint=np.asarray(nuc["unint"]) - np.where(np.arange(100) == 30, 1.0, 0.0))
    assert not B.d5a_check(tau, nuc_i)["guard_pass"]  # an interaction on a guarded plane
    for r in (dict(tau, sp_track_above_250_mm=1.5e5), dict(tau, sp_track_above_250_mm=0.0)):
        assert not B.d5a_check(r, nuc)["guard_pass"]  # track length outside [0.9, 1.1] z250
    assert not B.d5a_check(dict(tau, z250_mm=None), nuc)["guard_pass"]  # fail closed
    ex, tt = tau["exptau"], tau["total"]
    low = B.d5a_check(_res(200.0, "tau", ex, ex, tt), _res(200.0, "nuclear", ex, ex, tt))
    assert "guard" not in low  # the guard rows apply only above 250 MeV


def _g(tau: Mapping[str, Any], nuc: Mapping[str, Any]) -> dict[str, Any]:
    return B._d5a_guard(tau, nuc)  # type: ignore[no-any-return]


def test_d5a_guard_amended_nuclear_proxy_b_prime() -> None:
    """Amendment D5a-1: the nuclear arm's literal (b) is replaced by (b'1)-(b'4)."""
    tau, nuc = _guard_pair(products=True)  # product crossings with tau > 0 on guarded planes
    g = _g(tau, nuc)
    assert g["pass"], g
    assert g["nuclear_arm_tau_sum_max"] > 0 and not g["nuclear_arm_unint_equals_total"]  # info
    assert g["guard_product_crossings"] == 100 and g["guard_product_tau_sum"] == 30.0
    assert g["event_depth_min_mm"] == 10.0 and g["event_depth_min_gen1_mm"] == 95.0
    assert g["guard_planes_tau"] == g["planes_checked"] == 45
    assert _g(*_guard_pair())["pass"]
    # (b'2) a primary step with tau != 0 / an unint != total mismatch / a malformed spy call
    for key in ("guard_primary_tau_nonzero_steps", "guard_primary_unint_mismatch",
                "guard_spy_malformed"):  # fmt: skip
        assert not _g(tau, dict(nuc, **{key: 1}))["pass"], key
        assert not _g(dict(tau, **{key: 1}), nuc)["pass"], key
    assert not _g(tau, dict(nuc, guard_primary_crossings=nuc["guard_primary_crossings"] - 1))[
        "pass"
    ]
    assert not _g(tau, dict(nuc, guard_primary_crossings=0, guard_planes=45))["pass"]
    assert not _g(dict(tau, guard_planes=44), nuc)["pass"]  # the spy's G differs from the guard's
    assert not _g(dict(tau, guard_product_crossings=1), nuc)["pass"]  # a tau-arm product
    # (b'3) product count differs from the tally; the bracket unint <= exptau <= total
    assert not _g(tau, dict(nuc, guard_product_crossings=99))["pass"]
    over = np.asarray(nuc["exptau"]).copy()
    over[0, 21] = over[0, 21] + 1.0  # exptau > total
    assert not _g(tau, dict(nuc, exptau=over))["pass"]
    under = np.asarray(nuc["exptau"]).copy()
    under[0, 21] = np.asarray(nuc["unint"])[0, 21] - 0.5  # exptau < unint
    assert not _g(tau, dict(nuc, exptau=under))["pass"]
    # (b'1) the nuclear unint differs from the tau total in one cell
    u1 = np.asarray(nuc["unint"]).copy()
    u1[2, 5] -= 1.0
    assert not _g(tau, dict(nuc, unint=u1))["pass"]
    # (b'4) a generation-1 event shallower than 0.90 z250 = 90 mm; generation >= 2 depth is info
    assert not _g(tau, dict(nuc, event_depth_min_gen1_mm=89.9))["pass"]
    assert _g(tau, dict(nuc, event_depth_min_gen1_mm=90.0))["pass"]
    assert not _g(tau, dict(nuc, events_gen1=0))["pass"]
    assert _g(tau, dict(nuc, event_depth_min_mm=1.0))["pass"]
    # the tau-arm proxy is kept in full; a missing spy field fails closed
    bad_tau = dict(tau, tau_sum=np.where(np.arange(100) == 30, 1.0, 0.0) * np.ones((10, 100)))
    assert not _g(bad_tau, nuc)["pass"]
    for key in (*B.SPY_INT_KEYS, "event_depth_min_gen1_mm"):
        for arm in ("tau", "nuclear"):
            if arm == "tau" and key == "event_depth_min_gen1_mm":
                continue  # the tau arm has no events: the depth field is read from the nuclear arm
            t2, n2 = dict(tau), dict(nuc)
            del (t2 if arm == "tau" else n2)[key]
            assert not _g(t2, n2)["pass"], (arm, key)
    n3 = dict(nuc)
    del n3["guard_product_tau_sum"]  # information only: absence does not fail
    assert _g(tau, n3)["pass"]


def test_d5a_depth_filtered_spies_with_positional_arguments() -> None:
    """The ``_sp_step`` / ``_event`` spies of ``d5a_run`` read (deposit, z0, z1) and ``pos``
    positionally; checked against the transport signatures, and against a fake step."""
    import inspect

    from ionmc.transport import reference as ref

    sig = list(inspect.signature(ref._Reference._sp_step).parameters)
    assert sig[-3:] == ["deposit", "z0", "z1"]
    esig = list(inspect.signature(ref._Reference._event).parameters)
    assert esig[esig.index("t1") + 1] == "pos"
    assert ref.SP_PITCH_MM == B.D5_PITCH_MM


def test_d5a_all_with_a_fake_runner_and_seeds() -> None:
    seen: list[tuple[float, int, str]] = []
    npl = 60
    e = _flat(npl, 0.9, 0.2)
    tot = np.full((10, npl), 100.0)

    def fake(en: float, n: int, sd: int, arm: str, nb: int) -> dict[str, Any]:
        seen.append((en, sd, arm))
        return _res(en, arm, e, e, tot, sp_track_above_250_mm=1.0)

    def fake300(en: float, n: int, sd: int, arm: str, nb: int) -> dict[str, Any]:
        t, u = _guard_pair()
        return t if arm == "tau" else u

    out = B.d5a_all(1000, (300.0,), 3.0, 10, runner=fake300)
    assert out["status"] == "PASS" and seen == []
    out = B.d5a_all(1000, (100.0, 200.0), 3.0, 10, runner=fake)
    assert out["status"] == "PASS" and out["invalid_reasons"] == []
    assert [(s[0], s[1]) for s in seen[:4:2]] == [(100.0, 30092503), (200.0, 30092504)]
    assert all(seen[i][1] == seen[i + 1][1] for i in (0, 2))  # both arms share the seed
    assert [s[2] for s in seen[:2]] == ["tau", "nuclear"]


def test_d5a_all_requires_valid_arms_and_zero_counters() -> None:
    npl = 60
    e = _flat(npl, 0.9, 0.2)
    tot = np.full((10, npl), 100.0)

    def make(**over: Any) -> Any:
        def run(en: float, n: int, sd: int, arm: str, nb: int) -> dict[str, Any]:
            extra = over if arm == "nuclear" else {}
            return _res(en, arm, e, e, tot, **extra)

        return run

    assert B.d5a_all(1000, (100.0,), 3.0, 10, runner=make())["status"] == "PASS"
    out = B.d5a_all(1000, (100.0,), 3.0, 10, runner=make(valid=False))
    assert out["status"] == "FAIL" and "invalid" in out["invalid_reasons"][0]
    for c in B.D5A_COUNTERS:
        cnt = dict.fromkeys(B.D5A_COUNTERS, 0) | {c: 2}
        out = B.d5a_all(1000, (100.0,), 3.0, 10, runner=make(counters=cnt))
        assert out["status"] == "FAIL" and c in out["invalid_reasons"][0]
    no_valid = make()

    def run2(en: float, n: int, sd: int, arm: str, nb: int) -> dict[str, Any]:
        r: dict[str, Any] = dict(no_valid(en, n, sd, arm, nb))
        r.pop("valid")  # fail closed when the flag is absent
        return r

    assert B.d5a_all(1000, (100.0,), 3.0, 10, runner=run2)["status"] == "FAIL"


def _have_data() -> bool:
    from ionmc.data import cache

    d = Path(cache.resolve_cache_dir(None)) / "derived"
    return all(
        (d / f"nuclear-ion-{t}.json").is_file() or any(d.glob(f"*{t[:8]}*")) for t in (B.TABLE_ID,)
    )  # the ion table; the 0041 table is read by the option


def _require_data() -> None:
    try:
        ok = _have_data()
    except Exception:  # noqa: BLE001 - an unresolvable cache is "no data"
        ok = False
    if not ok:
        if REQUIRED:
            pytest.fail("D5a: the campaign-2 ion table is not in the data cache")
        pytest.skip("campaign-2 ion table not in the data cache")


def test_d5a_smoke_100mev() -> None:
    """CI smoke: 100 MeV, N = 1 000, both arms, k = 4 (not evidence)."""
    _require_data()
    sd = B.seed(5, 0)
    tau = B.d5a_run(100.0, 1000, sd, "tau")
    nuc = B.d5a_run(100.0, 1000, sd, "nuclear")
    for r in (tau, nuc):  # the injection invariants (d5a_run itself refuses violations)
        assert r["forced_events"] == 1000 and r["birth_depth_max_mm"] < 2.0
        assert r["total"].shape[0] == 10 and r["total"].sum() > 0
        assert r["r80_mm"] > 0.0
    assert (tau["unint"] == tau["total"]).all()  # tau draws nothing
    assert tau["sp_interactions"] == 0 and nuc["sp_interactions"] > 0
    assert (nuc["total"] == tau["total"])[:, 0].all()
    chk = B.d5a_check(tau, nuc, k=B.D5A_K_SMOKE)
    assert chk["pass"], chk


def test_d5a_spies_live_at_300mev_reconcile_with_the_tally() -> None:
    """Small real 300 MeV run (N = 200, not evidence): the depth-filtered step spy and the event
    spy (positional ``(deposit, z0, z1)`` / ``pos``) are live and reconcile exactly with the
    tally on the guarded planes (amendment D5a-1 (b'1)-(b'4))."""
    _require_data()
    sd = B.seed(5, 2)
    tau = B.d5a_run(300.0, 200, sd, "tau")
    nuc = B.d5a_run(300.0, 200, sd, "nuclear")
    g = B._d5a_guard(tau, nuc)
    gp = g["planes_checked"]
    assert gp > 0 and tau["guard_planes"] == nuc["guard_planes"] == gp
    for r in (tau, nuc):
        assert r["guard_spy_malformed"] == 0 and r["guard_primary_crossings"] > 0
        assert r["guard_primary_tau_nonzero_steps"] == 0 and r["guard_primary_unint_mismatch"] == 0
        assert r["guard_primary_crossings"] == int(r["unint"][:, :gp].sum())
        assert r["guard_product_crossings"] == int((r["total"] - r["unint"])[:, :gp].sum())
    assert tau["guard_product_crossings"] == 0 and tau["events_gen1"] == 0
    assert nuc["events_gen1"] > 0 and nuc["event_depth_min_gen1_mm"] > 0.0
    assert (nuc["unint"][:, :gp] == tau["total"][:, :gp]).all()
    assert g["guard_spy_clean"] and g["guard_product_crossings_equal_tally"], g
    low = B.d5a_run(100.0, 100, B.seed(5, 0), "tau")  # <= 250 MeV: no guarded planes
    assert low["guard_planes"] == 0 and low["guard_primary_crossings"] == 0


@pytest.mark.skipif(not LV, reason="LV tier (IONMC_LV_TIER=1): the full frozen D5a")
def test_d5a_full() -> None:
    _require_data()
    out = B.d5a_all(B.D5A_N, B.D5A_ENERGIES, B.D5A_K, attempt=2)
    assert out["status"] == "PASS", [p["check"] for p in out["energies"]]


def test_d5a_counters_fail_closed() -> None:
    ok = {**dict.fromkeys(B.D5A_COUNTERS, 0), "other": 3}
    assert B.d5a_counters(ok) == dict.fromkeys(B.D5A_COUNTERS, 0)
    missing_key = {"nuclear_conservation": 0, "majorant_violation": 0}
    for blk in (None, {}, missing_key):
        with pytest.raises(SystemExit, match="missing counter"):
            B.d5a_counters(blk)
    with pytest.raises(SystemExit, match="missing counter nuclear_conservation"):
        B.d5a_counters({"nuclear_conservation": True})  # not an integer


def test_d5a_all_missing_counters_fail() -> None:
    npl = 60
    e = _flat(npl, 0.9, 0.2)
    tot = np.full((10, npl), 100.0)
    for bad in (None, {"nuclear_conservation": 0, "majorant_violation": 0}):

        def run(en: float, n: int, sd: int, arm: str, nb: int, bad: Any = bad) -> dict[str, Any]:
            r = _res(en, arm, e, e, tot)
            if arm == "nuclear":
                r["counters"] = bad
            return r

        out = B.d5a_all(1000, (100.0,), 3.0, 10, runner=run)
        assert out["status"] == "FAIL"
        assert any("missing counter" in x for x in out["invalid_reasons"])


def test_candidate_spy_injected_candidate_above_250_fails_the_guard() -> None:
    from types import SimpleNamespace

    calls: list[float] = []

    def real(self: Any, h: int, batch: int, gid: int, nc: int, rows: Any, s_hat: float,
             energy: float, *a: Any) -> tuple[int, float, bool]:  # fmt: skip
        calls.append(energy)
        return nc + 1, 0.0, False

    stats = [0, 0]
    spy = B.d5a_candidate_spy(real, stats)
    frag = SimpleNamespace(_sp_ctx=True, generation=1, _d5_last_e_pre=0.0)
    primary = SimpleNamespace(_sp_ctx=False, generation=0)
    assert spy(frag, 0, 0, 5, 1, None, 1.0, 200.0) == (2, 0.0, False)  # below 250: counted only
    spy(primary, 0, 0, 0, 1, None, 1.0, 900.0)  # not a fragment proton: ignored
    assert stats == [1, 0] and calls == [200.0, 900.0]
    spy(frag, 0, 0, 5, 1, None, 1.0, 260.0)  # injected: candidate energy above 250 MeV
    assert stats == [2, 1]
    frag2 = SimpleNamespace(_sp_ctx=True, generation=2, _d5_last_e_pre=251.0)
    spy(frag2, 0, 0, 6, 1, None, 1.0, 249.0)  # the step began above 250 MeV
    assert stats == [3, 2]
    # the guard of a result carrying that count FAILS
    tau, nuc = _guard_pair()
    assert B.d5a_check(tau, dict(nuc, candidates_checked=stats[0],
                                 candidates_above_250=stats[1]))["guard_pass"] is False  # fmt: skip
    assert not B.d5a_check(tau, dict(nuc, candidates_checked=3, candidates_above_250=0))[
        "guard_pass"]  # fewer candidates than the 7 events: spy not live  # fmt: skip
    assert B.d5a_check(tau, dict(nuc, candidates_checked=7, candidates_above_250=0))["guard_pass"]
