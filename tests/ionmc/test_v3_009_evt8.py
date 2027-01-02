"""V3-009 A-7(ii) EVT-8: partition feasibility.  Build-time exclusion (zero-momentum closure
infeasible at the lowest node a node can be drawn at) plus the deterministic runtime lambda
fallback; event-level ``partition_failure`` = 0 on the frozen grid.  The synthetic-table points run
in CI, the full-table points in the LV tier.  Not a clinical claim."""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc.data import ame as ame_mod
from ionmc.data import cache
from ionmc.data.registry import DATASETS
from ionmc.nuclear import ion_build as B
from ionmc.nuclear import ion_events as IE
from ionmc.nuclear.ion_tables import NuclearIonTable
from ionmc.nuclear.tables import NuclearTableStaleError
from ionmc.physics.projectiles import PROTON
from ionmc.transport import reference as ref

LV = os.environ.get("IONMC_LV_TIER") == "1"
GRID_E = (10.0, 15.0, 20.0, 30.0, 50.0, 75.0, 100.0, 150.0, 200.0, 300.0, 430.0)
TARGETS = ("H", "O")
NAMED = ((2, 4), (6, 12), (8, 16))
FULL_TABLE_ID = "d882c587a07ef61e31aa60e1f979604066df15ab12256c363c3203a6b556d095"
N_EVENTS = 2000


def _world() -> Any:
    if "v3009_world" in sys.modules:
        return sys.modules["v3009_world"]
    p = Path(__file__).resolve().parent / "_v3_009_world.py"
    spec = importlib.util.spec_from_file_location("v3009_world", p)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_world"] = mod
    spec.loader.exec_module(mod)
    return mod


W = _world()


@pytest.fixture(scope="module")
def world() -> Any:
    return W.get_world()


def _kin(table: NuclearIonTable) -> IE.IonKinematics:
    return IE.IonKinematics.from_sidecar(table.info)


def _uni_stream(seed: int) -> tuple[Any, list[tuple[int, int]]]:
    rng = np.random.default_rng(seed)
    cache_u: dict[tuple[int, int], float] = {}
    calls: list[tuple[int, int]] = []

    def uni(att: int, slot: int) -> float:
        calls.append((att, slot))
        if (att, slot) not in cache_u:
            cache_u[att, slot] = 1.0 - float(rng.random())  # in (0, 1]
        return cache_u[att, slot]

    return uni, calls


def evt8_point(
    table: NuclearIonTable,
    targets: dict[str, IE.TargetNuclide],
    zp: int,
    ap: int,
    elem: str,
    e_per_u: float,
    n: int,
    seed: int,
) -> dict[str, float]:
    """``n`` events at one grid point: failures, fallbacks, mean lambda of the fallbacks.  A point
    with zero interaction rate (everything excluded or below threshold) has ``rate0`` = 1."""
    kin = _kin(table)
    if table.sigma_rate(zp, ap, elem, e_per_u) <= 0.0:
        return {"rate0": 1.0, "n": 0, "fail": 0, "fallback": 0, "mean_lambda": float("nan")}
    fail = fb = 0
    lam_sum = 0.0
    for i in range(n):
        uni, _ = _uni_stream(seed + i)
        try:
            ev = IE.sample_ion_event(
                table, zp, ap, elem, targets[elem], e_per_u * ap, (0.0, 0.0, 1.0), uni, kin
            )
        except Exception as exc:  # a zero-rate draw of a rate>0 point must not occur
            raise AssertionError(f"{zp}-{ap} {elem} {e_per_u}: {exc!r}") from exc
        fail += ev.status != "ok"
        if ev.status == "ok" and ev.lam < 1.0:
            fb += 1
            lam_sum += ev.lam
    return {
        "rate0": 0.0, "n": n, "fail": fail, "fallback": fb,
        "mean_lambda": lam_sum / fb if fb else float("nan"),
    }  # fmt: skip


# ------------------------------------------------------------------------------ EVT-8 (CI)
@pytest.mark.parametrize("zp_ap", NAMED, ids=lambda t: f"{t[0]}-{t[1]}")
@pytest.mark.parametrize("elem", TARGETS)
def test_evt8_named_projectiles_synthetic_table(
    world: Any, zp_ap: tuple[int, int], elem: str, capsys: pytest.CaptureFixture[str]
) -> None:
    zp, ap = zp_ap
    rows = []
    for e in GRID_E:
        r = evt8_point(world.table, world.targets, zp, ap, elem, e, N_EVENTS, 7_000_000 + int(e))
        rows.append((e, r))
        assert r["fail"] == 0, f"EVT-8: {zp}-{ap} on {elem} at {e} MeV/u: {r}"
    with capsys.disabled():
        print(
            f"EVT-8 synthetic {zp}-{ap} {elem} fallback fraction by E/A: "
            + ", ".join(
                f"{e:g}:{(r['fallback'] / r['n']) if r['n'] else float('nan'):.4f}"
                f"(lam {r['mean_lambda']:.3f})"
                for e, r in rows
            )
        )


def test_evt8_every_table_species_synthetic(world: Any) -> None:
    """Every Z >= 2 species of the table (the re-interacting fragments), reduced event count."""
    for zp, ap in world.table.projectiles:
        for elem in TARGETS:
            for e in GRID_E:
                r = evt8_point(world.table, world.targets, zp, ap, elem, e, 150, 8_000_000 + int(e))
                assert r["fail"] == 0, f"{zp}-{ap} {elem} {e}: {r}"


@pytest.mark.skipif(not LV, reason="full-table EVT-8 grid runs in the LV tier")
def test_evt8_full_table_lv(capsys: pytest.CaptureFixture[str]) -> None:
    from ionmc import config as cfg

    derived = Path(cache.resolve_cache_dir(None)) / "derived"
    if not (derived / f"nuclear-ion-{FULL_TABLE_ID}.json").is_file():
        if os.environ.get("IONMC_REQUIRE_DATA") == "1":
            pytest.fail(f"IONMC_REQUIRE_DATA=1 but table {FULL_TABLE_ID[:8]} is not cached")
        pytest.skip("full table not in the cache")
    tab = NuclearIonTable.load(FULL_TABLE_ID)
    targets = cfg._ion_targets(tab)
    worst = 0.0
    for zp, ap in tab.projectiles:
        for elem in TARGETS:
            for e in GRID_E:
                r = evt8_point(tab, targets, zp, ap, elem, e, N_EVENTS, 9_000_000 + int(e))
                assert r["fail"] == 0, f"full table {zp}-{ap} {elem} {e}: {r}"
                if r["n"]:
                    worst = max(worst, r["fallback"] / r["n"])
                    if (zp, ap) in NAMED:
                        with capsys.disabled():
                            print(
                                f"EVT-8 full {zp}-{ap} {elem} {e:g}: fallback "
                                f"{r['fallback'] / r['n']:.4f} lam {r['mean_lambda']:.3f}"
                            )
    assert worst >= 0.0  # fallback fractions are reported above (not bounded)


# ---------------------------------------------------------------- lambda fallback properties
def _fallback_events(world: Any, n_try: int = 400) -> list[tuple[int, Any, list[Any]]]:
    out: list[tuple[int, Any, list[Any]]] = []
    kin = _kin(world.table)
    for zp, ap in NAMED:
        for elem in TARGETS:
            for e in (12.0, 20.0, 30.0, 45.0, 60.0, 90.0, 130.0):
                if world.table.sigma_rate(zp, ap, elem, e) <= 0.0:
                    continue
                for i in range(n_try // 4):
                    uni, calls = _uni_stream(31_000 + i)
                    ev = IE.sample_ion_event(
                        world.table,
                        zp,
                        ap,
                        elem,
                        world.targets[elem],
                        e * ap,
                        (0.0, 0.0, 1.0),
                        uni,
                        kin,
                    )
                    if ev.status == "ok" and ev.lam < 1.0:
                        out.append((31_000 + i, (zp, ap, elem, e), calls))
                if len(out) >= 25:
                    return out
    return out


def test_lambda_fallback_is_used_consumes_no_extra_uniforms_and_is_deterministic(
    world: Any,
) -> None:
    kin = _kin(world.table)
    found = _fallback_events(world)
    assert found, "no fallback event found: the test needs the fallback path"
    for seed, (zp, ap, elem, e), calls in found[:25]:
        # the same set of requested (attempt, slot) pairs as 17 failed draws: attempt 0 slots
        # 0..2, attempts 1..redraw_max + 1 slots 0..4 n_pieces - 1; nothing else
        atts = {a for a, _ in calls}
        assert atts <= set(range(kin.redraw_max + 2)) and kin.redraw_max + 1 in atts
        assert {s for a, s in calls if a == 0} <= {0, 1, 2}
        assert max(s for _, s in calls) < 4 * 16
        # bitwise determinism: the same event, the same lambda and products
        runs = []
        for _ in range(2):
            uni, _ = _uni_stream(seed)
            ev = IE.sample_ion_event(
                world.table, zp, ap, elem, world.targets[elem], e * ap, (0.0, 0.0, 1.0), uni, kin
            )
            runs.append(ev)
        a, b = runs
        assert a.lam == b.lam and 0.0 <= a.lam < 1.0 and a.n_draws == kin.redraw_max + 1
        assert a.p_res.tobytes() == b.p_res.tobytes()
        for pa_, pb_ in zip(a.products, b.products, strict=True):
            assert pa_.p_lab.tobytes() == pb_.p_lab.tobytes()


def test_non_fallback_events_request_only_the_attempts_they_use(world: Any) -> None:
    """For an event that does not fall back the uniforms requested are exactly attempt 0 (3
    slots) and attempts 1..n_draws (the draw of attempt ``n_draws`` closes it)."""
    kin = _kin(world.table)
    seen = 0
    for i in range(60):
        uni, calls = _uni_stream(41_000 + i)
        ev = IE.sample_ion_event(
            world.table, 6, 12, "O", world.targets["O"], 200.0 * 12, (0.0, 0.0, 1.0), uni, kin
        )
        assert ev.status == "ok" and ev.lam == 1.0
        assert {a for a, _ in calls} == set(range(ev.n_draws + 1))
        seen += 1
    assert seen == 60


def test_philox_event_block_reservation_is_unchanged() -> None:
    assert ref.ION_EVENT_BLOCKS == 290 == 1 + (16 + 1) * 17


def test_lambda_bisection_is_feasible_monotone_and_maximal(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Feasibility is monotone in lambda on sampled events; the returned lambda is feasible and
    within 2**-40 of the boundary."""
    kin = _kin(world.table)
    captured: list[Any] = []
    real = IE.largest_feasible_lambda

    def spy(feasible: Any) -> float:
        captured.append(feasible)
        return real(feasible)

    monkeypatch.setattr(IE, "largest_feasible_lambda", spy)
    n_checked = 0
    for seed, (zp, ap, elem, e), _ in _fallback_events(world, 150)[:20]:
        captured.clear()
        uni, _c = _uni_stream(seed)
        ev = IE.sample_ion_event(
            world.table, zp, ap, elem, world.targets[elem], e * ap, (0.0, 0.0, 1.0), uni, kin
        )
        assert captured and ev.status == "ok"
        feas = captured[0]
        lams = np.linspace(0.0, 1.0, 257)
        flags = [bool(feas(float(x))) for x in lams[:-1]]  # lambda = 1 is infeasible by design
        assert flags[0], "lambda = 0 must be feasible"
        first_bad = flags.index(False) if False in flags else len(flags)
        assert all(flags[:first_bad]) and not any(flags[first_bad:]), "feasibility not monotone"
        assert feas(ev.lam)
        n_checked += 1
    assert n_checked > 0


def test_largest_feasible_lambda_on_a_monotone_predicate() -> None:
    lam = IE.largest_feasible_lambda(lambda x: x <= 0.3)
    assert 0.3 - 2.0**-40 <= lam <= 0.3
    assert IE.largest_feasible_lambda(lambda x: x <= 0.3) == lam  # deterministic
    assert IE.largest_feasible_lambda(lambda x: x == 0.0) == 0.0
    assert IE.LAMBDA_BISECTION_ITERATIONS == 40


def test_zero_momentum_feasibility_is_monotone_in_energy(world: Any) -> None:
    """The build-time rule relies on feasibility being non-decreasing in energy."""
    for zp, ap in NAMED:
        m_t = world.targets["H"].mass_mev
        for za_f, counts in (
            ((0, 0), (0, 0, 0, 0, 0, ap // 4)),
            ((zp - 1, ap - 1), (1, 0, 0, 0, 0, 0)),
        ):
            prev = False
            for e in np.geomspace(5.0, 1000.0, 80):
                try:
                    ok = IE.zero_momentum_feasible(zp, ap, m_t, za_f, counts, float(e) * ap)
                except Exception:
                    break
                assert ok or not prev, f"feasible then infeasible at {e}"
                prev = ok


# ------------------------------------------------------------------ build-time exclusion
def _ame() -> dict[tuple[int, int], Any]:
    cdir = cache.resolve_cache_dir()
    try:
        path = cache.verify("ame2020-mass", cdir)
    except (FileNotFoundError, cache.IntegrityError):
        if os.environ.get("IONMC_REQUIRE_DATA") == "1":
            pytest.fail("IONMC_REQUIRE_DATA=1 but ame2020-mass is not cached")
        pytest.skip("AME2020 not in the cache")
    return ame_mod.load_ame2020(Path(path).read_text())


ELEMS = (("H", 1, 1), ("O", 8, 16))
PROJ = [(6, 12), (2, 4)]


@pytest.fixture(scope="module")
def mini() -> tuple[dict[str, Any], dict[str, Any], B.IonBuildOptions, dict[Any, Any]]:
    ame = _ame()
    opts = B.IonBuildOptions(n_grid=9, z1_n_grid=8, require_closure=False, calibrated=())
    arrays, meta = B.build_ion_arrays(PROJ, ELEMS, opts, ame, {})
    return arrays, meta, opts, dict(ame)


def _write(tmp: Path, arrays: Any, meta: Any, opts: B.IonBuildOptions) -> Any:
    src = {
        s: {"sha256": DATASETS[s].sha256, "version": DATASETS[s].version, "role": DATASETS[s].role}
        for s in B.SOURCE_IDS
    }
    return B.write_ion_table(tmp / "derived", arrays, meta, PROJ, ELEMS, opts, src)


def test_builder_version_and_array_schema() -> None:
    from ionmc.nuclear.ion_tables import ARRAY_SCHEMA

    assert B.BUILDER_VERSION == "ionmc-nuclear-ion-builder-5"
    assert ARRAY_SCHEMA["partition_excluded_mb"] == (("P", "T", "G"), "float64")


def test_excluded_channels_are_absent_from_the_cdf_and_present_in_sigma_dropped(
    mini: Any,
) -> None:
    a, meta, _, ame = mini
    g, sig, cdf = a["grid_e_per_u"], a["chan_sigma_mb"], a["chan_cdf"]
    ex, drp, unr = a["partition_excluded_mb"], a["dropped_sigma_mb"], a["unregistered_dropped_mb"]
    assert ex.max() > 0.0, "the mini grid must exercise the exclusion"
    assert np.all(drp >= unr + ex - 1e-9)
    srr, eff = a["sigma_r_mb"], a["sigma_eff_mb"]
    assert np.max(np.abs(np.where(srr > 0, srr - drp - eff, 0.0))) <= 1e-12 * srr.max()
    n_live = 0
    for ip, (zp, ap) in enumerate(PROJ):
        for it, (_, zt, at) in enumerate(ELEMS):
            m_t = (
                PROTON.mass_mev
                if (zt, at) == (1, 1)
                else float(ame_mod.nuclear_mass_mev(ame, zt, at))
            )
            for ig in range(g.size):
                e_low = float(g[max(ig - 1, 0)]) * ap
                for c in np.nonzero(sig[ip, it, ig] > 0.0)[0]:
                    zf = (int(a["chan_za"][ip, c, 0]), int(a["chan_za"][ip, c, 1]))
                    for k in np.nonzero(a["part_w"][ip, it, ig, c] > 0.0)[0]:
                        cn = tuple(int(x) for x in a["part_counts"][ip, it, ig, c, k])
                        assert IE.zero_momentum_feasible(zp, ap, m_t, zf, cn, e_low), (
                            ip,
                            it,
                            ig,
                            c,
                            k,
                        )
                        n_live += 1
                if srr[ip, it, ig] > 0.0 and eff[ip, it, ig] <= 0.0:  # fully excluded: zero row
                    assert np.all(cdf[ip, it, ig] == 0.0)
    assert n_live > 0
    assert meta["max_partition_excluded_fraction"] > 0.0


def test_loader_refuses_an_altered_exclusion_array(mini: Any, tmp_path: Path) -> None:
    a, meta, opts, _ = mini
    res = _write(tmp_path, a, meta, opts)
    tab = NuclearIonTable.load(res.table_id, tmp_path)
    assert tab.table_id == res.table_id
    assert res.info["builder_version"] == "ionmc-nuclear-ion-builder-5"
    assert res.info["partition_exclusion"]["excluded_sum_mb"] == float(
        a["partition_excluded_mb"].sum()
    )
    for how in ("scaled", "zeroed", "missing"):
        arrays = dict(a)
        if how == "scaled":
            arrays["partition_excluded_mb"] = a["partition_excluded_mb"] * 0.5
        elif how == "zeroed":
            arrays["partition_excluded_mb"] = np.zeros_like(a["partition_excluded_mb"])
        else:
            del arrays["partition_excluded_mb"]
        d = tmp_path / how
        if how == "missing":
            # a table without the array is a builder-4 layout: refused (array set differs)
            with pytest.raises((NuclearTableStaleError, KeyError, ValueError)):
                _write(d, arrays, meta, opts)
                NuclearIonTable.load(_write(d, arrays, meta, opts).table_id, d)
            continue
        r2 = _write(d, arrays, meta, opts)  # consistent id and npz hash, sidecar record unchanged
        with pytest.raises(NuclearTableStaleError, match="partition_excluded_mb|sigma_eff"):
            NuclearIonTable.load(r2.table_id, d)
    # a sidecar record edited without re-hashing the id is a stale table as well
    bad = tmp_path / "bad"
    shutil.copytree(tmp_path / "derived", bad / "derived")
    jf = bad / "derived" / f"nuclear-ion-{res.table_id}.json"
    doc = json.loads(jf.read_text())
    doc["partition_exclusion"]["excluded_sum_mb"] = 1.0
    jf.write_text(json.dumps(doc))
    with pytest.raises(NuclearTableStaleError):
        NuclearIonTable.load(res.table_id, bad)
