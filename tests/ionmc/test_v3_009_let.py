"""V3-009 S6a (bounds part): run-time per-species fragment path-bound terms of an ion + nuclear run
(``ionmc.transport.ion_path_terms``, rule ``ion-nuclear-path-terms-v1``).  Synthetic qualified
table of ``_v3_009_world.py`` (no data dependency); an optional check on the built table runs
only where it exists.  Not a clinical claim."""

from __future__ import annotations

import dataclasses
import importlib.util
import math
import os
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc import config as cfg
from ionmc.errors import UnsupportedCombinationError
from ionmc.nuclear import ion_events as IE
from ionmc.species import REGISTRY, species_by_name
from ionmc.transport import ion_path_terms as P
from ionmc.transport import reference as ref

LV = os.environ.get("IONMC_LV_TIER") == "1"


def _load() -> Any:
    if "v3009_world" in sys.modules:
        return sys.modules["v3009_world"]
    p = Path(__file__).resolve().parent / "_v3_009_world.py"
    spec = importlib.util.spec_from_file_location("v3009_world", p)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_world"] = mod
    spec.loader.exec_module(mod)
    return mod


W = _load()
NAME = {(s.projectile.z, s.projectile.a): s.name for s in REGISTRY if s.projectile is not None}
CASES = (("alpha", 250.0), ("carbon12", 400.0), ("oxygen16", 400.0))


@pytest.fixture(scope="module")
def world() -> Any:
    return W.World3b()


def _independent(table: Any, zp: int, ap: int, e_hi: float, cap: bool = True) -> dict[str, Any]:
    """Test-local recomputation straight from the npz arrays (explicit index loops)."""
    a, info = table.arrays, table.info["kinematics"]
    s0, sd = float(info["sigma0_mev_c"]), float(info["sigma_d_mev_c"])
    u = 931.49410242  # MeV, the atomic mass unit
    best: dict[tuple[int, int], int] = {}
    wid: dict[tuple[int, int], float] = {}
    for ip, (zq, aq) in enumerate(table.projectiles):
        if zq > zp or aq > ap:
            continue
        for it, ig, ic in np.argwhere(a["chan_sigma_mb"][ip] > 0.0):
            for j in range(a["part_w"].shape[4]):
                if not a["part_w"][ip, it, ig, ic, j] > 0.0:
                    continue
                cnt = [int(x) for x in a["part_counts"][ip, it, ig, ic, j]]
                fz, fa = int(a["chan_za"][ip, ic, 0]), int(a["chan_za"][ip, ic, 1])
                pcs = [] if (fz, fa) == (0, 0) else [((fz, fa), 1)]
                za5 = [(1, 1), (1, 2), (1, 3), (2, 3), (2, 4)]
                pcs += [(k, n) for k, n in zip(za5, cnt[1:], strict=True) if n]
                for (z, aa), n in pcs:
                    best[z, aa] = max(best.get((z, aa), 0), n)
                    sp = s0 * math.sqrt(aa * (aq - aa) / (aq - 1))
                    if (z, aa) == (fz, fa) and n == 1 and pcs[0][0] == (fz, fa) and fa > 0:
                        pp = math.sqrt(sp**2 + sd**2 * aa * (aa - 1) / (aq * (aq - 1)))
                        w = math.sqrt(sp**2 + 2 * pp**2) / aa
                    else:
                        w = math.sqrt(3.0) * sp / aa
                    wid[z, aa] = max(wid.get((z, aa), 0.0), w)
                # a light piece equal to the fragment species adds to its count
                if (fz, fa) != (0, 0):
                    for (z, aa), n in pcs[1:]:
                        if (z, aa) == (fz, fa):
                            best[z, aa] = max(best[z, aa], n + 1)
    gcap = ref.ION_GENERATION_CAP
    events = 1 + (gcap - 1) * (zp // 2)
    out = {}
    for k in sorted(best):
        pn = math.sqrt((e_hi / ap) * (e_hi / ap + 2 * u))
        pm = pn + gcap * 6.0 * wid[k]
        t = k[1] * (math.sqrt(pm * pm + u * u) - u) * 1.05
        out[NAME[k]] = (float(best[k] * events), min(t, 500.0 * k[1]) if cap else t)
    return out


@pytest.mark.parametrize(("name", "e_per_u"), CASES)
def test_path_terms_derived_equal_independent_recomputation(
    world: Any, name: str, e_per_u: float
) -> None:
    pr = species_by_name(name).projectile
    e_hi = e_per_u * pr.a
    got = P.ion_nuclear_path_terms(world.table, pr, e_hi)
    assert got == _independent(world.table, pr.z, pr.a, e_hi)
    assert P.PATH_TERMS_RULE == "ion-nuclear-path-terms-v1"
    # the cap is the domain top for every light species (the governing bound)
    for sp, (_n, t) in got.items():
        a = species_by_name(sp).projectile.a
        assert t <= 500.0 * a
    assert got["proton"][1] == 500.0


@pytest.mark.parametrize(("name", "e_per_u"), CASES)
def test_path_terms_are_upper_bounds(world: Any, name: str, e_per_u: float) -> None:
    """N_s,max (per event times the events of a history) and T_lab,max,s (uncapped, the 6 sigma
    margin; the 500 MeV/u cap is the domain top, nothing above it is transported)."""
    pr = species_by_name(name).projectile
    e_hi = e_per_u * pr.a
    terms = P.ion_nuclear_path_terms(world.table, pr, e_hi)
    raw_t = P.ion_nuclear_path_terms(world.table, pr, e_hi, cap_per_u=None)
    assert P.generation_cap() == ref.ION_GENERATION_CAP == 3
    per_event = {k: v[0] / (1 + 2 * (pr.z // 2)) for k, v in terms.items()}
    rng = np.random.default_rng(7)
    n = 10000 if LV else 1500
    obs_n: dict[str, int] = {}
    elems = world.table.elements
    for _ in range(n):
        el = elems[int(rng.integers(len(elems)))]
        try:
            ev = IE.sample_ion_event(
                world.table,
                pr.z,
                pr.a,
                el,
                world.targets[el],
                e_hi,
                (0.0, 0.0, 1.0),
                lambda _a, _s: float(rng.random()),
                IE.IonKinematics.from_sidecar(world.table.info),
                world.mass,
            )
        except UnsupportedCombinationError:
            continue
        if ev.status != "ok":
            continue
        cnt: dict[str, int] = {}
        for p in ev.products:
            if p.species_id < 0:
                continue
            nm = NAME[p.z, p.a]
            cnt[nm] = cnt.get(nm, 0) + 1
            assert p.t_lab_mev <= raw_t[nm][1], (nm, p.t_lab_mev)
        for nm, c in cnt.items():
            obs_n[nm] = max(obs_n.get(nm, 0), c)
    assert obs_n and all(obs_n[k] <= per_event[k] for k in obs_n), (obs_n, per_event)


def test_exothermic_bound_is_max_of_ehi_and_ehi_minus_qmin(world: Any) -> None:
    pr = species_by_name("carbon12").projectile
    q = P.ion_nuclear_q_min_mev(world.table, pr)
    assert math.isfinite(q) and q <= 0.0
    # independent: the minimum over the live events of sum(m_products) - m_projectile
    qs = [0.0]
    for zq, aq, frag, cnt in P.event_support(world.table, pr.z, pr.a):
        m = (IE.registry_mass_mev(*frag) if frag != (0, 0) else 0.0) + sum(
            n * IE.registry_mass_mev(*pc) for pc, n in zip(IE.PIECES, cnt, strict=True)
        )
        qs.append(m - IE.registry_mass_mev(zq, aq))  # fmt: skip
    assert q == min(qs)


def _tallied(world: Any, mp: pytest.MonkeyPatch, proj: str, e_per_u: float, n: int, b: int) -> Any:
    from ionmc.scoring import TallyRequest

    world.patch(mp)
    c = W.make_config(proj, e_per_u, n=n)
    c = dataclasses.replace(
        c,
        run=dataclasses.replace(c.run, n_batches=b),
        tallies=(TallyRequest("dose", "dose", "dose"), TallyRequest("flu", "dose", "fluence")),
    )
    return cfg.validate(c)


def test_path_terms_in_provenance(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    eff = _tallied(world, monkeypatch, "carbon12", 200.0, 8, 4)
    b = eff.channels.bounds
    pr = species_by_name("carbon12").projectile
    terms = P.ion_nuclear_path_terms(world.table, pr, 200.0 * pr.a)
    for sp, (n, t) in terms.items():
        assert b[f"path_term:{sp}:n_max"] == n
        assert b[f"path_term:{sp}:t_lab_max_mev"] == t
        assert b[f"path_term:{sp}:mpb_mm"] > 0.0
    assert b["B_L_mm"] > 1.25 * b["B_L_term_primary_mm"] / 1.25
    from ionmc.results import _path_terms  # noqa: PLC0415

    class R:  # the writer reads the effective channels only
        effective_config = eff

    pt = _path_terms(R())  # type: ignore[arg-type]
    assert set(pt) == set(terms) and pt["proton"]["n_max"] == terms["proton"][0]


def test_forced_long_path_sets_path_bound_exceeded(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The runtime backstop: with the bound forced below the scored path (a long-path fragment
    stands for a loss patched to near zero) the result carries path_bound_exceeded > 0."""
    eff = _tallied(world, monkeypatch, "carbon12", 200.0, 8, 4)
    ok = ref.run_reference(eff)
    assert ok.channels is not None and ok.channels.path_bound_exceeded == 0
    forced = dataclasses.replace(eff, channels=dataclasses.replace(eff.channels, path_bound_mm=1.0))
    raw = ref.run_reference(forced)
    assert raw.channels is not None and raw.channels.path_bound_exceeded > 0


def test_precision_floor_n3000_b10(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    """16O 430 MeV/u, N = 3000, B = 10: every quantum is above the 2^-16 u_c floor (fails closed
    otherwise); an inflated bound is refused at validation."""
    eff = _tallied(world, monkeypatch, "oxygen16", 430.0, 3000, 10)
    ch = [c for c in eff.channels.channels if c.kind in ("L", "E")]
    assert ch and all(c.k >= 16 for c in ch if c.kind == "L")  # quantum <= 2^-16 mm
    real = P.ion_nuclear_path_terms

    def inflated(*a: Any, **k: Any) -> dict[str, tuple[float, float]]:
        return {s: (n * 1e12, t) for s, (n, t) in real(*a, **k).items()}

    monkeypatch.setattr("ionmc.transport.ion_path_terms.ion_nuclear_path_terms", inflated)
    with pytest.raises(UnsupportedCombinationError):
        _tallied(world, monkeypatch, "oxygen16", 430.0, 3000, 10)


# --- S6b step 0: LET-3 regression fixture (produced by the code under test, not an independent
# reference) ---

_LET3_DIR = Path(__file__).resolve().parents[2] / "validation/results/nuclear/v3-009"


def _let3_module() -> Any:
    name = "v3009_let3_fixture"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, _LET3_DIR / "let3_fixture.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def test_let3_nuclear_off_bitwise_vs_fixture() -> None:
    """LET-3: the nuclear-off ion LET channel arrays of the current tree are bitwise equal to the
    committed fixture (regression guard, not an independent reference)."""
    import json

    mod = _let3_module()
    rec = json.loads((_LET3_DIR / "let3-fixture.json").read_text())
    assert "not an independent reference" in rec["note"]
    assert [
        (c["projectile"], c["e_per_u_mev"], c["n_histories"], c["seed"]) for c in rec["cases"]
    ] == [tuple(c) for c in mod.CASES]
    now = mod.compute_cases()
    assert now == rec["cases"]
    assert all(c["quantities"]["let_d"]["n_defined"] > 0 for c in now)


@pytest.mark.skipif(not LV, reason="SHA binding verified in the LV tier (full-history clone)")
def test_let3_fixture_bound_commit_is_reachable_and_blobs_match() -> None:
    """LV tier: the bound commit is reachable, its ``src/ionmc`` tree equals the recorded tree and
    every bound blob the recorded hash."""
    import hashlib
    import json
    import subprocess

    mod = _let3_module()
    rec = json.loads((_LET3_DIR / "let3-fixture.json").read_text())
    commit = rec["computed_at_head"]

    def git(*a: str) -> bytes:
        return subprocess.run(["git", *a], cwd=mod.REPO, check=True, capture_output=True).stdout

    try:
        tree = git("rev-parse", f"{commit}:src/ionmc").decode().strip()
    except (subprocess.CalledProcessError, OSError):
        pytest.fail(f"bound commit {commit} is unreachable in the LV-tier clone")
    assert tree == rec["src_ionmc_tree"]
    assert set(rec["bound_sha256"]) == set(mod.BOUND_MODULES)
    for rel, sha in rec["bound_sha256"].items():
        assert hashlib.sha256(git("show", f"{commit}:{rel}")).hexdigest() == sha, rel


# --- S6b: LET over every transported species (synthetic table, no data) ---

from ionmc.scoring import TallyRequest  # noqa: E402
from ionmc.simulation import Simulation  # noqa: E402


def _let_run(
    world: Any, mp: pytest.MonkeyPatch, reqs: tuple[Any, ...], lookups: Any = (), **physics: Any
) -> Any:
    world.patch(mp)
    c = W.make_config("carbon12", 200.0, n=400, seed=20905101, **physics)
    c = dataclasses.replace(
        c, tallies=reqs, lookups=lookups, run=dataclasses.replace(c.run, n_batches=16)
    )
    return Simulation(c).run()


def _q(res: Any, name: str) -> np.ndarray:
    return np.asarray(res.grids[0].quantities[name].mean, dtype=np.float64)


def _species_names() -> list[str]:
    from ionmc.species import producible

    c12 = species_by_name("carbon12").projectile
    return sorted(n for n, _ in producible(c12, nuclear=True) if n != "nuclear_local")


def _all_defined(res: Any, names: list[str], lp: str, fp: str) -> np.ndarray:
    """Voxels where every species with fluence has a defined partial LET."""
    ok = np.ones(_q(res, "fl").shape, dtype=bool)
    for n in names:
        d = np.asarray(res.grids[0].quantities[f"{lp}{n}"].defined_mask)
        ok &= d | (_q(res, f"{fp}{n}") == 0.0)
    return ok


def test_let1_species_partial_recombination_mixed_field(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    """LET-1: let_t x fluence of the whole field = the sum over species of the species-partial
    let_t x fluence (same voxel volume): the species partials recombine to the total."""
    names = ["carbon12", "alpha", "proton"]
    assert set(names) <= set(_species_names())  # the species with enough statistics at N = 400
    reqs: list[Any] = [
        TallyRequest("lt", "dose", "let_t", species=tuple(names)),
        TallyRequest("fl", "dose", "fluence", species=tuple(names)),
    ]
    for n in names:
        reqs += [
            TallyRequest(f"lt_{n}", "dose", "let_t", species=(n,)),
            TallyRequest(f"fl_{n}", "dose", "fluence", species=(n,)),
        ]
    res = _let_run(world, monkeypatch, tuple(reqs))
    ok = _all_defined(res, names, "lt_", "fl_") & np.asarray(
        res.grids[0].quantities["lt"].defined_mask
    )
    tot = np.nan_to_num(_q(res, "lt")) * _q(res, "fl") * ok
    parts = sum(np.nan_to_num(_q(res, f"lt_{n}")) * _q(res, f"fl_{n}") for n in names) * ok
    assert tot.max() > 0.0 and ok.sum() > 0
    assert np.max(np.abs(tot - parts)) <= 1e-9 * tot.max()


def test_let_species_partial_per_z(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    """Per-Z partials (Z-slice species sets) recombine to the total."""
    from ionmc.scoring import z_slice_fluence_request

    c12 = species_by_name("carbon12").projectile
    zs = (1, 2, 6)
    union = tuple(
        n for z in zs for n in z_slice_fluence_request("u", "dose", z, c12, "all").species
    )
    reqs: list[Any] = [
        TallyRequest("lt", "dose", "let_t", species=union),
        TallyRequest("fl", "dose", "fluence", species=union),
    ]
    for z in zs:
        f = z_slice_fluence_request(f"f{z}", "dose", z, c12, "all")
        reqs += [f, TallyRequest(f"l{z}", "dose", "let_t", species=f.species)]
    res = _let_run(world, monkeypatch, tuple(reqs))
    ok = np.ones(_q(res, "fl").shape, dtype=bool) & np.asarray(
        res.grids[0].quantities["lt"].defined_mask
    )
    for z in zs:
        ok &= np.asarray(res.grids[0].quantities[f"l{z}"].defined_mask) | (_q(res, f"f{z}") == 0)
    tot = np.nan_to_num(_q(res, "lt")) * _q(res, "fl") * ok
    parts = sum(np.nan_to_num(_q(res, f"l{z}")) * _q(res, f"f{z}") for z in zs) * ok
    assert ok.sum() > 0 and np.max(np.abs(tot - parts)) <= 1e-9 * tot.max()


def test_let4_exclusion_identity_rule_e_local_and_neutral_zero(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    """LET-4 under end_of_range_model="point_v1" (the proton default, config.py:430, under which
    the 0040/0041 proton identity holds; the ion default continuous_residual_v1 scores the cutoff
    residual as step pieces with path, which LET keeps by design).  ``edep_excluded_from_let``
    holds the cutoff residuals plus every nuclear_local deposit (rule E); no neutral species
    carries LET (neutrons are not stacked)."""
    reqs = (
        TallyRequest("lt", "dose", "let_t"),
        TallyRequest("loc", "dose", "edep", species=("nuclear_local",)),
    )
    # point_v1: the cutoff residuals are class-local point deposits (the default continuous
    # residual scores them as step pieces with path, which LET keeps by 0040)
    res = _let_run(world, monkeypatch, reqs, end_of_range_model="point_v1")
    exc, loc = _q(res, "edep_excluded_from_let"), _q(res, "loc")
    # exact identity [2026-12-02, V3-009 S6b]: the channel = the tally's own cutoff residuals +
    # nuclear_local accumulators (energy balance, per history), up to the fixed-point bounds
    eb, n = res.energy_balance, res.n_histories
    want = (
        eb.cutoff_mev + eb.nuclear_mev["nuclear_local"] + eb.nuclear_mev["nuclear_alpha_local"]
    ) / n
    rb = float(np.sum(res.grids[0].quantities["edep_excluded_from_let"].rounding_bound))
    assert loc.sum() > 0.0 and abs(float(exc.sum()) - want) <= rb + 1e-12 * want
    assert np.all(
        np.abs(exc - loc)
        <= res.grids[0].quantities["edep_excluded_from_let"].rounding_bound
        + 1e-12 * exc.max()
        + eb.cutoff_mev
    )
    assert "neutron" not in _species_names()


def test_let_fragment_uses_own_water_row(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    """A step of 7Li at E uses S_w(E/A) of its own row; the primary's total-E row differs."""
    world.patch(monkeypatch)
    eff = cfg.validate(
        dataclasses.replace(
            W.make_config("carbon12", 200.0, n=8),
            tallies=(TallyRequest("lt", "dose", "let_t"),),
        )
    )
    r = ref._Reference(eff)
    assert r.scorer is not None
    li, c12 = species_by_name("lithium7").id, species_by_name("carbon12").id
    e = 70.0  # MeV total
    tab = eff.ion_nuclear.tables[li]  # independent: log-log interpolation of the species' row
    row = np.asarray(tab.water_ln_s_mass)
    x = (np.log(e) - tab.water_ln_e0) * tab.water_inv_dln_e
    s_ref = float(np.exp(np.interp(x, np.arange(row.size), row))) * tab.water_density_g_cm3 / 10.0
    s_li = r.scorer.water_state(e, li)[0]
    assert s_li == pytest.approx(s_ref, rel=1e-12)
    assert (
        abs(r.scorer.water_state(e, c12)[0] / s_li - 1.0) > 0.3
    )  # negative control: the primary row


def test_let3_ion_nuclear_envelope_covers_fragments(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The LS/LS2/ES envelopes cover every transported species down to its OWN continuous-residual
    bound min(E_cut_s, 2 E_floor_s) (review 686e6852 (3)).  A fragment whose runtime water row has
    a smooth stopping-power peak between its table floor and half its cutoff must raise s_max to
    at least that peak (the primary-only / raw-cutoff bound omits it)."""
    world.patch(monkeypatch)
    real = cfg._ion_capacity
    seen: dict[str, float] = {}

    def patched(setup: Any, e_hi_mev: float, config: Any) -> Any:
        cap = real(setup, e_hi_mev, config)
        nm = "lithium7"
        t = cap.species_tables[nm]
        floor = float(t.e_min_mev.min())
        ec = 12.0 * floor  # a cutoff well above the floor: the window [floor, ec/2] is wide
        cuts = dict(cap.species_e_cut_mev)
        cuts[nm] = ec
        # the runtime row scaled up (a uniform shift, slopes unchanged) so that this species' S
        # dominates the primary; S falls with E above the floor, so its maximum over the window
        # [floor, ec/2] lies above everything the raw-cutoff bound [ec/2, E_hi] sees
        row = np.array(t.water_ln_s_mass, dtype=np.float64) + 3.5
        ln_e = t.water_ln_e0 + np.arange(row.size) / t.water_inv_dln_e
        win = (ln_e >= math.log(floor)) & (ln_e <= math.log(0.5 * ec))
        above = ln_e >= math.log(0.5 * ec)
        assert win.any() and row[win].max() > row[above].max() + 0.05
        peak = float(np.exp(row[win].max())) * t.water_density_g_cm3 / 10.0
        seen["peak"] = peak
        tables = dict(cap.species_tables)
        tables[nm] = dataclasses.replace(t, water_ln_s_mass=row)
        return dataclasses.replace(cap, species_tables=tables, species_e_cut_mev=cuts)

    monkeypatch.setattr(cfg, "_ion_capacity", patched)
    eff = cfg.validate(
        dataclasses.replace(
            W.make_config("carbon12", 200.0, n=64),
            tallies=(TallyRequest("lt", "dose", "let_t"),),
            run=dataclasses.replace(W.make_config().run, n_histories=64, n_batches=16),
        )
    )
    assert eff.channels is not None and eff.channels.memory_bytes > 0
    s_max = eff.channels.bounds["S_w_max_mev_per_mm"]
    assert s_max >= seen["peak"] > 0.0


def test_let5_hook_on_synthetic_result() -> None:
    from types import SimpleNamespace

    p = Path(__file__).resolve().parents[2] / "validation/scripts/nuclear/let5_curve.py"
    spec = importlib.util.spec_from_file_location("let5_curve", p)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    q = lambda a: SimpleNamespace(mean=np.asarray(a, dtype=float))  # noqa: E731
    shape = (1, 1, 3)
    res = SimpleNamespace(
        grids=(SimpleNamespace(quantities={"ld": q(np.array([2.0, 4.0, 6.0]).reshape(shape))}),)
    )
    assert list(mod.let_d_depth_curve(res, "ld")) == [2.0, 4.0, 6.0]
