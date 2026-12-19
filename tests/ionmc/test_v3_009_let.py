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
        out[NAME[k]] = (
            float(best[k] * events),
            min(t, P.DOMAIN_TOP_MEV_PER_U * k[1]) if cap else t,
        )
    return out


@pytest.mark.parametrize(("name", "e_per_u"), CASES)
def test_path_terms_derived_equal_independent_recomputation(
    world: Any, name: str, e_per_u: float
) -> None:
    pr = species_by_name(name).projectile
    e_hi = e_per_u * pr.a
    got = P.ion_nuclear_path_terms(world.table, pr, e_hi)
    assert got == _independent(world.table, pr.z, pr.a, e_hi)
    assert P.PATH_TERMS_RULE == "ion-nuclear-path-terms-v2"
    # the cap is the domain top for every light species (the governing bound)
    for sp, (_n, t) in got.items():
        a = species_by_name(sp).projectile.a
        assert t <= 1000.0 * a  # the v3 domain top (A-7; v2: 500)
    assert got["proton"][1] == 1000.0 == P.DOMAIN_TOP_MEV_PER_U


@pytest.mark.parametrize(("name", "e_per_u"), CASES)
def test_path_terms_are_upper_bounds(world: Any, name: str, e_per_u: float) -> None:
    """N_s,max (per event times the events of a history) and T_lab,max,s (uncapped, the 6 sigma
    margin; the 1000 MeV/u cap is the bethe-ionmc-v3 domain top (A-7): nothing above it is
    transported)."""
    pr = species_by_name(name).projectile
    e_hi = e_per_u * pr.a
    terms = P.ion_nuclear_path_terms(world.table, pr, e_hi)
    raw_t = P.ion_nuclear_path_terms(world.table, pr, e_hi, cap_per_u=None)
    assert P.generation_cap() == ref.ION_GENERATION_CAP == 6  # A-7(iii) candidate cap
    per_event = {
        k: v[0] / (1 + (ref.ION_GENERATION_CAP - 1) * (pr.z // 2)) for k, v in terms.items()
    }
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
    """The SEALED campaign-1 configuration (cap 3, 300 histories per batch): 16O 430 MeV/u,
    N = 3000, B = 10: every quantum is above the 2^-16 u_c floor (fails closed otherwise); an
    inflated bound is refused at validation."""
    monkeypatch.setattr(ref, "ION_GENERATION_CAP", 3)
    eff = _tallied(world, monkeypatch, "oxygen16", 430.0, 3000, 10)
    ch = [c for c in eff.channels.channels if c.kind in ("L", "E")]
    assert ch and all(c.k >= 16 for c in ch if c.kind == "L")  # quantum <= 2^-16 mm
    real = P.ion_nuclear_path_terms

    def inflated(*a: Any, **k: Any) -> dict[str, tuple[float, float]]:
        return {s: (n * 1e12, t) for s, (n, t) in real(*a, **k).items()}

    monkeypatch.setattr("ionmc.transport.ion_path_terms.ion_nuclear_path_terms", inflated)
    # v2: the energy-conservation bound caps the count terms, so the energy bound is inflated too
    monkeypatch.setattr(
        "ionmc.transport.channels.energy_path_bound",
        lambda *a, **k: (1e-30, 1e30),
    )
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


# --- S6b-2: per-species LS2 sub-accumulators, path-term rule v2, floor re-evaluation -------------

FROZEN_CASES = (
    ("alpha", 120.0), ("alpha", 180.0), ("alpha", 220.0),
    ("carbon12", 200.0), ("carbon12", 300.0), ("carbon12", 400.0),
    ("oxygen16", 150.0), ("oxygen16", 250.0), ("oxygen16", 300.0), ("oxygen16", 400.0),
)  # fmt: skip
REAL_TABLE_ID = "d882c587a07ef61e31aa60e1f979604066df15ab12256c363c3203a6b556d095"


def _floor_config(proj: str, e_per_u: float, table_id: str | None = None, hpb: int = 300) -> Any:
    from ionmc.lookup import LookupTable, lookup_capable, resample_uniform
    from ionmc.scoring import TallyRequest
    from ionmc.species import producible

    pr = species_by_name(proj).projectile
    names = sorted(n for n, _ in producible(pr, nuclear=True) if lookup_capable(n))
    axis, vals, rec = resample_uniform(
        [0.0, 100.0, 5000.0, 10000.0], {n: [1.0] * 4 for n in names}, n_points=5, spacing="linear"
    )
    lk = LookupTable("lk", "q", "1", "let_water_kev_um", "linear", axis, vals, "c", "CC0-1.0",
                     "built in the test", True, resampling=rec)  # fmt: skip
    c = W.make_config(proj, e_per_u, n=3000)
    if table_id is not None:
        c = dataclasses.replace(
            c, physics=dataclasses.replace(c.physics, nuclear_table_id=table_id)
        )
    tallies = (
        TallyRequest("dose", "dose", "dose"),
        TallyRequest("lt", "dose", "let_t"),
        TallyRequest("ld", "dose", "let_d"),
        TallyRequest("le", "dose", "let_d_eps"),
        TallyRequest("flu", "dose", "fluence"),
        TallyRequest("ls", "dose", "lookup_sum", lookup="lk"),
    )
    return dataclasses.replace(
        c, tallies=tallies, lookups=(lk,), run=dataclasses.replace(c.run, n_batches=3000 // hpb)
    )


def _margins(plan: Any) -> list[tuple[str, int, float]]:
    """(kind[species ids], k, margin = 2^-16 u / quantum) of every data-holding channel."""
    from ionmc.transport.channels import _FLOOR_POWER

    s_ref = plan.bounds["S_w_ref_mev_per_mm"]
    out = []
    for c in plan.channels:
        if c.kind in ("N", "FE") or c.recombined_from:
            continue
        ids = [i for i, v in enumerate(c.species) if v]
        lab = c.kind + (f"{ids}g{c.gen_lo}-{c.gen_hi}" if c.kind == "LS2" else "")
        u = s_ref ** _FLOOR_POWER[c.kind]
        out.append((lab, c.k, math.ldexp(u, -16) / c.quantum))
    return out


CAMPAIGN2_HPB = 50  # = v3009_driver.CAMPAIGN2_HISTORIES_PER_BATCH (asserted in test_v3_009_driver)
BLIND_CASES = (("alpha", 150.0), ("carbon12", 250.0), ("oxygen16", 200.0))


def _floor_sweep(
    mp: pytest.MonkeyPatch | None,
    table_id: str | None,
    hpb: int = CAMPAIGN2_HPB,
    cases: tuple[tuple[str, float], ...] = FROZEN_CASES + BLIND_CASES,
) -> None:
    import re

    from ionmc.transport import channels as CH

    for proj, e in cases:
        c = _floor_config(proj, e, table_id, hpb)
        eff = cfg.validate(c)  # A + B: no QuantumFloorError
        m = _margins(eff.channels)
        assert all(x[2] >= 1.0 for x in m)
        by_kind: dict[str, float] = {}
        for lab, _k, mg in m:
            by_kind[lab.split("[")[0]] = min(by_kind.get(lab.split("[")[0], math.inf), mg)
        ls2 = [x for x in m if x[0].startswith("LS2")]
        with pytest.MonkeyPatch.context() as q:  # B only: the single quantum, v2 bound
            q.setattr(CH, "_DECOMPOSE_LS2", False)
            try:
                cfg.validate(c)
                before = "pass"
            except UnsupportedCombinationError as exc:
                before = "FAIL " + (re.search(r"quantum (2\^-\d+)", str(exc)) or [""])[0]
        print(
            f"FLOOR {proj} {e:g}: A+B pass; margins per kind "
            + ", ".join(f"{k}={v:.3g}" for k, v in sorted(by_kind.items()))
            + f"; LS2 keys {len(ls2)} k {min(x[1] for x in ls2)}..{max(x[1] for x in ls2)}"
            + f"; B only (single quantum): {before}; B_L={eff.channels.bounds['B_L_mm']:.4g}"
        )


def test_let_floor_all_frozen_cases_synthetic(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    world.patch(monkeypatch)
    _floor_sweep(None, None)  # campaign 2: cap 6, CAMPAIGN2_HPB, frozen + blind cases


def test_let_floor_campaign1_sealed_configuration(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Campaign 1 (verification only): cap 3 override, 300 histories per batch, still passes."""
    world.patch(monkeypatch)
    monkeypatch.setattr(ref, "ION_GENERATION_CAP", 3)
    _floor_sweep(None, None, 300, (("carbon12", 400.0), ("oxygen16", 400.0)))


def test_let_floor_cap6_300_per_batch_fails_closed(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The reason for the fixed histories per batch: C 400 at cap 6 and 300 per batch is refused."""
    world.patch(monkeypatch)
    with pytest.raises(UnsupportedCombinationError, match="quantum"):
        cfg.validate(_floor_config("carbon12", 400.0, None, 300))


def test_let_floor_negative_control_single_quantum_raises(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    from ionmc.transport import channels as CH
    from ionmc.transport.channels import QuantumFloorError

    world.patch(monkeypatch)
    monkeypatch.setattr(CH, "_DECOMPOSE_LS2", False)
    with pytest.raises(QuantumFloorError):
        cfg.validate(_floor_config("oxygen16", 400.0))


@pytest.mark.skipif(not LV, reason="real table d882c587 (LV tier, cache)")
def test_let_floor_all_frozen_cases_real_table() -> None:
    """The sweep on the committed table d882c587. The path terms depend only on the live-event
    support and the kinematics sidecar (not on cross-section values), which the synthetic world
    reproduces, so B_L and the margins equal the synthetic ones; the identity of the loaded table
    is asserted here instead."""
    cache = os.environ.get("IONMC_CACHE_DIR")
    path = None if not cache else Path(cache) / "derived" / f"nuclear-ion-{REAL_TABLE_ID}.json"
    if path is None or not path.exists():
        pytest.skip(f"the committed table {REAL_TABLE_ID[:8]} is not in IONMC_CACHE_DIR")
    from ionmc.nuclear.ion_tables import NuclearIonTable

    real = NuclearIonTable.load(REAL_TABLE_ID, cache)
    assert real.table_id == REAL_TABLE_ID and real.table_id != W.TABLE_ID
    assert real is not W.World3b().table
    eff = cfg.validate(_floor_config("carbon12", 400.0, REAL_TABLE_ID, CAMPAIGN2_HPB))
    assert eff.summary()["nuclear"]["table_id"] == REAL_TABLE_ID
    pr = species_by_name("carbon12").projectile
    terms = P.ion_nuclear_path_terms(real, pr, 400.0 * pr.a)
    for sp, (n, t) in terms.items():
        assert eff.channels.bounds[f"path_term:{sp}:n_max"] == n
        assert eff.channels.bounds[f"path_term:{sp}:t_lab_max_mev"] == t
    _floor_sweep(None, REAL_TABLE_ID)  # campaign 2: cap 6, CAMPAIGN2_HPB, frozen + blind cases


def _capture_energy_bound(monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    from ionmc.transport import channels as CH

    rec: dict[str, Any] = {}
    real = CH.energy_path_bound

    def wrap(*a: Any, **k: Any) -> Any:
        rec["args"] = a
        return real(*a, **k)

    monkeypatch.setattr(CH, "energy_path_bound", wrap)
    return rec


def test_energy_bound_s_min_is_bin_end_minimum(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    """The node/end minimum S*_min is <= an independent dense-grid minimum of every species and
    material over [E_floor, T_max,s] (and equals it up to the grid resolution)."""
    world.patch(monkeypatch)
    rec = _capture_energy_bound(monkeypatch)
    eff = cfg.validate(_floor_config("carbon12", 400.0, None, CAMPAIGN2_HPB))
    tabs, rho, terms, e_av = rec["args"]
    s_node, bound = P.energy_path_bound(tabs, rho, terms, e_av)
    assert eff.channels.bounds["path_term:energy:s_min_lin"] == s_node
    assert bound == e_av / s_node
    dense = math.inf
    for nm, (_n, t_max) in terms.items():
        t = tabs[nm]
        for m in rho:
            nodes = np.exp(t.ln_e0[m] + np.arange(int(t.n_e)) / t.inv_dln_e[m])
            lo = min(float(nodes[0]), t_max)
            ln_e = np.linspace(math.log(lo), math.log(t_max), 20001)
            s = np.exp(np.interp(ln_e, t.ln_e0[m] + np.arange(int(t.n_e)) / t.inv_dln_e[m],
                                 t.ln_s_mass[m])) * rho[m] / 10.0  # fmt: skip
            dense = min(dense, float(s.min()))
    assert s_node <= dense * (1.0 + 1e-12)
    assert dense <= s_node * 1.01


def test_v2_bound_le_v1_and_no_history_exceeds_it(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    eff = _tallied(world, monkeypatch, "carbon12", 200.0, 8, 4)
    b = eff.channels.bounds
    v1 = b["B_L_term_primary_mm"] + sum(
        v for k, v in b.items() if k.startswith("B_L_term_") and k != "B_L_term_primary_mm"
    )
    assert b["B_L_mm"] <= v1 * (1 + 1e-12)
    assert b["B_L_mm"] == 1.25 * (
        b["B_L_term_primary_mm"] / 1.25
        + min(
            sum(b[f"path_term:{s}:n_max"] * b[f"path_term:{s}:mpb_mm"]
                for s in {k.split(":")[1] for k in b if k.startswith("path_term:")} - {"energy"}),
            b["path_term:energy:bound_mm"],
        )
    )  # fmt: skip
    ok = ref.run_reference(eff)
    assert ok.channels is not None and ok.channels.path_bound_exceeded == 0  # max L_h <= B_L v2


def test_recombination_exact_bigint() -> None:
    from fractions import Fraction

    from ionmc.transport.channels import recombine_ls2

    rng = np.random.default_rng(3)
    for _ in range(20):
        subs = [
            (rng.integers(-(2**62), 2**62, size=(3, 4), dtype=np.int64), int(rng.integers(-3, 41)))
            for _ in range(int(rng.integers(1, 7)))
        ]
        a, k = recombine_ls2(subs)
        assert k == max(kk for _, kk in subs)
        for idx in np.ndindex(3, 4):
            want = sum(Fraction(int(x[idx])) / Fraction(2) ** kk for x, kk in subs)
            assert Fraction(int(a[idx])) / Fraction(2) ** k == want


def test_let1_exact_with_sub_accumulators(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    """The recombined LS2 channel is, in integer space, exactly the sum of its sub-accumulators."""
    from fractions import Fraction

    from ionmc.transport.channels import recombined_sums

    res = _let_run(world, monkeypatch, (TallyRequest("ld", "dose", "let_d"),))
    plan, acc = res.effective_config.channels, res.channel_raw.acc
    par = [i for i, c in enumerate(plan.channels) if c.recombined_from]
    assert len(par) == 1 and len(plan.channels[par[0]].recombined_from) >= 3
    got = recombined_sums(plan, acc, par[0])
    c = plan.channels[par[0]]
    for b in range(acc.shape[0]):
        for v in (int(np.argmax(got[b])), 0):
            want = sum(
                Fraction(int(acc[b, plan.channels[j].offset + v]))
                / Fraction(2) ** plan.channels[j].k
                for j in c.recombined_from
            )
            assert got[b, v] == float(want)
    assert got.max() > 0.0
    # LET_d ratio from the recombined values (finite where defined)
    assert np.isfinite(np.nanmax(_q(res, "ld")))


def test_memory_let_d_sub_accumulators_tight_budget_twin(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    from ionmc.transport.tally import ION_NUCLEAR_TALLY_NAMES, N_FIXED_TALLIES, NUCLEAR_TALLY_NAMES

    tal = (TallyRequest("ld", "dose", "let_d"),)

    def conf(budget: int | None = None) -> Any:
        world.patch(monkeypatch)
        c = W.make_config("carbon12", 200.0, n=8)
        c = dataclasses.replace(c, tallies=tal, run=dataclasses.replace(c.run, n_batches=4))
        if budget is not None:
            c = dataclasses.replace(c, run=dataclasses.replace(c.run, memory_budget_bytes=budget))
        return c

    eff = cfg.validate(conf())
    pl = eff.channels
    cols = (N_FIXED_TALLIES + 2 * len(eff.requested.scoring) + pl.n_residual
            + len(NUCLEAR_TALLY_NAMES) + len(ION_NUCLEAR_TALLY_NAMES))  # fmt: skip
    new = pl.memory_bytes + int(eff.run.n_histories) * 8 * cols
    kids = {j for c in pl.channels for j in c.recombined_from}
    assert len(kids) >= 3
    n_vox = sum(g.n_voxels for g in eff.requested.scoring)
    old = new - (eff.run.n_batches * n_vox * 8 * eff.run.cpu_workers + int(eff.run.n_histories) * 8
                 ) * len(kids)  # without the sub-accumulators  # fmt: skip
    for budget, ok in ((old, False), (new - 1, False), (new, True)):
        if ok:
            cfg.validate(conf(budget))
        else:
            with pytest.raises(UnsupportedCombinationError):
                cfg.validate(conf(budget))


def test_ls2_sub_path_guard_child_bound_below_global(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Rule ls2-sub-path-guard: a history whose primary path exceeds ITS OWN child bound but not
    the global B_L invalidates the result through the same counter; the normal run does not."""
    res = _let_run(world, monkeypatch, (TallyRequest("ld", "dose", "let_d"),))
    plan = res.effective_config.channels
    subs = [i for i, b in enumerate(plan.sub_path_bound_mm) if b < float("inf")]
    assert subs and all(plan.sub_path_bound_mm[i] <= plan.path_bound_mm for i in subs)
    assert res.channel_raw.path_bound_exceeded == 0
    # force every child bound far below the scored path, global bound untouched
    tiny = tuple(1e-6 if b < float("inf") else b for b in plan.sub_path_bound_mm)
    forced_plan = dataclasses.replace(plan, sub_path_bound_mm=tiny)
    assert forced_plan.path_bound_mm == plan.path_bound_mm
    eff = dataclasses.replace(res.effective_config, channels=forced_plan)
    raw = ref.run_reference(eff)
    assert raw.channels is not None and raw.channels.path_bound_exceeded > 0
    # the unmodified plan on the same configuration stays clean
    clean = ref.run_reference(res.effective_config)
    assert clean.channels is not None and clean.channels.path_bound_exceeded == 0


def _chan_part(h0: int, v: Any, size: int = 2) -> Any:
    from ionmc.transport.tally import COUNTER_NAMES, PartialTransport

    acc = np.full((1, size), 1, dtype=np.int64)
    acc[0, 0] = v
    return PartialTransport(h0, h0 + 1, [], [0] * len(COUNTER_NAMES), [], None, {}, acc)


def test_channel_merge_overflow_threshold_is_max_quanta() -> None:
    from ionmc.transport.run import channel_merge_overflows
    from ionmc.transport.tally import MAX_QUANTA

    m = MAX_QUANTA
    assert not channel_merge_overflows([_chan_part(0, m - 2), _chan_part(1, 1)])  # sum m - 1
    assert channel_merge_overflows([_chan_part(0, m - 1), _chan_part(1, 1)])  # sum == m
    assert channel_merge_overflows([_chan_part(0, m - 1), _chan_part(1, m - 1), _chan_part(2, 5)])
    assert channel_merge_overflows([_chan_part(0, 2**63 - 1), _chan_part(1, 2**63 - 1)])  # wrap
    assert channel_merge_overflows([_chan_part(0, 5), _chan_part(1, -6)])  # negative
    assert not channel_merge_overflows([_chan_part(0, m - 1)])


def _e2e_parts(a: int, b: int) -> list[Any]:
    from ionmc.transport.tally import COUNTER_NAMES, N_FIXED_TALLIES, PartialTransport

    out = []
    for h0, v in enumerate((a, b)):
        acc = np.array([[v, 1]], dtype=np.int64)
        comps = [[0.0] for _ in range(N_FIXED_TALLIES + 2)]
        out.append(PartialTransport(h0, h0 + 1, comps, [0] * len(COUNTER_NAMES), [], None, {}, acc))
    return out


def test_checked_merge_partials_end_to_end() -> None:
    """Sums reaching MAX_QUANTA are counted in accumulator_overflow of the merged result;
    normal partials merge bitwise as merge_partials alone."""
    from ionmc.transport.run import checked_merge_partials
    from ionmc.transport.tally import MAX_QUANTA, merge_partials

    bad = checked_merge_partials(_e2e_parts(MAX_QUANTA - 1, 1), 2, 0, 2)
    assert bad.channels is not None and bad.counters["accumulator_overflow"] >= 1
    ok_parts = _e2e_parts(MAX_QUANTA - 2, 1)
    ref_raw = merge_partials(_e2e_parts(MAX_QUANTA - 2, 1), 2, 0, 2)
    ok = checked_merge_partials(ok_parts, 2, 0, 2)
    assert ok.counters["accumulator_overflow"] == ref_raw.counters["accumulator_overflow"] == 0
    assert ok.channels is not None and ref_raw.channels is not None
    assert np.array_equal(ok.channels.acc, ref_raw.channels.acc)


def test_channel_merge_check_allocates_no_object_array() -> None:
    """Distinct large int64 values (no small-int cache, which would hide per-element objects).
    Measured peaks: chunked int64 implementation 17 MiB; the object-array implementation of
    809e537 122 MiB (one 8 MiB int64 chunk set vs ~28 bytes plus an 8 byte slot per element and
    temporaries). The 48 MiB threshold separates them; asserting also on the result."""
    import tracemalloc

    from ionmc.transport.run import channel_merge_overflows

    n = 10**6
    parts = []
    for h in range(3):
        acc = (np.arange(n, dtype=np.int64) + 10**9 * (h + 1)).reshape(1, n)
        parts.append(_chan_part(h, 0, size=n))
        parts[-1].channel_acc[...] = acc
    tracemalloc.start()
    assert not channel_merge_overflows(parts)
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    assert peak < 48 * (1 << 20), peak
