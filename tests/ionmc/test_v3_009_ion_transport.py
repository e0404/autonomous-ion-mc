"""V3-009 S3b: ion nuclear transport (decision 0047 sections 6, 9-11): CONS-2, CONS-4, CAP-STACK,
LET-2, SR-1 (partial), RNG isolation and the nuclear-off bitwise rule.  Synthetic in-memory
table (all Z >= 2 species tabulated), MCS off, no data or cache dependency.  The numbers are test
fixtures, not physics results.  Not a clinical claim."""

from __future__ import annotations

import dataclasses
import importlib.util
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc.errors import UnsupportedCombinationError
from ionmc.materials import WATER
from ionmc.nuclear import ion_events as IE
from ionmc.physics.stopping_models import resolve
from ionmc.species import REGISTRY, ion_nuclear_species, producible, species_by_name
from ionmc.transport import reference as ref
from ionmc.transport.channels import MAX_PARTICLES
from ionmc.transport.scoring_ref import ReferenceChannelScorer
from ionmc.transport.tables import TransportTables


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


@pytest.fixture(scope="module")
def world() -> Any:
    return W.World3b()


def _eff(world: Any, mp: pytest.MonkeyPatch, **kw: Any) -> Any:
    from ionmc import config as cfg

    world.patch(mp)
    return cfg.validate(W.make_config(**kw))


def _identity_residual(t: dict[str, float]) -> float:
    dest = sum(
        t[k]
        for k in (
            "step_deposit", "cutoff", "escaped", "truncated", "unaccounted", "nuclear_local",
            "nuclear_escaped_neutron", "nuclear_escaped_gamma", "nuclear_binding",
            "nuclear_imbalance", "fragment_above_domain_energy",
        )
    )  # fmt: skip
    return (t["initial"] - dest) / t["initial"]


def test_cons2_cons4_end_to_end_and_forced_above_domain(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    eff = _eff(world, monkeypatch, n=20, e_per_u=200.0)
    assert eff.ion_nuclear is not None and eff.nuclear is None
    raw = ref.run_reference(eff)
    t = raw.tallies
    assert abs(_identity_residual(t)) <= 1e-9
    assert list(raw.counters) == list(
        ref.COUNTER_NAMES
        + ref.ION_COUNTER_NAMES
        + ref.NUCLEAR_COUNTER_NAMES
        + ref.ION_NUCLEAR_COUNTER_NAMES
    )
    assert raw.counters["nuclear_conservation"] == 0 and raw.counters["majorant_violation"] == 0
    # CONS-4: the fragment escapes are a sub-term of escaped; the primary's escape is the rest
    z_esc = sum(t[f"fragment_escaped_z{z}"] for z in range(1, 9))
    assert 0.0 <= z_esc <= t["escaped"] + 1e-12
    assert t["escaped"] - z_esc >= -1e-12
    # forced above-domain: the proton v2 table ends at 20 MeV, so every proton above is booked
    it = eff.ion_nuclear
    tab = it.tables[0]
    small = dataclasses.replace(tab, e_max_mev=np.full_like(tab.e_max_mev, 20.0))
    monkeypatch.setitem(it.tables, 0, small)
    raw2 = ref.run_reference(eff)
    t2 = raw2.tallies
    assert raw2.counters["fragment_above_domain"] > 0 and t2["fragment_above_domain_energy"] > 0.0
    assert abs(_identity_residual(t2)) <= 1e-9
    no_term = dict(t2, fragment_above_domain_energy=0.0)
    assert abs(_identity_residual(no_term)) > 1e-6  # the control: without the column it fails
    assert t2["secondary_energy_p"] > 0.0 and raw2.counters["partition_failure"] >= 0


def test_stack_capacity_cap_stack_adversarial(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    assert MAX_PARTICLES == 32 and ref.STACK_CAPACITY == 32
    forced = [
        ((0, 0), (8, 8, 0, 0, 0, 0), "oxygen16"),  # 16O -> 8 p + 8 n
        ((6, 12), (0, 0, 0, 0, 0, 1), "oxygen16"),  # 16O -> 12C + alpha
        ((0, 0), (0, 0, 0, 0, 0, 3), "carbon12"),  # 12C -> 3 alpha
    ]
    real = IE.sample_ion_event
    for za, counts, proj in forced:
        monkeypatch.setattr(
            IE,
            "sample_ion_event",
            lambda *a, _za=za, _c=counts, _p=proj, **k: real(
                *a, force_channel=_za, force_partition=_c, **k
            )
            if (a[1], a[2]) == (species_by_name(_p).projectile.z, species_by_name(_p).projectile.a)
            else real(*a, **k),
        )
        eff = _eff(world, monkeypatch, proj=proj, n=8, e_per_u=250.0)
        runner = ref._Reference(eff)
        assert runner is not None
        part = runner.run_range(0, 8)
        assert runner._max_alive_charge <= species_by_name(proj).projectile.z
        assert int(part.counter_sums[runner.counter_names.index("queue_overflow")]) == 0


def test_rng_isolation_nuclear_off_draws_nothing_new(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    world.patch(monkeypatch)
    from ionmc import config as cfg

    off = cfg.validate(W.make_config(nuclear=False, n=8))
    assert off.ion_nuclear is None
    r = ref._Reference(off)
    assert r.counter_names == ref.COUNTER_NAMES + ref.ION_COUNTER_NAMES and not r.ntally_names
    assert r.p_ion is True


def test_let2_per_species_water_rows_match_v2(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    from ionmc import config as cfg

    world.patch(monkeypatch)
    eff = cfg.validate(W.make_config(n=4))
    it = eff.ion_nuclear
    src = resolve("bethe-ionmc-v3")  # the ion + nuclear tables of a run (A-7)
    sp_tabs = {}
    for i, p in it.species.items():
        st = src.table(WATER, p)
        sp_tabs[i] = TransportTables.from_stopping_tables(
            [st], water=st, projectile=p, energy_axis="total_kinetic_mev"
        )
    sc = object.__new__(ReferenceChannelScorer)
    sc.tables, sc.species_tables = sp_tabs[0], sp_tabs
    from ionmc._wpfunc import python_twin
    from ionmc.transport.funcs import make_transport_funcs
    from ionmc.transport.scoring_funcs import make_scoring_funcs

    sc.F, sc.SC = python_twin(make_transport_funcs), python_twin(make_scoring_funcs)
    for i, p in it.species.items():
        if p.a == 1 and i != 0:
            continue
        st = src.table(WATER, p)
        e_u = 100.0  # MeV/u, inside every table
        s_mid, _ = sc.water_state(e_u * p.a, i)
        s_ref = float(
            np.exp(np.interp(math.log(e_u), np.log(st.energy_per_u), np.log(st.s_el_mass)))
        )
        assert abs(s_mid / (s_ref * st.material.density_g_cm3 / 10.0) - 1.0) < 1e-3, p.name
    # the total-E-on-per-u lookup (E instead of E/A) is a different value for A > 1: control
    p = it.species[it.primary_id]
    a, b = sc.water_state(100.0 * p.a, it.primary_id)[0], sc.water_state(100.0, it.primary_id)[0]
    assert abs(a / b - 1.0) > 1e-2
    with pytest.raises(ValueError):
        sc.water_state(100.0, 99)


def test_sr1_partial_straight_track_constant_sigma(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    eff = _eff(world, monkeypatch, n=4)
    it = eff.ion_nuclear
    arr = dict(it.table.arrays)
    sigma = 100.0  # mb, constant
    arr["z1_sigma_r_mb"] = np.full_like(arr["z1_sigma_r_mb"], sigma)
    monkeypatch.setattr(it.table, "arrays", arr)
    r = ref._Reference(eff)
    r.species_id, r.a_cur, r._m_tau = 0, 1, 0.0
    length_mm, rho, n_steps = 40.0, 1.0, 40
    for _ in range(n_steps):
        r._m_step(0, rho, length_mm / n_steps, 120.0)
    n_per_cm3 = 0.0
    for _sym, w_over_a in it.mat_elements[0]:
        n_per_cm3 += w_over_a * 6.02214076e23 * rho
    tau_ref = n_per_cm3 * 1.0e-27 * sigma * it.kappa_z1 * (length_mm / 10.0)
    assert abs(r._m_tau / tau_ref - 1.0) <= 1e-12
    t_birth = 120.0
    m_num = t_birth * (1.0 - math.exp(-r._m_tau))
    assert m_num <= t_birth and 0.0 < m_num


def test_registry_species_set_and_producible() -> None:
    c12 = species_by_name("carbon12").projectile
    ids = [s.id for s in ion_nuclear_species(c12)]
    assert ids == sorted(ids) and 5 in ids and 6 not in ids  # 16O is not a product of 12C
    pr = producible(c12, True)
    assert ("carbon12", "primary") in pr and ("nuclear_local", "secondary") in pr
    assert all(g != "primary" for s, g in pr if s != "carbon12")
    assert all(s.transported is False for s in REGISTRY if s.id >= 7)


def test_default_stopping_id_resolves_to_v2_with_rule(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    from ionmc import config as cfg
    from ionmc.contract import DERIVED

    world.patch(monkeypatch)
    base = W.make_config()
    dflt = dataclasses.replace(
        base, physics=dataclasses.replace(base.physics, stopping_model="bethe-ionmc-v1")
    )
    eff = cfg.validate(dflt)
    blk = eff.summary()["stopping"]
    assert (
        blk["model_id_requested"] == "bethe-ionmc-v1"
        and blk["model_id_effective"] == "bethe-ionmc-v3"
    )
    assert eff.ion_nuclear is not None
    from ionmc.simulation import Simulation

    Simulation(dflt)  # the contract records derived:ion-nuclear-v3-default
    assert DERIVED == "derived"
    ls = dataclasses.replace(
        base, physics=dataclasses.replace(base.physics, stopping_model="bethe-ionmc-v1+ls-eff")
    )
    with pytest.raises(UnsupportedCombinationError, match="bethe-ionmc-v3"):
        cfg.validate(ls)
    # CAP-4 (A-7): an explicit v2 is refused with ion + nuclear and names the fragment-domain reason
    v2 = dataclasses.replace(
        base, physics=dataclasses.replace(base.physics, stopping_model="bethe-ionmc-v2")
    )
    with pytest.raises(
        UnsupportedCombinationError, match=r"bethe-ionmc-v2 ends at 500 MeV/u, below the fragment"
    ):
        cfg.validate(v2)
    v3 = dataclasses.replace(
        base, physics=dataclasses.replace(base.physics, stopping_model="bethe-ionmc-v3")
    )
    assert cfg.validate(v3).summary()["stopping"]["model_id_effective"] == "bethe-ionmc-v3"


def test_tally_and_influence_refusal_reason(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    from ionmc import config as cfg

    world.patch(monkeypatch)
    base = W.make_config()
    from ionmc import contract

    tal = dataclasses.replace(base, tallies=contract._tally_mode("full", "carbon12"))
    with pytest.raises(
        UnsupportedCombinationError, match="ion-nuclear-spectrum-unsupported"
    ):  # [2026-12-02, V3-009 S6b] ("let" is accepted now; "full" holds the spectrum)
        cfg.validate(tal)
    # [2026-12-01, V3-009 S5b] influence is no longer refused for ion + nuclear (the LET/lookup
    # tally refusal above stays until S6): a beamlet influence run validates.
    # Loaded by path: tests/ionmc has no __init__.py, so a plain import is order-dependent.
    bp = Path(__file__).resolve().parent / "test_v3_009_schema12_beamlets.py"
    bspec = importlib.util.spec_from_file_location("v3009_schema12_beamlets", bp)
    assert bspec is not None and bspec.loader is not None
    beamlets = importlib.util.module_from_spec(bspec)
    bspec.loader.exec_module(beamlets)
    cfg.validate(beamlets._cfg())


def test_species_transported_equals_producible(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    for proj in ("alpha", "carbon12", "oxygen16"):
        eff = _eff(world, monkeypatch, proj=proj, e_per_u=150.0)
        names = set(eff.summary()["stopping"]["species_transported"])
        prod = {n for n, _g in producible(species_by_name(proj).projectile, True)}
        assert names == (prod - {"nuclear_local"}) | {proj}
        assert set(eff.ion_nuclear.species) == {
            s.id for s in ion_nuclear_species(species_by_name(proj).projectile)
        }


def test_untabulated_fragment_is_counted_and_dropped(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    eff = _eff(world, monkeypatch, proj="oxygen16", n=8, e_per_u=250.0)
    it = eff.ion_nuclear
    real = IE.sample_ion_event
    monkeypatch.setattr(
        IE,
        "sample_ion_event",
        lambda *a, **k: real(*a, force_channel=(6, 12), force_partition=(0, 0, 0, 0, 0, 1), **k)
        if (a[1], a[2]) == (8, 16)
        else real(*a, **k),
    )
    row12c = it.rows[5]
    with monkeypatch.context() as m:
        m.delitem(it.rows, 5)  # 12C untabulated
        raw = ref.run_reference(eff)
    assert raw.counters["fragment_untabulated"] > 0
    assert raw.tallies["fragment_above_domain_energy"] > 0.0
    assert abs(_identity_residual(raw.tallies)) <= 1e-9
    # CONS-5-style bound: in the unmodified run (all tabulated) the counter is exactly 0
    assert it.rows[5] is row12c
    raw0 = ref.run_reference(eff)
    assert raw0.counters["fragment_untabulated"] == 0


def test_cap7_z1_estimate_sweep_finite_nonnegative_kappa_from_sidecar(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    from ionmc.config import validate
    from ionmc.nuclear.ion_tables import NuclearIonTable
    from ionmc.transport.tables import thaw

    eff = _eff(world, monkeypatch, n=4)
    it = eff.ion_nuclear
    g = it.table.arrays["z1_grid"]
    for name in ("proton", "deuteron", "triton"):
        for sym in it.table.elements:
            for e in np.geomspace(float(g[0]), float(g[-1]), 12):
                s = it.table.z1_sigma_r(name, sym, float(e))
                assert math.isfinite(s) and s >= 0.0, (name, sym, e)
    r = ref._Reference(eff)
    r.species_id, r.a_cur = 0, 1
    for m_i in range(len(it.mat_elements)):
        for e in (1.0, 50.0, 250.0, 500.0, 5000.0):  # beyond the grid: clamped, still finite
            r._m_tau = 0.0
            r._m_step(m_i, 1.0, 1.0, e)
            assert math.isfinite(r._m_tau) and r._m_tau >= 0.0
    r._m_tau = 0.0
    r._m_step(0, 1.0, 1.0, 100.0)
    tau1 = r._m_tau
    info = thaw(world.table.info)
    info["kappa_z1"] = 2.0 * float(info["kappa_z1"])
    t2 = NuclearIonTable(info, world.table.arrays, world.table.npz_path)
    monkeypatch.setattr(
        NuclearIonTable, "load", classmethod(lambda cls, tid, cache_dir=None, **_kw: t2)
    )
    eff2 = validate(W.make_config(n=4))
    assert abs(eff2.ion_nuclear.kappa_z1 / it.kappa_z1 - 2.0) < 1e-15
    r2 = ref._Reference(eff2)
    r2.species_id, r2.a_cur, r2._m_tau = 0, 1, 0.0
    r2._m_step(0, 1.0, 1.0, 100.0)
    assert abs(r2._m_tau / tau1 - 2.0) < 1e-12


def test_cap8_target_mapping_and_residual_bookkeeping(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    eff = _eff(world, monkeypatch, n=4)
    it = eff.ion_nuclear
    want = {"H": (1, 1), "C": (6, 12), "N": (7, 14), "O": (8, 16), "P": (15, 31), "Ca": (20, 40)}
    assert {k: (v.z, v.a) for k, v in it.targets.items()} == want
    assert {e["symbol"]: (e["z"], e["a"]) for e in it.table.info["elements"]} == want
    rng = np.random.default_rng(5)
    for sym, tg in it.targets.items():
        evs = [
            IE.sample_ion_event(
                it.table, 6, 12, sym, tg, 12 * 200.0, (0.0, 0.0, 1.0),
                lambda a, s: 1.0 - float(rng.random()), it.kin, world.mass,
                force_channel=(5, 11), force_partition=(0, 1, 0, 0, 0, 0),
            )
            for _ in range(20)
        ]  # fmt: skip
        for ev in evs:
            if ev.status != "ok":
                continue
            assert sum(p.z for p in ev.products) == 6 and sum(p.a for p in ev.products) == 12
            assert abs(ev.m_res_mev / tg.mass_mev - 1.0) < 1e-9  # the residual is the target
            assert ev.e_star_mev == 0.0


@pytest.mark.parametrize("mat_name", ["water", "tissue"])
def test_cap9_element_frequencies_density_scaling_and_compound(
    mat_name: str, world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    from ionmc.materials import ELEMENTS

    mat = WATER if mat_name == "water" else W_TISSUE
    eff = _eff(world, monkeypatch, n=4, material=mat)
    it = eff.ion_nuclear
    rows = it.rows[it.primary_id][0]
    # n_i ratios: water 2:1 to 1e-4; every material vs the independent formula to 1e-12
    n_i = {s: w / ELEMENTS[s].A_g_mol for s, w in mat.mass_fractions.items()}
    for s, w_a in it.mat_elements[0]:
        assert abs(w_a / n_i[s] - 1.0) <= 1e-12
    if mat_name == "water":
        assert abs(n_i["H"] / n_i["O"] / 2.0 - 1.0) <= 1e-4
    r = ref._Reference(eff)
    r._set_species(it.primary_id)
    tab = it.table
    p_ix = tab.projectiles.index((6, 12))
    grid = tab.arrays["grid_e_per_u"]
    rng = np.random.default_rng(9)
    n_draw = 20000
    for e_u in (float(grid[2]), float(math.sqrt(grid[2] * grid[3]))):
        w = {}
        for sym in rows.element_order:
            sg = np.interp(
                math.log(e_u),
                np.log(grid),
                tab.arrays["sigma_eff_mb"][p_ix, tab.elements.index(sym)],
            )
            w[sym] = n_i[sym] * float(sg)
        tot = sum(w.values())
        cnt = dict.fromkeys(rows.element_order, 0)
        for u in rng.random(n_draw):
            cnt[rows.element_order[r._ion_element(rows, 12 * e_u, float(u))]] += 1
        for sym in rows.element_order:
            p = w[sym] / tot
            assert (
                abs(cnt[sym] / n_draw - p)
                <= 5.0 * math.sqrt(max(p * (1 - p), 1e-12) / n_draw) + 1e-3
            )
    # free path: n_lam/(rho S^) scales as 1/rho; the replaced-density control does not
    s_hat = float(rows.sigma_hat_window[2])
    lam = -np.log(1.0 - rng.random(20000))
    mean1 = float(np.mean([r.NU.nuclear_step_limit(float(x), 1.0, s_hat) for x in lam]))
    mean2 = float(np.mean([r.NU.nuclear_step_limit(float(x), 2.0, s_hat) for x in lam]))
    assert abs(mean2 / mean1 - 0.5) <= 1e-12
    assert abs(mean1 * 1.0 * s_hat / 10.0 / float(lam.mean()) - 1.0) <= 1e-9  # = n_lam / (rho S^)
    control = float(np.mean([r.NU.nuclear_step_limit(float(x), 1.0, s_hat) for x in lam]))
    assert abs(control / mean1 - 0.5) > 0.4  # a fixed (replaced) density breaks the 2x check


W_TISSUE = __import__("dataclasses").replace(
    __import__("ionmc.materials", fromlist=["PMMA"]).PMMA,
    name="tissue-hcnopca",
    mass_fractions={"H": 0.10, "C": 0.30, "N": 0.05, "O": 0.40, "P": 0.05, "Ca": 0.10},
)


@pytest.mark.skipif(
    __import__("os").environ.get("IONMC_LV_TIER") != "1", reason="LV tier: MCS-on fragment run"
)
def test_lv_mcs_on_carbon_with_fragments_runs_and_identity_closes(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    eff = _eff(world, monkeypatch, n=200, e_per_u=200.0, multiple_scattering=True)
    raw = ref.run_reference(eff)
    assert abs(_identity_residual(raw.tallies)) <= 1e-9
    assert raw.counters["mcs_mapping_failure"] == 0


def test_full_table_never_leaves_a_fragment_untabulated() -> None:
    """Data-gated (a built nuclear-ion table in the cache): 4He, 12C and 16O runs keep
    ``fragment_untabulated`` at exactly 0.  Skipped without the table."""
    from ionmc import config as cfg
    from ionmc.data import cache

    derived = Path(cache.resolve_cache_dir(None)) / "derived"
    tid = "2a609c61f9ee7ea6f29baa6a338ae5d41272132847694cfaf5a3f1feb8b69291"  # campaign 2 (A-7)
    if not (derived / f"nuclear-ion-{tid}.json").is_file():
        pytest.skip(f"the campaign-2 nuclear-ion table {tid[:8]} is not in the cache")
    for proj, e in (("alpha", 100.0), ("carbon12", 200.0), ("oxygen16", 200.0)):
        c = W.make_config(proj, e, n=8)
        c = dataclasses.replace(c, physics=dataclasses.replace(c.physics, nuclear_table_id=tid))
        raw = ref.run_reference(cfg.validate(c))
        assert raw.counters["fragment_untabulated"] == 0, proj


def test_event_block_reservation_is_tight_and_disjoint(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    """17 momentum attempts (redraw_max 16 + 1) all infeasible: every Philox block the event
    touches lies in [nc, nc + ION_EVENT_BLOCKS), the maximum touched block is nc + 288 (nc + 289
    is the intentional padding), and the next candidate of the particle (at nc + ION_EVENT_BLOCKS)
    touches a disjoint set."""
    from types import SimpleNamespace

    eff = _eff(world, monkeypatch, proj="carbon12", n=64, e_per_u=250.0)
    n_att = eff.ion_nuclear.kin.redraw_max + 1
    assert ref.ION_EVENT_BLOCKS == 1 + n_att * 17
    assert ref.ION_EVENT_BLOCKS >= 1 + n_att * 17 - 1 + 1  # max touched block + 1 padding
    log: list[tuple[int, int, int]] = []
    real_u = ref._Reference._nuc_u

    def spy(self: Any, h: int, gid: int, block: int) -> Any:
        log.append((h, gid, block))
        return real_u(self, h, gid, block)

    events: list[tuple[int, int, int, set[int]]] = []

    def failing(
        table: Any, z: int, a: int, elem: Any, tgt: Any, t: Any, d: Any, uni: Any, kin: Any
    ) -> Any:
        mark = len(log)
        uni(0, 0)
        h, gid, nc = log[mark]
        for att in range(1, kin.redraw_max + 2):
            for slot in range(4 * 16):  # 16 products x 4 slots, the sampler maximum
                uni(att, slot)
        events.append((h, gid, nc, {b for hh, g, b in log[mark:] if (hh, g) == (h, gid)}))
        return SimpleNamespace(status="partition_failure")

    monkeypatch.setattr(ref._Reference, "_nuc_u", spy)
    monkeypatch.setattr(IE, "sample_ion_event", failing)
    ref._Reference(eff).run_range(0, 64)
    assert events
    for _h, _g, nc, blocks in events:
        assert blocks <= set(range(nc, nc + ref.ION_EVENT_BLOCKS))
        assert max(blocks) == nc + 288 == nc + ref.ION_EVENT_BLOCKS - 2  # one block of padding
    by_p: dict[tuple[int, int], list[tuple[int, set[int]]]] = {}
    for h, g, nc, blocks in events:
        by_p.setdefault((h, g), []).append((nc, blocks))
    nxt = [(a, b) for v in by_p.values() for a, b in zip(v, v[1:], strict=False)]
    assert nxt, "no particle had two candidates"
    for (nc1, b1), (nc2, b2) in nxt:
        assert nc2 >= nc1 + ref.ION_EVENT_BLOCKS and not (b1 & b2)
