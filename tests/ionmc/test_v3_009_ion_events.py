"""V3-009 S3a: ion event model, closure, macroscopic rows (decision 0047 sections 4-5, A-3).

Rows EVT-1..EVT-5, CONS-1, CONS-3, CONS-6 and CAP-9 (rows part) on a SYNTHETIC in-memory
qualified table: the S2c builder's pure ``build_ion_arrays`` on a tiny grid with a synthetic AME
(exact registry masses, liquid-drop binding elsewhere).  No data or cache dependency.  The
numbers are test fixtures, not physics results.  Not a clinical claim.
"""

from __future__ import annotations

import math
import sys
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc.data.ame import ELECTRON_MASS_MEV, U_MEV, AmeEntry, nuclear_mass_mev
from ionmc.errors import UnsupportedCombinationError
from ionmc.materials import WATER, Material
from ionmc.nuclear import ion_build as B
from ionmc.nuclear import ion_calibration as ic
from ionmc.nuclear import ion_xs
from ionmc.nuclear.ion_events import (
    NEUTRON_MASS_MEV,
    IonEvent,
    IonKinematics,
    TargetNuclide,
    goldhaber_sigma,
    registry_mass_mev,
    sample_ion_event,
    van_bibber_sigma_perp,
)
from ionmc.nuclear.ion_rows import N_A, ion_material_rows
from ionmc.nuclear.ion_tables import NuclearIonTable
from ionmc.species import REGISTRY
from ionmc.transport import tally

M_H, M_N = 1.00782503223, 1.00866491588  # atomic masses [u]
PROJ = ((2, 4), (6, 12), (8, 16))
ELEMENT_NUCLIDE = {sym: (z, a) for sym, z, a in ic.ELEMENTS}  # H 1H, C 12C, N 14N, O 16O, ...
E_PER_U = 250.0
FLOAT_TOL = 1.0e-9


def _binding(z: int, a: int) -> float:  # liquid drop [MeV]; synthetic fixture only
    n = a - z
    if a < 2:
        return 0.0
    pair = 0.0 if (z % 2) != (n % 2) else (1 if z % 2 == 0 else -1) * 11.18 / math.sqrt(a)
    b = (
        15.75 * a - 17.8 * a ** (2 / 3) - 0.711 * z * (z - 1) / a ** (1 / 3)
        - 23.7 * (a - 2 * z) ** 2 / a + pair
    )  # fmt: skip
    return max(b, 0.0)


def _synthetic_ame() -> dict[tuple[int, int], AmeEntry]:
    exact = {(0, 1): M_N, (1, 1): M_H}
    for s in REGISTRY:
        if s.projectile is not None:
            p = s.projectile
            exact[p.z, p.a] = (p.mass_mev + p.z * ELECTRON_MASS_MEV) / U_MEV
    out = {}
    for a in range(1, 41):
        for z in range(0, min(a, 20) + 1):
            u = exact.get((z, a), z * M_H + (a - z) * M_N - _binding(z, a) / U_MEV)
            out[z, a] = AmeEntry(z, a, "X", 0.0, 0.0, u, 0.0, False)
    return out


class World:
    """Synthetic qualified table, masses and target nuclides."""

    def __init__(self) -> None:
        self.ame = _synthetic_ame()
        opts = B.IonBuildOptions(n_grid=5, z1_n_grid=4, require_closure=False, calibrated=())
        arrays, meta = B.build_ion_arrays(list(PROJ), ic.ELEMENTS, opts, self.ame, {})
        assert all(meta["flags"].values())
        info = {
            "table_id": "synthetic",
            "projectiles": [list(p) for p in PROJ],
            "elements": [{"symbol": s, "z": z, "a": a} for s, z, a in ic.ELEMENTS],
            "kinematics": {
                "sigma0_mev_c": ion_xs.SIGMA0_MEV_C,
                "sigma_d_mev_c": ion_xs.SIGMA_D_MEV_C,
                "parallel_shift_mev_c": ion_xs.PARALLEL_SHIFT_MEV_C,
                "redraw_max": 16,
            },
        }
        self.table = NuclearIonTable(info, arrays, Path("synthetic"))
        self.kin = IonKinematics.from_sidecar(self.table.info)
        self.targets = {
            sym: TargetNuclide(z, a, self.mass(z, a)) for sym, (z, a) in ELEMENT_NUCLIDE.items()
        }

    def mass(self, z: int, a: int) -> float:
        """Test-local nuclear mass from the synthetic AME (independent of the registry)."""
        return nuclear_mass_mev(self.ame, z, a)

    def events(
        self,
        zp: int,
        ap: int,
        element: str,
        e_per_u: float,
        n: int,
        seed: int,
        kin: IonKinematics | None = None,
        **forced: Any,
    ) -> list[IonEvent]:
        rng = np.random.default_rng(seed)

        def uni(_attempt: int, _slot: int) -> float:
            return 1.0 - float(rng.random())

        return [
            sample_ion_event(
                self.table, zp, ap, element, self.targets[element], e_per_u * ap,
                (0.0, 0.0, 1.0), uni, kin or self.kin, self.mass, **forced,
            )
            for _ in range(n)
        ]  # fmt: skip


@pytest.fixture(scope="module")
def world() -> World:
    return World()


def _chi2_sf(x: float, k: int) -> float:
    """Upper tail of the chi-square distribution (regularised gamma Q(k/2, x/2))."""
    a, x = k / 2.0, x / 2.0
    if x < a + 1.0:  # series for P
        term = tot = 1.0 / a
        n = a
        for _ in range(1000):
            n += 1.0
            term *= x / n
            tot += term
            if abs(term) < abs(tot) * 1e-15:
                break
        return 1.0 - tot * math.exp(-x + a * math.log(x) - math.lgamma(a))
    b, c, d = x + 1.0 - a, 1.0e300, 1.0 / (x + 1.0 - a)  # Lentz continued fraction for Q
    h = d
    for i in range(1, 1000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
        c = b + an / c
        h *= d * c
        if abs(d * c - 1.0) < 1e-15:
            break
    return math.exp(-x + a * math.log(x) - math.lgamma(a)) * h


def test_chi2_helper() -> None:
    assert abs(_chi2_sf(3.841458820694124, 1) - 0.05) < 1e-9
    assert abs(_chi2_sf(18.307038053275146, 10) - 0.05) < 1e-9


# ---------------------------------------------------------------------------- EVT-1
def test_evt1_channel_frequencies_follow_the_table(world: World) -> None:
    """1e4 events of 12C at 200 MeV/u on O: channel frequencies vs the node-mixture expectation."""
    tab, n = world.table, 10_000
    evs = world.events(6, 12, "O", 200.0, n, seed=11)
    p, t = tab.projectiles.index((6, 12)), tab.elements.index("O")
    i, w = tab._node(200.0)
    s = tab.arrays["sigma_eff_mb"][p, t]
    wt = np.array([(1 - w) * s[i], w * s[i + 1]])
    wt /= wt.sum()
    exp: Counter[tuple[int, int]] = Counter()
    for node, wn in ((i, wt[0]), (i + 1, wt[1])):
        for c in range(tab.arrays["chan_za"].shape[1]):
            sig = tab.arrays["chan_sigma_mb"][p, t, node, c]
            if sig > 0.0:
                za = tab.arrays["chan_za"][p, c]
                exp[int(za[0]), int(za[1])] += wn * sig / s[node]
    assert abs(sum(exp.values()) - 1.0) < 1e-12
    obs = Counter(ev.za_f for ev in evs if ev.status == "ok")
    assert Counter(ev.status for ev in evs) == {"ok": n}
    keys = sorted(exp, key=lambda k: -exp[k])
    big = [k for k in keys if exp[k] * n >= 5.0]
    o = [obs[k] for k in big] + [n - sum(obs[k] for k in big)]
    e = [exp[k] * n for k in big] + [n - sum(exp[k] * n for k in big)]
    assert set(obs) <= set(exp)
    chi2 = sum((a - b) ** 2 / b for a, b in zip(o, e, strict=True) if b > 0.0)
    pval = _chi2_sf(chi2, len(o) - 1)
    print(f"EVT-1 12C/O {len(o)} bins chi2 {chi2:.1f} p {pval:.3f}")
    assert pval >= 1e-3


# ---------------------------------------------------------------------------- EVT-2/3
FORCED = {(6, 12): ((5, 11), (0, 1, 0, 0, 0, 0)), (8, 16): ((8, 15), (1, 0, 0, 0, 0, 0))}


def _par_width(evs: list[IonEvent]) -> tuple[float, float]:
    x = np.array([ev.frag_p_proj[2] for ev in evs if ev.status == "ok"])
    return float(x.std(ddof=1)), float(x.std(ddof=1) / math.sqrt(2 * (x.size - 1)))


def _evt2_pass(evs: list[IonEvent], ap: int, af: int, sigma0: float) -> bool:
    sd, se = _par_width(evs)
    return abs(sd - goldhaber_sigma(af, ap, sigma0)) <= 3.0 * se


@pytest.mark.parametrize("zp,ap", [(8, 16), (6, 12)])
def test_evt2_parallel_width_is_goldhaber_before_the_closure(
    world: World, zp: int, ap: int
) -> None:
    zf, counts = FORCED[zp, ap]
    evs = world.events(
        zp, ap, "O", 300.0, 20_000, seed=21, force_channel=zf, force_partition=counts
    )
    sd, se = _par_width(evs)
    ref = goldhaber_sigma(zf[1], ap, ion_xs.SIGMA0_MEV_C)
    print(f"EVT-2 {zp}->{zf}: sd {sd:.2f} +- {se:.2f} vs Goldhaber {ref:.2f}")
    assert _evt2_pass(evs, ap, zf[1], world.kin.sigma0_mev_c)


def test_evt3_zero_sigma0_fails_evt2(world: World) -> None:
    zf, counts = FORCED[6, 12]
    kin0 = IonKinematics(0.0, world.kin.sigma_d_mev_c, 0.0, 16)
    evs = world.events(
        6, 12, "O", 300.0, 5_000, seed=31, kin=kin0, force_channel=zf, force_partition=counts
    )
    assert not _evt2_pass(evs, 12, 11, world.kin.sigma0_mev_c)


def test_widths_and_sidecar_constants() -> None:
    assert goldhaber_sigma(11, 12, 94.6) == pytest.approx(94.6 * math.sqrt(11 / 11))
    assert goldhaber_sigma(1, 1, 94.6) == 0.0
    assert van_bibber_sigma_perp(11, 12, 94.6, 200.0) ** 2 == pytest.approx(
        94.6**2 + 200.0**2 * 11 * 10 / (12 * 11)
    )
    with pytest.raises(ValueError):
        bad = {"sigma0_mev_c": 90.0, "sigma_d_mev_c": 200.0, "parallel_shift_mev_c": 0.0}
        IonKinematics.from_sidecar({"kinematics": {**bad, "redraw_max": 16}})


# ---------------------------------------------------------------------------- CONS-1/3/6
def _lab_total(evs_p: IonEvent) -> np.ndarray:
    tot = evs_p.p_res.copy()
    for pr in evs_p.products:
        tot += np.concatenate(([pr.t_lab_mev + pr.mass_mev], pr.p_lab))
    return tot


def _check_event(
    world: World, ev: IonEvent, zp: int, ap: int, element: str, e_per_u: float
) -> float:
    """CONS-1 (Z, A, residual), CONS-3 (binding from test-local masses), CONS-6 (four-vector,
    energy identity, on-shell); returns the relative energy-identity violation."""
    t_lab, tgt = e_per_u * ap, world.targets[element]
    zsum = sum(p.z for p in ev.products)
    asum = sum(p.a for p in ev.products)
    assert (zsum, asum) == (zp, ap)  # CONS-1: products carry Z_P, A_P; residual = target nuclide
    assert ELEMENT_NUCLIDE[element] == (tgt.z, tgt.a)
    q_ref = sum(world.mass(p.z, p.a) for p in ev.products) - world.mass(zp, ap)
    assert abs(ev.q_mev - q_ref) <= FLOAT_TOL * abs(t_lab)  # CONS-3
    diff = _lab_total(ev) - ev.p_in
    assert np.max(np.abs(diff)) <= FLOAT_TOL * np.max(np.abs(ev.p_in))  # CONS-6 four-vector
    assert abs(ev.m_res_mev - tgt.mass_mev) <= FLOAT_TOL * tgt.mass_mev  # on-shell, E* = 0
    assert ev.t_res_mev >= -1.0e-12 and ev.e_star_mev == 0.0
    ident = t_lab - (sum(p.t_lab_mev for p in ev.products) + ev.t_res_mev + ev.q_mev)
    assert abs(ident) <= FLOAT_TOL * t_lab
    return abs(ev.t_res_mev) / t_lab


def test_cons136_four_vector_identity_on_shell_and_rates(world: World) -> None:
    """Four-vector, identity, on-shell and redraw rates at 250 MeV/u; negative control drops T_res.
    Size (orchestrator decision 8): 1e4 events for 12C and 16O on H and O, 2e3 for the rest."""
    print("CONS-6 rates: projectile nuclide events redraw_rate partition_failure mean_draws")
    for zp, ap in PROJ:
        for element in ELEMENT_NUCLIDE:
            n = 10_000 if ap in (12, 16) and element in ("H", "O") else 2_000
            evs = world.events(zp, ap, element, E_PER_U, n, seed=61 + zp)
            ok = [ev for ev in evs if ev.status == "ok"]
            control = max(_check_event(world, ev, zp, ap, element, E_PER_U) for ev in ok)
            assert control > FLOAT_TOL  # control: without T_res the identity FAILS
            pf = sum(ev.status != "ok" for ev in evs) / n
            rd = sum(ev.n_draws > 1 for ev in evs) / n
            md = sum(ev.n_draws for ev in evs) / n
            print(f"  {zp}-{ap} {ELEMENT_NUCLIDE[element]} {n} {rd:.4f} {pf:.5f} {md:.3f}")
            assert len(ok) > 0
            assert pf <= max(1.0e-4, 3.0 / n)  # 2e3-event samples cannot resolve 1e-4: bound 3/n


# ---------------------------------------------------------------------------- EVT-4/5
@pytest.fixture(scope="module")
def evt5_events(world: World) -> list[IonEvent]:
    zf, counts = FORCED[6, 12]
    return world.events(
        6, 12, "O", 300.0, 20_000, seed=51, force_channel=zf, force_partition=counts
    )


def _boost(e: float, pz: float, y: float) -> tuple[float, float]:
    return e * math.cosh(y) + pz * math.sinh(y), pz * math.cosh(y) + e * math.sinh(y)


def test_evt5_root_rule_sign_width_and_rates(world: World, evt5_events: list[IonEvent]) -> None:
    evs = [ev for ev in evt5_events if ev.status == "ok"]
    n = len(evt5_events)
    m_p, tgt = world.mass(6, 12), world.targets["O"]
    t_lab = 300.0 * 12
    gam = (m_p + t_lab) / m_p
    beta = math.sqrt(1.0 - 1.0 / gam**2)
    e_t, p_t = gam * tgt.mass_mev, gam * beta * tgt.mass_mev
    e_in = m_p + e_t
    for ev in evs[:2000]:  # (a) the root rule, rebuilt independently from the lab products
        pre = []
        for pr in ev.products:  # lab -> projectile frame -> undo the closure boost
            e_lab = pr.t_lab_mev + pr.mass_mev
            pz = float(pr.p_lab[2])
            e_pf, pz_pf = gam * (e_lab - beta * pz), gam * (pz - beta * e_lab)
            e_un, pz_un = _boost(e_pf, pz_pf, -ev.closure_rapidity)
            pre.append((e_un, float(pr.p_lab[0]), float(pr.p_lab[1]), pz_un))
        e0 = sum(x[0] for x in pre)
        px, py, pz0 = sum(x[1] for x in pre), sum(x[2] for x in pre), sum(x[3] for x in pre)
        m_prod2 = e0**2 - px**2 - py**2 - pz0**2
        k = 0.5 * (m_p**2 + 2 * m_p * e_t + m_prod2)
        for y in (ev.closure_rapidity, ev.closure_rapidity_other):
            e_y, pz_y = _boost(e0, pz0, y)
            assert abs(e_in * e_y + p_t * pz_y - k) <= 1e-9 * k  # both roots solve g(y) = K
            res_m2 = (e_in - e_y) ** 2 - px**2 - py**2 - (p_t + pz_y) ** 2
            assert abs(res_m2 - tgt.mass_mev**2) <= 1e-9 * tgt.mass_mev**2  # and are on-shell
        y1, y2 = ev.closure_rapidity, ev.closure_rapidity_other
        assert abs(y1) <= abs(y2) and (abs(y1) < abs(y2) or y1 <= 0.0)
    shift = np.array([ev.closure_shift_mev_c for ev in evs])  # (b) deceleration
    se = shift.std(ddof=1) / math.sqrt(shift.size)
    assert shift.mean() < -3.0 * se
    pf, rd = (n - len(evs)) / n, sum(ev.n_draws > 1 for ev in evt5_events) / n
    print(f"EVT-5 mean shift {shift.mean():.1f} +- {se:.1f} MeV/c redraw {rd:.5f} pf {pf:.5f}")
    assert pf <= 1.0e-4  # (d)


def _records() -> Any:
    import importlib.util
    import json
    import sys

    path = Path(__file__).resolve().parents[2] / "validation/results/nuclear/v3-009"
    spec = importlib.util.spec_from_file_location("s3a_records", path / "s3a_records.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("s3a_records", mod)
    spec.loader.exec_module(mod)
    return mod, path, json


def test_evt5c_post_boost_width_ratio_recorded(world: World) -> None:
    """EVT-5(c) is a recorded FAIL (0.9424 vs the frozen 5 %, amendment A-5): no pass gate, the
    ratio is recomputed at the fixed seed and compared with the record."""
    mod, path, json = _records()
    rec = mod.evt5_record(sys.modules[__name__], world)
    old = json.loads((path / "evt5-attempt-1.json").read_text())
    assert abs(rec["c_width_ratio_post_over_pre"] - old["c_width_ratio_post_over_pre"]) <= 1e-9
    assert old["verdict"] == "FAIL (c); a, b, d PASS" and rec["c_verdict"] == "FAIL"
    assert rec["b_mean_lab_shift_mev_c"]["mean"] == pytest.approx(
        old["b_mean_lab_shift_mev_c"]["mean"], abs=1e-9
    )
    assert old["module_sha256"] == rec["module_sha256"]


def test_evt4_cons6_record_reproducible(world: World) -> None:
    mod, path, json = _records()
    rec = mod.evt4_cons6_record(sys.modules[__name__], world)
    old = json.loads((path / "evt4-cons6-record.json").read_text())
    for a, b in zip(rec["evt4"], old["evt4"], strict=True):
        assert (
            abs(a["mean_mev_c_per_removed_nucleon"] - b["mean_mev_c_per_removed_nucleon"]) <= 1e-9
        )
    assert rec["cons6"] == old["cons6"] and old["module_sha256"] == rec["module_sha256"]


def test_evt4_closure_shift_per_removed_nucleon_is_reported(world: World) -> None:
    print("EVT-4 closure shift per removed nucleon [MeV/c] (reference -8, report-only)")
    for zp, ap, element, e_per_u in [(6, 12, "O", 200.0), (6, 12, "H", 300.0), (8, 16, "C", 300.0),
                                     (2, 4, "O", 150.0)]:  # fmt: skip
        evs = [ev for ev in world.events(zp, ap, element, e_per_u, 3000, seed=41)
               if ev.status == "ok" and ev.za_f != (0, 0)]  # fmt: skip
        per = np.array([ev.closure_shift_proj_mev_c / ev.n_removed for ev in evs])
        assert per.size > 0 and np.all(np.isfinite(per))
        print(
            f"  {zp}-{ap} on {element} at {e_per_u:.0f} MeV/u: {per.mean():.2f} +- {per.std():.2f}"
        )


# ---------------------------------------------------------------------------- misc / CAP-9 rows
def test_forced_partition_is_checked_and_nucleons_conserved(world: World) -> None:
    with pytest.raises(AssertionError):
        world.events(
            8, 16, "O", 300.0, 1, seed=1, force_channel=(8, 15), force_partition=(0, 1, 0, 0, 0, 0)
        )
    ev = world.events(
        8, 16, "O", 300.0, 1, seed=2, force_channel=(0, 0), force_partition=(8, 8, 0, 0, 0, 0)
    )[0]  # on O: full disintegration on H at 300 MeV/u is mostly below the closure threshold
    assert ev.status == "ok" and len(ev.products) == 16 and ev.closure_shift_mev_c == 0.0
    assert sorted(p.species_id for p in ev.products)[:8] == [-1] * 8
    assert NEUTRON_MASS_MEV == pytest.approx(registry_mass_mev(0, 1))
    _check_event(world, ev, 8, 16, "O", 300.0)


def test_rows_water_and_refusals(world: World) -> None:
    rows = ion_material_rows(world.table, 6, 12, WATER)
    t = world.table
    p, g = t.projectiles.index((6, 12)), t.arrays["grid_e_per_u"]
    h, o = (t.elements.index(x) for x in ("H", "O"))
    wh, wo = WATER.mass_fractions["H"], WATER.mass_fractions["O"]
    from ionmc.materials import ELEMENTS

    ref = N_A * 1e-27 * (wh * t.arrays["sigma_eff_mb"][p, h] / ELEMENTS["H"].A_g_mol
                         + wo * t.arrays["sigma_eff_mb"][p, o] / ELEMENTS["O"].A_g_mol)  # fmt: skip
    assert np.allclose(rows.sigma_mass_cm2_g, ref, rtol=1e-13, atol=0.0)
    assert rows.element_order == ("H", "O") and rows.grid_e_per_u.shape == g.shape
    assert np.all(rows.cum_fraction[-1] == 1.0) and np.all(np.diff(rows.cum_fraction, axis=0) >= 0)
    assert np.all(rows.sigma_hat_window >= rows.sigma_mass_cm2_g)
    assert abs(t.sigma_rate(6, 12, "O", float(g[2])) - t.arrays["sigma_eff_mb"][p, o, 2]) < 1e-9
    with pytest.raises(UnsupportedCombinationError):
        ion_material_rows(t, 6, 12, Material("salt", 2.0, {"Na": 0.5, "O": 0.5}))
    with pytest.raises(UnsupportedCombinationError):
        ion_material_rows(t, 3, 7, WATER)


def test_tally_block_order() -> None:
    assert tally.ION_NUCLEAR_COUNTER_NAMES == (
        "generation_cap_overflow", "fragment_above_domain", "secondary_proton_above_250",
        "partition_failure",
    )  # fmt: skip
    names = tally.ION_NUCLEAR_TALLY_NAMES
    assert names[0] == "fragment_above_domain_energy" and "fragment_escaped_z8" in names
    n_t = tally.N_FIXED_TALLIES + 2 + len(tally.NUCLEAR_TALLY_NAMES) + len(names)
    comps = [[0.0]] * n_t
    n_c = (len(tally.COUNTER_NAMES) + len(tally.ION_COUNTER_NAMES)
           + len(tally.NUCLEAR_COUNTER_NAMES) + len(tally.ION_NUCLEAR_COUNTER_NAMES))  # fmt: skip
    counters = list(range(n_c))
    part = tally.PartialTransport(0, 1, comps, counters, [np.zeros((1, 1), dtype=np.int64)], None)
    raw = tally.merge_partials([part], 1, 1, 0, nuclear=True, ion=True, ion_nuclear=True)
    order = list(raw.counters)
    assert order == (
        list(tally.COUNTER_NAMES) + list(tally.ION_COUNTER_NAMES)
        + list(tally.NUCLEAR_COUNTER_NAMES) + list(tally.ION_NUCLEAR_COUNTER_NAMES)
    )  # fmt: skip
    assert raw.counters["partition_failure"] == n_c - 1
    assert "m_num_t" in raw.tallies and "nuclear_binding" in raw.tallies


def test_closure_residual_subtracts_fragment_above_domain_energy() -> None:
    """0047 section 9: fragment_above_domain_energy is an additive destination."""
    t = {k: 0.0 for k in tally.TALLY_NAMES + tally.NUCLEAR_TALLY_NAMES}
    t.update({k: 0.0 for k in tally.ION_NUCLEAR_TALLY_NAMES})
    t.update(initial=1000.0, step_deposit=600.0, cutoff=10.0, escaped=300.0, nuclear_local=50.0,
             nuclear_binding=20.0, fragment_above_domain_energy=20.0)  # fmt: skip
    bal = tally.BeamletBalance(0, 1, t, (), (), {})
    assert abs(bal.closure_residual_mev) <= 1e-9 * 1000.0
    t["fragment_above_domain_energy"] = 0.0  # control: without the column the identity fails
    assert abs(tally.BeamletBalance(0, 1, t, (), (), {}).closure_residual_mev) > 1.0


# ---------------------------------------------------------------------------- CAP-9 compounds
def test_compound_element_probabilities_use_sigma_eff(world: World) -> None:
    t = world.table
    arr = dict(t.arrays)
    drop = np.array([0.0, 0.3, 0.1, 0.5, 0.2, 0.4])  # element-dependent dropped share
    arr["sigma_eff_mb"] = t.arrays["sigma_r_mb"] * (1.0 - drop)[None, :, None]
    tab = NuclearIonTable(dict(t.info), arr, Path("synthetic"))
    mat = Material("cmp", 1.0, {"H": 0.1, "C": 0.3, "N": 0.1, "O": 0.4, "Ca": 0.1})
    rows = ion_material_rows(tab, 6, 12, mat)
    from ionmc.materials import ELEMENTS

    p, g = tab.projectiles.index((6, 12)), 3

    def probs(name: str) -> np.ndarray:
        n = np.array([mat.mass_fractions[e] / ELEMENTS[e].A_g_mol for e in rows.element_order])
        s = np.array([tab.arrays[name][p, tab.elements.index(e), g] for e in rows.element_order])
        return n * s / (n * s).sum()

    pe = probs("sigma_eff_mb")
    cum = rows.cum_fraction[:, g]
    assert np.max(np.abs(cum - np.cumsum(pe))) <= 1e-12
    assert np.max(np.abs(cum - np.cumsum(probs("sigma_r_mb")))) > 1e-3  # control: sigma_R fails
    n = 100_000
    u = np.random.default_rng(99).random(n)
    idx = np.minimum(np.searchsorted(cum, u, side="right"), cum.size - 1)
    for k, q in enumerate(pe):
        assert abs((idx == k).mean() - q) <= 3.0 * math.sqrt(q * (1 - q) / n)


def test_evt6_held_out_greiner_widths_record_reproduces(world: World) -> None:
    """EVT-6 (0047 A-5 revised, gating): the criterion is frozen; the recorded verdict is asserted
    to reproduce (a FAIL is recorded by the orchestrator, never re-graded)."""
    mod, path, json = _records()
    rec = mod.evt6_record(sys.modules[__name__], world)
    old = json.loads((path / "evt6-attempt-1.json").read_text())
    assert rec["verdict"] == old["verdict"]
    for a, b in zip(rec["rows"], old["rows"], strict=True):
        assert abs(a["model_width_mev_c"] - b["model_width_mev_c"]) <= 1e-9
        assert abs(a["ratio"] - b["ratio"]) <= 1e-9
    assert rec["module_sha256"] == old["module_sha256"]
    assert all(r["partition_failure"] == 0 for r in rec["rows"])
