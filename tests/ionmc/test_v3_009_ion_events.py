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
# ---------------------------------------------------------------------------- A-6 rows
def _records() -> Any:
    import importlib.util
    import json

    path = Path(__file__).resolve().parents[2] / "validation/results/nuclear/v3-009"
    spec = importlib.util.spec_from_file_location("s3a_records", path / "s3a_records.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("s3a_records", mod)
    spec.loader.exec_module(mod)
    return mod, path, json


def _boost(e: float, pz: float, y: float) -> tuple[float, float]:
    return e * math.cosh(y) + pz * math.sinh(y), pz * math.cosh(y) + e * math.sinh(y)


@pytest.fixture(scope="module")
def evt5p(world: World) -> Any:
    mod, path, json = _records()
    return mod.evt5prime_record(sys.modules[__name__], world), path, json, mod


def test_evt5prime_gating_criteria_and_record(world: World, evt5p: Any) -> None:
    """EVT-5' (0047 A-6): (a) minimal-|y| root and exact equation/on-shell for both roots in the
    independent rebuild; (b) light-piece mean lab shift < 0 at 3 SE; (c) the fragment width is
    unchanged by the closure (ratio 1 +- 1 %); (d) partition_failure/N <= 1e-4.  The fresh numbers
    equal the committed record at 1e-9."""
    rec, path, json, _ = evt5p
    a, b = rec["a_root_rule"], rec["b_light_piece_mean_lab_shift_mev_c"]
    assert a["minimal_abs_y_in_every_checked_event"] and a["max_rel_residual_g_minus_K"] <= 1e-9
    assert a["max_rel_residual_onshell_mass2"] <= 1e-9
    assert b["mean"] < -3.0 * b["se"]
    assert abs(rec["c_width_ratio_post_over_pre"] - 1.0) <= 0.01
    assert rec["d_rates"]["partition_failure_rate"] <= 1.0e-4
    old = json.loads((path / "evt5prime-attempt-1.json").read_text())
    assert abs(rec["c_width_ratio_post_over_pre"] - old["c_width_ratio_post_over_pre"]) <= 1e-9
    assert abs(b["mean"] - old["b_light_piece_mean_lab_shift_mev_c"]["mean"]) <= 1e-9
    assert rec["d_rates"] == old["d_rates"] and rec["module_sha256"] == old["module_sha256"]


def test_evt7_held_out_reduced_width_gating_and_record(world: World) -> None:
    """EVT-7 (0047 A-6): sigma0_eff within 1 sigma_exp of both fitted reduced widths, light-piece
    shift negative at 3 SE, partition_failure/N <= 1e-4; record reproduced at 1e-9."""
    mod, path, json = _records()
    rec = mod.evt7_record(sys.modules[__name__], world)
    for r in rec["rows"]:
        assert abs(r["sigma0_eff_mev_c"] - r["exp_value_mev_c"]) <= r["exp_unc_mev_c"], r
        assert r["light_piece_mean_lab_shift_mev_c"] < -3.0 * r["light_piece_shift_se"]
        assert r["partition_failure_rate"] <= 1.0e-4
    assert rec["verdict"] == "PASS"
    old = json.loads((path / "evt7-attempt-1.json").read_text())
    for a, b in zip(rec["rows"], old["rows"], strict=True):
        assert abs(a["sigma0_eff_mev_c"] - b["sigma0_eff_mev_c"]) <= 1e-9
    assert rec["module_sha256"] == old["module_sha256"]


def test_evt4_cons6_record_reproducible(world: World) -> None:
    mod, path, json = _records()
    rec = mod.evt4_cons6_record(sys.modules[__name__], world)
    old = json.loads((path / "evt4-cons6-record.json").read_text())
    for a, b in zip(rec["evt4"], old["evt4"], strict=True):
        assert (
            abs(a["mean_mev_c_per_removed_nucleon"] - b["mean_mev_c_per_removed_nucleon"]) <= 1e-9
        )
        assert a["fragment_shift_proj_mev_c_max_abs"] == 0.0  # the spectator is not shifted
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
    assert ev.status == "ok" and len(ev.products) == 16 and ev.fragment_shift_proj_mev_c == 0.0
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


# ---------------------------------------------------------------------------- unregistered channels
def production_mass_sweep(tab: NuclearIonTable, element: str = "O", n_random: int = 300) -> int:
    """Every live channel and partition of every node, forced, through the PRODUCTION mass path
    (``registry_mass_mev``, no synthetic callable); returns the number of forced events."""
    kin = IonKinematics.from_sidecar(tab.info)
    rng = np.random.default_rng(5)
    count = 0
    for ip, (zp, ap) in enumerate(tab.projectiles):
        tgt = TargetNuclide(8, 16, registry_mass_mev(8, 16))
        seen = set()
        for it in range(len(tab.elements)):
            for ig in range(tab.arrays["grid_e_per_u"].size):
                for c in np.nonzero(tab.arrays["chan_sigma_mb"][ip, it, ig] > 0.0)[0]:
                    za = tuple(int(x) for x in tab.arrays["chan_za"][ip, c])
                    for j in np.nonzero(tab.arrays["part_w"][ip, it, ig, c] > 0.0)[0]:
                        cnt = tuple(int(x) for x in tab.arrays["part_counts"][ip, it, ig, c, j])
                        seen.add((za, cnt))
        for za, cnt in sorted(seen):
            ev = sample_ion_event(
                tab, zp, ap, element, tgt, 400.0 * ap, (0.0, 0.0, 1.0),
                lambda _a, _s: 1.0 - float(rng.random()), kin,
                force_channel=za, force_partition=cnt,
            )  # fmt: skip
            assert ev.status in ("ok", "partition_failure")
            count += 1
        for _ in range(n_random):  # unforced draws at an off-grid energy
            sample_ion_event(
                tab, zp, ap, element, tgt, 200.0 * ap, (0.0, 0.0, 1.0),
                lambda _a, _s: 1.0 - float(rng.random()), kin,
            )  # fmt: skip
    return count


def test_every_table_channel_is_registered_and_samples_through_the_production_mass(
    world: World,
) -> None:
    from ionmc.nuclear.ion_build import registered_nuclides

    tab, reg = world.table, registered_nuclides()
    live = np.any(tab.arrays["chan_sigma_mb"] > 0.0, axis=(1, 2))
    for ip, c in zip(*np.nonzero(live), strict=True):
        za = tab.arrays["chan_za"][ip, c]
        assert (int(za[0]), int(za[1])) in reg
    assert production_mass_sweep(tab) > 20
    a = tab.arrays
    assert np.all(a["unregistered_dropped_mb"] >= 0.0)
    assert np.all(a["unregistered_dropped_mb"] <= a["dropped_sigma_mb"] + 1e-12)
    eff = a["sigma_r_mb"] - a["dropped_sigma_mb"]
    assert np.max(np.abs(a["sigma_eff_mb"] - eff)) <= 1e-9 * np.max(a["sigma_r_mb"])


# ---------------------------------------------------------------------------- balance consumers
def _balance_doc(frag: float, residual: float = 0.0) -> dict[str, Any]:
    nuc = dict.fromkeys(
        ("nuclear_local", "nuclear_alpha_local",
         "nuclear_escaped_neutron", "nuclear_escaped_gamma", "nuclear_binding",
         "nuclear_imbalance"), 0.0)  # fmt: skip
    nuc.update(nuclear_local=2.0, nuclear_alpha_local=1.0, fragment_above_domain_energy=frag)
    eb = {"initial_mev": 5.0 + frag, "step_deposit_mev": 3.0, "cutoff_mev": 0.0, "escaped_mev": 0.0,
          "truncated_mev": 0.0, "unaccounted_mev": 0.0, "closure_residual_mev": residual,
          "in_grid_mev": [5.0], "outside_mev": [0.0], "quantization_mev": [],
          "nuclear_mev": nuc}  # fmt: skip
    return {"accounting": {"energy_balance": eb}, "effective": {"scoring": [{}]}}


def test_energy_balance_consumers_carry_fragment_above_domain_energy(tmp_path: Path) -> None:
    """In memory, ``NuclearEnergyBalance`` carries ``fragment_above_domain_energy`` as an additive
    destination of an ion + nuclear run.  Persistence is schema 1.2 (V3-009 S5): ``save`` refuses
    such a result and a 1.0/1.1 document with the extra key is rejected by the reader.  The
    end-to-end forced-above-domain transport regression (CONS-2) is implemented in S3b, when the
    dispatch exists."""
    import dataclasses
    import importlib.util

    from ionmc import results
    from ionmc.simulation import NuclearEnergyBalance

    base = dict.fromkeys(tally.NUCLEAR_TALLY_NAMES, 0.0) | {"nuclear_local": 2.0}
    args = (7.0, 3.0, 0.0, 0.0, 0.0, 0.0, (5.0,), (0.0,))
    with_col = NuclearEnergyBalance(
        *args, nuclear_mev={**base, "fragment_above_domain_energy": 2.0}
    )
    assert with_col.closure_residual_mev == 0.0
    without = NuclearEnergyBalance(*args, nuclear_mev=base)  # control: the column is not counted
    assert without.closure_residual_mev == 2.0
    # the readers keep the frozen six-key block (any known schema version)
    with pytest.raises(results.ResultFormatError, match="keys must be exactly"):
        results._check_energy_structure(_balance_doc(2.0))
    d = _balance_doc(0.0)
    del d["accounting"]["energy_balance"]["nuclear_mev"]["fragment_above_domain_energy"]
    results._check_energy_structure(d)  # the frozen key set is still accepted
    # the writer refuses an ion + nuclear balance
    spec = importlib.util.spec_from_file_location(
        "_s3a_format_tests", Path(__file__).with_name("test_v3_006_results_format.py")
    )
    assert spec is not None and spec.loader is not None
    fmt = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fmt)
    res = fmt.make_result()
    bad = dataclasses.replace(res, energy_balance=with_col)
    with pytest.raises(results.ResultFormatError, match="require result schema 1.2"):
        results.save(bad, tmp_path / "ion-nuclear-bundle")
    assert not (tmp_path / "ion-nuclear-bundle").exists()
    results.save(res, tmp_path / "plain-bundle")  # control: a plain result still saves
