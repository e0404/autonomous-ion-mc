"""V3-009 S2a: ion-nucleus sigma_R (decision 0047, rows QUAL-1 and the A-1 role rule).

``ref_sigma`` below is a TEST-LOCAL transcription of the Tripathi formulas from the source table
of the S1 notes (TP-3621 eqs.(3)-(11), TP-1999 eqs.(3)-(16), Tables 1-2), written without
importing ``ion_xs``. No data needed. Not a clinical claim.
"""

from __future__ import annotations

import math
import os
from pathlib import Path

import numpy as np
import pytest

from ionmc.nuclear import ion_xs
from ionmc.physics.projectiles import PROJECTILES

U, ME = 931.49410242, 0.51099895
# Test-local copy of the radii (fm) as printed in the IAEA CSV / CODATA 2018 (s2-charge-radii.md).
RAD = {
    (1, 1): 0.8414, (1, 2): 2.12799, (1, 3): 1.7591, (2, 3): 1.9661, (2, 4): 1.6755,
    (3, 6): 2.5890, (3, 7): 2.4440, (4, 7): 2.6460, (4, 9): 2.5190, (4, 10): 2.3550,
    (5, 10): 2.4277, (5, 11): 2.4060, (6, 12): 2.4702, (6, 13): 2.4614, (7, 14): 2.5582,
    (7, 15): 2.6058, (8, 16): 2.6991, (3, 8): 2.3390, (3, 9): 2.2450, (4, 11): 2.4630,
    (6, 14): 2.5025, (15, 31): 3.1889, (20, 40): 3.4776,
}  # fmt: skip
SUBS = {  # P-RAD rule (ENG, 2026-11-30): nearest measured isotope, ties to the heavier
    (6, 11): (6, 12), (7, 13): (7, 14), (8, 15): (8, 16), (5, 12): (5, 11), (5, 13): (5, 11),
    (6, 10): (6, 12), (7, 12): (7, 14), (8, 14): (8, 16), (4, 12): (4, 11), (8, 13): (8, 16),
}  # fmt: skip
NAMES = {(1, 1): "proton", (1, 2): "deuteron", (1, 3): "triton", (2, 3): "helium3",
         (2, 4): "alpha", (6, 12): "carbon12", (8, 16): "oxygen16"}  # fmt: skip


# AME2020 nuclear masses [MeV/c2] = atomic mass u - Z m_e, from the cached mass_1.mas20.txt
# (sha256 e8599c6d...); typed as literals (not computed here) for the non-registry QUAL-1 nuclides.
AME_NUCLEAR_MASS = {(3, 7): 6533.832824721655, (5, 11): 10252.547839121038}


def mass(z: int, a: int) -> float:
    if (z, a) in AME_NUCLEAR_MASS:
        return AME_NUCLEAR_MASS[z, a]
    if (z, a) in NAMES:
        return PROJECTILES[NAMES[(z, a)]].mass_mev
    return a * U - z * ME


def ref_sigma(e: float, zl: int, al: int, zh: int, ah: int) -> float:
    """sigma_R [mb], light partner L as projectile at e MeV/u, one scalar energy."""

    def sig(rule: str) -> float:
        ml, mh = mass(zl, al), mass(zh, ah)
        tl = e * al
        s = ml**2 + mh**2 + 2 * (tl + ml) * mh
        ecm = math.sqrt(s) - ml - mh
        rl, rh = 1.29 * RAD[(zl, al)], 1.29 * RAD[(zh, ah)]
        ss = al ** (1 / 3) * ah ** (1 / 3) / (al ** (1 / 3) + ah ** (1 / 3))
        useXm = True
        if rule == "p":
            t1, d = 23.0, 1.85 + 0.16 / (1 + math.exp((500 - e) / 200))
        elif rule == "d":
            t1, d = 23.0, 1.65 + 0.1 / (1 + math.exp((500 - e) / 200))
        elif rule == "he3":
            t1, d = 40.0, 1.55
        elif rule == "he4":
            t1, g = {(2, 4): (40, 300), (4, 7): (25, 300), (4, 9): (25, 300), (4, 10): (25, 300),
                     (7, 14): (40, 500), (7, 15): (40, 500), (13, 27): (25, 300),
                     (26, 56): (40, 300)}.get((zh, ah), (40, 75))  # fmt: skip
            d = 2.77 - 8.0e-3 * ah + 1.8e-5 * ah**2 - 0.8 / (1 + math.exp((250 - e) / g))
        else:
            useXm, t1 = False, 40.0
            rho = lambda z, a: a / (4 / 3 * math.pi * (1.29 * RAD[(z, a)]) ** 3)  # noqa: E731
            d = 1.75 * (rho(zl, al) + rho(zh, ah)) / (2 * rho(6, 12))
            if zl == 3:
                d /= 3
        ce = d * (1 - math.exp(-e / t1)) - 0.292 * math.exp(-e / 792) * math.cos(0.229 * e**0.453)
        de = (1.85 * ss + 0.16 * ss / ecm ** (1 / 3) - ce
              + 0.91 * (ah - 2 * zh) * zl / (ah * al))  # fmt: skip
        rc = 1.0
        if (zl, al) == (1, 1):
            rc = {(1, 2): 13.5, (2, 3): 21.0, (2, 4): 27.0}.get((zh, ah), 2.2 if zh == 3 else 1.0)
        elif (zl, al) == (1, 2):
            rc = 13.5 if (zh, ah) in ((1, 2), (2, 4)) else (6.0 if zh == 6 else 1.0)
        big_r = rl + rh + 1.2 * (al ** (1 / 3) + ah ** (1 / 3)) / ecm ** (1 / 3)
        b = 1.44 * zl * zh / big_r
        fac = max(1 - rc * b / ecm, 0.0)
        xm = 1.0
        if useXm:
            x1 = 2.83 - 3.1e-2 * ah + 1.7e-4 * ah**2
            sl = 1.2 + 1.6 * (1 - math.exp(-e / 15))
            xm = 1 - x1 * math.exp(-e / (x1 * sl))
        return math.pi * 1.1**2 * (al ** (1 / 3) + ah ** (1 / 3) + de) ** 2 * fac * xm * 10.0

    rule = {(1, 1): "p", (1, 2): "d", (2, 3): "he3", (2, 4): "he4"}.get((zl, al))
    if (zl, al) == (1, 3):
        return max(0.0, sig("d"), sig("he3"))
    return max(0.0, sig(rule or "univ"))


H, C, OX, CA = (1, 1), (6, 12), (8, 16), (20, 40)
BEAMS = {"12C": (6, 12), "16O": (8, 16), "4He": (2, 4), "3He": (2, 3), "p": (1, 1),
         "d": (1, 2), "t": (1, 3), "7Li": (3, 7), "11B": (5, 11)}  # fmt: skip
# The 26 points of S0 fix 2 (design section 2) plus four A-1 role points (12C+H 300 replaces the
# duplicate 12C+H 400 of the list; the plan names 30 points, S2a list: see the report).
POINTS = (
    [("12C", t, e) for t in (H, C, OX) for e in (100, 200, 400)]
    + [("16O", t, e) for t in (H, OX) for e in (200, 400)]
    + [("4He", t, e) for t in (H, OX) for e in (100, 200)]
    + [("3He", OX, 150)]
    + [("p", t, 100) for t in (H, OX, CA)] + [("p", OX, 10)]
    + [(b, t, 100) for b in ("d", "t") for t in (H, OX)]
    + [("12C", H, 300), ("16O", H, 300), ("7Li", H, 200), ("11B", H, 200)]
)  # fmt: skip


def call(e: float, p: tuple[int, int], t: tuple[int, int]) -> float:
    r = ion_xs.sigma_r_tripathi(e, *p, *t, m_p_mev=mass(*p), m_t_mev=mass(*t))
    return float(r)


def test_qual1_point_count_and_agreement() -> None:
    assert len(POINTS) == 30
    worst = 0.0
    for name, tgt, e in POINTS:
        p = BEAMS[name]
        (zl, al), (zh, ah) = sorted((p, tgt), key=lambda n: (n[1], n[0]))
        want = ref_sigma(e, zl, al, zh, ah)
        got = call(e, p, tgt)
        assert want > 0.0
        worst = max(worst, abs(got - want) / want)
        # the Z = 1 estimate agrees with the same function for p, d, t
        if name in ("p", "d", "t"):
            sp = {"p": "proton", "d": "deuteron", "t": "triton"}[name]
            est = float(ion_xs.sigma_r_z1_estimate(sp, e, *tgt))
            assert abs(est - want) / want <= 1e-10
    assert worst <= 1e-10


def test_estimate_rules_are_the_stated_ones() -> None:
    # p + OX (TP-1999 eq.10) and d + OX (eq.11) differ; t = max(d rule, 3He rule) >= d rule
    p = float(ion_xs.sigma_r_z1_estimate("proton", 100.0, 8, 16))
    d = float(ion_xs.sigma_r_z1_estimate("deuteron", 100.0, 8, 16))
    t = float(ion_xs.sigma_r_z1_estimate("triton", 100.0, 8, 16))
    assert p != d and t >= 0.0
    assert ion_xs.KAPPA_Z1 == 1.3
    with pytest.raises(ValueError):
        ion_xs.sigma_r_z1_estimate("alpha", 100.0, 8, 16)  # type: ignore[arg-type]


def test_exchange_symmetry_is_bitwise_for_every_pair() -> None:
    nuc = sorted(set(ion_xs.R_RMS_FM) | set(SUBS))
    e = np.exp(np.linspace(math.log(5.0), math.log(500.0), 17))
    for p in nuc:
        for t in nuc:
            a = ion_xs.sigma_r_tripathi(e, *p, *t, m_p_mev=mass(*p), m_t_mev=mass(*t))
            b = ion_xs.sigma_r_tripathi(e, *t, *p, m_p_mev=mass(*t), m_t_mev=mass(*p))
            assert a.view(np.uint64).tolist() == b.view(np.uint64).tolist(), (p, t)
            assert np.all(np.isfinite(a)) and np.all(a >= 0.0)


def test_nonpositive_energy_and_missing_radius_fail() -> None:
    with pytest.raises(ValueError):
        call(0.0, (6, 12), H)
    with pytest.raises(KeyError):
        ion_xs.hard_sphere_radius(9, 19)


ELEMENTS = [(1, 1), (6, 12), (7, 14), (8, 16), (15, 31), (20, 40)]


def test_z1_estimate_finite_nonnegative_on_nodes_and_between() -> None:
    nodes = np.exp(np.linspace(0.0, math.log(500.0), 160))
    mids = np.concatenate([nodes[:-1] + f * (nodes[1:] - nodes[:-1]) for f in (0.25, 0.5, 0.75)])
    for sp in ("proton", "deuteron", "triton"):
        for z, a in ELEMENTS:
            for grid in (nodes, mids):
                s = ion_xs.sigma_r_z1_estimate(sp, grid, z, a)  # type: ignore[arg-type]
                assert s.shape == grid.shape and np.all(np.isfinite(s)) and np.all(s >= 0.0)


def test_ion_on_hydrogen_finite_nonnegative_and_continuous() -> None:
    e = np.exp(np.linspace(math.log(10.0), math.log(500.0), 200))
    for z, a in sorted(set(ion_xs.R_RMS_FM) | set(SUBS)):
        if z < 2:
            continue
        s = ion_xs.sigma_r_tripathi(e, z, a, 1, 1, m_p_mev=mass(z, a), m_t_mev=mass(1, 1))
        assert np.all(np.isfinite(s)) and np.all(s >= 0.0)
        # 3He, 4He: the TP-1999 Table 2 barrier factors (p+3He 21, p+4He 27) put the threshold at
        # ~17-22 MeV/u; continuity is asserted above 50 MeV/u there (reported to the lead).
        sel = slice(None) if z >= 3 else e[:-1] >= 50.0
        assert np.all(s[:-1][sel] > 0.0), (z, a)
        assert np.max(np.abs(s[1:][sel] / s[:-1][sel] - 1.0)) <= 0.05, (z, a)


def test_r_rms_table() -> None:
    assert ion_xs.r_rms(1, 1) == 0.8414 and ion_xs.R_RMS_FM[(1, 1)][1] == 0.0019
    assert ion_xs.R_RMS_FM[(1, 2)] == (2.12799, 0.00074)
    for key, val in RAD.items():
        assert ion_xs.R_RMS_FM[key][0] == val
    assert set(ion_xs.R_RMS_FM) == set(RAD)
    for src, dst in SUBS.items():
        assert ion_xs.is_substituted(*src) and ion_xs.nearest_measured(*src) == dst
        assert ion_xs.r_rms(*src) == ion_xs.r_rms(*dst)
    assert ion_xs.nearest_measured(6, 12) == (6, 12) and not ion_xs.is_substituted(6, 12)
    assert ion_xs.nearest_measured(4, 8) == (4, 9)  # tie 7Be / 9Be -> the heavier
    with pytest.raises(KeyError):
        ion_xs.r_rms(9, 19)
    assert ion_xs.R_RMS_FM[(3, 8)] == (2.3390, 0.0440) and ion_xs.R_RMS_FM[(6, 14)][1] == 0.0087
    assert ion_xs.hard_sphere_radius(6, 12) == 1.29 * 2.4702
    assert (ion_xs.SIGMA0_MEV_C, ion_xs.SIGMA0_UNC_MEV_C) == (94.6, 2.2)
    assert ion_xs.SIGMA_D_MEV_C == 200.0 and ion_xs.PARALLEL_SHIFT_MEV_C == 0.0


def test_report_lambda_water(capsys: pytest.CaptureFixture[str]) -> None:
    n_h2o = 3.3428e22  # cm^-3, liquid water at 1 g/cm3 (ENG value used)
    for name, e, note in (("12C", 200.0, 20.2), ("16O", 400.0, 17.3)):
        p = BEAMS[name]
        sh, so = (call(e, p, t) * 1e-27 for t in (H, OX))  # mb -> cm^2
        lam = 1.0 / (n_h2o * (2.0 * sh + so))
        with capsys.disabled():
            print(f"\nlambda_water {name} {e} MeV/u: {lam:.2f} cm (research note {note} cm)")
        assert math.isfinite(lam)


def test_iaea_csv_matches_transcribed_radii() -> None:
    path = (
        Path(os.environ.get("IONMC_CACHE_DIR", ".ionmc-cache/ionmc-data")).parent
        / "reference"
        / "683d028dae93235376ddf7a345f736561ee7c0dba070091912c034bdf740eee6"
    )
    if not (os.environ.get("IONMC_REQUIRE_DATA") and path.exists()):
        pytest.skip("IAEA charge-radii CSV not in the cache")
    rows = {}
    for line in path.read_text().splitlines()[1:]:
        f = line.split(",")
        if len(f) >= 6 and f[4]:
            rows[(int(f[0]), int(f[3]))] = (float(f[4]), float(f[5]))
    for key, (val, unc) in ion_xs.R_RMS_FM.items():
        if key[0] == 1 and key[1] <= 2:
            continue  # CODATA 2018, not the CSV
        assert rows[key] == (val, unc), key
