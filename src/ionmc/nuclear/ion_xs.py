"""Ion-nucleus reaction cross sections for the nuclear-ion builder (decision 0047; V3-009 step S2a).

Numpy only, no data files. Constants carry their source in a comment; nothing is taken from memory.

Decision 0047 section 2 and section 6 fix the model, amendment A-1 the branch and role rule:

* ``sigma_R = pi r0^2 (A_P^1/3 + A_T^1/3 + dE)^2 (1 - R_c B/E_cm) X_m``, ``r0 = 1.1 fm``
  (TP-3621 eq.(3); TP-1999 eq.(3)), ``B = 1.44 Z_P Z_T / R`` (eq.4), ``R = r_P + r_T +
  1.2 (A_P^1/3 + A_T^1/3)/E_cm^1/3`` (eq.5), ``r_i = 1.29 r_rms,i`` (eq.6), ``dE`` eq.(7)-(9),
  ``C_E = D [1 - exp(-E/T1)] - 0.292 exp(-E/792) cos(0.229 E^0.453)`` (eq.9).
* The LIGHTER collision partner takes the "projectile" role of the TP rules (A-1; ENG, the TPs do
  not state the inverse-kinematics convention); ties in A are broken by Z, so that
  ``f(P, T) == f(T, P)`` bitwise. The energy argument ``e_per_u`` is the kinetic energy per nucleon
  of the lighter partner in its projectile role; the c.m. energy ``E_cm`` is the relativistic
  kinetic energy in the c.m. of that pair (the ``tripathi.py`` convention, written in the
  cancellation-free form ``2 m_T T_P / (sqrt(s) + m_P + m_T)``). For a heavy beam on hydrogen this
  takes the energy label from the beam, a velocity mismatch of < 1 % (m/A of the nuclei), ENG.
* Branch (A-1): lighter partner p -> TP-1999 p + X rule (eq.10: ``T1 = 23``, ``D = 1.85 + 0.16/(1 +
  exp((500 - E)/200))``, R_c Table 2); d, t, 3He, 4He -> TP-1999 light branch (eqs.11-13, Tables 1
  and 2, ``X_m`` as printed); otherwise the universal TP-3621 branch (``T1 = 40``, ``D = 1.75
  (rho_P + rho_T)/(2 rho_C)`` eq.10, no R_c, no X_m; Li as lighter partner: D/3). The TP-3621 proton
  rule ``D = 2.05`` (with the x27 p+alpha and x3.5 p+C barrier factors) is the SUPERSEDED
  alternative (decision 0047 amendment A-1 and Codex REVIEW-7d2bba30) and is not used. TP-1999
  prints ``T1 = 18(23)`` for n(p) + X; 23 is the proton value.
* ENG guard: the barrier factor ``(1 - R_c B/E_cm)`` is clamped at 0 (below the barrier the printed
  product of two negative factors would be positive); the result is clamped at >= 0. ``R_c = 1``
  where Table 2 has no entry and Table 1 setting 40/75 elsewhere (the TPs are silent).
* Triton: TP-1999 has no triton rule; sigma_R = max(d rule, 3He rule) elementwise (0047 section 6).
* Charge radii (P-RAD, ENG): IAEA NDS table (Angeli and Marinova 2013 + updates, sha256
  683d028dae93235376ddf7a345f736561ee7c0dba070091912c034bdf740eee6) for A >= 3, CODATA 2018 for p
  and d; 11C, 13N and 15O have no measured radius and take the isobar-neighbour value of 12C, 14N,
  16O, a declared approximation.  P-RAD rule (ENG, 2026-11-30): measured radii from the IAEA NDS
  table; unmeasured bound nuclides take the nearest measured isotope of the same element, ties to
  the heavier (``nearest_measured``; preliminary CSV values are not used): 11C -> 12C, 13N -> 14N,
  15O -> 16O, 12B and 13B -> 11B, 10C -> 12C, 12N -> 14N, 14O -> 16O, 12Be -> 11Be, 13O -> 16O.
* The omitted-interaction estimate for Z = 1 secondaries uses ``kappa_z1 = 1.3`` as a recorded
  envelope constant (not multiplied in here; 0047 section 6): ``M_p_estimate``, ``M_d_estimate``,
  ``M_t_estimate``, ``M_estimate``.

Not a clinical claim.
"""

from __future__ import annotations

import math
from typing import Final, Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ionmc.physics.projectiles import PROJECTILES
from ionmc.physics.tripathi import M_E_MEV, U_MEV

# (value, uncertainty) [fm]: IAEA charge_radii.csv (sha256 683d02...), radius_val and radius_unc,
# as read in S2 (s2-charge-radii.md); proton and deuteron CODATA 2018 (NIST allascii_2018).
R_RMS_FM: Final[dict[tuple[int, int], tuple[float, float]]] = {
    (1, 1): (0.8414, 0.0019),
    (1, 2): (2.12799, 0.00074),
    (1, 3): (1.7591, 0.0363),
    (2, 3): (1.9661, 0.0030),
    (2, 4): (1.6755, 0.0028),
    (3, 6): (2.5890, 0.0390),
    (3, 7): (2.4440, 0.0420),
    (3, 8): (2.3390, 0.0440),
    (3, 9): (2.2450, 0.0460),
    (4, 7): (2.6460, 0.0160),
    (4, 9): (2.5190, 0.0120),
    (4, 10): (2.3550, 0.0170),
    (4, 11): (2.4630, 0.0150),
    (5, 10): (2.4277, 0.0499),
    (5, 11): (2.4060, 0.0294),
    (6, 12): (2.4702, 0.0022),
    (6, 13): (2.4614, 0.0034),
    (6, 14): (2.5025, 0.0087),
    (7, 14): (2.5582, 0.0070),
    (7, 15): (2.6058, 0.0080),
    (8, 16): (2.6991, 0.0052),
    (15, 31): (3.1889, 0.0019),
    (20, 40): (3.4776, 0.0019),
}
# P-RAD rule (ENG, 2026-11-30): measured radii from the IAEA NDS table; unmeasured bound nuclides
# take the nearest measured isotope of the same element (ties -> the heavier); preliminary CSV
# values are not used.  See ``nearest_measured``.

KAPPA_Z1: Final = 1.3  # decision 0047 section 6 envelope factor; recorded, NOT multiplied in

# Fragment kinematics constants (decision 0047 section 5; consumed by the sampler, S3).
SIGMA0_MEV_C: Final = (
    94.6  # inverse-variance Goldhaber fit of the FRAGM 12C widths, arXiv:2501.14354 Table 1
)
SIGMA0_UNC_MEV_C: Final = 2.2
SIGMA_D_MEV_C: Final = 200.0  # Van Bibber PRL 43 (1979) 840 as quoted by arXiv:nucl-ex/0702050
PARALLEL_SHIFT_MEV_C: Final = 0.0

R0_FM: Final = 1.1  # TP-3621 eq.(3)
HARD_SPHERE_FACTOR: Final = 1.29  # TP-3621 eq.(6)
FM2_TO_MB: Final = 10.0  # 1 fm^2 = 10 mb
# TP-1999 Table 1 (alpha + X: T1, G) keyed by the heavier partner's Z; alpha + alpha 40, 300.
_ALPHA_TABLE1: Final = {4: (25.0, 300.0), 7: (40.0, 500.0), 13: (25.0, 300.0), 26: (40.0, 300.0)}
_ALPHA_GENERAL: Final = (40.0, 75.0)  # Table 1 "general setting"

Species = Literal["proton", "deuteron", "triton"]


def nearest_measured(z: int, a: int) -> tuple[int, int]:
    """The nuclide whose radius (z, a) uses: itself if measured, else the nearest measured isotope
    of the same element (ties to the heavier; P-RAD rule). KeyError if the element has no entry."""
    if (z, a) in R_RMS_FM:
        return (z, a)
    cand = [k for k in R_RMS_FM if k[0] == z]
    if not cand:
        raise KeyError(f"no rms charge radius for nuclide Z={z}, A={a}")
    return min(cand, key=lambda k: (abs(k[1] - a), -k[1]))


def is_substituted(z: int, a: int) -> bool:
    """True when (z, a) has no measured radius and takes the nearest measured isotope's."""
    return (z, a) not in R_RMS_FM


def r_rms(z: int, a: int) -> float:
    """rms charge radius [fm] of (z, a), P-RAD rule applied (``nearest_measured``)."""
    return R_RMS_FM[nearest_measured(z, a)][0]


def hard_sphere_radius(z: int, a: int) -> float:
    """Equivalent hard-sphere radius ``r = 1.29 r_rms`` [fm] (TP-3621 eq.6)."""
    return HARD_SPHERE_FACTOR * r_rms(z, a)


def nuclear_mass_mev(z: int, a: int) -> float:
    """Nuclear mass [MeV/c2]: the registered projectile mass where one exists, else
    ``A u - Z m_e`` (the ``tripathi.py`` convention; the c.m. energy depends on it only weakly)."""
    for proj in PROJECTILES.values():
        if (proj.z, proj.a) == (z, a):
            return proj.mass_mev
    return a * U_MEV - z * M_E_MEV


def _density(z: int, a: int) -> float:
    return a / (4.0 / 3.0 * math.pi * hard_sphere_radius(z, a) ** 3)


def _r_c(zl: int, al: int, zh: int, ah: int) -> float:
    """TP-1999 Table 2 Coulomb-barrier multiplier of the (light, heavy) pair; 1 where no entry."""
    light, heavy = (zl, al), (zh, ah)
    if light == (1, 1):
        if heavy == (1, 2):
            return 13.5  # p + d
        if heavy == (2, 3):
            return 21.0  # p + 3He
        if heavy == (2, 4):
            return 27.0  # p + 4He
        if zh == 3:
            return 2.2  # p + Li
    if light == (1, 2):
        if heavy == (1, 2):
            return 13.5  # d + d
        if heavy == (2, 4):
            return 13.5  # d + 4He
        if zh == 6:
            return 6.0  # d + C
    return 1.0


def _sigma_fm2(
    e: NDArray[np.float64],
    zl: int,
    al: int,
    zh: int,
    ah: int,
    ml: float,
    mh: float,
    rule: str,
) -> NDArray[np.float64]:
    """TP form in fm^2 with partner L (light) in the projectile role; ``rule`` selects D, T1."""
    t_l = e * al
    s_mand = ml * ml + mh * mh + 2.0 * (t_l + ml) * mh
    e_cm = 2.0 * mh * t_l / (np.sqrt(s_mand) + ml + mh)
    e_cm13 = np.cbrt(e_cm)
    al13, ah13 = float(al) ** (1.0 / 3.0), float(ah) ** (1.0 / 3.0)
    s = al13 * ah13 / (al13 + ah13)
    if rule == "p":  # TP-1999 eq.(10), proton value T1 = 23
        t1 = 23.0
        d: NDArray[np.float64] | float = 1.85 + 0.16 / (1.0 + np.exp((500.0 - e) / 200.0))
    elif rule == "d":  # TP-1999 eq.(11)
        t1 = 23.0
        d = 1.65 + 0.1 / (1.0 + np.exp((500.0 - e) / 200.0))
    elif rule == "he3":  # TP-1999 eq.(12)
        t1, d = 40.0, 1.55
    elif rule == "he4":  # TP-1999 eq.(13) with Table 1
        if (zh, ah) == (2, 4):
            t1, g = 40.0, 300.0
        else:
            t1, g = _ALPHA_TABLE1.get(zh, _ALPHA_GENERAL)
        d = 2.77 - 8.0e-3 * ah + 1.8e-5 * ah * ah - 0.8 / (1.0 + np.exp((250.0 - e) / g))
    else:  # universal TP-3621: T1 = 40, D = 1.75 (rho_P + rho_T)/(2 rho_C) eq.(10)
        t1 = 40.0
        d = 1.75 * (_density(zl, al) + _density(zh, ah)) / (2.0 * _density(6, 12))
        if zl == 3:
            d = d / 3.0  # Li projectiles: reduced D/3 (TP-3621 p.2)
    c_e = d * (1.0 - np.exp(-e / t1)) - 0.292 * np.exp(-e / 792.0) * np.cos(0.229 * e**0.453)
    de = 1.85 * s + 0.16 * s / e_cm13 - c_e + 0.91 * (ah - 2 * zh) * zl / (ah * al)
    if rule == "universal":
        x_m: NDArray[np.float64] | float = 1.0
    else:  # TP-1999 eqs.(14)-(16), as printed
        x1 = 2.83 - 3.1e-2 * ah + 1.7e-4 * ah * ah
        s_l = 1.2 + 1.6 * (1.0 - np.exp(-e / 15.0))
        x_m = 1.0 - x1 * np.exp(-e / (x1 * s_l))
    big_r = hard_sphere_radius(zl, al) + hard_sphere_radius(zh, ah) + 1.2 * (al13 + ah13) / e_cm13
    barrier = 1.44 * zl * zh / big_r
    factor = np.maximum(1.0 - _r_c(zl, al, zh, ah) * barrier / e_cm, 0.0)
    xr = R0_FM * (al13 + ah13 + de)
    return np.asarray(np.pi * xr * xr * factor * x_m, dtype=np.float64)


_RULE_OF = {(1, 1): "p", (1, 2): "d", (1, 3): "t", (2, 3): "he3", (2, 4): "he4"}


def sigma_r_tripathi(
    e_per_u: ArrayLike,
    zp: int,
    ap: int,
    zt: int,
    at: int,
    *,
    m_p_mev: float,
    m_t_mev: float,
) -> NDArray[np.float64]:
    """Reaction cross section [mb] of ``(zp, ap)`` on ``(zt, at)`` at ``e_per_u`` [MeV/u].

    Module docstring: the lighter partner (by A, then Z) takes the projectile role, so the result
    is bitwise symmetric under exchange of the two partners. ``m_p_mev`` and ``m_t_mev`` are the
    nuclear masses [MeV/c2] of the two partners as given. Raises ``ValueError`` for non-positive
    energies and ``KeyError`` for a nuclide without radius.
    """
    e = np.asarray(e_per_u, dtype=np.float64)
    if np.any(e <= 0.0):
        raise ValueError("energies must be positive")
    if (at, zt) < (ap, zp):  # lighter partner in the projectile role (A-1)
        zp, ap, zt, at, m_p_mev, m_t_mev = zt, at, zp, ap, m_t_mev, m_p_mev
    rule = _RULE_OF.get((zp, ap), "universal")
    if rule == "t":  # TP-1999 has no triton rule: max(d rule, 3He rule), 0047 section 6
        sig = np.maximum(
            _sigma_fm2(e, zp, ap, zt, at, m_p_mev, m_t_mev, "d"),
            _sigma_fm2(e, zp, ap, zt, at, m_p_mev, m_t_mev, "he3"),
        )
    else:
        sig = _sigma_fm2(e, zp, ap, zt, at, m_p_mev, m_t_mev, rule)
    return np.asarray(np.maximum(sig * FM2_TO_MB, 0.0), dtype=np.float64)


def sigma_r_z1_estimate(
    species: Species, e_per_u: ArrayLike, zt: int, at: int
) -> NDArray[np.float64]:
    """Estimate sigma_R [mb] of an EM-only Z = 1 secondary (``proton``, ``deuteron``, ``triton``)
    on element nuclide (zt, at) for the omitted-interaction estimate (decision 0047 section 6).

    Proton: TP-1999 p + X rule (eq.10, A-1); deuteron: eq.(11) rule; triton: max(d rule, 3He rule).
    ``KAPPA_Z1`` is NOT applied here. Masses: ``nuclear_mass_mev``.
    """
    za = {"proton": (1, 1), "deuteron": (1, 2), "triton": (1, 3)}.get(species)
    if za is None:
        raise ValueError(f"species must be proton, deuteron or triton, got {species!r}")
    return sigma_r_tripathi(
        e_per_u, *za, zt, at, m_p_mev=nuclear_mass_mev(*za), m_t_mev=nuclear_mass_mev(zt, at)
    )
