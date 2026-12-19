"""Exclusive ion nuclear event with exact Z and A conservation (decision 0047 sec. 4-5, A-3, A-6).

One interaction of a projectile ``(Z_P, A_P)`` on a target nuclide ``(Z_T, A_T)``:

1. channel and partition: ``NuclearIonTable.sample_event_channel`` (one node, rate-weighted);
2. products: the heavy fragment ``(Z_F, A_F)`` (absent for full disintegration, ``(0, 0)``) and the
   removed pieces n, p, d, t, 3He, alpha in that order; momenta are drawn in the PROJECTILE rest
   frame (z along the beam).  Fragment: Goldhaber parallel width ``sigma0 sqrt(A_F (A_P - A_F) /
   (A_P - 1))``, transverse width ``sigma_perp^2 = sigma_par^2 + sigma_D^2 A_F (A_F - 1) / (A_P
   (A_P - 1))`` (Van Bibber two-component form, ``docs/research/nuclear-physics.md:129``); light
   piece of mass number ``a``: isotropic, each component with the Goldhaber width of ``a`` (ENG).
   No shift is drawn: the closure of amendment A-3 determines it;
3. closure (A-6 on the A-3 refined closed form): the spectator fragment keeps its drawn
   projectile-frame momentum.  ONE common boost of the LIGHT-PIECE system along z, with rapidity
   ``y``, makes the target residual exactly on-shell at its ground mass.  With
   ``Q = P_in - P_fragment = (Q0, Qx, Qy, Qz)`` (no fragment: ``Q = P_in``, ``P_T = (E_T, 0, 0,
   -p_T)``, ``E_in = m_P + E_T``) and the light system ``(E_0, p_perp, p_par0)``, ``M_perp^2 =
   E_0^2 - p_par0^2``, ``M_prod^2 = M_perp^2 - p_perp^2``::

       g(y) = Q0 E(y) - Qz p_par(y) = K = (Q^2 + M_prod^2 - M_T^2) / 2 + Q_perp . p_perp,
       g(y) = A cosh y + B sinh y = g_min cosh(y - y*),  g_min = sqrt(Q0^2 - Qz^2) M_perp,
       A = Q0 E_0 - Qz p_par0,  B = Q0 p_par0 - Qz E_0,  tanh y* = -B / A.

   For the fragment-free case this is the A-3 equation (``Q0 = E_in``, ``Qz = -p_T``).  Feasible
   iff ``K >= g_min`` (and ``Q0^2 > Qz^2``); roots ``y* +- arccosh(K / g_min)``; the root of smaller
   ``|y|`` is chosen (tie: negative y).  Infeasible -> redraw the momenta (``redraw_max`` redraws,
   i.e. ``redraw_max + 1`` draws).  After the last failed draw (amendment A-7(ii)) ALL projectile-
   frame momenta of that draw are scaled by the largest feasible ``lambda in [0, 1)`` (fixed
   ``LAMBDA_BISECTION_ITERATIONS`` bisection steps on [0, 1], no random number consumed); the
   build-time exclusion of ``ion_build`` makes ``lambda = 0`` feasible for every drawn channel, so
   ``partition_failure`` can only occur for a table without that exclusion.  The closed form is
   checked per event (``|g(y) - K| <= 1e-12 K``);
4. the residual ``P_res = Q - P_light(y)`` (projectile frame, then boosted to the lab) is the
   recoiling target nuclide: ``E*_res = 0``, ``T_res = E_res - M_T`` (deposited locally),
   ``Q = sum m_i - m_P`` (``nuclear_binding``).  ``T = sum T_i + T_res + Q`` up to rounding.
   The fragment's closure shift is zero by construction; the light-piece shift is reported.

Uniforms are requested as ``uni(attempt, slot)``: attempt 0 slots 0..2 are ``(u_node, u_channel,
u_partition)``; attempt ``a`` in ``1..redraw_max+1`` slots ``4 j .. 4 j + 3`` belong to product
``j`` (two Box-Muller pairs, three normals used).  The function is pure (no tallies).  Not a
clinical claim.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np
from numpy.typing import NDArray

from ionmc.data.ame import U_MEV
from ionmc.errors import UnsupportedCombinationError
from ionmc.nuclear import ion_partition as ipart
from ionmc.nuclear.ion_tables import NuclearIonTable
from ionmc.species import REGISTRY

NEUTRON_MASS_MEV = U_MEV + 8.07131713
"""Neutron mass [MeV/c2]: ``u`` + the AME2020 neutron mass excess 8071.31713 keV."""
PIECES: tuple[tuple[int, int], ...] = ((0, 1), (1, 1), (1, 2), (1, 3), (2, 3), (2, 4))
"""(Z, A) of the partition pieces in the order of the counts ``(n, p, d, t, 3He, alpha)``."""
CLOSURE_TOL = 1.0e-12
LAMBDA_BISECTION_ITERATIONS = 40
"""Fixed iteration count of the runtime lambda bisection (decision 0047 A-7(ii), frozen)."""
SPECIES_NEUTRON = -1
SPECIES_UNREGISTERED = -2
_SPECIES_ID: dict[tuple[int, int], int] = {}
_REG_MASS: dict[tuple[int, int], float] = {}
for _s in REGISTRY:
    if _s.projectile is not None:
        _SPECIES_ID[_s.projectile.z, _s.projectile.a] = _s.id
        _REG_MASS[_s.projectile.z, _s.projectile.a] = _s.projectile.mass_mev


def registry_mass_mev(z: int, a: int) -> float:
    """Nuclear mass of the neutron or a registered ion (``UnsupportedCombinationError`` else)."""
    if (z, a) == (0, 1):
        return NEUTRON_MASS_MEV
    try:
        return _REG_MASS[z, a]
    except KeyError:
        raise UnsupportedCombinationError(f"no registered mass for nuclide ({z},{a})") from None


def closure_terms(
    q: tuple[float, float, float, float],
    e0: float,
    px: float,
    py: float,
    pz0: float,
    m_t: float,
) -> tuple[float, float, float, float, bool]:
    """Closure terms ``(K, g_min, A, B, feasible)`` of the A-6 light-piece closure.

    ``q = (Q0, Qx, Qy, Qz)`` is ``P_in - P_fragment`` (projectile frame) and ``(E_0, px, py,
    pz0)`` the four-momentum of the light-piece system before the boost.  The single function
    used by the event sampler, by the runtime lambda bisection and by the build-time exclusion of
    ``ion_build`` (decision 0047 A-7(ii))."""
    q0, qx, qy, qz = q
    q_long2 = q0 * q0 - qz * qz
    m_perp2 = e0 * e0 - pz0 * pz0
    m_prod2 = m_perp2 - px * px - py * py
    q2 = q_long2 - qx * qx - qy * qy
    k_val = 0.5 * (q2 + m_prod2 - m_t * m_t) + qx * px + qy * py
    a_c, b_c = q0 * e0 - qz * pz0, q0 * pz0 - qz * e0
    g_min = math.sqrt(max(q_long2 * m_perp2, 0.0))
    return k_val, g_min, a_c, b_c, bool(q_long2 > 0.0 and a_c > 0.0 and k_val >= g_min)


def largest_feasible_lambda(feasible: Callable[[float], bool]) -> float:
    """Largest feasible momentum scale in ``[0, 1)`` by ``LAMBDA_BISECTION_ITERATIONS`` bisection
    steps on ``[0, 1]`` (``feasible(0)`` is assumed, ``1`` is never returned); deterministic."""
    lo, hi = 0.0, 1.0
    for _ in range(LAMBDA_BISECTION_ITERATIONS):
        mid = 0.5 * (lo + hi)
        if feasible(mid):
            lo = mid
        else:
            hi = mid
    return lo


def zero_momentum_feasible(
    zp: int,
    ap: int,
    target_mass_mev: float,
    za_f: tuple[int, int],
    counts: tuple[int, ...],
    t_lab_mev: float,
    mass_mev: Callable[[int, int], float] = registry_mass_mev,
) -> bool:
    """Is the closure of the channel ``(za_f, counts)`` feasible with ALL projectile-frame momenta
    zero at the lab kinetic energy ``t_lab_mev`` (decision 0047 A-7(ii))?  Uses ``closure_terms``,
    the function of the event sampler (``K >= g_min``)."""
    m_p = mass_mev(zp, ap)
    gam = (m_p + t_lab_mev) / m_p
    bgam = math.sqrt(max(gam * gam - 1.0, 0.0))
    q0, qz = m_p + gam * target_mass_mev, -bgam * target_mass_mev
    if za_f != (0, 0):
        q0 -= mass_mev(za_f[0], za_f[1])  # spectator fragment at rest in the projectile frame
    e0 = math.fsum(
        mass_mev(zk, ak) for (zk, ak), n in zip(PIECES, counts, strict=True) for _ in range(n)
    )
    return closure_terms((q0, 0.0, 0.0, qz), e0, 0.0, 0.0, 0.0, target_mass_mev)[4]


@dataclass(frozen=True)
class IonKinematics:
    """Fragment kinematics constants (decision 0047 section 5), read from the table sidecar."""

    sigma0_mev_c: float
    sigma_d_mev_c: float
    parallel_shift_mev_c: float
    redraw_max: int

    @classmethod
    def from_sidecar(cls, info: Mapping[str, Any]) -> IonKinematics:
        k = info["kinematics"]
        out = cls(
            float(k["sigma0_mev_c"]),
            float(k["sigma_d_mev_c"]),
            float(k["parallel_shift_mev_c"]),
            int(k["redraw_max"]),
        )
        if (out.sigma0_mev_c, out.sigma_d_mev_c, out.parallel_shift_mev_c, out.redraw_max) != (
            94.6, 200.0, 0.0, 16,
        ):  # fmt: skip
            raise ValueError(f"sidecar kinematics differ from the frozen constants: {k}")
        return out


@dataclass(frozen=True)
class TargetNuclide:
    """Target nuclide of an element (decision 0047 section 14) with its nuclear mass."""

    z: int
    a: int
    mass_mev: float


@dataclass(frozen=True, eq=False)
class IonProduct:
    """One product in the lab frame (``species_id`` -1 neutron, -2 unregistered nuclide)."""

    species_id: int
    z: int
    a: int
    mass_mev: float
    t_lab_mev: float
    p_lab: NDArray[np.float64]
    direction: NDArray[np.float64]


@dataclass(frozen=True, eq=False)
class IonEvent:
    """Result of one event; ``status`` is "ok" or "partition_failure" (no products then)."""

    status: str
    za_f: tuple[int, int]
    counts: tuple[int, ...]
    products: tuple[IonProduct, ...]
    p_res: NDArray[np.float64]  # lab (E, px, py, pz)
    p_in: NDArray[np.float64]
    m_res_mev: float
    t_res_mev: float
    e_star_mev: float
    q_mev: float
    n_draws: int
    node: int
    closure_rapidity: float
    closure_rapidity_other: float  # the unchosen root (A-3 refined)
    closure_shift_mev_c: float  # lab dp_par of the light-piece system (post - pre closure)
    closure_shift_other_root_mev_c: float  # same for the unchosen root
    closure_shift_proj_mev_c: float  # same, light-piece system in the PROJECTILE frame
    fragment_shift_proj_mev_c: float  # spectator fragment, projectile frame: zero (A-6)
    n_removed: int
    frag_p_proj: tuple[float, float, float]  # heavy fragment, projectile frame, BEFORE the closure
    lam: float = 1.0  # A-7(ii): momentum scale of the lambda fallback (1.0: the draw was feasible)


def goldhaber_sigma(a_f: int, a_p: int, sigma0: float) -> float:
    """Goldhaber width ``sigma0 sqrt(a_f (a_p - a_f) / (a_p - 1))`` [MeV/c]; 0 for ``a_p == 1``."""
    if a_p <= 1:
        return 0.0
    return sigma0 * math.sqrt(a_f * (a_p - a_f) / (a_p - 1))


def van_bibber_sigma_perp(a_f: int, a_p: int, sigma0: float, sigma_d: float) -> float:
    """Transverse width ``sqrt(sigma_par^2 + sigma_D^2 A_F (A_F - 1) / (A_P (A_P - 1)))``."""
    par = goldhaber_sigma(a_f, a_p, sigma0)
    return math.sqrt(par * par + sigma_d * sigma_d * a_f * (a_f - 1) / (a_p * (a_p - 1)))


def _normals(u: list[float]) -> tuple[float, float, float]:
    r = math.sqrt(-2.0 * math.log(u[0]))
    z3 = math.sqrt(-2.0 * math.log(u[2])) * math.cos(2.0 * math.pi * u[3])
    return r * math.cos(2.0 * math.pi * u[1]), r * math.sin(2.0 * math.pi * u[1]), z3


def _basis(n: tuple[float, float, float]) -> tuple[tuple[float, ...], tuple[float, ...]]:
    sgn = -1.0 if n[2] < 0.0 else 1.0
    a = -1.0 / (sgn + n[2])
    b = n[0] * n[1] * a
    return (
        (1.0 + sgn * n[0] * n[0] * a, sgn * b, -sgn * n[0]),
        (b, sgn + n[1] * n[1] * a, -n[1]),
    )


def sample_ion_event(
    table: NuclearIonTable,
    zp: int,
    ap: int,
    element: str,
    target: TargetNuclide,
    t_lab_mev: float,
    direction: tuple[float, float, float],
    uni: Callable[[int, int], float],
    kin: IonKinematics,
    mass_mev: Callable[[int, int], float] = registry_mass_mev,
    *,
    force_channel: tuple[int, int] | None = None,
    force_partition: tuple[int, ...] | None = None,
) -> IonEvent:
    """One exclusive event of projectile ``(zp, ap)`` with lab kinetic energy ``t_lab_mev`` along
    the unit vector ``direction``.  ``force_channel`` and ``force_partition`` (given together)
    replace the table draw (tests).  Conservation of Z and A is asserted here."""
    if (force_channel is None) != (force_partition is None):
        raise ValueError("force_channel and force_partition are given together")
    if force_channel is None:
        node, za_f, counts = table.sample_event_channel(
            zp, ap, element, t_lab_mev / ap, uni(0, 0), uni(0, 1), uni(0, 2)
        )
    else:
        node, za_f, counts = -1, force_channel, tuple(force_partition or ())
    ipart.check_conservation(zp, ap, za_f[0], za_f[1], counts)  # type: ignore[arg-type]
    m_p, m_t = mass_mev(zp, ap), target.mass_mev
    pieces: list[tuple[int, int]] = []
    if za_f != (0, 0):
        pieces.append(za_f)
    for (zk, ak), n in zip(PIECES, counts, strict=True):
        pieces.extend([(zk, ak)] * n)
    masses = [mass_mev(z, a) for z, a in pieces]
    sig_par: list[float] = []
    sig_perp: list[float] = []
    for j, (_, a) in enumerate(pieces):
        if j == 0 and za_f != (0, 0):
            sig_par.append(goldhaber_sigma(a, ap, kin.sigma0_mev_c))
            sig_perp.append(van_bibber_sigma_perp(a, ap, kin.sigma0_mev_c, kin.sigma_d_mev_c))
        else:
            sig_par.append(goldhaber_sigma(a, ap, kin.sigma0_mev_c))
            sig_perp.append(sig_par[-1])
    q_mev = sum(masses) - m_p  # residual = target nuclide: Q = sum m_i + M_T - m_P - M_T
    gam = (m_p + t_lab_mev) / m_p
    bgam = math.sqrt(max(gam * gam - 1.0, 0.0))
    beta = bgam / gam
    e_t, p_t = gam * m_t, bgam * m_t
    e_in = m_p + e_t
    n_removed = ap - (za_f[1] if za_f != (0, 0) else 0)
    d = (float(direction[0]), float(direction[1]), float(direction[2]))
    e1, e2 = _basis(d)

    def to_lab(en: float, px: float, py: float, pz: float) -> tuple[float, float, float, float]:
        pl = gam * (pz + beta * en)
        return gam * (en + beta * pz), px, py, pl

    p_in_lab = np.array([m_p + t_lab_mev + m_t, 0.0, 0.0, 0.0])
    p_in_lab[1:] = bgam * m_p * np.array(d)
    n_draws = 0
    nf = 1 if za_f != (0, 0) else 0  # product 0 is the spectator fragment when present
    if len(pieces) <= nf:
        raise ValueError("an event needs at least one removed piece (the closure participants)")
    light = range(nf, len(pieces))

    def solve(mom: list[list[float]]) -> tuple[Any, ...]:
        en_i = [
            math.sqrt(m * m + c[0] ** 2 + c[1] ** 2 + c[2] ** 2)
            for m, c in zip(masses, mom, strict=True)
        ]
        # A-6: Q = P_in - P_fragment; the closure acts on the light-piece system only
        q0, qx, qy, qz = e_in, 0.0, 0.0, -p_t
        if nf:
            q0, qx, qy, qz = e_in - en_i[0], -mom[0][0], -mom[0][1], -p_t - mom[0][2]
        e0 = math.fsum(en_i[j] for j in light)
        px, py = math.fsum(mom[j][0] for j in light), math.fsum(mom[j][1] for j in light)
        pz0 = math.fsum(mom[j][2] for j in light)
        k_val, g_min, a_c, b_c, ok = closure_terms((q0, qx, qy, qz), e0, px, py, pz0, m_t)
        return en_i, q0, qx, qy, qz, e0, px, py, pz0, k_val, g_min, a_c, b_c, ok

    lam = 1.0
    st: tuple[Any, ...] | None = None
    mom: list[list[float]] = []
    for attempt in range(1, kin.redraw_max + 2):
        n_draws = attempt
        mom = []
        for j in range(len(pieces)):
            z1, z2, z3 = _normals([uni(attempt, 4 * j + k) for k in range(4)])
            mom.append([sig_perp[j] * z1, sig_perp[j] * z2, sig_par[j] * z3])
        st = solve(mom)
        if st[-1]:
            break
    assert st is not None
    if not st[-1]:  # A-7(ii): scale the LAST draw's momenta by the largest feasible lambda < 1

        def scaled(f: float) -> list[list[float]]:
            return [[c * f for c in m] for m in mom]

        if not solve(scaled(0.0))[-1]:
            return IonEvent(
                "partition_failure", za_f, tuple(counts), (), np.zeros(4), p_in_lab, m_t, 0.0,
                0.0, q_mev, n_draws, node, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, n_removed,
                (0.0, 0.0, 0.0),
            )  # fmt: skip
        lam = largest_feasible_lambda(lambda f: bool(solve(scaled(f))[-1]))
        mom = scaled(lam)
        st = solve(mom)
        assert st[-1]
    en_i, q0, qx, qy, qz, e0, px, py, pz0, k_val, g_min, a_c, b_c, _ok = st
    y_star = math.atanh(-b_c / a_c)
    half = math.acosh(k_val / g_min)
    y_lo, y_hi = y_star - half, y_star + half
    y = y_lo if abs(y_lo) <= abs(y_hi) else y_hi  # tie: negative y
    y_other = y_hi if y == y_lo else y_lo
    assert abs(y) <= abs(y_other) and (abs(y) < abs(y_other) or y <= 0.0 or y == y_other)
    for _ in range(2):  # Newton polish of the closed form (guards the acosh/atanh rounding)
        gy = a_c * math.cosh(y) + b_c * math.sinh(y)
        if abs(gy - k_val) <= 1.0e-14 * k_val:
            break
        y -= (gy - k_val) / (a_c * math.sinh(y) + b_c * math.cosh(y))
    gy = a_c * math.cosh(y) + b_c * math.sinh(y)
    assert abs(gy - k_val) <= CLOSURE_TOL * k_val, "closure residual"
    ch, sh = math.cosh(y), math.sinh(y)
    e_sum, pz_sum = 0.0, 0.0
    prods: list[IonProduct] = []
    for j, (z, a) in enumerate(pieces):
        c = mom[j]
        en_b, pz_b = en_i[j], c[2]  # the spectator fragment is not boosted
        if j >= nf:
            en_b = en_i[j] * ch + c[2] * sh
            pz_b = c[2] * ch + en_i[j] * sh
            e_sum += en_b
            pz_sum += pz_b
        el, pxl, pyl, pzl = to_lab(en_b, c[0], c[1], pz_b)
        vec = np.array(
            [pxl * e1[i] + pyl * e2[i] + pzl * d[i] for i in range(3)]
        )  # lab vector, beam axis = direction
        nrm = float(np.linalg.norm(vec))
        prods.append(
            IonProduct(
                SPECIES_NEUTRON
                if (z, a) == (0, 1)
                else _SPECIES_ID.get((z, a), SPECIES_UNREGISTERED),
                z,
                a,
                masses[j],
                el - masses[j],
                vec,
                vec / nrm if nrm > 0.0 else np.array(d),
            )  # fmt: skip
        )
    # residual in the projectile frame (independent of the closure equation), then to the lab
    res = (q0 - e_sum, qx - px, qy - py, qz - pz_sum)
    e_r, _, _, pz_r = to_lab(*res)
    pxl, pyl = res[1], res[2]
    p_res = np.array([e_r] + [pxl * e1[i] + pyl * e2[i] + pz_r * d[i] for i in range(3)])
    m_res = math.sqrt(max(e_r * e_r - float(p_res[1:] @ p_res[1:]), 0.0))
    pre_lab = gam * (pz0 + beta * e0)
    cho, sho = math.cosh(y_other), math.sinh(y_other)
    e_o, pz_o = e0 * cho + pz0 * sho, pz0 * cho + e0 * sho
    shift = gam * (pz_sum + beta * e_sum) - pre_lab  # light-piece system, lab
    shift_other = gam * (pz_o + beta * e_o) - pre_lab
    frag_shift = 0.0
    if nf:
        frag_shift = mom[0][2] - mom[0][2]  # the spectator keeps its draw: zero by construction
        assert frag_shift == 0.0 and prods[0].p_lab is not None
    return IonEvent(
        "ok", za_f, tuple(counts), tuple(prods), p_res, p_in_lab, m_res, e_r - m_t,
        0.0, q_mev, n_draws, node, y, y_other, shift, shift_other, pz_sum - pz0, frag_shift,
        n_removed, (mom[0][0], mom[0][1], mom[0][2]) if nf else (0.0, 0.0, 0.0), lam,
    )  # fmt: skip
