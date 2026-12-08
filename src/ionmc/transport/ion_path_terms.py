"""Run-time per-species path-bound terms of an ion + nuclear run (V3-009 S6a, decision 0047).

A deterministic function of the loaded ``NuclearIonTable`` arrays (``chan_sigma_mb``, ``chan_za``,
``part_counts``, ``part_w``) and ``info["kinematics"]``; the table, its id and its builder are not
touched (this module only reads them).  The terms feed ``B_L`` in
:func:`ionmc.transport.channels.compile_channels`; the runtime check ``path_bound_exceeded`` stays
the backstop.  Not a clinical claim.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

PATH_TERMS_RULE = "ion-nuclear-path-terms-v2"
"""Name of the derivation rule of the path terms and of ``B_L``, recorded in the result.

``v1`` (S6a): ``B_L = 1.25 (mpb(E_hi) + sum_s N_s,max mpb_s(T_lab,max,s))``.
``v2`` (S6b-2, [2026-12-05]): the secondary part is capped by energy conservation,
``B_L = 1.25 (mpb(E_hi) + min(sum_s N_s,max mpb_s(T_lab,max,s), E_avail / S*_min))``
(:func:`energy_path_bound`).  The terms ``N_s,max`` and ``T_lab,max,s`` are those of v1."""
DOMAIN_TOP_MEV_PER_U = 1000.0
"""Top of the ``bethe-ionmc-v3`` stopping domain [MeV/u] (decision 0047 amendment A-7; ``v2`` ended
at 500): no species is transported above it."""
T_MARGIN_REL = 0.05
"""Engineering margin (5 %) on the kinetic-energy bound of a species."""
SIGMA_COVERAGE = 6.0
"""The per-nucleon momentum spread of the kinematics is covered at this many sigma."""


def generation_cap() -> int:
    """The engine's generation cap (``reference.ION_GENERATION_CAP``), read, not copied."""
    from ionmc.transport.reference import ION_GENERATION_CAP  # noqa: PLC0415

    return int(ION_GENERATION_CAP)


def event_support(
    table: Any, max_z: int, max_a: int
) -> list[tuple[int, int, tuple[int, int], tuple[int, ...]]]:
    """Distinct live events ``(Z_Q, A_Q, (Z_F, A_F), counts(n, p, d, t, 3He, alpha))`` of every
    tabulated projectile ``Q`` with ``Z_Q <= max_z`` and ``A_Q <= max_a``: a channel is live at a
    node ``(t, g)`` when ``chan_sigma_mb > 0``, a partition candidate when ``part_w > 0``."""
    a = table.arrays
    out: set[tuple[int, int, tuple[int, int], tuple[int, ...]]] = set()
    for ip, (zq, aq) in enumerate(table.projectiles):
        if zq > max_z or aq > max_a:
            continue
        live = a["chan_sigma_mb"][ip] > 0.0  # [T, G, C]
        for ic in np.nonzero(live.any(axis=(0, 1)))[0]:
            m = live[:, :, ic, None] & (a["part_w"][ip, :, :, ic] > 0.0)  # [T, G, J]
            za = a["chan_za"][ip, ic]
            frag = (int(za[0]), int(za[1]))
            for row in np.unique(a["part_counts"][ip, :, :, ic][m], axis=0):
                out.add((zq, aq, frag, tuple(int(x) for x in row)))
    return sorted(out)


def ion_nuclear_path_terms(
    table: Any,
    projectile: Any,
    e_hi_mev: float,
    *,
    cap_per_u: float | None = DOMAIN_TOP_MEV_PER_U,
) -> dict[str, tuple[float, float]]:
    """Per-species terms ``{species name: (N_s,max, T_lab,max,s)}`` (rule ``PATH_TERMS_RULE``) of
    an ion + nuclear run of ``projectile`` with largest source energy ``e_hi_mev``.  Species no
    live event produces are omitted; neutrons are not transported.

    ``N_s,max`` (an upper bound, not a tight one): ``m_s`` is the largest number of pieces of
    species ``s`` of one live event (heavy fragment ``[F == s]`` plus the light pieces
    ``counts[s]``; max over live channels and candidates of every tabulated projectile
    ``Q <= P``).  Interactions occur only at generations ``0 .. G-1`` (G = the engine's generation
    cap, ``reference.ION_GENERATION_CAP``, 6 since decision 0047 A-7(iii)): one at generation 0
    and at most ``floor(Z_P / 2)`` per later generation (the alive Z >= 2 pieces carry
    ``sum Z <= Z_P``, each at least 2).  Hence
    ``N_s,max = m_s (1 + (G - 1) floor(Z_P / 2))``.

    ``T_lab,max,s = A_s (E_hi / A_P)(1 + margin)``, ``margin`` the relative growth of the
    per-nucleon kinetic energy when the per-nucleon momentum rises by ``G`` times 6 sigma of the
    spread of the table kinematics (G generations of re-interaction), plus 5 %.  Per nucleon, a
    fragment ``F`` from ``Q`` has the Goldhaber parallel and Van Bibber transverse width, a light
    piece of mass number ``a`` the Goldhaber width in each component; the 3-D width
    ``sqrt(sigma_par^2 + 2 sigma_perp^2) / A_s`` (max over the live contributions to ``s``) is
    used.  Capped at ``cap_per_u A_s`` (the domain top; ``None`` disables it)."""
    from ionmc.data.ame import U_MEV  # noqa: PLC0415
    from ionmc.nuclear import ion_events as ev  # noqa: PLC0415
    from ionmc.species import REGISTRY  # noqa: PLC0415

    zp, ap = int(projectile.z), int(projectile.a)
    name_of = {
        (s.projectile.z, s.projectile.a): s.name for s in REGISTRY if s.projectile is not None
    }
    kin = table.info["kinematics"]
    sigma0, sigma_d = float(kin["sigma0_mev_c"]), float(kin["sigma_d_mev_c"])
    m_s: dict[tuple[int, int], int] = {}
    sig: dict[tuple[int, int], float] = {}
    for _zq, aq, frag, counts in event_support(table, zp, ap):
        pieces: dict[tuple[int, int], int] = {}
        if frag != (0, 0):
            pieces[frag] = 1
            s_par = ev.goldhaber_sigma(frag[1], aq, sigma0)
            s_perp = ev.van_bibber_sigma_perp(frag[1], aq, sigma0, sigma_d)
            w = math.sqrt(s_par**2 + 2.0 * s_perp**2) / frag[1]
            sig[frag] = max(sig.get(frag, 0.0), w)
        for (zk, ak), n in zip(ev.PIECES[1:], counts[1:], strict=True):
            if n > 0:
                pieces[zk, ak] = pieces.get((zk, ak), 0) + n
                w = math.sqrt(3.0) * ev.goldhaber_sigma(ak, aq, sigma0) / ak
                sig[zk, ak] = max(sig.get((zk, ak), 0.0), w)
        for k, n in pieces.items():
            m_s[k] = max(m_s.get(k, 0), n)
    gcap = generation_cap()
    n_events = 1 + (gcap - 1) * (zp // 2)
    t_n = e_hi_mev / ap
    p_n = math.sqrt(t_n * (t_n + 2.0 * U_MEV))
    out: dict[str, tuple[float, float]] = {}
    for k in sorted(m_s):
        if k not in name_of:
            continue
        p_max = p_n + gcap * SIGMA_COVERAGE * sig[k]
        t_max = k[1] * (math.sqrt(p_max * p_max + U_MEV * U_MEV) - U_MEV) * (1.0 + T_MARGIN_REL)
        if cap_per_u is not None:
            t_max = min(t_max, cap_per_u * k[1])
        out[name_of[k]] = (float(m_s[k] * n_events), float(t_max))
    return out


def energy_path_bound(
    species_tables: dict[str, Any],
    rho_min_of: dict[int, float],
    path_terms: dict[str, tuple[float, float]],
    e_avail_mev: float,
) -> tuple[float, float]:
    """``(S*_min, E_avail / S*_min)`` [MeV/mm, mm]: the energy-conservation bound of the path of
    the SECONDARY particles of a history (rule ``ion-nuclear-path-terms-v2``).

    Proof.  The scored path of a particle is ``l = int dE / S_lin(E)`` along its CSDA steps (a
    sub-floor residual step is scored at ``S(E_floor)``), so ``sum l <= (energy lost
    electromagnetically) / S*_min`` where ``S*_min`` is the minimum of the linear stopping power
    ``rho_min,m S_mass,m(E) / 10`` over every transported species ``s`` of ``path_terms``, every
    material ``m`` present (at its lowest density) and every energy ``E`` in
    ``[E_floor, T_lab,max,s]``.  The electromagnetic loss of all charged particles of a history
    is at most ``E_avail`` (energy conservation, ``IonCapacity.history_energy_bound_mev``).
    The minimum is attained at bin ends: the runtime rows are log-log piecewise linear, so on
    every bin ``ln S`` is linear in ``ln E`` and ``S`` is monotone; below the lowest node a row is
    clamped (constant), above ``T_lab,max,s`` it is not used.  So it suffices to evaluate every
    material at the union of all nodes inside the range and at the two range ends.  Like ``B_L``
    this bound holds up to straggling (a step may lose less than ``l S``), a CHECKED assumption
    with the 1.25 margin of the caller and the runtime backstop ``path_bound_exceeded``."""
    s_min = math.inf
    for name, (_n_max, t_max) in path_terms.items():
        t = species_tables[name]
        mats = sorted(rho_min_of)
        n = int(t.n_e)
        nodes = {m: np.exp(t.ln_e0[m] + np.arange(n) / t.inv_dln_e[m]) for m in mats}
        e_floor = float(min(nodes[m][0] for m in mats))
        pts = np.concatenate([nodes[m] for m in mats] + [np.array([e_floor, float(t_max)])])
        pts = np.unique(pts[(pts >= e_floor) & (pts <= float(t_max))])
        ln_pts = np.log(pts)
        for m in mats:
            s_lin = np.exp(
                np.interp(ln_pts, t.ln_e0[m] + np.arange(n) / t.inv_dln_e[m], t.ln_s_mass[m])
            ) * (rho_min_of[m] / 10.0)
            s_min = min(s_min, float(s_lin.min()))
    if not (s_min > 0.0 and math.isfinite(s_min)):
        raise ValueError(f"the minimum linear stopping power must be positive, got {s_min}")
    return s_min, float(e_avail_mev) / s_min


def ion_nuclear_q_min_mev(table: Any, projectile: Any) -> float:
    """Most exothermic event ``Q = sum m_products - m_Q`` [MeV] (registry nuclear masses) over the
    live events of every tabulated ``Q <= P``; 0 if none is exothermic.  The energy bound of a
    history of ``E_hi`` is ``max(E_hi, E_hi - Q_min)``."""
    from ionmc.nuclear import ion_events as ev  # noqa: PLC0415

    q_min = 0.0
    for zq, aq, frag, counts in event_support(table, int(projectile.z), int(projectile.a)):
        m = ev.registry_mass_mev(*frag) if frag != (0, 0) else 0.0
        m += sum(n * ev.registry_mass_mev(*pc) for pc, n in zip(ev.PIECES, counts, strict=True))
        q_min = min(q_min, m - ev.registry_mass_mev(zq, aq))
    return float(q_min)
