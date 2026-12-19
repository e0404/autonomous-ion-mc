"""NUCFRG2 abrasion-ablation fragment partition (NASA TP-3533, Wilson et al. 1995), pure
python/numpy.

Given a projectile (Z_P, A_P), a target (Z_T, A_T) and E [MeV/u], ``nucfrg2_channels`` returns the
fragment channels (Z_F, A_F) with cross sections [mb] and, per channel, up to four integer particle
partitions (n, p, d, t, 3He, alpha) of the removed nucleons (the two eq.(23) branches times floor
and ceil of the branch-mean abraded nucleon number, weights summing to 1; exact Z and A
conservation for every candidate).  The
equations are cited as "TP-3533 eq.(n)"; the full transcription and its independent re-reading
(54/54 agree) are committed in ``validation/results/nuclear/v3-009/nucfrg2-equations.md``.  Cross
sections are the printed-table quantities, i.e. WITHOUT the unitarity factor N_R of eq.(60)
(``ChannelTable.n_r`` is computed, not applied).

Deviations from the printed text and engineering choices (ENG) -- each is a recorded decision:

* (A9) misprint: the printed denominator mu^(1/2) of the last term of (A9) is implemented as mu^3;
  this is the only choice making P continuous with (A12) at r = r_P - r_T (analytic proof and
  numbers in the equations record; a CI test asserts continuity of P and F at both case boundaries).
* eq. (15) clamp (ENG, plan A-12 item (1); a confirmed discrepancy of the blind D3(a) audit): E_S =
  0.95 max(Delta S, 0) f, whereas the paper prints E'_S = 0.95 Delta S and E_S = E'_S f with no sign
  restriction.  Reason: an excitation energy is non-negative; the paper calls eq. (15) a
  small-distortion formula; Delta S < 0 occurs only at F >~ 0.95 next to the (A7)/(A8) central limit
  where Delta S = 0.  Without the clamp E_S would reach about -2.7 GeV (12C + C) and near-central
  collisions would be booked as Delta A < 0.5 (model-only planner probe, no data).  The clamp is
  inactive for every H target and for 16O + C.  Its effect on the shipped table is bounded by a
  pinned regression test (no Delta Z share by more than 0.002, no sigma_cc by more than 0.1 % at any
  12C/16O/4He node; a reproducibility bound, not fitted to data).
* eq. (19) C_t = 0 (ENG note, unconfirmed by the audit): C_t is set to 0 in the central region with
  r_P > r_T, where the paper's square root has a negative argument and C_t is undefined; no cited
  alternative exists (the geometric reading C_t = 2 r_T is uncited and not adopted).
* (A4): beta = r/(r_P + r_T) (TP-3533 p.4: "the b in ref. 5 is replaced by the r").
* Radii: r_j = 1.29 sqrt(r_rms^2 - 0.84^2) (eq.(9) text, ref. 31) with ``ion_xs.R_RMS_FM``;
  hydrogen target (A_T = 1): r_T = 1.29 r_rms (ENG; the TP states no special case and the formula
  would give 0.06 fm); the calibration carries the shape.
* r_P = r_T is assigned to the r_P > r_T branch (the TP does not assign it).
* E_i is the non-relativistic c.m. kinetic energy E [MeV/u] A_P A_T/(A_P + A_T) (ENG).  Because
  Delta_abr, Delta_abl depend on the impact separation r and not on E_tot, the E_tot correction of
  eqs.(25)-(26), E_tot(r) = E_i - 5 Delta A(r), is exact per r (no iteration; equals the converged
  iteration); E_tot is floored at 0.05 E_i (ENG).  b^2 = r (r - r_m(r)) (eqs.4-5), r_m = Z_P Z_T
  e^2/E_tot, e^2 = 1.439964 MeV fm; b^2 < 0 (r inside the closest approach) is no reaction, and
  b^2 is made non-decreasing in r by a running minimum from large r (``b2_envelope_applied``
  records any use).
* sigma(Delta A): 4000 nodes on [|r_T - r_P|, r_P + r_T] plus 2000 nodes on [0, r_P - r_T] if r_P
  > r_T; annulus pi d(b^2) of each cell is assigned to bin k = round_half_even(Delta A(r_mid)),
  i.e. eqs.(27)-(29) for monotone Delta A(b); Delta A(r) must be non-increasing in r outside the
  Delta A >= A_P - 0.5 region (ValueError otherwise).
  Central r < r_T - r_P with r_P < r_T, and every cell with Delta A >= A_P - 0.5 when
  r_P < r_T: full disintegration, N_p = Z_P, N_n = A_P - Z_P (eqs.38-39; channel Z_F = A_F = 0).
  With r_P >= r_T cells with Delta A >= A_P - 0.5 and Delta A < 0.5 are dropped (TP-3533 p.6).
  1 fm^2 = 10 mb.
* Rudstam split eq.(30)-(31): R = 11.8/A_F^0.45, S = 0.486, T = 3.8e-4, |.|^(3/2); F_1 by
  normalisation over the feasible Z_F (1 <= Z_F <= min(Z_P, A_F), N_F <= N_P, nuclide in AME2020;
  ENG).
* Unbound rule (eq.(17) text: A = 5 all, 90 % of A = 8, 50 % of A = 9 unbound; the TP states the
  fractions, not the destination; ENG): applied AFTER the Rudstam split and the A = 9 / 2.6 and
  A = 7 x 1.25 (7Li 0.52, 7Be 0.48, replacing the Rudstam split) rules of eq.(31), uniformly
  over the channels of that A.  AME2020-unbound nuclides (5He, 5Li, 8Be, 9B, ...) decay (next
  item); for the AME-bound nuclides of A = 8, 9 (8Li, 8B, 9Be) the removed share goes to
  ``dropped_sigma_mb``.
* Particle-unbound (Z_F, A_F) after the split (S_n, S_p, S_2n, S_2p, S_alpha > 0 required, from
  AME2020 atomic masses; ENG) are decayed to the heaviest bound product (8Be -> 4He + alpha); the
  extra emitted particles join the partition.  Final fragments with Z_F = 2, A_F in {6, 8} (6He,
  8He) are dropped and their sigma recorded in ``dropped_sigma_mb``.
* Partition eqs.(33)-(37): Z_abr = round_half_even(Z_P n_abr/A_P) clipped to
  [max(0, Delta Z - A_abl), min(Delta Z, n_abr)], emitted as p/n; ablated part N_alpha =
  min(Z_abl//2, A_abl//4) (eq.35; also capped by the available neutrons), then t, 3He, d greedily
  in the order of decreasing total binding energy computed from AME2020 (eq.35 text), then N_p
  (36), N_n (37). Candidates per channel: see the eq.(23) branch mixture below (ENG).

NUCFRG2-type: equations transcribed from TP-3533; the printed NUCFRG2 outputs are not reproduced
(plan v3-009 QUAL-6, amendment A-2).

* Eq.(23) (TP-3533 p.5: the two extremes occur with equal probability): TWO Delta A(b) curves,
  E_x = E'_x and E_x = 0, are each run through eqs.(24)-(29), the Coulomb b^2 mapping and the missed
  region, and the CROSS SECTIONS are averaged: sigma = (sigma[E_x = E'_x] + sigma[E_x = 0])/2.
  Per-branch values are in ``sigma_da_branches_mb`` / ``branch_totals_mb``.
* Partitions per eq.(23) branch: each branch keeps its own channel-mean Delta_abr (floor/ceil with
  linear weights); ``partition_counts`` [C,4,6] / ``partition_w`` [C,4] are the mixture with the
  branch weights sigma_b/(sigma_1 + sigma_0) (identical candidates merged, zero weights padded).
* N_R (eqs.(59)-(60); DIAGNOSTIC, computed and not applied, as in the TP tables): sigma_abs is the
  model absorption cross section ``ion_xs.sigma_r_tripathi`` for the same system; A_j sigma_j sums
  every inclusive fragment yield of this model: each retained channel's heavy fragment and all its
  light pieces (candidate-weighted), the full-disintegration nucleons (r_P < r_T), and the dropped
  shares (6He, 8He, removed bound A = 8, 9 portions) as nucleons emitted singly (ENG, A_P each).
  The missed central region (Delta A > A_P - 0.5 with r_P >= r_T) and Delta A < 0.5 are dropped by
  the TP (p.6: "otherwise ... ignored"); their yields are absent, so N_R > 1 by construction for
  such systems and they are not removed from sigma_abs.

Not a clinical claim.
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import dataclass
from typing import Final

import numpy as np
from numpy.typing import NDArray

from ionmc.data.ame import AmeEntry
from ionmc.data.ame import nuclear_mass_mev as ame_mass_mev
from ionmc.nuclear.ion_xs import R_RMS_FM, nearest_measured, sigma_r_tripathi

E2_MEV_FM: Final = 1.439964  # e^2 = 2 R_y a_0 [MeV fm] (TP-3533 eq.(1) text)
R_POINT_FM: Final = 0.84  # TP-3533 eq.(9) text
R_FACTOR: Final = 1.29
MEV_PER_U: Final = 931.49410242
LAMBDA_COEF: Final = 16.6  # eq.(13)
LAMBDA_EXP: Final = 0.26
SURFACE_COEF: Final = 0.95  # eq.(15) MeV/fm^2
EX_COEF: Final = 13.0  # eq.(21) MeV/fm
MEV_PER_NUCLEON: Final = 10.0  # eq.(22), (25)
RUDSTAM_R: Final = 11.8
RUDSTAM_D: Final = 0.45
RUDSTAM_S: Final = 0.486
RUDSTAM_T: Final = 3.8e-4
UNBOUND_FRACTION: Final = {9: 0.5, 8: 0.9, 5: 1.0}  # eq.(17) text
N_PERIPHERAL: Final = 4000
N_CENTRAL: Final = 2000
E_TOT_FLOOR: Final = 0.05
DROPPED_FRAGMENTS: Final = ((2, 6), (2, 8))
FM2_TO_MB: Final = 10.0
N_CAND: Final = 4  # partition candidates per channel: 2 eq.(23) branches x (floor, ceil)
COUNT_NAMES: Final = ("n", "p", "d", "t", "he3", "alpha")
Ame = Mapping[tuple[int, int], AmeEntry]
Counts = tuple[int, int, int, int, int, int]


@dataclass(frozen=True)
class ChannelTable:
    """Fragment channels of one (projectile, target, E).

    ``za`` [C,2] final heavy fragment (Z_F, A_F) ((0, 0) = full disintegration); ``origin_za`` the
    pre-decay (Z_F, A_F); ``delta_a`` [C] the Delta A bin; ``rule_factor`` [C] the eq.(31) factor
    (1/2.6, 1.25 or 1) already contained in ``sigma_mb``; ``partition_counts`` [C,4,6] (n, p, d, t,
    3He, alpha) of the branch-mixture candidates with weights ``partition_w`` [C,4] (sum 1);
    ``sigma_da_mb`` maps Delta A -> sigma [mb] (before the unbound removal and the eq.(31) factors;
    ``sigma_da_branches_mb`` has the two eq.(23) branches).
    """

    za: NDArray[np.int64]
    origin_za: NDArray[np.int64]
    delta_a: NDArray[np.int64]
    sigma_mb: NDArray[np.float64]
    rule_factor: NDArray[np.float64]
    partition_counts: NDArray[np.int64]
    partition_w: NDArray[np.float64]
    dropped_sigma_mb: float
    dropped_by_da_mb: dict[int, float]
    sigma_da_mb: dict[int, float]
    sigma_abs_mb: float
    sum_a_sigma_mb: float
    n_r: float
    missed_central_mb: float
    sigma_da_branches_mb: dict[str, dict[int, float]]
    branch_totals_mb: dict[str, dict[str, float]]
    below_mb: float
    b2_envelope_applied: bool


def hard_radius_fm(z: int, a: int, *, is_target: bool) -> float:
    """TP-3533 eq.(9) radius; hydrogen target uses 1.29 r_rms (ENG)."""
    key = nearest_measured(z, a)
    if key not in R_RMS_FM:
        raise KeyError(f"no rms charge radius for nuclide Z={z}, A={a}")
    rms = R_RMS_FM[key][0]
    if is_target and a == 1:
        return R_FACTOR * rms
    return R_FACTOR * math.sqrt(max(rms * rms - R_POINT_FM**2, 0.0))


def _nu_mu(r_p: float, r_t: float) -> tuple[float, float]:
    nu = r_p / (r_p + r_t)  # (A3)
    return nu, 1.0 / nu - 1.0  # (A5)


def pf_peripheral_t_gt_p(r_p: float, r_t: float, r: NDArray[np.float64]) -> tuple[NDArray, NDArray]:
    """(P, F) of TP-3533 (A1)-(A2) for r_T > r_P, r_T - r_P <= r <= r_T + r_P."""
    nu, mu = _nu_mu(r_p, r_t)
    q = (1.0 - r / (r_p + r_t)) / nu  # (A4) with b -> r
    s1 = math.sqrt(1.0 - nu)
    pp = (
        0.125 * math.sqrt(mu * nu) * (1.0 / mu - 2.0) * q**2
        - 0.125 * (0.5 * math.sqrt(mu * nu) * (1.0 / mu - 2.0) + 1.0) * q**3
    )
    ff = 0.75 * s1 * q**2 - 0.125 * (3.0 * s1 - 1.0) * q**3
    return pp, ff


def pf_peripheral_p_ge_t(r_p: float, r_t: float, r: NDArray[np.float64]) -> tuple[NDArray, NDArray]:
    """(P, F) of (A9)-(A10), r_P > r_T, r_P - r_T <= r <= r_P + r_T; (A9) denominator mu^3 (ENG)."""
    nu, mu = _nu_mu(r_p, r_t)
    q = (1.0 - r / (r_p + r_t)) / nu
    s1 = math.sqrt(1.0 - nu)
    c1 = math.sqrt(1.0 - mu * mu)
    br = (1.0 / nu) * c1 - 1.0
    pp = (
        0.125 * math.sqrt(mu * nu) * (1.0 / mu - 2.0) * q**2
        - 0.125
        * (0.5 * math.sqrt(nu / mu) * (1.0 / mu - 2.0) - br * math.sqrt((2.0 - mu) * mu) / mu**3)
        * q**3
    )
    ff = (
        0.75 * s1 * q**2
        - 0.125 * (3.0 * s1 / mu - (1.0 - c1**3) * math.sqrt(1.0 - (1.0 - mu) ** 2) / mu**3) * q**3
    )
    return pp, ff


def pf_central_p_gt_t(r_p: float, r_t: float, r: NDArray[np.float64]) -> tuple[NDArray, NDArray]:
    """(P, F) of (A12)-(A13) for r_P > r_T, r < r_P - r_T."""
    nu, mu = _nu_mu(r_p, r_t)
    beta = r / (r_p + r_t)
    root = np.sqrt(np.maximum(1.0 - (beta / nu) ** 2, 0.0))
    c1 = math.sqrt(1.0 - mu * mu)
    return ((1.0 / nu) * c1 - 1.0) * root, (1.0 - c1**3) * root


def _pf(r_p: float, r_t: float, r: NDArray[np.float64]) -> tuple[NDArray, NDArray]:
    pp = np.empty_like(r)
    ff = np.empty_like(r)
    if r_t > r_p:  # peripheral only; central handled by the caller
        pp[:], ff[:] = pf_peripheral_t_gt_p(r_p, r_t, r)
        return pp, ff
    cen = r < (r_p - r_t)
    if cen.any():
        pp[cen], ff[cen] = pf_central_p_gt_t(r_p, r_t, r[cen])
    if (~cen).any():
        pp[~cen], ff[~cen] = pf_peripheral_p_ge_t(r_p, r_t, r[~cen])
    return pp, ff


def _chord_c_t(r_p: float, r_t: float, r: NDArray[np.float64]) -> NDArray[np.float64]:
    """C_T of eqs.(8)-(11)."""
    if r_t > r_p:
        x = (r_p**2 + r**2 - r_t**2) / (2.0 * r)  # (9)
        return np.where(
            x > 0.0,
            2.0 * np.sqrt(np.maximum(r_t**2 - x**2, 0.0)),
            2.0 * np.sqrt(np.maximum(r_t**2 - r**2, 0.0)),
        )
    x = (r_t**2 + r**2 - r_p**2) / (2.0 * r)  # (11)
    return np.where(x > 0.0, 2.0 * np.sqrt(np.maximum(r_t**2 - x**2, 0.0)), 2.0 * r_t)  # (10)


def delta_a_curve(
    a_p: int,
    r_p: float,
    r_t: float,
    e_per_u: float,
    r: NDArray[np.float64],
    ex_weight: float,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """(Delta_abr(r), Delta A(r)) of eqs.(7)-(24) for one branch of eq.(23).

    ``ex_weight`` = 1: E_x = E'_x; 0: E_x = 0; (0.5 is the mean-E_x curve, diagnostics only).
    """
    r = np.maximum(r, 1e-9)
    lam = LAMBDA_COEF / e_per_u**LAMBDA_EXP  # (13)
    pp, ff = _pf(r_p, r_t, r)
    ct = _chord_c_t(r_p, r_t, r)
    att = np.exp(-ct / lam)
    abr = ff * a_p * (1.0 - att)  # (7)
    spc = a_p * ff * att  # (12)
    ds = 4.0 * math.pi * r_p**2 * (1.0 + pp - np.maximum(1.0 - ff, 0.0) ** (2.0 / 3.0))  # (14)
    bracket = min(max(1500.0 - 320.0 * (a_p - 12), 0.0), 1500.0)  # (16)
    f_corr = 1.0 + 5.0 * ff + bracket * ff**3
    e_s = SURFACE_COEF * np.maximum(ds, 0.0) * f_corr  # (15),(17)
    c_l = np.where(  # (18)
        r > r_t,
        2.0 * np.sqrt(np.maximum(r_p**2 + 2.0 * r * r_t - r**2 - r_t**2, 0.0)),
        2.0 * r_p,
    )
    b_p = (r_p**2 + r**2 - r_t**2) / (2.0 * r)  # (20)
    c_tr = 2.0 * np.sqrt(np.maximum(r_p**2 - b_p**2, 0.0))  # (19)
    e_x = EX_COEF * c_l + np.where(c_tr > 1.5, EX_COEF * c_l * (c_tr - 1.5) / 3.0, 0.0)  # (21)
    abl = (
        e_s + ex_weight * e_x
    ) / MEV_PER_NUCLEON + spc  # (22); ex_weight 1: E_x = E'_x, 0: E_x = 0
    return abr, abr + abl  # (24)


def _atomic_mass_mev(ame: Ame, z: int, a: int) -> float:
    return ame[(z, a)].atomic_mass_u * MEV_PER_U


def total_binding_mev(ame: Ame, z: int, a: int) -> float:
    """Total binding energy from atomic masses (electron masses cancel)."""
    return (
        z * _atomic_mass_mev(ame, 1, 1)
        + (a - z) * _atomic_mass_mev(ame, 0, 1)
        - _atomic_mass_mev(ame, z, a)
    )


def light_isotope_order(ame: Ame) -> list[tuple[int, int]]:
    """Ablated light isotopes (t, 3He, d) in decreasing total binding energy (eq.35 text)."""
    cand = [(1, 3), (2, 3), (1, 2)]
    return sorted(cand, key=lambda za: -total_binding_mev(ame, *za))


def _separation(ame: Ame, z: int, a: int, dz: int, da: int) -> float | None:
    """Energy to remove (dz protons, da total nucleons) from (z, a); None if a nuclide is absent."""
    zr, ar = z - dz, a - da
    if (zr, ar) not in ame or (z, a) not in ame:
        return None
    emitted = {  # atomic masses of the removed cluster
        (0, 1): ame[(0, 1)].atomic_mass_u,
        (1, 1): ame[(1, 1)].atomic_mass_u,
        (0, 2): 2 * ame[(0, 1)].atomic_mass_u,
        (2, 2): 2 * ame[(1, 1)].atomic_mass_u,
        (2, 4): ame[(2, 4)].atomic_mass_u,
    }[(dz, da)]
    return (ame[(zr, ar)].atomic_mass_u + emitted - ame[(z, a)].atomic_mass_u) * MEV_PER_U


def particle_bound(z: int, a: int, ame: Ame) -> bool:
    """True iff S_n, S_p, S_2n, S_2p, S_alpha > 0 (AME2020; ENG); missing daughters: bound."""
    for dz, da in ((0, 1), (1, 1), (0, 2), (2, 2), (2, 4)):
        s = _separation(ame, z, a, dz, da)
        if s is not None and s <= 0.0:
            return False
    return True


def decay_to_bound(z: int, a: int, ame: Ame) -> tuple[int, int, Counts]:
    """Decay unbound (z, a) by p, n, 2p, 2n, alpha emission; returns (z, a, emitted)."""
    n = p = al = 0
    while not particle_bound(z, a, ame):
        for dz, da, kind in ((1, 1, "p"), (0, 1, "n"), (2, 2, "pp"), (0, 2, "nn"), (2, 4, "a")):
            s = _separation(ame, z, a, dz, da)
            if s is not None and s <= 0.0:
                z, a = z - dz, a - da
                if kind == "p":
                    p += 1
                elif kind == "n":
                    n += 1
                elif kind == "pp":
                    p += 2
                elif kind == "nn":
                    n += 2
                else:
                    al += 1
                break
    return z, a, (n, p, 0, 0, 0, al)


def rudstam_weights(a_f: int, z_list: list[int]) -> NDArray[np.float64]:
    """Normalised eq.(30)-(31) charge distribution over ``z_list`` (F_1 by normalisation)."""
    zf = np.asarray(z_list, dtype=np.float64)
    r_par = RUDSTAM_R / a_f**RUDSTAM_D
    w = np.exp(-r_par * np.abs(zf - RUDSTAM_S * a_f + RUDSTAM_T * a_f**2) ** 1.5)
    return np.asarray(w / w.sum(), dtype=np.float64)


def partition(
    zp: int, ap: int, z_f: int, a_f: int, n_abr: int, order: list[tuple[int, int]]
) -> Counts:
    """Particle counts (n, p, d, t, 3He, alpha) of eqs.(32)-(37); exact Z and A conservation."""
    da = ap - a_f
    dz = zp - z_f
    if not (0 <= dz <= da and 0 <= n_abr <= da):
        raise ValueError(f"infeasible channel Z_F={z_f}, A_F={a_f}, n_abr={n_abr}")
    a_abl = da - n_abr
    z_abr = round(zp * n_abr / ap)  # builtin round is half-even (33)
    z_abr = min(max(z_abr, max(0, dz - a_abl)), min(dz, n_abr))
    z_abl = dz - z_abr  # (34)
    n_abl = a_abl - z_abl
    n_alpha = min(z_abl // 2, a_abl // 4, n_abl // 2)  # (35), capped by neutrons
    z_rem, n_rem = z_abl - 2 * n_alpha, n_abl - 2 * n_alpha
    got = {}
    for zi, ai in order:
        k = min(z_rem // zi, n_rem // (ai - zi))
        got[(zi, ai)] = k
        z_rem -= zi * k
        n_rem -= (ai - zi) * k
    return (
        n_abr - z_abr + n_rem,  # (37)
        z_abr + z_rem,  # (36)
        got[(1, 2)],
        got[(1, 3)],
        got[(2, 3)],
        n_alpha,
    )


def check_conservation(zp: int, ap: int, z_f: int, a_f: int, c: Counts) -> None:
    """Assert Z and A conservation of one channel (QUAL-3)."""
    n, p, d, t, h3, al = c
    if (
        zp != z_f + p + d + t + 2 * h3 + 2 * al
        or ap != a_f + n + p + 2 * d + 3 * t + 3 * h3 + 4 * al
    ):
        raise AssertionError(f"conservation violated: {(zp, ap)} -> {(z_f, a_f)} + {c}")


def r_nodes(r_p: float, r_t: float) -> NDArray[np.float64]:
    """Impact-separation nodes: peripheral [|r_T - r_P|, r_P + r_T] plus central [0, r_P - r_T]."""
    per_lo = abs(r_t - r_p)
    nodes = np.linspace(per_lo, r_p + r_t, N_PERIPHERAL)
    if r_p > r_t:
        nodes = np.concatenate([np.linspace(0.0, per_lo, N_CENTRAL)[:-1], nodes])
    return np.maximum(nodes, 1e-9)


def partition_mixture(
    zp: int,
    ap: int,
    z_f: int,
    a_f: int,
    k: int,
    branches: list[tuple[float, float]],
    order: list[tuple[int, int]],
    extra: Counts,
) -> tuple[tuple[Counts, ...], tuple[float, ...]]:
    """Branch-weighted mixture of partition candidates (up to N_CAND, weights sum to 1).

    ``branches`` = [(weight, branch-mean Delta_abr)]; per branch n_abr = floor and ceil of Delta_abr
    with linear weights; identical count tuples are merged; ``extra`` (decay pieces) is added.
    """
    mix: dict[Counts, float] = {}
    for wb, abr in branches:
        abr = min(abr, float(k))
        lo = int(math.floor(abr))
        frac = abr - lo
        for n_abr, w in ((lo, 1.0 - frac), (min(lo + 1, k), frac)):
            if w <= 0.0:
                continue
            c = partition(zp, ap, z_f, a_f, n_abr, order)
            c = tuple(int(x + y) for x, y in zip(c, extra, strict=True))  # type: ignore[assignment]
            mix[c] = mix.get(c, 0.0) + wb * w
    items = sorted(mix.items(), key=lambda kv: -kv[1])
    tot = sum(w for _, w in items)
    cnt = [c for c, _ in items]
    wts = [w / tot for _, w in items]
    while len(cnt) < N_CAND:
        cnt.append(cnt[0])
        wts.append(0.0)
    return tuple(cnt), tuple(wts)


def fragment_masses(
    za: NDArray[np.int64], counts: NDArray[np.int64], w: NDArray[np.float64]
) -> NDArray[np.float64]:
    """Mass number carried by each channel: A_F plus every emitted n, p, d, t, 3He, alpha
    (candidate-weighted over the [C, N_CAND] mixture); equals A_P by conservation, computed from
    the multiplicities."""
    per = counts @ np.array([1, 1, 2, 3, 3, 4], dtype=np.int64)  # [C, N_CAND]
    return np.asarray(za[:, 1] + (per * w).sum(axis=1), dtype=np.float64)


def unitarity_factor(
    a_p: int, sigma_abs: float, sigma: NDArray[np.float64], masses: NDArray[np.float64]
) -> float:
    """N_R = A_P sigma_abs / sum_j A_j sigma_j (TP-3533 eq.(60)), j over every retained channel."""
    denom = float(np.sum(masses * sigma))
    return a_p * sigma_abs / denom if denom > 0.0 else float("nan")


@dataclass(frozen=True)
class _Branch:
    """One E_x branch of eq.(23) pushed through eqs.(24)-(29): areas in fm^2."""

    sig: dict[int, float]  # Delta A bin (1..A_P-1) -> sigma
    abr: dict[int, float]  # bin -> area-weighted mean Delta_abr
    full: float  # full disintegration (r_P < r_T only)
    missed: float  # Delta A >= A_P - 0.5 with r_P >= r_T (TP-3533 p.6: ignored)
    below: float  # Delta A < 0.5 (TP-3533 p.6: missing)
    total: float  # pi b^2 at r_P + r_T
    envelope: bool


def branch_bins(
    zp: int,
    ap: int,
    zt: int,
    r_p: float,
    r_t: float,
    e_per_u: float,
    e_i: float,
    nodes: NDArray[np.float64],
    ex_weight: float,
) -> _Branch:
    """Delta A(r), Coulomb b^2 mapping (eqs.4-5, 25-26) and the binning (27)-(29) of one branch."""
    _, da_n = delta_a_curve(ap, r_p, r_t, e_per_u, nodes, ex_weight)
    big = np.nonzero(da_n >= ap - 0.5)[0]  # destruction region: Delta A >= A_P - 0.5
    start = int(big[-1]) + 1 if big.size else 0
    if np.any(np.diff(da_n[start:]) > 1e-9 * max(1.0, float(np.max(da_n[start:], initial=0.0)))):
        raise ValueError("Delta A(r) is not monotone non-increasing in r; eqs.(27)-(29) undefined")
    e_tot = np.maximum(e_i - MEV_PER_NUCLEON / 2.0 * da_n, E_TOT_FLOOR * e_i)  # (26)
    b2 = np.maximum(nodes * (nodes - zp * zt * E2_MEV_FM / e_tot), 0.0)  # (4),(5)
    env = np.minimum.accumulate(b2[::-1])[::-1]
    area = math.pi * np.diff(env)  # fm^2 per cell
    mid = 0.5 * (nodes[:-1] + nodes[1:])
    abr_m, da_m = delta_a_curve(ap, r_p, r_t, e_per_u, mid, ex_weight)
    bins = np.rint(da_m).astype(np.int64)
    sig: dict[int, float] = {}
    abr: dict[int, float] = {}
    for k in range(1, ap):
        sel = bins == k
        a_k = float(area[sel].sum())
        if a_k > 0.0:
            sig[k] = a_k
            abr[k] = float((area[sel] * abr_m[sel]).sum()) / a_k
    top = float(area[bins >= ap].sum())
    full = math.pi * float(env[0]) if r_t > r_p else 0.0  # central region (38)-(39)
    return _Branch(
        sig=sig,
        abr=abr,
        full=full + (top if r_t > r_p else 0.0),
        missed=0.0 if r_t > r_p else top,
        below=float(area[bins < 1].sum()),
        total=math.pi * float(env[-1]),
        envelope=bool(np.any(env < b2 - 1e-12)),
    )


def nucfrg2_channels(
    zp: int,
    ap: int,
    zt: int,
    at: int,
    e_per_u: float,
    *,
    ame: Ame,
) -> ChannelTable:
    """Fragment channels of the NUCFRG2 abrasion-ablation model (see the module docstring)."""
    if e_per_u <= 0.0:
        raise ValueError("energy must be positive")
    r_p = hard_radius_fm(zp, ap, is_target=False)
    r_t = hard_radius_fm(zt, at, is_target=True)
    order = light_isotope_order(ame)
    e_i = e_per_u * ap * at / (ap + at)
    nodes = r_nodes(r_p, r_t)
    br1 = branch_bins(zp, ap, zt, r_p, r_t, e_per_u, e_i, nodes, 1.0)
    br0 = branch_bins(zp, ap, zt, r_p, r_t, e_per_u, e_i, nodes, 0.0)
    envelope = br1.envelope or br0.envelope
    sig_fm2: dict[int, float] = {}
    for k in sorted(set(br1.sig) | set(br0.sig)):  # eq.(23): sigma averaged over the two branches
        sig_fm2[k] = 0.5 * (br1.sig.get(k, 0.0) + br0.sig.get(k, 0.0))
    full = 0.5 * (br1.full + br0.full)
    missed = 0.5 * (br1.missed + br0.missed)
    below = 0.5 * (br1.below + br0.below)
    rows_za: list[tuple[int, int]] = []
    rows_org: list[tuple[int, int]] = []
    rows_da: list[int] = []
    rows_sig: list[float] = []
    rows_fac: list[float] = []
    rows_cnt: list[tuple[Counts, ...]] = []
    rows_w: list[tuple[float, ...]] = []
    dropped_by: dict[int, float] = {}
    for k in sorted(sig_fm2):
        a_f = ap - k
        sig_k = sig_fm2[k] * FM2_TO_MB
        if sig_k <= 0.0:
            continue
        z_list = [z for z in range(max(1, a_f - (ap - zp)), min(zp, a_f) + 1) if (z, a_f) in ame]
        factor = 1.0
        if a_f == 7:
            z_list = [z for z in (3, 4) if z in z_list]
            factor = 1.25
            wz = np.array([0.52, 0.48])[[z - 3 for z in z_list]] if z_list else np.array([])
            wz = wz / wz.sum() if z_list else wz
        elif z_list:
            wz = rudstam_weights(a_f, z_list)
            if a_f == 9:
                factor = 1.0 / 2.6
        if not z_list:
            dropped_by[k] = dropped_by.get(k, 0.0) + sig_k
            continue
        s1, s0 = br1.sig.get(k, 0.0), br0.sig.get(k, 0.0)
        branches = [  # (weight in this channel, branch mean Delta_abr), eq.(23) branches
            (sb / (s1 + s0), br.abr[k]) for sb, br in ((s1, br1), (s0, br0)) if sb > 0.0
        ]
        for z_f, wgt in zip(z_list, wz, strict=True):
            sig = sig_k * float(wgt) * factor
            if particle_bound(z_f, a_f, ame):  # eq.(17) text: bound share lost (ENG)
                lost = UNBOUND_FRACTION.get(a_f, 0.0) * sig
                dropped_by[k] = dropped_by.get(k, 0.0) + lost
                sig -= lost
            zz, aa = z_f, a_f
            extra: Counts = (0, 0, 0, 0, 0, 0)
            if not particle_bound(z_f, a_f, ame):
                zz, aa, extra = decay_to_bound(z_f, a_f, ame)
            cnt, wts = partition_mixture(zp, ap, z_f, a_f, k, branches, order, extra)
            for c in cnt:
                check_conservation(zp, ap, zz, aa, c)
            if (zz, aa) in DROPPED_FRAGMENTS:
                dropped_by[k] = dropped_by.get(k, 0.0) + sig
                continue
            rows_za.append((zz, aa))
            rows_org.append((z_f, a_f))
            rows_da.append(k)
            rows_sig.append(sig)
            rows_fac.append(factor)
            rows_cnt.append(cnt)
            rows_w.append(wts)
    if full > 0.0:
        c_full: Counts = (ap - zp, zp, 0, 0, 0, 0)
        check_conservation(zp, ap, 0, 0, c_full)
        rows_za.append((0, 0))
        rows_org.append((0, 0))
        rows_da.append(ap)
        rows_sig.append(full * FM2_TO_MB)
        rows_fac.append(1.0)
        rows_cnt.append((c_full,) * N_CAND)
        rows_w.append((1.0, 0.0, 0.0, 0.0))
    za = np.array(rows_za, dtype=np.int64).reshape(-1, 2)
    sigma = np.array(rows_sig, dtype=np.float64)
    cnt_arr = np.array(rows_cnt, dtype=np.int64).reshape(-1, N_CAND, 6)
    w_arr = np.array(rows_w, dtype=np.float64).reshape(-1, N_CAND)
    sigma_abs = float(
        sigma_r_tripathi(
            e_per_u,
            zp,
            ap,
            zt,
            at,
            m_p_mev=ame_mass_mev(dict(ame), zp, ap),  # AME2020 masses, never the A u fallback
            m_t_mev=ame_mass_mev(dict(ame), zt, at),
        )
    )
    dropped_total = float(sum(dropped_by.values()))
    # every inclusive fragment yield: retained channels (heavy fragment + light pieces) plus the
    # dropped shares' nucleons emitted singly (ENG): A_P each
    sum_a_sigma = float(np.sum(fragment_masses(za, cnt_arr, w_arr) * sigma)) + ap * dropped_total
    n_r = ap * sigma_abs / sum_a_sigma if sum_a_sigma > 0.0 else float("nan")
    return ChannelTable(
        za=za,
        origin_za=np.array(rows_org, dtype=np.int64).reshape(-1, 2),
        delta_a=np.array(rows_da, dtype=np.int64),
        sigma_mb=sigma,
        rule_factor=np.array(rows_fac, dtype=np.float64),
        partition_counts=cnt_arr,
        partition_w=w_arr,
        dropped_sigma_mb=float(sum(dropped_by.values())),
        dropped_by_da_mb=dropped_by,
        sigma_da_mb={k: v * FM2_TO_MB for k, v in sig_fm2.items()}
        | ({ap: full * FM2_TO_MB} if full > 0.0 else {}),
        sigma_abs_mb=sigma_abs,
        sum_a_sigma_mb=sum_a_sigma,
        n_r=n_r,
        missed_central_mb=missed * FM2_TO_MB,
        sigma_da_branches_mb={
            "ex": {k: v * FM2_TO_MB for k, v in br1.sig.items()}
            | ({ap: br1.full * FM2_TO_MB} if br1.full > 0.0 else {}),
            "zero": {k: v * FM2_TO_MB for k, v in br0.sig.items()}
            | ({ap: br0.full * FM2_TO_MB} if br0.full > 0.0 else {}),
        },
        branch_totals_mb={
            name: {
                "full": b.full * FM2_TO_MB,
                "missed": b.missed * FM2_TO_MB,
                "below": b.below * FM2_TO_MB,
                "abs": b.total * FM2_TO_MB,
            }
            for name, b in (("ex", br1), ("zero", br0))
        },
        below_mb=below * FM2_TO_MB,
        b2_envelope_applied=envelope,
    )
