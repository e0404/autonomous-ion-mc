"""Channel generation per node and the frozen charge-changing calibration of the nuclear-ion table
(decision 0047 section 3 "Calibration algorithm", plan row QUAL-7; V3-009 step S2c).

NUCFRG2-type (transcribed, not reproduced; amendment A-2) channels come from
:func:`ionmc.nuclear.ion_partition.nucfrg2_channels`.  Table normalisation (S2c clarifications):

* the kept channels are scaled to ``sigma_R - dropped`` (``dropped`` = the bound A = 8/9 removed
  shares of the TP, which have no destination); N_R is computed, not applied;
* ``sigma_R = 0`` (Coulomb barrier) gives zero channels ("no reaction");
* calibration factors act on charge-changing groups of Delta Z = Z_P - Z_F (full disintegration:
  Delta Z = Z_P); Delta Z = 0 channels are scaled by ``S`` keeping the sum ``sigma_R - dropped``;
  ``Q = sum_k f_k W_k / (sigma_R - dropped) < 1`` at every node is required.

Factor (frozen algorithm): ``q_kj = sigma_data / sigma_R^model``, ``w_kj`` = group share of the
model; ``f_k = sum_j (q_kj/w_kj)/d_kj^2 / sum_j 1/d_kj^2``, ``d_kj = delta_data/(sigma_R w_kj)``;
water data use the molecule ``2 H + O``.  Amendment A-4: the factor VALUE is energy independent
but acts at E/A >= E_lo (the lowest calibration-data energy of the projectile); below E_lo it
ramps linearly to 1 at E_lo/2 and is 1 below (``ramp``).  EXFOR asymmetric
errors: ``delta = (d+ + d-)/2`` when DATA-ERR is blank.  12C: groups Delta Z = 1..3 (Toshito 2007
Table III, EXFOR O1044 subentry 7 Delta Z = 1, 2), applied to the H and O rows; Delta Z = 4..6
f = 1, flagged.  4He: one group Delta Z >= 1 from EXFOR O2441 H (subentry 12) and O
(subentry 14) rows, separately.  Not a clinical claim.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
from numpy.typing import NDArray

from ionmc.data.ame import AmeEntry, nuclear_mass_mev
from ionmc.data.exfor import parse_entry
from ionmc.nuclear import ion_xs
from ionmc.nuclear.ion_partition import nucfrg2_channels

Ame = Mapping[tuple[int, int], AmeEntry]
ELEMENTS: tuple[tuple[str, int, int], ...] = (
    ("H", 1, 1),
    ("C", 6, 12),
    ("N", 7, 14),
    ("O", 8, 16),
    ("P", 15, 31),
    ("Ca", 20, 40),
)  # decision 0047 section 14 target nuclides
NDZ = 9  # Delta Z = 0..8
# (projectile) -> family -> (elements the family factor is applied to, molecule multiplicities)
FAMILIES: dict[tuple[int, int], dict[str, tuple[tuple[str, ...], dict[str, int]]]] = {
    (6, 12): {"water": (("H", "O"), {"H": 2, "O": 1})},
    (2, 4): {"H": (("H",), {"H": 1}), "O": (("O",), {"O": 1})},
}
GROUPS: dict[tuple[int, int], dict[int, tuple[int, ...]]] = {
    (6, 12): {1: (1,), 2: (2,), 3: (3,)},
    (2, 4): {1: (1, 2)},
}
SOURCES = {"toshito": "toshito-2007-arxiv", "o1044": "exfor-o1044", "o2441": "exfor-o2441"}


@dataclass(frozen=True)
class NodeChannels:
    """Normalised channels of one (projectile, element, E): ``sigma_mb`` sums to
    ``sigma_r_mb - dropped_mb`` (zero channels when ``sigma_r_mb`` = 0)."""

    za: NDArray[np.int64]
    origin: NDArray[np.int64]
    sigma_mb: NDArray[np.float64]
    sigma_r_mb: float
    dropped_mb: float
    n_r: float
    counts: NDArray[np.int64]
    weights: NDArray[np.float64]


@dataclass(frozen=True)
class DataPoint:
    group: int
    family: str
    e_per_u: float
    sigma_mb: float
    delta_mb: float
    dataset_id: str


def channel_node(zp: int, ap: int, zt: int, at: int, e: float, ame: Ame) -> NodeChannels:
    ch = nucfrg2_channels(zp, ap, zt, at, float(e), ame=ame)
    sig_r = float(
        ion_xs.sigma_r_tripathi(
            e,
            zp,
            ap,
            zt,
            at,
            m_p_mev=nuclear_mass_mev(dict(ame), zp, ap),  # AME2020 masses, never the fallback
            m_t_mev=nuclear_mass_mev(dict(ame), zt, at),
        )
    )
    s = np.array(ch.sigma_mb, dtype=np.float64)
    if sig_r <= 0.0 or s.size == 0 or float(s.sum()) <= 0.0:  # no reaction
        sig_r = max(sig_r, 0.0)
        s = np.zeros_like(s)
        dropped = 0.0
    else:
        dropped = float(ch.dropped_sigma_mb)
        s = s * ((sig_r - dropped) / float(s.sum()))
    return NodeChannels(
        np.asarray(ch.za, dtype=np.int64),
        np.asarray(ch.origin_za, dtype=np.int64),
        s,
        sig_r,
        dropped,
        float(ch.n_r),
        np.asarray(ch.partition_counts, dtype=np.int64),
        np.asarray(ch.partition_w, dtype=np.float64),
    )


def group_sums(node: NodeChannels, zp: int) -> NDArray[np.float64]:
    """Channel sigma [mb] summed per Delta Z = Z_P - Z_F (length ``NDZ``)."""
    out = np.zeros(NDZ, dtype=np.float64)
    for zf, s in zip(node.za[:, 0], node.sigma_mb, strict=True):
        out[zp - int(zf)] += s
    return out


def apply_factors(node: NodeChannels, zp: int, f: Sequence[float]) -> NDArray[np.float64]:
    """Calibrated channel sigma: charge-changing groups times ``f[dz]``, Delta Z = 0 times S."""
    dz = zp - node.za[:, 0]
    fac = np.asarray(f, dtype=np.float64)[dz]
    s = node.sigma_mb * np.where(dz >= 1, fac, 1.0)
    w0 = float(node.sigma_mb[dz == 0].sum())
    if np.any(fac[dz >= 1] != 1.0) and node.sigma_r_mb > 0.0:
        if w0 <= 0.0:
            return np.full_like(s, np.nan)
        s[dz == 0] *= (node.sigma_r_mb - node.dropped_mb - float(s[dz >= 1].sum())) / w0
    return s


def q_value(node: NodeChannels, zp: int, f: Sequence[float]) -> float:
    """``Q = sum_{dz>=1} f W / (sigma_R - dropped)`` (nan at sigma_R = 0)."""
    eff = node.sigma_r_mb - node.dropped_mb
    if node.sigma_r_mb <= 0.0 or eff <= 0.0:
        return float("nan")
    w = group_sums(node, zp)
    return float(np.dot(np.asarray(f, dtype=np.float64)[1:], w[1:]) / eff)


# ---------------------------------------------------------------------------------------------
# data points
# ---------------------------------------------------------------------------------------------
def toshito_points(doc: Mapping[str, Any]) -> list[DataPoint]:
    return [
        DataPoint(
            int(r["dz"]), "water", float(r["e_mev_u"]), float(r["sigma_mb"]), float(r["unc_mb"]),
            "toshito-2007-arxiv Table III",
        )
        for r in doc["own_measurements"]
    ]  # fmt: skip


def _sub(entry: Any, number: str) -> Any:
    (s,) = [x for x in entry.subentries if x.subentry_id == number]
    return s


def o1044_points(text: str) -> list[DataPoint]:
    """Water subentry 7: ELEMENT 5 -> Delta Z = 1, 4 -> 2; EN [MeV total] / A_P = 12."""
    s = _sub(parse_entry(text), "O1044007")
    h = s.data.heads
    out = []
    for row in s.data.rows:
        z_frag = int(row[h.index("ELEMENT")])
        if 6 - z_frag in (1, 2):
            out.append(
                DataPoint(
                    6 - z_frag, "water", row[h.index("EN")] / 12.0, row[h.index("DATA")],
                    row[h.index("ERR-T")], "exfor-o1044 O1044007",
                )
            )  # fmt: skip
    return out


def o2441_points(text: str) -> list[DataPoint]:
    """4He TCC on H (subentry 12) and O (subentry 14); EN in MeV/A; delta = DATA-ERR, else the
    mean of the asymmetric errors."""
    entry = parse_entry(text)
    out = []
    for number, fam in (("O2441012", "H"), ("O2441014", "O")):
        s = _sub(entry, number)
        h = s.data.heads
        for row in s.data.rows:
            d = row[h.index("DATA-ERR")]
            if d is None:
                d = 0.5 * (row[h.index("+DATA-ERR")] + row[h.index("-DATA-ERR")])
            out.append(
                DataPoint(
                    1, fam, row[h.index("EN")], row[h.index("DATA")], d, f"exfor-o2441 {number}"
                )
            )  # fmt: skip
    return out


# ---------------------------------------------------------------------------------------------
# calibration
# ---------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class Calibration:
    zp: int
    ap: int
    status: str  # "calibrated" | "uncalibrated" | "infeasible"
    reason: str
    factors: dict[str, list[float]]  # element symbol -> f[dz], dz = 0..8
    groups: list[dict[str, Any]]
    points: list[dict[str, Any]]
    q_range: dict[str, list[float]]
    e_lo: float = 0.0

    def f_for(self, symbol: str, e_per_u: float | None = None) -> list[float]:
        """Factors by Delta Z; with ``e_per_u`` the A-4 ramp is applied (``None``: plateau)."""
        f = self.factors.get(symbol, [1.0] * NDZ)
        if e_per_u is None or self.e_lo <= 0.0:
            return f
        r = ramp(float(e_per_u), self.e_lo)
        return [1.0 + (x - 1.0) * r for x in f]

    def to_json(self) -> dict[str, Any]:
        return {
            "status": self.status, "reason": self.reason, "factors": self.factors,
            "groups": self.groups, "points": self.points, "q_range": self.q_range,
            "e_lo_mev_u": self.e_lo,
            "ramp": "factors act at E >= e_lo; linear to 1 at e_lo/2; 1 below (amendment A-4)",
        }  # fmt: skip


def ramp(e: float, e_lo: float) -> float:
    """A-4 ramp: 1 at E >= E_lo, linear to 0 at E_lo/2, 0 below."""
    return float(min(1.0, max(0.0, (e - 0.5 * e_lo) / (0.5 * e_lo))))


NodeFn = Callable[[int, int, int, int, float], NodeChannels]


REQUIRED: dict[tuple[int, int], dict[str, tuple[int, ...]]] = {
    (6, 12): {"water": (1, 2, 3)},
    (2, 4): {"H": (1,), "O": (1,)},
}


def missing_calibration(cal: Calibration) -> list[str]:
    """Why ``cal`` is not a complete calibration (empty list: complete): status must be
    "calibrated" with every required family/group present."""
    out = [] if cal.status == "calibrated" else [f"status {cal.status!r}: {cal.reason}"]
    have = {(g["family"], g["group"]) for g in cal.groups}
    for fam, groups in REQUIRED.get((cal.zp, cal.ap), {}).items():
        out += [f"missing {fam} group {g}" for g in groups if (fam, g) not in have]
    return out


def uncalibrated(zp: int, ap: int, reason: str) -> Calibration:
    return Calibration(zp, ap, "uncalibrated", reason, {}, [], [], {})


def derive_calibration(
    zp: int,
    ap: int,
    points: Sequence[DataPoint],
    grid: NDArray[np.float64],
    node_fn: NodeFn,
) -> Calibration:
    """The frozen algorithm (module docstring) for projectile (zp, ap); ``node_fn`` evaluates a
    node. Infeasible Q (>= 1 at any node) reverts to f = 1 with status "infeasible"."""
    key = (zp, ap)
    if key not in FAMILIES or not points:
        return uncalibrated(zp, ap, "no calibration data (f = 1, flagged)")
    nuc = {sym: (z, a) for sym, z, a in ELEMENTS}
    factors: dict[str, list[float]] = {}
    groups: list[dict[str, Any]] = []
    plist: list[dict[str, Any]] = []
    e_lo = min(p.e_per_u for p in points)
    for fam, (elems, mult) in FAMILIES[key].items():
        f_vec = [1.0] * NDZ
        for gk, dzs in GROUPS[key].items():
            used = [p for p in points if p.family == fam and p.group == gk]
            if not used:
                continue
            num = 0.0
            den = 0.0
            rows = []
            for p in used:
                nodes = {s: node_fn(zp, ap, *nuc[s], p.e_per_u) for s in mult}
                sig_rm = sum(m * nodes[s].sigma_r_mb for s, m in mult.items())
                w_mb = sum(
                    float(m * group_sums(nodes[s], zp)[list(dzs)].sum()) for s, m in mult.items()
                )
                w = w_mb / sig_rm
                r = (p.sigma_mb / sig_rm) / w
                d = p.delta_mb / (sig_rm * w)
                num += r / d**2
                den += 1.0 / d**2
                rows.append((p, sig_rm, w))
            f = num / den
            for dz in dzs:
                f_vec[dz] = f
            groups.append(
                {
                    "family": fam,
                    "group": gk,
                    "dz": list(dzs),
                    "factor": f,
                    "n_points": len(used),
                    "uncalibrated_to_calibrated": [1.0, f],
                }  # fmt: skip
            )
            for p, sig_rm, w in rows:
                model = f * w * sig_rm
                tol = max(2.0 * p.delta_mb, 0.10 * p.sigma_mb)
                plist.append(
                    {"family": fam, "group": gk, "source": p.dataset_id, "e_per_u": p.e_per_u,
                     "sigma_data_mb": p.sigma_mb, "delta_mb": p.delta_mb,
                     "sigma_uncalibrated_mb": w * sig_rm, "sigma_calibrated_mb": model,
                     "residual_mb": model - p.sigma_mb, "tolerance_mb": tol,
                     "within_tolerance": bool(abs(model - p.sigma_mb) <= tol)}
                )  # fmt: skip
        for sym in elems:
            factors[sym] = list(f_vec)
    q_range: dict[str, list[float]] = {}
    feasible = True
    for sym, f_vec in factors.items():
        qs = [
            q_value(
                node_fn(zp, ap, *nuc[sym], float(e)),
                zp,
                [1.0 + (x - 1.0) * ramp(float(e), e_lo) for x in f_vec],
            )
            for e in grid
        ]
        qs = [q for q in qs if np.isfinite(q)]
        q_range[sym] = [min(qs), max(qs)]
        feasible &= max(qs) < 1.0
    if not feasible:
        return Calibration(
            zp,
            ap,
            "infeasible",
            "Q >= 1 at a node: reverted to uncalibrated",
            {},
            groups,
            plist,
            q_range, e_lo,
        )  # fmt: skip
    return Calibration(zp, ap, "calibrated", "", factors, groups, plist, q_range, e_lo)


def calibrated_sigma(
    cal: Calibration, symbol: str, zp: int, node: NodeChannels, e_per_u: float
) -> NDArray[np.float64]:
    return apply_factors(node, zp, cal.f_for(symbol, e_per_u))
