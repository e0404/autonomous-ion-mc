"""V3-009 S8b grader: sealed ionmc summaries against the TOPAS records (pre-registered rules).

Reads ONLY the sealed summaries (digest-checked against ``seal-manifest.json``), the TOPAS records
(``topas/case-<n>.json``, bound to ``topas/index.json``) and nothing else; never runs transport.
Rules (plan B.4/B.5, brief s8b-brief.md, decisions s8b-decisions.md 1-8): tolerance set per
projectile (He, C calibrated; O uncalibrated); every plane is anchored at the TOPAS R80_T; a
multi-point row passes at a case only if EVERY graded point passes; point differences only (SEs
are reported); a FAIL is never overwritten (records are write-once) and ``heldout`` refuses unless
the committed ``main.json`` verifies against the digest it records.  JSON has ``null`` for
undefined values (parser and dumper).

Validity gate (decision 0047 section 6, S8b decision 8): before ANY comparison is computed, every
case unit and control unit a command uses must be within its CONS-5 counter bounds as recorded
(``counters_summary.combined.within_bounds``; nuclear-off units carry none and pass); otherwise the
command refuses ("evidence failed closed").

CONS-5 is RECOMPUTED from the stored counts / fractions against the frozen thresholds (the stored
``within_bounds`` is reported, never trusted; stored bounds that differ from the frozen ones refuse);
a unit without counters is acceptable only for the nuclear-off units (``nuclear`` False, control
``none``).  A gating row never PASSES unless its negative control FAILED (ATT: NOT PROVEN + STOP,
LAT-FRAG: report-only, other rows: NOT PROVEN); ``heldout`` inherits the control outcomes recorded
in ``main.json``.  Every (row, case) carries an ``evidence_class``: TD-FULL-N and ATT at cases 8-10
are "seen-reference" (TOPAS point values were displayed before campaign 2) and never count as blind
evidence.

Subcommands: ``cons5`` (every sealed unit's counters as recorded; no TOPAS file is read),
``thin-he`` (case 11 against the TOPAS case 11 only, control ``thinctl-He`` must fail), ``main`` /
``heldout`` (the full pre-registered rows; refuse unless every involved unit is valid; ``heldout``
also needs the committed ``main.json`` with a matching digest), ``report``.  Not a clinical claim.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RESULTS = ROOT / "validation/results/nuclear/v3-009"
GRADING = RESULTS / "grading"
SCHEMA = "ionmc-v3009-grading-1"
CASES: dict[int, tuple[str, float]] = {
    1: ("He", 120.0), 2: ("He", 220.0), 3: ("C", 200.0), 4: ("C", 400.0), 5: ("O", 150.0),
    6: ("O", 300.0), 7: ("O", 400.0), 8: ("He", 180.0), 9: ("C", 300.0), 10: ("O", 250.0),
    11: ("He", 220.0), 12: ("C", 400.0), 13: ("O", 400.0),
}  # fmt: skip
MAIN_CASES, HELD_CASES, THIN_CASES = (1, 2, 3, 4, 5, 6, 7), (8, 9, 10), (11, 12, 13)
Z_P = {"He": 2, "C": 6, "O": 8}
TOL_SET = {"He": "calibrated", "C": "calibrated", "O": "uncalibrated"}
TOL: dict[str, dict[str, float]] = {
    "calibrated": {"buildz_light": 0.25, "buildz_heavy": 0.40, "dist_rel": 0.20, "dist_abs": 0.01,
                   "thin": 0.35},
    "uncalibrated": {"buildz_light": 0.40, "buildz_heavy": 0.50, "dist_rel": 0.30, "dist_abs": 0.015,
                     "thin": 0.50},
}  # fmt: skip
R80_REL, R80_CAP_MM, R80_FLOOR_MM, WIDTH_REL = 0.0035, 1.0, 0.05, 0.10
ATT_MU_REL, ATT_GATE_SE = 0.06, 0.025
LAT_WIDTH_REL, SR1_FLAG = 0.30, 0.02
PITCH_MM, FRACTIONS = 2.0, (0.25, 0.5, 0.75, 0.95)
# control -> (row, TOPAS case with the control's ion and energy)
CONTROLS: dict[str, tuple[str, int]] = {
    "att-He": ("att", 2), "att-C": ("att", 4), "att-O": ("att", 7),
    "buildz-He": ("build_z", 2), "buildz-C": ("build_z", 4), "buildz-O": ("build_z", 7),
    "dist-C": ("dist", 4), "dist-O": ("dist", 7), "lat-O": ("lat_frag", 7),
    "tdfulln-C": ("td_full_n", 4), "tdfulln-O": ("td_full_n", 7),
    "thinctl-He": ("thin", 11), "thinctl-C": ("thin", 12), "thinctl-O": ("thin", 13),
}  # fmt: skip
ROWS = ("td_full_n", "att", "build_z", "dist", "lat_frag")
ROW_LABEL = {"td_full_n": "TD-FULL-N", "att": "ATT", "build_z": "BUILD-Z", "dist": "DIST",
             "lat_frag": "LAT-FRAG", "thin": "THIN"}  # fmt: skip
SEEN_CLASS = "seen-reference (orchestrator 2026-12-08: TOPAS point values displayed)"
SEEN_ROWS = frozenset((r, c) for r in ("TD-FULL-N", "ATT") for c in (8, 9, 10))
NOT_PROVEN = "NOT PROVEN \u2014 control not discriminating"
# FROZEN CONS-5 thresholds (src/ionmc/transport/run.py CONS5_BOUNDS / CONS5_EXACT_ZERO; plan row
# CONS-5; decision 0047 sections 5, 6, 9): the grader recomputes every violation from the stored
# counts / fractions against these and refuses if a summary's stored bounds differ.
FROZEN_BOUNDS: dict[str, float] = {
    "generation_cap_overflow": 1e-3, "fragment_above_domain": 1e-4, "fragment_untabulated": 1e-4,
    "partition_failure": 1e-4, "fragment_above_domain_energy_fraction": 1e-4,
}  # fmt: skip
FROZEN_EXACT_ZERO: tuple[str, ...] = ("queue_overflow", "genealogy_overflow")
COUNT_BOUNDS = ("generation_cap_overflow", "fragment_above_domain", "fragment_untabulated",
                "partition_failure")  # fraction = count / n_histories  # fmt: skip
ENERGY_FRACTION = "fragment_above_domain_energy_fraction"  # no count: stored, finite, >= 0
NUCLEAR_OFF_UNITS = frozenset({"tdfulln-C", "tdfulln-O"})  # the only units without counters
FROZEN_STORED_BOUNDS = {**FROZEN_BOUNDS, "exact_zero": list(FROZEN_EXACT_ZERO)}


class GradeError(ValueError):
    """A digest, structure or ordering check failed (fail closed)."""


def _obs() -> Any:
    spec = importlib.util.spec_from_file_location("_v3009_obs_grade", HERE / "v3009_observables.py")
    assert spec is not None and spec.loader is not None
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


O = _obs()  # noqa: E741  (the plane / tail definitions of the sealed observables)


# ----------------------------------------------------------------------------- io
def loads(text: str) -> Any:
    """JSON with the NaN / Infinity tokens of the sealed summaries read as ``None``."""
    return json.loads(text, parse_constant=lambda _c: None)


def clean(o: Any) -> Any:
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, float) and not math.isfinite(o):
        return None
    return o


def dumps(o: Any) -> str:
    return json.dumps(clean(o), sort_keys=True, indent=1, allow_nan=False) + "\n"


def sha(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def verify_summaries(results: Path, names: list[str]) -> dict[str, Any]:
    """Digest checks of the sealed summaries against ``seal-manifest.json`` BEFORE any number is
    read; returns ``{"summaries": {file name: parsed}, "digests": {file name: sha256}}``."""
    man = loads((results / "seal-manifest.json").read_text())
    out: dict[str, Any] = {"summaries": {}, "digests": {}}
    for nm in names:
        raw = (results / nm).read_bytes()
        want = man["digests"].get(f"summary/{nm}")
        if want is None or sha(raw) != want:
            raise GradeError(f"{nm}: sha256 differs from seal-manifest.json")
        out["digests"][nm] = want
        out["summaries"][nm] = loads(raw.decode())
    return out


def verify_topas(results: Path, cases: list[int]) -> dict[str, Any]:
    """The TOPAS case records, bound to ``topas/index.json`` (run ids of the four parts)."""
    index = loads((results / "topas/index.json").read_text())
    out: dict[str, Any] = {"topas": {}, "digests": {}}
    for c in cases:
        raw = (results / f"topas/case-{c}.json").read_bytes()
        rec = loads(raw.decode())
        ids = [r["run_id"] for r in sorted(index["runs"], key=lambda r: r["part"]) if r["case"] == c]
        if rec.get("case") != c or rec.get("run_ids") != ids or len(ids) != 4:
            raise GradeError(f"topas/case-{c}.json: run ids differ from topas/index.json")
        out["topas"][c] = rec
        out["digests"][f"topas/case-{c}.json"] = sha(raw)
    out["digests"]["topas/index.json"] = sha((results / "topas/index.json").read_bytes())
    return out


def _count(c: dict[str, Any], k: str, what: str) -> int | None:
    v: Any = c.get("counts", {}).get(k)
    if v is None:
        return None
    if isinstance(v, bool) or not isinstance(v, int) or v < 0:
        raise GradeError(f"{what}: count {k} = {v!r} is not a non-negative integer")
    return int(v)


def recompute_violations(c: dict[str, Any], what: str) -> list[str]:
    """Violated counters of one stored CONS-5 block, RECOMPUTED against the FROZEN thresholds:
    every count-based fraction is ``counts[k] / n_histories`` and the stored fraction must agree
    (relative 1e-12) or the block is refused; the exact-zero counters are checked on the counts;
    the energy fraction (no count) is taken from the stored value (finite, >= 0).  The stored
    bounds must equal the frozen ones (else refuse)."""
    if c.get("bounds") != FROZEN_STORED_BOUNDS:
        raise GradeError(f"{what}: stored CONS-5 bounds differ from the frozen bounds")
    n = c.get("n_histories")
    if isinstance(n, bool) or not isinstance(n, int) or n <= 0:
        raise GradeError(f"{what}: n_histories {n!r} is not a positive integer")
    viol = []
    for k in COUNT_BOUNDS:
        cnt = _count(c, k, what)
        if cnt is None:
            viol.append(f"{k}:missing")
            continue
        frac = cnt / n
        stored = c.get("fractions", {}).get(k)
        if (not isinstance(stored, (int, float)) or isinstance(stored, bool)
                or not math.isclose(stored, frac, rel_tol=1e-12, abs_tol=0.0)):  # fmt: skip
            raise GradeError(f"{what}: stored fraction {k} = {stored!r} differs from "
                             f"count / n_histories = {frac!r}")  # fmt: skip
        if frac > FROZEN_BOUNDS[k]:
            viol.append(k)
    e = c.get("fractions", {}).get(ENERGY_FRACTION)
    if e is None:
        viol.append(f"{ENERGY_FRACTION}:missing")
    elif isinstance(e, bool) or not isinstance(e, (int, float)) or not math.isfinite(e) or e < 0.0:
        raise GradeError(f"{what}: {ENERGY_FRACTION} = {e!r} is not a finite non-negative value")
    elif e > FROZEN_BOUNDS[ENERGY_FRACTION]:
        viol.append(ENERGY_FRACTION)
    for k in FROZEN_EXACT_ZERO:
        cnt = _count(c, k, what)
        if cnt is None:
            viol.append(f"{k}:missing")
        elif cnt != 0:
            viol.append(k)
    return sorted(viol)


def unit_status(s: dict[str, Any], what: str = "unit") -> dict[str, Any]:
    """CONS-5 status of one sealed unit, RECOMPUTED against the frozen thresholds (the stored
    ``within_bounds`` is reported, not trusted).  Counters may be absent ONLY for the frozen
    ``NUCLEAR_OFF_UNITS`` (tdfulln-C/O, by unit name, with ``nuclear`` False and control ``none``);
    any other unit without counters is out."""
    c = (s.get("counters_summary") or {}).get("combined")
    if c is None:
        if (s.get("unit") in NUCLEAR_OFF_UNITS and s.get("nuclear") is False
                and s.get("control") == "none"):  # fmt: skip
            return {"has_counters": False, "within_bounds": None, "violations": [],
                    "nuclear_off": True}  # fmt: skip
        return {"has_counters": False, "within_bounds": False, "violations": ["no_counters"],
                "nuclear_off": False}  # fmt: skip
    n_sum = s.get("n")
    if isinstance(n_sum, bool) or not isinstance(n_sum, int) or c.get("n_histories") != n_sum:
        raise GradeError(f"{what}: combined n_histories {c.get('n_histories')!r} differs from the "
                         f"summary's history count n = {n_sum!r}")  # fmt: skip
    shards = (s.get("counters_summary") or {}).get("per_shard") or []
    if shards:
        if sum(sh.get("n_histories", -1) for sh in shards) != n_sum:
            raise GradeError(f"{what}: per-shard n_histories do not sum to n = {n_sum}")
        for k in (*COUNT_BOUNDS, *FROZEN_EXACT_ZERO):
            tot = sum(sh.get("counts", {}).get(k, 0) for sh in shards)
            if tot != c.get("counts", {}).get(k, 0):
                raise GradeError(f"{what}: per-shard counts of {k} do not sum to the combined count")
    viol = recompute_violations(c, what)
    return {"has_counters": True, "within_bounds": not viol, "violations": viol,
            "stored_within_bounds": c.get("within_bounds"), "stored_violations": c.get("violations")}  # fmt: skip


def gate_units(units: dict[str, dict[str, Any]]) -> None:
    """Refuse (no comparison is computed) if any unit is out of the frozen CONS-5 bounds."""
    st = {u: unit_status(s, u) for u, s in sorted(units.items())}
    bad = {u: v["violations"] for u, v in st.items() if v["within_bounds"] is False}
    if bad:
        names = ", ".join(f"{u} ({len(v)} violation(s))" for u, v in bad.items())
        raise GradeError("evidence failed closed (CONS-5, decision 0047 section 6): units out of "
                         f"bounds: {names}; no comparison is computed")  # fmt: skip


# ----------------------------------------------------------------------------- helpers
def rel(a: float | None, b: float | None) -> float | None:
    """|a / b - 1|; ``None`` if undefined."""
    if a is None or b is None or b == 0.0:
        return None
    return abs(a / b - 1.0)


def _pt(**kw: Any) -> dict[str, Any]:
    return kw


def _plane(r80: float, f: float, n: int) -> int:
    return int(O.plane_index(r80, f, PITCH_MM, n))


# ----------------------------------------------------------------------------- metrics (pure)
def td_full_n(s: dict[str, Any], t: dict[str, Any]) -> dict[str, Any]:
    r80t = t["point"]["r80_t_mm"]
    tol_a = max(min(R80_REL * r80t, R80_CAP_MM), R80_FLOOR_MM)
    da = abs(s["r80_mm"] - r80t)
    rb = rel(s["r20_minus_r80_mm"], t["point"]["r20_minus_r80_mm"])
    a = _pt(ionmc=s["r80_mm"], topas=r80t, diff_mm=da, tol_mm=tol_a, **{"pass": da <= tol_a})
    b = _pt(ionmc=s["r20_minus_r80_mm"], topas=t["point"]["r20_minus_r80_mm"], rel=rb,
            tol=WIDTH_REL, **{"pass": rb is not None and rb <= WIDTH_REL})  # fmt: skip
    return {"a": a, "b": b, "pass": a["pass"] and b["pass"],
            "ionmc_r80_batch_se_mm": s.get("r80_batch_se_mm"),
            "topas_r80_se_mm": t["se_part_to_part"].get("r80_t_mm")}  # fmt: skip


def att_se_rel(s_val: float, n: int) -> float:
    """Relative SE of mu = -ln S / x* at N histories (plan B.5): sqrt((1 - S) / (N S)) / ln(1/S)."""
    return math.sqrt((1.0 - s_val) / (n * s_val)) / math.log(1.0 / s_val)


def att(s: dict[str, Any], t: dict[str, Any], n_ionmc: int, n_topas: int) -> dict[str, Any]:
    r80t = t["point"]["r80_t_mm"]
    x_star = 0.9 * r80t
    surv = s["survival_primary_zp"]
    k = _plane(0.9 * r80t, 1.0, len(surv))
    s_i, s_t = surv[k], t["point"]["s_xstar_all_gen"]
    if not (s_i and s_t and 0.0 < s_i < 1.0 and 0.0 < s_t < 1.0):
        return {"k_star": k, "s_ionmc": s_i, "s_topas": s_t, "pass": False, "gating": False,
                "reason": "S outside (0, 1)"}  # fmt: skip
    mu_i, mu_t = -math.log(s_i) / x_star, -math.log(s_t) / x_star
    r = rel(mu_i, mu_t)
    se_i, se_t = att_se_rel(s_t, n_ionmc), att_se_rel(s_t, n_topas)
    se = math.hypot(se_i, se_t)
    return {"k_star": k, "x_star_mm": x_star, "s_ionmc": s_i, "s_topas": s_t, "mu_ionmc": mu_i,
            "mu_topas": mu_t, "rel": r, "tol": ATT_MU_REL, "pass": r is not None and r <= ATT_MU_REL,
            "se_rel_ionmc": se_i, "se_rel_topas": se_t, "se_rel_combined": se,
            "gating": se <= ATT_GATE_SE, "topas_s_primary_only": t["point"].get("s_xstar_primary_only")}  # fmt: skip


def build_z(
    s: dict[str, Any], t: dict[str, Any], z_p: int, tols: dict[str, float]
) -> dict[str, Any]:
    r80t = t["point"]["r80_t_mm"]
    pts = []
    for z in range(1, z_p):
        curve = s["fluence_per_z_2mm"][str(z)]
        tol = tols["buildz_light"] if z <= 2 else tols["buildz_heavy"]
        for fi, f in enumerate(FRACTIONS):
            k = _plane(r80t, f, len(curve))
            v_i, v_t = curve[k], t["point"]["plane_values"][f"z{z}"][fi]
            r = rel(v_i, v_t)
            ok = (v_i == 0.0) if (v_t == 0.0 and v_i is not None) else (r is not None and r <= tol)
            pts.append(
                _pt(z=z, f=f, k=k, ionmc=v_i, topas=v_t, rel=r, tol=tol, **{"pass": bool(ok)})
            )
    return {"points": pts, "pass": all(p["pass"] for p in pts)}


def dist(s: dict[str, Any], t: dict[str, Any], tols: dict[str, float]) -> dict[str, Any]:
    r80t = t["point"]["r80_t_mm"]
    grid = s["idd_mev_per_primary_1mm"]
    import numpy as np  # noqa: PLC0415

    y = np.asarray([0.0 if v is None else v for v in grid], dtype=np.float64)
    z_mm = O.centres(y.size, 1.0)
    tails_i = O.tail_fractions(z_mm, y, r80t)  # the same function as the TOPAS record, R80_T anchor
    tot = float(y.sum())
    peak_i = float(y.max()) / tot if tot > 0.0 else None
    tails_t = t["point"]["tail_fractions"]
    peak_t = t["point"].get("idd_peak_fraction")
    if peak_t is None:
        raise GradeError("TOPAS record lacks idd_peak_fraction (records extension required)")
    pts = []
    for k, (a, b) in enumerate(zip(tails_i, tails_t, strict=True), start=1):
        a = None if (a is None or (isinstance(a, float) and math.isnan(a))) else float(a)
        d = None if (a is None or b is None) else abs(a - b)
        r = rel(a, b)
        ok_rel = (r is not None and r <= tols["dist_rel"]) or (b == 0.0 and a == 0.0)
        ok_abs = d is not None and d <= tols["dist_abs"] * peak_t
        pts.append(_pt(bin=k, ionmc=a, topas=b, abs_diff=d, rel=r, rel_tol=tols["dist_rel"],
                       abs_tol=tols["dist_abs"] * peak_t, pass_rel=bool(ok_rel),
                       pass_abs=bool(ok_abs), **{"pass": bool(ok_rel or ok_abs)}))  # fmt: skip
    return {"points": pts, "pass": all(p["pass"] for p in pts), "peak_fraction_topas": peak_t,
            "peak_fraction_ionmc": peak_i,
            "ionmc_tails_own_r80_anchor_report": s.get("tail_fractions_r80_plus_1_to_10cm")}  # fmt: skip


def lat_frag(s: dict[str, Any], t: dict[str, Any]) -> dict[str, Any]:
    r80_i, r80t = s["r80_mm"], t["point"]["r80_t_mm"]
    n = len(s["survival_primary_zp"])
    pts = []
    for z in (1, 2):
        for fi, f in enumerate((0.5, 0.95)):
            m_i = s["lateral_second_moment_mm2_z1_z2_at_0p5_0p95_r80"][str(z)][fi]
            m_t = t["point"]["lateral_second_moment_mm2"][f"z{z}"][fi]
            k_i, k_t = _plane(r80_i, f, n), _plane(r80t, f, n)
            graded = abs(k_i - k_t) <= 1
            w_i = math.sqrt(m_i) if m_i is not None and m_i >= 0.0 else None
            w_t = math.sqrt(m_t) if m_t is not None and m_t >= 0.0 else None
            r = rel(w_i, w_t)
            pts.append(_pt(z=z, f=f, k_ionmc=k_i, k_topas=k_t, dk=k_i - k_t, graded=graded,
                           reason=None if graded else f"plane mismatch dk = {k_i - k_t}",
                           width_ionmc=w_i, width_topas=w_t, rel=r, tol=LAT_WIDTH_REL,
                           **{"pass": bool(r is not None and r <= LAT_WIDTH_REL)}))  # fmt: skip
    g = [p for p in pts if p["graded"]]
    return {"points": pts, "pass": (all(p["pass"] for p in g) if g else None)}


def thin(s: dict[str, Any], t: dict[str, Any], z_p: int, tols: dict[str, float]) -> dict[str, Any]:
    fl = s["fluence_per_z_2mm"]
    ent = sum(fl[str(z_p)][:3]) / 3.0
    pts = []
    for z in (z_p - 1, z_p - 2):
        if z < 1:  # He: Z_P - 2 = 0 is not scored
            continue
        v_i = fl[str(z)][-1] / ent if ent > 0.0 else None
        v_t = t["point"]["thin_partial"].get(f"z{z}")
        r = rel(v_i, v_t)
        pts.append(_pt(z=z, ionmc=v_i, topas=v_t, rel=r, tol=tols["thin"],
                       **{"pass": r is not None and r <= tols["thin"]}))  # fmt: skip
    return {"points": pts, "pass": all(p["pass"] for p in pts)}


def sr1(s: dict[str, Any]) -> dict[str, Any]:
    """M_estimate = (m_num_p + m_num_d + m_num_t) / initial_mev (results.py), a FRACTION of E0."""
    m = s["sr1"]["M_estimate"]
    if m is None or not 0.0 <= m <= 1.0:
        raise GradeError(f"sr1.M_estimate {m!r} is not a fraction of E0")
    return {"M_estimate": m, "threshold": SR1_FLAG, "approximation_dominant": m > SR1_FLAG}


def cons5(units: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """The CONS-5 bounds row of the graded units, recomputed against the frozen thresholds."""
    per = {name: unit_status(s, name) for name, s in sorted(units.items())}
    return {"units": per, "frozen_bounds": FROZEN_STORED_BOUNDS,
            "verdict": "PASS" if all(v["within_bounds"] is not False for v in per.values()) else "FAIL"}  # fmt: skip


# ----------------------------------------------------------------------------- composition
def evidence_class(row: str, case: int) -> str:
    """"blind", or the seen-reference class (TD-FULL-N and ATT at the held-out cases 8-10, whose
    TOPAS point values were displayed before campaign 2); the verdict is kept either way."""
    return SEEN_CLASS if (ROW_LABEL[row], case) in SEEN_ROWS else "blind"


def grade_case(c: int, s: dict[str, Any], t: dict[str, Any]) -> dict[str, Any]:
    ion, e = CASES[c]
    tols = TOL[TOL_SET[ion]]
    out: dict[str, Any] = {"case": c, "ion": ion, "e_per_u": e, "tolerance_set": TOL_SET[ion],
                           "r80_t_mm": t["point"].get("r80_t_mm"), "sr1": sr1(s)}  # fmt: skip
    if c in THIN_CASES:
        out["thin"] = thin(s, t, Z_P[ion], tols)
        out["evidence_class"] = {"thin": evidence_class("thin", c)}
        return out
    out["evidence_class"] = {r: evidence_class(r, c) for r in ROWS}
    flag = out["sr1"]["approximation_dominant"]
    out["td_full_n"] = td_full_n(s, t)
    out["att"] = att(s, t, int(s["n"]), int(t["n_total"]))
    out["build_z"] = {**build_z(s, t, Z_P[ion], tols), "flag_approximation_dominant": flag}
    out["dist"] = {**dist(s, t, tols), "flag_approximation_dominant": flag}
    out["lat_frag"] = lat_frag(s, t)
    return out


def grade_control(name: str, s: dict[str, Any], t: dict[str, Any]) -> dict[str, Any]:
    """A control must FAIL its row; ``failed`` False is a flag (ATT: STOP, LAT: row becomes report)."""
    row, c = CONTROLS[name]
    ion = CASES[c][0]
    tols = TOL[TOL_SET[ion]]
    if row == "td_full_n":
        td, d = td_full_n(s, t), dist(s, t, tols)
        res: dict[str, Any] = {"td_full_n_a": td["a"], "dist_pass": d["pass"]}
        failed = (not td["a"]["pass"]) or (not d["pass"])
    elif row == "att":
        res = att(s, t, int(s["n"]), int(t["n_total"]))
        failed = not res["pass"]
    elif row == "build_z":
        res = build_z(s, t, Z_P[ion], tols)
        failed = not res["pass"]
    elif row == "dist":
        res = dist(s, t, tols)
        failed = not res["pass"]
    elif row == "lat_frag":
        res = lat_frag(s, t)
        failed = res["pass"] is not True
    else:
        res = thin(s, t, Z_P[ion], tols)
        failed = not res["pass"]
    return {"control": name, "row": row, "topas_case": c, "failed": bool(failed), "result": res}


def row_control_ok(controls: dict[str, dict[str, Any]]) -> dict[str, bool]:
    """Per row: True iff EVERY negative control of the row failed (the row is discriminating)."""
    ok: dict[str, bool] = {}
    for v in controls.values():
        ok[v["row"]] = ok.get(v["row"], True) and bool(v["failed"])
    return ok


def aggregate(cases: dict[int, dict[str, Any]], ctl_ok: dict[str, bool],
              nonfail: list[str]) -> dict[str, Any]:  # fmt: skip
    """Row verdicts per ion over the graded cases.  A gating row never PASSES unless its negative
    control FAILED: ATT -> NOT PROVEN + STOP flag, LAT-FRAG -> report-only, every other row ->
    NOT PROVEN (a FAIL stays FAIL; point differences stay recorded)."""
    stops = ["att: control not discriminating (STOP: dated amendment required)"
             for _ in [0] if ctl_ok.get("att") is False]  # fmt: skip
    lat_report = ctl_ok.get("lat_frag") is False
    rows: dict[str, Any] = {}
    for row in (*ROWS, "thin"):
        if row not in ctl_ok and any(row in g for g in cases.values()):
            raise GradeError(f"no negative-control outcome for row {ROW_LABEL[row]}")
        for ion in ("He", "C", "O"):
            res = {c: g[row]["pass"] for c, g in sorted(cases.items())
                   if g["ion"] == ion and row in g}  # fmt: skip
            if row == "att":
                res = {c: v for c, v in res.items() if cases[c]["att"]["gating"]}
            res = {c: v for c, v in res.items() if v is not None}
            if not res:
                continue
            v = "PASS" if all(res.values()) else "FAIL"
            if v == "PASS" and not ctl_ok[row]:
                v = "report" if row == "lat_frag" else NOT_PROVEN
            klass = {c: cases[c]["evidence_class"][row] for c in res}
            rows.setdefault(row, {})[ion] = {"cases": res, "verdict": v, "evidence_class": klass,
                                             "counts_as_blind_evidence": all(k == "blind" for k in klass.values())}  # fmt: skip
    ledger = sorted({(g["ion"], g["e_per_u"]) for g in cases.values()
                     if g["sr1"]["approximation_dominant"]})  # fmt: skip
    return {"rows": rows, "stop_flags": stops, "controls_not_failing": nonfail,
            "row_control_ok": ctl_ok, "lat_frag_becomes_report": lat_report,
            "ledger_downgrade_theory_only_distal_fragment_field": [list(x) for x in ledger]}  # fmt: skip


def with_digest(rec: dict[str, Any]) -> dict[str, Any]:
    body = {k: v for k, v in rec.items() if k != "digest"}
    return {**body, "digest": sha(dumps(body).encode())}


def grade(results: Path, which: str, main_rec: dict[str, Any] | None = None) -> dict[str, Any]:
    main = which == "main"
    cases = [*MAIN_CASES, *THIN_CASES] if main else list(HELD_CASES)
    controls = sorted(CONTROLS) if main else []
    names = [f"summary-case{c}.json" for c in cases] + [f"summary-{c}.json" for c in controls]
    sv = verify_summaries(results, names)
    gate_units({nm[8:-5]: s for nm, s in sv["summaries"].items()})  # BEFORE any comparison
    tv = verify_topas(results, sorted({*cases, *(CONTROLS[n][1] for n in controls)}))
    sm = {c: sv["summaries"][f"summary-case{c}.json"] for c in cases}
    graded = {c: grade_case(c, sm[c], tv["topas"][c]) for c in cases}
    ctl = {n: grade_control(n, sv["summaries"][f"summary-{n}.json"], tv["topas"][CONTROLS[n][1]])
           for n in controls}  # fmt: skip
    units = {**{f"case{c}": s for c, s in sm.items()},
             **{n: sv["summaries"][f"summary-{n}.json"] for n in controls}}  # fmt: skip
    if main:
        ctl_ok, nonfail = row_control_ok(ctl), sorted(k for k, v in ctl.items() if not v["failed"])
    else:  # held-out rows inherit the control outcomes of main.json, RECOMPUTED and bound
        fresh = bound_main_controls(results, main_rec)
        ctl_ok, nonfail = row_control_ok(fresh), sorted(k for k, v in fresh.items() if not v["failed"])
    rec: dict[str, Any] = {"schema": SCHEMA, "set": which,
                           "input_digests": {**sv["digests"], **tv["digests"]},
                           "cases": {str(c): g for c, g in graded.items()}, "controls": ctl,
                           **aggregate(graded, ctl_ok, nonfail), "cons5": cons5(units)}  # fmt: skip
    out: dict[str, Any] = loads(dumps(rec))  # the JSON form (string keys, null for undefined)
    return out


def write_once(path: Path, text: str) -> None:
    """A committed record is never overwritten with different content (a FAIL stays FAIL)."""
    if path.exists():
        if path.read_text() != text:
            raise GradeError(f"{path.name} exists with different content; records are write-once")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def load_record(path: Path) -> dict[str, Any]:
    rec = loads(path.read_text())
    if with_digest(rec)["digest"] != rec.get("digest"):
        raise GradeError(f"{path.name}: digest does not match its content")
    return rec  # type: ignore[no-any-return]


def bound_main_controls(results: Path, main_rec: dict[str, Any] | None) -> dict[str, Any]:
    """The held-out control outcomes: main.json must record all controls and the digests of the
    control summaries and TOPAS inputs it used, every one equal to the current tree (summaries bound
    to ``seal-manifest.json``, TOPAS cases to ``topas/index.json``); the control outcomes are then
    RECOMPUTED from the tree and must equal the recorded ones.  The recorded booleans are never
    copied."""
    recorded = (main_rec or {}).get("controls")
    if not isinstance(recorded, dict) or sorted(recorded) != sorted(CONTROLS):
        raise GradeError("held-out grading needs the control outcomes recorded in main.json")
    dig = main_rec.get("input_digests", {}) if main_rec else {}
    man = loads((results / "seal-manifest.json").read_text())
    cases = sorted({CONTROLS[n][1] for n in CONTROLS})
    need = [f"summary-{n}.json" for n in CONTROLS] + [f"topas/case-{c}.json" for c in cases]
    need.append("topas/index.json")
    for k in need:
        f = results / k
        cur = sha(f.read_bytes()) if f.is_file() else None
        if cur is None or dig.get(k) != cur:
            raise GradeError(f"main.json is stale: recorded digest of {k} differs from the tree")
        if k.startswith("summary-") and man["digests"].get(f"summary/{k}") != cur:
            raise GradeError(f"{k}: sha256 differs from seal-manifest.json")
    sv = verify_summaries(results, [f"summary-{n}.json" for n in CONTROLS])
    gate_units({k[8:-5]: v for k, v in sv["summaries"].items()})
    tv = verify_topas(results, cases)
    fresh = {n: grade_control(n, sv["summaries"][f"summary-{n}.json"], tv["topas"][CONTROLS[n][1]])
             for n in sorted(CONTROLS)}  # fmt: skip
    if loads(dumps(fresh)) != recorded:
        raise GradeError("recomputed control outcomes differ from those recorded in main.json")
    out: dict[str, Any] = loads(dumps(fresh))
    return out


def run_main(results: Path = RESULTS, out: Path = GRADING) -> dict[str, Any]:
    rec = with_digest(grade(results, "main"))
    write_once(out / "main.json", dumps(rec))
    return rec


def run_heldout(results: Path = RESULTS, out: Path = GRADING) -> dict[str, Any]:
    if not (out / "main.json").is_file():
        raise GradeError("held-out grading needs the committed main.json first")
    main = load_record(out / "main.json")
    rec = grade(results, "heldout", main)
    rec["controls"] = {"see": "main.json", "main_digest": main["digest"]}
    rec["main_digest"] = main["digest"]
    rec = with_digest(rec)
    write_once(out / "heldout.json", dumps(rec))
    return rec


def run_cons5(results: Path = RESULTS, out: Path = GRADING) -> dict[str, Any]:
    """CONS-5 of every sealed unit as recorded against its own bounds (reads no TOPAS file)."""
    man = loads((results / "seal-manifest.json").read_text())
    names = sorted(k[len("summary/"):] for k in man["digests"] if k.startswith("summary/summary-"))
    sv = verify_summaries(results, names)
    units: dict[str, Any] = {}
    nocounters: list[str] = []
    maxima: dict[str, Any] = {}
    for nm, s in sorted(sv["summaries"].items()):
        u = nm[len("summary-"):-len(".json")]
        st = unit_status(s, u)  # recomputed against the frozen thresholds; bounds must equal them
        c = (s.get("counters_summary") or {}).get("combined")
        if c is None:
            if st["nuclear_off"]:
                nocounters.append(u)  # accepted: nuclear off (control none), no counters exist
            else:
                units[u] = {"within_bounds": False, "violations": ["no_counters"]}
            continue
        per_shard = [{"n_histories": sh["n_histories"], "fractions": sh["fractions"],
                      "within_bounds": not recompute_violations(sh, f"{u} shard"),
                      "violations": recompute_violations(sh, f"{u} shard")}
                     for sh in s["counters_summary"].get("per_shard", [])]  # fmt: skip
        units[u] = {"within_bounds": st["within_bounds"], "violations": st["violations"],
                    "stored_within_bounds": st["stored_within_bounds"],
                    "stored_violations": st["stored_violations"], "counts": c["counts"],
                    "fractions": c["fractions"], "n_histories": c["n_histories"],
                    "per_shard": per_shard}  # fmt: skip
        for k, v in c["fractions"].items():
            if v is not None and (k not in maxima or v > maxima[k]["value"]):
                maxima[k] = {"value": v, "unit": u, "bound": FROZEN_BOUNDS.get(k)}
    bad = sorted(u for u, v in units.items() if v["within_bounds"] is False)
    rec = with_digest({"schema": SCHEMA, "set": "cons5", "input_digests": sv["digests"],
                       "frozen_bounds": FROZEN_STORED_BOUNDS, "units": units,
                       "units_without_counters_nuclear_off": nocounters,
                       "n_units": len(units) + len(nocounters), "n_units_violating": len(bad),
                       "units_violating": bad, "max_fraction_by_counter": maxima,
                       "verdict": "FAIL" if bad else "PASS"})  # fmt: skip
    final: dict[str, Any] = loads(dumps(rec))
    write_once(out / "cons5.json", dumps(final))
    return final


def run_thin_he(results: Path = RESULTS, out: Path = GRADING) -> dict[str, Any]:
    """THIN-He: case 11 against TOPAS case 11 (z1 only, calibrated 35 %); ``thinctl-He`` must fail."""
    sv = verify_summaries(results, ["summary-case11.json", "summary-thinctl-He.json"])
    s, ctl = sv["summaries"]["summary-case11.json"], sv["summaries"]["summary-thinctl-He.json"]
    gate_units({"case11": s, "thinctl-He": ctl})  # BEFORE any comparison
    tv = verify_topas(results, [11])
    t = tv["topas"][11]
    tols = TOL[TOL_SET["He"]]
    res = thin(s, t, Z_P["He"], tols)
    cres = thin(ctl, t, Z_P["He"], tols)
    verdict = "PASS" if res["pass"] and not cres["pass"] else (
        "FAIL" if not res["pass"] else "not proven (the control does not fail)")  # fmt: skip
    rec = with_digest({
        "schema": SCHEMA, "set": "thin-he", "input_digests": {**sv["digests"], **tv["digests"]},
        "case": 11, "tolerance_set": TOL_SET["He"], "tol": tols["thin"], "sr1": sr1(s),
        "result": res, "control": {"unit": "thinctl-He", "failed": not cres["pass"], "result": cres},
        "verdict": verdict, "cons5_status": {"case11": unit_status(s), "thinctl-He": unit_status(ctl)},
        "not_evaluable": "every other TOPAS-graded row: evidence failed closed (CONS-5)",
    })  # fmt: skip
    final: dict[str, Any] = loads(dumps(rec))
    write_once(out / "thin-he.json", dumps(final))
    return final


def _fmt(v: Any) -> str:
    return "n/a" if v is None else (f"{v:.4g}" if isinstance(v, float) else str(v))


def report(out: Path = GRADING) -> str:
    lines = ["# V3-009 grading report (generated; not a clinical claim)", ""]
    if (out / "cons5.json").is_file():
        c5 = load_record(out / "cons5.json")
        lines += [f"## CONS-5 (digest {c5['digest'][:12]}): {c5['verdict']}", "",
                  f"{c5['n_units_violating']} of {len(c5['units'])} units with counters violate the "
                  f"bounds; without counters: {c5['units_without_counters_nuclear_off']}", "",
                  "| counter | max fraction | unit | bound |", "|---|---|---|---|"]  # fmt: skip
        for k, v in sorted(c5["max_fraction_by_counter"].items()):
            lines.append(f"| {k} | {_fmt(v['value'])} | {v['unit']} | {_fmt(v['bound'])} |")
        lines.append("")
    if (out / "thin-he.json").is_file():
        th = load_record(out / "thin-he.json")
        lines += [f"## THIN-He (digest {th['digest'][:12]}): {th['verdict']}", "",
                  "| point | ionmc | TOPAS | rel | tol | verdict |", "|---|---|---|---|---|---|"]  # fmt: skip
        for p in th["result"]["points"]:
            lines.append(f"| Z = {p['z']} | {_fmt(p['ionmc'])} | {_fmt(p['topas'])} | "
                         f"{_fmt(p['rel'])} | {_fmt(p['tol'])} | {p['pass']} |")  # fmt: skip
        ctl = th["control"]
        lines += ["", f"Control {ctl['unit']}: {'fails (as required)' if ctl['failed'] else 'PASSES'}",
                  f"{th['not_evaluable']}", ""]  # fmt: skip
    for nm in ("main", "heldout"):
        if not (out / f"{nm}.json").is_file():
            continue
        rec = load_record(out / f"{nm}.json")
        lines += [f"## {nm} (digest {rec['digest'][:12]})", "", "| row | ion | verdict | cases | evidence class |",
                  "|---|---|---|---|---|"]  # fmt: skip
        for row, ions in rec["rows"].items():
            for ion, v in ions.items():
                klass = "blind" if v["counts_as_blind_evidence"] else "SEEN-REFERENCE (not blind evidence)"
                lines.append(f"| {row} | {ion} | {v['verdict']} | {v['cases']} | {klass} |")
        lines += ["", f"CONS-5: {rec['cons5']['verdict']}; stop flags: {rec['stop_flags']}", ""]
        for c, g in rec["cases"].items():
            lines += [f"### case {c} ({g['ion']} {g['e_per_u']:g} MeV/u), "
                      f"M = {_fmt(g['sr1']['M_estimate'])}", ""]  # fmt: skip
            lines += [f"- {ROW_LABEL[r]}: pass = {g[r].get('pass')}; {g['evidence_class'][r]}"
                      for r in (*ROWS, "thin") if r in g]  # fmt: skip
            lines += ["", "| row | class | point | ionmc | TOPAS | diff | tol | verdict |",
                      "|---|---|---|---|---|---|---|---|"]  # fmt: skip
            for row in (*ROWS, "thin"):
                for p in g.get(row, {}).get("points", []):
                    key = {k: p[k] for k in ("z", "f", "bin") if k in p}
                    klass = g["evidence_class"].get(row, "blind")
                    ion_v = _fmt(p.get("ionmc", p.get("width_ionmc")))
                    top_v = _fmt(p.get("topas", p.get("width_topas")))
                    lines.append(f"| {row} | {klass} | {key} | {ion_v} | {top_v} | "
                                 f"{_fmt(p.get('rel', p.get('abs_diff')))} | "
                                 f"{_fmt(p.get('tol', p.get('rel_tol')))} | {p['pass']} |")  # fmt: skip
            lines.append("")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=("cons5", "thin-he", "main", "heldout", "report"))
    ap.add_argument("--results", type=Path, default=RESULTS)
    ap.add_argument("--out", type=Path, default=GRADING)
    a = ap.parse_args(argv)
    try:
        if a.cmd == "cons5":
            run_cons5(a.results, a.out)
        elif a.cmd == "thin-he":
            run_thin_he(a.results, a.out)
        elif a.cmd == "main":
            run_main(a.results, a.out)
        elif a.cmd == "heldout":
            run_heldout(a.results, a.out)
        else:
            write_text = report(a.out)
            (a.out / "report.md").write_text(write_text)
    except (GradeError, KeyError, OSError, ValueError) as exc:
        print(f"refused: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
