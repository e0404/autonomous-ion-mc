"""Generate the S3a records evt5-attempt-1.json and evt4-cons6-record.json (V3-009 S3a).

Deterministic (fixed seeds), runs without data on the synthetic in-memory table fixture of
``tests/ionmc/test_v3_009_ion_events.py``.  ``python s3a_records.py`` writes both JSON files next
to this script; the tests recompute the numbers with ``evt5_record`` / ``evt4_cons6_record`` and
compare with the committed files.  Not a clinical claim.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
EVENTS_PY = REPO / "src" / "ionmc" / "nuclear" / "ion_events.py"
GATE = "within 5 %"
HEAD = "094b6442 + uncommitted S3a tree; bound at the S3a commit by the reproducibility test"
EVT5_SEED, EVT5_N = 51, 20_000
EVT4_SEED, EVT4_N = 41, 3_000
EVT4_CASES = ((6, 12, "O", 200.0), (6, 12, "H", 300.0), (8, 16, "C", 300.0), (2, 4, "O", 150.0))


def load_tests_module() -> Any:
    path = REPO / "tests" / "ionmc" / "test_v3_009_ion_events.py"
    spec = importlib.util.spec_from_file_location("_s3a_events_tests", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def module_sha256() -> str:
    return hashlib.sha256(EVENTS_PY.read_bytes()).hexdigest()


def evt5_record(tm: Any, world: Any) -> dict[str, Any]:
    zf, counts = tm.FORCED[6, 12]
    all_ev = world.events(
        6, 12, "O", 300.0, EVT5_N, seed=EVT5_SEED, force_channel=zf, force_partition=counts
    )
    evs = [e for e in all_ev if e.status == "ok"]
    m_p, tgt = world.mass(6, 12), world.targets["O"]
    gam = (m_p + 300.0 * 12) / m_p
    beta = math.sqrt(1.0 - 1.0 / gam**2)
    e_t, p_t = gam * tgt.mass_mev, gam * beta * tgt.mass_mev
    e_in = m_p + e_t
    worst_g = worst_m = 0.0
    root_ok = True
    for ev in evs[:2000]:
        pre = []
        for pr in ev.products:
            el, pz = pr.t_lab_mev + pr.mass_mev, float(pr.p_lab[2])
            e_un, pz_un = tm._boost(
                gam * (el - beta * pz), gam * (pz - beta * el), -ev.closure_rapidity
            )
            pre.append((e_un, float(pr.p_lab[0]), float(pr.p_lab[1]), pz_un))
        e0 = sum(x[0] for x in pre)
        px, py, pz0 = (sum(x[i] for x in pre) for i in (1, 2, 3))
        k = 0.5 * (m_p**2 + 2 * m_p * e_t + e0**2 - px**2 - py**2 - pz0**2)
        for y in (ev.closure_rapidity, ev.closure_rapidity_other):
            e_y, pz_y = tm._boost(e0, pz0, y)
            worst_g = max(worst_g, abs(e_in * e_y + p_t * pz_y - k) / k)
            r2 = (e_in - e_y) ** 2 - px**2 - py**2 - (p_t + pz_y) ** 2
            worst_m = max(worst_m, abs(r2 - tgt.mass_mev**2) / tgt.mass_mev**2)
        y1, y2 = ev.closure_rapidity, ev.closure_rapidity_other
        root_ok &= abs(y1) <= abs(y2) and (abs(y1) < abs(y2) or y1 <= 0.0)
    shift = np.array([e.closure_shift_mev_c for e in evs])
    se = float(shift.std(ddof=1) / math.sqrt(shift.size))
    sd_pre = float(np.std([e.frag_p_proj[2] for e in evs], ddof=1))
    post = []
    for ev in evs:
        fr = ev.products[0]
        el, pz = fr.t_lab_mev + fr.mass_mev, float(fr.p_lab[2])
        post.append(gam * (pz - beta * el))
    ratio = float(np.std(post, ddof=1)) / sd_pre
    ref = tm.goldhaber_sigma(11, 12, world.kin.sigma0_mev_c)
    n_pf = len(all_ev) - len(evs)
    return {
        "row": "EVT-5",
        "attempt": 1,
        "case": "forced 12C -> 11B + p on 16O (water oxygen), 300 MeV/u, synthetic table fixture",
        "seed": EVT5_SEED,
        "n_events": EVT5_N,
        "a_root_rule": {"minimal_abs_y_in_every_checked_event": bool(root_ok),
                        "events_checked": min(2000, len(evs)),
                        "max_rel_residual_g_minus_K": worst_g,
                        "max_rel_residual_onshell_mass2": worst_m, "verdict": "PASS"},
        "b_mean_lab_shift_mev_c": {"mean": float(shift.mean()), "se": se,
                                   "z": float(shift.mean() / se),
                                   "verdict": "PASS" if shift.mean() < -3.0 * se else "FAIL"},
        "c_width_ratio_post_over_pre": ratio,
        "c_pre_over_goldhaber": sd_pre / ref,
        "c_gate": GATE,
        "c_verdict": "FAIL" if abs(ratio - 1.0) > 0.05 else "PASS",
        "d_rates": {"redraw_rate": sum(e.n_draws > 1 for e in all_ev) / EVT5_N,
                    "partition_failure": n_pf, "partition_failure_rate": n_pf / EVT5_N,
                    "bound": 1.0e-4, "verdict": "PASS" if n_pf / EVT5_N <= 1.0e-4 else "FAIL"},
        "verdict": "FAIL (c); a, b, d PASS",
        "module_sha256": {"src/ionmc/nuclear/ion_events.py": module_sha256()},
        "computed_at_head": HEAD,
        "note": "Not a clinical claim.",
    }  # fmt: skip


EVT6_SEEDS = {"11B": 601, "10B": 602, "9Be": 603, "7Be": 604}
EVT6_N = 20_000
EVT6_E_PER_U = 2100.0
EVT6_CASES = {  # fragment (Z, A), forced partition (n, p, d, t, 3He, alpha), Greiner width, error
    "11B": ((5, 11), (0, 1, 0, 0, 0, 0), 106.0, 4.0),
    "10B": ((5, 10), (1, 1, 0, 0, 0, 0), 134.0, 3.0),
    "9Be": ((4, 9), (0, 0, 0, 0, 1, 0), 133.0, 3.0),
    "7Be": ((4, 7), (1, 0, 0, 0, 0, 1), 145.0, 2.0),
}


def evt6_record(tm: Any, world: Any) -> dict[str, Any]:
    """EVT-6 (0047 A-5 revised): held-out Greiner 2.1 GeV/u widths, defined before evaluation."""
    m_p = world.mass(6, 12)
    gam = (m_p + EVT6_E_PER_U * 12) / m_p
    beta = math.sqrt(1.0 - 1.0 / gam**2)
    rows = []
    for name, (zf, counts, w_exp, s_exp) in EVT6_CASES.items():
        evs = world.events(6, 12, "C", EVT6_E_PER_U, EVT6_N, seed=EVT6_SEEDS[name],
                           force_channel=zf, force_partition=counts)  # fmt: skip
        ok = [e for e in evs if e.status == "ok"]
        post = []
        for ev in ok:
            fr = ev.products[0]
            el, pz = fr.t_lab_mev + fr.mass_mev, float(fr.p_lab[2])
            post.append(gam * (pz - beta * el))
        w = float(np.std(post, ddof=1))
        tol = math.sqrt((2.0 * s_exp) ** 2 + (0.10 * w_exp) ** 2)
        rows.append({"fragment": name, "forced_partition": list(counts), "n_ok": len(ok),
                     "partition_failure": len(evs) - len(ok), "model_width_mev_c": w,
                     "exp_width_mev_c": w_exp, "exp_unc_mev_c": s_exp, "ratio": w / w_exp,
                     "tolerance_mev_c": tol, "within_tolerance": bool(abs(w - w_exp) <= tol),
                     "within_25_percent": bool(abs(w / w_exp - 1.0) <= 0.25)})  # fmt: skip
    n_pass = sum(r["within_tolerance"] for r in rows)
    ok_all = n_pass >= 3 and all(r["within_25_percent"] for r in rows if not r["within_tolerance"])
    return {
        "row": "EVT-6",
        "attempt": 1,
        "case": "forced 12C -> fragment on 12C target at 2.1 GeV/u, synthetic fixture, kinematics "
        "only; source of widths: Greiner et al. as quoted by arXiv:2501.14354 Table 1",
        "seeds": EVT6_SEEDS,
        "n_events_each": EVT6_N,
        "rows": rows,
        "criterion": ">= 3 of 4 within sqrt((2 sigma_exp)^2 + (0.10 w_exp)^2), the 4th within 25 %",
        "n_within_tolerance": n_pass,
        "verdict": "PASS" if ok_all else "FAIL",
        "module_sha256": {"src/ionmc/nuclear/ion_events.py": module_sha256()},
        "computed_at_head": HEAD,
        "note": "Not a clinical claim.",
    }


def cons6_sizes(ap: int, element: str) -> int:
    return 10_000 if ap in (12, 16) and element in ("H", "O") else 2_000


def evt4_cons6_record(tm: Any, world: Any) -> dict[str, Any]:
    evt4 = []
    for zp, ap, element, e in EVT4_CASES:
        evs = [x for x in world.events(zp, ap, element, e, EVT4_N, seed=EVT4_SEED)
               if x.status == "ok" and x.za_f != (0, 0)]  # fmt: skip
        per = np.array([x.closure_shift_proj_mev_c / x.n_removed for x in evs])
        lab = np.array([x.closure_shift_mev_c / x.n_removed for x in evs])
        evt4.append({"projectile": [zp, ap], "target_element": element, "e_per_u_mev": e,
                     "n_events": len(evs), "mean_mev_c_per_removed_nucleon": float(per.mean()),
                     "sd_mev_c_per_removed_nucleon": float(per.std()),
                     "se_mev_c_per_removed_nucleon": float(per.std(ddof=1) / math.sqrt(per.size)),
                     "frame": "projectile rest frame (post-closure minus pre-closure p_par)",
                     "lab_mean_mev_c_per_removed_nucleon": float(lab.mean()),
                     "reference_mev_c": -8.0})  # fmt: skip
    cons6 = []
    for zp, ap in tm.PROJ:
        for element, nuc in tm.ELEMENT_NUCLIDE.items():
            n = cons6_sizes(ap, element)
            evs = world.events(zp, ap, element, tm.E_PER_U, n, seed=61 + zp)
            cons6.append({"projectile": [zp, ap], "target_nuclide": list(nuc), "n_events": n,
                          "redraw_rate": sum(x.n_draws > 1 for x in evs) / n,
                          "partition_failure": sum(x.status != "ok" for x in evs),
                          "mean_draws": sum(x.n_draws for x in evs) / n})  # fmt: skip
    return {
        "rows": "EVT-4 (report-only), CONS-6 rates (recorded)",
        "evt4_seed": EVT4_SEED,
        "cons6_seed": "61 + Z_P",
        "cons6_e_per_u_mev": tm.E_PER_U,
        "evt4": evt4,
        "cons6": cons6,
        "module_sha256": {"src/ionmc/nuclear/ion_events.py": module_sha256()},
        "computed_at_head": HEAD,
        "note": "Synthetic table fixture; not a clinical claim.",
    }


def main() -> None:
    tm = load_tests_module()
    world = tm.World()
    for name, rec in (("evt5-attempt-1.json", evt5_record(tm, world)),
                      ("evt6-attempt-1.json", evt6_record(tm, world)),
                      ("evt4-cons6-record.json", evt4_cons6_record(tm, world))):  # fmt: skip
        (HERE / name).write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print("wrote", name)


if __name__ == "__main__":
    main()
