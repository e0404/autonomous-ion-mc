"""Generate the S3a records evt5prime-attempt-1.json, evt7-attempt-1.json, evt4-cons6-record.json.

Amendment A-6 (decision 0047) replaced the A-3 closure (whole product system) by the closure on
the light-piece system.  The records ``evt5-attempt-1.json`` (EVT-5(c) FAIL, ratio 0.9424) and
``evt6-attempt-1.json`` (EVT-6 FAIL) were produced by the A-3 code at commit 7f0f42e4
(``reproducible_at_commit``); they stay in the repository as the recorded outcomes of the
superseded A-3 closure (``superseded_by_amendment: A-6``) and are NOT regenerated or reproduced by
this script or a test.  ``evt4-cons6-record.json`` is regenerated under A-6 (its A-3 version is in
git at 7f0f42e4).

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


def _beam(
    world: Any, e_per_u: float, zp_ap: tuple[int, int] = (6, 12)
) -> tuple[float, float, float]:
    m_p = world.mass(*zp_ap)
    gam = (m_p + e_per_u * zp_ap[1]) / m_p
    return m_p, gam, math.sqrt(1.0 - 1.0 / gam**2)


def _to_proj(pr: Any, gam: float, beta: float) -> tuple[float, float, float, float]:
    """Lab product -> projectile frame (E, px, py, pz)."""
    el, pz = pr.t_lab_mev + pr.mass_mev, float(pr.p_lab[2])
    return gam * (el - beta * pz), float(pr.p_lab[0]), float(pr.p_lab[1]), gam * (pz - beta * el)


def evt5prime_record(tm: Any, world: Any) -> dict[str, Any]:
    """EVT-5' (A-6): forced 12C -> 11B + p, 300 MeV/u on O, criteria (a)-(d)."""
    zf, counts = tm.FORCED[6, 12]
    all_ev = world.events(
        6, 12, "O", 300.0, EVT5_N, seed=EVT5_SEED, force_channel=zf, force_partition=counts
    )
    evs = [e for e in all_ev if e.status == "ok"]
    m_p, gam, beta = _beam(world, 300.0)
    tgt = world.targets["O"]
    e_t, p_t = gam * tgt.mass_mev, gam * beta * tgt.mass_mev
    e_in = m_p + e_t
    worst_g = worst_m = 0.0
    root_ok = True
    for ev in evs[:2000]:  # independent rebuild of the closure equation from the lab products
        fe, fx, fy, fz = _to_proj(ev.products[0], gam, beta)
        q = [e_in - fe, -fx, -fy, -p_t - fz]
        lp = [_to_proj(pr, gam, beta) for pr in ev.products[1:]]
        pre = [tm._boost(x[0], x[3], -ev.closure_rapidity) for x in lp]
        e0, pz0 = sum(x[0] for x in pre), sum(x[1] for x in pre)
        px, py = sum(x[1] for x in lp), sum(x[2] for x in lp)
        q2 = q[0] ** 2 - q[1] ** 2 - q[2] ** 2 - q[3] ** 2
        k = 0.5 * (q2 + e0**2 - pz0**2 - px**2 - py**2 - tgt.mass_mev**2) + q[1] * px + q[2] * py
        for y in (ev.closure_rapidity, ev.closure_rapidity_other):
            e_y, pz_y = tm._boost(e0, pz0, y)
            worst_g = max(worst_g, abs(q[0] * e_y - q[3] * pz_y - k) / abs(k))
            r2 = (q[0] - e_y) ** 2 - (q[1] - px) ** 2 - (q[2] - py) ** 2 - (q[3] - pz_y) ** 2
            worst_m = max(worst_m, abs(r2 - tgt.mass_mev**2) / tgt.mass_mev**2)
        y1, y2 = ev.closure_rapidity, ev.closure_rapidity_other
        root_ok &= abs(y1) <= abs(y2) and (abs(y1) < abs(y2) or y1 <= 0.0)
    shift = np.array([e.closure_shift_mev_c for e in evs])
    se = float(shift.std(ddof=1) / math.sqrt(shift.size))
    sd_pre = float(np.std([e.frag_p_proj[2] for e in evs], ddof=1))
    sd_post = float(np.std([_to_proj(e.products[0], gam, beta)[3] for e in evs], ddof=1))
    ratio = sd_post / sd_pre
    ref = tm.goldhaber_sigma(11, 12, world.kin.sigma0_mev_c)
    n_pf = len(all_ev) - len(evs)
    return {
        "row": "EVT-5' (A-6)",
        "attempt": 1,
        "case": "forced 12C -> 11B + p on 16O, 300 MeV/u, synthetic table fixture; closure on the "
        "light-piece system",
        "seed": EVT5_SEED,
        "n_events": EVT5_N,
        "a_root_rule": {"minimal_abs_y_in_every_checked_event": bool(root_ok),
                        "events_checked": min(2000, len(evs)),
                        "max_rel_residual_g_minus_K": worst_g,
                        "max_rel_residual_onshell_mass2": worst_m,
                        "verdict": "PASS" if root_ok else "FAIL"},
        "b_light_piece_mean_lab_shift_mev_c": {
            "mean": float(shift.mean()), "se": se, "z": float(shift.mean() / se),
            "verdict": "PASS" if shift.mean() < -3.0 * se else "FAIL"},
        "c_width_ratio_post_over_pre": ratio,
        "c_pre_over_goldhaber": sd_pre / ref,
        "c_gate": "ratio 1 +- 1 % (consistency check, gating)",
        "c_verdict": "PASS" if abs(ratio - 1.0) <= 0.01 else "FAIL",
        "d_rates": {"redraw_rate": sum(e.n_draws > 1 for e in all_ev) / EVT5_N,
                    "partition_failure": n_pf, "partition_failure_rate": n_pf / EVT5_N,
                    "bound": 1.0e-4, "verdict": "PASS" if n_pf / EVT5_N <= 1.0e-4 else "FAIL"},
        "module_sha256": {"src/ionmc/nuclear/ion_events.py": module_sha256()},
        "computed_at_head": HEAD,
        "note": "Not a clinical claim.",
    }  # fmt: skip


EVT7_CASES = {  # name -> (projectile, fragment, partition, seed, reduced width, sigma_exp)
    "12C->11B": ((6, 12), (5, 11), (0, 1, 0, 0, 0, 0), 701, 93.5, 7.9),
    "16O->15N": ((8, 16), (7, 15), (0, 1, 0, 0, 0, 0), 702, 97.4, 8.0),
}


def evt7_record(tm: Any, world: Any) -> dict[str, Any]:
    """EVT-7 (A-6): sigma0_eff = post-closure beam-frame fragment width / Goldhaber factor."""
    rows = []
    for name, ((zp, ap), zf, counts, seed, val, unc) in EVT7_CASES.items():
        all_ev = world.events(
            zp, ap, "O", 300.0, EVT5_N, seed=seed, force_channel=zf, force_partition=counts
        )
        ok = [e for e in all_ev if e.status == "ok"]
        _, gam, beta = _beam(world, 300.0, (zp, ap))
        w = float(np.std([_to_proj(e.products[0], gam, beta)[3] for e in ok], ddof=1))
        sig0 = w / tm.goldhaber_sigma(zf[1], ap, 1.0)
        sh = np.array([e.closure_shift_mev_c for e in ok])
        se = float(sh.std(ddof=1) / math.sqrt(sh.size))
        pf = (len(all_ev) - len(ok)) / len(all_ev)
        rows.append({
            "channel": name, "seed": seed, "n_events": len(all_ev), "sigma0_eff_mev_c": sig0,
            "exp_value_mev_c": val, "exp_unc_mev_c": unc, "deviation_in_sigma": (sig0 - val) / unc,
            "width_verdict": "PASS" if abs(sig0 - val) <= unc else "FAIL",
            "light_piece_mean_lab_shift_mev_c": float(sh.mean()), "light_piece_shift_se": se,
            "shift_verdict": "PASS" if sh.mean() < -3.0 * se else "FAIL",
            "partition_failure_rate": pf, "pf_verdict": "PASS" if pf <= 1.0e-4 else "FAIL",
        })  # fmt: skip
    keys = ("width_verdict", "shift_verdict", "pf_verdict")
    ok_all = all(r[k] == "PASS" for r in rows for k in keys)
    return {
        "row": "EVT-7 (A-6)",
        "attempt": 1,
        "case": "forced channels at 300 MeV/u on O, synthetic fixture; widths of "
        "arXiv:nucl-ex/0702050 (acquisition 627e9be5e4924cdb81b6718f252f3b81)",
        "rows": rows,
        "criterion": "|sigma0_eff - value| <= 1 sigma_exp for both; light-piece mean shift < 0 at "
        "3 SE; partition_failure/N <= 1e-4",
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
        frag = np.array([x.fragment_shift_proj_mev_c for x in evs])
        lab = np.array([x.closure_shift_mev_c / x.n_removed for x in evs])
        evt4.append({"projectile": [zp, ap], "target_element": element, "e_per_u_mev": e,
                     "n_events": len(evs), "mean_mev_c_per_removed_nucleon": float(per.mean()),
                     "sd_mev_c_per_removed_nucleon": float(per.std()),
                     "se_mev_c_per_removed_nucleon": float(per.std(ddof=1) / math.sqrt(per.size)),
                     "frame": "projectile rest frame, LIGHT-PIECE system (post minus pre closure p_par; A-6)",
                     "fragment_shift_proj_mev_c_max_abs": float(np.abs(frag).max()),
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
    for name, rec in (("evt5prime-attempt-1.json", evt5prime_record(tm, world)),
                      ("evt7-attempt-1.json", evt7_record(tm, world)),
                      ("evt4-cons6-record.json", evt4_cons6_record(tm, world))):  # fmt: skip
        (HERE / name).write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print("wrote", name)


if __name__ == "__main__":
    main()
