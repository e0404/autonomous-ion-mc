"""V3-009 Phase B2: the diagnostics script ``v3009_b2.py`` (amendment A-11 items (3), (5), (6)) on a
synthetic table and synthetic transcription dicts: deviation rule and outcomes at the 2-node
boundary, energy rule, allowances, T_mid, theta_rms,win, the D4 sigma_mc decomposition (both
branches), the ordering check, sum-rule and D3(c) DEFECT STOPs, the strict-JSON writer, the
dirty-tree refusal and the rule-text hash.  No real table, no real transcription, no network.
Not a clinical claim."""

from __future__ import annotations

import datetime
import importlib.util
import json
import math
import os
import re
import sys
import types
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc.nuclear.ion_partition import N_CAND
from ionmc.nuclear.ion_tables import NuclearIonTable

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCRIPTS = ROOT / "validation" / "scripts" / "nuclear"


def _load(name: str, path: Path) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


B = _load("v3009_b2", SCRIPTS / "v3009_b2.py")

# --- synthetic table -------------------------------------------------------------------------
GRID = np.array([50.0, 100.0, 200.0, 400.0, 1000.0])
PROJS = ((2, 4), (6, 12), (8, 16))
ELEMS = (("H", 1, 1), ("C", 6, 12), ("O", 8, 16))
# per projectile: channels ((Z_F, A_F), counts (n, p, d, t, 3He, alpha), sigma at the first node)
CHANNELS = {
    (2, 4): [((1, 3), (0, 1, 0, 0, 0, 0), 30.0), ((2, 3), (1, 0, 0, 0, 0, 0), 20.0),
             ((0, 0), (0, 0, 2, 0, 0, 0), 10.0), ((1, 2), (0, 0, 1, 0, 0, 0), 5.0)],
    (6, 12): [((5, 11), (0, 1, 0, 0, 0, 0), 60.0), ((4, 8), (0, 0, 0, 0, 0, 1), 40.0),
              ((0, 0), (0, 0, 0, 0, 0, 3), 20.0), ((6, 11), (1, 0, 0, 0, 0, 0), 30.0)],
    (8, 16): [((7, 15), (0, 1, 0, 0, 0, 0), 70.0), ((6, 12), (0, 0, 0, 0, 0, 1), 50.0),
              ((5, 10), (0, 0, 0, 1, 1, 0), 25.0), ((8, 15), (1, 0, 0, 0, 0, 0), 35.0)],
}  # fmt: skip
UNR, EXC, S2C = 3.0, 2.0, 5.0  # dropped decomposition per node [mb]


def make_table() -> Any:
    p_, t_, g_, c_ = len(PROJS), len(ELEMS), GRID.size, 4
    za = np.zeros((p_, c_, 2), np.int16)
    sig = np.zeros((p_, t_, g_, c_))
    cnt = np.zeros((p_, t_, g_, c_, N_CAND, 6), np.int16)
    w = np.zeros((p_, t_, g_, c_, N_CAND))
    for ip, pr in enumerate(PROJS):
        for ic, (zaf, cc, s0) in enumerate(CHANNELS[pr]):
            za[ip, ic] = zaf
            for it in range(t_):
                for ig in range(g_):
                    sig[ip, it, ig, ic] = s0 * (1.0 + 0.1 * it) * (1.0 + 0.05 * ig)
                    cnt[ip, it, ig, ic, 0] = cc
                    w[ip, it, ig, ic, 0] = 1.0
    eff = sig.sum(axis=-1)
    unr = np.full((p_, t_, g_), UNR)
    exc = np.full((p_, t_, g_), EXC)
    drp = unr + exc + S2C
    arrays = {
        "grid_e_per_u": GRID, "chan_za": za, "chan_origin": za.copy(), "chan_sigma_mb": sig,
        "chan_cdf": np.cumsum(sig, axis=-1) / eff[..., None], "part_counts": cnt, "part_w": w,
        "sigma_eff_mb": eff, "sigma_r_mb": eff + drp, "dropped_sigma_mb": drp,
        "unregistered_dropped_mb": unr, "partition_excluded_mb": exc,
    }  # fmt: skip
    info = {
        "table_id": "synthetic-b2",
        "projectiles": [list(p) for p in PROJS],
        "elements": [{"symbol": s, "z": z, "a": a} for s, z, a in ELEMS],
        "calibration": {"6-12": {"e_lo_mev_u": 80.0, "groups": [], "points": []}},
    }
    return NuclearIonTable(info, arrays, Path("synthetic"))


def make_table_with(**arrays: np.ndarray) -> Any:
    t = make_table()
    a = dict(t.arrays)
    a.update(arrays)
    return NuclearIonTable(json.loads(json.dumps(_thaw(t.info))), a, Path("synthetic"))


def _thaw(x: Any) -> Any:
    if isinstance(x, dict | types.MappingProxyType):
        return {k: _thaw(v) for k, v in x.items()}
    if isinstance(x, list | tuple):
        return [_thaw(v) for v in x]
    return x


# --- synthetic transcriptions ----------------------------------------------------------------
ANGLES = [4.0, 9.0, 14.0, 19.0, 24.0, 29.0, 34.0, 39.0]


def _s1() -> dict[str, Any]:
    def ddcs(target: str) -> list[dict[str, Any]]:
        rows = []
        for sp, amp in (("p", 4.0), ("d", 2.0), ("t", 1.0), ("4He", 1.5)):
            for th in ANGLES:
                v = amp * math.exp(-th / 15.0)
                rows.append({"angle_deg": th, "energy_mev_u": 94.6, "projectile": "12C",
                             "quantity": "dsigma_dOmega", "species": sp, "target": target,
                             "unc": 0.1 * v, "value": v, "flags": []})  # fmt: skip
        return rows

    v_rows = [{"energy_mev_u": 94.6, "projectile": "12C", "quantity": "sigma_prod_angle_integrated",
               "species": "p", "target": "C", "unc": 0.1, "value": 1.0, "flags": []}]  # fmt: skip
    return {"acquisition_sha256": "a35073d4" + "0" * 56, "tables": [
        {"table": "V", "rows": v_rows}, {"table": "VI", "rows": ddcs("H")},
        {"table": "VII", "rows": ddcs("C")}, {"table": "VIII", "rows": ddcs("O")}]}  # fmt: skip


def _s2() -> dict[str, Any]:
    row = {"energy_mev_u": 94.98, "target": "C", "value": 1.0, "unc": 0.1, "z_frag": 2}
    return {"acquisition_sha256": "53fb966f" + "0" * 56, "tables": [{"table": "V", "rows": [row]}]}


def _s3() -> dict[str, Any]:
    def frag(e: float, acc: float) -> list[dict[str, Any]]:
        out = []
        for tg in ("H", "C"):
            for cat, v in (("5", 100.0), ("Leading Be (sum)", 60.0), ("Li (estimated)", 40.0),
                           ("≈ 2", 300.0), ("Pedestals", 5.0)):  # fmt: skip
                out.append({"acceptance_half_angle_deg": acc, "category_text": cat,
                            "energy_mev_u": e, "quantity": "sigma_frag", "target": tg,
                            "unc": 0.05 * v, "value": v, "flags": []})  # fmt: skip
        return out

    cc = [{"energy_mev_u": e, "quantity": "sigma_cc", "target": tg, "unc": 10.0, "value": v,
           "flags": []}
          for e in (290.0, 400.0) for tg, v in (("H", 150.0), ("C", 300.0))]  # fmt: skip
    tables = [{"table": "III", "rows": cc}, {"table": "IV", "rows": frag(290.0, 7.3)},
              {"table": "V", "rows": frag(290.0, 3.9)},
              {"table": "VII", "rows": frag(400.0, 7.3)}]  # fmt: skip
    return {"acquisition_sha256": "043f598f" + "0" * 56, "tables": tables}


def _s4() -> dict[str, Any]:
    tc: dict[float, Any] = {290.0: None, 400.0: 375.0, 600.0: 578.0, 1000.0: 980.0}
    cc = [{"energy_mev_u": e, "energy_target_centre_mev_u": tc[e], "quantity": "sigma_cc",
           "target": "C", "unc": 20.0, "value": 400.0, "flags": []} for e in tc]  # fmt: skip
    vii = [{"energy_mev_u": e, "energy_target_centre_mev_u": tc[e], "quantity": "sigma_frag",
            "target": "C", "unc": 4.0, "value": 80.0, "z_frag": z, "flags": []}
           for e in tc for z in (7, 6, 5, None)]  # fmt: skip
    xi = [{"category_text": cat, "energy_mev_u": e, "energy_target_centre_mev_u": tc[e],
           "quantity": "sigma_frag", "target": "C", "unc": 3.0, "value": 50.0, "flags": []}
          for e in tc for cat in ("1", "2", "3 He coin.", "3 or 2 He coin.", "4")]  # fmt: skip
    return {
        "acquisition_sha256": "ec18b11e" + "0" * 56,
        "tables": [
            {"table": "III", "rows": cc},
            {"table": "VII", "rows": vii},
            {"table": "XI", "rows": xi},
        ],
    }


DOCS = {"S1": _s1(), "S2": _s2(), "S3": _s3(), "S4": _s4()}


def fake_sampler(table: Any, target: Any, kin: Any, proj: str, el: str, e: float, n: int,
                 sd: int) -> list[Any]:  # fmt: skip
    """Draw candidates from the exact two-node mixture; products along fixed angles."""
    rng = np.random.default_rng(sd)
    cands = list(B.candidate_iter(table, proj, el, e))
    pr = np.array([c[0] for c in cands])
    pr /= pr.sum()
    out = []
    for k in rng.choice(len(cands), size=n, p=pr):
        _, za, cc = cands[k]
        pieces = ([za] if za != (0, 0) else []) + [
            B.SPECIES_ZA[s] for s, m in zip(B.COUNT_ORDER, cc, strict=True) for _ in range(m)
        ]
        prods = []
        for z, a in pieces:
            th = math.radians(float(rng.uniform(0.0, 45.0)))
            prods.append(types.SimpleNamespace(
                z=z, a=a, t_lab_mev=a * e * float(rng.uniform(0.2, 1.2)),
                direction=np.array([math.sin(th), 0.0, math.cos(th)])))  # fmt: skip
        out.append(types.SimpleNamespace(status="ok", products=tuple(prods), t_res_mev=1.0,
                                         e_star_mev=0.0, q_mev=5.0))  # fmt: skip
    return out


# --- tests -----------------------------------------------------------------------------------
def test_deviation_rule_and_outcome_boundary() -> None:
    dv = B.deviation(1.3, 1.0, 0.1, 0.25)
    assert dv["d"] == pytest.approx(0.3) and dv["threshold"] == pytest.approx(0.35)
    assert not dv["deviates"] and B.deviation(1.4, 1.0, 0.1, 0.25)["deviates"]
    assert not B.deviation(1.6, 1.0, 0.1, 0.25, one_sided_below=True)["deviates"]
    assert B.deviation(0.4, 1.0, 0.1, 0.25, one_sided_below=True)["deviates"]
    # interval model: distance of the data value from the interval
    assert B.deviation((0.9, 1.1), 1.0, 0.0, 0.0)["d"] == 0.0
    assert B.deviation((1.2, 1.5), 1.0, 0.0, 0.0)["d"] == pytest.approx(0.2)

    def n(ev: bool, dev: bool) -> dict[str, Any]:
        return {"node": "x", "evaluable": ev, "deviates": dev, "d": 0.0, "threshold": 0.0}

    assert B.outcome([])["outcome"] == "NOT_EVALUABLE"
    assert B.outcome([n(True, True), n(False, True)])["outcome"] == "NOT_EVALUABLE"
    assert B.outcome([n(True, True), n(True, False)])["outcome"] == "NOT_FIRED"
    assert B.outcome([n(True, True), n(True, True)])["outcome"] == "FIRED"
    assert B.outcome([n(True, False), n(True, False), n(True, True)])["outcome"] == "NOT_FIRED"


def test_energy_rule_min_deviation() -> None:
    assert B.energy_candidates({"energy_mev_u": 400.0, "energy_target_centre_mev_u": 375.0}) == [
        ("target_centre", 375.0)
    ]
    assert B.energy_candidates({"energy_mev_u": 290.0}) == [("extraction", 290.0)]
    two = B.energy_candidates({"energy_mev_u": 290.0, "upstream_loss_mev_u": 10.0})
    assert two == [("extraction", 290.0), ("extraction_minus_upstream_loss", 280.0)]
    res = B.min_deviation([("extraction", 290.0, 1.5), ("extraction_minus_upstream_loss", 280.0,
                                                        1.1)], 1.0, 0.0, 0.2)  # fmt: skip
    assert res["chosen"]["energy_label"] == "extraction_minus_upstream_loss"
    assert not res["deviates"] and len(res["candidates"]) == 2
    assert res["candidates"][0]["deviates"]


def test_allowances_calibrated_vs_uncalibrated() -> None:
    assert B.allowance("thin", "C") == 0.35 and B.allowance("thin", "O") == 0.50
    assert B.allowance("build_z_12", "C") == 0.25 and B.allowance("build_z_12", "O") == 0.40
    assert B.allowance("build_z_12", "He") == 0.25
    assert B.allowance("build_z_3up", "C") == 0.40 and B.allowance("build_z_3up", "O") == 0.50
    assert B.allowance("att", "O") == 0.06 and B.allowance("lat_frag", "C") == 0.30
    assert B._d3_allow("C", 5) == ("thin", 0.35) and B._d3_allow("C", 3) == ("build_z_3up", 0.40)
    assert B._d3_allow("O", 6) == ("thin", 0.50) and B._d3_allow("O", 5) == ("build_z_3up", 0.50)


def test_t_mid_values() -> None:
    assert round(B.t_mid_mev_per_u(150.0), 1) == 36.8
    assert round(B.t_mid_mev_per_u(250.0), 1) == 60.5
    assert round(B.t_mid_mev_per_u(200.0), 1) == 48.7


def test_seeds() -> None:
    assert B.seed(1, 0) == 30092100 and B.seed(2, 2) == 30092202 and B.seed(5, 99) == 30092599
    with pytest.raises(ValueError):
        B.seed(6, 0)


def test_theta_rms_known_shape() -> None:
    a, b = math.radians(4.0), math.radians(39.0)
    th = np.linspace(4.0, 39.0, 2001)
    got = B.theta_rms_data(th, np.ones_like(th))  # isotropic: dsigma/dtheta ~ sin(theta)

    def prim(x: float) -> float:  # int x^2 sin x dx
        return -x * x * math.cos(x) + 2 * x * math.sin(x) + 2 * math.cos(x)

    want = math.degrees(math.sqrt((prim(b) - prim(a)) / (math.cos(a) - math.cos(b))))
    assert got == pytest.approx(want, rel=1e-6)
    rows = [{"species": s, "angle_deg": t, "value": 1.0, "unc": 0.1}
            for s in ("p", "d", "t") for t in (4.0, 9.0, 14.0)]  # fmt: skip
    assert not B.theta_rms_data_rows(rows)["evaluable"]  # < 4 angles: NOT_EVALUABLE
    rows += [{"species": s, "angle_deg": 19.0, "value": 1.0, "unc": 0.1} for s in ("p", "d", "t")]
    r = B.theta_rms_data_rows(rows)
    assert r["evaluable"] and r["n_angles"] == 4 and r["u_rel"] > 0.0


def test_data_window_sigma_trapezoid() -> None:
    rows = [{"angle_deg": t, "value": 1.0, "unc": 0.1} for t in np.linspace(4.0, 39.0, 801)]
    r = B.data_window_sigma(rows)
    want = 2 * math.pi * (math.cos(math.radians(4)) - math.cos(math.radians(39))) * 1000.0
    assert r["sigma_mb"] == pytest.approx(want, rel=1e-5)
    assert r["unc_mb"] == pytest.approx(0.1 * want, rel=1e-5)
    assert not B.data_window_sigma(rows[:1])["evaluable"]


def test_exact_expectation_and_categories() -> None:
    t = make_table()
    ex = B.exact_expectation(t, "C", "C", 100.0)  # grid node 1
    sig = t.arrays["chan_sigma_mb"][1, 1, 1]
    pr = sig / sig.sum()
    assert ex["multiplicity"]["p"] == pytest.approx(pr[0])
    assert ex["multiplicity"]["4He"] == pytest.approx(pr[1] + 3 * pr[2])
    assert ex["multiplicity"]["n"] == pytest.approx(pr[3])
    assert ex["branch_shares"]["(0,0)"] == pytest.approx(pr[2])
    # off grid: the rate-weighted two-node mixture equals the lerp of the channel sigmas
    e = 150.0
    i, w = t._node(e)
    s = (1 - w) * t.arrays["chan_sigma_mb"][1, 1, i] + w * t.arrays["chan_sigma_mb"][1, 1, i + 1]
    ex2 = B.exact_expectation(t, "C", "C", e)
    assert ex2["multiplicity"]["p"] == pytest.approx(s[0] / s.sum())
    assert ex2["sigma_rate_mb"] == pytest.approx(s.sum())
    cats = B.candidate_categories(t, "O", "C", 200.0)
    so = t.arrays["chan_sigma_mb"][2, 1, 2]
    assert cats["leading_z4"] == 0.0
    assert cats["one_he_no_z_ge3"] == 0.0  # 3He comes with a Z = 5 fragment here
    assert cats["no_z_ge2"] == 0.0
    assert sum(cats.values()) == pytest.approx(0.0)
    assert so.sum() > 0
    he = B.candidate_categories(t, "He", "C", 200.0)
    sh = t.arrays["chan_sigma_mb"][0, 1, 2]
    assert he["one_he_no_z_ge3"] == pytest.approx(sh[1])
    assert he["no_z_ge2"] == pytest.approx(sh[0] + sh[2] + sh[3])


def test_sum_rules_defect_stop() -> None:
    t = make_table()
    assert B.sum_rules(t, "C", "C", 150.0)["violations"] == 0
    cnt = np.array(t.arrays["part_counts"])
    cnt[1, 1, 1, 0, 0] = (0, 2, 0, 0, 0, 0)  # 12C -> 11B + 2p: Z not conserved
    with pytest.raises(B.DefectStop, match="conservation"):
        B.sum_rules(make_table_with(part_counts=cnt), "C", "C", 100.0)
    w = np.array(t.arrays["part_w"])
    w[1, 1, 1, 0, 0] = 0.7
    with pytest.raises(B.DefectStop, match="weights"):
        B.sum_rules(make_table_with(part_w=w), "C", "C", 100.0)


def test_mc_check_and_run_d1_synthetic() -> None:
    t = make_table()
    rec = B.run_d1(t, DOCS, n_events=400, sampler=fake_sampler)
    assert rec["mc_check_pass"], rec["mc_check"]
    assert [m["seed"] for m in rec["mc_check"]] == [30092100 + j for j in range(9)]
    assert {o["outcome"] for o in rec["outcomes"]["H1"].values()} == {"NOT_EVALUABLE"}
    assert all(n["label"] == B.NOT_LFL for n in rec["report_only_12C"] + rec["report_only_16O"])
    assert any(x["target"] == "H" and x["projectile"] == "O" for x in rec["excluded_nodes"])
    assert not any(n["projectile"] == "O" and n["target"] == "H" and n["energy_mev_u"] == 400.0
                   for n in rec["exact"])  # fmt: skip
    assert len(rec["report_only_16O"]) == 2 * len(B.S4_XI_NEAREST)
    assert "a4_ramp" in next(n for n in rec["exact"] if n["projectile"] == "C")
    bad = [types.SimpleNamespace(status="ok", products=(), t_res_mev=0.0, e_star_mev=0.0,
                                 q_mev=0.0)] * 50  # fmt: skip
    assert not B.mc_check(bad, B.exact_expectation(t, "C", "C", 100.0))["pass"]


def test_run_d2_synthetic_not_evaluable() -> None:
    rec = B.run_d2(make_table(), DOCS, n_events=300, sampler=fake_sampler)
    assert rec["seeds"] == [30092200, 30092201, 30092202]
    assert {o["outcome"] for o in rec["outcomes"]["H2"].values()} == {"NOT_EVALUABLE"}
    node = rec["report_only_12C"][0]
    assert node["theta_rms_data"]["evaluable"] and node["evaluable"] is False
    assert rec["local_booking"][0]["target_side_abraded_nucleons"] == 0
    assert "fraction_recoil_proton_ke_above_t_mid" in rec["local_booking"][0]


def test_run_d3b_mapping_and_acceptance() -> None:
    rec = B.run_d3b(make_table(), DOCS)
    assert rec["nodes"]["C"] == []  # S3 is report-only (A-11 clarification 2 (3))
    c = [n for n in rec["report_only"] if n["projectile"] == "C"]
    assert len(c) == 2 * 3 * 3 and {n["z_f"] for n in c} == {5, 4, 3}
    assert not any(n["evaluable"] for n in c) and all(n["label"] == B.NOT_LFL for n in c)
    n0 = c[0]
    assert n0["abs_ratio_minus_1"] == pytest.approx(abs(n0["ratio_m_over_x"] - 1.0))
    assert n0["one_sided_info_m_below_lower_bound"] == (
        n0["ratio_m_over_x"] < 1.0 - n0["threshold"]
    )
    assert {n["z_f"] for n in rec["nodes"]["O"]} == {7, 6, 5} and len(rec["nodes"]["O"]) == 6
    assert rec["outcomes"]["H3"]["C"]["outcome"] == "NOT_EVALUABLE"
    assert rec["outcomes"]["H3"]["O"]["n_evaluable"] == 6
    assert "≈ 2" in rec["unmapped_s3_categories"]
    assert rec["outcomes"]["H3"]["He"]["outcome"] == "NOT_EVALUABLE"
    o375 = next(n for n in rec["nodes"]["O"] if n["node"].startswith("O+C@400"))
    assert o375["deviation"]["chosen"]["energy_mev_u"] == 375.0
    t = make_table()
    assert B.sigma_zf(t, "C", "C", 100.0, 5) == pytest.approx(t.arrays["chan_sigma_mb"][1, 1, 1, 0])


def node_fn(zp: int, ap: int, zt: int, at: int, e: float) -> Any:
    za = np.array([[5, 11], [4, 8], [3, 6]])
    return types.SimpleNamespace(za=za, sigma_mb=np.array([10.0, 5.0, 2.0]) * (zt + e / 100))


def table_with(points: list[dict[str, Any]]) -> Any:
    info = _thaw(make_table().info)
    info["calibration"]["6-12"]["groups"] = [
        {"family": "water", "group": g, "factor": 1.0 + 0.1 * g} for g in (1, 2, 3)
    ]
    info["calibration"]["6-12"]["points"] = points
    return NuclearIonTable(info, dict(make_table().arrays), Path("synthetic"))


def cal_points() -> list[dict[str, Any]]:
    from ionmc.nuclear import ion_calibration as ic

    pts: list[dict[str, Any]] = []
    for g in (1, 2, 3):
        w = sum(m * float(ic.group_sums(node_fn(6, 12, *{"H": (1, 1), "O": (8, 16)}[s], 250.0),
                                        6)[list(ic.GROUPS[(6, 12)][g])].sum())
                for s, m in (("H", 2), ("O", 1)))  # fmt: skip
        pts.append({"family": "water", "group": g, "e_per_u": 250.0,
                    "sigma_calibrated_mb": (1.0 + 0.1 * g) * w})  # fmt: skip
    return pts


def test_d3c_self_check_pass_and_defect_stop() -> None:
    pts = cal_points()
    res = B.run_d3c(table_with(pts), node_fn)
    assert res["pass"] and len(res["points"]) == 3
    pts[1] = dict(pts[1], sigma_calibrated_mb=pts[1]["sigma_calibrated_mb"] * (1 + 1e-8))
    with pytest.raises(B.DefectStop, match="D3\\(c\\)"):
        B.run_d3c(table_with(pts), node_fn)


def test_d4_sigma_mc_decomposition_both_branches() -> None:
    t = make_table()

    def exact_list(proj: str, el: str, g: int) -> list[tuple[int, int, int]]:
        return [(5, 11, 1), (4, 8, 4), (-1, 10, 2)]

    def bad_list(proj: str, el: str, g: int) -> list[tuple[int, int, int]]:
        return [(5, 11, 1), (6, 12, 0)]  # a Delta A = 0 contribution cannot be excluded

    m = B.d4_model(t, "C", "C", 100.0, exact_list)
    sig = t.arrays["chan_sigma_mb"][1, 1, 1]
    drp = UNR + EXC + S2C
    assert m["sigma_mc_branch"] == "exact"
    assert m["sigma_mc_mb"] == pytest.approx(sig.sum() + drp)  # every channel has A_F < A_P
    assert m["sigma_cc_interval_mb"] == pytest.approx((sig[:3].sum(), sig[:3].sum() + drp))
    assert m["dz0_share_of_sigma_eff"] == pytest.approx(sig[3] / sig.sum())
    for fn in (bad_list, None):
        mi = B.d4_model(t, "C", "C", 100.0, fn)
        assert mi["sigma_mc_branch"] == "interval"
        assert mi["sigma_mc_mb"] == pytest.approx((sig.sum(), sig.sum() + drp))
    # decomposition violated (unregistered + excluded exceed sigma_R - sigma_eff) -> interval
    unr = np.array(t.arrays["unregistered_dropped_mb"]) + 20.0
    mv = B.d4_model(make_table_with(unregistered_dropped_mb=unr), "C", "C", 100.0, exact_list)
    assert mv["sigma_mc_branch"] == "interval"
    assert not mv["grid_nodes"][0]["decomposition_ok"]


def test_ordering_check_and_run_d4() -> None:
    def lst(proj: str, el: str, g: int) -> list[tuple[int, int, int]]:
        return [(1, 1, 1)]

    t = make_table()
    rec = B.run_d4(t, DOCS, lst)
    assert not any(rec["ordering"]["fired_by_ordering"].values())
    assert rec["ordering"]["skipped_reserved"] == ["O+H@400", "O+H@1000"]
    assert rec["outcomes"]["H4"]["He"]["outcome"] == "NOT_EVALUABLE"
    assert len(rec["nodes"]["C"]) == 4 and len(rec["nodes"]["O"]) == 2
    assert len(rec["report_only"]) == 2
    sr = np.array(t.arrays["sigma_r_mb"])
    sr[0, 1, 2] -= 50.0  # sigma_R < sigma_mc at one 4He node
    rec2 = B.run_d4(make_table_with(sigma_r_mb=sr), DOCS, lst)
    assert rec2["ordering"]["fired_by_ordering"]["He"]
    assert rec2["outcomes"]["H4"]["He"]["outcome"] == "FIRED"


def test_triggers_status_rules() -> None:
    base = {"code_sha": "a" * 40, "table_id": "t", "rule_text_sha256": "r", "status": "OK"}

    def per(o: str) -> dict[str, Any]:
        return {p: {"outcome": o} for p in ("He", "C", "O")}

    recs = {"d1": dict(base, outcomes={"H1": per("NOT_EVALUABLE")}),
            "d2": dict(base, outcomes={"H2": per("NOT_EVALUABLE")}),
            "d3": dict(base, outcomes={"H3": per("NOT_FIRED")}, d3c={"pass": True}),
            "d3a": dict(base, d3a={"result": "AGREE", "affected_projectiles": []}),
            "d4": dict(base, outcomes={"H4": {"He": {"outcome": "NOT_EVALUABLE"},
                                              "C": {"outcome": "NOT_FIRED"},
                                              "O": {"outcome": "NOT_FIRED"}}})}  # fmt: skip
    res = _rt(recs)
    st = res["hypothesis_status"]
    # H3: 16O NOT_FIRED (AGREE + D3(b) NOT_FIRED); 12C / 4He NOT_EVALUABLE -> overall NOT_FIRED
    assert res["per_hypothesis_projectile"]["H3"] == {"He": "NOT_EVALUABLE", "C": "NOT_EVALUABLE",
                                                      "O": "NOT_FIRED"}  # fmt: skip
    assert st == {"H1": "UNDETERMINED", "H2": "UNDETERMINED", "H3": "NOT_FIRED",
                  "H4": "NOT_FIRED", "H5": "PENDING_D5"}  # fmt: skip
    with pytest.raises(SystemExit, match="d3a"):
        _rt({k: v for k, v in recs.items() if k != "d3a"})
    assert res["summary"] == "incomplete: D5 pending"
    recs["d5"] = dict(base, outcomes={"H5": per("NOT_FIRED")}, run_id=D5_RUN_ID,
                      **_D5_ALL)  # fmt: skip
    recs["d5a"] = dict(base, d5_rule_text_sha256=H5R, **_d5a_frozen())
    recs["d5a_fail"] = _d5a_fail_record()
    recs["d5"] = dict(recs["d5"], d5_rule_text_sha256=H5R)
    assert _rt(recs)["summary"] == (
        "no trigger fired among the evaluable hypotheses; H1, H2 undetermined"
    )
    recs["d3"] = dict(recs["d3"], outcomes={"H3": dict(per("NOT_FIRED"), O={"outcome": "FIRED"})})
    assert _rt(recs)["hypothesis_status"]["H3"] == "FIRED"
    with pytest.raises(SystemExit, match="code_sha"):
        _rt(dict(recs, d4=dict(recs["d4"], code_sha="b" * 40)))
    with pytest.raises(SystemExit, match="DEFECT"):
        _rt(dict(recs, d2=dict(recs["d2"], status="DEFECT_STOP")))
    with pytest.raises(SystemExit, match="D3\\(c\\)"):
        _rt(dict(recs, d3=dict(recs["d3"], d3c={})))


def test_strict_json_writer(tmp_path: Path) -> None:
    obj = {"b": float("nan"), "a": [np.float64(1.5), float("inf"), np.int64(2)],
           "c": {"z": np.array([1.0, np.nan])}}  # fmt: skip
    p = B.write_json(tmp_path / "x.json", obj)
    text = p.read_text(encoding="utf-8")
    assert text.endswith("}\n") and not text.endswith("\n\n")
    assert "NaN" not in text and "Infinity" not in text
    assert json.loads(text) == {"a": [1.5, None, 2], "b": None, "c": {"z": [1.0, None]}}
    assert text.index('"a"') < text.index('"b"') and '\n  "a"' in text


def test_no_field_named_source_in_records() -> None:
    t = make_table()

    def keys(x: Any) -> set[str]:
        if isinstance(x, dict):
            return set(x) | set().union(*(keys(v) for v in x.values()))
        if isinstance(x, list):
            return set().union(*(keys(v) for v in x)) if x else set()
        return set()

    recs = [B.run_d3b(t, DOCS), B.run_d4(t, DOCS, None),
            B.run_d2(t, DOCS, n_events=50, sampler=fake_sampler)]  # fmt: skip
    for r in recs:
        assert "source" not in keys(json.loads(B.dumps(r)))


def test_dirty_tree_refusal(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    monkeypatch.setattr(B, "git_status_entries", lambda: [(" M", ("src/ionmc/x.py",))])

    def boom(_: str) -> Any:
        raise AssertionError("the table must not be loaded on a dirty tree")

    monkeypatch.setattr(B, "load_table", boom)
    with pytest.raises(SystemExit) as exc:
        B.cmd_run("d4", tmp_path, tmp_path)
    assert exc.value.code == 2


def test_rule_text_sha256_reading(tmp_path: Path) -> None:
    plan = ("intro\n**[2026-12-19, A-11: title]**\n\n(1) **Scope.** text\n(9) **Decisions.**\n"
            "- Q1 x\nNot a clinical claim.\n\n**PERF measurement protocol.** more\n")  # fmt: skip
    want = ("**[2026-12-19, A-11: title]**\n\n(1) **Scope.** text\n(9) **Decisions.**\n- Q1 x\n"
            "Not a clinical claim.\n")  # fmt: skip
    assert B.rule_text(plan) == want
    (tmp_path / "plan.md").write_text(plan, encoding="utf-8")
    import hashlib

    assert B.rule_text_sha256(tmp_path / "plan.md") == hashlib.sha256(want.encode()).hexdigest()
    with pytest.raises(SystemExit):
        B.rule_text(plan.replace("(9) **", "(8) **"))
    with pytest.raises(SystemExit):
        B.rule_text(plan + plan)
    real = B.rule_text((ROOT / B.PLAN_REL).read_text(encoding="utf-8"))
    assert real.startswith(B.RULE_HEADER) and real.rstrip().endswith(B.FOOTER)
    assert "(9) **Orchestrator decisions" in real and "PERF measurement protocol" not in real


def test_load_transcription_acquisition_entry(tmp_path: Path) -> None:
    (tmp_path / "S3.json").write_text(json.dumps(DOCS["S3"]), encoding="utf-8")
    doc, acq = B.load_transcription("S3", tmp_path)
    raw = (tmp_path / "S3.json").read_bytes()
    import hashlib

    assert acq["acquisition_id"] == "3ef298d77caf421cb66e919249c76053"
    assert acq["role"] == "evaluation" and acq["data_origin"] == "S3"
    assert acq["transcription_sha256"] == hashlib.sha256(raw).hexdigest()
    bad = dict(DOCS["S3"], acquisition_sha256="ff" * 32)
    (tmp_path / "S3.json").write_text(json.dumps(bad), encoding="utf-8")
    with pytest.raises(SystemExit, match="frozen"):
        B.load_transcription("S3", tmp_path)


@pytest.mark.skipif(
    os.environ.get("IONMC_LV_TIER") != "1" or os.environ.get("IONMC_B2_REAL_TABLE") != "1",
    reason="LV tier plus explicit opt-in: real table, only after the A-11 review of the script",
)
def test_lv_real_table_ordering_structure() -> None:  # pragma: no cover - LV tier only
    t = B.load_table(B.TABLE_ID)
    res = B.ordering_check(t, None)
    assert res["nodes_checked"] > 0


# --- seed ledger -------------------------------------------------------------------------------
def _ledgers(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, frag9: list[int],
             perf: list[int]) -> None:  # fmt: skip
    f, p = tmp_path / "frag9.json", tmp_path / "perf.json"
    f.write_text(json.dumps({"entries": [{"seed": s} for s in frag9]}), encoding="utf-8")
    p.write_text(json.dumps({"entries": [{"seed": s} for s in perf]}), encoding="utf-8")
    monkeypatch.setattr(B, "FRAG9_LEDGER", f)
    monkeypatch.setattr(B, "PERFCAL_LEDGER", p)
    monkeypatch.setattr(B, "git_status_entries", lambda: [])


def test_seed_ledger_writer(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _ledgers(tmp_path, monkeypatch, [20900001], [21001000])
    out = tmp_path / "b2"
    assert B.cmd_run("seeds", out, tmp_path) == 0
    doc = json.loads((out / "seed-ledger.json").read_text(encoding="utf-8"))
    assert doc["schema"] == 1 and doc["family"] == "b2diag" and doc["base"] == 30092000
    seeds = [e["seed"] for e in doc["entries"]]
    assert seeds == [30092100 + j for j in range(9)] + [30092200, 30092201, 30092202] + [
        30092510,
        30092520,
        30092530,
        30092500,
        30092501,
        30092502,
        30092503,
        30092504,
        30092505,
    ]
    assert len(doc["entries"]) == len(B.planned_entries()) == 21
    assert [("attempt" in e) for e in doc["entries"]] == [False] * 18 + [True] * 3
    assert [e["attempt"] for e in doc["entries"][-3:]] == [2, 2, 2]  # amendment D5a-1
    assert all(e["status"] == "planned" and e["run_id"] is None for e in doc["entries"])
    assert [e["purpose"] for e in doc["entries"][-9:]] == ["D5b"] * 3 + ["D5a"] * 6
    assert [e["case_label"] for e in doc["entries"][-3:]] == ["p 100 MeV", "p 200 MeV", "p 300 MeV"]
    # identical entries: kept (statuses preserved); different entries: refused
    doc["entries"][0]["status"] = "consumed"
    B.write_json(out / "seed-ledger.json", doc)
    assert B.cmd_run("seeds", out, tmp_path) == 0
    assert json.loads((out / "seed-ledger.json").read_text())["entries"][0]["status"] == "consumed"
    doc["entries"][0]["purpose"] = "other"
    B.write_json(out / "seed-ledger.json", doc)
    with pytest.raises(SystemExit) as exc:
        B.cmd_run("seeds", out, tmp_path)
    assert exc.value.code == 2


@pytest.mark.parametrize("where", ["frag9", "perf", "topas"])
def test_seed_collision_guard(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, where: str) -> None:
    _ledgers(tmp_path, monkeypatch, [30092100] if where == "frag9" else [],
             [30092201] if where == "perf" else [])  # fmt: skip
    if where == "topas":
        monkeypatch.setattr(B, "TOPAS_RANGE", (30092500, 30092599))

    def boom(_: str) -> Any:
        raise AssertionError("no table load on a seed collision")

    monkeypatch.setattr(B, "load_table", boom)
    with pytest.raises(SystemExit) as exc:
        B.cmd_run("seeds", tmp_path / "b2", tmp_path)
    assert exc.value.code == 2 and not (tmp_path / "b2" / "seed-ledger.json").exists()
    if where != "topas":
        with pytest.raises(SystemExit) as exc:
            B.cmd_run("d1" if where == "frag9" else "d2", tmp_path / "b2", tmp_path)
        assert exc.value.code == 2
    B.collision_guard([30092300])  # an unlisted seed passes


def test_d1_d2_ledger_refusal_and_consume(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _ledgers(tmp_path, monkeypatch, [], [])

    def boom(_: str) -> Any:
        raise AssertionError("no table load without a ledger")

    monkeypatch.setattr(B, "load_table", boom)
    out = tmp_path / "b2"
    for cmd in ("d1", "d2"):
        with pytest.raises(SystemExit) as exc:  # no ledger
            B.cmd_run(cmd, out, tmp_path)
        assert exc.value.code == 2
    assert B.cmd_run("seeds", out, tmp_path) == 0
    doc = json.loads((out / "seed-ledger.json").read_text(encoding="utf-8"))
    doc["entries"][9]["status"] = "void"  # first d2 seed no longer planned
    B.write_json(out / "seed-ledger.json", doc)
    with pytest.raises(SystemExit) as exc:
        B.cmd_run("d2", out, tmp_path)
    assert exc.value.code == 2
    doc["entries"][9]["status"] = "planned"  # restored: the ledger is valid again
    B.write_json(out / "seed-ledger.json", doc)
    led = B.ledger_require(out, [B.seed(1, j) for j in range(9)])
    B.ledger_consume(out, led, [B.seed(1, j) for j in range(9)], "d1.json")
    back = json.loads((out / "seed-ledger.json").read_text(encoding="utf-8"))
    assert {e["status"] for e in back["entries"][:9]} == {"consumed"}
    assert {e["run_id"] for e in back["entries"][:9]} == {"d1.json"}
    assert back["entries"][10]["status"] == "planned"
    B.ledger_require(out, [B.seed(1, 0)])  # consumed is accepted


# --- A-11 clarification 2 ------------------------------------------------------------------------
def test_h3_combined_rule() -> None:
    def b(o: str) -> dict[str, Any]:
        return {"He": {"outcome": "NOT_EVALUABLE"}, "C": {"outcome": "NOT_EVALUABLE"},
                "O": {"outcome": o}}  # fmt: skip

    agree = {"result": "AGREE", "affected_projectiles": []}
    disc_c = {"result": "DISCREPANCY", "affected_projectiles": ["C"]}
    disc_o = {"result": "DISCREPANCY", "affected_projectiles": ["O"]}

    def oc(d3b: dict[str, Any], d3a: dict[str, Any]) -> dict[str, str]:
        return {p: v["outcome"] for p, v in B.h3_combined(d3b, d3a).items()}

    assert oc(b("NOT_FIRED"), agree) == {"He": "NOT_EVALUABLE", "C": "NOT_EVALUABLE",
                                         "O": "NOT_FIRED"}  # fmt: skip
    assert oc(b("FIRED"), agree)["O"] == "FIRED"
    assert oc(b("NOT_FIRED"), disc_o)["O"] == "FIRED"
    r = oc(b("NOT_FIRED"), disc_c)
    assert r["C"] == "FIRED" and r["O"] == "NOT_EVALUABLE"  # NOT_FIRED only with D3(a) AGREE
    assert B.h3_combined(b("NOT_FIRED"), disc_c)["C"]["sub_class"] == "transcription"
    assert oc(b("NOT_EVALUABLE"), agree)["O"] == "NOT_EVALUABLE"


def _sha(path: Path) -> str:
    import hashlib

    return hashlib.sha256(path.read_bytes()).hexdigest()


def _fresh_repro(root: Path, head: str, dev: float = 1e-12) -> dict[str, Any]:
    return {
        "schema": B.REPRO_SCHEMA, "code_sha": head, "reference_file": B.QUAL6_REFERENCE_REL,
        "reference_sha256": _sha(root / B.QUAL6_REFERENCE_REL),
        "module_sha256_working_tree": _sha(root / B.ION_PARTITION_REL),
        "module_sha256_recorded": "f" * 64, "max_abs_deviation": dev,
        "max_abs_deviation_field": "/rows[0]/sigma", "tolerance": 1e-9,
        "reproduced": dev <= 1e-9, "verdict_recorded": "FAIL", "not_a_clinical_claim": True,
    }  # fmt: skip


def _install_rerun(monkeypatch: pytest.MonkeyPatch, fresh: dict[str, Any]) -> None:
    """The reproduce module's ``build`` and the AME loader replaced for the synthetic repo."""
    monkeypatch.setattr(B, "load_qual6_reproducer",
                        lambda: types.SimpleNamespace(build=lambda _t: dict(fresh)))  # fmt: skip
    monkeypatch.setattr(B, "qual6_ame_table", lambda: None)


REAL_AUDIT_BYTES = (ROOT / B.AUDIT_REL).read_bytes()
REAL_AUDIT = json.loads(REAL_AUDIT_BYTES)


def _repro_file(d: Path, root: Path, head: str, dev: float = 1e-12,
                over: dict[str, Any] | None = None) -> Path:  # fmt: skip
    r = d / "qual6-repro.json"
    r.write_text(json.dumps(_fresh_repro(root, head, dev) | (over or {})), encoding="utf-8")
    return r


def _mk_repo(tmp_path: Path) -> tuple[Path, str]:
    """Temporary repository with the REAL audit bytes at the canonical path and the real bytes of
    nucfrg2-equations.md and ion_partition.py (so the audit's recorded hashes match)."""
    root = tmp_path / "repo"
    files: dict[str, bytes] = {
        B.PLAN_REL: b"x\n**[2026-12-19, A-11: t]**\n(9) **Q.**\nNot a clinical claim.\nmore\n",
        B.SELF_REL: b"# script copy\n", B.DRIVER_REL: b"# driver copy\n",
        B.NUCFRG2_EQ_REL: (ROOT / B.NUCFRG2_EQ_REL).read_bytes(),
        B.ION_PARTITION_REL: (ROOT / B.ION_PARTITION_REL).read_bytes(),
        B.AUDIT_REL: REAL_AUDIT_BYTES,
        B.QUAL6_REFERENCE_REL: b'{"verdict": "FAIL"}\n',
        **{f"{B.DATA_REL}/{s}.json": json.dumps(d).encode() for s, d in DOCS.items()},
    }  # fmt: skip
    for rel, data in files.items():
        (root / rel).parent.mkdir(parents=True, exist_ok=True)
        (root / rel).write_bytes(data)
    _git(root, "init", "-q")
    _git(root, "add", "-A")
    _git(root, "commit", "-q", "-m", "synthetic")
    return root, _git(root, "rev-parse", "HEAD")


def _refused(fn: Any, capsys: pytest.CaptureFixture[str], match: str) -> None:
    with pytest.raises(SystemExit) as exc:
        fn()
    assert exc.value.code == 2
    assert match in capsys.readouterr().err


def test_audit_constant_is_the_committed_blob() -> None:
    assert _sha(ROOT / B.AUDIT_REL) == B.AUDIT_SHA256  # the canonical audit, unpatched constant


def test_d3a_ingest_and_refusals(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    root, head = _mk_repo(tmp_path)
    monkeypatch.setattr(B, "ROOT", root)
    real_resolve = B._resolve_commit
    monkeypatch.setattr(B, "_resolve_commit", lambda _sha: head)  # audited_head -> temp HEAD
    _install_rerun(monkeypatch, _fresh_repro(root, head))
    out = tmp_path / "o"
    out.mkdir()
    rec = B.run_d3a(_repro_file(out, root, head))["d3a"]
    assert rec["result"] == "DISCREPANCY" and rec["affected_projectiles"] == ["C", "He", "O"]
    assert rec["audit_binding"]["audit_sha256_working_tree"] == B.AUDIT_SHA256
    assert rec["audit_binding"]["audit_sha256_head_blob"] == B.AUDIT_SHA256
    ac = rec["audit_checked"]
    assert ac["n_confirmed"] == 1 and ac["n_agree"] == 53 and ac["audited_head_blobs_match"]
    assert ac["audited_head"] == REAL_AUDIT["audited_head"]
    chk = rec["qual6_reproduction_checked"]
    assert chk["code_sha"] == head and chk["reference_sha256"] == _sha(root / B.QUAL6_REFERENCE_REL)
    # audit content rules (on the real audit with one field changed)
    eqs = list(B.EQUATION_IDS)
    bad_audit = (
        ({"schema": "x"}, "audit schema"),
        ({"acquisition_id": B.TP3533_PREFIX + "0" * 24}, "TP-3533"),
        ({"pdf_sha256": B.TP3533_PDF_SHA256[:-1] + "0"}, "pdf_sha256"),
        ({"n_agree": 54}, "equations_checked"),
        ({"equations_checked": [], "n_agree": -1}, "frozen set"),
        ({"equations_checked": eqs[:-1], "n_agree": 52}, "frozen set"),
        ({"equations_checked": [*eqs[:-1], "1"]}, "frozen set"),
        ({"audited_head": "HEAD"}, "audited_head"),
        ({"nucfrg2_equations_sha256": "0" * 64}, "nucfrg2_equations_sha256"),
        ({"ion_partition_sha256": "0" * 64}, "ion_partition_sha256"),
    )
    for over, msg in bad_audit:
        _refused(lambda over=over: B._check_audit(REAL_AUDIT | over), capsys, msg)
    d0, d1 = REAL_AUDIT["discrepancies"][:2]
    conf, note = (d0, d1) if d0["confirmed"] else (d1, d0)
    for item, msg in (
        ({"affected_projectiles": []}, "names no projectile"),
        ({"ion_partition_line": "355"}, "not an int"),
        ({"equation": note["equation"]}, "duplicate discrepancy equation"),
        ({"equation": "40"}, "not in the frozen set"),
    ):
        disc = [dict(conf, **item), note]
        _refused(lambda disc=disc: B._check_audit(REAL_AUDIT | {"discrepancies": disc}), capsys,
                 msg)  # fmt: skip
    # reproduction re-run rules
    bad_repro = (
        ({"schema": "x"}, "schema"),
        ({"code_sha": "0" * 40}, "code_sha"),
        ({"reference_file": "qual6-attempt-3.json"}, "reference_file"),
        ({"reference_sha256": "0" * 64}, "reference_sha256"),
        ({"module_sha256_working_tree": "0" * 64}, "module_sha256_working_tree"),
        ({"max_abs_deviation": 0.0}, "max_abs_deviation"),  # fabricated: differs from rerun
        ({"max_abs_deviation_field": "/x"}, "max_abs_deviation_field"),
        ({"verdict_recorded": "PASS"}, "verdict_recorded"),
        ({"module_sha256_recorded": "0" * 64}, "module_sha256_recorded"),
        ({"not_a_clinical_claim": False}, "not_a_clinical_claim"),
        ({"tolerance": 1e-6}, "1e-9"),
    )
    for over, msg in bad_repro:
        r5 = _repro_file(out, root, head, over=over)
        _refused(lambda r5=r5: B.run_d3a(r5), capsys, msg)
    r6 = _repro_file(out, root, head)
    _install_rerun(monkeypatch, _fresh_repro(root, head, dev=1e-3))  # the rerun does not reproduce
    _refused(lambda: B.run_d3a(r6), capsys, "max_abs_deviation")
    _install_rerun(monkeypatch, _fresh_repro(root, "0" * 40))
    _refused(lambda: B.run_d3a(r6), capsys, "HEAD")
    # audited_head: not a commit of the repository (the real resolver), or blobs that differ
    monkeypatch.setattr(B, "_resolve_commit", real_resolve)
    _refused(lambda: B._check_audit(REAL_AUDIT), capsys, "not a commit")
    ip = root / B.ION_PARTITION_REL
    good = ip.read_bytes()
    ip.write_bytes(good + b"# changed\n")
    _git(root, "commit", "-q", "-am", "other partition")
    other = _git(root, "rev-parse", "HEAD")
    ip.write_bytes(good)
    _git(root, "commit", "-q", "-am", "restore")
    monkeypatch.setattr(B, "_resolve_commit", lambda _sha: other)
    _refused(lambda: B._check_audit(REAL_AUDIT), capsys, "at audited_head")
    # canonical binding: a different schema-conforming all-agree audit, committed, is refused
    monkeypatch.setattr(B, "_resolve_commit", lambda _sha: head)
    notes = [dict(d, confirmed=False) for d in REAL_AUDIT["discrepancies"]]
    agree = REAL_AUDIT | {"n_agree": 54, "discrepancies": notes}
    canon = root / B.AUDIT_REL
    canon.write_text(json.dumps(agree, indent=1) + "\n", encoding="utf-8")
    _git(root, "commit", "-q", "-am", "replaced audit")
    head2 = _git(root, "rev-parse", "HEAD")
    _install_rerun(monkeypatch, _fresh_repro(root, head2))
    r7 = _repro_file(out, root, head2)
    _refused(lambda: B.run_d3a(r7), capsys, "canonical")
    # the canonical bytes in the working tree but a different committed blob: refused
    canon.write_bytes(REAL_AUDIT_BYTES)
    _refused(lambda: B.run_d3a(r7), capsys, "committed blob")


def test_clean_tree_tolerates_only_the_record_set(monkeypatch: pytest.MonkeyPatch) -> None:
    ok = [("??", (f"{B.B2_REL}/d1.json",)), (" M", (f"{B.B2_REL}/seed-ledger.json",)),
          ("??", (f"{B.B2_REL}/d3a.json",))]  # fmt: skip
    monkeypatch.setattr(B, "git_status_entries", lambda: ok)
    B.require_clean_tree()
    bads = [("??", (f"{B.B2_REL}/other.json",)), (" M", (f"{B.B2_REL}/data/S1.json",)),
            (" M", ("src/ionmc/x.py",)), ("R ", (f"{B.B2_REL}/d4.json", "src/x.py"))]  # fmt: skip
    for bad in bads:
        monkeypatch.setattr(B, "git_status_entries", lambda bad=bad: [*ok, bad])
        with pytest.raises(SystemExit) as exc:
            B.require_clean_tree()
        assert exc.value.code == 2


def test_parse_porcelain_z() -> None:
    out = f"?? {B.B2_REL}/d1.json -> d2.json\0R  new.json\0old.json\0C  c.json\0o.json\0 M a b\0"
    assert B.parse_porcelain_z(out) == [
        ("??", (f"{B.B2_REL}/d1.json -> d2.json",)), ("R ", ("new.json", "old.json")),
        ("C ", ("c.json", "o.json")), (" M", ("a b",))]  # fmt: skip


def _git(root: Path, *args: str) -> str:
    import subprocess

    r = subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@t", *args], cwd=root,
                       capture_output=True, text=True, check=True)  # fmt: skip
    return r.stdout.strip()


def test_cli_sequence_one_code_sha(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    root, head = _mk_repo(tmp_path)
    outside = tmp_path / "outside"
    outside.mkdir()
    frag9, perf = outside / "frag9.json", outside / "perf.json"
    frag9.write_text(json.dumps({"entries": [{"seed": 20900001}]}), encoding="utf-8")
    perf.write_text(json.dumps({"entries": [{"seed": 21001000}]}), encoding="utf-8")
    repro = _repro_file(outside, root, head)
    _install_rerun(monkeypatch, _fresh_repro(root, head))
    monkeypatch.setattr(B, "_resolve_commit", lambda _sha: head)
    table = table_with(cal_points())
    monkeypatch.setattr(sys, "path", list(sys.path))
    for k, v in {
        "ROOT": root,
        "FRAG9_LEDGER": frag9,
        "PERFCAL_LEDGER": perf,
        "N_EVENTS": 200,
        "load_table": lambda _id: table,
        "ame_node_fn": lambda: node_fn,
        "_ame": lambda: None,
        "_event_setup": lambda _t: (None, None),
        "_sampler": lambda: fake_sampler,
        "builder_channel_list": lambda _a, _g: (lambda p, e, g: [(1, 1, 1)]),
    }.items():
        monkeypatch.setattr(B, k, v)  # fmt: skip
    for argv in (
        ["seeds"],
        ["d1"],
        ["d2"],
        ["d3"],
        ["d4"],
        ["d3a", "--qual6-reproduction", str(repro)],
        ["triggers"],
    ):
        assert B.main(argv) == 0, argv
    b2 = root / B.B2_REL
    names = ("d1", "d2", "d3", "d4", "d3a", "triggers")
    recs = {n: json.loads((b2 / f"{n}.json").read_text(encoding="utf-8")) for n in names}
    assert {r["code_sha"] for r in recs.values()} == {head}
    assert len({r["rule_text_sha256"] for r in recs.values()}) == 1
    led = json.loads((b2 / "seed-ledger.json").read_text(encoding="utf-8"))
    assert {e["status"] for e in led["entries"] if e["d"] in (1, 2)} == {"consumed"}
    assert recs["triggers"]["hypothesis_status"]["H1"] == "UNDETERMINED"
    assert recs["triggers"]["d3a"]["result"] == "DISCREPANCY"
    assert recs["triggers"]["hypothesis_status"]["H3"] == "FIRED"  # confirmed audit item
    (root / "foreign.txt").write_text("x\n", encoding="utf-8")
    with pytest.raises(SystemExit) as exc:
        B.main(["triggers"])
    assert exc.value.code == 2


def test_rename_onto_record_path_is_foreign(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root, _ = _mk_repo(tmp_path)
    monkeypatch.setattr(B, "ROOT", root)
    B.require_clean_tree()
    b2 = root / B.B2_REL
    b2.mkdir(parents=True, exist_ok=True)
    tricky = b2 / "d1.json -> d2.json"  # an untracked file literally named like a rename
    tricky.write_text("{}\n", encoding="utf-8")
    assert ("??", (f"{B.B2_REL}/d1.json -> d2.json",)) in B.git_status_entries()
    with pytest.raises(SystemExit) as exc:
        B.require_clean_tree()
    assert exc.value.code == 2
    tricky.unlink()
    _git(root, "mv", B.DRIVER_REL, f"{B.B2_REL}/d4.json")
    assert ("R ", (f"{B.B2_REL}/d4.json", B.DRIVER_REL)) in B.git_status_entries()
    with pytest.raises(SystemExit) as exc:
        B.require_clean_tree()
    assert exc.value.code == 2


# --- A-12 discriminator D-A (subcommand a12) -------------------------------------------------
A12_PLAN = (
    "intro\n**[2026-12-19, A-11: title]**\n\n(1) **Scope.** text\n(9) **Decisions.**\n"
    "Not a clinical claim.\n\n(4) Fresh held-out discriminator D-A rule paragraph.\n"
    "(c) Node N4 (water family, K2 domain) paragraph.\ntrailer\n"
)


def _a12_docs(x4: float = 1303.0) -> dict[str, Any]:
    return {
        "S11": {"tables": {"Table I": {"rows": [{"isotope": "12C", "target": "C",
                                                 "E_per_A_MeV": 937, "sigma_cc_mb": 733,
                                                 "sigma_cc_err_mb": 7}]}}},
        "S12": {"tables": {"Table 1": {"rows": [
            {"isotope": "12C", "E_per_A_MeV": 928, "sigma_cc_C_mb": 764, "sigma_cc_C_err_mb": 5,
             "sigma_cc_H_mb": 217, "sigma_cc_H_err_mb": 4}]}}},
        "S13": {"tables": {"Table 1": {"rows": [
            {"beam": "12C", "E_MeV_per_nucleon": 362, "sigma_mb": 176.4,
             "sigma_err_code": "A"}]}}},
        "S14": {"rows": [
            {"target": "water", "E_in_MeV_per_u": 200, "E_out_MeV_per_u": 136,
             "quantity": "TCRCS", "sigma_mb": x4, "err_mb": 20},
            *({"target": "water", "quantity": "partial", "fragment_Z": z, "sigma_mb": v,
               "err_mb": u} for z, v, u in ((5, 232, 21), (4, 115, 18), (3, 182, 19)))]},
    }  # fmt: skip


def _a12_tables(scale: float = 4.0) -> tuple[Any, Any]:
    """Synthetic B (default) and K (candidate: the Delta Z = 6 channel of the 12C H and O rows
    scaled by ``scale``, so K differs from B at water and H nodes)."""
    tb = make_table()
    info = _thaw(tb.info)
    info["table_id"] = "synthetic-k"
    info["a12_candidate"] = True
    info["calibration"]["6-12"]["domains"] = [
        {"family": "water", "group": "rem", "e_min_mev_u": 113.0, "e_max_mev_u": 241.0},
        {"family": "C", "group": "tot", "e_min_mev_u": 112.0, "e_max_mev_u": 254.0},
    ]  # fmt: skip
    arrays = dict(tb.arrays)
    sig = np.array(arrays["chan_sigma_mb"], copy=True)
    ip = tb.projectiles.index((6, 12))
    ic = [i for i in range(4) if tuple(tb.arrays["chan_za"][ip][i]) == (0, 0)][0]
    for el in ("H", "O"):
        sig[ip, tb.elements.index(el), :, ic] *= scale
    arrays["chan_sigma_mb"] = sig
    return tb, NuclearIonTable(info, arrays, Path("synthetic-k"))


def test_a12_decision_matrix_all_eight() -> None:
    for b in (False, True):
        for k in (False, True):
            for n in (False, True):
                got = B.a12_decision_k2(b, k, n)
                want = ("REJECTED" if k else "ACCEPTED_SINGLE_NODE" if (b and n)
                        else "NON_DISCRIMINATING")  # fmt: skip
                assert got == want, (b, k, n)


def test_a12_domain_flags() -> None:
    _, tk = _a12_tables()
    assert B.a12_domain_flags(tk, 168.0) == {"K2": True, "K1": True}
    assert B.a12_domain_flags(tk, 113.0) == {"K2": True, "K1": True}
    assert B.a12_domain_flags(tk, 241.0) == {"K2": True, "K1": True}
    assert B.a12_domain_flags(tk, 250.0) == {"K2": False, "K1": True}
    assert B.a12_domain_flags(tk, 112.5) == {"K2": False, "K1": True}
    assert B.a12_domain_flags(tk, 362.0) == {"K2": False, "K1": False}
    assert B.a12_domain_flags(tk, 928.0) == {"K2": False, "K1": False}


def test_a12_arm_n_construction() -> None:
    tb, tk = _a12_tables()
    for node in B.a12_nodes(_a12_docs()):
        r = B.a12_arm_n(tb, tk, node)
        e, tgt = node["energy_mev_u"], node["target"]
        (b_lo, b_hi), (k_lo, k_hi) = B.a12_sigma_cc(tb, tgt, e), B.a12_sigma_cc(tk, tgt, e)
        assert b_hi - b_lo > 0.0 and k_hi - k_lo > 0.0  # non-zero dropped share
        n_lo, n_hi = r["m"]
        assert r["retained_mb"] == {"B": b_lo, "K": k_lo, "N": n_lo}
        assert r["interval_mb"]["K"] == [k_lo, k_hi]
        if tgt == "C":  # K = B on the C row: nothing to over-apply
            assert (n_lo, n_hi) == pytest.approx((k_lo, k_hi), rel=1e-12)
            continue
        assert abs((n_lo - k_lo) - (k_lo - b_lo)) <= 1e-9 * max(k_lo, 1.0)
        assert abs((n_hi - k_hi) - (k_lo - b_lo)) <= 1e-9 * max(k_lo, 1.0)  # dropped unchanged
        assert (
            r["dz_span"] == [4, 6] and r["scaled_rows"] == ["H", "O"]
            if tgt == "water"
            else r["scaled_rows"] == ["H"]
        )
        assert r["scale"] is not None and r["scale"] > 1.0


def test_a12_arm_n_scales_only_branch_channels() -> None:
    tb, tk = _a12_tables()
    view = B.a12_scaled_view(tk, ["H", "O"], 4, 6, 2.0)
    a, b = np.asarray(tk.arrays["chan_sigma_mb"]), np.asarray(view.arrays["chan_sigma_mb"])
    ip = tk.projectiles.index((6, 12))
    dz = 6 - tk.arrays["chan_za"][ip][:, 0]
    for it, el in enumerate(tk.elements):
        for ic in range(4):
            f = 2.0 if (el in ("H", "O") and 4 <= dz[ic] <= 6) else 1.0
            assert np.array_equal(b[ip, it, :, ic], a[ip, it, :, ic] * f)
    assert np.array_equal(b[0], a[0]) and np.array_equal(b[2], a[2])  # other projectiles


def test_a12_run_outcomes_follow_the_arms() -> None:
    tb, tk = _a12_tables()
    m_b = B.a12_sigma_cc(tb, "water", 168.0)[0]  # a data value inside the interval of that arm
    m_k = B.a12_sigma_cc(tk, "water", 168.0)[0]
    assert abs(m_b / m_k - 1.0) > 0.2
    res = B.run_a12(tb, tk, _a12_docs(x4=m_k))  # data = K: K passes, B and N deviate
    assert res["decisions"]["K2"]["decision"] == "ACCEPTED_SINGLE_NODE"
    assert res["decisions"]["K2"]["labels"] == ["single-node", "same-technique"]
    assert res["decisions"]["K1"]["decision"] == "UNVALIDATED"
    res = B.run_a12(tb, tk, _a12_docs(x4=m_b))  # data = B: K deviates
    assert res["decisions"]["K2"]["decision"] == "REJECTED"
    res = B.run_a12(tk, tk, _a12_docs(x4=m_k))  # B = K: no baseline failure, no power
    assert res["decisions"]["K2"]["decision"] == "NON_DISCRIMINATING"
    nodes = {n["node"]: n for n in res["nodes"]}
    assert set(nodes) == {"N1", "N2", "N3", "N4"}
    assert nodes["N4"]["in_domain"]["K2"] and not nodes["N1"]["in_domain"]["K2"]
    assert not nodes["N3"]["in_domain"]["K1"]
    assert nodes["N1"]["u_rel"] == 0.025 and nodes["N4"]["u_rel"] == pytest.approx(20 / m_k, rel=1)
    assert nodes["N4"]["arms"]["K"]["a"] == B.ATT
    assert nodes["N4"]["arms"]["K"]["d"] == 0.0 and len(nodes["N4"]["arms"]["K"]["m"]) == 2
    ro = res["report_only"]
    em = ro["energy_mean_water"]
    assert em["label"].startswith("uniform-in-energy mean over the table grid; NOT")
    # no S14 comparison fields: the energy mean is not the thick-target observable
    assert set(em) == {"label", "e_in_mev_u", "e_out_mev_u", "model_interval_mb"}
    assert set(em["model_interval_mb"]) == {"B", "K"} and len(em["model_interval_mb"]["K"]) == 2
    assert [p["delta_z"] for p in ro["s14_partials"]] == [1, 2, 3]
    assert ro["S11"]["target"] == "C"


def test_a12_energy_mean_is_the_uniform_energy_mean() -> None:
    tb, _ = _a12_tables()
    es = np.linspace(136.0, 200.0, 4001)
    iv = np.array([B.a12_sigma_cc(tb, "water", float(e)) for e in es])
    assert B.a12_energy_mean(tb, 200.0, 136.0) == pytest.approx(tuple(iv.mean(axis=0)), rel=1e-3)


def test_a12_data_value_inside_the_interval_gives_d_zero() -> None:
    tb, tk = _a12_tables()
    lo, hi = B.a12_sigma_cc(tk, "water", 168.0)
    assert hi > lo
    arm = B._a12_arm((lo, hi), 0.5 * (lo + hi), 0.01)
    assert arm["d"] == 0.0 and arm["deviates"] is False and arm["m"] == [lo, hi]
    out = B._a12_arm((lo, hi), 2.0 * hi, 0.01)  # outside: distance from the nearer end
    assert out["d"] == pytest.approx(abs(hi / (2.0 * hi) - 1.0)) and out["deviates"]


def _a12_patch(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, tb: Any, tk: Any) -> Path:
    import ionmc.nuclear.ion_a12_candidate as cand

    data = tmp_path / "data"
    data.mkdir()
    shas = {}
    for sid, doc in _a12_docs().items():
        raw = json.dumps(doc).encode()
        (data / f"{sid}.json").write_bytes(raw)
        shas[sid] = B.sha256_bytes(raw)
    plan = tmp_path / "plan.md"
    plan.write_text(A12_PLAN, encoding="utf-8")
    monkeypatch.setattr(B, "A12_RECORD_SHA256", shas)
    monkeypatch.setattr(B, "TABLE_ID", "synthetic-b2")
    monkeypatch.setattr(B, "A12_DEFAULT_PREFIX", "synthetic")
    monkeypatch.setattr(B, "A12_CANDIDATE_ID", "synthetic-k")
    monkeypatch.setattr(B, "require_clean_tree", lambda: None)
    monkeypatch.setattr(B, "load_table", lambda _i: tb)
    monkeypatch.setattr(B, "code_identity", lambda: {"code_sha": "c" * 40, "src_ionmc_tree": "t"})
    monkeypatch.setattr(cand, "load_candidate_a12", lambda _c, _i, *, allow_a12_candidate: tk)
    return plan


def test_a12_cmd_record_one_sha_and_no_source_key(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    tb, tk = _a12_tables()
    plan = _a12_patch(monkeypatch, tmp_path, tb, tk)
    out = tmp_path / "out"
    assert B.cmd_a12(out, tmp_path / "data", plan) == 0
    rec = json.loads((out / "a12.json").read_text(encoding="utf-8"))
    assert rec["head_sha"] == rec["code_sha"] == "c" * 40
    assert rec["not_a_clinical_claim"] is True and rec["subcommand"] == "a12"
    assert rec["table_ids"] == {"default": "synthetic-b2", "candidate": "synthetic-k"}
    assert rec["plan_sha256"] == B.sha256_bytes(A12_PLAN.encode())
    want = B.sha256_bytes(
        b"(4) Fresh held-out discriminator D-A rule paragraph.\n"
        b"(c) Node N4 (water family, K2 domain) paragraph.\n")  # fmt: skip
    assert rec["rule_text_sha256"] == want
    assert {"decisions", "nodes", "report_only"} <= set(rec)

    def keys(x: Any) -> set[str]:
        if isinstance(x, dict):
            return set(x) | set().union(*(keys(v) for v in x.values()))
        if isinstance(x, list):
            return set().union(*(keys(v) for v in x)) if x else set()
        return set()

    assert "source" not in keys(rec)


def test_a12_refusals(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    tb, tk = _a12_tables()
    plan = _a12_patch(monkeypatch, tmp_path, tb, tk)
    data = tmp_path / "data"
    monkeypatch.setattr(B, "A12_CANDIDATE_ID", "other-id")  # wrong candidate id
    with pytest.raises(SystemExit, match="candidate table id"):
        B.cmd_a12(tmp_path / "o1", data, plan)
    monkeypatch.setattr(B, "A12_CANDIDATE_ID", "synthetic-k")
    monkeypatch.setattr(B, "TABLE_ID", "other-default")  # wrong default id
    with pytest.raises(SystemExit, match="default table id"):
        B.cmd_a12(tmp_path / "o2", data, plan)
    monkeypatch.setattr(B, "TABLE_ID", "synthetic-b2")
    shas = dict(B.A12_RECORD_SHA256)
    shas["S12"] = "0" * 64  # wrong record sha
    monkeypatch.setattr(B, "A12_RECORD_SHA256", shas)
    with pytest.raises(SystemExit, match="S12.json sha256"):
        B.cmd_a12(tmp_path / "o3", data, plan)
    shas["S12"] = B.sha256_bytes((data / "S12.json").read_bytes())
    plan.write_text(A12_PLAN.split("(4) Fresh")[0], encoding="utf-8")  # A-12 paragraphs absent
    with pytest.raises(SystemExit, match="plan marker"):
        B.cmd_a12(tmp_path / "o4", data, plan)
    assert not any((tmp_path / n).exists() for n in ("o1", "o2", "o3", "o4"))


def test_a12_is_a_recognised_subcommand() -> None:
    assert "a12.json" in B.RECORD_NAMES
    assert B.build_parser().parse_args(["a12"]).cmd == "a12"


A12R_PLAN = A12_PLAN.replace(
    "trailer\n",
    "(2) H3-16O: NO admissible correction. Replication paragraph.\n"
    "(5) A-12 (2) replication nodes (information). Addendum paragraph.\ntrailer\n")  # fmt: skip


def _a12r_docs(
    x12c: float = 898.0, x12h: float = 284.0, x13: float = 233.3, e12: float = 920.0
) -> dict[str, Any]:
    return {
        "S10": {"tables": {"Table I": {
            "rows": [
                {"element": "He", "sigma_mb": 100.0, "stat_mb": 1.0, "sys_mb": 1.0},
                {"element": "N", "sigma_mb": 117.0, "stat_mb": 6.0, "sys_mb": 4.0},
                {"element": "C", "sigma_mb": 136.0, "stat_mb": 6.0, "sys_mb": 4.0}],
            "verbatim": {
                "effective_energy_sentence": "estimated by MC simulation to be equal to "
                                             "393 MeV/nucleon at the center of the target",
                "beam_and_target_sentence": "16O beam at 400 MeV/nucleon on a C target",
                "acceptance_sentence": "fragments within theta <= 5.7 deg"}}}},
        "S12": {"tables": {"Table 1": {"rows": [
            {"isotope": "12C", "E_per_A_MeV": 928, "sigma_cc_C_mb": 764, "sigma_cc_C_err_mb": 5,
             "sigma_cc_H_mb": 217, "sigma_cc_H_err_mb": 4},
            {"isotope": "16O", "E_per_A_MeV": e12, "sigma_cc_C_mb": x12c,
             "sigma_cc_C_err_mb": 7, "sigma_cc_H_mb": x12h, "sigma_cc_H_err_mb": 7}]}}},
        "S13": {"tables": {"Table 1": {"rows": [
            {"beam": "12C", "E_MeV_per_nucleon": 362, "sigma_mb": 176.4, "sigma_err_code": "A"},
            {"beam": "16O", "E_MeV_per_nucleon": 387, "sigma_mb": x13,
             "sigma_err_code": "A"}]}}},
    }  # fmt: skip


def _a12r_patch(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, tb: Any, docs: dict[str, Any] | None = None
) -> Path:
    data = tmp_path / "data"
    data.mkdir(exist_ok=True)
    shas = {}
    for sid, doc in (docs or _a12r_docs()).items():
        raw = json.dumps(doc).encode()
        (data / f"{sid}.json").write_bytes(raw)
        shas[sid] = B.sha256_bytes(raw)
    plan = tmp_path / "plan.md"
    plan.write_text(A12R_PLAN, encoding="utf-8")
    monkeypatch.setattr(B, "A12R_RECORD_SHA256", shas)
    monkeypatch.setattr(B, "TABLE_ID", "synthetic-b2")
    monkeypatch.setattr(B, "A12_DEFAULT_PREFIX", "synthetic")
    monkeypatch.setattr(B, "require_clean_tree", lambda: None)
    monkeypatch.setattr(B, "load_table", lambda _i: tb)
    monkeypatch.setattr(B, "code_identity", lambda: {"code_sha": "c" * 40, "src_ionmc_tree": "t"})
    return plan


def _a12r_nodes(tb: Any, docs: dict[str, Any] | None = None) -> dict[str, Any]:
    res = B.run_a12_replication(tb, docs or _a12r_docs())
    return {n["node"]: n for n in res["nodes"]}


def test_a12r_nodes_and_models() -> None:
    tb = make_table()
    nodes = _a12r_nodes(tb)
    assert list(nodes) == ["R3-S10-Z7", "R3-S10-Z6", "R4-S12-C", "R4-S12-H", "R4-S13-H"]
    for zf in (7, 6):
        n = nodes[f"R3-S10-Z{zf}"]
        assert n["m"] == B.sigma_zf(tb, "O", "C", 393.0, zf)
        assert n["a"] == 0.50 and n["allowance_kind"] == "thin" and n["target"] == "C"
    assert nodes["R3-S10-Z7"]["u_rel"] == pytest.approx(math.hypot(6, 4) / 117)
    assert nodes["R3-S10-Z6"]["u_rel"] == pytest.approx(math.hypot(6, 4) / 136)
    for key, tg, e, u, x in (("R4-S12-C", "C", 920.0, 7 / 898, 898.0),
                             ("R4-S12-H", "H", 920.0, 7 / 284, 284.0),
                             ("R4-S13-H", "H", 387.0, 0.025, 233.3)):  # fmt: skip
        n = nodes[key]
        assert n["m"] == list(B.d4_model(tb, "O", tg, e, None)["sigma_cc_interval_mb"])
        assert n["a"] == 0.06 and n["u_rel"] == pytest.approx(u) and n["x_mb"] == x
        assert n["energy_mev_u"] == e and n["evaluable"] is True
    assert nodes["R4-S12-C"]["same_experiment_as"] == "R4-S12-H"
    assert nodes["R4-S12-H"]["same_experiment_as"] == "R4-S12-C"


def test_a12r_s10_label_not_acceptance_matched() -> None:
    nodes = _a12r_nodes(make_table())
    for k in ("R3-S10-Z7", "R3-S10-Z6"):
        n = nodes[k]
        assert n["acceptance_matched"] is False and n["evaluable"] is False
        assert n["labels"] == ["not acceptance-matched", "information only"]
        assert n["reason"] == B.A12R_S10_REASON and n["reason"].startswith("not acceptance-matched")
        assert n["energy_mev_u"] == 393.0 and n["energy_extraction_mev_u"] == 400.0
        assert n["acceptance_quote"] == "fragments within theta <= 5.7 deg"
        for f in ("m", "x_mb", "u_rel", "a", "d", "threshold"):  # information is still computed
            assert isinstance(n[f], float)
        assert isinstance(n["deviates"], bool)


def test_a12r_interval_and_point_deviation() -> None:
    tb = make_table()
    lo, hi = B.d4_model(tb, "O", "C", 920.0, None)["sigma_cc_interval_mb"]
    n = _a12r_nodes(tb, _a12r_docs(x12c=0.5 * (lo + hi)))["R4-S12-C"]
    assert n["d"] == 0.0 and n["deviates"] is False
    zf6 = B.sigma_zf(tb, "O", "C", 393.0, 6)
    docs = _a12r_docs()
    docs["S10"]["tables"]["Table I"]["rows"][2]["sigma_mb"] = zf6
    assert _a12r_nodes(tb, docs)["R3-S10-Z6"]["d"] == 0.0
    docs["S10"]["tables"]["Table I"]["rows"][2]["sigma_mb"] = zf6 / 2.0  # model is 2x the data
    n = _a12r_nodes(tb, docs)["R3-S10-Z6"]
    assert n["d"] == pytest.approx(1.0) and n["deviates"] is True


def test_a12r_replication_outcomes_rule() -> None:
    tb = make_table()
    mid = {
        k: 0.5 * sum(B.d4_model(tb, "O", t, e, None)["sigma_cc_interval_mb"])
        for k, t, e in (("c", "C", 920.0), ("h", "H", 920.0), ("s", "H", 387.0))
    }
    for nbad, want in ((0, "NOT_FIRED"), (1, "NOT_FIRED"), (2, "FIRED")):
        x = {k: v * (3.0 if i < nbad else 1.0) for i, (k, v) in enumerate(mid.items())}
        res = B.run_a12_replication(tb, _a12r_docs(x["c"], x["h"], x["s"]))
        assert "outcomes" not in res and "decisions" not in res
        h4 = res["replication_outcomes"]["H4"]["O"]
        assert h4["outcome"] == want and h4["n_evaluable"] == 3 and h4["n_deviating"] == nbad
        assert h4["label"] == "replication"
        h3 = res["replication_outcomes"]["H3"]["O"]  # D1: the S10 nodes are not evaluable
        assert h3["outcome"] == "NOT_EVALUABLE" and h3["n_evaluable"] == 0


def test_a12r_out_of_grid_is_not_evaluable() -> None:
    nodes = _a12r_nodes(make_table(), _a12r_docs(e12=1200.0))
    for k in ("R4-S12-C", "R4-S12-H"):
        n = nodes[k]
        assert n["evaluable"] is False and n["reason"] == B.A12R_GRID_REASON
        assert n["m"] is None and n["d"] is None and n["deviates"] is None
    assert nodes["R4-S13-H"]["evaluable"] is True


def test_a12r_refusals(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    tb = make_table()
    plan = _a12r_patch(monkeypatch, tmp_path, tb)
    data = tmp_path / "data"
    outs = [tmp_path / f"o{i}" for i in range(8)]
    monkeypatch.setattr(B, "TABLE_ID", "other-default")  # 2: wrong default id
    with pytest.raises(SystemExit, match="default table id"):
        B.cmd_a12_replication(outs[0], data, plan)
    monkeypatch.setattr(B, "TABLE_ID", "synthetic-b2")
    good = dict(B.A12R_RECORD_SHA256)
    monkeypatch.setattr(B, "A12R_RECORD_SHA256", good | {"S10": "0" * 64})  # 3: wrong sha
    with pytest.raises(SystemExit, match="S10.json sha256"):
        B.cmd_a12_replication(outs[1], data, plan)
    (data / "S13.json").rename(data / "S13.bak")
    monkeypatch.setattr(B, "A12R_RECORD_SHA256", good)
    with pytest.raises(SystemExit, match="S13.json is missing"):  # 3: missing record
        B.cmd_a12_replication(outs[2], data, plan)
    (data / "S13.bak").rename(data / "S13.json")

    def refuse(docs: dict[str, Any], match: str, out: Path) -> None:
        _a12r_patch(monkeypatch, tmp_path, tb, docs)
        with pytest.raises(SystemExit, match=match):
            B.cmd_a12_replication(out, data, plan)

    d4 = _a12r_docs()
    d4["S10"]["tables"]["Table I"]["rows"].pop(1)  # 4: S10 element N absent
    refuse(d4, "S10 Table I has 0 rows", outs[3])
    d4 = _a12r_docs()
    d4["S12"]["tables"]["Table 1"]["rows"].append(dict(d4["S12"]["tables"]["Table 1"]["rows"][1]))
    refuse(d4, "S12 Table 1 has 2 rows", outs[4])  # 4: duplicated 16O row
    d5 = _a12r_docs()
    d5["S10"]["tables"]["Table I"]["verbatim"]["effective_energy_sentence"] = "400 MeV/nucleon"
    refuse(d5, "energy sentence", outs[5])  # 5
    d5 = _a12r_docs()
    d5["S13"]["tables"]["Table 1"]["rows"][1]["sigma_err_code"] = "B"
    refuse(d5, "error code", outs[6])  # 5
    _a12r_patch(monkeypatch, tmp_path, tb)
    plan.write_text(A12R_PLAN.replace("(5) A-12 (2) replication", "(5) gone"), encoding="utf-8")
    with pytest.raises(SystemExit, match="plan marker"):  # 6
        B.cmd_a12_replication(outs[7], data, plan)
    twice = A12R_PLAN + "(2) H3-16O: NO admissible correction. again\n"
    plan.write_text(twice, encoding="utf-8")
    with pytest.raises(SystemExit, match="occurs 2 times"):
        B.cmd_a12_replication(outs[7], data, plan)
    # 7: a node on a reserved S4 row (O + H at an S4 energy) is refused
    monkeypatch.setattr(B, "S4_ENERGIES", (387.0,))
    plan.write_text(A12R_PLAN, encoding="utf-8")
    with pytest.raises(SystemExit, match="reserved"):
        B.cmd_a12_replication(outs[7], data, plan)
    assert not any(o.exists() for o in outs)


def test_a12r_cmd_record(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    tb = make_table()
    plan = _a12r_patch(monkeypatch, tmp_path, tb)
    out = tmp_path / "out"
    assert B.cmd_a12_replication(out, tmp_path / "data", plan) == 0
    rec = json.loads((out / "a12-replication.json").read_text(encoding="utf-8"))
    assert rec["replication"] is True and rec["seeds"] == [] and rec["status"] == "OK"
    assert rec["subcommand"] == "a12-replication"
    assert rec["head_sha"] == rec["code_sha"] == "c" * 40
    assert rec["not_a_clinical_claim"] is True
    assert rec["table_ids"] == {"default": "synthetic-b2"}
    assert rec["plan_sha256"] == B.sha256_bytes(A12R_PLAN.encode())
    assert rec["a12_replication_rule_text_sha256"] == B.sha256_bytes(
        b"(2) H3-16O: NO admissible correction. Replication paragraph.\n"
        b"(5) A-12 (2) replication nodes (information). Addendum paragraph.\n")  # fmt: skip
    assert rec["a11_rule_text_sha256"] == rec["rule_text_sha256"]
    assert "outcomes" not in rec and "decisions" not in rec and len(rec["nodes"]) == 5
    assert set(rec["replication_outcomes"]) == {"H3", "H4"} and "R4-S13-H" in rec["report_only"]
    assert {a["data_origin"] for a in rec["data_acquisitions"]} == {"S10", "S12", "S13"}

    def keys(x: Any) -> set[str]:
        if isinstance(x, dict):
            return set(x) | set().union(*(keys(v) for v in x.values()))
        if isinstance(x, list):
            return set().union(*(keys(v) for v in x)) if x else set()
        return set()

    assert "source" not in keys(rec)
    assert sorted(p.name for p in out.iterdir()) == ["a12-replication.json"]


def test_a12r_is_a_recognised_subcommand() -> None:
    assert "a12-replication.json" in B.RECORD_NAMES
    args = B.build_parser().parse_args(["a12-replication"])
    assert args.cmd == "a12-replication" and args.out == B.ROOT / B.B2_REL


def test_a12r_does_not_touch_existing_records(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    plan = _a12r_patch(monkeypatch, tmp_path, make_table())
    out = tmp_path / "out"
    out.mkdir()
    for n in ("a12.json", "triggers.json"):
        (out / n).write_bytes(b"{}\n")
    assert B.cmd_a12_replication(out, tmp_path / "data", plan) == 0
    for n in ("a12.json", "triggers.json"):
        assert (out / n).read_bytes() == b"{}\n"


def test_a12r_refuses_to_overwrite_an_existing_record(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """REVIEW-af558da0: computed and graded once; a second run never replaces the record."""
    plan = _a12r_patch(monkeypatch, tmp_path, make_table())
    out = tmp_path / "out"
    assert B.cmd_a12_replication(out, tmp_path / "data", plan) == 0
    first = (out / "a12-replication.json").read_bytes()
    with pytest.raises(SystemExit, match="already exists"):
        B.cmd_a12_replication(out, tmp_path / "data", plan)
    assert (out / "a12-replication.json").read_bytes() == first
    # the real records directory holds the committed record: the subcommand refuses it too
    real = tmp_path / "real"
    real.mkdir()
    (real / "a12-replication.json").write_bytes(b"{}\n")
    with pytest.raises(SystemExit, match="already exists"):
        B.cmd_a12_replication(real, tmp_path / "data", plan)
    assert (real / "a12-replication.json").read_bytes() == b"{}\n"


# --- D5 (A-11 clarification 3): ledger merge, records, triggers ---------------------------------
def test_seed_ledger_appends_d5a_to_a_committed_ledger(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _ledgers(tmp_path, monkeypatch, [], [])
    out = tmp_path / "b2"
    assert B.cmd_run("seeds", out, tmp_path) == 0
    full = json.loads((out / "seed-ledger.json").read_text(encoding="utf-8"))
    old = dict(full, entries=[dict(e) for e in full["entries"][:-3]])  # the 18-entry ledger
    old["entries"][0].update(status="consumed", run_id="d1.json")  # a consumed entry survives
    B.write_json(out / "seed-ledger.json", old)
    before = (out / "seed-ledger.json").read_bytes()
    assert B.cmd_run("seeds", out, tmp_path) == 0
    new = json.loads((out / "seed-ledger.json").read_text(encoding="utf-8"))
    assert new["entries"][:-3] == old["entries"]  # every existing entry byte-identical
    assert [e["seed"] for e in new["entries"][-3:]] == [30092503, 30092504, 30092505]
    assert all(e["status"] == "planned" for e in new["entries"][-3:])
    assert (out / "seed-ledger.json").read_bytes() != before
    assert B.cmd_run("seeds", out, tmp_path) == 0  # idempotent
    bad = dict(old, entries=[dict(old["entries"][0], purpose="x"), *old["entries"][1:]])
    B.write_json(out / "seed-ledger.json", bad)
    with pytest.raises(SystemExit) as exc:
        B.cmd_run("seeds", out, tmp_path)
    assert exc.value.code == 2


def _d5_job(case: str, arm: str, *, surv: float = 0.9, noise: float = 0.002,
            nuc_shift: float = 0.0, **kw: Any) -> dict[str, Any]:  # fmt: skip
    """A synthetic D5b job: 40 planes of 2 mm, N = 500 in 10 batches of 50; the tau arm's survival
    per plane falls to ``surv``; the nuclear arm's non-interacted crossings equal it up to
    ``nuc_shift`` (relative)."""
    rng = np.random.default_rng(3 if arm == "tau" else 4)
    nb, npl = B.D5B_BATCHES, 40
    tot = np.full((nb, npl), 50.0)
    tot[:, 0] = 0.0
    s = np.linspace(1.0, surv, npl)
    if arm == "tau":
        ex = tot * s * (1.0 + noise * rng.standard_normal((nb, npl)))
        unint = tot.copy()
    else:
        unint = tot * s * (1.0 + nuc_shift) * (1.0 + noise * rng.standard_normal((nb, npl)))
        ex = tot.copy()
    z = np.arange(100) + 0.5
    idd = np.exp(-0.5 * ((z - 60.0) / 8.0) ** 2) * (1.0 if arm == "tau" else 0.98)
    idd_b = np.tile(idd, (nb, 1)) * (1.0 + 0.001 * rng.standard_normal((nb, 1)))
    j: dict[str, Any] = {
        "schema": B.D5_SCHEMA_JOB, "subcommand": "d5b-run", "code_sha": "c" * 40,
        "src_ionmc_tree": "t" * 40, "case": case, "arm": arm, "control": B.D5B_ARMS[arm],
        "seed": B.d5b_seed(case), "n": B.D5B_N, "n_batches": nb, "table_id": B.TABLE_ID,
        "argv": B.expected_argv_d5b(case, arm, "o.json"), "wall_s": 100.0, "hist_per_s": 5.0,
        "valid": True, "d5_pitch_mm": 2.0, "d5_n_planes": npl,
        "d5": {"sp_cross_total": tot.tolist(), "sp_cross_unint": unint.tolist(),
               "sp_cross_exptau": ex.tolist()},
        "idd_batch_energy_mev": idd_b.tolist(), "r80_mm": 62.0, "sr1": {"kappa_z1": 1.0},
        "flu_fz1_mean": (np.linspace(1.0, 0.8, npl) * (0.9 if arm == "nuclear" else 1.0)).tolist(),
        "flu_fz1_std": np.full(npl, 0.01).tolist(),
    }  # fmt: skip
    return j | kw


def _d5_all(**kw: Any) -> list[dict[str, Any]]:
    return [_d5_job(c, a, **kw) for c, a in B.D5B_ORDER]


def _att(spec: list[tuple[str, str, str, float]] | None = None) -> list[dict[str, Any]]:
    """An attempt manifest from (case, arm, outcome, wall_s); default: six completed 100 s."""
    if spec is None:
        spec = [(c, a, "completed", 100.0) for c, a in B.D5B_ORDER]
    return [{"case": c, "arm": a, "host_run_id": f"RUN-{i}", "outcome": o, "wall_s": w}
            for i, (c, a, o, w) in enumerate(spec)]  # fmt: skip


def _att_of(jobs: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Completed attempts matching ``jobs`` (their own wall_s)."""
    return _att([(j["case"], j["arm"], "completed", float(j["wall_s"])) for j in jobs])


def _run(jobs: list[dict[str, Any]], attempts: Any = None, logs: Any = ()) -> dict[str, Any]:
    return B.run_d5(jobs, _att_of(jobs) if attempts is None else attempts, logs)


def _budget_jobs(**kw: Any) -> list[dict[str, Any]]:
    """He 1500 + 1000 s, C 600 + 600 s: cumulative 3700 s > 1 h before O (budget stop)."""
    walls = {("he", "tau"): 1500.0, ("he", "nuclear"): 1000.0, ("c", "tau"): 600.0,
             ("c", "nuclear"): 600.0}  # fmt: skip
    return [_d5_job(c, a, wall_s=w, **kw) for (c, a), w in walls.items()]


def test_d5_plane_selection_and_decision_matrix() -> None:
    # NOT_FIRED: survival 1 everywhere (r_k = 0), (A) agrees
    rec = _run(_d5_all(surv=1.0))
    assert [rec["outcomes"]["H5"][n]["outcome"] for n in ("He", "C", "O")] == ["NOT_FIRED"] * 3
    c = rec["per_ion"]["C"]
    assert [p["plane"] for p in c["planes"]] == [
        int(np.clip(round(f * 62.0 / 2.0 - 0.5), 0, 39)) for f in (0.25, 0.5, 0.75, 0.95)
    ]  # plane_index of the tau arm's own R80
    assert rec["status"] == "OK" and not rec["invalid_ions"]
    # FIRED: survival 0.9 at the end; r_k resolved at >= 2 planes and (A) agrees
    rec = _run(_d5_all(surv=0.5))
    assert [rec["outcomes"]["H5"][n]["outcome"] for n in ("He", "C", "O")] == ["FIRED"] * 3
    assert rec["per_ion"]["He"]["n_planes_resolved"] >= 2
    # INVALID: the nuclear arm deviates (A) -> NOT_EVALUABLE and a DEFECT STOP record
    jobs = [_d5_job(c, a, surv=0.5, nuc_shift=0.2 if (c, a) == ("c", "nuclear") else 0.0)
            for c, a in B.D5B_ORDER]  # fmt: skip
    rec = _run(jobs)
    assert rec["per_ion"]["C"]["invalid"] and rec["invalid_ions"] == ["C"]
    assert rec["status"] == "INVALID" and "(A)" in rec["invalid_reason"]
    for n in ("He", "C", "O"):  # H5 NOT_EVALUABLE for EVERY ion, with the frozen reason
        assert rec["outcomes"]["H5"][n] == {"outcome": "NOT_EVALUABLE", "reason": B.INVALID_REASON}
    # (B): the fz1 plane-fluence ratio with the delta-method SE; the proton crossing ratio is extra
    pl = _run(_d5_all())["per_ion"]["He"]["planes"][0]
    i = pl["plane"]
    off, on = float(np.linspace(1.0, 0.8, 40)[i]), 0.9 * float(np.linspace(1.0, 0.8, 40)[i])
    assert abs(pl["B_fz1_ratio_on_over_off"] - 0.9) < 1e-12
    se = np.sqrt((0.01 / off) ** 2 + (on * 0.01 / off**2) ** 2)
    assert abs(pl["B_fz1_ratio_se"] - se) < 1e-12
    assert pl["b_fragment_proton_crossings"] == 1.0 and "B_total_crossings_on_over_off" not in pl
    # NOT_EVALUABLE: a missing input (the O nuclear job)
    rec = _run(
        _d5_all(surv=0.5)[:-1],
        _att([(c, a, "completed", 100.0) for c, a in B.D5B_ORDER[:5]]
             + [("o", "nuclear", "timed_out", 1200.0)]),
    )  # fmt: skip
    assert rec["outcomes"]["H5"]["O"]["outcome"] == "NOT_EVALUABLE"
    assert "timed out" in rec["per_ion"]["O"]["reason"] and rec["status"] == "OK"
    assert rec["outcomes"]["H5"]["He"]["outcome"] == "FIRED"
    # the distal dose ratio of the synthetic curves is 0.98 and is reported (report-only)
    assert abs(_run(_d5_all())["per_ion"]["He"]["C_distal_dose_ratio_on_over_off"] - 0.98) < 0.01


def test_d5_budget_and_refusals() -> None:
    # a real budget stop: cum 3700 s > 3600 s before C nuclear is permitted -> C nuclear, O absent
    jobs3 = [_d5_job(c, a, wall_s=w) for (c, a), w in zip(
        B.D5B_ORDER, (1500.0, 1500.0, 700.0), strict=False)]  # fmt: skip
    rec = _run(jobs3)
    assert rec["budget_exceeded"] and rec["cumulative_wall_s"] == 3700.0
    assert rec["budget_cutoff_index"] == 3
    assert rec["cases_present"] == ["c", "he"] and rec["cases_missing"] == ["o"]
    assert rec["outcomes"]["H5"]["He"]["outcome"] != "NOT_EVALUABLE"
    for n in ("C", "O"):
        assert rec["outcomes"]["H5"][n]["outcome"] == "NOT_EVALUABLE"
        assert rec["outcomes"]["H5"][n]["reason"].startswith("budget exceeded")
    # C nuclear present after the cutoff: refused
    with pytest.raises(SystemExit, match="after the budget cutoff"):
        _run([*jobs3, _d5_job("c", "nuclear", wall_s=100.0)])
    # a time-out: C tau timed out (charged 1200 s), C nuclear completed, O evaluated
    jobs_t = [j for j in _d5_all() if (j["case"], j["arm"]) != ("c", "tau")]
    spec = [(c, a, "timed_out" if (c, a) == ("c", "tau") else "completed", 100.0)
            for c, a in B.D5B_ORDER]  # fmt: skip
    spec[2] = ("c", "tau", "timed_out", 1200.0)
    rec = _run(jobs_t, _att(spec))
    assert rec["cumulative_wall_s"] == 1200.0 + 500.0 and not rec["budget_exceeded"]
    assert rec["outcomes"]["H5"]["C"]["outcome"] == "NOT_EVALUABLE"
    assert rec["outcomes"]["H5"]["C"]["reason"].startswith("timed out: host_run_id RUN-2")
    assert rec["outcomes"]["H5"]["O"]["outcome"] != "NOT_EVALUABLE"
    assert rec["timed_out"] == [["c", "tau", "RUN-2"]] and rec["cases_missing"] == []
    # an orphan arm: He nuclear neither run nor timed out nor after a cutoff
    with pytest.raises(SystemExit, match="not a legitimate stop"):
        _run(_d5_all()[:1])
    # a job whose arm is missing with no attempt in the middle: attempts not a prefix
    with pytest.raises(SystemExit, match="prefix"):
        _run([_d5_all()[0], _d5_all()[2]])
    ok = _d5_all()
    with pytest.raises(SystemExit, match="prefix"):  # out-of-order attempts
        B.run_d5(ok, _att_of(ok)[::-1])
    bad_wall = _att_of(ok)
    bad_wall[1]["wall_s"] = 50.0  # the job's own wall_s (100) exceeds the host time
    with pytest.raises(SystemExit, match="wall_s exceeds"):
        B.run_d5(ok, bad_wall)
    dup = _att_of(ok)
    dup[1]["host_run_id"] = dup[0]["host_run_id"]
    with pytest.raises(SystemExit, match="host_run_id"):
        B.run_d5(ok, dup)
    with pytest.raises(SystemExit, match="differ"):  # a present input without a completed attempt
        B.run_d5(ok, _att([(c, a, "timed_out" if (c, a) == ("o", "nuclear") else "completed",
                            100.0) for c, a in B.D5B_ORDER]))  # fmt: skip
    with pytest.raises(SystemExit, match="duplicate"):
        _run([*ok, ok[0]])
    with pytest.raises(SystemExit, match="seed"):
        _run([dict(ok[0], seed=1), *ok[1:]])
    with pytest.raises(SystemExit, match="control"):
        _run([dict(ok[0], control="secondary_proton_nuclear"), *ok[1:]])
    with pytest.raises(SystemExit, match="code_sha"):
        _run([dict(ok[0], code_sha="d" * 40), *ok[1:]])
    with pytest.raises(SystemExit, match="table"):
        _run([dict(ok[0], table_id="x"), *ok[1:]])
    with pytest.raises(SystemExit, match="d5b job"):
        _run([dict(ok[0], schema="other"), *ok[1:]])
    rec = _run(ok, None, [f"/log/{i}" for i in range(6)])
    assert [h["host_run_id"] for h in rec["host_jobs"]] == [f"RUN-{i}" for i in range(6)]
    assert [h["log_dir"] for h in rec["host_jobs"]] == [f"/log/{i}" for i in range(6)]
    assert rec["host_jobs"][0]["argv"][2:5] == ["d5b-run", "--case", "he"]
    assert rec["complete"] and rec["budget_cutoff_index"] is None


def test_d5_argv_and_seeds() -> None:
    assert B.expected_argv_d5b("c", "tau", "x.json") == [
        "python", "validation/scripts/nuclear/v3009_b2.py", "d5b-run", "--case", "c", "--arm",
        "tau", "--out", "x.json"]  # fmt: skip
    assert [B.d5b_seed(c) for c in ("he", "c", "o")] == [30092510, 30092520, 30092530]
    assert B.D5B_ORDER[:3] == [("he", "tau"), ("he", "nuclear"), ("c", "tau")]
    a = B.build_parser().parse_args(["d5b-run", "--case", "o", "--arm", "nuclear", "--out", "x"])
    assert (a.case, a.arm) == ("o", "nuclear")
    assert {"d5a.json", "d5a-2.json", "d5.json"} <= set(B.RECORD_NAMES)
    c = B.build_parser().parse_args(
        ["d5b-collect", "--out", "o", "--host-run-ids", "R1,R2", "--witness-run-id", "W"]
    )
    assert "d5-archive-listing.json" not in B.RECORD_NAMES
    assert "d5-collect-run.json" in B.RECORD_NAMES
    with pytest.raises(SystemExit):  # the unauthenticated listing option is gone
        B.build_parser().parse_args(
            ["d5b-collect", "--out", "o", "--host-run-ids", "R1", "--witness-run-id", "W",
             "--archive-listing", "L.json"])  # fmt: skip
    sealed = B.build_parser().parse_args(["d5b-seal", "--collect-run-id", "C", "--out", "b2"])
    assert sealed.collect_run_id == "C" and sealed.out == Path("b2")
    assert B.expected_argv_d5b_collect(["R1", "R2"], "W") == [
        "python", "validation/scripts/nuclear/v3009_b2.py", "d5b-collect", "--host-run-ids",
        "R1,R2", "--witness-run-id", "W", "--out",
        "validation/generated/v3009/evidence/d5.json"]  # fmt: skip
    assert c.host_run_ids == "R1,R2" and not hasattr(c, "attempts") and not hasattr(c, "inputs")
    with pytest.raises(SystemExit):  # the host run ids are required
        B.build_parser().parse_args(["d5b-collect", "--out", "o"])
    with pytest.raises(SystemExit):  # the witness run id is required
        B.build_parser().parse_args(["d5b-collect", "--out", "o", "--host-run-ids", "R"])
    assert B.build_parser().parse_args(["d5b-witness"]).cmd == "d5b-witness"
    for old in ("--attempts", "--inputs"):
        with pytest.raises(SystemExit):
            B.build_parser().parse_args(
                ["d5b-collect", "--out", "o", "--host-run-ids", "R", old, "x"]
            )
    assert B.d5b_out_rel("he", "tau") == "validation/generated/v3009/evidence/d5b-he-tau.json"


def test_d5_rule_text_hash(tmp_path: Path) -> None:
    plan = tmp_path / "plan.md"
    body = (
        "(4) **D5 host protocol (F2).**\n- Option. x\n\n(5) **Records and scripts.**\n- y\n"
        "**[2026-12-20, A-11 clarification 3 (x)]** (7) D5a ...\n"
        "**[2026-12-20, A-11 clarification 4 (y)]** z\n"
        "**[2026-12-20, A-11 DEFECT STOP amendment D5a-1 (q)]** v\n"
        "- **[2026-12-20, D5a attempt 1 FAIL ... amendment D5a-1)]** status entry\n"
    )
    plan.write_text(body, encoding="utf-8")
    h = B.d5_rule_text_sha256(plan)
    assert h == B.sha256_bytes(B.d5_rule_text(body).encode())
    assert "Records and scripts" not in B.d5_rule_text(body) and "(7) D5a" in B.d5_rule_text(body)
    plan.write_text(body.replace("Option. x", "Option. z"), encoding="utf-8")
    assert B.d5_rule_text_sha256(plan) != h
    plan.write_text(body + body, encoding="utf-8")
    with pytest.raises(SystemExit, match="unique"):
        B.d5_rule_text_sha256(plan)
    plan.write_text(
        body.replace("clarification 4 (y)]** z", "clarification 4 (y)]** w"), encoding="utf-8"
    )
    assert B.d5_rule_text_sha256(plan) != B.sha256_bytes(B.d5_rule_text(body).encode())
    plan.write_text(body.split("**[2026-12-20, A-11 clarification 4")[0], encoding="utf-8")
    with pytest.raises(SystemExit, match="unique"):  # clarification 4 absent
        B.d5_rule_text_sha256(plan)
    amend = "**[2026-12-20, A-11 DEFECT STOP amendment D5a-1"
    plan.write_text(body.replace(amend, "**[x"), encoding="utf-8")
    with pytest.raises(SystemExit, match="unique"):  # the fifth marker (amendment D5a-1) absent
        B.d5_rule_text_sha256(plan)
    plan.write_text(body.replace("(q)]** v", "(q)]** w"), encoding="utf-8")
    assert B.d5_rule_text_sha256(plan) != h  # the amendment line is hashed
    plan.write_text(body.replace("status entry", "other entry"), encoding="utf-8")
    assert B.d5_rule_text_sha256(plan) == h  # the Status entry (a "- **[" line) is not hashed
    plan.write_text(body + amend + " dup**\n", encoding="utf-8")
    with pytest.raises(SystemExit, match="unique"):  # not unique at line start
        B.d5_rule_text_sha256(plan)
    plan_text = (ROOT / B.PLAN_REL).read_text(encoding="utf-8")
    real = B.d5_rule_text(plan_text)
    assert "D5a" in real and "clarification 3" in real and "clarification 4" in real
    assert "D5a-1" in real and "never by relaxation after the fact" in real
    assert not B.d5_rule_text_sha256().startswith("730b7d6c")  # attempt 1 hash: text changed


CHAIN = {"chain": [
    {"from_sha": "aaaa1111", "to_sha": "bbbb2222", "to_src_ionmc_tree": "T1"},
    {"from_sha": "bbbb2222cafe", "to_sha": "cccc3333", "to_src_ionmc_tree": "T2",
     "from_src_ionmc_tree": "T1"},
    {"from_sha": "0f733d4f", "to_sha": "688fb804", "from_src_ionmc_tree": "T0",
     "to_src_ionmc_tree": "T3"},
]}  # fmt: skip


def test_chain_path_reachability() -> None:
    p = B.chain_path(CHAIN, "aaaa1111" + "0" * 32, "T0x", "T2")
    got = [(x["from_sha"], x["to_sha"]) for x in p or []]
    assert got == [("aaaa1111", "bbbb2222"), ("bbbb2222cafe", "cccc3333")]
    p = B.chain_path(CHAIN, "deadbeef" * 5, "T0", "T3")  # reached through the tree of the records
    assert p is not None and p[0]["to_sha"] == "688fb804"
    assert B.chain_path(CHAIN, "aaaa1111", "T0x", "T9") is None
    assert B.chain_path(CHAIN, "zzzz", "Tz", "T3") is None


H5R = B.d5_rule_text_sha256()
RUN_ID = B.D5A_ATTEMPT2_RUN_ID
PTAB = "p" * 64


D5_RUN_ID = "d5-688fb804-20261221T000000Z"
_D5_ALL = {
    "attempts": _att(),
    "cumulative_wall_s": 600.0,
    "budget_cutoff_index": None,
    "timed_out": [],
    "cases_present": ["c", "he", "o"],
    "cases_missing": [],
    "ledger_consumed": [30092510, 30092520, 30092530],
    "ledger_complete": True,
}
_D5_PARTIAL = {
    "attempts": _att(
        [
            ("he", "tau", "completed", 1500.0),
            ("he", "nuclear", "completed", 1000.0),
            ("c", "tau", "completed", 600.0),
            ("c", "nuclear", "completed", 600.0),
        ]
    ),
    "cumulative_wall_s": 3700.0,
    "budget_cutoff_index": 4,
    "timed_out": [],
    "cases_present": ["c", "he"],
    "cases_missing": ["o"],
    "ledger_consumed": [30092510, 30092520],
    "ledger_complete": False,
}
_PARTIAL_PLAN = B.d5_stop_plan(_D5_PARTIAL["attempts"])
_MP: list[pytest.MonkeyPatch] = []


@pytest.fixture(autouse=True)
def _grab_monkeypatch(monkeypatch: pytest.MonkeyPatch) -> None:
    _MP[:] = [monkeypatch]
    orig = B.run_triggers

    def with_pin(*a: Any, **kw: Any) -> Any:  # the fixtures stand for the pinned attempt-2 bytes
        kw.setdefault("d5a_sha256", B.D5A_ATTEMPT2_SHA256)
        return orig(*a, **kw)

    monkeypatch.setattr(B, "run_triggers", with_pin)


def _ledger(
    run_id: str | None = RUN_ID,
    status: str = "consumed",
    d5_run_id: str | None = D5_RUN_ID,
    d5b_status: str = "consumed",
    planned_cases: tuple[int, ...] = (),
    a1_run_id: str | None = B.D5A_ATTEMPT1_RUN_ID,
) -> dict[str, Any]:
    """The COMPLETE b2 ledger: the D5a attempt-2 entries consumed under ``run_id``, the attempt-1
    entries under ``a1_run_id``, D5b under ``d5_run_id``."""
    doc = B.ledger_doc()
    for e in doc["entries"]:
        if e["purpose"] == "D5a":
            if e.get("attempt") == 2:
                e["status"], e["run_id"] = status, run_id
            else:
                e["status"], e["run_id"] = (
                    ("consumed", a1_run_id) if a1_run_id else ("planned", None)
                )
        elif e["purpose"] == "D5b":
            e["status"], e["run_id"] = d5b_status, d5_run_id
            if e["case"] in planned_cases:
                e["status"], e["run_id"] = "planned", None
    return doc


def _rt(recs: Any, chain: Any = None, **kw: Any) -> Any:
    """``run_triggers`` with ``out=`` a temporary directory that ``canonical_b2_dir()`` is patched
    to (the only place the ledger is read from); ``ledger=None`` writes no ledger file; ``out=``
    overrides the directory passed to ``run_triggers``."""
    import tempfile

    led = kw.pop("ledger", _ledger())
    out = Path(tempfile.mkdtemp(prefix="b2rec"))
    _MP[0].setattr(B, "canonical_b2_dir", lambda: out.resolve())
    if led is not None:
        (out / "seed-ledger.json").write_text(json.dumps(led), encoding="utf-8")
    kw.setdefault("plan_path", None)
    if not kw.pop("verify", False):  # the host records are exercised by the d5b_env tests
        _MP[0].setattr(B, "d5b_check_campaign", lambda d5, ledger_raw: None)
    run_out = kw.pop("out", out)
    return B.run_triggers(recs, chain, out=run_out, **kw)


_SPY0 = {"guard_planes": 0, "guard_primary_crossings": 0, "guard_primary_tau_nonzero_steps": 0,
         "guard_primary_unint_mismatch": 0, "guard_spy_malformed": 0,
         "guard_product_crossings": 0, "guard_product_tau_sum": 0.0, "events_gen1": 0,
         "event_depth_min_mm": None, "event_depth_min_gen1_mm": None}  # fmt: skip


def _arms300() -> tuple[dict[str, Any], dict[str, Any]]:
    """Stored 300 MeV arm data consistent with a passing guard (z250 = 100 mm, 2 mm planes)."""
    npl, nb = 100, 10
    tot = np.zeros((nb, npl))
    tot[:, 1:] = 100.0
    ex = tot.copy()
    ex[:, 50:] *= 0.95
    unint = ex.copy()
    unint[:, :48] = tot[:, :48]
    common = {"pitch_mm": 2.0, "n_planes": npl, "z250_mm": 100.0, "r80_mm": 100.0, "n": 20000,
              "n_batches": nb, "energy_mev": 300.0, "steps_above_250_checked": 5,
              "tau_increments_above_250": 0,
              "candidates_above_250": 0, "sp_track_above_250_mm": 100.0 * 20000,
              "total": tot.tolist(), "tau_sum": np.zeros((nb, npl)).tolist()}  # fmt: skip
    spy = {**_SPY0, "guard_planes": 45, "guard_primary_crossings": int(tot[:, :45].sum())}
    for key in ("events_gen1", "event_depth_min_gen1_mm", "event_depth_min_mm"):
        spy.pop(key)
    tau = dict(common, **spy, events_gen1=0, event_depth_min_gen1_mm=None,
               event_depth_min_mm=None, arm="tau", unint=tot.tolist(), exptau=ex.tolist(),
               sp_interactions=0, candidates_checked=0, event_energies_checked=0,
               event_energy_max_mev=None)  # fmt: skip
    nuc = dict(common, **spy, arm="nuclear", unint=unint.tolist(), exptau=tot.tolist(),
               sp_interactions=7, candidates_checked=8, event_energies_checked=7,
               event_energy_max_mev=249.0, events_gen1=3, event_depth_min_gen1_mm=95.0,
               event_depth_min_mm=95.0)  # fmt: skip
    return tau, nuc


def _d5a_frozen(**over: Any) -> dict[str, Any]:
    """The COMPLETE frozen D5a evidence record (every field ``d5a_frozen_problem`` binds)."""
    ctl = B.D5B_ARMS
    per = []
    for j, e in enumerate((100.0, 200.0, 300.0)):
        arms = {a: {"arm": a, "valid": True, "n": 20000, "n_batches": 10, "energy_mev": e,
                    "seed": 30092503 + j, "control": ctl[a], "table_id": PTAB, **_SPY0,
                    "d5_proton_table_id": PTAB, "counters": dict.fromkeys(B.D5A_COUNTERS, 0),
                    "candidates_checked": 0 if a == "tau" else 4,
                    "sp_interactions": 0 if a == "tau" else 3, "candidates_above_250": 0,
                    "steps_above_250_checked": 0, "tau_increments_above_250": 0,
                    "event_energy_max_mev": None}
                for a in ("tau", "nuclear")}  # fmt: skip
        if e > 250.0:
            t3, n3 = _arms300()
            for a, d in (("tau", t3), ("nuclear", n3)):
                arms[a].update(d)
                arms[a]["valid"] = True
        else:  # real tallies with F == E at every point (unint == exptau)
            flat = np.full((10, 100), 100.0).tolist()
            for a in arms:
                arms[a].update(pitch_mm=2.0, n_planes=100, r80_mm=100.0, total=flat,
                               unint=flat, exptau=flat)  # fmt: skip
        check = B.jcanon(B.d5a_check(arms["tau"], arms["nuclear"]))
        per.append({"energy_mev": e, "seed": 30092503 + j, "check": check, "arms": arms})
    return {
        "status": "PASS",
        "evidence": True,
        "ledger_consumed": True,
        "n": 20000,
        "n_batches": 10,
        "k": 3.0,
        "energies_mev": [100.0, 200.0, 300.0],
        "seeds": [30092503, 30092504, 30092505],
        "attempt": 2,
        "supersedes_fail_run_id": B.D5A_ATTEMPT1_RUN_ID,
        "guard_rule": B.D5A_GUARD_RULE,
        "d5a": per,
        "run_id": RUN_ID,
        "d5_proton_table_id": PTAB,
        "table_id_loaded": PTAB,
    } | over


def _d5a_fail_record() -> dict[str, Any]:
    """A fabricated attempt-1 FAIL record (the real one is pinned by its sha256)."""
    return {"run_id": B.D5A_ATTEMPT1_RUN_ID, "status": "FAIL", "evidence": True,
            "ledger_consumed": False, "seeds": B.d5a_seeds(1),
            "code_sha": B.D5A_ATTEMPT1_CODE + "0" * 32}  # fmt: skip


def _write_attempt1(directory: Path, monkeypatch: pytest.MonkeyPatch, **over: Any) -> Path:
    """Write a fabricated attempt-1 FAIL record into ``directory`` and pin its sha256."""
    directory.mkdir(parents=True, exist_ok=True)
    p = directory / "d5a.json"
    p.write_bytes(json.dumps(_d5a_fail_record() | over).encode())
    monkeypatch.setattr(B, "D5A_ATTEMPT1_SHA256", B.sha256_bytes(p.read_bytes()))
    return p


def _trigger_recs(d5_sha: str, d5_tree: str) -> dict[str, Any]:
    base = {"code_sha": "0f733d4f" + "a" * 32, "table_id": "t", "rule_text_sha256": "r",
            "status": "OK", "src_ionmc_tree": "T0"}  # fmt: skip

    def per(o: str) -> dict[str, Any]:
        return {p: {"outcome": o} for p in ("He", "C", "O")}

    return {"d1": dict(base, outcomes={"H1": per("NOT_EVALUABLE")}),
            "d2": dict(base, outcomes={"H2": per("NOT_EVALUABLE")}),
            "d3": dict(base, outcomes={"H3": per("NOT_FIRED")}, d3c={"pass": True}),
            "d3a": dict(base, d3a={"result": "AGREE", "affected_projectiles": []}),
            "d4": dict(base, outcomes={"H4": per("NOT_FIRED")}),
            "d5": dict(base, code_sha=d5_sha, src_ionmc_tree=d5_tree, d5_rule_text_sha256=H5R,
                       run_id=D5_RUN_ID, outcomes={"H5": per("FIRED")}, **_D5_ALL),
            "d5a": dict(base, code_sha=d5_sha, src_ionmc_tree=d5_tree, d5_rule_text_sha256=H5R,
                        **_d5a_frozen()),
            "d5a_fail": _d5a_fail_record()}  # fmt: skip


def test_triggers_invalid_message_on_stderr(capsys: pytest.CaptureFixture[str]) -> None:
    inv = _trigger_recs("688fb804" + "b" * 32, "T3")
    inv["d5"] = dict(inv["d5"], status="INVALID")
    with pytest.raises(SystemExit):
        _rt(inv, CHAIN)
    assert B.D5_INVALID_REFUSAL in capsys.readouterr().err


def test_triggers_consume_d5_through_the_chain() -> None:
    recs = _trigger_recs("688fb804" + "b" * 32, "T3")
    res = _rt(recs, CHAIN)
    assert res["hypothesis_status"]["H5"] == "FIRED" and res["d5_chain"]["d5"]["chain_path"] == [
        {"from_sha": "0f733d4f", "to_sha": "688fb804"}]  # fmt: skip
    assert res["d5_chain"]["d5a"]["same_code_sha"] is False
    assert "d5a" not in res["records"]
    with pytest.raises(SystemExit, match="A-7 chain"):  # not reachable / no chain given
        _rt(_trigger_recs("688fb804" + "b" * 32, "T9"), CHAIN)
    with pytest.raises(SystemExit, match="A-7 chain"):
        _rt(recs, None)
    same = _trigger_recs("0f733d4f" + "a" * 32, "T0")  # same code_sha: no chain needed
    assert _rt(same, None)["d5_chain"]["d5"] == {"same_code_sha": True}
    for k in ("table_id", "rule_text_sha256"):  # the other gates are unchanged
        bad = _trigger_recs("688fb804" + "b" * 32, "T3")
        bad["d5"] = dict(bad["d5"], **{k: "other"})
        with pytest.raises(SystemExit, match=k):
            _rt(bad, CHAIN)
    bad = _trigger_recs("688fb804" + "b" * 32, "T3")
    bad["d5a"] = dict(bad["d5a"], status="FAIL")
    with pytest.raises(SystemExit, match="d5a"):
        _rt(bad, CHAIN)
    inv = _trigger_recs("688fb804" + "b" * 32, "T3")  # D5 INVALID is a DEFECT STOP: refused
    inv["d5"] = dict(inv["d5"], status="INVALID")
    with pytest.raises(SystemExit) as exc:
        _rt(inv, CHAIN)
    assert exc.value.code == 2
    assert B.D5_INVALID_REFUSAL == (
        "DEFECT STOP: D5 INVALID (observable (A) disagreement); an amendment is required "
        "before H5 can be recorded"
    )
    nod5a = _trigger_recs("688fb804" + "b" * 32, "T3")  # d5 without a PASS d5a: refused
    del nod5a["d5a"]
    with pytest.raises(SystemExit, match="d5a"):
        _rt(nod5a, CHAIN)
    bad = _trigger_recs("688fb804" + "b" * 32, "T3")
    bad["d5"] = dict(bad["d5"], status="DEFECT_STOP")
    with pytest.raises(SystemExit, match="DEFECT"):
        _rt(bad, CHAIN)
    nod5 = _trigger_recs("x", "y")
    del nod5["d5"], nod5["d5a"]
    assert _rt(nod5, None)["hypothesis_status"]["H5"] == "PENDING_D5"


def test_triggers_require_frozen_d5a_and_rule_binding() -> None:
    d5_sha = "688fb804" + "b" * 32
    assert _rt(_trigger_recs(d5_sha, "T3"), CHAIN)["hypothesis_status"]["H5"] == "FIRED"

    def with_d5a(**over: Any) -> dict[str, Any]:
        r = _trigger_recs(d5_sha, "T3")
        r["d5a"] = dict(r["d5a"], **over)
        return r

    arms_bad = _d5a_frozen()["d5a"]
    arms_bad[1]["arms"]["nuclear"]["valid"] = False
    one_arm = _d5a_frozen()["d5a"]
    del one_arm[2]["arms"]["tau"]
    cases: dict[str, dict[str, Any]] = {
        "smoke": {"n": 1000, "evidence": False, "ledger_consumed": False},
        "evidence false": {"evidence": False},
        "not consumed": {"ledger_consumed": False},
        "subset energies": {"energies_mev": [100.0, 200.0], "seeds": [30092500, 30092501]},
        "wrong k": {"k": 4.0},
        "wrong n_batches": {"n_batches": 5},
        "wrong seeds": {"seeds": [30092500, 30092501, 30092503]},
        "invalid arm": {"d5a": arms_bad},
        "missing arm": {"d5a": one_arm},
    }
    for name, over in cases.items():
        with pytest.raises(SystemExit, match="frozen D5a evidence"):
            _rt(with_d5a(**over), CHAIN)
        assert name
    r = _trigger_recs(d5_sha, "T3")  # rule-hash binding
    r["d5"] = dict(r["d5"], d5_rule_text_sha256="x" * 64)
    with pytest.raises(SystemExit, match="differ in d5_rule_text_sha256"):
        _rt(r, CHAIN)
    r = _trigger_recs(d5_sha, "T3")
    for k in ("d5", "d5a"):  # equal between the records but not the current plan's
        r[k] = dict(r[k], d5_rule_text_sha256="y" * 64)
    with pytest.raises(SystemExit, match="current plan"):
        _rt(r, CHAIN)


def test_triggers_bind_d5a_ledger_without_d5() -> None:
    """Regression (REVIEW-c5bba3f0): a PASS d5a-2.json is bound to the canonical ledger and to
    the pinned attempt-1 record even when there is no d5.json."""
    d5_sha = "688fb804" + "b" * 32

    def recs() -> dict[str, Any]:
        r = _trigger_recs(d5_sha, "T3")
        del r["d5"]
        return r

    pend = {"d5b_status": "planned", "d5_run_id": None}
    res = _rt(recs(), CHAIN, ledger=_ledger(**pend))
    assert res["hypothesis_status"]["H5"] == "PENDING_D5"
    assert res["d5a_run_id"] == RUN_ID and res["d5a_attempt1_run_id"] == B.D5A_ATTEMPT1_RUN_ID
    assert res["ledger_sha256"]
    with pytest.raises(SystemExit, match="canonical B2 record directory"):
        _rt(recs(), CHAIN, ledger=_ledger(**pend), out=Path("/nonexistent-b2"))
    with pytest.raises(SystemExit, match="canonical ledger.*missing"):
        _rt(recs(), CHAIN, ledger=None)
    led = _ledger(**pend)
    led["entries"] = led["entries"][:3]
    with pytest.raises(SystemExit, match="invalid"):
        _rt(recs(), CHAIN, ledger=led)
    with pytest.raises(SystemExit, match="D5a ledger state"):  # attempt 1 not consumed
        _rt(recs(), CHAIN, ledger=_ledger(a1_run_id=None, **pend))
    with pytest.raises(SystemExit, match="D5a ledger state"):  # attempt-2 run_id mismatch
        _rt(recs(), CHAIN, ledger=_ledger(run_id="other", **pend))
    for bad_hash in (None, "", "y" * 64, 7):  # missing / stale / arbitrary D5a rule hash
        bad = recs()
        bad["d5a"] = dict(bad["d5a"], d5_rule_text_sha256=bad_hash)
        with pytest.raises(SystemExit, match="current plan text"):
            _rt(bad, CHAIN, ledger=_ledger(**pend))
    nohash = recs()
    del nohash["d5a"]["d5_rule_text_sha256"]
    with pytest.raises(SystemExit, match="current plan text"):
        _rt(nohash, CHAIN, ledger=_ledger(**pend))
    gone = recs()
    del gone["d5a_fail"]
    with pytest.raises(SystemExit, match="attempt-1 FAIL record"):
        _rt(gone, CHAIN, ledger=_ledger(**pend))
    alt = recs()
    alt["d5a_fail"] = dict(alt["d5a_fail"], status="PASS")
    with pytest.raises(SystemExit, match="attempt-1 FAIL record"):
        _rt(alt, CHAIN, ledger=_ledger(**pend))


def test_triggers_bind_arms_and_ledger() -> None:
    d5_sha = "688fb804" + "b" * 32

    def recs(per: Any = None, **over: Any) -> dict[str, Any]:
        r = _trigger_recs(d5_sha, "T3")
        rec = dict(r["d5a"], **over)
        if per is not None:
            rec["d5a"] = per
        r["d5a"] = rec
        return r

    assert _rt(recs(), CHAIN)["hypothesis_status"]["H5"] == "FIRED"

    def per_with(j: int, arm: str, **kw: Any) -> Any:
        per = _d5a_frozen()["d5a"]
        per[j]["arms"][arm].update(kw)
        return per

    bad_arms = {
        "copied energy": per_with(1, "tau", energy_mev=100.0),
        "wrong seed": per_with(0, "nuclear", seed=30092501),
        "wrong control": per_with(2, "tau", control="secondary_proton_nuclear"),
        "counter nonzero": per_with(0, "tau", counters=dict.fromkeys(B.D5A_COUNTERS, 1)),
        "counter missing": per_with(0, "tau", counters={}),
        "table id": per_with(1, "nuclear", table_id="z" * 64),
    }
    for name, per in bad_arms.items():
        with pytest.raises(SystemExit, match="frozen D5a evidence"):
            _rt(recs(per), CHAIN)
        assert name
    with pytest.raises(SystemExit, match="pinned attempt-2 run_id"):
        _rt(recs(run_id=""), CHAIN)
    # the ledger is the authority
    d5a_bad = [
        _ledger(status="planned", run_id=None),
        _ledger(run_id="other"),
    ]
    for led in d5a_bad:
        with pytest.raises(SystemExit, match="D5a ledger state not consumed/mismatched"):
            _rt(recs(), CHAIN, ledger=led)
    with pytest.raises(SystemExit, match="canonical ledger.*missing"):
        _rt(recs(), CHAIN, ledger=None)
    led = _ledger()
    led["entries"] = [e for e in led["entries"] if not (e["purpose"] == "D5a" and e["j"] == 2)]
    with pytest.raises(SystemExit, match="invalid"):
        _rt(recs(), CHAIN, ledger=led)
    led = _ledger()
    led["entries"][-1]["purpose"] = "D5b"
    with pytest.raises(SystemExit, match="invalid"):  # no longer the planned set
        _rt(recs(), CHAIN, ledger=led)


def test_triggers_ledger_authority() -> None:
    d5_sha = "688fb804" + "b" * 32
    recs = _trigger_recs(d5_sha, "T3")
    assert _rt(recs, CHAIN)["ledger_sha256"]
    with pytest.raises(SystemExit, match="canonical"):  # a caller-chosen directory
        _rt(recs, CHAIN, out=Path("/nonexistent-b2"))
    with pytest.raises(SystemExit, match="canonical"):
        _rt(recs, CHAIN, out=None)
    three = {"entries": _ledger()["entries"][:3]}  # only three fabricated entries
    with pytest.raises(SystemExit, match="invalid: .*header"):
        _rt(recs, CHAIN, ledger=three)
    three = dict(_ledger(), entries=_ledger()["entries"][:3])
    with pytest.raises(SystemExit, match="complete planned set"):
        _rt(recs, CHAIN, ledger=three)
    led = _ledger()
    led["entries"][0]["run_id"] = "x"  # a planned entry carrying a run_id
    with pytest.raises(SystemExit, match="planned entry"):
        _rt(recs, CHAIN, ledger=led)
    with pytest.raises(SystemExit, match="D5b ledger state"):  # D5b planned, not consumed
        _rt(recs, CHAIN, ledger=_ledger(d5_run_id=None, d5b_status="planned"))
    with pytest.raises(SystemExit, match="D5b ledger state"):  # run_id mismatch
        _rt(recs, CHAIN, ledger=_ledger(d5_run_id="d5-other"))
    bad = _trigger_recs(d5_sha, "T3")
    bad["d5"] = dict(bad["d5"], ledger_consumed=[])  # a present case not in ledger_consumed
    with pytest.raises(SystemExit, match="D5b ledger state"):
        _rt(bad, CHAIN)
    bad["d5"] = dict(bad["d5"], cases_missing=["o"])  # not a partition
    with pytest.raises(SystemExit, match="partition"):
        _rt(bad, CHAIN)
    assert B.ledger_validate(_ledger()) is None
    assert B.ledger_validate(B.ledger_doc()) is None
    assert B.ledger_validate(dict(B.ledger_doc(), base=1)) is not None
    odd = B.ledger_doc()
    odd["entries"][0]["status"] = "weird"
    assert "status" in (B.ledger_validate(odd) or "")
    odd = B.ledger_doc()
    odd["entries"][0].update(status="consumed", run_id="")
    assert "run_id" in (B.ledger_validate(odd) or "")


def test_triggers_partial_d5b_campaign() -> None:
    """A budget-stopped D5b (O has no job): He and C consumed, O planned and NOT_EVALUABLE."""
    d5_sha = "688fb804" + "b" * 32

    def recs(d5_over: dict[str, Any] | None = None, o_outcome: str = "NOT_EVALUABLE") -> Any:
        r = _trigger_recs(d5_sha, "T3")
        h5 = {p: {"outcome": "FIRED"} for p in ("He", "C")} | {
            "O": {"outcome": o_outcome, "reason": _PARTIAL_PLAN["per_ion_not_evaluable"]["O"]}
        }
        r["d5"] = dict(r["d5"], outcomes={"H5": h5}, **(_D5_PARTIAL | (d5_over or {})))
        return r

    led = _ledger(planned_cases=(3,))
    assert _rt(recs(), CHAIN, ledger=led)["hypothesis_status"]["H5"] == "FIRED"
    with pytest.raises(SystemExit, match="D5b ledger state"):  # O consumed although missing
        _rt(recs(), CHAIN, ledger=_ledger())
    with pytest.raises(SystemExit, match="reconstruction"):  # O outcome not NOT_EVALUABLE
        _rt(recs(o_outcome="NOT_FIRED"), CHAIN, ledger=led)
    with pytest.raises(SystemExit, match="D5b ledger state"):  # He present but planned
        _rt(recs(), CHAIN, ledger=_ledger(planned_cases=(1, 3)))
    with pytest.raises(SystemExit, match="D5b ledger state"):  # O seed listed but planned
        _rt(recs({"ledger_consumed": [30092510, 30092520, 30092530]}), CHAIN, ledger=led)
    r = recs()
    r["d5"]["outcomes"]["H5"]["O"]["reason"] = "missing D5b input(s)"  # not a proven stop
    with pytest.raises(SystemExit, match="reconstruction"):
        _rt(r, CHAIN, ledger=led)
    with pytest.raises(SystemExit, match="cumulative_wall_s differs"):
        _rt(recs({"cumulative_wall_s": 100.0}), CHAIN, ledger=led)
    with pytest.raises(SystemExit, match="budget_cutoff_index differs"):
        _rt(recs({"budget_cutoff_index": None}), CHAIN, ledger=led)
    with pytest.raises(SystemExit, match="cases_present differs"):
        _rt(recs({"cases_present": ["c", "o"], "cases_missing": ["he"]}), CHAIN, ledger=led)
    with pytest.raises(SystemExit, match="no \\(well-formed\\) attempts"):
        _rt(recs({"attempts": []}), CHAIN, ledger=led)
    with pytest.raises(SystemExit, match="legitimate stop"):  # C neither run nor stopped
        _rt(recs({"attempts": _D5_PARTIAL["attempts"][:2], "cumulative_wall_s": 2500.0}), CHAIN,
            ledger=led)  # fmt: skip
    # the false record of REVIEW-9e23efa4: four 100 s attempts, O absent, "budget exceeded"
    false = recs({"attempts": _att([(c, a, "completed", 100.0) for c, a in B.D5B_ORDER[:4]]),
                  "cumulative_wall_s": 400.0})  # fmt: skip
    with pytest.raises(SystemExit, match="legitimate stop"):
        _rt(false, CHAIN, ledger=led)
    r = recs()  # a present case NOT_EVALUABLE without a time-out / budget reason
    r["d5"]["outcomes"]["H5"]["C"] = {"outcome": "NOT_EVALUABLE", "reason": "missing"}
    with pytest.raises(SystemExit, match="reconstruction"):
        _rt(r, CHAIN, ledger=led)


def test_ledger_require_refuses_a_malformed_ledger(tmp_path: Path) -> None:
    (tmp_path / "seed-ledger.json").write_text(
        json.dumps({"schema": 1, "family": "b2diag", "base": 30092000,
                    "entries": B.planned_entries()[:3]}), encoding="utf-8")  # fmt: skip
    with pytest.raises(SystemExit) as exc:
        B.ledger_require(tmp_path, [30092100])
    assert exc.value.code == 2


SHA = "ab" * 20
RULE_HASH = "ef58740347a79c6d9a4049280aafe07c83bb7bcb13f368f9813c98e6cd6de230"
SC_FULL = [(c, a, "completed", 100.0) for c, a in B.D5B_ORDER]
SC_BUDGET = [("he", "tau", "completed", 1500.0), ("he", "nuclear", "completed", 1500.0),
             ("c", "tau", "completed", 700.0)]  # fmt: skip
SC_TIMEOUT = [(c, a, "completed", 100.0) for c, a in B.D5B_ORDER]
SC_TIMEOUT[2] = ("c", "tau", "timed_out", 1200.0)


def _rid(i: int, stamp: str = "20261220") -> str:
    return f"RUN-{stamp}T{i:02d}0000Z-{i:08x}"


def _iso_at(hour: int, plus_s: float = 0.0) -> str:
    t = datetime.datetime(2026, 12, 20, hour, tzinfo=datetime.UTC)
    return (t + datetime.timedelta(seconds=plus_s)).strftime("%Y-%m-%dT%H:%M:%SZ")


VOID_RID = "RUN-20261220T203000Z-0000d0c3"


class _D5bEnv:
    """Signed host-run records (with archive inventories) and published D5b job files."""

    def __init__(self, tmp: Path, mp: pytest.MonkeyPatch) -> None:
        self.attest = B.D._host_modules()[0]
        self.hrr = B.D._host_modules()[1]
        self.r2 = B.D._host_modules()[2]
        self.key, self.other = self.attest.generate_keypair(), self.attest.generate_keypair()
        trust = json.dumps(
            {"host-runner": [{"key_id": self.key.key_id, "public_key": self.key.public_key.hex()}]}
        ).encode()
        real = B.D._git_show
        mp.setattr(B.D, "_git_show", lambda rel: trust if rel == B.D.TRUST_REL else real(rel))
        mp.setattr(B.D, "ROOT", tmp)
        self.tmp = tmp
        self.hr = tmp / ".ionmc-cache" / "host-run-records"
        self.hr.mkdir(parents=True)
        self.unrelated: dict[str, str] = {}
        for k in (1, 2):  # unrelated V3-009 runs of the archive (other commands)
            rid = _rid(k, "20261219")
            self.unrelated[rid] = self._write_plain(rid, ["python", "other.py", str(k)])
        self.shas: dict[str, str] = {}
        self.last: tuple[list[str], str] = ([], "")

    def _write_plain(self, rid: str, argv: list[str]) -> str:
        raw = json.dumps({"run_id": rid, "argv": argv}).encode()
        (self.hr / f"{rid}.json").write_bytes(raw)
        return B.sha256_bytes(raw)

    def block(self, entries: dict[str, str | None]) -> dict[str, Any]:
        inc = sorted(r for r, d in entries.items() if d is None)
        return {"schema": self.hrr.ARCHIVE_INVENTORY_SCHEMA,
                "records": [[r, entries[r]] for r in sorted(entries)],
                "total_runs": len(entries), "complete_runs": len(entries) - len(inc),
                "incomplete_run_ids": inc, "digest": self.hrr.archive_digest(entries)}  # fmt: skip

    def _record(self, rid: str, argv: list[str], inv: dict[str, str | None], *, outcome: str,
                dur: float, hour: int, digest: str | None, sign: bool, signer: Any,
                over: dict[str, Any] | None,
                blk_over: dict[str, Any] | None = None) -> None:  # fmt: skip
        rec: dict[str, Any] = {
            "schema_version": 1, "run_id": rid, "task_id": "V3-009", "sha": SHA,
            "sha_after": SHA, "succeeded": outcome != "timed_out",
            "exit_code": 124 if outcome == "timed_out" else 0,
            "timed_out": outcome == "timed_out", "dirty_before": False, "dirty_after": False,
            "committed_state_unchanged": True, "output_manifest_sha256": digest,
            "input_manifest_sha256": "cd" * 32, "duration_seconds": dur,
            "started_at": _iso_at(hour),
            "finished_at": _iso_at(hour, dur), "argv": argv,
            "archive_inventory": self.block(inv) | (blk_over or {}),
        }  # fmt: skip
        rec.update(over or {})
        if sign:
            rec = self.attest.sign_record(rec, signer or self.key, "host-runner")
        raw = json.dumps(rec).encode()
        (self.hr / f"{rid}.json").write_bytes(raw)
        self.shas[rid] = B.sha256_bytes(raw)

    def build(self, spec: list[tuple[str, str, str, float]], *, sign: bool = True,
              signer: Any = None, over: dict[int, dict[str, Any]] | None = None,
              job_over: dict[int, dict[str, Any]] | None = None,
              tamper: int | None = None, skip_record: int | None = None,
              inv_over: dict[int, dict[str, str | None]] | None = None) -> list[str]:  # fmt: skip
        """One signed record per attempt, each inventory = the unrelated runs + earlier attempts."""
        over, job_over, inv_over = over or {}, job_over or {}, inv_over or {}
        rids: list[str] = []
        for i, (c, a, outcome, dur) in enumerate(spec):
            rid = _rid(i)
            digest = None
            if outcome == "completed":
                rel = B.d5b_out_rel(c, a)
                argv_j = B.expected_argv_d5b(c, a, rel)
                job = _d5_job(c, a, surv=0.5, wall_s=dur - 1.0, code_sha=SHA, argv=argv_j,
                              src_ionmc_tree="T3")  # fmt: skip
                job |= job_over.get(i, {})
                jp = self.tmp / "validation/generated" / rid / rel.removeprefix(
                    "validation/generated/")  # fmt: skip
                jp.parent.mkdir(parents=True, exist_ok=True)
                jp.write_text(json.dumps(job))
                digest, _ = self.r2.published_manifest(self.tmp, rid)
                if tamper == i:
                    jp.write_text(json.dumps(job | {"hist_per_s": 99.0}))
            inv: dict[str, str | None] = {**self.unrelated, **{r: self.shas[r] for r in rids}}
            inv |= inv_over.get(i, {})
            self._record(rid, B.expected_argv_d5b(c, a, B.d5b_out_rel(c, a)), inv, outcome=outcome,
                         dur=dur, hour=i, digest=digest, sign=sign, signer=signer,
                         over=over.get(i))  # fmt: skip
            if skip_record == i:
                (self.hr / f"{rid}.json").unlink()
            rids.append(rid)
        return rids

    def inventory(self, cid: str, mod: Any = None, *, sign: bool = True,
                  signer: Any = None) -> Path:  # fmt: skip
        """The host runner's signed pre-launch inventory file of the collection run ``cid``
        (every materialized record; ``mod`` edits the entries)."""
        files = sorted(self.hr.glob("RUN-*.json"))
        entries: dict[str, str | None] = {f.stem: B.sha256_bytes(f.read_bytes()) for f in files}
        if mod is not None:
            mod(entries)
        doc: dict[str, Any] = {"task_id": "V3-009", "run_id": cid,
                               "generated_at_utc": _iso_at(21), **self.block(entries)}  # fmt: skip
        if sign:
            doc = self.attest.sign_record(doc, signer or self.key, "host-runner")
        path = self.tmp / "inventory.json"
        path.write_text(json.dumps(doc))
        self.inv_entries = entries
        return path

    def collect_record(self, cid: str, rids: list[str], wid: str, inv_path: Path, *,
                       over: dict[str, Any] | None = None,
                       blk_over: dict[str, Any] | None = None) -> None:  # fmt: skip
        """The signed record of the collection host run (after its outputs were published)."""
        digest, _ = self.r2.published_manifest(self.tmp, cid)
        blk = {"file_sha256": B.sha256_bytes(inv_path.read_bytes())} | (blk_over or {})
        self._record(cid, B.expected_argv_d5b_collect(rids, wid), self.inv_entries,
                     outcome="completed", dur=5.0, hour=21, digest=digest, sign=True, signer=None,
                     over=over, blk_over=blk)  # fmt: skip

    def snapshot_copy(self) -> None:
        """The sandbox step before the collection: copy the published outputs byte for byte to
        the input snapshot a host job reads (``.ionmc-cache/v3009-d5b-generated``)."""
        import shutil

        if not (self.tmp / "validation/generated").is_dir():
            return
        shutil.copytree(self.tmp / "validation/generated",
                        self.tmp / B.D5B_INPUT_SNAPSHOT_REL / "validation/generated",
                        dirs_exist_ok=True)  # fmt: skip

    def void(self, rid: str = VOID_RID, *, over: dict[str, Any] | None = None,
             sign: bool = True) -> str:  # fmt: skip
        """A signed d5b-collect host run refused before it wrote anything (exit 1)."""
        inv: dict[str, str | None] = {**self.unrelated, **self.shas}
        o = {"succeeded": False, "exit_code": 1, "stderr_sha256": "ee" * 32} | (over or {})
        self._record(rid, list(COLLECT_ARGV), inv, outcome="completed", dur=2.0, hour=20,
                     digest=None, sign=sign, signer=None, over=o)  # fmt: skip
        return rid

    def extra(self, rid: str, argv: list[str]) -> None:
        """An unsigned archived record of another run (listed by the witness)."""
        self.unrelated[rid] = self._write_plain(rid, argv)

    def later(self, argv: list[str], hour: int = 22, *, stamp: str = "20261220",
              suffix: int | None = None, incomplete: list[str] | None = None,
              drop: list[str] | None = None) -> str:  # fmt: skip
        """A signed V3-009 run launched after everything now in the archive (its inventory lists
        every materialized record)."""
        rid = _rid(hour, stamp)
        if suffix is not None:
            rid = f"RUN-{stamp}T{hour:02d}0000Z-{suffix:08x}"
        inv: dict[str, str | None] = {**self.unrelated, **self.shas}
        inv |= dict.fromkeys(incomplete or [])
        for r in drop or []:
            inv.pop(r)
        self._record(rid, argv, inv, outcome="completed", dur=2.0, hour=hour, digest=None,
                     sign=True, signer=None, over=None)  # fmt: skip
        return rid

    def witness(self, rids: list[str], *, hour: int = 20, sign: bool = True, signer: Any = None,
                over: dict[str, Any] | None = None, drop: list[str] | None = None,
                incomplete: list[str] | None = None,
                argv: list[str] | None = None, stamp: str = "20261220") -> str:  # fmt: skip
        rid = _rid(hour, stamp)
        inv: dict[str, str | None] = {**self.unrelated, **{r: self.shas[r] for r in rids}}
        for r in drop or []:
            inv.pop(r)
        for r in incomplete or []:
            inv[r] = None
        self._record(rid, argv or [B.D.HOST_PYTHON, B.SELF_REL, "d5b-witness"], inv,
                     outcome="completed", dur=2.0, hour=hour, digest=None, sign=sign,
                     signer=signer, over=over)  # fmt: skip
        self.last = (rids, rid)
        return rid


@pytest.fixture
def d5b_env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> _D5bEnv:
    return _D5bEnv(tmp_path, monkeypatch)


def test_d5b_attempts_are_derived_from_signed_records(d5b_env: _D5bEnv) -> None:
    rids = d5b_env.build(SC_TIMEOUT)
    att = B.d5b_attempts_from_records(rids)
    assert [(t["case"], t["arm"], t["outcome"]) for t in att] == [
        (c, a, o) for c, a, o, _ in SC_TIMEOUT]  # fmt: skip
    assert att[2]["wall_s"] == 1200.0 and att[2]["input_sha256"] is None
    assert att[0]["input_sha256"] and len(att[0]["record_sha256"]) == 64 and att[0]["sha"] == SHA
    assert all(t["inventory_chain_ok"] is True for t in att)
    plan = B.d5_stop_plan(att)
    assert plan["timed_out"] == [["c", "tau", _rid(2)]]
    assert plan["cumulative_wall_s"] == 1200.0 + 500.0
    assert plan["per_ion_not_evaluable"]["C"].startswith(f"timed out: host_run_id {_rid(2)}")
    assert B.d5b_attempts_from_records(rids, sha=SHA) == att
    w = d5b_env.witness(rids)
    wd = B.d5b_check_witness(w, att, SHA)
    assert wd["host_run_id"] == w and wd["inventory_total_runs"] == 2 + 6


def test_d5b_records_refusals(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    def fresh() -> _D5bEnv:
        import shutil

        shutil.rmtree(tmp_path / ".ionmc-cache", ignore_errors=True)
        shutil.rmtree(tmp_path / "validation", ignore_errors=True)
        return _D5bEnv(tmp_path, monkeypatch)

    spec = SC_FULL[:3]
    cases: dict[str, tuple[dict[str, Any], str]] = {
        "unsigned": ({"sign": False}, "unverified"),
        "untrusted key": ({"signer": "other"}, "not trusted"),
        "wrong task": ({"over": {0: {"task_id": "V3-008"}}}, "mismatch"),
        "wrong sha": ({"over": {1: {"sha": "cd" * 20, "sha_after": "cd" * 20}}}, "mismatch|SHA"),
        "argv not planned": ({"over": {0: {"argv": ["python", "x.py"]}}}, "planned D5b command"),
        "failed run": ({"over": {1: {"succeeded": False, "exit_code": 1}}}, "not a frozen outcome"),
        "dirty": ({"over": {1: {"dirty_after": True}}}, "not a frozen outcome"),
        "manifest tampered": ({"tamper": 1}, "manifest|mismatch"),
        "job other sha": ({"job_over": {0: {"code_sha": "cd" * 40}}}, "differs from its host run"),
        "job wall > duration": ({"job_over": {0: {"wall_s": 500.0}}}, "exceeds the host time"),
        "duration zero": ({"over": {0: {"duration_seconds": 0.0}}}, "duration"),
        "record missing": ({"skip_record": 1}, "no host-run record"),
        "inventory misses an earlier attempt": (
            {"inv_over": {2: {_rid(0): None}}}, "does not list the earlier attempt"),
        "inventory lists a later attempt": (
            {"inv_over": {1: {_rid(2): "0" * 64}}}, "lists the later attempt"),
        "started before the previous finished": (
            {"over": {1: {"started_at": _iso_at(0, 10)}}}, "did not start after"),
    }  # fmt: skip
    for name, (kw, rx) in cases.items():
        env = fresh()
        if kw.get("signer") == "other":
            kw = dict(kw, signer=env.other)
        rids = env.build(spec, **kw)
        with pytest.raises(SystemExit, match=rx):
            B.d5b_attempts_from_records(rids)
        assert name
    env = fresh()
    rids = env.build(SC_FULL[:3])
    with pytest.raises(SystemExit, match="prefix"):  # out of order
        B.d5b_attempts_from_records([rids[1], rids[0], rids[2]])
    with pytest.raises(SystemExit, match="prefix"):  # a duplicated run id (same case / arm twice)
        B.d5b_attempts_from_records([rids[0], rids[0]])
    with pytest.raises(SystemExit, match="execution order"):
        B.d5b_attempts_from_records([])
    # reordered genuine records of the same campaign: swap attempts 0 and 1 (case / arm swap)
    swapped = fresh().build([SC_FULL[1], SC_FULL[0], SC_FULL[2]])
    with pytest.raises(SystemExit, match="prefix"):
        B.d5b_attempts_from_records(swapped)


def test_d5b_witness_refusals(d5b_env: _D5bEnv) -> None:
    env = d5b_env
    rids = env.build(SC_FULL[:3])
    att = B.d5b_attempts_from_records(rids)

    def check(rid: str) -> dict[str, Any]:
        return B.d5b_check_witness(rid, B.d5b_attempts_from_records(rids), SHA)

    assert check(env.witness(rids))["host_run_id"] == _rid(20)
    cases: dict[str, tuple[dict[str, Any], str]] = {
        "too early (lacks the last attempt)": ({"drop": [rids[-1]]}, "lacks attempt"),
        "incomplete run id": ({"incomplete": [_rid(7)]}, "incomplete run"),
        "wrong argv": ({"argv": ["python", "x.py"]}, "not the d5b-witness"),
        "unsigned": ({"sign": False}, "unverified"),
        "wrong sha": ({"over": {"sha": "cd" * 20, "sha_after": "cd" * 20}}, "mismatch"),
        "failed": ({"over": {"succeeded": False, "exit_code": 1}}, "did not succeed"),
        "before the last attempt": ({"stamp": "20261219"}, "after the last attempt"),
        "lists itself": ({"over": {}}, ""),
    }  # fmt: skip
    del cases["lists itself"]
    for name, (kw, rx) in cases.items():
        w = env.witness(rids, **kw)
        with pytest.raises(SystemExit, match=rx):
            B.d5b_check_witness(w, att, SHA)
        assert name
    # an omitted D5b attempt (a retry or a post-cutoff run) listed by the witness
    env.extra(
        _rid(15),
        env_planned_argv := B.expected_argv_d5b("c", "nuclear", B.d5b_out_rel("c", "nuclear")),
    )
    assert env_planned_argv
    with pytest.raises(SystemExit, match="omitted D5b attempt"):
        check(env.witness(rids))
    del env.unrelated[_rid(15)]
    env.extra(
        _rid(15),
        [
            B.D.HOST_PYTHON,
            B.SELF_REL,
            "d5b-run",
            "--case",
            "o",
            "--arm",
            "tau",
            "--out",
            "elsewhere.json",
        ],
    )  # another --out
    with pytest.raises(SystemExit, match="omitted D5b attempt"):
        check(env.witness(rids))
    del env.unrelated[_rid(15)]
    env.extra(_rid(16), [B.D.HOST_PYTHON, B.SELF_REL, "d5b-witness"])  # a second witness
    with pytest.raises(SystemExit, match="one witness only"):
        check(env.witness(rids))
    del env.unrelated[_rid(16)]
    w = env.witness(rids)  # a tampered materialized record of an unrelated run
    (env.hr / f"{_rid(1, '20261219')}.json").write_text('{"run_id": "x"}')
    with pytest.raises(SystemExit, match="missing or differs"):
        check(w)


def _e2e(env: _D5bEnv, tmp_path: Path, mp: pytest.MonkeyPatch, spec: Any,
         after_witness: Any = None, inv_mod: Any = None, inv_kw: dict[str, Any] | None = None,
         between: Any = None, collect_over: dict[str, Any] | None = None,
         blk_over: dict[str, Any] | None = None, seal: bool = True, copy: bool = True,
         csha: str | None = None, ancestor: bool = True, tree: str = "T3",
         **build_kw: Any) -> tuple[dict[str, Any], dict[str, Any], Path]:  # fmt: skip
    """The whole pipeline: attempts + witness, ``cmd_d5b_collect`` as a simulated HOST job (the
    signed inventory mounted through the environment, outputs under the generated dir), the
    collection run's signed record, ``d5b-seal`` into the canonical dir, then the ``triggers``
    inputs (the sealed d5.json + the d1-d4 / d5a fixtures)."""
    _ledgers(tmp_path, mp, [], [])
    led_dir = tmp_path / "b2"
    assert B.cmd_run("seeds", led_dir, tmp_path) == 0
    led = json.loads((led_dir / "seed-ledger.json").read_text(encoding="utf-8"))
    for e in led["entries"]:  # the committed ledger: D5a consumed
        if e["purpose"] == "D5a":
            e["status"] = "consumed"
            e["run_id"] = RUN_ID if e.get("attempt") == 2 else B.D5A_ATTEMPT1_RUN_ID
    B.write_json(led_dir / "seed-ledger.json", led)
    mp.setattr(B, "canonical_b2_dir", lambda: led_dir.resolve())
    mp.setattr(B, "code_identity", lambda: {"code_sha": SHA, "src_ionmc_tree": "T"})
    mp.setattr(B, "src_tree_of", lambda sha: "T3")
    mp.setattr(B, "rule_text_sha256", lambda p=None: "r")
    mp.setattr(B, "d5_rule_text_sha256", lambda p=None: H5R)
    mp.setattr(B, "scripts_tree_sha256", lambda: "s")
    rids = env.build(spec, **build_kw)
    wit = env.witness(rids)
    if after_witness is not None:
        after_witness(env)
    cid = _rid(21)
    inv_path = env.inventory(cid, inv_mod, **(inv_kw or {}))
    if copy:
        env.snapshot_copy()
    if csha is not None:  # the collection host job runs at a later commit C
        mp.setattr(B, "code_identity", lambda: {"code_sha": csha, "src_ionmc_tree": "T"})
        mp.setattr(B, "is_ancestor", lambda a, b: ancestor)
        mp.setattr(B, "src_tree_of", lambda sha: tree if sha == csha else "T3")
        collect_over = {"sha": csha, "sha_after": csha, **(collect_over or {})}
    mp.setenv(B.D5B_INVENTORY_ENV, str(inv_path))
    gen = tmp_path / "validation/generated" / cid / "v3009/evidence"
    # the runner's host job sees a fresh EMPTY generated directory: hide the originals meanwhile
    hidden = tmp_path / "generated-hidden"
    genroot = tmp_path / "validation/generated"
    if genroot.is_dir():
        genroot.rename(hidden)
    try:
        B.cmd_d5b_collect(rids, gen / "d5.json", [], wit)
    finally:
        mp.delenv(B.D5B_INVENTORY_ENV)  # seal / triggers run in the sandbox
        if hidden.is_dir():  # restore the published directories (the collect output is kept)
            import shutil

            shutil.copytree(hidden, genroot, dirs_exist_ok=True)
            shutil.rmtree(hidden)
    if between is not None:
        between(gen)
    env.collect_record(cid, rids, wit, inv_path, over=collect_over, blk_over=blk_over)
    if seal:
        assert B.cmd_d5b_seal(cid, led_dir) == 0
    part = json.loads(((led_dir if seal else gen) / "d5.json").read_text(encoding="utf-8"))
    keys = ("outcomes", "run_id", "ledger_consumed", "ledger_complete", "cases_present",
            "cases_missing", "attempts", "cumulative_wall_s", "budget_cutoff_index",
            "timed_out", "status", "per_ion", "invalid_ions", "complete", "seeds",
            "code_sha_jobs", "src_ionmc_tree_jobs", "host_jobs", "witness", "code_sha",
            "src_ionmc_tree", "collection", "collect_code_sha", "void_collections",
            "published_input_root")  # fmt: skip
    keys += ("invalid_reason",) if "invalid_reason" in part else ()
    recs = _trigger_recs("688fb804" + "b" * 32, "T3")
    recs["d5"] = dict(recs["d5"], **{k: part[k] for k in keys})
    return recs, part, led_dir


def test_d5b_collect_to_triggers_scenarios(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    recs, part, led_dir = _e2e(d5b_env, tmp_path, monkeypatch, SC_FULL)
    assert part["status"] == "OK" and part["complete"] and part["ledger_complete"] is True
    assert part["code_sha"] == SHA and part["witness"]["host_run_id"] == _rid(20)
    col = part["collection"]
    assert col["collect_run_id"] == _rid(21) and col["newest_run_id"] == _rid(20)
    assert col["inventory_total_runs"] == 2 + 6 + 1
    cr = json.loads((led_dir / "d5-collect-run.json").read_text(encoding="utf-8"))
    assert cr["collect_run_id"] == _rid(21) and cr["inventory_sha256"] == col["inventory_sha256"]
    res = B.run_triggers(recs, CHAIN, out=led_dir)
    assert res["hypothesis_status"]["H5"] in ("FIRED", "NOT_FIRED")
    assert res["d5_archive_closure"]["newest_run_id"] == _rid(21)

    def refused(r: dict[str, Any], rx: str) -> None:
        with pytest.raises(SystemExit, match=rx):
            B.run_triggers(r, CHAIN, out=led_dir)

    def with_d5(**over: Any) -> dict[str, Any]:
        return dict(recs, d5=dict(recs["d5"], **over))

    # F1: edited results are refused by the rebuild from the verified published jobs
    h5 = json.loads(json.dumps(recs["d5"]["outcomes"]))
    other = "NOT_FIRED" if h5["H5"]["He"]["outcome"] == "FIRED" else "FIRED"
    h5["H5"]["He"]["outcome"] = other
    refused(with_d5(outcomes=h5), "reconstructed from the verified host jobs: .*outcomes")
    per = json.loads(json.dumps(recs["d5"]["per_ion"]))
    per["C"]["outcome"] = "NOT_FIRED" if per["C"]["outcome"] == "FIRED" else "FIRED"
    refused(with_d5(per_ion=per), "reconstructed from the verified host jobs: .*per_ion")
    refused(with_d5(status="INVALID"), "reconstructed from the verified host jobs: .*status")
    # F3: identity
    refused(with_d5(code_sha="ee" * 20), "code_sha differs|chain")
    refused(with_d5(src_ionmc_tree="T9"), "src_ionmc_tree|A-7 chain")


RETRY_ARGV = B.expected_argv_d5b("c", "nuclear", B.d5b_out_rel("c", "nuclear"))
COLLECT_ARGV = B.expected_argv_d5b_collect(["RUN-x"], "RUN-y")


def _inv_plain(env: _D5bEnv, rid: str, argv: list[str]) -> Any:
    return lambda e: e.update({rid: env._write_plain(rid, argv)})


@pytest.mark.parametrize(
    "name,rx",
    [
        ("unsigned", "unverified"),
        ("untrusted signer", "not trusted"),
        ("incomplete entry", "incomplete run"),
        ("missing attempt", "lacks attempt"),
        ("missing witness", "lacks the witness"),
        ("witness not newest", "not the newest run"),
        ("unlisted materialized record", "is not in the snapshot"),
        ("listed record not materialized", "not materialized"),
        ("second collect run", "previous collection run exists"),
        ("d5b-run retry", "omitted D5b attempt"),
        ("second witness", "one witness only"),
    ],
)
def test_d5b_collect_snapshot_refusals(
    name: str, rx: str, d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    env = d5b_env
    ghost, old = _rid(9, "20261218"), _rid(1, "20261219")
    kw: dict[str, Any] = {"seal": False}
    if name == "unsigned":
        kw["inv_kw"] = {"sign": False}
    elif name == "untrusted signer":
        kw["inv_kw"] = {"signer": env.other}
    elif name == "incomplete entry":
        kw["inv_mod"] = lambda e: e.update({ghost: None})
    elif name == "missing attempt":
        kw["inv_mod"] = lambda e: e.pop(_rid(1))
    elif name == "missing witness":
        kw["inv_mod"] = lambda e: e.pop(_rid(20))
    elif name == "witness not newest":
        kw["after_witness"] = lambda e: e.later(["python", "unrelated.py"])
    elif name == "unlisted materialized record":
        kw["inv_mod"] = lambda e: e.pop(old)
    elif name == "listed record not materialized":
        kw["inv_mod"] = lambda e: e.update({ghost: "0" * 64})
    elif name == "second collect run":
        kw["after_witness"] = lambda e: e.extra(_rid(15, "20261218"), COLLECT_ARGV)
    elif name == "d5b-run retry":
        kw["after_witness"] = lambda e: e.extra(_rid(15, "20261218"), RETRY_ARGV)
    elif name == "second witness":
        kw["after_witness"] = lambda e: e.extra(
            _rid(15, "20261218"), [B.D.HOST_PYTHON, B.SELF_REL, "d5b-witness"]
        )
    with pytest.raises(SystemExit, match=rx):
        _e2e(env, tmp_path, monkeypatch, SC_FULL[:2], **kw)
    assert not (tmp_path / "b2" / "d5.json").exists()
    led = json.loads((tmp_path / "b2" / "seed-ledger.json").read_text(encoding="utf-8"))
    assert {e["status"] for e in led["entries"] if e["purpose"] == "D5b"} == {"planned"}


def test_d5b_host_job_reads_the_input_snapshot_not_the_generated_dir(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    assert B.d5b_published_root() == tmp_path  # sandbox: the published directories
    with pytest.raises(SystemExit, match=r"published outputs of RUN-\S+ are missing"):
        _e2e(d5b_env, tmp_path, monkeypatch, SC_FULL[:2], copy=False, seal=False)
    monkeypatch.setenv(B.D5B_INVENTORY_ENV, "x")
    assert B.d5b_published_root() == tmp_path / B.D5B_INPUT_SNAPSHOT_REL
    assert B._d5b_published(_rid(0)) == (None, {})  # only under validation/generated
    monkeypatch.delenv(B.D5B_INVENTORY_ENV)
    assert B._d5b_published(_rid(0))[0] is not None
    d5b_env.snapshot_copy()
    monkeypatch.setenv(B.D5B_INVENTORY_ENV, "x")
    assert B._d5b_published(_rid(0))[0] is not None  # the copy is verified like the original
    # copy present, runner-like empty generated dir: the attempts verify from the copy alone
    import shutil

    shutil.rmtree(tmp_path / "validation/generated")
    (tmp_path / "validation/generated").mkdir()
    assert B.d5b_attempts_from_records([_rid(0)])[0]["input_sha256"]
    # a job file deleted inside the copy is refused (manifest / missing job file)
    snap = tmp_path / B.D5B_INPUT_SNAPSHOT_REL / "validation/generated" / _rid(0)
    jf = next(f for f in snap.rglob("*") if f.is_file())
    keep = jf.read_bytes()
    jf.unlink()
    with pytest.raises(
        SystemExit, match=r"RUN-\S+ (are missing|is not verified)|job file|manifest"
    ):
        B.d5b_attempts_from_records([_rid(0)])
    jf.write_bytes(keep)
    # no copy and an empty generated dir: nothing to read
    shutil.rmtree(tmp_path / B.D5B_INPUT_SNAPSHOT_REL)
    with pytest.raises(SystemExit, match=r"published outputs of RUN-\S+ are missing"):
        B.d5b_attempts_from_records([_rid(0)])
    monkeypatch.delenv(B.D5B_INVENTORY_ENV)
    assert B._d5b_published(_rid(0)) == B._d5b_published(_rid(0))


def test_d5_rule_text_hash_is_unchanged() -> None:
    assert B.d5_rule_text_sha256() == RULE_HASH


def test_d5b_void_collection_is_accepted_and_rederived(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    env = d5b_env
    recs, part, led_dir = _e2e(env, tmp_path, monkeypatch, SC_FULL,
                               after_witness=lambda e: e.void())  # fmt: skip
    (v,) = part["void_collections"]
    assert v["host_run_id"] == VOID_RID and v["exit_code"] == 1 and v["sha"] == SHA
    assert v["record_sha256"] == env.shas[VOID_RID] and v["stderr_sha256"] == "ee" * 32
    assert v["started_at"] == _iso_at(20)
    col = part["collection"]
    assert col["newest_run_id"] == _rid(20) and col["newest_listed_run_id"] == VOID_RID
    assert part["published_input_root"] == B.D5B_INPUT_SNAPSHOT_REL
    cr = json.loads((led_dir / "d5-collect-run.json").read_text(encoding="utf-8"))
    assert cr["collect_sha"] == SHA and cr["input_manifest_sha256"] == "cd" * 32
    assert B.run_triggers(recs, CHAIN, out=led_dir)["d5_archive_closure"]["newest_run_id"] == _rid(
        21
    )

    def refused(vc: Any, rx: str = "void_collections differ") -> None:
        with pytest.raises(SystemExit, match=rx):
            B.run_triggers(dict(recs, d5=dict(recs["d5"], void_collections=vc)), CHAIN,
                           out=led_dir)  # fmt: skip

    refused([])  # a void of the archive is omitted
    refused([v, dict(v, host_run_id="RUN-20261220T203100Z-0000d0c4")])  # one that is not there
    refused([dict(v, exit_code=2)])  # an altered summary
    refused([dict(v, stderr_sha256="00" * 32)])
    # a void materialized after the collection run is an extra collection record
    env.void("RUN-20261220T220000Z-0000d0c5")
    refused([v])
    # the d5.json file itself must carry the same keys (sealed record check)
    for k in ("void_collections", "collect_code_sha", "published_input_root"):
        assert k in B.D5_SEALED_KEYS


@pytest.mark.parametrize(
    "name,rid,over,sign",
    [
        (
            "exit 0 with outputs",
            VOID_RID,
            {"succeeded": True, "exit_code": 0, "output_manifest_sha256": "0" * 64},
            True,
        ),
        (
            "exit 3 with outputs",
            VOID_RID,
            {"exit_code": 3, "output_manifest_sha256": "0" * 64},
            True,
        ),
        ("before the witness", "RUN-20261220T193000Z-0000d0c3", None, True),
        ("manifest set", VOID_RID, {"output_manifest_sha256": "0" * 64}, True),
        ("dirty tree", VOID_RID, {"dirty_after": True}, True),
        ("other sha", VOID_RID, {"sha": "cd" * 20, "sha_after": "cd" * 20}, True),
        ("timed out", VOID_RID, {"timed_out": True}, True),
        ("committed state changed", VOID_RID, {"committed_state_unchanged": False}, True),
        ("unsigned", VOID_RID, None, False),
    ],
)
def test_d5b_non_void_collection_runs_are_refused(
    name: str, rid: str, over: dict[str, Any] | None, sign: bool, d5b_env: _D5bEnv,
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:  # fmt: skip
    with pytest.raises(SystemExit, match="previous collection run exists"):
        _e2e(d5b_env, tmp_path, monkeypatch, SC_FULL[:2], seal=False,
             after_witness=lambda e: e.void(rid, over=over, sign=sign))  # fmt: skip
    assert not (tmp_path / "b2" / "d5.json").exists()
    assert name


def test_d5b_collection_sha_descendant_with_the_same_src_tree(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    csha = "cd" * 20
    recs, part, led_dir = _e2e(d5b_env, tmp_path, monkeypatch, SC_FULL, csha=csha)
    assert part["code_sha"] == SHA and part["collect_code_sha"] == csha
    cr = json.loads((led_dir / "d5-collect-run.json").read_text(encoding="utf-8"))
    assert cr["collect_sha"] == csha and cr["input_manifest_sha256"] == "cd" * 32
    assert B.run_triggers(recs, CHAIN, out=led_dir)["d5_archive_closure"]
    # not an ancestor / a different src tree: refused by triggers
    monkeypatch.setattr(B, "is_ancestor", lambda a, b: False)
    with pytest.raises(SystemExit, match="not an ancestor"):
        B.run_triggers(recs, CHAIN, out=led_dir)
    monkeypatch.setattr(B, "is_ancestor", lambda a, b: True)
    monkeypatch.setattr(B, "src_tree_of", lambda sha: "TX" if sha == csha else "T3")
    with pytest.raises(SystemExit, match="changes src/ionmc"):
        B.run_triggers(recs, CHAIN, out=led_dir)
    monkeypatch.setattr(B, "src_tree_of", lambda sha: "T3")
    bad = dict(recs["d5"], collect_code_sha=SHA)  # the record is on C, not on S
    with pytest.raises(SystemExit, match="did not succeed cleanly"):
        B.run_triggers(dict(recs, d5=bad), CHAIN, out=led_dir)
    cr_path = led_dir / "d5-collect-run.json"
    cr_path.write_text(json.dumps(dict(cr, collect_sha=SHA)))
    with pytest.raises(SystemExit, match="collect_sha"):
        B.run_triggers(recs, CHAIN, out=led_dir)
    cr_path.write_text(json.dumps(dict(cr, input_manifest_sha256="0" * 64)))
    with pytest.raises(SystemExit, match="input_manifest_sha256"):
        B.run_triggers(recs, CHAIN, out=led_dir)


@pytest.mark.parametrize(
    "kw,rx", [({"ancestor": False}, "not an ancestor"), ({"tree": "TX"}, "changes src/ionmc")]
)
def test_d5b_collection_sha_refusals_in_collect_and_seal(
    kw: dict[str, Any], rx: str, d5b_env: _D5bEnv, tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch
) -> None:  # fmt: skip
    csha = "cd" * 20
    with pytest.raises(SystemExit, match=rx):
        _e2e(d5b_env, tmp_path, monkeypatch, SC_FULL[:2], csha=csha, seal=False, **kw)
    assert not (tmp_path / "b2" / "d5.json").exists()


def test_d5b_seal_refuses_a_collection_record_on_another_sha(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    csha = "cd" * 20
    _e2e(d5b_env, tmp_path, monkeypatch, SC_FULL, csha=csha, seal=False)
    monkeypatch.setattr(B, "is_ancestor", lambda a, b: False)
    led_dir = tmp_path / "b2"
    with pytest.raises(SystemExit, match="not an ancestor"):
        B.cmd_d5b_seal(_cid(), led_dir)
    assert not (led_dir / "d5.json").exists()


def test_d5b_collect_must_run_as_a_host_job(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(B, "git_status_entries", lambda: [])
    monkeypatch.delenv(B.D5B_INVENTORY_ENV, raising=False)
    with pytest.raises(SystemExit, match="collect must run as a host job"):
        B.cmd_d5b_collect(["RUN-x"], tmp_path / "d5.json", [], "RUN-y")
    monkeypatch.setenv(B.D5B_INVENTORY_ENV, str(tmp_path / "nonexistent.json"))
    with pytest.raises(SystemExit, match="collect must run as a host job"):
        B.cmd_d5b_collect(["RUN-x"], tmp_path / "d5.json", [], "RUN-y")


def _cid() -> str:
    return _rid(21)


@pytest.mark.parametrize(
    "name,rx",
    [
        ("wrong argv", "planned collection command"),
        ("failed run", "did not succeed cleanly"),
        ("inventory sha mismatch", "inventory block differs"),
        ("inventory total mismatch", "inventory block differs"),
        ("tampered published d5", "mismatch|invalid"),
        ("tampered published ledger", "mismatch|invalid"),
        ("ledger consumed differently", "exactly the D5b entries"),
        ("d5 already present", "already exists"),
    ],
)
def test_d5b_seal_refusals(
    name: str, rx: str, d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    kw: dict[str, Any] = {"seal": False}
    if name == "wrong argv":
        kw["collect_over"] = {"argv": ["python", "x.py"]}
    elif name == "failed run":
        kw["collect_over"] = {"succeeded": False, "exit_code": 1}
    elif name == "inventory sha mismatch":
        kw["blk_over"] = {"file_sha256": "0" * 64}
    elif name == "inventory total mismatch":
        kw["blk_over"] = {"total_runs": 99}
    elif name == "ledger consumed differently":

        def mod(gen: Path) -> None:  # consumed ledger edited BEFORE the manifest is signed
            doc = json.loads((gen / "seed-ledger.json").read_text())
            for e in doc["entries"]:
                if e["purpose"] == "D5b" and e["case"] == 3:
                    e["status"], e["run_id"] = "consumed", "d5-x"
            B.write_json(gen / "seed-ledger.json", doc)

        kw["between"] = mod
    _, _, led_dir = _e2e(d5b_env, tmp_path, monkeypatch, SC_BUDGET, **kw)
    gen = tmp_path / "validation/generated" / _cid() / "v3009/evidence"
    if name == "tampered published d5":
        (gen / "d5.json").write_text("{}")
    if name == "tampered published ledger":
        (gen / "seed-ledger.json").write_text("{}")
    if name == "d5 already present":
        (led_dir / "d5.json").write_text("{}")
    with pytest.raises(SystemExit, match=rx):
        B.cmd_d5b_seal(_cid(), led_dir)
    assert not (led_dir / B.D5_COLLECT_RUN_NAME).exists()


def test_d5b_triggers_collection_refusals(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    env = d5b_env
    recs, part, led_dir = _e2e(env, tmp_path, monkeypatch, SC_BUDGET)
    cid = _cid()
    cr_path = led_dir / B.D5_COLLECT_RUN_NAME
    d5_path, led_path = led_dir / "d5.json", led_dir / "seed-ledger.json"
    assert B.run_triggers(recs, CHAIN, out=led_dir)["d5_archive_closure"]["newest_run_id"] == cid

    def refused(rx: str, r: dict[str, Any] | None = None) -> None:
        with pytest.raises(SystemExit, match=rx):
            B.run_triggers(r or recs, CHAIN, out=led_dir)

    cr, d5_raw, led_raw = cr_path.read_bytes(), d5_path.read_bytes(), led_path.read_bytes()
    crd = json.loads(cr)
    # tampered record-directory files (hash mismatch with d5-collect-run.json)
    d5_path.write_bytes(d5_raw + b" ")
    refused("differ from d5-collect-run.json")
    # ... even when d5-collect-run.json is edited to match: the signed manifest disagrees
    cr_path.write_text(json.dumps(dict(crd, d5_sha256=B.sha256_bytes(d5_raw + b" "))))
    refused("published outputs")
    d5_path.write_bytes(d5_raw)
    cr_path.write_bytes(cr)
    led_path.write_bytes(led_raw + b" ")
    refused("differ from d5-collect-run.json")
    led_path.write_bytes(led_raw)
    cr_path.write_text(json.dumps(dict(crd, record_sha256="0" * 64)))  # tampered collect-run
    refused("differs from its recorded digest")
    cr_path.write_text(json.dumps(dict(crd, published_manifest_sha256="0" * 64)))
    refused("published outputs")
    cr_path.unlink()
    refused("d5-collect-run.json is missing")
    cr_path.write_bytes(cr)
    # the d5.json collection summary must equal the signed inventory block
    col = recs["d5"]["collection"]
    for k in ("inventory_sha256", "inventory_total_runs", "inventory_digest", "collect_run_id"):
        bad = dict(
            recs["d5"],
            collection=dict(col, **{k: "x" if "sha" in k or k == "collect_run_id" else 99}),
        )
        refused("inventory block differs|collection record|no host-run record", dict(recs, d5=bad))
    # the published directory absent: the stored manifest digest must equal the signed one
    import shutil

    pub = tmp_path / "validation/generated" / cid
    shutil.move(str(pub), str(tmp_path / "pub-away"))
    assert B.run_triggers(recs, CHAIN, out=led_dir)["d5_archive_closure"]  # untouched: passes
    cr_path.write_text(json.dumps(dict(crd, published_manifest_sha256="0" * 64)))
    refused("published outputs")
    cr_path.write_bytes(cr)
    # the published directory removed: an edited record-directory file whose digest is "updated"
    # in d5-collect-run.json is refused by the recomputed manifest (also a changed ledger)
    for key, val in (("budget_s", 1.0), ("scripts_tree_sha256", "forged"),
                     ("input_sha256", {"x": "y"})):  # fmt: skip
        edited = json.loads(d5_raw)
        edited[key] = val
        raw2 = json.dumps(edited).encode()
        d5_path.write_bytes(raw2)
        cr_path.write_text(json.dumps(dict(crd, d5_sha256=B.sha256_bytes(raw2))))
        refused("published outputs")
        d5_path.write_bytes(d5_raw)
        cr_path.write_bytes(cr)
    led2 = json.loads(led_raw)
    led2["footer"] = "edited"
    raw3 = json.dumps(led2).encode()
    led_path.write_bytes(raw3)
    cr_path.write_text(json.dumps(dict(crd, ledger_sha256=B.sha256_bytes(raw3))))
    refused("published outputs")
    led_path.write_bytes(led_raw)
    cr_path.write_bytes(cr)
    assert B.run_triggers(recs, CHAIN, out=led_dir)["d5_archive_closure"]
    shutil.move(str(tmp_path / "pub-away"), str(pub))
    # the collection record missing at trigger time
    keep = (env.hr / f"{cid}.json").read_bytes()
    (env.hr / f"{cid}.json").unlink()
    refused("no host-run record for the collection run")
    (env.hr / f"{cid}.json").write_bytes(keep)
    # a later unrelated run as the current newest still passes (it lists the chain)
    late = env.later(["python", "unrelated.py"], hour=22)
    assert B.run_triggers(recs, CHAIN, out=led_dir)["d5_archive_closure"]["newest_run_id"] == late
    nolist = env.later(["python", "nl.py"], hour=23, drop=[cid])  # newest does not list the collect
    refused("does not list")
    (env.hr / f"{nolist}.json").unlink()
    del env.shas[nolist]
    # a D5b retry materialized after the collection: the current closure refuses
    env.later(RETRY_ARGV, hour=23)
    refused("omitted D5b attempt")


def test_manifest_digest_matches_published_manifest(d5b_env: _D5bEnv, tmp_path: Path) -> None:
    rid = "RUN-20261220T000000Z-0000abcd"
    top = tmp_path / "validation/generated" / rid / "v3009/evidence"
    top.mkdir(parents=True)
    (top / "d5.json").write_text('{"a": 1}')
    (top / "seed-ledger.json").write_text('{"b": 2}')
    digest, files = d5b_env.r2.published_manifest(tmp_path, rid)
    assert B.manifest_digest(files) == digest
    assert B.manifest_digest({
        B.D5_COLLECT_EVIDENCE_REL: B.sha256_bytes(b'{"a": 1}'),
        B.D5_LEDGER_EVIDENCE_REL: B.sha256_bytes(b'{"b": 2}')}) == digest  # fmt: skip


def test_d5b_unmaterialized_post_collection_retry_is_the_stated_boundary(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # A host run after the signed collection snapshot that is NOT materialized locally cannot be
    # seen: it is after the recorded evidence and can neither add to nor change it (R1).
    recs, _part, led_dir = _e2e(d5b_env, tmp_path, monkeypatch, SC_BUDGET)
    assert B.run_triggers(recs, CHAIN, out=led_dir)["hypothesis_status"]["H5"]


def test_d5b_nan_round_trip(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    assert B.jcanon({"a": float("nan"), "b": [float("inf"), np.float64(1.5)]}) == {
        "a": None, "b": [None, 1.5]}  # fmt: skip
    real = B.run_d5

    def with_nan(jobs: Any, att: Any, logs: Any = ()) -> dict[str, Any]:
        body = real(jobs, att, logs)
        body["per_ion"]["He"]["planes"][0]["B_fz1_ratio_se"] = float("nan")  # a sparse plane
        return body

    monkeypatch.setattr(B, "run_d5", with_nan)
    recs, part, led_dir = _e2e(d5b_env, tmp_path, monkeypatch, SC_FULL)
    assert part["per_ion"]["He"]["planes"][0]["B_fz1_ratio_se"] is None  # stored as null
    assert B.run_triggers(recs, CHAIN, out=led_dir)["hypothesis_status"]["H5"]
    per = json.loads(json.dumps(recs["d5"]["per_ion"]))
    per["He"]["planes"][0]["B_fz1_ratio_on_over_off"] += 0.5  # a genuine change still refuses
    with pytest.raises(SystemExit, match="reconstructed from the verified host jobs: .*per_ion"):
        B.run_triggers(dict(recs, d5=dict(recs["d5"], per_ion=per)), CHAIN, out=led_dir)


def test_d5b_invalid_result_cannot_be_edited_to_ok(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    bad = {i: {"d5": _d5_job(c, a, surv=1.0, nuc_shift=-0.3)["d5"]}
           for i, (c, a) in enumerate(B.D5B_ORDER)}  # fmt: skip
    recs, part, led_dir = _e2e(d5b_env, tmp_path, monkeypatch, SC_FULL, job_over=bad)
    assert part["status"] == "INVALID"
    d5 = dict(recs["d5"], status="OK")
    d5.pop("invalid_reason", None)
    with pytest.raises(SystemExit, match="reconstruct"):
        B.run_triggers(dict(recs, d5=d5), CHAIN, out=led_dir)
    h5 = json.loads(json.dumps(d5["outcomes"]))  # outcomes and reasons edited to look valid too
    for v in h5["H5"].values():
        v.update(outcome="FIRED", reason=None)
    with pytest.raises(SystemExit, match="reconstruct"):
        B.run_triggers(dict(recs, d5=dict(d5, outcomes=h5)), CHAIN, out=led_dir)


def test_d5b_all_timeout_campaign(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # every attempt timed out: 4 x 1200 s exceed the hour after the fourth (O never starts)
    spec = [(c, a, "timed_out", 1200.0) for c, a in B.D5B_ORDER[:4]]
    recs, part, led_dir = _e2e(d5b_env, tmp_path, monkeypatch, spec)
    assert part["status"] == "OK" and part["code_sha"] == SHA and part["src_ionmc_tree"] == "T3"
    assert part["complete"] is False and part["cases_missing"] == ["o"]
    assert sorted(part["ledger_consumed"]) == [30092510, 30092520]
    assert part["budget_cutoff_index"] == 4 and part["cumulative_wall_s"] == 4800.0
    h5 = part["outcomes"]["H5"]
    assert all(v["outcome"] == "NOT_EVALUABLE" for v in h5.values())
    assert h5["He"]["reason"].startswith("timed out") and h5["O"]["reason"].startswith("budget")
    assert part["input_sha256"] == {} and part["host_jobs"] == []
    assert B.run_triggers(recs, CHAIN, out=led_dir)["H5_detail"]["He"]["outcome"] == "NOT_EVALUABLE"
    bad = dict(recs, d5=dict(recs["d5"], code_sha="ee" * 20))  # a tampered code_sha
    with pytest.raises(SystemExit, match="code_sha differs"):
        B.run_triggers(bad, CHAIN, out=led_dir)


def test_d5b_budget_stop_end_to_end(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    seen: list[bool] = []
    out_dir = tmp_path / "validation/generated" / _rid(21) / "v3009/evidence"
    real_consume = B.ledger_consume

    def consume(*a: Any) -> None:
        seen.append((out_dir / "d5.json").exists())  # the record is written AFTER the ledger
        real_consume(*a)

    monkeypatch.setattr(B, "ledger_consume", consume)
    recs, part, led_dir = _e2e(d5b_env, tmp_path, monkeypatch, SC_BUDGET)
    assert seen == [False]
    assert part["cases_present"] == ["c", "he"] and part["cases_missing"] == ["o"]
    assert part["cumulative_wall_s"] == 3700.0 and part["budget_cutoff_index"] == 3
    assert part["ledger_complete"] is False and sorted(part["ledger_consumed"]) == [
        30092510, 30092520]  # fmt: skip
    h5 = part["outcomes"]["H5"]
    assert h5["C"]["reason"].startswith("budget exceeded") and h5["O"]["outcome"] == "NOT_EVALUABLE"
    assert h5["He"]["outcome"] != "NOT_EVALUABLE"
    led = json.loads((led_dir / "seed-ledger.json").read_text(encoding="utf-8"))
    d5b = [(e["case"], e["status"]) for e in led["entries"] if e["purpose"] == "D5b"]
    assert d5b == [(1, "consumed"), (2, "consumed"), (3, "planned")]
    assert B.run_triggers(recs, CHAIN, out=led_dir)["H5_detail"]["O"]["outcome"] == "NOT_EVALUABLE"

    def refused(r: dict[str, Any], rx: str) -> None:
        with pytest.raises(SystemExit, match=rx):
            B.run_triggers(r, CHAIN, out=led_dir)

    def with_d5(**over: Any) -> dict[str, Any]:
        return dict(recs, d5=dict(recs["d5"], **over))

    refused(with_d5(cumulative_wall_s=3000.0), "cumulative_wall_s differs")
    h5x = json.loads(json.dumps(recs["d5"]["outcomes"]))
    h5x["H5"]["O"]["reason"] = "budget exceeded: other"
    refused(with_d5(outcomes=h5x), "reconstruction")
    false = _att([(c, a, "completed", 100.0) for c, a in B.D5B_ORDER[:4]])
    refused(with_d5(attempts=false, cumulative_wall_s=400.0), "legitimate stop")
    edited = json.loads(json.dumps(recs["d5"]["attempts"]))
    edited[0]["record_sha256"] = "0" * 64
    refused(with_d5(attempts=edited), "differ from the verified host-run records")
    refused(with_d5(witness=dict(recs["d5"]["witness"], inventory_digest="0" * 64)),
            "witness differs")  # fmt: skip
    wit = recs["d5"]["witness"]["host_run_id"]
    (d5b_env.hr / f"{wit}.json").unlink()  # the witness record missing at trigger time
    refused(recs, "no host-run record for the witness")
    (d5b_env.hr / f"{_rid(2)}.json").unlink()  # an attempt record missing at trigger time
    refused(recs, "no host-run record")


def test_d5b_timeout_end_to_end(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    recs, part, led_dir = _e2e(d5b_env, tmp_path, monkeypatch, SC_TIMEOUT)
    assert part["timed_out"] == [["c", "tau", _rid(2)]] and part["ledger_complete"] is True
    assert part["outcomes"]["H5"]["C"]["reason"].startswith("timed out")
    assert part["outcomes"]["H5"]["O"]["outcome"] != "NOT_EVALUABLE"
    assert B.run_triggers(recs, CHAIN, out=led_dir)["H5_detail"]["C"]["outcome"] == "NOT_EVALUABLE"


def test_d5b_collect_ledger_rules(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    recs, part, led_dir = _e2e(d5b_env, tmp_path, monkeypatch, SC_BUDGET)
    sealed = json.loads((led_dir / "seed-ledger.json").read_text(encoding="utf-8"))
    d5b = [(e["case"], e["status"]) for e in sealed["entries"] if e["purpose"] == "D5b"]
    assert d5b == [(1, "consumed"), (2, "consumed"), (3, "planned")]  # the sealed ledger
    assert {e["run_id"] for e in sealed["entries"] if e["purpose"] == "D5b" and e["case"] < 3} == {
        part["run_id"]}  # fmt: skip
    rids, wit = d5b_env.last
    # a second collection (the sealed ledger consumed, the first collection run archived): refused
    out2 = tmp_path / "again" / "d5.json"
    with pytest.raises(SystemExit):
        B.cmd_d5b_collect(rids, out2, [], wit)
    assert not out2.exists() and not (out2.parent / "seed-ledger.json").exists()
    with pytest.raises(SystemExit) as exc:  # the committed ledger guard itself
        B.ledger_refuse_consumed(sealed, [30092510])
    assert exc.value.code == 2
    B.ledger_refuse_consumed(sealed, [30092530])  # a planned seed passes


def test_d5b_collect_refuses_a_job_from_another_tree(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    over = {i: {"src_ionmc_tree": "Tx"} for i in range(len(SC_FULL))}
    with pytest.raises(SystemExit, match="src_ionmc_tree differs"):
        _e2e(d5b_env, tmp_path, monkeypatch, SC_FULL, job_over=over, seal=False)
    assert not (tmp_path / "b2" / "d5.json").exists()


def test_cmd_d5a_consumes_the_ledger_before_writing_the_record(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _ledgers(tmp_path, monkeypatch, [], [])
    led_dir = tmp_path / "b2"
    assert B.cmd_run("seeds", led_dir, tmp_path) == 0
    _write_attempt1(led_dir, monkeypatch)
    assert B.cmd_run("seeds", led_dir, tmp_path, consume_failed_d5a=True) == 0
    order: list[str] = []
    real_consume = B.ledger_consume
    real_write = B.write_json

    def consume(*a: Any) -> None:
        order.append("ledger")
        real_consume(*a)

    def write(p: Path, o: Any) -> Path:
        order.append("record")
        return real_write(p, o)  # type: ignore[no-any-return]

    monkeypatch.setattr(B, "ledger_consume", consume)
    monkeypatch.setattr(B, "write_json", write)
    per = _d5a_frozen()["d5a"]
    for p in per:
        for arm in p["arms"].values():
            arm.update(wall_s=1.0, hist_per_s=2.0)
    monkeypatch.setattr(
        B, "d5a_all", lambda *a, **k: {"energies": per, "status": "PASS", "invalid_reasons": []}
    )
    monkeypatch.setattr(B, "code_identity", lambda: {"code_sha": "ab" * 20, "src_ionmc_tree": "T"})
    monkeypatch.setattr(B, "rule_text_sha256", lambda p=None: "r")
    monkeypatch.setattr(B, "d5_rule_text_sha256", lambda p=None: H5R)
    monkeypatch.setattr(B, "scripts_tree_sha256", lambda: "s")
    out = tmp_path / "d5a-2.json"
    assert B.cmd_d5a(out, led_dir, B.D5A_N, B.D5A_ENERGIES, B.D5A_K, 2) == 0
    assert order[:2] == ["ledger", "record"]  # the ledger is consumed first
    rec = json.loads(out.read_text(encoding="utf-8"))
    led = json.loads((led_dir / "seed-ledger.json").read_text(encoding="utf-8"))
    d5a = [e for e in led["entries"] if e["purpose"] == "D5a" and e.get("attempt") == 2]
    assert rec["ledger_consumed"] is True and rec["evidence"] is True and rec["run_id"]
    assert rec["attempt"] == 2 and rec["supersedes_fail_run_id"] == B.D5A_ATTEMPT1_RUN_ID
    assert rec["guard_rule"] == B.D5A_GUARD_RULE and rec["seeds"] == B.d5a_seeds(2)
    assert [e["status"] for e in d5a] == ["consumed"] * 3
    assert {e["run_id"] for e in d5a} == {rec["run_id"]}
    a1 = [e for e in led["entries"] if e["purpose"] == "D5a" and "attempt" not in e]
    assert {e["run_id"] for e in a1} == {B.D5A_ATTEMPT1_RUN_ID}
    # a smoke run neither consumes the ledger nor claims evidence
    out2 = tmp_path / "smoke.json"
    assert B.cmd_d5a(out2, led_dir, 1000, (100.0,), 4.0) == 0
    assert json.loads(out2.read_text(encoding="utf-8"))["seeds"] == [30092503]
    s = json.loads(out2.read_text(encoding="utf-8"))
    assert s["ledger_consumed"] is False and s["evidence"] is False


def test_fixture_guard_is_real_and_complete() -> None:
    rec = _d5a_frozen()
    g = rec["d5a"][2]["check"]["guard"]
    assert g["pass"] is True and g["plane_margin_of_z250"] == 0.90
    assert B.d5a_frozen_problem(rec) is None


def test_frozen_d5a_requires_arm_label_diagnostics_and_guard() -> None:
    def mutate(j: int, which: str, **kw: Any) -> dict[str, Any]:
        rec = _d5a_frozen()
        rec["d5a"][j]["arms"][which].update(kw)
        return rec

    def drop(j: int, arm: str, key: str) -> dict[str, Any]:
        rec = _d5a_frozen()
        del rec["d5a"][j]["arms"][arm][key]
        return rec

    bad = {
        "arm label missing": drop(0, "tau", "arm"),
        "arm label swapped": mutate(0, "tau", arm="nuclear"),
        "candidates_checked missing": drop(1, "nuclear", "candidates_checked"),
        "steps missing": drop(1, "tau", "steps_above_250_checked"),
        "candidates above 250": mutate(2, "nuclear", candidates_above_250=1),
        "tau increments": mutate(0, "nuclear", tau_increments_above_250=2),
        "event above 250": mutate(2, "nuclear", event_energy_max_mev=251.0),
        "no step checked at 300": mutate(2, "tau", steps_above_250_checked=0),
    }
    for name, rec in bad.items():
        assert B.d5a_frozen_problem(rec) is not None, name
    rec = _d5a_frozen()  # guard block missing / not pass / other margin
    del rec["d5a"][2]["check"]["guard"]
    assert "guard block" in (B.d5a_frozen_problem(rec) or "")
    rec = _d5a_frozen()
    rec["d5a"][2]["check"]["guard"]["plane_margin_of_z250"] = 0.95
    assert "guard block" in (B.d5a_frozen_problem(rec) or "")
    # stored guard says pass but the stored arm data does not (tau accumulated on a guarded plane)
    rec = _d5a_frozen()
    ts = np.asarray(rec["d5a"][2]["arms"]["tau"]["tau_sum"])
    ts[:, 10] = 1.0
    rec["d5a"][2]["arms"]["tau"]["tau_sum"] = ts.tolist()
    assert "recomputed" in (B.d5a_frozen_problem(rec) or "")
    rec = _d5a_frozen()  # guard cannot be recomputed (arrays removed)
    del rec["d5a"][2]["arms"]["nuclear"]["total"]
    assert "cannot be recomputed" in (B.d5a_frozen_problem(rec) or "")


def test_triggers_read_only_the_canonical_ledger(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    d5_sha = "688fb804" + "b" * 32
    recs = _trigger_recs(d5_sha, "T3")
    other = tmp_path / "elsewhere"
    other.mkdir()
    (other / "seed-ledger.json").write_text(json.dumps(_ledger()), encoding="utf-8")
    canon = tmp_path / "b2"
    canon.mkdir()  # the canonical record directory has NO ledger; a good one lies outside it
    monkeypatch.setattr(B, "canonical_b2_dir", lambda: canon.resolve())
    monkeypatch.setattr(B, "d5b_check_campaign", lambda d5, ledger_raw: None)
    with pytest.raises(SystemExit, match="canonical"):
        B.run_triggers(recs, CHAIN, out=other)
    with pytest.raises(SystemExit, match="canonical"):
        B.run_triggers(recs, CHAIN, out=None)
    with pytest.raises(SystemExit, match="missing"):
        B.run_triggers(recs, CHAIN, out=canon)
    with pytest.raises(TypeError):  # no ledger keyword and no --ledger CLI option
        B.run_triggers(recs, CHAIN, ledger=_ledger())
    with pytest.raises(SystemExit):
        B.build_parser().parse_args(["triggers", "--ledger", str(other / "seed-ledger.json")])
    (canon / "seed-ledger.json").write_text(json.dumps(_ledger()), encoding="utf-8")
    res = B.run_triggers(recs, CHAIN, out=canon)
    assert res["ledger_sha256"] == B.sha256_bytes((canon / "seed-ledger.json").read_bytes())
    assert res["ledger_path"].endswith("seed-ledger.json")


# --- A-11 DEFECT STOP amendment D5a-1: attempt 1 consumed, attempt 2 ---------------------------
def _seeded(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    _ledgers(tmp_path, monkeypatch, [], [])
    led_dir = tmp_path / "b2"
    assert B.cmd_run("seeds", led_dir, tmp_path) == 0
    return led_dir


def _attempt1_consumed(led_dir: Path) -> list[dict[str, Any]]:
    doc = json.loads((led_dir / "seed-ledger.json").read_text(encoding="utf-8"))
    return [e for e in doc["entries"] if e["seed"] in B.d5a_seeds(1)]


def test_planned_entries_attempt_two_tail_and_seed_helpers() -> None:
    pe = B.planned_entries()
    assert len(pe) == 21 and [e["seed"] for e in pe[-3:]] == [30092503, 30092504, 30092505]
    assert [("attempt" in e) for e in pe] == [False] * 18 + [True] * 3
    assert B.d5a_seeds(1) == [30092500, 30092501, 30092502]
    assert B.d5a_seeds(2) == [30092503, 30092504, 30092505]
    assert B.D5A_RECORD == {1: "d5a.json", 2: "d5a-2.json"}
    assert len({e["seed"] for e in pe}) == 21  # no collision among the planned seeds
    assert B.ledger_validate(B.ledger_doc()) is None
    old = B.ledger_doc()  # the committed 18-entry ledger lacks the tail: invalid until `seeds`
    old["entries"] = old["entries"][:18]
    assert "complete planned set" in (B.ledger_validate(old) or "")


def test_consume_failed_d5a_happy_path_and_refusals(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    led_dir = _seeded(tmp_path, monkeypatch)
    with pytest.raises(SystemExit) as exc:  # no attempt-1 record in the directory
        B.cmd_run("seeds", led_dir, tmp_path, consume_failed_d5a=True)
    assert exc.value.code == 2
    p = _write_attempt1(led_dir, monkeypatch)
    monkeypatch.setattr(B, "D5A_ATTEMPT1_SHA256", "0" * 64)  # a different record than the pinned
    with pytest.raises(SystemExit) as exc:
        B.cmd_run("seeds", led_dir, tmp_path, consume_failed_d5a=True)
    assert exc.value.code == 2 and all(
        e["status"] == "planned" for e in _attempt1_consumed(led_dir)
    )
    for over in ({"status": "PASS"}, {"evidence": False}, {"ledger_consumed": True},
                 {"run_id": "d5a-other"}, {"seeds": B.d5a_seeds(2)},
                 {"code_sha": "deadbeef" * 5}):  # fmt: skip
        _write_attempt1(led_dir, monkeypatch, **over)
        with pytest.raises(SystemExit) as exc:
            B.cmd_run("seeds", led_dir, tmp_path, consume_failed_d5a=True)
        assert exc.value.code == 2, over
    assert all(e["status"] == "planned" for e in _attempt1_consumed(led_dir))
    _write_attempt1(led_dir, monkeypatch)
    before = (led_dir / "seed-ledger.json").read_bytes()
    assert B.cmd_run("seeds", led_dir, tmp_path, consume_failed_d5a=True) == 0
    ents = _attempt1_consumed(led_dir)
    assert [e["status"] for e in ents] == ["consumed"] * 3
    assert {e["run_id"] for e in ents} == {B.D5A_ATTEMPT1_RUN_ID}
    after = json.loads((led_dir / "seed-ledger.json").read_text(encoding="utf-8"))
    assert [e for e in after["entries"] if e["seed"] not in B.d5a_seeds(1)] == [
        e for e in json.loads(before)["entries"] if e["seed"] not in B.d5a_seeds(1)
    ]
    with pytest.raises(SystemExit) as exc:  # a second consumption is refused (never rebound)
        B.cmd_run("seeds", led_dir, tmp_path, consume_failed_d5a=True)
    assert exc.value.code == 2 and p.is_file()
    assert B.cmd_run("seeds", led_dir, tmp_path) == 0  # `seeds` keeps the statuses
    assert [e["status"] for e in _attempt1_consumed(led_dir)] == ["consumed"] * 3


def test_consume_failed_d5a_refuses_the_committed_18_entry_ledger(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    led_dir = _seeded(tmp_path, monkeypatch)
    doc = json.loads((led_dir / "seed-ledger.json").read_text(encoding="utf-8"))
    doc["entries"] = doc["entries"][:18]
    B.write_json(led_dir / "seed-ledger.json", doc)
    _write_attempt1(led_dir, monkeypatch)
    with pytest.raises(SystemExit) as exc:  # the missing tail: run `seeds` first
        B.cmd_run("seeds", led_dir, tmp_path, consume_failed_d5a=True)
    assert exc.value.code == 2
    assert B.cmd_run("seeds", led_dir, tmp_path) == 0  # appends the attempt-2 tail
    assert B.cmd_run("seeds", led_dir, tmp_path, consume_failed_d5a=True) == 0


def _fake_all(monkeypatch: pytest.MonkeyPatch, status: str) -> None:
    per = _d5a_frozen()["d5a"]
    for p in per:
        for arm in p["arms"].values():
            arm.update(wall_s=1.0, hist_per_s=2.0)
    monkeypatch.setattr(
        B, "d5a_all", lambda *a, **k: {"energies": per, "status": status, "invalid_reasons": []}
    )
    monkeypatch.setattr(B, "code_identity", lambda: {"code_sha": "ab" * 20, "src_ionmc_tree": "T"})
    monkeypatch.setattr(B, "rule_text_sha256", lambda p=None: "r")
    monkeypatch.setattr(B, "d5_rule_text_sha256", lambda p=None: H5R)
    monkeypatch.setattr(B, "scripts_tree_sha256", lambda: "s")


def test_cmd_d5a_attempt_two_preconditions(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    led_dir = _seeded(tmp_path, monkeypatch)
    _fake_all(monkeypatch, "PASS")
    out = tmp_path / "d5a-2.json"
    args = (led_dir, B.D5A_N, B.D5A_ENERGIES, B.D5A_K)
    for attempt in (None, 1, 3):  # a full run needs --attempt 2; attempt 1 is final
        with pytest.raises(SystemExit) as exc:
            B.cmd_d5a(out, *args, attempt)
        assert exc.value.code == 2 and not out.exists()
    with pytest.raises(SystemExit) as exc:  # the attempt-1 record is missing
        B.cmd_d5a(out, *args, 2)
    assert exc.value.code == 2 and not out.exists()
    _write_attempt1(led_dir, monkeypatch)
    with pytest.raises(SystemExit) as exc:  # attempt-1 seeds not yet consumed
        B.cmd_d5a(out, *args, 2)
    assert exc.value.code == 2 and not out.exists()
    assert B.cmd_run("seeds", led_dir, tmp_path, consume_failed_d5a=True) == 0
    for bad in (tmp_path / "d5a.json", tmp_path / "x.json"):  # wrong record name
        with pytest.raises(SystemExit) as exc:
            B.cmd_d5a(bad, *args, 2)
        assert exc.value.code == 2 and not bad.exists()
    out.write_text("{}", encoding="utf-8")  # an existing record is never overwritten
    with pytest.raises(SystemExit):
        B.cmd_d5a(out, *args, 2)
    assert out.read_text(encoding="utf-8") == "{}"
    out.unlink()
    monkeypatch.setattr(B, "D5A_ATTEMPT1_SHA256", "1" * 64)  # the pinned record changed
    with pytest.raises(SystemExit):
        B.cmd_d5a(out, *args, 2)
    monkeypatch.setattr(
        B, "D5A_ATTEMPT1_SHA256", B.sha256_bytes((led_dir / "d5a.json").read_bytes())
    )
    assert B.cmd_d5a(out, *args, 2) == 0


def test_a_full_run_that_fails_consumes_its_seeds_and_a_rerun_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Regression (REVIEW-9498baf0): a FAIL full run consumes its seeds under its run_id, and a
    second full run (attempt-2 seeds) as well as any attempt-1 reuse after the FAIL is refused."""
    led_dir = _seeded(tmp_path, monkeypatch)
    _write_attempt1(led_dir, monkeypatch)
    assert B.cmd_run("seeds", led_dir, tmp_path, consume_failed_d5a=True) == 0
    _fake_all(monkeypatch, "FAIL")
    out = tmp_path / "d5a-2.json"
    args = (led_dir, B.D5A_N, B.D5A_ENERGIES, B.D5A_K)
    assert B.cmd_d5a(out, *args, 2) == 3  # FAIL: DEFECT STOP
    rec = json.loads(out.read_text(encoding="utf-8"))
    assert rec["status"] == "FAIL" and rec["ledger_consumed"] is True and rec["evidence"] is True
    led = json.loads((led_dir / "seed-ledger.json").read_text(encoding="utf-8"))
    mine = [e for e in led["entries"] if e["seed"] in B.d5a_seeds(2)]
    assert [e["status"] for e in mine] == ["consumed"] * 3
    assert {e["run_id"] for e in mine} == {rec["run_id"]}
    assert B.d5a_frozen_problem(rec) == "status is not PASS"  # never accepted as evidence
    out.unlink()
    with pytest.raises(SystemExit) as exc:  # a second full run reuses consumed attempt-2 seeds
        B.cmd_d5a(out, *args, 2)
    assert exc.value.code == 2 and not out.exists()
    with pytest.raises(SystemExit) as exc:  # attempt-1 seeds after the FAIL: refused
        B.cmd_d5a(out, *args, 1)
    assert exc.value.code == 2
    with pytest.raises(SystemExit) as exc:
        B.ledger_refuse_consumed(led, B.d5a_seeds(1))
    assert exc.value.code == 2


def test_a_full_run_that_aborts_keeps_its_seeds_reserved(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Regression (REVIEW-c5bba3f0): the seeds are reserved under the run_id BEFORE the first
    history is transported, so a run that raises leaves them consumed and no record."""
    led_dir = _seeded(tmp_path, monkeypatch)
    _write_attempt1(led_dir, monkeypatch)
    assert B.cmd_run("seeds", led_dir, tmp_path, consume_failed_d5a=True) == 0
    _fake_all(monkeypatch, "PASS")

    def boom(*a: Any, **k: Any) -> Any:
        raise SystemExit("DEFECT STOP: injection invariant")

    monkeypatch.setattr(B, "d5a_all", boom)
    out = tmp_path / "d5a-2.json"
    args = (led_dir, B.D5A_N, B.D5A_ENERGIES, B.D5A_K)
    with pytest.raises(SystemExit, match="injection invariant"):
        B.cmd_d5a(out, *args, 2)
    assert not out.exists()
    led = json.loads((led_dir / "seed-ledger.json").read_text(encoding="utf-8"))
    mine = [e for e in led["entries"] if e["seed"] in B.d5a_seeds(2)]
    assert [e["status"] for e in mine] == ["consumed"] * 3
    run_ids = {e["run_id"] for e in mine}
    assert len(run_ids) == 1 and next(iter(run_ids)).startswith("d5a-" + "ab" * 4 + "-")
    _fake_all(monkeypatch, "PASS")  # a runner that would now succeed: still refused
    with pytest.raises(SystemExit) as exc:
        B.cmd_d5a(out, *args, 2)
    assert exc.value.code == 2 and not out.exists()


def test_a_full_run_record_carries_the_reserved_run_id(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    for status in ("PASS", "FAIL"):
        sub = tmp_path / status
        sub.mkdir()
        led_dir = _seeded(sub, monkeypatch)
        _write_attempt1(led_dir, monkeypatch)
        assert B.cmd_run("seeds", led_dir, sub, consume_failed_d5a=True) == 0
        _fake_all(monkeypatch, status)
        seen: list[Any] = []
        real = B.d5a_all

        def spy(*a: Any, _real: Any = real, _led: Path = led_dir, _s: Any = seen, **k: Any) -> Any:
            doc = json.loads((_led / "seed-ledger.json").read_text(encoding="utf-8"))
            mine = [e["status"] for e in doc["entries"] if e["seed"] in B.d5a_seeds(2)]
            _s.append(mine)
            return _real(*a, **k)

        monkeypatch.setattr(B, "d5a_all", spy)
        out = sub / "d5a-2.json"
        B.cmd_d5a(out, led_dir, B.D5A_N, B.D5A_ENERGIES, B.D5A_K, 2)
        assert seen == [["consumed"] * 3]  # reserved before the transport started
        rec = json.loads(out.read_text(encoding="utf-8"))
        led = json.loads((led_dir / "seed-ledger.json").read_text(encoding="utf-8"))
        mine = [e for e in led["entries"] if e["seed"] in B.d5a_seeds(2)]
        assert rec["ledger_consumed"] is True and rec["status"] == status
        assert {e["run_id"] for e in mine} == {rec["run_id"]}


def test_frozen_d5a_refuses_the_attempt_one_fail_record_and_wrong_attempt() -> None:
    assert B.d5a_frozen_problem(_d5a_frozen()) is None
    fail1 = _d5a_fail_record() | {"seeds": B.d5a_seeds(1)}  # the attempt-1 FAIL record shape
    assert B.d5a_frozen_problem(fail1) is not None
    for over in ({"attempt": 1}, {"attempt": None}, {"supersedes_fail_run_id": "x"},
                 {"guard_rule": "A-11 clarification 4"}, {"seeds": B.d5a_seeds(1)},
                 {"status": "FAIL"}):  # fmt: skip
        assert B.d5a_frozen_problem(_d5a_frozen(**over)) is not None, over
    rec = _d5a_frozen()
    del rec["attempt"]
    assert "attempt" in (B.d5a_frozen_problem(rec) or "")
    rec = _d5a_frozen()
    rec["d5a"][2]["arms"]["nuclear"].pop("guard_primary_crossings")  # a missing spy field
    assert B.d5a_frozen_problem(rec) is not None
    rec = _d5a_frozen()
    rec["d5a"][2]["arms"]["nuclear"]["guard_primary_tau_nonzero_steps"] = 1
    assert "recomputed" in (B.d5a_frozen_problem(rec) or "")
    rec = _d5a_frozen()
    rec["d5a"][0]["arms"]["tau"]["guard_spy_malformed"] = 1
    assert "spy field" in (B.d5a_frozen_problem(rec) or "")
    rec = _d5a_frozen()
    rec["d5a"][1]["seed"] = 30092500  # attempt-1 seed in the energy mapping
    assert "mapping" in (B.d5a_frozen_problem(rec) or "")


def test_triggers_bind_the_pinned_attempt_one_record_and_both_ledger_bindings() -> None:
    d5_sha = "688fb804" + "b" * 32
    res = _rt(_trigger_recs(d5_sha, "T3"), CHAIN)
    assert res["d5a_run_id"] == RUN_ID and res["d5a_attempt1_run_id"] == B.D5A_ATTEMPT1_RUN_ID
    missing = _trigger_recs(d5_sha, "T3")
    del missing["d5a_fail"]
    with pytest.raises(SystemExit, match="pinned attempt-1 FAIL record"):
        _rt(missing, CHAIN)
    for over in ({"run_id": "d5a-other"}, {"status": "PASS"}, {"evidence": False},
                 {"seeds": B.d5a_seeds(2)}):  # fmt: skip
        bad = _trigger_recs(d5_sha, "T3")
        bad["d5a_fail"] = dict(bad["d5a_fail"], **over)
        with pytest.raises(SystemExit, match="pinned attempt-1 FAIL record"):
            _rt(bad, CHAIN)
    recs = _trigger_recs(d5_sha, "T3")
    for led in (_ledger(a1_run_id=None), _ledger(a1_run_id="d5a-other")):  # attempt-1 binding
        with pytest.raises(SystemExit, match="attempt 1"):
            _rt(recs, CHAIN, ledger=led)
    with pytest.raises(SystemExit, match="attempt 2"):  # attempt-2 binding
        _rt(recs, CHAIN, ledger=_ledger(run_id="d5a-other"))
    only_fail = _trigger_recs(d5_sha, "T3")  # the FAIL record alone is never D5a evidence
    only_fail["d5a"] = dict(only_fail["d5a_fail"])
    with pytest.raises(SystemExit, match="d5a-2"):
        _rt(only_fail, CHAIN)
    nod5 = _trigger_recs("x", "y")  # no d5 / d5a-2: the pinned FAIL record alone is accepted
    del nod5["d5"], nod5["d5a"]
    assert _rt(nod5, None)["hypothesis_status"]["H5"] == "PENDING_D5"


def test_attempt_one_pin_matches_the_committed_record() -> None:
    p = ROOT / B.B2_REL / "d5a.json"
    if not p.is_file():
        pytest.skip("b2/d5a.json not in this tree")
    assert B.sha256_bytes(p.read_bytes()) == B.D5A_ATTEMPT1_SHA256
    assert B.d5a_attempt1_problem(p.read_bytes()) is None
    assert B.build_parser().parse_args(["d5a", "--out", "x", "--attempt", "2"]).attempt == 2
    assert B.build_parser().parse_args(["seeds", "--consume-failed-d5a"]).consume_failed_d5a


def test_frozen_d5a_recomputes_the_statistic_from_the_stored_tallies() -> None:
    rec = _d5a_frozen()
    rec["d5a"][0]["check"]["points"][0]["F"] += 1.0  # stored point altered, pass flags intact
    assert "differs from the recomputation" in (B.d5a_frozen_problem(rec) or "")
    rec = _d5a_frozen()
    rec["d5a"][1]["check"]["points"][0]["diff"] = 50.0
    assert "differs from the recomputation" in (B.d5a_frozen_problem(rec) or "")
    rec = _d5a_frozen()
    del rec["d5a"][0]["check"]["points"]
    assert "no / wrong point results" in (B.d5a_frozen_problem(rec) or "")
    rec = _d5a_frozen()
    del rec["d5a"][0]["arms"]["nuclear"]["unint"]
    assert "cannot be recomputed" in (B.d5a_frozen_problem(rec) or "")
    rec = _d5a_frozen()  # a tally altered so the recomputation FAILS, stored check still pass
    nuc = rec["d5a"][1]["arms"]["nuclear"]
    nuc["unint"] = (np.asarray(nuc["unint"]) * 0.5).tolist()
    assert "recomputed from the stored arms is not pass" in (B.d5a_frozen_problem(rec) or "")
    rec = _d5a_frozen()  # a bare pass flag without the arrays / points is refused
    rec["d5a"][0]["check"] = {"pass": True}
    assert B.d5a_frozen_problem(rec) is not None


def test_attempt_two_pin_matches_the_committed_record() -> None:
    p = ROOT / B.B2_REL / "d5a-2.json"
    if not p.is_file():
        pytest.skip("committed d5a-2.json absent")
    raw = p.read_bytes()
    assert B.sha256_bytes(raw) == B.D5A_ATTEMPT2_SHA256
    assert B.d5a_attempt2_problem(raw) is None
    rec = json.loads(raw)
    assert B.d5a_frozen_problem(rec) is None
    rec["d5a"][0]["check"]["points"][0]["F"] += 1.0
    assert B.d5a_frozen_problem(rec) is not None
    assert "sha256" in (B.d5a_attempt2_problem(raw + b" ") or "")
    bad = json.loads(raw)
    bad["status"] = "FAIL"
    assert B.d5a_attempt2_problem(json.dumps(bad).encode()) is not None


def test_triggers_refuse_an_unpinned_attempt_two_record(tmp_path: Path) -> None:
    _MP[0].setattr(B, "git_status_entries", lambda: [])  # the tree state is not under test
    recs = _trigger_recs("688fb804" + "b" * 32, "T3")
    assert _rt(recs, CHAIN)["d5a_sha256"] == B.D5A_ATTEMPT2_SHA256
    with pytest.raises(SystemExit, match="pinned attempt-2 record"):
        _rt(recs, CHAIN, d5a_sha256="0" * 64)
    with pytest.raises(SystemExit, match="pinned attempt-2 record"):
        _rt(recs, CHAIN, d5a_sha256=None)
    bad = dict(recs, d5a=dict(recs["d5a"], run_id="d5a-other"))
    with pytest.raises(SystemExit, match="pinned attempt-2 run_id"):
        _rt(bad, CHAIN)
    (tmp_path / "d5a-2.json").write_bytes(json.dumps(recs["d5a"]).encode())  # bytes are not the pin
    with pytest.raises(SystemExit, match="pinned attempt-2 record"):
        B.cmd_run("triggers", tmp_path, tmp_path)


def _sealed_campaign(
    env: _D5bEnv, tmp_path: Path, mp: pytest.MonkeyPatch
) -> tuple[Any, Path, bytes, bytes]:
    """A sealed campaign checked by the real ``d5b_check_campaign``: records, ledger path, the
    sealed ledger bytes and other bytes of a valid ledger."""
    recs, _part, led_dir = _e2e(env, tmp_path, mp, SC_FULL)
    led = led_dir / "seed-ledger.json"
    sealed = led.read_bytes()
    other = json.dumps(dict(json.loads(sealed), note="altered")).encode("utf-8")
    assert other != sealed and B.ledger_validate(json.loads(other)) is None
    return recs, led, sealed, other


def _write_at_parse(mp: pytest.MonkeyPatch, path: Path, data: bytes) -> None:
    """Replace the ledger file right after it has been parsed (``ledger_validate`` follows)."""
    orig = B.ledger_validate

    def validate(doc: Any) -> Any:
        path.write_bytes(data)
        return orig(doc)

    mp.setattr(B, "ledger_validate", validate)


def test_triggers_read_the_ledger_once(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    recs, led, sealed, _other = _sealed_campaign(d5b_env, tmp_path, monkeypatch)
    reads: list[str] = []

    def counted(orig: Any) -> Any:
        def opener(file: Any, *a: Any, **kw: Any) -> Any:
            if isinstance(file, str | Path) and Path(file) == led:
                reads.append(str(file))
            return orig(file, *a, **kw)

        return opener

    with monkeypatch.context() as m:
        m.setattr(Path, "open", counted(Path.open))  # read_bytes / read_text
        m.setattr("builtins.open", counted(open))
        res = B.run_triggers(recs, CHAIN, out=led.parent)
    assert len(reads) == 1
    assert res["ledger_sha256"] == B.sha256_bytes(sealed)


def test_triggers_refuse_a_ledger_restored_before_the_closure_check(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    recs, led, sealed, other = _sealed_campaign(d5b_env, tmp_path, monkeypatch)
    led.write_bytes(other)  # parsed altered; the sealed bytes are back before the closure check
    _write_at_parse(monkeypatch, led, sealed)
    with pytest.raises(SystemExit, match="record directory files differ"):
        B.run_triggers(recs, CHAIN, out=led.parent)
    assert led.read_bytes() == sealed


def test_triggers_ledger_changed_after_the_read_changes_nothing(
    d5b_env: _D5bEnv, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    recs, led, sealed, other = _sealed_campaign(d5b_env, tmp_path, monkeypatch)
    want = B.run_triggers(recs, CHAIN, out=led.parent)
    _write_at_parse(monkeypatch, led, other)
    got = B.run_triggers(recs, CHAIN, out=led.parent)
    assert led.read_bytes() == other
    assert got == want and got["ledger_sha256"] == B.sha256_bytes(sealed)


# --- the committed triggers record is reproduced (needs the local host-record archive) ----------
COLLECT_RUN_COMMITTED = "RUN-20261220T161042Z-3bfcce5e"


def _tree_state(top: Path) -> dict[str, tuple[int, int]]:
    return {str(f): (f.stat().st_size, f.stat().st_mtime_ns) for f in sorted(top.rglob("*"))}


def test_committed_triggers_record_is_reproduced(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """``run_triggers`` on the committed records, with the host records up to the collection run
    as the archive (later runs left out), plus the header of the ``triggers`` command, equals the
    committed ``b2/triggers.json`` byte for byte (the code identity taken from that record)."""
    src = B.d5b_host_records_dir()
    if not (src / f"{COLLECT_RUN_COMMITTED}.json").is_file():
        pytest.skip(f"local host-record archive absent ({COLLECT_RUN_COMMITTED} not in {src})")
    view = tmp_path / "host-run-records"
    view.mkdir()
    for f in src.glob("RUN-*.json"):
        if (
            re.fullmatch(r"RUN-\d{8}T\d{6}Z-[0-9a-f]{8}", f.stem)
            and f.stem <= COLLECT_RUN_COMMITTED
        ):
            (view / f.name).write_bytes(f.read_bytes())
    assert len(list(view.iterdir())) == 348
    monkeypatch.setattr(B, "d5b_host_records_dir", lambda: view)
    results = B.ROOT / "validation" / "results"
    before = _tree_state(results)
    out = B.canonical_b2_dir()
    committed = (out / "triggers.json").read_bytes()
    recs = {
        n: json.loads((out / f"{n}.json").read_text(encoding="utf-8"))
        for n in ("d1", "d2", "d3", "d3a", "d4", "d5")
    }
    raw2 = (out / B.D5A_RECORD[2]).read_bytes()
    assert B.d5a_attempt2_problem(raw2) is None
    raw1 = (out / B.D5A_RECORD[1]).read_bytes()
    assert B.d5a_attempt1_problem(raw1) is None
    recs["d5a"], recs["d5a_fail"] = json.loads(raw2), json.loads(raw1)
    chain = json.loads((B.ROOT / B.CHAIN_REL).read_text(encoding="utf-8"))
    body = B.run_triggers(recs, chain, out=out, d5a_sha256=B.sha256_bytes(raw2))
    acqs = [a for r in recs.values() for a in r.get("data_acquisitions", [])]
    uniq = {json.dumps(a, sort_keys=True): a for a in acqs}
    full = B.common("triggers", B.TABLE_ID, list(uniq.values()), []) | body
    recorded = json.loads(committed)
    for k in ("code_sha", "src_ionmc_tree", "scripts_tree_sha256"):
        full[k] = recorded[k]
    assert B.write_json(tmp_path / "triggers.json", full).read_bytes() == committed
    assert _tree_state(results) == before
