"""V3-009 S8b grader on SYNTHETIC summaries and records only (no real comparison).  Not a clinical
claim."""

from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def _mod(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


G = _mod("_v3009_grade_test", ROOT / "validation/scripts/nuclear/v3009_grade.py")
O = G.O  # noqa: E741


# ----------------------------------------------------------------------------- fixtures
def idd_curve() -> np.ndarray:
    y = np.zeros(400)
    y[:300] = np.linspace(1.0, 3.0, 300)
    y[300:303] = (2.0, 1.0, 0.3)
    y[303:312] = 0.01  # a distal tail
    return y


def cons5_ok(n: int) -> dict[str, Any]:
    return {"within_bounds": True, "violations": [], "n_histories": n,
            "bounds": {"partition_failure": 1e-4, "fragment_above_domain": 1e-4},
            "fractions": {"partition_failure": 1e-5, "fragment_above_domain": 2e-5}}  # fmt: skip


def violate(s: dict[str, Any], frac: float = 0.0093) -> None:
    c = s["counters_summary"]["combined"]
    c["within_bounds"] = False
    c["fractions"]["partition_failure"] = frac
    c["violations"] = [{"name": "partition_failure", "fraction": frac, "bound": 1e-4}]


def make_pair(case: int, *, s_val: float = 0.5, n: int = 3000, m: float = 0.01) -> tuple[Any, Any]:
    ion, _e = G.CASES[case]
    z_p = G.Z_P[ion]
    thin = case in G.THIN_CASES
    nz = 10 if thin else 200
    y = idd_curve()
    r80, r20, width = O.r80_r20(O.centres(400, 1.0), y)
    flu = {str(z): [0.1 * z] * nz for z in range(1, z_p + 1)}
    if thin:
        flu[str(z_p)] = [1.0] * nz
        flu[str(z_p - 1)] = [0.2] * (nz - 1) + [0.3]
        if z_p - 2 >= 1:
            flu[str(z_p - 2)] = [0.1] * (nz - 1) + [0.05]
    s = {
        "unit": f"case{case}", "n": n, "ion": ion, "e_per_u": G.CASES[case][1],
        "r80_mm": r80, "r20_mm": r20, "r20_minus_r80_mm": width, "r80_batch_se_mm": 0.01,
        "idd_mev_per_primary_1mm": y.tolist(),
        "tail_fractions_r80_plus_1_to_10cm": O.tail_fractions(O.centres(400, 1.0), y, r80),
        "fluence_per_z_2mm": flu, "survival_primary_zp": [s_val] * nz,
        "lateral_second_moment_mm2_z1_z2_at_0p5_0p95_r80": {"1": [25.0, 25.0], "2": [16.0, 16.0]},
        "sr1": {"M_estimate": m},
        "counters_summary": {"combined": cons5_ok(n), "per_shard": [cons5_ok(n // 2)] * 2},
    }  # fmt: skip
    pf = float(y.max() / y.sum())
    t: dict[str, Any] = {
        "case": case, "n_total": 20000, "k_parts": 4,
        "run_ids": [f"REF-{case}-{p}" for p in range(4)],
        "se_part_to_part": {"r80_t_mm": 0.02},
    }  # fmt: skip
    if thin:
        t["point"] = {"thin_partial": {f"z{z_p - 1}": 0.3 / 1.0, f"z{z_p - 2}": 0.05}}
        if z_p - 2 < 1:
            t["point"]["thin_partial"].pop(f"z{z_p - 2}")
    else:
        t["point"] = {
            "r80_t_mm": r80, "r20_mm": r20, "r20_minus_r80_mm": width,
            "tail_fractions": O.tail_fractions(O.centres(400, 1.0), y, r80),
            "idd_peak_fraction": pf, "idd_total_mev_per_primary": float(y.sum()),
            "s_xstar_all_gen": s_val, "s_xstar_primary_only": s_val * 0.9,
            "plane_values": {f"z{z}": [0.1 * z] * 4 for z in range(1, z_p + 1)},
            "lateral_second_moment_mm2": {"z1": [25.0, 25.0], "z2": [16.0, 16.0]},
        }  # fmt: skip
    return s, t


def write_tree(root: Path, mutate: Any = None) -> Path:
    """Synthetic sealed summaries (cases 1-13 + the 14 controls), manifest and TOPAS records."""
    res = root / "results"
    (res / "topas").mkdir(parents=True)
    digests, index_runs = {}, []
    names: dict[str, tuple[int, str | None]] = {f"case{c}": (c, None) for c in G.CASES}
    names |= {k: (v[1], k) for k, v in G.CONTROLS.items()}
    for nm, (case, ctl) in names.items():
        s, _t = make_pair(case)
        s["unit"] = nm
        if ctl and ctl.split("-")[0] == "tdfulln":
            s.pop("counters_summary")
        if mutate:
            mutate(nm, s)
        raw = (json.dumps(s).replace("1e-04", "1e-4")).encode()
        (res / f"summary-{nm}.json").write_bytes(raw)
        digests[f"summary/summary-{nm}.json"] = hashlib.sha256(raw).hexdigest()
    for c in G.CASES:
        _s, t = make_pair(c)
        (res / f"topas/case-{c}.json").write_text(json.dumps(t))
        index_runs += [{"case": c, "part": p, "run_id": f"REF-{c}-{p}"} for p in range(4)]
    (res / "topas/index.json").write_text(json.dumps({"runs": index_runs}))
    (res / "seal-manifest.json").write_text(json.dumps({"digests": digests}))
    return res


# ----------------------------------------------------------------------------- unit tests
def test_parser_reads_nan_tokens_as_null_and_dumper_never_emits_nan() -> None:
    d = G.loads('{"a": NaN, "b": [1.0, Infinity, -Infinity]}')
    assert d == {"a": None, "b": [1.0, None, None]}
    text = G.dumps({"x": float("nan"), "y": [float("inf"), 1.0]})
    assert "NaN" not in text and json.loads(text) == {"x": None, "y": [None, 1.0]}


def test_tolerance_set_per_projectile() -> None:
    assert [G.TOL_SET[i] for i in ("He", "C", "O")] == ["calibrated", "calibrated", "uncalibrated"]
    assert (
        G.TOL["calibrated"]["buildz_light"] == 0.25 and G.TOL["uncalibrated"]["dist_abs"] == 0.015
    )
    assert G.TOL["calibrated"]["thin"] == 0.35 and G.TOL["uncalibrated"]["thin"] == 0.50


def test_cases_table_equals_the_driver_and_controls_match_energies() -> None:
    drv = _mod("_drv_for_grade_test", ROOT / "validation/scripts/nuclear/v3009_driver.py")
    assert G.CASES == dict(drv.CASES)
    for name, (_row, case) in G.CONTROLS.items():
        unit = next(c for c in drv.CONTROLS if c[0] == name)
        assert (unit[2], unit[3]) == G.CASES[case], name


def test_att_gating_worked_example_of_section_b5() -> None:
    """C 400, S about 0.26: 2.29 % (N = 3000), 0.89 % (N_T = 20000), 2.45 % combined (gates)."""
    assert G.att_se_rel(0.26, 3000) == pytest.approx(0.0229, abs=5e-5)
    assert G.att_se_rel(0.26, 20000) == pytest.approx(0.0089, abs=5e-5)
    s, t = make_pair(4, s_val=0.26)
    r = G.att(s, t, 3000, 20000)
    assert r["se_rel_combined"] == pytest.approx(0.0245, abs=5e-5) and r["gating"] is True
    assert r["pass"] is True and r["rel"] == pytest.approx(0.0)
    weak = G.att(s, t, 1000, 20000)  # fewer ionmc histories: no longer gating
    assert weak["gating"] is False


def test_att_uses_mu_ratio_and_all_generation_topas_s() -> None:
    s, t = make_pair(4, s_val=0.5)
    x = 0.9 * t["point"]["r80_t_mm"]
    s["survival_primary_zp"] = [0.5**1.07] * 200  # mu 7 % too large
    r = G.att(s, t, 3000, 20000)
    assert r["mu_ionmc"] / r["mu_topas"] == pytest.approx(1.07) and r["pass"] is False
    assert r["x_star_mm"] == pytest.approx(x) and r["s_topas"] == 0.5  # not the primary-only 0.45


def test_td_full_n_tolerances() -> None:
    s, t = make_pair(4)
    assert G.td_full_n(s, t)["pass"] is True
    s2 = copy.deepcopy(s)
    s2["r80_mm"] += 1.5  # beyond min(0.35 % R80, 1 mm)
    assert G.td_full_n(s2, t)["a"]["pass"] is False
    s3 = copy.deepcopy(s)
    s3["r20_minus_r80_mm"] *= 1.12
    r = G.td_full_n(s3, t)
    assert r["a"]["pass"] and r["b"]["pass"] is False and r["pass"] is False


def test_build_z_planes_come_from_r80_topas_not_ionmc_and_strict() -> None:
    s, t = make_pair(4)
    r80t = t["point"]["r80_t_mm"]
    # a ramp in depth: the plane picked must be k(f) of the TOPAS R80
    s["fluence_per_z_2mm"]["1"] = [float(i + 1) for i in range(200)]
    s["r80_mm"] = r80t - 40.0  # the sealed ionmc R80 must be ignored
    t["point"]["plane_values"]["z1"] = [
        float(O.plane_index(r80t, f, 2.0, 200) + 1) for f in G.FRACTIONS
    ]
    out = G.build_z(s, t, 6, G.TOL["calibrated"])
    z1 = [p for p in out["points"] if p["z"] == 1]
    assert [p["k"] for p in z1] == [O.plane_index(r80t, f, 2.0, 200) for f in G.FRACTIONS]
    assert out["pass"] is True and len(out["points"]) == 5 * 4  # Z = 1..5
    t["point"]["plane_values"]["z5"][2] *= 2.0  # one heavy-Z point beyond 40 %: the row fails
    out = G.build_z(s, t, 6, G.TOL["calibrated"])
    assert out["pass"] is False and sum(not p["pass"] for p in out["points"]) == 1
    # Z = 1 tolerance is 25 %, Z = 3 is 40 %: a 30 % deviation fails Z = 1 and passes Z = 3
    s, t = make_pair(4)
    t["point"]["plane_values"]["z1"][0] = 0.1 / 1.3
    t["point"]["plane_values"]["z3"][0] = 0.3 / 1.3
    pts = G.build_z(s, t, 6, G.TOL["calibrated"])["points"]
    assert [p["pass"] for p in pts if p["f"] == 0.25 and p["z"] in (1, 3)] == [False, True]


def test_dist_both_branches_and_anchor_at_topas_r80() -> None:
    s, t = make_pair(4)
    s["r80_mm"] += 30.0  # the ionmc R80 is not the anchor
    out = G.dist(s, t, G.TOL["calibrated"])
    assert out["pass"] is True and all(p["pass_rel"] for p in out["points"])
    tails = t["point"]["tail_fractions"]
    k = next(i for i, v in enumerate(tails) if v and v > 0)
    peak = t["point"]["idd_peak_fraction"]
    t2 = copy.deepcopy(t)
    t2["point"]["tail_fractions"][k] = tails[k] * 1.5  # relative branch fails ...
    t2["point"]["tail_fractions"][k] = max(tails[k] * 1.5, tails[k] + 0.0)
    out = G.dist(s, t2, G.TOL["calibrated"])
    p = out["points"][k]
    assert p["pass_rel"] is False
    # ... but the absolute branch (1 % of the peak fraction) can still pass it
    assert p["pass_abs"] == (p["abs_diff"] <= 0.01 * peak) and p["pass"] == p["pass_abs"]
    t3 = copy.deepcopy(t)
    t3["point"]["tail_fractions"][k] = tails[k] + 0.05  # far outside both
    assert G.dist(s, t3, G.TOL["calibrated"])["pass"] is False
    del t3["point"]["idd_peak_fraction"]
    with pytest.raises(G.GradeError, match="idd_peak_fraction"):
        G.dist(s, t3, G.TOL["calibrated"])
    assert G.TOL["uncalibrated"]["dist_abs"] * peak > G.TOL["calibrated"]["dist_abs"] * peak


def test_lat_frag_plane_rule_and_width_tolerance() -> None:
    s, t = make_pair(4)
    r = G.lat_frag(s, t)
    assert r["pass"] is True and all(p["graded"] and p["dk"] == 0 for p in r["points"])
    s["r80_mm"] += 20.0  # k_i differs from k_T by 2 or more: report-only
    r = G.lat_frag(s, t)
    assert all(not p["graded"] and "plane mismatch" in p["reason"] for p in r["points"])
    assert r["pass"] is None
    s2, t2 = make_pair(4)
    s2["r80_mm"] += 1.0  # dk = 1 is still graded
    assert all(p["graded"] for p in G.lat_frag(s2, t2)["points"])
    t2["point"]["lateral_second_moment_mm2"]["z1"][1] = 25.0 * 2.5  # width +58 %
    out = G.lat_frag(s2, t2)
    assert out["pass"] is False and [p["pass"] for p in out["points"]] == [True, False, True, True]


def test_thin_helium_has_no_z_p_minus_2() -> None:
    s, t = make_pair(11)
    r = G.thin(s, t, 2, G.TOL["calibrated"])
    assert [p["z"] for p in r["points"]] == [1] and r["pass"] is True
    s, t = make_pair(12)
    r = G.thin(s, t, 6, G.TOL["calibrated"])
    assert [p["z"] for p in r["points"]] == [5, 4] and r["pass"] is True
    t["point"]["thin_partial"]["z4"] = 0.05 * 1.6
    assert G.thin(s, t, 6, G.TOL["calibrated"])["pass"] is False
    s, t = make_pair(13)  # oxygen: 50 % tolerance
    t["point"]["thin_partial"]["z7"] = 0.3 * 1.45
    assert G.thin(s, t, 8, G.TOL["uncalibrated"])["points"][0]["pass"] is True


def test_sr1_flag_and_unit_check() -> None:
    s, _t = make_pair(4, m=0.0200001)
    assert G.sr1(s)["approximation_dominant"] is True
    s, _t = make_pair(4, m=0.02)
    assert G.sr1(s)["approximation_dominant"] is False
    s, _t = make_pair(4, m=3.0)  # not a fraction of E0 (e.g. MeV): refuse
    with pytest.raises(G.GradeError, match="fraction of E0"):
        G.sr1(s)
    s, t = make_pair(4, m=0.05)
    g = G.grade_case(4, s, t)
    assert g["build_z"]["flag_approximation_dominant"] and g["dist"]["flag_approximation_dominant"]


def test_cons5_is_graded_from_sealed_counters_and_a_fail_stays_a_fail() -> None:
    a, _ = make_pair(1)
    b, _ = make_pair(2)
    assert G.cons5({"case1": a, "case2": b})["verdict"] == "PASS"
    b["counters_summary"]["combined"]["within_bounds"] = False
    b["counters_summary"]["combined"]["violations"] = [{"name": "x"}]
    c = G.cons5({"case1": a, "case2": b})
    assert c["verdict"] == "FAIL" and c["units"]["case2"]["violations"] == [{"name": "x"}]
    b["counters_summary"]["combined"]["bounds"] = {"a": 1.0}
    assert G.cons5({"case1": a, "case2": b})["bounds_identical_across_units"] is False


def test_control_rules() -> None:
    s, t = make_pair(4)
    ok = G.grade_control("buildz-C", s, t)  # identical to TOPAS: the control does NOT fail
    assert ok["failed"] is False
    s["fluence_per_z_2mm"]["3"] = [10.0] * 200
    assert G.grade_control("buildz-C", s, t)["failed"] is True
    s, t = make_pair(4)
    assert G.grade_control("tdfulln-C", s, t)["failed"] is False
    s["r80_mm"] += 3.0
    assert G.grade_control("tdfulln-C", s, t)["failed"] is True
    s, t = make_pair(4, s_val=0.26)
    assert G.grade_control("att-C", s, t)["failed"] is False  # passing ATT control
    s["survival_primary_zp"] = [0.26**1.2] * 200
    assert G.grade_control("att-C", s, t)["failed"] is True
    s, t = make_pair(7)
    assert G.grade_control("lat-O", s, t)["failed"] is False
    assert G.grade_control("thinctl-He", *make_pair(11))["failed"] is False


# ----------------------------------------------------------------------------- end to end
def test_main_heldout_report_determinism_and_write_once(tmp_path: Path) -> None:
    res = write_tree(tmp_path)
    out = tmp_path / "grading"
    with pytest.raises(G.GradeError, match="needs the committed main.json"):
        G.run_heldout(res, out)
    main = G.run_main(res, out)
    assert sorted(map(int, main["cases"])) == [1, 2, 3, 4, 5, 6, 7, 11, 12, 13]
    assert sorted(main["controls"]) == sorted(G.CONTROLS)
    # every control equals TOPAS here, so none fails: the ATT control flags STOP, LAT becomes report
    assert main["stop_flags"] and main["lat_frag_becomes_report"] is True
    assert main["rows"]["td_full_n"]["He"]["verdict"] == "PASS"
    assert main["rows"]["lat_frag"]["C"]["verdict"] == "report"
    assert main["rows"]["thin"]["O"]["cases"] == {"13": True}
    assert main["cons5"]["verdict"] == "PASS" and "digest" in main
    assert "NaN" not in (out / "main.json").read_text()
    # deterministic: a second grading into a fresh directory is byte-identical
    G.run_main(res, tmp_path / "again")
    assert (tmp_path / "again/main.json").read_bytes() == (out / "main.json").read_bytes()
    held = G.run_heldout(res, out)
    assert sorted(map(int, held["cases"])) == [8, 9, 10] and held["main_digest"] == main["digest"]
    assert held["controls"]["see"] == "main.json"
    text = G.report(out)
    assert "## main" in text and "## heldout" in text and "case 9" in text
    # a FAIL is never overwritten: a different re-grade of an existing record refuses
    worse = write_tree(
        tmp_path / "w", lambda nm, s: s.update(r80_mm=s["r80_mm"] + 9) if nm == "case1" else None
    )
    with pytest.raises(G.GradeError, match="write-once"):
        G.run_main(worse, out)
    # held-out refuses when the committed main.json was altered after it was written
    rec = json.loads((out / "main.json").read_text())
    rec["rows"]["td_full_n"]["He"]["verdict"] = "FAIL"
    (out / "main.json").write_text(json.dumps(rec))
    with pytest.raises(G.GradeError, match="digest does not match"):
        G.run_heldout(res, tmp_path / "other") if False else G.load_record(out / "main.json")
    (tmp_path / "other").mkdir()
    (tmp_path / "other/main.json").write_text(json.dumps(rec))
    with pytest.raises(G.GradeError, match="digest does not match"):
        G.run_heldout(res, tmp_path / "other")


def test_digest_checks_before_reading_numbers(tmp_path: Path) -> None:
    res = write_tree(tmp_path)
    p = res / "summary-case3.json"
    p.write_text(p.read_text().replace('"n": 3000', '"n": 3001'))
    with pytest.raises(G.GradeError, match="sha256 differs from seal-manifest"):
        G.verify_summaries(res, ["summary-case3.json"])
    res2 = write_tree(tmp_path / "b")
    idx = json.loads((res2 / "topas/index.json").read_text())
    idx["runs"] = [r for r in idx["runs"] if not (r["case"] == 2 and r["part"] == 3)]
    (res2 / "topas/index.json").write_text(json.dumps(idx))
    with pytest.raises(G.GradeError, match="run ids differ from topas/index.json"):
        G.verify_topas(res2, [2])
    man = json.loads((res2 / "seal-manifest.json").read_text())
    man["digests"].pop("summary/summary-case5.json")
    (res2 / "seal-manifest.json").write_text(json.dumps(man))
    with pytest.raises(G.GradeError, match="sha256 differs"):
        G.verify_summaries(res2, ["summary-case5.json"])


def test_nan_tokens_in_sealed_summaries_are_tolerated_end_to_end(tmp_path: Path) -> None:
    res = write_tree(tmp_path)
    p = res / "summary-case1.json"
    s = json.loads(p.read_text())
    s["let_t_depth_curve_kev_um"] = ["NAN_TOKEN"]
    raw = json.dumps(s).replace('"NAN_TOKEN"', "NaN").encode()
    p.write_bytes(raw)
    man = json.loads((res / "seal-manifest.json").read_text())
    man["digests"]["summary/summary-case1.json"] = hashlib.sha256(raw).hexdigest()
    (res / "seal-manifest.json").write_text(json.dumps(man))
    rec = G.grade(res, "main")
    assert math.isfinite(rec["cases"]["1"]["td_full_n"]["a"]["diff_mm"])


# --------------------------------------------------------------- CONS-5 gate and commands
def test_unit_status_and_gate() -> None:
    s, _t = make_pair(4)
    assert G.unit_status(s)["within_bounds"] is True
    s.pop("counters_summary")
    assert G.unit_status(s) == {"has_counters": False, "within_bounds": None, "violations": []}
    G.gate_units({"tdfulln-C": s})  # nuclear off: passes
    bad, _ = make_pair(2)
    violate(bad)
    with pytest.raises(G.GradeError, match=r"evidence failed closed.*case2 \(1 violation"):
        G.gate_units({"case2": bad, "tdfulln-C": s})


@pytest.mark.parametrize("unit", ["case4", "att-C", "thinctl-He"])
def test_main_refuses_any_violating_case_or_control_without_computing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, unit: str
) -> None:
    res = write_tree(tmp_path, lambda nm, s: violate(s) if nm == unit else None)
    calls: list[str] = []
    for name in ("grade_case", "grade_control", "td_full_n", "att", "dist"):
        monkeypatch.setattr(G, name, lambda *a, **k: calls.append("called"))
    with pytest.raises(G.GradeError, match="evidence failed closed") as ei:
        G.run_main(res, tmp_path / "grading")
    assert unit in str(ei.value) and calls == []  # no comparison function was reached
    assert not (tmp_path / "grading/main.json").exists()


def test_heldout_needs_main_digest_and_valid_units_and_prints_no_topas_values(
    tmp_path: Path,
) -> None:
    good = write_tree(tmp_path / "g")
    out = tmp_path / "grading"
    G.run_main(good, out)
    bad = write_tree(tmp_path / "b", lambda nm, s: violate(s) if nm == "case9" else None)
    with pytest.raises(G.GradeError) as ei:
        G.run_heldout(bad, out)
    msg = str(ei.value)
    assert (
        "case9" in msg and "r80" not in msg and "tail" not in msg
    )  # no TOPAS value in the message
    assert not (out / "heldout.json").exists()
    held = G.run_heldout(good, out)
    assert sorted(map(int, held["cases"])) == [8, 9, 10]


def test_cons5_command_records_every_unit_and_reads_no_topas_file(tmp_path: Path) -> None:
    def mut(nm: str, s: dict[str, Any]) -> None:
        if nm in ("case2", "buildz-O"):
            violate(s, 0.05 if nm == "case2" else 0.02)

    res = write_tree(tmp_path, mut)
    import shutil

    shutil.rmtree(res / "topas")  # the cons5 command must not need (or read) any TOPAS record
    rec = G.run_cons5(res, tmp_path / "grading")
    assert rec["verdict"] == "FAIL" and rec["units_violating"] == ["buildz-O", "case2"]
    assert rec["n_units"] == 27 and rec["units_without_counters"] == ["tdfulln-C", "tdfulln-O"]
    assert rec["units"]["case2"]["violations"][0]["name"] == "partition_failure"
    assert rec["units"]["case1"]["within_bounds"] is True and rec["units"]["case1"]["per_shard"]
    assert rec["max_fraction_by_counter"]["partition_failure"]["unit"] == "case2"
    assert rec["bounds_identical_across_units"] is True and "digest" in rec
    again = G.run_cons5(res, tmp_path / "grading")  # identical re-run is a no-op
    assert again == rec
    G.run_cons5(res, tmp_path / "other")
    assert (tmp_path / "other/cons5.json").read_bytes() == (
        tmp_path / "grading/cons5.json"
    ).read_bytes()
    clean = write_tree(tmp_path / "c")
    assert G.run_cons5(clean, tmp_path / "cgrading")["verdict"] == "PASS"
    with pytest.raises(G.GradeError, match="write-once"):  # a FAIL is never overwritten
        G.run_cons5(clean, tmp_path / "grading")


def _thin_tree(tmp_path: Path, ctl_fails: bool = True, case_ok: bool = True, **kw: Any) -> Path:
    def mut(nm: str, s: dict[str, Any]) -> None:
        if nm == "thinctl-He" and ctl_fails:
            s["fluence_per_z_2mm"]["1"][-1] = 0.9  # partial far from TOPAS
        if nm == "case11" and not case_ok:
            s["fluence_per_z_2mm"]["1"][-1] = 0.9
        if kw.get("violate") == nm:
            violate(s)

    return write_tree(tmp_path, mut)


def test_thin_he_verdicts_control_rule_and_scope(tmp_path: Path) -> None:
    res = _thin_tree(tmp_path)
    import shutil

    for c in range(1, 14):
        if c != 11:
            (res / f"topas/case-{c}.json").unlink()  # only TOPAS case 11 is read
    rec = G.run_thin_he(res, tmp_path / "grading")
    assert rec["verdict"] == "PASS" and rec["control"]["failed"] is True
    assert [p["z"] for p in rec["result"]["points"]] == [1] and rec["tol"] == 0.35
    assert rec["tolerance_set"] == "calibrated" and "not_evaluable" in rec
    assert G.run_thin_he(res, tmp_path / "grading") == rec  # identical re-run: no-op
    shutil.rmtree(tmp_path / "grading")
    # the control passes: the row cannot PASS
    res2 = _thin_tree(tmp_path / "b", ctl_fails=False)
    assert G.run_thin_he(res2, tmp_path / "g2")["verdict"].startswith("not proven")
    # the case fails: FAIL; and a FAIL record is never overwritten
    res3 = _thin_tree(tmp_path / "c", case_ok=False)
    assert G.run_thin_he(res3, tmp_path / "g3")["verdict"] == "FAIL"
    with pytest.raises(G.GradeError, match="write-once"):
        G.run_thin_he(res, tmp_path / "g3")
    # either unit out of the CONS-5 bounds: refused
    for u in ("case11", "thinctl-He"):
        bad = _thin_tree(tmp_path / f"v{u}", violate=u)
        with pytest.raises(G.GradeError, match="evidence failed closed"):
            G.run_thin_he(bad, tmp_path / f"gv{u}")


def test_report_has_cons5_and_thin_he_sections(tmp_path: Path) -> None:
    res = _thin_tree(tmp_path, violate="case2")
    out = tmp_path / "grading"
    G.run_cons5(res, out)
    clean = _thin_tree(tmp_path / "t")
    G.run_thin_he(clean, out)
    text = G.report(out)
    assert "## CONS-5" in text and ": FAIL" in text and "partition_failure" in text
    assert "## THIN-He" in text and "PASS" in text and "Control thinctl-He: fails" in text


def test_cli_exit_codes(tmp_path: Path) -> None:
    res = write_tree(tmp_path, lambda nm, s: violate(s) if nm == "case4" else None)
    out = tmp_path / "grading"
    assert G.main(["main", "--results", str(res), "--out", str(out)]) == 2
    assert G.main(["cons5", "--results", str(res), "--out", str(out)]) == 0
    assert G.main(["heldout", "--results", str(res), "--out", str(out)]) == 2
    assert G.main(["report", "--out", str(out)]) == 0 and (out / "report.md").is_file()
