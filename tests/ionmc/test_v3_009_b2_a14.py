# ruff: noqa: E501
"""V3-009 A-14 (step (5)(iii)): ``v3009_b2_a14.py`` on SYNTHETIC E1, d1/d2, plan and trigger fixtures
only (hand-computable integrals, C4 substitution, QA flags, NOT_EVALUABLE paths, outcome rows, loader
and E1 refusals, record schema, disposition refusals).  No real E1, d1.json or d2.json value is read.
Not a clinical claim."""

from __future__ import annotations

import ast
import copy
import importlib.util
import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCRIPTS = ROOT / "validation" / "scripts" / "nuclear"
MODULE = SCRIPTS / "v3009_b2_a14.py"


def _load(name: str, path: Path) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


M = _load("v3009_b2_a14", MODULE)
TM = M.t_mid_mev_per_u(94.6)
ANGLES = [4.0, 7.0, 9.0, 11.0, 13.0]
CENTRES = [12.5, 17.5, 22.5, 27.5, 32.5]
AMP = {"p": 4.0, "d": 2.0, "t": 1.0, "4He": 1.0}  # D1 x = 0.25 exactly (same angular shape)


def shape(a: float) -> float:
    return 1.0 / (1.0 + (a / 10.0) ** 2)


def row(angle: float, e: float | None, v: float, u: float) -> dict[str, Any]:
    return {"angle_deg": angle, "angle_text": f"{angle}", "angle_unc_deg": None if e is None else 1.0,
            "e_mev_u": e, "e_text": None if e is None else f"{e}", "e_err_mev_u": None if e is None else 2.5,
            "e_err_text": None if e is None else "2.5", "value": v, "unc": u, "value_text": f"{v}",
            "unc_text": f"{u}"}  # fmt: skip


def synth_e1(tweak: Any = None) -> dict[str, Any]:
    tables = []
    for sid, ex in M.EXPECTED.items():
        de = ex["kind"] == "DA/DE"
        amp = AMP[ex["species"]]
        rows = []
        for a in ANGLES:
            f = amp * shape(a)
            if de:
                rows += [row(a, e, f, 0.1 * f) for e in CENTRES]
            else:
                rows.append(row(a, None, 5.0 * f * len(CENTRES), 0.5 * f * len(CENTRES)))
        tid = ex["target"]
        tables.append({"subentry": sid, "projectile": "12C", "quantity": "d2sigma_dOmega_dE" if de else "dsigma_dOmega",
                       "target": tid, "species": ex["species"],
                       "reaction": f"({'6-C-12' if tid == '12C' else M._TARGET_CODE[tid]}(6-C-12,X){M._SPECIES_CODE[ex['species']]},,{ex['kind']})",
                       "units": dict(M.UNITS_DE if de else M.UNITS_DA), "declared_rows": len(rows),
                       "rows": rows})  # fmt: skip
    doc = {"schema": M.E1_SCHEMA, "entry": "O2170", "entry_dates": ["x"], "acquisition_id": M.E1_ACQ_ID,
           "acquisition_sha256": M.E1_ACQ_SHA, "role": "evaluation", "licence": "CC-BY-4.0",
           "attribution": M.ATTRIBUTION, "citation": M.CITATION, "energy_definition": {}, "header_quotes": {},
           "reader": "A", "parser_file": "p.py", "parser_sha256": "0" * 64,
           "worker_attestation": {"model": "m", "paths_read": ["x"], "statement": "s", "utc": "u"},
           "second_read": {"result": "AGREE"}, "status": "transcribed-agree", "not_a_clinical_claim": True,
           "tables": tables}  # fmt: skip
    if tweak:
        tweak(doc)
    return doc


@pytest.fixture(autouse=True)
def small_expected(monkeypatch: pytest.MonkeyPatch) -> None:
    ex = copy.deepcopy(M.EXPECTED)
    for v in ex.values():
        v["rows"] = len(ANGLES) * len(CENTRES) if v["kind"] == "DA/DE" else len(ANGLES)
    monkeypatch.setattr(M, "EXPECTED", ex)


def tables_of(doc: dict[str, Any]) -> tuple[Any, Any]:
    return M.e1_data(doc)


def prepared(doc: dict[str, Any] | None = None) -> tuple[Any, Any, Any, Any]:
    ddx, da = tables_of(doc or synth_e1())
    c4, single = M.c4_angles(ddx, da)
    return ddx, da, c4, M.qa(ddx, da, c4)


MODEL_OK = {"R": 0.25, "theta_rms_deg": 8.0, "n_theta": 100, "model_alpha": {}, "model_p": {}}


# --- import allow-list --------------------------------------------------------------------------
def test_import_allowlist_and_no_ionmc() -> None:
    tree = ast.parse(MODULE.read_text(encoding="utf-8"))
    b_ok = {"t_mid_mev_per_u", "data_window_sigma", "theta_rms_data_rows", "deviation", "allowance",
            "outcome", "hypothesis_status", "S1_WINDOW_DEG", "sha256_bytes", "rule_text_sha256",
            "d5_rule_text_sha256", "a12_rule_text_sha256", "a12r_rule_text_sha256"}  # fmt: skip
    c_ok = {"plan_section_bytes", "hold_disposition_load", "HOLD_IR", "HOLD_DISPOSITION_REL",
            "SCHEMA_HOLD_DISPOSITION", "a13_rule_text_sha256", "A13_HASH_EXPECTED"}  # fmt: skip
    used = {"B": set(), "C3": set()}
    for n in ast.walk(tree):
        if isinstance(n, ast.Attribute) and isinstance(n.value, ast.Name) and n.value.id in used:
            used[n.value.id].add(n.attr)
        if isinstance(n, ast.Import | ast.ImportFrom):
            names = [a.name for a in n.names] + [getattr(n, "module", None) or ""]
            assert not any(x.startswith("ionmc") for x in names)
    assert used["B"] == b_ok
    assert used["C3"] <= c_ok
    code = (f"import sys; sys.path.insert(0, {str(SCRIPTS)!r}); import v3009_b2_a14; "
            "print(sorted(m for m in sys.modules if m.split('.')[0] == 'ionmc'))")  # fmt: skip
    out = subprocess.run(
        [sys.executable, "-I", "-c", code], capture_output=True, text=True, check=True
    )
    assert out.stdout.strip() == "[]"


# --- energy integrals ---------------------------------------------------------------------------
def rows_e(f: Any, es: list[float] = CENTRES, u: float = 0.1) -> list[dict[str, Any]]:
    return [row(4.0, e, f(e), u) for e in es]


def test_trapezoid_constant_and_linear() -> None:
    r = M.energy_integral(rows_e(lambda e: 1.0), TM)
    assert r["I"] == pytest.approx(32.5 - TM) and r["u"] == pytest.approx(0.1 * (32.5 - TM))
    assert r["flags"] == []
    r = M.energy_integral(rows_e(lambda e: e / 10.0), TM)
    assert r["I"] == pytest.approx(
        (32.5**2 - TM**2) / 20.0
    )  # linear f: interpolation at T_mid exact


def test_trapezoid_gap_bridging_and_flags() -> None:
    r = M.energy_integral(
        rows_e(lambda e: e / 10.0, [12.5, 22.5, 32.5]), TM
    )  # missing centres bridged
    assert r["I"] == pytest.approx((32.5**2 - TM**2) / 20.0)
    r = M.energy_integral(rows_e(lambda e: 1.0, [27.5, 32.5]), TM)
    assert r["flags"] == ["no_point_below_t_mid"] and r["I"] == pytest.approx(5.0)
    r = M.energy_integral(rows_e(lambda e: 1.0, [12.5, 17.5]), TM)
    assert r == {"I": 0.0, "u": 0.0, "flags": ["no_point_above_t_mid"]}
    r = M.energy_integral(rows_e(lambda e: 2.0, [12.5, TM, 40.0]), TM)  # a centre exactly at T_mid
    assert r["I"] == pytest.approx(2.0 * (40.0 - TM))


def test_trapezoid_defects() -> None:
    with pytest.raises(M.DefectStop):
        M.energy_integral(rows_e(lambda e: 1.0, [12.5, 12.5, 30.0]), TM)
    with pytest.raises(M.DefectStop):
        M.energy_integral(rows_e(lambda e: float("nan")), TM)


def test_histogram_rule_hand_value() -> None:
    r = M.energy_integral_hist(rows_e(lambda e: 1.0), TM)
    assert r["I"] == pytest.approx(
        5.0 * ((25.0 - TM) / 5.0 + 1.0 + 1.0)
    )  # bins 20-25 (weighted), 25-30, 30-35
    assert r["u"] == pytest.approx(0.1 * r["I"])
    r = M.energy_integral_hist(rows_e(lambda e: 1.0, [12.5, 27.5]), TM)  # missing bins count 0
    assert r["I"] == pytest.approx(5.0)
    with pytest.raises(M.DefectStop):
        M.energy_integral_hist(rows_e(lambda e: 1.0, [21.0, 24.0]), TM)


def test_tail_above_250() -> None:
    rows = rows_e(lambda e: 1.0, [12.5, 22.5, 200.0, 300.0])
    assert M.energy_integral_above(rows, TM, 250.0) == pytest.approx(50.0)
    assert M.energy_integral_above(rows_e(lambda e: 1.0, [12.5, 22.5]), TM, 250.0) == 0.0


# --- C4 -----------------------------------------------------------------------------------------
def test_c4_angles_and_substitution() -> None:
    doc = synth_e1()
    t = next(t for t in doc["tables"] if t["subentry"] == "O2170111")  # H t DA
    t["rows"][1]["value"] = -0.02  # DA negative at 7 deg
    t2 = next(t for t in doc["tables"] if t["subentry"] == "O2170196")  # H t DDX
    for r in t2["rows"]:
        if r["angle_deg"] == 11.0:
            r["unc"] = -0.3  # DDX error negative at 11 deg only
    ddx, da = tables_of(doc)
    c4, single = M.c4_angles(ddx, da)
    assert c4 == {("H", "t", 7.0), ("H", "t", 11.0)}
    assert sorted((s["angle_deg"], s["da_negative"], s["ddx_error_negative"]) for s in single) == [
        (7.0, True, False), (11.0, False, True)]  # fmt: skip
    sub = M.c4_substitution({"value": -0.02, "unc": 0.03})
    assert sub["I"] == 0.0 and sub["u"] == pytest.approx(0.03)
    sub = M.c4_substitution({"value": 0.5, "unc": -0.1})
    assert sub["u"] == pytest.approx(0.6)
    per = M.angle_integrals("H", "t", ddx, da, c4, TM)
    assert per is not None and per[7.0]["I"] == 0.0 and per[7.0]["u"] == pytest.approx(
        0.0 + abs(float(next(t for t in doc["tables"] if t["subentry"] == "O2170111")["rows"][1]["unc"])))  # fmt: skip
    assert per[4.0]["I"] > 0.0
    da2 = {k: v for k, v in da.items()}
    da2[("H", "t")] = [r for r in da[("H", "t")] if r["angle_deg"] != 7.0]
    assert M.angle_integrals("H", "t", ddx, da2, c4, TM) is None


def test_negative_integral_outside_c4_is_defect() -> None:
    doc = synth_e1()
    t = next(t for t in doc["tables"] if t["subentry"] == "O2170177")
    for r in t["rows"]:
        if r["angle_deg"] == 9.0:
            r["value"] = -1.0  # negative value but positive error: not a C4 angle
    ddx, da = tables_of(doc)
    c4, _ = M.c4_angles(ddx, da)
    with pytest.raises(M.DefectStop):
        M.angle_integrals("C", "p", ddx, da, c4, TM)


# --- QA -----------------------------------------------------------------------------------------
def test_qa_pass_and_failures() -> None:
    _, _, _, q = prepared()
    assert all(q[t]["d1_ok"] and q[t]["d2_ok"] for t in M.TARGETS)
    assert q["C"]["q"]["p"]["4"] == pytest.approx(1.0)
    doc = synth_e1()
    t = next(t for t in doc["tables"] if t["subentry"] == "O2170092")  # C p DA
    t["rows"][2]["value"] /= 1.2  # q = 1.2 at 9 deg: QA-1 fails (and QA-2 does not apply at 13 deg)
    q = prepared(doc)[3]
    assert (
        not q["C"]["qa1"]["p"]["pass"]
        and not q["C"]["d1_ok"]
        and not q["C"]["d2_ok"]
        and q["H"]["d1_ok"]
    )
    doc = synth_e1()
    t = next(t for t in doc["tables"] if t["subentry"] == "O2170096")  # C 4He DA: q = 0.85 at 4 deg
    t["rows"][0]["value"] /= 0.85
    q = prepared(doc)[3]
    assert q["C"]["qa1"]["4He"]["pass"] and not q["C"]["qa2"]["4He"]["pass"]
    assert not q["C"]["d1_ok"] and q["C"]["d2_ok"]
    doc = synth_e1()
    for sid in (
        "O2170093",
        "O2170094",
    ):  # d, t at q = 0.72 (QA-1 ok): q_Z1 = 0.88 at 4 deg fails QA-2
        next(t for t in doc["tables"] if t["subentry"] == sid)["rows"][0]["value"] /= 0.72
    q = prepared(doc)[3]
    assert q["C"]["qa1"]["d"]["pass"] and not q["C"]["qa2"]["Z1"]["pass"]
    assert q["C"]["qa2"]["p"]["pass"] and q["C"]["d1_ok"] and not q["C"]["d2_ok"]


def test_qa2_band_edges() -> None:
    doc = synth_e1()
    next(t for t in doc["tables"] if t["subentry"] == "O2170092")["rows"][0]["value"] /= (
        0.88  # q = 0.88
    )
    q = prepared(doc)[3]
    assert (
        not q["C"]["qa2"]["p"]["pass"] and q["C"]["qa1"]["p"]["pass"]
    )  # inside QA-1, outside QA-2
    doc = synth_e1()
    next(t for t in doc["tables"] if t["subentry"] == "O2170092")["rows"][0]["value"] /= 0.95
    assert prepared(doc)[3]["C"]["qa2"]["p"]["pass"]


# --- D1, D2 -------------------------------------------------------------------------------------
def expected_x() -> float:
    return 0.25


def test_d1_node_deviates_and_not() -> None:
    ddx, da, c4, q = prepared()
    n = M.d1_node("C", ddx, da, c4, q["C"], dict(MODEL_OK, R=0.25))
    assert (
        n["evaluable"] and n["x"] == pytest.approx(0.25) and n["d"] == pytest.approx(0.0, abs=1e-12)
    )
    assert n["a"] == pytest.approx(0.25) and not n["deviates"]
    assert n["u_rel"] == pytest.approx(math.hypot(0.1, 0.1)) and n["threshold"] == pytest.approx(
        0.25 + n["u_rel"]
    )
    assert n["rule_sensitive"] is False and n["histogram"]["evaluable"]
    assert n["sensitivity_e0_95"]["t_mid_mev_u"] == pytest.approx(M.t_mid_mev_per_u(95.0))
    n = M.d1_node("C", ddx, da, c4, q["C"], dict(MODEL_OK, R=0.5))
    assert n["d"] == pytest.approx(1.0) and n["deviates"]
    n = M.d1_node("C", ddx, da, c4, q["C"], dict(MODEL_OK, R=0.30))  # d = 0.2 <= threshold
    assert not n["deviates"]


def test_d1_not_evaluable_paths() -> None:
    ddx, da, c4, q = prepared()
    n = M.d1_node("C", ddx, da, c4, q["C"], dict(MODEL_OK, R=None))
    assert not n["evaluable"] and n["reason"] == "model_value_null" and not n["deviates"]
    bad = dict(q["C"], d1_ok=False)
    assert M.d1_node("C", ddx, da, c4, bad, MODEL_OK)["reason"] == "qa_failure"
    doc = synth_e1()  # sigma_p = 0: x undefined
    for r in next(t for t in doc["tables"] if t["subentry"] == "O2170177")["rows"]:
        r["value"] = 0.0
    ddx2, da2, c42, q2 = prepared(doc)
    q2["C"]["d1_ok"] = True  # the QA gate is tested above; isolate the x <= 0 path
    n = M.d1_node("C", ddx2, da2, c42, q2["C"], MODEL_OK)
    assert not n["evaluable"] and n["reason"] == "x_nonpositive_or_nonfinite"
    doc = synth_e1()  # c4 angle without web DA row
    next(t for t in doc["tables"] if t["subentry"] == "O2170096")["rows"].pop(1)
    for r in next(t for t in doc["tables"] if t["subentry"] == "O2170181")["rows"]:
        if r["angle_deg"] == 7.0:
            r["unc"] = -0.1
    ddx3, da3, c43, q3 = prepared(doc)
    q3["C"]["d1_ok"] = True
    assert M.d1_node("C", ddx3, da3, c43, q3["C"], MODEL_OK)["reason"] == "c4_angle_without_web_da"


def numpy_theta_rms(angles: list[float], y: np.ndarray) -> float:
    th = np.radians(angles)
    f = 2.0 * np.pi * np.sin(th) * y
    return math.degrees(math.sqrt(np.trapezoid(th * th * f, th) / np.trapezoid(f, th)))


def test_d2_node_one_sided_and_values() -> None:
    ddx, da, c4, q = prepared()
    y = np.array([sum(AMP[s] * shape(a) for s in ("p", "d", "t")) for a in ANGLES])
    x = numpy_theta_rms(ANGLES, y)
    n = M.d2_node("C", ddx, da, c4, q["C"], dict(MODEL_OK, theta_rms_deg=x))
    assert n["evaluable"] and n["x"] == pytest.approx(x) and n["a"] == pytest.approx(0.30)
    assert n["n_angles"] == len(ANGLES) and not n["deviates"]
    n = M.d2_node("C", ddx, da, c4, q["C"], dict(MODEL_OK, theta_rms_deg=0.5 * x))
    assert n["deviates"] and n["one_sided_below"]
    n = M.d2_node(
        "C", ddx, da, c4, q["C"], dict(MODEL_OK, theta_rms_deg=2.0 * x)
    )  # model above: never
    assert n["d"] == pytest.approx(1.0) and not n["deviates"]
    assert not M.d2_node("C", ddx, da, c4, q["C"], dict(MODEL_OK, theta_rms_deg=None))["evaluable"]


def test_d2_fewer_than_four_common_angles() -> None:
    doc = synth_e1()
    t = next(t for t in doc["tables"] if t["subentry"] == "O2170179")  # C t DDX: drop two angles
    t["rows"] = [r for r in t["rows"] if r["angle_deg"] in (4.0, 7.0, 9.0)]
    ddx, da, c4, q = prepared(doc)
    q["C"]["d2_ok"] = True
    n = M.d2_node("C", ddx, da, c4, q["C"], MODEL_OK)
    assert not n["evaluable"] and n["reason"] == "fewer_than_4_common_angles"


def test_rule_sensitive_flag(monkeypatch: pytest.MonkeyPatch) -> None:
    ddx, da, c4, q = prepared()
    real = M._d1_stat

    def fake(tgt: str, ddx_: Any, da_: Any, c4_: Any, t_mid: float, rule: str) -> dict[str, Any]:
        s = real(tgt, ddx_, da_, c4_, t_mid, rule)
        return dict(s, x=0.25 if rule == "trapezoid" else 0.45)

    monkeypatch.setattr(M, "_d1_stat", fake)
    n = M.d1_node("C", ddx, da, c4, q["C"], dict(MODEL_OK, R=0.25))
    assert (
        n["deviates"] is False
        and n["histogram"]["deviates"] is True
        and n["rule_sensitive"] is True
    )


# --- outcomes -----------------------------------------------------------------------------------
def fake_nodes(flags: list[Any]) -> list[dict[str, Any]]:
    return [{"node": f"n{i}", "evaluable": f is not None, "deviates": bool(f), "d": 1.0, "threshold": 0.5}
            for i, f in enumerate(flags)]  # fmt: skip


@pytest.mark.parametrize(
    ("d1", "d2", "h1", "h2", "h5c"),
    [([True, True, False], [False, False, False], "FIRED", "NOT_FIRED", "H5 alone is admissible"),
     ([False, False, False], [True, True, None], "NOT_FIRED", "FIRED", "both FIRED: corrected together"),
     ([True, None, None], [False, None, None], "UNDETERMINED", "UNDETERMINED", "deferred"),
     ([True, False, None], [True, True, True], "NOT_FIRED", "FIRED", "both FIRED: corrected together")])  # fmt: skip
def test_outcome_rows(d1: list[Any], d2: list[Any], h1: str, h2: str, h5c: str) -> None:
    o = M.outcomes(fake_nodes(d1), fake_nodes(d2))
    assert o["hypothesis_status"] == {"H1": h1, "H2": h2}
    assert o["h5_reading_c11"] == {"C": h5c, "He": "DEFERRED", "O": "DEFERRED"}
    assert o["scope"] == "(12C only; 4He and 16O NOT_EVALUABLE)"
    assert o["per_hypothesis_projectile"]["H1"]["He"]["outcome"] == "NOT_EVALUABLE"


# --- load_model_values --------------------------------------------------------------------------
def d12(tmp_path: Path, mut: Any = None) -> tuple[Path, Path]:
    nodes = ["C+H@94.6", "C+C@94.6", "C+O@94.6"]
    tg = {"C+H@94.6": "H", "C+C@94.6": "C", "C+O@94.6": "O"}
    e1 = [{"node": n, "target": tg[n], "energy_mev_u": 94.6,
           "above_t_mid": {"model_R": 0.25 + i / 100, "model_alpha": {"count": 1, "sigma_mb": 1.0, "se_mb": 0.1},
                           "model_p": {"count": 2, "sigma_mb": 2.0, "se_mb": 0.1}}} for i, n in enumerate(nodes)]  # fmt: skip
    e2 = [{"node": n, "t_mid_mev_u": TM, "theta_rms_model_above_t_mid": {"theta_rms_deg": 7.0 + i, "n": 50}}
          for i, n in enumerate(nodes)]  # fmt: skip
    d1, d2 = {"report_only_12C": e1}, {"report_only_12C": e2}
    if mut:
        mut(d1, d2)
    p1, p2 = tmp_path / "d1.json", tmp_path / "d2.json"
    p1.write_text(json.dumps(d1))
    p2.write_text(json.dumps(d2))
    return p1, p2


def pin(monkeypatch: pytest.MonkeyPatch, p1: Path, p2: Path) -> None:
    monkeypatch.setattr(M, "D1_SHA", M.sha256_bytes(p1.read_bytes()))
    monkeypatch.setattr(M, "D2_SHA", M.sha256_bytes(p2.read_bytes()))


def test_load_model_values_ok_and_null(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    def nul(d1: Any, d2: Any) -> None:
        d1["report_only_12C"][0]["above_t_mid"]["model_R"] = None

    p1, p2 = d12(tmp_path, nul)
    pin(monkeypatch, p1, p2)
    m = M.load_model_values(p1, p2)
    assert (
        m["H"]["R"] is None
        and m["C"]["R"] == pytest.approx(0.26)
        and m["O"]["theta_rms_deg"] == 9.0
    )
    assert m["C"]["n_theta"] == 50


def test_load_model_values_pin_mismatch(tmp_path: Path) -> None:
    p1, p2 = d12(tmp_path)
    with pytest.raises(SystemExit) as e:
        M.load_model_values(p1, p2)
    assert e.value.code == 2


@pytest.mark.parametrize("mut", [
    lambda d1, d2: d1["report_only_12C"].pop(),
    lambda d1, d2: d1["report_only_12C"].append(copy.deepcopy(d1["report_only_12C"][0])),
    lambda d1, d2: d2["report_only_12C"][0].__setitem__("node", "C+X@94.6"),
    lambda d1, d2: d2["report_only_12C"][1].__setitem__("node", "C+H@94.6"),
    lambda d1, d2: d1["report_only_12C"][0].__setitem__("target", "O"),
    lambda d1, d2: d1["report_only_12C"][0].__setitem__("energy_mev_u", 95.0),
    lambda d1, d2: d2["report_only_12C"][2].__setitem__("t_mid_mev_u", TM + 1e-9),
    lambda d1, d2: d1["report_only_12C"][0]["above_t_mid"].pop("model_R"),
    lambda d1, d2: d2["report_only_12C"][0].pop("theta_rms_model_above_t_mid"),
    lambda d1, d2: d1["report_only_12C"][0]["above_t_mid"].__setitem__("model_R", "x"),
])  # fmt: skip
def test_load_model_values_refusals(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, mut: Any
) -> None:
    p1, p2 = d12(tmp_path, mut)
    pin(monkeypatch, p1, p2)
    with pytest.raises(SystemExit) as e:
        M.load_model_values(p1, p2)
    assert e.value.code == 2


# --- E1 validation, identity --------------------------------------------------------------------
def test_validate_e1_ok() -> None:
    assert M.validate_e1(synth_e1()) == []


@pytest.mark.parametrize("tweak", [
    lambda d: d["tables"].pop(),
    lambda d: d["tables"].append(copy.deepcopy(d["tables"][0])),
    lambda d: d["tables"][0].__setitem__("subentry", "O2170999"),
    lambda d: d["tables"][12]["units"].__setitem__("DATA", "B/SR/MEV/A"),
    lambda d: d["tables"][0]["units"].__setitem__("DATA", "B/SR/MEVA"),
    lambda d: d["tables"][12]["rows"].pop(),
    lambda d: d["tables"][0].__setitem__("reaction", "(6-C-12(6-C-12,X)1-H-2,,DA)"),
    lambda d: d["tables"][0].__setitem__("species", "d"),
    lambda d: d.__setitem__("source", "x"),
    lambda d: d["tables"][0]["rows"][0].__setitem__("source", "x"),
    lambda d: d.__setitem__("acquisition_sha256", "0" * 64),
    lambda d: d.pop("worker_attestation"),
    lambda d: d["tables"][0]["rows"][0].__setitem__("e_mev_u", 5.0),
])  # fmt: skip
def test_validate_e1_refusals(tweak: Any) -> None:
    assert M.validate_e1(synth_e1(tweak)) != []


def write_e1_set(tmp_path: Path, b_tweak: Any = None) -> tuple[Path, Path, Path]:
    a = synth_e1()
    b = synth_e1(b_tweak)
    b["reader"] = "B"
    e1 = dict(a)
    pa, pb, pe = tmp_path / "A.json", tmp_path / "B.json", tmp_path / "E1.json"
    pa.write_text(json.dumps(a))
    pb.write_text(json.dumps(b))
    pe.write_text(json.dumps(e1))
    return pe, pa, pb


def test_e1_check_cli_agree_and_disagree(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    pe, pa, pb = write_e1_set(tmp_path)
    assert M.main(["e1-check", "--e1", str(pe), "--reader-a", str(pa), "--reader-b", str(pb)]) == 0
    assert "identity AGREE" in capsys.readouterr().out

    def bump(d: dict[str, Any]) -> None:
        d["tables"][12]["rows"][3]["value"] += 1e-9

    pe, pa, pb = write_e1_set(tmp_path, bump)
    with pytest.raises(SystemExit) as e:
        M.main(["e1-check", "--e1", str(pe), "--reader-a", str(pa), "--reader-b", str(pb)])
    assert e.value.code == 2


def test_identity_only_in_one_reader() -> None:
    a, b = synth_e1(), synth_e1()
    b["reader"] = "B"
    assert M.identity_compare(a, b)["verdict"] == "AGREE"
    b["tables"][12]["rows"][0]["e_mev_u"] = 13.0
    r = M.identity_compare(a, b)
    assert r["verdict"] == "DISAGREE" and r["n_only_in_a"] == 1 and r["n_only_in_b"] == 1
    b = synth_e1()
    b["reader"] = "B"
    b["tables"][12]["rows"][0]["value_text"] = "1.0e0"
    r = M.identity_compare(a, b)
    assert r["verdict"] == "DISAGREE" and r["n_mismatches"] == 1


# --- evaluate / disposition end to end ----------------------------------------------------------
PLAN_TEXT = (
    "intro\n"
    + M.A14_HEADING
    + "\nbody of A-14\nNot a clinical claim.\n### A-14 clarification 1\ntail\n"
)
HEAD = "a" * 40


@pytest.fixture
def env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    pe, pa, pb = write_e1_set(tmp_path)
    p1, p2 = d12(tmp_path)
    pin(monkeypatch, p1, p2)
    plan = tmp_path / "plan.md"
    plan.write_text(PLAN_TEXT, encoding="utf-8")
    trig = tmp_path / "triggers.json"
    trig.write_text(json.dumps({"table_id": "d882c587abc", "rule_text_sha256": M.HASH_PINS["a11"], "hypothesis_status": {"H3": "NOT_FIRED", "H4": "FIRED", "H5": "FIRED"},
                                "per_hypothesis_projectile": {"H3": {}, "H4": {}, "H5": {}}}))  # fmt: skip
    sha = M.sha256_bytes(trig.read_bytes())
    monkeypatch.setattr(M, "TRIGGERS_B2_SHA", sha)
    monkeypatch.setattr(
        M, "hashed_texts", lambda p: dict(M.HASH_PINS, a13_expected=M.HASH_PINS["a13"])
    )
    state = {"code_sha": HEAD, "src_ionmc_tree": "b" * 40, "dirty": []}
    monkeypatch.setattr(M, "tree_state", lambda: dict(state))
    out = tmp_path / "out"
    monkeypatch.setattr(M, "OUT_DEFAULT", out)
    monkeypatch.setattr(M, "HOLD_FILE_DEFAULT", tmp_path / "hold" / "hold-disposition.json")
    args = ["evaluate", "--e1", str(pe), "--reader-a", str(pa), "--reader-b", str(pb), "--d1", str(p1),
            "--d2", str(p2), "--plan", str(plan), "--triggers-b2", str(trig)]  # fmt: skip
    return {"args": args, "out": out, "plan": plan, "state": state, "tmp": tmp_path, "pe": pe, "p1": p1,
            "p2": p2, "monkeypatch": monkeypatch}  # fmt: skip


def test_evaluate_writes_three_records(
    env: dict[str, Any], capsys: pytest.CaptureFixture[str]
) -> None:
    assert M.main(env["args"]) == 0
    out: Path = env["out"]
    recs = {
        n: json.loads((out / n).read_text())
        for n in ("d1-a14.json", "d2-a14.json", "triggers-a14.json")
    }
    for r in recs.values():
        assert (
            r["schema"] == "ionmc-v3009-b2-diag-1"
            and r["section"] == "a14"
            and r["code_sha"] == HEAD
        )
        assert (
            r["not_a_clinical_claim"] is True
            and r["footer"] == "Not a clinical claim."
            and r["seeds"] == []
        )
        assert "source" not in json.dumps(r) and r["attribution"] == M.ATTRIBUTION
        assert r["a14_text_sha256"] == M.sha256_bytes(
            M.plan_section_bytes(PLAN_TEXT, M.A14_HEADING)
        )
        assert r["inputs"]["d1_sha256"] == M.D1_SHA and r["rule_text_sha256"].startswith("9cafc625")
    t = recs["triggers-a14.json"]
    assert t["hypothesis_status"] == {
        "H1": "NOT_FIRED",
        "H2": "NOT_FIRED",
    }  # synthetic model R 0.25-0.27 vs x 0.25
    assert t["h5_reading_c11"]["C"] == "H5 alone is admissible" and t["scope"].startswith(
        "(12C only"
    )
    assert t["carried_h3_h5_from_b2_triggers"]["H4"]["hypothesis_status"] == "FIRED"
    assert set(t["records"]) == {"d1-a14.json", "d2-a14.json"}
    assert t["records"]["d1-a14.json"] == M.sha256_bytes((out / "d1-a14.json").read_bytes())
    assert (
        len(recs["d1-a14.json"]["nodes"]) == 3
        and recs["d1-a14.json"]["data_acquisitions"][0]["role"] == "evaluation"
    )
    assert "evaluate OK" in capsys.readouterr().out


@pytest.mark.parametrize("what", ["dirty", "plan", "rule", "triggers", "e1"])
def test_evaluate_refusals(env: dict[str, Any], what: str) -> None:
    mp: pytest.MonkeyPatch = env["monkeypatch"]
    if what == "dirty":
        env["state"]["dirty"] = ["src/ionmc/x.py"]
    elif what == "plan":
        env["plan"].write_text(PLAN_TEXT.replace("—", "-"), encoding="utf-8")
    elif what == "rule":
        mp.setattr(
            M,
            "hashed_texts",
            lambda p: dict(M.HASH_PINS, a13_expected=M.HASH_PINS["a13"], d5="0" * 64),
        )
    elif what == "triggers":
        mp.setattr(M, "TRIGGERS_B2_SHA", "0" * 64)
    else:
        doc = json.loads(env["pe"].read_text())
        doc["tables"].pop()
        env["pe"].write_text(json.dumps(doc))
    with pytest.raises(SystemExit) as e:
        M.main(env["args"])
    assert e.value.code == 2
    assert not (env["out"] / "triggers-a14.json").exists() or what == "e1"


def test_evaluate_refuses_inconsistent_e1(env: dict[str, Any]) -> None:
    doc = json.loads(env["pe"].read_text())
    t = next(t for t in doc["tables"] if t["subentry"] == "O2170177")
    t["rows"][0]["e_mev_u"] = t["rows"][1][
        "e_mev_u"
    ]  # duplicated (angle, energy) -> identity defect first
    env["pe"].write_text(json.dumps(doc))
    with pytest.raises(SystemExit) as e:
        M.main(env["args"])
    assert e.value.code == 2


def test_evaluate_defect_stop_negative_integral(env: dict[str, Any]) -> None:
    doc = json.loads(env["pe"].read_text())
    t = next(t for t in doc["tables"] if t["subentry"] == "O2170177")
    for r in t["rows"]:
        if (
            r["angle_deg"] == 9.0
        ):  # same sum (q = 1) but a negative tail above T_mid: I < 0, not a C4 angle
            r["value"] = (
                {12.5: 2.0, 17.5: 2.0, 22.5: 2.0, 27.5: -0.5, 32.5: -0.5}[r["e_mev_u"]]
                * AMP["p"]
                * shape(9.0)
            )
    env["pe"].write_text(json.dumps(doc))
    # reader A must match E1.tables: rewrite it too
    pa = env["tmp"] / "A.json"
    a = json.loads(pa.read_text())
    a["tables"] = doc["tables"]
    pa.write_text(json.dumps(a))
    pb = env["tmp"] / "B.json"
    b = json.loads(pb.read_text())
    b["tables"] = doc["tables"]
    pb.write_text(json.dumps(b))
    with pytest.raises(SystemExit) as e:
        M.main(env["args"])
    assert e.value.code == 3  # DEFECT_STOP exits 3, a refusal 2
    rec = json.loads((env["out"] / "triggers-a14.json").read_text())
    assert (
        rec["status"] == "DEFECT_STOP" and "hypothesis_status" not in rec and "nodes_d1" not in rec
    )
    d1 = json.loads((env["out"] / "d1-a14.json").read_text())
    assert d1["status"] == "DEFECT_STOP" and "nodes" not in d1


def disp_args(env: dict[str, Any], review: str = "REVIEW-" + "ab" * 16) -> list[str]:
    return ["disposition", "--review-id", review, "--plan", str(env["plan"])]


def test_disposition_writes_valid_record(env: dict[str, Any]) -> None:
    assert M.main(env["args"]) == 0
    assert M.main(disp_args(env)) == 0
    blob = (env["tmp"] / "hold" / "hold-disposition.json").read_bytes()
    rec = M.hold_disposition_load(blob)
    assert rec["disposition"] == "no_model_change" and rec["amendment_heading"] == M.A14_HEADING
    assert rec["amendment_text_sha256"] == M.sha256_bytes(
        M.plan_section_bytes(PLAN_TEXT, M.A14_HEADING)
    )
    assert rec["review_id"] == "REVIEW-" + "ab" * 16 and set(rec) == set(
        ["schema", "request_id", "response_sha256", "disposition", "amendment_heading", "amendment_text_sha256",
         "review_id", "recorded_at_utc"])  # fmt: skip
    with pytest.raises(SystemExit) as e:  # written once
        M.main(disp_args(env))
    assert e.value.code == 2


@pytest.mark.parametrize("what", ["review", "fired_h1", "fired_h2", "defect", "heading", "dup_heading",
                                  "plan_changed", "code_sha", "no_records"])  # fmt: skip
def test_disposition_refusals(env: dict[str, Any], what: str) -> None:
    review = "REVIEW-xyz" if what == "review" else "REVIEW-" + "cd" * 16
    if what != "no_records":
        assert M.main(env["args"]) == 0
    tp = env["out"] / "triggers-a14.json"
    if what in ("fired_h1", "fired_h2"):
        t = json.loads(tp.read_text())
        t["hypothesis_status"]["H1" if what == "fired_h1" else "H2"] = "FIRED"
        tp.write_text(json.dumps(t))
    elif what == "defect":
        t = json.loads(tp.read_text())
        t["status"] = "DEFECT_STOP"
        tp.write_text(json.dumps(t))
    elif what == "heading":
        env["plan"].write_text(PLAN_TEXT.replace("—", "-"), encoding="utf-8")
    elif what == "dup_heading":
        env["plan"].write_text(PLAN_TEXT + M.A14_HEADING + "\nagain\n", encoding="utf-8")
    elif what == "plan_changed":
        env["plan"].write_text(PLAN_TEXT.replace("body of A-14", "edited body"), encoding="utf-8")
    elif what == "code_sha":
        env["state"]["code_sha"] = "c" * 40
    with pytest.raises(SystemExit) as e:
        M.main(disp_args(env, review))
    assert e.value.code == 2
    assert not (env["tmp"] / "hold" / "hold-disposition.json").exists()


def test_clean_tree_allows_only_a14_record_paths(monkeypatch: pytest.MonkeyPatch) -> None:
    assert M._allowed_dirty(M.A14_REL + "/d1-a14.json")
    assert M._allowed_dirty(M.A14_REL + "/triggers-a14.json")
    assert not M._allowed_dirty(M.A14_REL + "/data/E1.json")
    assert not M._allowed_dirty(M.A14_REL + "/data/second-read/e1/reader-A/E1.json")
    assert not M._allowed_dirty(M.A14_REL + "/d1-a14-attempt-2.json")
    assert M._allowed_dirty(M.C3.HOLD_DISPOSITION_REL)
    assert not M._allowed_dirty("validation/results/nuclear/v3-009/b2/d1.json")
    monkeypatch.setattr(
        M, "tree_state", lambda: {"code_sha": HEAD, "src_ionmc_tree": "b" * 40, "dirty": ["x"]}
    )
    with pytest.raises(SystemExit):
        M.require_clean()


# --- clarification 3 and review items ----------------------------------------------------------
def test_tree_state_parses_dirty_inputs(monkeypatch: pytest.MonkeyPatch) -> None:
    porcelain = (f"?? {M.A14_REL}/data/E1.json\0 M {M.A14_REL}/d1-a14.json\0"
                 f"R  new.py\0old.py\0?? {M.C3.HOLD_DISPOSITION_REL}\0")  # fmt: skip

    def fake(*a: str) -> str:
        return porcelain if a[0] == "status" else "abc\n"

    monkeypatch.setattr(M, "_git", fake)
    assert M.tree_state()["dirty"] == [f"{M.A14_REL}/data/E1.json", "new.py"]


def test_evaluate_write_once_preserves_first_attempt(env: dict[str, Any]) -> None:
    assert M.main(env["args"]) == 0
    before = {n: (env["out"] / n).read_bytes() for n in M.OUTPUT_NAMES}
    with pytest.raises(SystemExit) as e:
        M.main(env["args"])
    assert e.value.code == 2
    assert before == {n: (env["out"] / n).read_bytes() for n in M.OUTPUT_NAMES}
    (env["out"] / "d2-a14.json").unlink()  # even a partial set blocks a repeat
    with pytest.raises(SystemExit) as e:
        M.main(env["args"])
    assert e.value.code == 2


def test_evaluate_dirty_input_refuses(env: dict[str, Any]) -> None:
    env["state"]["dirty"] = [f"{M.A14_REL}/data/E1.json"]
    with pytest.raises(SystemExit) as e:
        M.main(env["args"])
    assert e.value.code == 2
    assert not (env["out"] / "triggers-a14.json").exists()


def test_hashed_texts_use_five_helpers(monkeypatch: pytest.MonkeyPatch) -> None:
    for name, key in (("rule_text_sha256", "a11"), ("d5_rule_text_sha256", "d5"), ("a12_rule_text_sha256", "a12"),
                      ("a12r_rule_text_sha256", "a12r"), ("a13_rule_text_sha256", "a13")):  # fmt: skip
        monkeypatch.setattr(M, name, lambda p=None, k=key: M.HASH_PINS[k])
    assert M.hashed_texts(Path("x")) == dict(M.HASH_PINS, a13_expected=M.C3.A13_HASH_EXPECTED)
    assert M.C3.A13_HASH_EXPECTED == M.HASH_PINS["a13"]
    assert all(len(v) == 64 for v in M.HASH_PINS.values()) and len(M.TRIGGERS_B2_SHA) == 64


def test_evaluate_refuses_wrong_triggers_content(env: dict[str, Any]) -> None:
    trig = env["tmp"] / "triggers.json"
    t = json.loads(trig.read_text())
    t["table_id"] = "ffffffff"
    trig.write_text(json.dumps(t))
    env["monkeypatch"].setattr(M, "TRIGGERS_B2_SHA", M.sha256_bytes(trig.read_bytes()))
    with pytest.raises(SystemExit) as e:
        M.main(env["args"])
    assert e.value.code == 2


def test_disposition_cli_has_no_path_overrides(env: dict[str, Any]) -> None:
    for opt in ("--out", "--hold-file"):
        with pytest.raises(SystemExit) as e:
            M.main([*disp_args(env), opt, "x"])
        assert e.value.code == 2
    with pytest.raises(SystemExit) as e:
        M.main([*env["args"], "--out", "x"])
    assert e.value.code == 2


def test_disposition_binding_to_records(env: dict[str, Any]) -> None:
    assert M.main(env["args"]) == 0
    tp = env["out"] / "triggers-a14.json"
    good = tp.read_text()
    t = json.loads(good)
    t["hypothesis_status"]["H1"] = (
        "UNDETERMINED"  # NOT_FIRED recorded from nodes: re-derivation differs
    )
    tp.write_text(json.dumps(t))
    with pytest.raises(SystemExit) as e:
        M.main(disp_args(env))
    assert e.value.code == 2
    tp.write_text(good)
    d1 = env["out"] / "d1-a14.json"
    d1.write_text(d1.read_text() + " ")  # record bytes differ from the recorded sha256
    with pytest.raises(SystemExit) as e:
        M.main(disp_args(env))
    assert e.value.code == 2
    assert not (env["tmp"] / "hold" / "hold-disposition.json").exists()


def test_disposition_refuses_real_fired_row(env: dict[str, Any]) -> None:
    mp: pytest.MonkeyPatch = env["monkeypatch"]

    def fire(d1: Any, d2: Any) -> None:
        for e in d1["report_only_12C"]:
            e["above_t_mid"]["model_R"] = 0.9  # model far from x = 0.25 at every node

    p1, p2 = d12(env["tmp"], fire)
    pin(mp, p1, p2)
    assert M.main(env["args"]) == 0
    assert (
        json.loads((env["out"] / "triggers-a14.json").read_text())["hypothesis_status"]["H1"]
        == "FIRED"
    )
    with pytest.raises(SystemExit) as e:
        M.main(disp_args(env))
    assert e.value.code == 2


def test_record_has_per_angle_and_linear_species(env: dict[str, Any]) -> None:
    assert M.main(env["args"]) == 0
    d1 = json.loads((env["out"] / "d1-a14.json").read_text())
    n = d1["nodes"][1]
    assert [r["angle_deg"] for r in n["per_angle"]["p"]] == ANGLES
    assert set(n["per_angle"]["p"][0]) == {"angle_deg", "I", "u", "flags", "c4"}
    assert n["flags"] == [] and n["u_rel_linear_species"] == pytest.approx(0.2)
    assert n["u_rel"] == pytest.approx(math.hypot(0.1, 0.1))
    assert [r["I"] for r in n["histogram"]["per_angle"]["p"]][0] > 0
    d2 = json.loads((env["out"] / "d2-a14.json").read_text())
    assert d2["nodes"][1]["u_rel_linear_species"] >= d2["nodes"][1]["u_rel"]
    assert set(d1["table_flags"]) == set(M.EXPECTED)
    assert all(f["row_order_monotone"] for f in d1["table_flags"].values())


def test_hand_computed_sigma_and_d2_u_rel() -> None:
    ddx, da, c4, q = prepared()
    n = M.d1_node("C", ddx, da, c4, q["C"], MODEL_OK)
    th = np.radians(ANGLES)
    w = 2.0 * np.pi * np.sin(th) * np.array([shape(a) for a in ANGLES]) * (32.5 - TM)
    sig_p = 1000.0 * float(np.trapezoid(AMP["p"] * w, th))
    assert n["sigma_p_mb"] == pytest.approx(sig_p) and n["sigma_4he_mb"] == pytest.approx(
        sig_p / 4.0
    )
    assert n["u_p_mb"] == pytest.approx(0.1 * sig_p)
    m = M.d2_node("C", ddx, da, c4, q["C"], MODEL_OK)
    base = np.array([sum(AMP[s] * shape(a) for s in ("p", "d", "t")) for a in ANGLES]) * (32.5 - TM)
    uy = np.array([0.1 * math.sqrt(sum((AMP[s] * shape(a)) ** 2 for s in ("p", "d", "t"))) * (32.5 - TM)
                   for a in ANGLES])  # fmt: skip
    v0 = numpy_theta_rms(ANGLES, base)
    var = 0.0
    for k in range(len(ANGLES)):
        h = 1e-6 * base[k]
        y = base.copy()
        y[k] += h
        var += ((numpy_theta_rms(ANGLES, y) - v0) / h * uy[k]) ** 2
    assert m["u_rel"] == pytest.approx(math.sqrt(var) / v0, rel=1e-4)
    assert m["y_zero_angles"] == []


def test_tail_fraction_value() -> None:
    def mk(es: list[float]) -> list[dict[str, Any]]:
        return [row(a, e, 1.0, 0.0) for a in (4.0, 7.0) for e in es]

    ddx = {("C", "p"): mk([12.5, 22.5, 200.0, 300.0])}
    assert M._tail_fraction("C", "p", ddx, {}, set(), TM) == pytest.approx(50.0 / (300.0 - TM))


def test_qa2_c4_angle_is_failure_and_missing_da_fails_qa1() -> None:
    doc = synth_e1()
    next(t for t in doc["tables"] if t["subentry"] == "O2170092")["rows"][1][
        "value"
    ] = -0.5  # C p DA at 7 deg
    q = prepared(doc)[3]
    assert not q["C"]["qa2"]["p"]["pass"] and q["C"]["qa2"]["p"]["failures"][0]["c4"] is True
    assert not q["C"]["d1_ok"] and not q["C"]["d2_ok"]
    assert q["C"]["q"]["p"]["7"] < 0.0  # q is reported signed at C4 angles
    doc = synth_e1()
    next(t for t in doc["tables"] if t["subentry"] == "O2170092")[
        "rows"
    ].pop()  # no DA at 13 deg, not C4
    q = prepared(doc)[3]
    assert not q["C"]["qa1"]["p"]["pass"] and q["C"]["qa1"]["p"]["failures"][0]["q"] is None


def test_report_only_failures_never_gate(monkeypatch: pytest.MonkeyPatch) -> None:
    ddx, da, c4, q = prepared()

    def boom(rows: Any, t_mid: float) -> Any:
        raise M.DefectStop("two centres in histogram bin")

    monkeypatch.setattr(M, "energy_integral_hist", boom)
    n = M.d1_node("C", ddx, da, c4, q["C"], dict(MODEL_OK, R=0.25))
    assert n["evaluable"] and "not_computable" in n["histogram"] and n["rule_sensitive"] is None
    assert n["sensitivity_e0_95"]["evaluable"]
    n = M.d2_node("C", ddx, da, c4, q["C"], dict(MODEL_OK, theta_rms_deg=1.0))
    assert n["evaluable"] and "not_computable" in n["histogram"] and n["rule_sensitive"] is None
    monkeypatch.setattr(M, "_tail_fraction", lambda *a: (_ for _ in ()).throw(ValueError("x")))
    n = M.d1_node("C", ddx, da, c4, q["C"], dict(MODEL_OK, R=0.25))
    assert n["evaluable"] and "not_computable" in n["tail_fraction_above_250"]["p"]


def test_6_c_12_accepted_and_6_c_0_refused() -> None:
    assert M.validate_e1(synth_e1()) == []
    assert (
        M.validate_e1(
            synth_e1(lambda d: d["tables"][0].__setitem__("reaction", "(6-C-0(6-C-12,X)1-H-1,,DA)"))
        )
        != []
    )


def test_attribution_required_for_main_only() -> None:
    assert M.validate_e1(synth_e1(), main=True) == []
    old = synth_e1(
        lambda d: d.__setitem__("attribution", "EXFOR entry O2170 (IAEA-NDS exfor_master)")
    )
    assert M.validate_e1(old) == [] and M.validate_e1(old, main=True) != []
    assert M.validate_e1(synth_e1(lambda d: d.__setitem__("citation", "c")), main=True) != []
    assert M.CITATION.startswith(M.ATTRIBUTION) and M.CITATION.endswith(
        "Phys. Rev. C 89, 064615 (2014)."
    )


def test_e1_toplevel_must_match_reader_a(tmp_path: Path) -> None:
    pe, pa, pb = write_e1_set(tmp_path)
    doc = json.loads(pe.read_text())
    doc["parser_sha256"] = "1" * 64
    pe.write_text(json.dumps(doc))
    problems, _ = M.e1_problems(pe, pa, pb)
    assert any("top-level fields differ" in x for x in problems)


def test_table_flags_and_nonfinite() -> None:
    flags = M.table_flags(synth_e1())
    assert all(f["row_order_monotone"] for f in flags.values())
    assert (
        flags["O2170177"]["hist_grid_consistent"] is True
        and flags["O2170092"]["hist_grid_consistent"] is None
    )
    doc = synth_e1()
    t = next(t for t in doc["tables"] if t["subentry"] == "O2170177")
    t["rows"][0], t["rows"][1] = t["rows"][1], t["rows"][0]
    t["rows"][2]["e_err_mev_u"] = 3.0
    f = M.table_flags(doc)["O2170177"]
    assert f["row_order_monotone"] is False and f["hist_grid_consistent"] is False
    M.scan_nonfinite(synth_e1())
    doc = synth_e1()
    doc["tables"][12]["rows"][0]["value"] = float("nan")
    with pytest.raises(M.DefectStop):
        M.scan_nonfinite(doc)


def test_validate_e1_field_types_and_attestation() -> None:
    assert (
        M.validate_e1(synth_e1(lambda d: d["tables"][12]["rows"][0].__setitem__("value", "1.0")))
        != []
    )
    assert (
        M.validate_e1(synth_e1(lambda d: d["worker_attestation"].__setitem__("paths_read", [])))
        != []
    )


def test_t_mid_constant_and_pins() -> None:
    assert abs(M.t_mid_mev_per_u(94.6) - M.T_MID_C5) < 5e-7
    assert M.TABLE_ID_PREFIX == "d882c587"
