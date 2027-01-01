"""V3-009 S8b grader on SYNTHETIC summaries and records only (no real comparison).  Not a clinical
claim."""

from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from infrastructure.experiment_v3 import attest  # noqa: E402


def _mod(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


G = _mod("_v3009_grade_test", ROOT / "validation/scripts/nuclear/v3009_grade.py")
SY = _mod("_v3009_synth_for_grade", HERE / "_v3_009_synth.py")  # shared synthetic signed cache
O = G.O  # noqa: E741


# ----------------------------------------------------------------------------- fixtures
def idd_curve() -> np.ndarray:
    y = np.zeros(400)
    y[:300] = np.linspace(1.0, 3.0, 300)
    y[300:303] = (2.0, 1.0, 0.3)
    y[303:312] = 0.01  # a distal tail
    return y


def cons5_ok(n: int) -> dict[str, Any]:
    return {
        "within_bounds": True, "violations": [], "n_histories": n,
        "bounds": copy.deepcopy(G.FROZEN_STORED_BOUNDS),
        "counts": {k: 0 for k in (*G.COUNT_BOUNDS, *G.FROZEN_EXACT_ZERO)},
        "fractions": {**{k: 0.0 for k in G.COUNT_BOUNDS}, G.ENERGY_FRACTION: 1e-5},
    }  # fmt: skip


def set_count(s: dict[str, Any], key: str, count: int) -> None:
    """Set a counter (combined and shard 0, so the shard sums agree) and the consistent stored
    fractions (stored flags are left as they were)."""
    cs = s["counters_summary"]
    for c in (cs["combined"], *cs["per_shard"][:1]):
        c["counts"][key] = count
        if key in G.COUNT_BOUNDS:
            c["fractions"][key] = count / c["n_histories"]
    for c in cs["per_shard"][1:]:
        c["counts"][key] = 0
    if key in G.COUNT_BOUNDS:
        cs["combined"]["fractions"][key] = count / cs["combined"]["n_histories"]


def violate(s: dict[str, Any], frac: float = 0.0093) -> None:
    c = s["counters_summary"]["combined"]
    set_count(s, "partition_failure", round(frac * c["n_histories"]))
    c["within_bounds"] = False
    c["violations"] = ["partition_failure"]


def make_pair(case: int, *, s_val: float = 0.5, n: int = 3000, m: float = 0.01) -> tuple[Any, Any]:
    ion, _e = G.ALL_CASES[case]
    z_p = G.Z_P[ion]
    thin = case in G.THIN_CASES or case in G.BLIND_THIN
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
        "unit": f"case{case}", "n": n, "ion": ion, "nuclear": True, "control": "none",
        "e_per_u": G.ALL_CASES[case][1],
        "r80_mm": r80, "r20_mm": r20, "r20_minus_r80_mm": width, "r80_batch_se_mm": 0.01,
        "idd_mev_per_primary_1mm": y.tolist(),
        "tail_fractions_r80_plus_1_to_10cm": O.tail_fractions(O.centres(400, 1.0), y, r80),
        "fluence_per_z_2mm": flu, "survival_primary_zp": [s_val] * nz,
        "lateral_second_moment_mm2_z1_z2_at_0p5_0p95_r80": {"1": [25.0, 25.0], "2": [16.0, 16.0]},
        "sr1": {"M_estimate": m},
        "counters_summary": {
            "combined": cons5_ok(n),
            "per_shard": [cons5_ok(n // 2), cons5_ok(n - n // 2)],
        },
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
        t["point"]["thin_partial_pa"] = dict(t["point"]["thin_partial"])
        t["point"]["thin_partial_pv"] = dict(t["point"]["thin_partial"])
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


def discriminating(nm: str, s: dict[str, Any]) -> None:
    """Make a negative control differ from TOPAS enough to FAIL its row (a power check)."""
    kind = nm.split("-")[0]
    if kind == "att":
        s["survival_primary_zp"] = [0.5**1.3] * 200
    elif kind == "buildz":
        s["fluence_per_z_2mm"]["1"] = [10.0] * 200
    elif kind == "dist":
        s["idd_mev_per_primary_1mm"][312:350] = [0.5] * 38
    elif kind == "lat":
        s["lateral_second_moment_mm2_z1_z2_at_0p5_0p95_r80"]["1"] = [400.0, 400.0]
    elif kind == "tdfulln":
        s["r80_mm"] += 3.0
    elif kind == "thinctl":
        s["fluence_per_z_2mm"][str(G.Z_P[s["ion"]] - 1)][-1] = 0.9


def controls_fail(nm: str, s: dict[str, Any]) -> None:
    if nm in G.CONTROLS:
        discriminating(nm, s)


NOTE2: dict[str, Any] = {
    "evidence_sha": "e2" * 20, "sealing_head_sha": "5e" * 20, "seal_manifest_commit": "a1" * 20,
    "seal_review_id": "rev-2", "seal_review_head": "b2" * 20, "validation_id": "val-2",
    "campaign": 2,
}  # fmt: skip


KEY = attest.generate_keypair()
TRUST = {"reference-runner": {KEY.key_id: KEY.public_key.hex()}}
SMOKE_RID = ""


@pytest.fixture(autouse=True)
def _trust(monkeypatch: pytest.MonkeyPatch, request: pytest.FixtureRequest) -> None:
    """The synthetic-record tests (hand-written signed run records; they test the grading logic and
    the cheap pre-checks) skip the regeneration step; every ``test_c2_regen*`` test runs the REAL
    regeneration (``c2_regenerate``) on a cache built by the records module.  Synthetic trees carry
    their own manifest and note, so all tests but ``test_fx40*`` / ``test_fx41*`` also skip the
    comparison with the pinned seal."""
    if not request.node.name.startswith(("test_fx40", "test_fx41")):
        monkeypatch.setattr(G, "require_sealed_manifest_c2", lambda raw, note: None)
    if request.node.name.startswith("test_c2_regen"):
        monkeypatch.setattr(G, "c2_trust", lambda: SY.TRUST)
    else:
        monkeypatch.setattr(G, "c2_trust", lambda: TRUST)

        def tree(
            results: Path, name: str
        ) -> dict[str, bytes]:  # the synthetic tree as its snapshot
            return {p.relative_to(results).as_posix(): p.read_bytes()
                    for p in (results / name).rglob("*") if p.is_file()}  # fmt: skip

        monkeypatch.setattr(G, "c2_regenerate", lambda results, index: tree(results, "topas-c2"))
        monkeypatch.setattr(G, "c1_regenerate", lambda results: tree(results, "topas"))


def c2_run_id(case: int, part: int) -> str:
    cfg = G._digest({"case": case, "part": part})
    return f"REF-{cfg[:20]}-{part:08x}"


def c2_log(part: int) -> dict[str, Any]:
    return {"g4exception_blocks": 2 + part, "g4exception_by_id": {"had012": 2 + part},
            "killed_or_stuck_lines": 0, "histories_reported": 5000}  # fmt: skip


def write_c2_records(res: Path) -> None:
    """``topas-c2/``: the 37-entry index, 37 signed per-run records bound to a synthetic frozen
    manifest, the PA smoke record bound to the smoke run, the case and report-only records."""
    top = res / "topas-c2"
    (top / "runs").mkdir(parents=True)
    (top / "report-only").mkdir()
    bind = {"campaign": 2, "seal": NOTE2}
    entries: list[dict[str, Any]] = []
    bundles: dict[str, Any] = {}
    for (c, p), role in sorted(G.c2_expected_map().items()):
        rid = c2_run_id(c, p)
        name = f"v3009c2-{c}-p{p}"
        bf = {
            f: hashlib.sha256(f"{name}/{f}".encode()).hexdigest()
            for f in ("case.json", "input.txt")
        }
        bundles[name] = bf
        work = {f: {"sha256": hashlib.sha256(f.encode()).hexdigest(), "bytes": 10}
                for f in sorted(G.c2_expected_outputs(c))}  # fmt: skip
        rec = attest.sign_record({
            "schema_version": 3, "run_id": rid, "code_sha": "c" * 40,
            "configuration_id": G._digest({"case": c, "part": p}), "engine": "topas",
            "task_id": "v3-009", "succeeded": True, "exit_code": 0, "timed_out": False,
            "missing_outputs": [], "seconds": 12.5, "started_at": "2026-12-07T10:00:00+00:00",
            "finished_at": "2026-12-07T10:00:12+00:00", "output_files_sha256": G._digest(work),
            "output_count": len(work),
        }, KEY, "reference-runner")  # fmt: skip
        log = c2_log(p)
        (top / f"runs/{rid}.json").write_text(json.dumps({
            "transfer_files": {f"work/{k}": v for k, v in work.items()},
            "work_sha256": G._digest(work), "bundle": name, "bundle_files": bf, "log": log,
            "record": rec,
        }))  # fmt: skip
        entries.append({
            "case": c, "part": p, "run_id": rid, "role": role, "log": log,
            **{k: rec[k] for k in G.C2_RUN_FIELDS},
        })  # fmt: skip
        if role == "pa-smoke":
            smoke = {
                **bind, "schema": "s", "case": c, "part": p, "run_id": rid,
                "code_sha": rec["code_sha"], "configuration_id": rec["configuration_id"],
                "work_sha256": G._digest(work), "bundle": name, "histories": 1000,
                "frozen_bundle_set_digest": "d" * 64, "bitwise_equal": True,
                "scorers": {"z1": {"bitwise_equal": True}},
                "verdict": "PASS",
            }  # fmt: skip
    (res / G.C2_MANIFEST).write_text(
        json.dumps({"bundle_set_digest": "d" * 64, "bundles": bundles, "campaign": 2})
    )
    (top / "pa-smoke.json").write_text(json.dumps(smoke))
    (top / "index.json").write_text(json.dumps(
        {**bind, "runs": entries, "frozen_bundle_set_digest": "d" * 64}
    ))  # fmt: skip

    def group(c: int, role: str) -> dict[str, Any]:
        runs = sorted((e for e in entries if e["case"] == c and e["role"] == role),
                      key=lambda e: e["part"])  # fmt: skip
        return {"run_ids": [e["run_id"] for e in runs], "histories_per_part": 5000,
                "n_total": 20000,
                "log_totals": G.c2_log_totals([e["log"] for e in runs])}  # fmt: skip

    for c in G.BLIND_CASES:
        _s, t = make_pair(c)
        (top / f"case-{c}.json").write_text(json.dumps({**t, **bind, **group(c, "evidence")}))
    for c in G.THIN_CASES:
        _s, t = make_pair(c)
        (top / f"report-only/case-{c}.json").write_text(json.dumps(
            {**bind, "case": c, "point": t["point"], "report_only": True, **group(c, "report-only")}
        ))  # fmt: skip


def write_tree(root: Path, mutate: Any = None, c2: bool = False,
               real: tuple[Path, dict[str, str]] | None = None) -> Path:  # fmt: skip
    """Synthetic sealed summaries (cases 1-13 + the 14 controls; with ``c2`` also the blind cases
    16-21, ``topas-c2/`` and the campaign-2 seal fields), manifest and TOPAS records."""
    res = root / "results"
    (res / "topas").mkdir(parents=True)
    digests, index_runs = {}, []
    table = G.ALL_CASES if c2 else G.CASES
    names: dict[str, tuple[int, str | None]] = {f"case{c}": (c, None) for c in table}
    names |= {k: (v[1], k) for k, v in G.CONTROLS.items()}
    for nm, (case, ctl) in names.items():
        s, _t = make_pair(case)
        s["unit"] = nm
        if ctl and ctl.split("-")[0] == "tdfulln":
            s.pop("counters_summary")
            s["nuclear"] = False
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
    man: dict[str, Any] = {"digests": digests}
    if c2 and real is not None:  # topas-c2/ is the records module's regeneration of the real cache
        SY.REC.write_records(real[1], res / "topas-c2")
        shutil.rmtree(res / "topas")  # topas/ is the records module's campaign-1 regeneration
        shutil.copytree(real[0] / C1_DIR, res / "topas")
        shutil.copy(real[0] / C1_RUNS, res / G.C1_RUNS_FILE)
        (res / G.C2_MANIFEST).write_bytes(SY.FROZEN_C2)
        man |= {"seal_sha": SY.NOTE2["sealing_head_sha"], "evidence_sha": SY.NOTE2["evidence_sha"]}
    elif c2:
        write_c2_records(res)
        man |= {"seal_sha": NOTE2["sealing_head_sha"], "evidence_sha": NOTE2["evidence_sha"]}
    (res / "seal-manifest.json").write_text(json.dumps(man))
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


def test_cons5_is_recomputed_against_frozen_thresholds_not_trusted() -> None:
    a, _ = make_pair(1)
    b, _ = make_pair(2)  # n = 3000
    assert G.cons5({"case1": a, "case2": b})["verdict"] == "PASS"
    cb = b["counters_summary"]["combined"]
    # stored within_bounds / violations claim "fine" but the count exceeds the frozen bound
    set_count(b, "partition_failure", 28)  # 28 / 3000 = 0.93 %
    st = G.unit_status(b)
    assert st["within_bounds"] is False and st["violations"] == ["partition_failure"]
    assert st["stored_within_bounds"] is True and st["stored_violations"] == []
    assert G.cons5({"case1": a, "case2": b})["verdict"] == "FAIL"
    set_count(b, "partition_failure", 0)
    n = cb["n_histories"]
    for key in G.COUNT_BOUNDS:  # at the bound passes; one count more fails (counts, not fractions)
        at = math.floor(G.FROZEN_BOUNDS[key] * n)
        set_count(b, key, at)
        assert G.unit_status(b)["within_bounds"] is True, key
        set_count(b, key, at + 1)
        assert G.unit_status(b)["violations"] == [key], key
        set_count(b, key, 0)
    cb["fractions"][G.ENERGY_FRACTION] = 1e-4  # no count: the stored value is used
    assert G.unit_status(b)["within_bounds"] is True
    cb["fractions"][G.ENERGY_FRACTION] = 1.0001e-4
    assert G.unit_status(b)["violations"] == [G.ENERGY_FRACTION]
    for bad in (float("nan"), -1e-6, float("inf")):  # must be finite and non-negative
        cb["fractions"][G.ENERGY_FRACTION] = bad
        with pytest.raises(G.GradeError, match="finite non-negative"):
            G.unit_status(b, "case2")
    cb["fractions"][G.ENERGY_FRACTION] = 1e-5
    for key in G.FROZEN_EXACT_ZERO:  # exactly zero, on the counts
        set_count(b, key, 1)
        assert G.unit_status(b)["violations"] == [key]
        set_count(b, key, 0)
    cb["counts"].pop("fragment_untabulated")  # a missing counter is a violation
    assert G.unit_status(b)["violations"] == ["fragment_untabulated:missing"]
    set_count(b, "fragment_untabulated", 0)
    cb["bounds"]["partition_failure"] = 1.0  # a loosened stored bound is refused outright
    with pytest.raises(G.GradeError, match="stored CONS-5 bounds differ from the frozen bounds"):
        G.unit_status(b, "case2")
    assert G.FROZEN_BOUNDS == {
        "generation_cap_overflow": 1e-3, "fragment_above_domain": 1e-4,
        "fragment_untabulated": 1e-4, "partition_failure": 1e-4,
        "fragment_above_domain_energy_fraction": 1e-4,
    }  # fmt: skip
    assert G.FROZEN_EXACT_ZERO == ("queue_overflow", "genealogy_overflow")


def test_combined_counters_must_match_the_summary_n_and_the_shards() -> None:
    """Regression: n = 3000 with combined n_histories = 1e6, partition_failure = 100 and a
    self-consistent stored fraction 1e-4 (inside the bound) must be refused."""
    s, _ = make_pair(4)
    c = s["counters_summary"]["combined"]
    c["n_histories"] = 1_000_000
    c["counts"]["partition_failure"] = 100
    c["fractions"]["partition_failure"] = 100 / 1_000_000  # = 1e-4: self-consistent, within bound
    with pytest.raises(G.GradeError, match=r"n_histories 1000000 differs from the summary's"):
        G.unit_status(s, "case4")
    with pytest.raises(G.GradeError, match="differs from the summary's"):
        G.gate_units({"case4": s})
    s, _ = make_pair(4)  # shards: n and counts must sum to the combined values
    s["counters_summary"]["per_shard"][0]["n_histories"] += 1
    with pytest.raises(G.GradeError, match="per-shard n_histories do not sum"):
        G.unit_status(s, "case4")
    s, _ = make_pair(4)
    s["counters_summary"]["per_shard"][1]["counts"]["queue_overflow"] = 1
    with pytest.raises(G.GradeError, match="per-shard counts of queue_overflow do not sum"):
        G.unit_status(s, "case4")
    s, _ = make_pair(4)
    s["n"] = 3001
    with pytest.raises(G.GradeError, match="differs from the summary's"):
        G.unit_status(s, "case4")
    s, _ = make_pair(4)
    s["counters_summary"]["per_shard"] = []  # no per-shard counters: only the n check applies
    assert G.unit_status(s)["within_bounds"] is True


def test_stored_fractions_must_agree_with_counts_and_n_histories() -> None:
    """Regression: partition_failure = 100 with n = 3000 and a stored fraction 0 is caught."""
    s, _ = make_pair(4)
    c = s["counters_summary"]["combined"]
    set_count(s, "partition_failure", 100)
    c["fractions"]["partition_failure"] = 0.0  # the stored fraction claims 0
    with pytest.raises(G.GradeError, match=r"stored fraction partition_failure = 0.0 differs from"):
        G.unit_status(s, "case4")
    with pytest.raises(G.GradeError, match="differs from"):
        G.gate_units({"case4": s})
    c["fractions"]["partition_failure"] = 100 / 3000 * (1 + 1e-13)  # within 1e-12 relative: agrees
    assert G.unit_status(s)["violations"] == ["partition_failure"]
    c["fractions"]["partition_failure"] = 100 / 3000 * (1 + 1e-9)
    with pytest.raises(G.GradeError, match="differs from"):
        G.unit_status(s, "case4")
    c["fractions"]["partition_failure"] = 100 / 3000
    for bad_n in (0, -5, 3000.0, True, None):
        c["n_histories"] = bad_n
        with pytest.raises(G.GradeError, match="not a positive integer"):
            G.recompute_violations(c, "case4")
    c["n_histories"] = 3000
    for bad_count in (-1, 2.5, True, float("nan")):
        c["counts"]["partition_failure"] = bad_count
        with pytest.raises(G.GradeError, match="not a non-negative integer"):
            G.recompute_violations(c, "case4")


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
def test_non_discriminating_controls_never_give_a_pass(tmp_path: Path) -> None:
    """Identical controls do not fail: ATT -> NOT PROVEN + STOP, LAT-FRAG -> report, others NOT
    PROVEN (point differences stay recorded); a FAIL stays a FAIL."""
    res = write_tree(tmp_path)
    main = G.run_main(res, tmp_path / "grading")
    assert main["row_control_ok"] == {r: False for r in (*G.ROWS, "thin")}
    assert len(main["controls_not_failing"]) == 14
    assert main["stop_flags"] and main["lat_frag_becomes_report"] is True
    for row, ions in main["rows"].items():
        for ion, v in ions.items():
            want = "report" if row == "lat_frag" else G.NOT_PROVEN
            assert v["verdict"] == want and all(v["cases"].values()), (row, ion)
    # a row that FAILS still reports FAIL (the control does not rescue or hide it)
    bad = write_tree(
        tmp_path / "f", lambda nm, s: s.update(r80_mm=s["r80_mm"] + 9) if nm == "case1" else None
    )
    assert G.run_main(bad, tmp_path / "g2")["rows"]["td_full_n"]["He"]["verdict"] == "FAIL"


def test_controls_per_row_each_failing_row_is_proven_independently(tmp_path: Path) -> None:
    only = {"buildz-He", "buildz-C", "buildz-O"}  # only the BUILD-Z controls discriminate

    res = write_tree(tmp_path, lambda nm, s: discriminating(nm, s) if nm in only else None)
    main = G.run_main(res, tmp_path / "grading")
    assert main["row_control_ok"]["build_z"] is True
    assert all(v["verdict"] == "PASS" for v in main["rows"]["build_z"].values())
    assert all(v["verdict"] == G.NOT_PROVEN for v in main["rows"]["dist"].values())
    # one non-failing control of a row spoils it
    res2 = write_tree(
        tmp_path / "b", lambda nm, s: discriminating(nm, s) if nm == "dist-C" else None
    )
    assert G.run_main(res2, tmp_path / "g2")["row_control_ok"]["dist"] is False


def test_main_heldout_report_determinism_write_once_and_evidence_class(tmp_path: Path) -> None:
    res = write_tree(tmp_path, controls_fail)
    out = tmp_path / "grading"
    with pytest.raises(G.GradeError, match="needs the committed main.json"):
        G.run_heldout(res, out)
    main = G.run_main(res, out)
    assert sorted(map(int, main["cases"])) == [1, 2, 3, 4, 5, 6, 7, 11, 12, 13]
    assert sorted(main["controls"]) == sorted(G.CONTROLS)
    assert all(c["failed"] for c in main["controls"].values())
    assert main["stop_flags"] == [] and main["lat_frag_becomes_report"] is False
    assert all(main["row_control_ok"].values())
    assert main["rows"]["td_full_n"]["He"]["verdict"] == "PASS"
    assert main["rows"]["lat_frag"]["C"]["verdict"] == "PASS"
    assert main["rows"]["thin"]["O"]["cases"] == {"13": True}
    assert main["rows"]["td_full_n"]["C"]["counts_as_blind_evidence"] is True
    assert main["cons5"]["verdict"] == "PASS" and "digest" in main
    assert "NaN" not in (out / "main.json").read_text()
    # deterministic: a second grading into a fresh directory is byte-identical
    G.run_main(res, tmp_path / "again")
    assert (tmp_path / "again/main.json").read_bytes() == (out / "main.json").read_bytes()
    held = G.run_heldout(res, out)
    assert sorted(map(int, held["cases"])) == [8, 9, 10] and held["main_digest"] == main["digest"]
    assert (
        held["controls"]["see"] == "main.json" and held["row_control_ok"] == main["row_control_ok"]
    )
    # evidence class: TD-FULL-N and ATT at 8-10 are seen-reference; the rest is blind
    for c in ("8", "9", "10"):
        ec = held["cases"][c]["evidence_class"]
        assert ec["td_full_n"] == ec["att"] == G.SEEN_CLASS
        assert {ec[r] for r in ("build_z", "dist", "lat_frag")} == {"blind"}
    assert all(
        v["counts_as_blind_evidence"] is (row not in ("td_full_n", "att"))
        for row, ions in held["rows"].items()
        for v in ions.values()
    )
    assert all(
        g["evidence_class"][r] == "blind"
        for g in main["cases"].values()
        for r in g["evidence_class"]
    )
    text = G.report(out)
    assert "## main" in text and "## heldout" in text and "case 9" in text
    assert "SEEN-REFERENCE (not blind evidence)" in text and G.SEEN_CLASS in text
    # a FAIL is never overwritten: a different re-grade of an existing record refuses
    worse = write_tree(
        tmp_path / "w",
        lambda nm, s: (
            controls_fail(nm, s),
            s.update(r80_mm=s["r80_mm"] + 9) if nm == "case1" else None,
        ),
    )
    with pytest.raises(G.GradeError, match="write-once"):
        G.run_main(worse, out)
    # held-out refuses when the committed main.json was altered after it was written
    rec = json.loads((out / "main.json").read_text())
    rec["rows"]["td_full_n"]["He"]["verdict"] = "FAIL"
    (tmp_path / "other").mkdir()
    (tmp_path / "other/main.json").write_text(json.dumps(rec))
    with pytest.raises(G.GradeError, match="digest does not match"):
        G.run_heldout(res, tmp_path / "other")


def test_heldout_inherits_non_discriminating_controls_from_main_json(tmp_path: Path) -> None:
    res = write_tree(tmp_path)  # controls identical to TOPAS: main.json records them as not failing
    out = tmp_path / "grading"
    main = G.run_main(res, out)
    assert not any(main["row_control_ok"].values())
    held = G.run_heldout(res, out)
    for row, ions in held["rows"].items():
        for v in ions.values():
            assert v["verdict"] == (G.NOT_PROVEN if row != "lat_frag" else "report")
    assert held["stop_flags"] == main["stop_flags"]
    # the booleans are recomputed from main["controls"]: the stored row_control_ok is not read
    rec = {k: v for k, v in main.items() if k not in ("row_control_ok", "controls_not_failing")}
    assert G.grade(res, "heldout", rec)["row_control_ok"] == main["row_control_ok"]
    # main.json without the control outcomes cannot license a held-out result
    rec = {k: v for k, v in main.items() if k not in ("controls", "digest")}
    with pytest.raises(G.GradeError, match="control outcomes recorded in main.json"):
        G.grade(res, "heldout", rec)
    with pytest.raises(G.GradeError, match="control outcomes recorded in main.json"):
        G.grade(res, "heldout", None)


def _reseal(res: Path, name: str) -> None:
    """Rewrite the seal manifest so that it agrees with the (altered) summary on disk."""
    man = json.loads((res / "seal-manifest.json").read_text())
    man["digests"][f"summary/{name}"] = hashlib.sha256((res / name).read_bytes()).hexdigest()
    (res / "seal-manifest.json").write_text(json.dumps(man))


def test_heldout_refuses_a_stale_or_altered_main_json(tmp_path: Path) -> None:
    res = write_tree(tmp_path, controls_fail)
    out = tmp_path / "grading"
    main = G.run_main(res, out)
    # (1) a control summary changes after main.json was written (and the seal manifest is made
    # consistent with it): main.json's recorded input digest no longer equals the tree
    p = res / "summary-att-C.json"
    s = json.loads(p.read_text())
    s["survival_primary_zp"] = [0.5] * 200  # the control now passes (not discriminating)
    p.write_text(json.dumps(s))
    _reseal(res, "summary-att-C.json")
    with pytest.raises(G.GradeError, match=r"main.json is stale: .*summary-att-C.json"):
        G.run_heldout(res, out)
    # ... also when main.json is rewritten with a recomputed self digest over the stale content
    stale = G.with_digest({k: v for k, v in main.items() if k != "digest"})
    (out / "main.json").write_text(G.dumps(stale))
    with pytest.raises(G.GradeError, match="main.json is stale"):
        G.run_heldout(res, out)
    assert not (out / "heldout.json").exists()
    # (2) a TOPAS input changed (case file bytes differ from the recorded digest)
    res2 = write_tree(tmp_path / "b", controls_fail)
    out2 = tmp_path / "grading2"
    G.run_main(res2, out2)
    (res2 / "topas/case-4.json").write_text((res2 / "topas/case-4.json").read_text() + " ")
    with pytest.raises(G.GradeError, match=r"main.json is stale: .*topas/case-4.json"):
        G.run_heldout(res2, out2)
    # (3) main.json altered in its recorded control outcomes with a recomputed self digest,
    # inputs unchanged: the outcomes recomputed from the tree differ -> refused
    res3 = write_tree(tmp_path / "c")  # the controls do not fail in this tree
    out3 = tmp_path / "grading3"
    m3 = G.run_main(res3, out3)
    forged = {k: v for k, v in m3.items() if k != "digest"}
    for v in forged["controls"].values():
        v["failed"] = True  # claims every control failed
    (out3 / "main.json").write_text(G.dumps(G.with_digest(forged)))
    with pytest.raises(G.GradeError, match="recomputed control outcomes differ"):
        G.run_heldout(res3, out3)
    # (4) a main.json that records no digest of a control summary
    res4 = write_tree(tmp_path / "d")
    out4 = tmp_path / "grading4"
    m4 = G.run_main(res4, out4)
    short = {k: v for k, v in m4.items() if k != "digest"}
    short["input_digests"] = {
        k: v for k, v in short["input_digests"].items() if k != "summary-buildz-O.json"
    }
    (out4 / "main.json").write_text(G.dumps(G.with_digest(short)))
    with pytest.raises(G.GradeError, match="main.json is stale"):
        G.run_heldout(res4, out4)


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
    s.pop("counters_summary")  # a nuclear-ON unit without counters is out of the gate
    assert G.unit_status(s) == {"has_counters": False, "within_bounds": False,
                                "violations": ["no_counters"], "nuclear_off": False}  # fmt: skip
    with pytest.raises(G.GradeError, match=r"case4 \(1 violation"):
        G.gate_units({"case4": s})
    assert G.NUCLEAR_OFF_UNITS == {"tdfulln-C", "tdfulln-O"}
    off = {**s, "unit": "tdfulln-C", "nuclear": False, "control": "none"}  # the frozen units
    assert G.unit_status(off) == {"has_counters": False, "within_bounds": None, "violations": [],
                                  "nuclear_off": True}  # fmt: skip
    G.gate_units({"tdfulln-C": off})
    nameless = {k: v for k, v in off.items() if k != "unit"}
    for bad_off in (
        {**off, "control": "sigma_r_x1p10"}, {**off, "nuclear": True}, {**off, "unit": "case4"},
        {**off, "unit": "att-C"}, {**off, "unit": "tdfulln-He"}, nameless,
    ):  # fmt: skip
        assert G.unit_status(bad_off)["within_bounds"] is False  # name AND nuclear off AND none
    relabeled = {**s, "unit": "case4", "nuclear": False, "control": "none"}  # case relabeled off
    with pytest.raises(G.GradeError, match=r"case4 \(1 violation"):
        G.gate_units({"case4": relabeled})
    bad, _ = make_pair(2)
    violate(bad)
    with pytest.raises(G.GradeError, match=r"evidence failed closed.*case2 \(1 violation"):
        G.gate_units({"case2": bad, "tdfulln-C": off})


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
        if nm == "case3":  # stored flags lie: count above the bound, stored says fine
            set_count(s, "generation_cap_overflow", 30)  # 1 % > 0.1 %
        if nm == "att-He":  # a nuclear-ON unit without counters is a violation, not "n/a"
            s.pop("counters_summary")

    res = write_tree(tmp_path, mut)
    import shutil

    shutil.rmtree(res / "topas")  # the cons5 command must not need (or read) any TOPAS record
    rec = G.run_cons5(res, tmp_path / "grading")
    assert rec["verdict"] == "FAIL"
    assert rec["units_violating"] == ["att-He", "buildz-O", "case2", "case3"]
    assert rec["n_units"] == 27
    assert rec["units_without_counters_nuclear_off"] == ["tdfulln-C", "tdfulln-O"]
    assert rec["units"]["case2"]["violations"] == ["partition_failure"]
    assert rec["units"]["case3"]["violations"] == ["generation_cap_overflow"]
    assert rec["units"]["case3"]["stored_within_bounds"] is True  # reported, not trusted
    assert rec["units"]["att-He"]["violations"] == ["no_counters"]
    assert rec["units"]["case1"]["within_bounds"] is True and rec["units"]["case1"]["per_shard"]
    assert rec["max_fraction_by_counter"]["partition_failure"]["unit"] == "case2"
    assert rec["frozen_bounds"] == G.FROZEN_STORED_BOUNDS and "digest" in rec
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
    loose = write_tree(
        tmp_path / "l",
        lambda nm, s: s["counters_summary"]["combined"]["bounds"].update(partition_failure=1.0)
        if nm == "case5" else None,
    )  # fmt: skip
    with pytest.raises(G.GradeError, match="stored CONS-5 bounds differ"):
        G.run_cons5(loose, tmp_path / "lg")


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


# ----------------------------------------------------------------------------- campaign 2
SENTINEL = 0.987654321  # a distinctive blind TOPAS value that must never be printed


def _all_c2(tmp_path: Path, mutate: Any = None, **kw: Any) -> tuple[Path, Path]:
    res = write_tree(
        tmp_path, lambda nm, s: (controls_fail(nm, s), mutate and mutate(nm, s)), c2=True, **kw
    )
    return res, tmp_path / "grading"


def test_c2_outputs_are_new_files_and_c1_records_untouched(tmp_path: Path) -> None:
    res, out = _all_c2(tmp_path)
    out.mkdir()
    sentinels = {n: f"frozen {n}\n".encode() for n in ("cons5.json", "thin-he.json", "main.json")}
    for n, b in sentinels.items():
        (out / n).write_bytes(b)
    G.run_cons5(res, out, 2, NOTE2)
    main = G.run_main(res, out, 2, NOTE2)
    held = G.run_heldout(res, out, 2, NOTE2)
    blind = G.run_blind(res, out, NOTE2)
    for n in ("cons5-c2.json", "main-c2.json", "heldout-c2.json", "blind-c2.json"):
        rec = json.loads((out / n).read_text())
        assert rec["schema"] == "ionmc-v3009-grading-c2-1" and rec["campaign"] == 2, n
        assert rec["seal"] == NOTE2 and "digest" in rec, n
    assert {n: (out / n).read_bytes() for n in sentinels} == sentinels  # campaign 1 untouched
    assert sorted(map(int, main["cases"])) == [1, 2, 3, 4, 5, 6, 7, 11, 12, 13]
    assert sorted(map(int, held["cases"])) == [8, 9, 10]
    assert sorted(map(int, blind["cases"])) == [16, 17, 18, 19, 20, 21]
    assert len(main["controls"]) == 17 and sorted(blind["rows"]) == [
        "build_z",
        "dist",
        "lat_frag",
        "td_full_n",
        "thin",
        "thin_pa",
        "thin_pv",
    ]  # ATT only where gating (the synthetic S = 0.5 is not)
    assert blind["main_digest"] == main["digest"] and blind["controls"]["see"] == "main-c2.json"
    assert json.loads((out / "cons5-c2.json").read_text())["n_units"] == 33
    G.run_main(res, tmp_path / "again", 2, NOTE2)  # deterministic
    assert (tmp_path / "again/main-c2.json").read_bytes() == (out / "main-c2.json").read_bytes()
    worse, _ = _all_c2(
        tmp_path / "w", lambda nm, s: s.update(r80_mm=s["r80_mm"] + 9) if nm == "case1" else None
    )
    with pytest.raises(G.GradeError, match="write-once"):
        G.run_main(worse, out, 2, NOTE2)


def test_campaign1_commands_refuse_after_reseal(tmp_path: Path) -> None:
    res, out = _all_c2(tmp_path)
    for fn in (G.run_cons5, G.run_thin_he, G.run_main, G.run_heldout):
        with pytest.raises(
            G.GradeError, match="sealed campaign-1 inputs are in history at de0c2a15"
        ):
            fn(res, out)
    assert G.main(["main", "--campaign", "1", "--results", str(res), "--out", str(out)]) == 2
    assert not out.exists()
    # the campaign-1 manifest (evidence SHA of campaign 1) or none at all is still graded as before
    c1 = write_tree(tmp_path / "c1", controls_fail)
    man = json.loads((c1 / "seal-manifest.json").read_text())
    man["evidence_sha"] = G.C1_EVIDENCE_SHA
    (c1 / "seal-manifest.json").write_text(json.dumps(man))
    assert G.C1_EVIDENCE_SHA == "ecdd6b854b676e7387a37fe163454b32158b0e99"
    assert G.run_cons5(c1, tmp_path / "g1")["verdict"] == "PASS"
    assert G.main(["blind", "--results", str(res), "--out", str(out)]) == 2  # campaign 1 default


def _plan(path: Path, note: dict[str, Any]) -> Path:
    c1 = {k: "x" for k in G.SEAL_KEYS}
    path.write_text(f"# plan\n```json\n{json.dumps(c1)}\n```\n```json\n{json.dumps(note)}\n```\n")
    return path


def test_c2_seal_binding_to_note2(tmp_path: Path) -> None:
    res, out = _all_c2(tmp_path)
    assert G.verify_seal_c2(res, NOTE2)["seal_sha"] == NOTE2["sealing_head_sha"]
    for field, key in (("seal_sha", "sealing_head_sha"), ("evidence_sha", "evidence_sha")):
        bad = {**NOTE2, key: "00" * 20}
        with pytest.raises(G.GradeError, match=field):
            G.verify_summaries(res, ["summary-case1.json"], bad)
        with pytest.raises(G.GradeError, match=field):
            G.run_main(res, out, 2, bad)
    with pytest.raises(G.GradeError, match="needs seal note 2"):
        G.run_main(res, out, 2, None)
    with pytest.raises(G.GradeError, match="needs seal note 2"):
        G.run_cons5(res, out, 2, {k: v for k, v in NOTE2.items() if k != "campaign"})
    # the note is parsed from the plan (exactly one campaign-2 note, exactly its keys)
    plan = _plan(tmp_path / "plan.md", NOTE2)
    assert G.parse_note2(plan.read_text()) == NOTE2
    with pytest.raises(G.GradeError, match="exactly one seal note"):
        G.parse_note2("```json\n{}\n```")
    with pytest.raises(G.GradeError, match="exactly the string keys"):
        G.parse_note2(_plan(tmp_path / "p2.md", {**NOTE2, "extra": "x"}).read_text())
    args = ["--campaign", "2", "--plan", str(plan), "--results", str(res), "--out", str(out)]
    assert G.main(["cons5", *args]) == 0 and (out / "cons5-c2.json").is_file()
    bad_plan = _plan(tmp_path / "p3.md", {**NOTE2, "evidence_sha": "00" * 20})
    assert G.main(["main", *args[:2], "--plan", str(bad_plan), *args[4:]]) == 2


def test_c2_invalid_control_gives_not_proven_and_computes_no_control_comparison(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def mut(nm: str, s: dict[str, Any]) -> None:
        if nm in ("buildz-C", "thinctl-He"):
            violate(s)
        if nm == "case4":  # a graded BUILD-Z point that fails: FAIL, not NOT PROVEN
            s["fluence_per_z_2mm"]["1"] = [10.0] * 200

    res, out = _all_c2(tmp_path, mut)
    called: list[str] = []
    real_c, real_pv = G.grade_control, G.grade_control_pv
    monkeypatch.setattr(G, "grade_control", lambda n, *a: called.append(n) or real_c(n, *a))
    monkeypatch.setattr(G, "grade_control_pv", lambda n, *a: called.append(n) or real_pv(n, *a))
    main = G.run_main(res, out, 2, NOTE2)
    assert "buildz-C" not in called and "thinctl-He" not in called and "thinpvctl-He" not in called
    assert "buildz-He" in called and "thinpvctl-C" in called
    for n, row in (("buildz-C", "build_z"), ("thinctl-He", "thin"), ("thinpvctl-He", "thin_pv")):
        v = main["controls"][n]
        assert (
            v["invalid"] == "control CONS-5-invalid"
            and v["failed"] is False
            and v["result"] is None
        )
        assert v["row"] == row and main["row_control_ok"][row] is False
    assert main["controls_cons5_invalid"] == ["buildz-C", "thinctl-He", "thinpvctl-He"]
    assert main["rows"]["build_z"]["He"]["verdict"] == G.NOT_PROVEN
    assert main["rows"]["build_z"]["C"]["verdict"] == "FAIL"
    assert main["rows"]["thin"]["He"]["verdict"] == G.NOT_PROVEN
    assert main["rows"]["thin"]["C"]["verdict"] == G.NOT_PROVEN  # the row is not discriminating
    assert main["rows"]["td_full_n"]["He"]["verdict"] == "PASS"  # other rows are unaffected
    assert main["cons5"]["verdict"] == "FAIL"
    # inherited by the held-out and blind records (recomputed, same invalid outcome)
    assert G.run_blind(res, out, NOTE2)["rows"]["thin"]["He"]["verdict"] == G.NOT_PROVEN
    assert G.run_heldout(res, out, 2, NOTE2)["rows"]["build_z"]["He"]["verdict"] == G.NOT_PROVEN


def test_c2_invalid_case_unit_not_evaluable_without_computing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    res, out = _all_c2(tmp_path, lambda nm, s: violate(s) if nm in ("case4", "case19") else None)
    seen: list[int] = []
    real = G.grade_case
    monkeypatch.setattr(G, "grade_case", lambda c, *a, **k: seen.append(c) or real(c, *a, **k))
    main = G.run_main(res, out, 2, NOTE2)
    assert 4 not in seen and 3 in seen
    g = main["cases"]["4"]
    assert g["not_evaluable"] == "not evaluable - evidence failed closed (CONS-5)"
    assert "td_full_n" not in g and g["rows_affected"] == list(G.ROWS) and "sr1" not in g
    assert main["rows"]["td_full_n"]["C"]["verdict"] == G.NOT_EVALUABLE
    assert main["rows"]["td_full_n"]["C"]["not_evaluable_cases"] == [4]
    assert main["rows"]["td_full_n"]["C"]["counts_as_blind_evidence"] is False
    assert main["rows"]["td_full_n"]["He"]["verdict"] == "PASS"
    assert main["cons5"]["verdict"] == "FAIL"
    blind = G.run_blind(res, out, NOTE2)
    assert blind["cases"]["19"]["rows_affected"] == ["thin", "thin_pa", "thin_pv"]
    for row in ("thin", "thin_pa", "thin_pv"):
        assert blind["rows"][row]["He"]["verdict"] == G.NOT_EVALUABLE
        assert blind["rows"][row]["C"]["verdict"] == "PASS"
    assert 19 not in seen


def test_c2_heldout_needs_main_c2_digest(tmp_path: Path) -> None:
    res, out = _all_c2(tmp_path)
    with pytest.raises(G.GradeError, match="needs the committed main-c2.json"):
        G.run_heldout(res, out, 2, NOTE2)
    G.run_main(res, out, 2, NOTE2)
    out.joinpath("main.json").write_text("{}")  # a campaign-1 main.json does not license it
    held = G.run_heldout(res, out, 2, NOTE2)
    assert held["main_digest"] == json.loads((out / "main-c2.json").read_text())["digest"]
    rec = json.loads((out / "main-c2.json").read_text())  # altered after it was written
    rec["rows"]["td_full_n"]["He"]["verdict"] = "FAIL"
    (tmp_path / "o2").mkdir()
    (tmp_path / "o2/main-c2.json").write_text(json.dumps(rec))
    with pytest.raises(G.GradeError, match="digest does not match"):
        G.run_heldout(res, tmp_path / "o2", 2, NOTE2)
    # a control summary changed after main-c2.json (manifest made consistent): stale
    p = res / "summary-att-C.json"
    s = json.loads(p.read_text())
    s["survival_primary_zp"] = [0.5] * 200
    p.write_text(json.dumps(s))
    _reseal(res, "summary-att-C.json")
    with pytest.raises(G.GradeError, match=r"main-c2.json is stale: .*summary-att-C.json"):
        G.grade_c2(res, "heldout", NOTE2, json.loads((out / "main-c2.json").read_text()))
    # forged control outcomes with a recomputed self digest: recomputation differs
    res3, out3 = _all_c2(tmp_path / "c", lambda nm, s: None)
    m3 = G.run_main(res3, out3, 2, NOTE2)
    forged = {k: v for k, v in m3.items() if k != "digest"}
    forged["controls"]["att-He"]["failed"] = not forged["controls"]["att-He"]["failed"]
    (out3 / "main-c2.json").write_text(G.dumps(G.with_digest(forged)))
    with pytest.raises(G.GradeError, match="recomputed control outcomes differ"):
        G.run_heldout(res3, out3, 2, NOTE2)


def test_c2_blind_needs_main_c2_and_topas_c2_bound_to_note2(tmp_path: Path) -> None:
    res, out = _all_c2(tmp_path)
    with pytest.raises(G.GradeError, match="needs the committed main-c2.json"):
        G.run_blind(res, out, NOTE2)
    G.run_main(res, out, 2, NOTE2)
    idx = json.loads((res / "topas-c2/index.json").read_text())
    for bad in ({**idx, "seal": {**NOTE2, "validation_id": "other"}}, {**idx, "campaign": 1},
                {k: v for k, v in idx.items() if k != "seal"}):  # fmt: skip
        (res / "topas-c2/index.json").write_text(json.dumps(bad))
        with pytest.raises(G.GradeError, match="topas-c2/index.json is not bound to seal note 2"):
            G.run_blind(res, out, NOTE2)
    (res / "topas-c2/index.json").write_text(
        json.dumps(
            {**idx, "runs": [r for r in idx["runs"] if not (r["case"] == 17 and r["part"] == 3)]}
        )
    )
    with pytest.raises(G.GradeError, match=r"topas-c2/index.json: runs is not the exact 37-entry"):
        G.run_blind(res, out, NOTE2)
    (res / "topas-c2/index.json").write_text(json.dumps(idx))
    assert not (out / "blind-c2.json").exists()
    blind = G.run_blind(res, out, NOTE2)
    assert (
        "topas-c2/index.json" in blind["input_digests"]
        and "topas/index.json" not in blind["input_digests"]
    )
    # a campaign-1 record in the blind slot (topas) is never used: the blind cases need topas-c2
    with pytest.raises(G.GradeError, match="topas-c2/index.json is not bound"):
        G.verify_topas(res, [16], None)
    # a main-c2.json of another seal note does not license blind grading
    other = {**NOTE2, "validation_id": "val-3"}
    with pytest.raises(G.GradeError, match="not bound to seal note 2"):
        G.grade_c2(
            res, "blind", NOTE2, {**json.loads((out / "main-c2.json").read_text()), "seal": other}
        )


def test_c2_seen_flags_8_to_10_only(tmp_path: Path) -> None:
    res, out = _all_c2(tmp_path)
    main = G.run_main(res, out, 2, NOTE2)
    held = G.run_heldout(res, out, 2, NOTE2)
    blind = G.run_blind(res, out, NOTE2)
    assert G.SEEN_ROWS == {(r, c) for r in ("TD-FULL-N", "ATT") for c in (8, 9, 10)}
    for c in ("8", "9", "10"):
        ec = held["cases"][c]["evidence_class"]
        assert ec["td_full_n"] == ec["att"] == G.SEEN_CLASS
        assert {ec[r] for r in ("build_z", "dist", "lat_frag")} == {"blind"}
    for rec in (main, blind):
        assert all(
            k == "blind" for g in rec["cases"].values() for k in g["evidence_class"].values()
        )
    assert all(
        v["counts_as_blind_evidence"] for ions in blind["rows"].values() for v in ions.values()
    )


def test_thin_pa_graded_at_19_21_report_only_at_11_13(tmp_path: Path) -> None:
    res, out = _all_c2(tmp_path)
    main = G.run_main(res, out, 2, NOTE2)
    assert "thin_pa" not in main["rows"] and "thin_pv" not in main["rows"]
    for c in ("11", "12", "13"):
        g = main["cases"][c]
        assert g["thin_pa_report"]["report_only"] is True and g["thin_pv_report"]["available"]
        assert "pass" not in g["thin_pa_report"] or "thin_pa" not in g["evidence_class"]
        assert list(g["evidence_class"]) == ["thin"]
    blind = G.run_blind(res, out, NOTE2)
    for ion, c in (("He", "19"), ("C", "20"), ("O", "21")):
        assert blind["rows"]["thin_pa"][ion]["cases"] == {c: True}
        assert blind["cases"][c]["thin_pa"]["pa_equals_thin_max_rel"] == 0.0
        assert blind["cases"][c]["evidence_class"] == {
            r: "blind" for r in ("thin", "thin_pa", "thin_pv")
        }
    # the report-only runs are required at grading time (the whole 37-run set)
    _c2_edit(res, "topas-c2/index.json", lambda d: d.update(
        runs=[r for r in d["runs"] if r["role"] != "report-only"]))  # fmt: skip
    with pytest.raises(G.GradeError, match="exact 37-entry"):
        G.run_main(res, out, 2, NOTE2)
    # PA graded with THIN tolerances: TOPAS 1.6 x ionmc (|ionmc / TOPAS - 1| = 0.375) fails for
    # the calibrated 35 % and passes for the uncalibrated 50 %
    s, t = make_pair(19)
    t["point"]["thin_partial_pa"]["z1"] = 0.3 * 1.6
    assert G.thin_pa(s, t, 2, G.TOL["calibrated"])["pass"] is False
    assert G.thin_pa(s, t, 2, G.TOL["uncalibrated"])["pass"] is True
    assert G.thin_pa(s, t, 2, G.TOL["calibrated"])["pa_equals_thin_max_rel"] == pytest.approx(0.6)


def test_thin_pv_row_tolerances_reading_and_removed_fraction() -> None:
    tol = G.TOL["calibrated"]

    def case(thin_v: float, pv_v: float) -> dict[str, Any]:
        s, t = make_pair(19)  # the ionmc THIN value is 0.3
        t["point"]["thin_partial"]["z1"] = thin_v
        t["point"]["thin_partial_pv"]["z1"] = pv_v
        return G.grade_case(19, s, t)

    a = case(0.5, 0.3)  # THIN fails (67 %), THIN-PV passes
    assert (
        a["thin"]["pass"] is False
        and a["thin_pv"]["pass"] is True
        and a["thin_pv"]["reading"] == "A"
    )
    assert a["thin_pv"]["pv_removed_fraction"] == {"z1": pytest.approx(0.4)}
    b = case(
        0.5, 0.48
    )  # THIN-PV fails (the point rel is ionmc / TOPAS - 1) with TOPAS / ionmc = 1.6
    assert b["thin_pv"]["pass"] is False and b["thin_pv"]["reading"] == "B"
    assert b["thin_pv"]["points"][0]["topas_over_ionmc"] == pytest.approx(1.6)
    assert case(0.3, 0.3)["thin_pv"]["reading"] == "C"  # both pass
    assert case(0.5, 0.15)["thin_pv"]["reading"] == "C"  # fails, but TOPAS below ionmc
    assert case(0.5, 0.3 * 1.5)["thin_pv"]["pass"] is True  # |ionmc / TOPAS - 1| = 0.333 <= 0.35
    assert case(0.5, 0.3 * 1.54)["thin_pv"]["pass"] is False  # 0.351 > 0.35
    assert a["thin_pv"]["reading_text"] == G.PV_READING["A"] and isinstance(
        a["thin_pv"]["reading"], str
    )
    # tolerance set per ion: O (uncalibrated, 50 %) passes what C (calibrated) fails; strict rule
    s, t = make_pair(21)
    t["point"]["thin_partial_pv"]["z7"] = 0.3 * 1.45
    assert G.thin_pv(s, t, 8, G.TOL["uncalibrated"])["points"][0]["pass"] is True
    s, t = make_pair(20)
    t["point"]["thin_partial_pv"]["z4"] = 0.05 * 1.6
    r = G.thin_pv(s, t, 6, tol)
    assert [p["pass"] for p in r["points"]] == [True, False] and r["pass"] is False
    assert set(r["pv_removed_fraction"]) == {"z5", "z4"}
    s, t = make_pair(19)  # THIN-PV control (thinctl-He vs the PV reference of case 11)
    s["fluence_per_z_2mm"]["1"][-1] = 0.9
    assert G.grade_control_pv("thinpvctl-He", s, make_pair(11)[1])["failed"] is True


def test_thin_pa_pv_he_has_no_zp_minus_2() -> None:
    s, t = make_pair(19)
    for fn in (G.thin_pa, G.thin_pv):
        assert [p["z"] for p in fn(s, t, 2, G.TOL["calibrated"])["points"]] == [1]
    s, t = make_pair(20)
    for fn in (G.thin_pa, G.thin_pv):
        assert [p["z"] for p in fn(s, t, 6, G.TOL["calibrated"])["points"]] == [5, 4]


def test_blind_tolerance_sets_and_att_gating(tmp_path: Path) -> None:
    res, out = _all_c2(tmp_path)
    G.run_main(res, out, 2, NOTE2)
    blind = G.run_blind(res, out, NOTE2)
    assert [blind["cases"][str(c)]["tolerance_set"] for c in (16, 17, 18)] == [
        "calibrated",
        "calibrated",
        "uncalibrated",
    ]
    assert [blind["cases"][str(c)]["ion"] for c in range(16, 22)] == ["He", "C", "O"] * 2
    assert [blind["cases"][str(c)]["e_per_u"] for c in range(16, 19)] == [150.0, 250.0, 200.0]
    for ion in ("He", "C", "O"):  # per-ion verdicts are separate rows
        assert all(ion in blind["rows"][r] for r in ("td_full_n", "build_z", "dist"))
    assert set(blind["rows"]["thin"]) == {"He", "C", "O"}
    assert blind["rows"]["dist"]["O"]["verdict"] == "PASS" and blind["cases"]["18"]["sr1"]
    # a 45 % deviation: uncalibrated O passes where calibrated C fails (the BUILD-Z light-Z set)
    s, t = make_pair(17)
    t["point"]["plane_values"]["z1"][0] = 0.1 / 1.3
    assert G.grade_case(17, s, t)["build_z"]["pass"] is False
    s, t = make_pair(18)
    t["point"]["plane_values"]["z1"][0] = 0.1 / 1.3
    assert G.grade_case(18, s, t)["build_z"]["pass"] is True
    # ATT gating with the case's own TOPAS S: S = 0.9 (He) is not gating, S = 0.26 (C) is
    g16 = G.grade_case(16, *make_pair(16, s_val=0.9))
    g17 = G.grade_case(17, *make_pair(17, s_val=0.26))
    assert g16["att"]["gating"] is False and g17["att"]["gating"] is True
    agg = G.aggregate({16: g16, 17: g17}, {r: True for r in (*G.ROWS, "thin")}, [])
    assert "He" not in agg["rows"]["att"] and agg["rows"]["att"]["C"]["verdict"] == "PASS"


def test_grader_prints_no_blind_topas_value_before_grading(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    res, out = _all_c2(tmp_path)
    for c in range(16, 22):  # distinctive blind TOPAS values in the records
        f = res / f"topas-c2/case-{c}.json"
        rec = json.loads(f.read_text())
        if c <= 18:
            rec["point"]["plane_values"]["z1"][0] = SENTINEL
        else:
            rec["point"]["thin_partial_pv"]["z1"] = SENTINEL
        f.write_text(json.dumps(rec))
    plan = _plan(tmp_path / "plan.md", NOTE2)
    base = ["--campaign", "2", "--plan", str(plan), "--results", str(res), "--out", str(out)]
    for cmd in ("cons5", "main", "heldout"):
        assert G.main([cmd, *base]) == 0
    assert G.main(["report", "--out", str(out)]) == 0
    before = capsys.readouterr()
    assert not (out / "blind-c2.json").exists()
    assert str(SENTINEL) not in before.out + before.err + (out / "report.md").read_text()
    assert "blind-c2" not in (out / "report.md").read_text()
    assert G.main(["blind", *base]) == 0
    assert G.main(["report", "--out", str(out)]) == 0
    after = capsys.readouterr()
    text = (out / "report.md").read_text()
    assert str(SENTINEL) not in after.out + after.err + text  # verdicts and counts only
    assert "## blind-c2" in text and "THIN-PV reading" in text and "## main-c2" in text
    assert (
        "controls inherited from main-c2.json (digest-bound)" in text and "2 controls" not in text
    )
    assert str(SENTINEL) in (out / "blind-c2.json").read_text()  # the record itself carries it


def _c2_edit(res: Path, rel: str, fn: Any) -> None:
    f = res / rel
    d = json.loads(f.read_text())
    fn(d)
    f.write_text(json.dumps(d))


def test_report_only_requires_seal_and_index_run_ids(tmp_path: Path) -> None:
    res, out = _all_c2(tmp_path)
    name = "topas-c2/report-only/case-12.json"
    good = json.loads((res / name).read_text())
    idx = json.loads((res / "topas-c2/index.json").read_text())
    assert sorted(G.load_report_only(res, G.THIN_CASES, NOTE2, idx)[0]) == [11, 12, 13]
    bad = {
        "seal": lambda d: d.pop("seal"),
        "other seal": lambda d: d.update(seal={**NOTE2, "validation_id": "x"}),
        "campaign": lambda d: d.update(campaign=1),
        "report_only": lambda d: d.update(report_only=False),
        "permuted": lambda d: d.update(run_ids=d["run_ids"][::-1]),
        "foreign": lambda d: d.update(run_ids=["a", "b", "c", "d"]),
        "short": lambda d: d.update(run_ids=d["run_ids"][:3]),
        "case": lambda d: d.update(case=11),
    }
    for fn in bad.values():
        d = json.loads(json.dumps(good))
        fn(d)
        (res / name).write_text(json.dumps(d))
        with pytest.raises(G.GradeError, match="case-12.json"):
            G.load_report_only(res, G.THIN_CASES, NOTE2, idx)
        with pytest.raises(G.GradeError, match="case-12.json"):
            G.run_main(res, out, 2, NOTE2)
    (res / name).write_text(json.dumps(good))
    # record without index entries, and index entries without record, are errors
    noidx = {**idx, "runs": [r for r in idx["runs"] if not (r["case"] == 12 and r["part"] > 3)]}
    with pytest.raises(G.GradeError, match="case-12.json"):
        G.load_report_only(res, G.THIN_CASES, NOTE2, noidx)
    (res / name).unlink()
    with pytest.raises(G.GradeError, match="case-12.json: missing"):
        G.load_report_only(res, G.THIN_CASES, NOTE2, idx)
    recs, dig = G.load_report_only(res, G.THIN_CASES, NOTE2, noidx)  # neither: not available
    assert sorted(recs) == [11, 13] and name not in dig
    # digests of the report-only files and of the index reach the outputs
    (res / name).write_text(json.dumps(good))
    m = G.run_main(res, out, 2, NOTE2)
    for k in ("topas-c2/index.json", "topas-c2/pa-smoke.json", name):
        assert k in m["input_digests"]
    assert "topas-c2/index.json" in G.run_heldout(res, out, 2, NOTE2)["input_digests"]


def test_blind_case_records_bound_to_index(tmp_path: Path) -> None:
    res, _out = _all_c2(tmp_path)
    rel = "topas-c2/case-18.json"
    good = json.loads((res / rel).read_text())
    for fn in (
        lambda d: d.pop("seal"),
        lambda d: d.update(campaign=1),
        lambda d: d.update(run_ids=d["run_ids"][::-1]),
        lambda d: d.update(run_ids=["a", "b", "c", "d"]),
    ):
        d = json.loads(json.dumps(good))
        fn(d)
        (res / rel).write_text(json.dumps(d))
        with pytest.raises(G.GradeError, match="case-18.json"):
            G.verify_topas(res, [18], NOTE2)
    (res / rel).write_text(json.dumps(good))
    # an evidence id replaced by a foreign one in the index only
    _c2_edit(
        res,
        "topas-c2/index.json",
        lambda d: [r.update(run_id="X") for r in d["runs"] if r["case"] == 18 and r["part"] == 2],
    )
    with pytest.raises(G.GradeError, match=r"runs/X.json: missing"):  # no signed record for it
        G.verify_topas(res, [18], NOTE2)


def test_c2_grading_requires_passed_pa_smoke(tmp_path: Path) -> None:
    res, out = _all_c2(tmp_path)
    rel = "topas-c2/pa-smoke.json"
    good = (res / rel).read_text()
    cmds = (
        lambda: G.run_main(res, out, 2, NOTE2),
        lambda: G.verify_topas(res, [16], NOTE2),
        lambda: G.controls_c2(res, NOTE2),
    )
    muts = (
        lambda d: d.update(bitwise_equal=False),
        lambda d: d.update(run_id="OTHER"),
        lambda d: d.pop("bitwise_equal"),
        lambda d: d.update(seal={**NOTE2, "validation_id": "x"}),
        lambda d: d.update(campaign=1),
    )
    for fn in cmds:
        for mut in muts:
            (res / rel).write_text(good)
            _c2_edit(res, rel, mut)
            with pytest.raises(
                G.GradeError, match=r"PA smoke gate not passed \(A-7\(iv\) item 6\)"
            ):
                fn()
        (res / rel).unlink()
        with pytest.raises(G.GradeError, match="PA smoke gate not passed"):
            fn()
        (res / rel).write_text(good)
    # heldout / blind need the smoke gate too (main-c2.json written under a passed gate)
    G.run_main(res, out, 2, NOTE2)
    _c2_edit(res, rel, lambda d: d.update(bitwise_equal=False))
    for run in (G.run_heldout, G.run_blind):
        with pytest.raises(G.GradeError, match="PA smoke gate not passed"):
            run(res, out, 2, NOTE2) if run is G.run_heldout else run(res, out, NOTE2)
    (res / rel).write_text(good)
    # the index must name exactly one pa-smoke run
    keep = lambda d: d.update(runs=[r for r in d["runs"] if r.get("role") != "pa-smoke"])  # noqa: E731
    _c2_edit(res, "topas-c2/index.json", keep)
    with pytest.raises(G.GradeError, match="exact 37-entry"):
        G.run_heldout(res, out, 2, NOTE2)


def _run_file(res: Path, case: int, part: int) -> Path:
    return res / f"topas-c2/runs/{c2_run_id(case, part)}.json"


def _edit_json(f: Path, fn: Any) -> None:
    d = json.loads(f.read_text())
    fn(d)
    f.write_text(json.dumps(d))


def test_c2_index_exact_map_and_uniqueness(tmp_path: Path) -> None:
    res, out = _all_c2(tmp_path)
    idx = res / "topas-c2/index.json"
    good = idx.read_text()
    index, dig = G.c2_gate(res, NOTE2)
    assert len(index["runs"]) == 37 and sum(k.startswith("topas-c2/runs/") for k in dig) == 37
    muts = {
        "missing": lambda d: d["runs"].pop(5),
        "extra": lambda d: d["runs"].append({**d["runs"][0], "case": 16, "part": 9}),
        "duplicate id": lambda d: d["runs"][1].update(run_id=d["runs"][0]["run_id"]),
        "wrong role": lambda d: d["runs"][20].update(role="report-only"),
        "wrong part": lambda d: d["runs"][0].update(part=9),
        "wrong smoke role": lambda d: [
            r.update(role="evidence") for r in d["runs"] if r["role"] == "pa-smoke"
        ],
        "digest": lambda d: d.update(frozen_bundle_set_digest="e" * 64),
        "not a list": lambda d: d.update(runs={}),
    }
    for fn in muts.values():
        idx.write_text(good)
        _edit_json(idx, fn)
        with pytest.raises(G.GradeError, match=r"topas-c2/index.json: "):
            G.c2_gate(res, NOTE2)
        with pytest.raises(G.GradeError, match="topas-c2/index.json"):
            G.run_main(res, out, 2, NOTE2)
    idx.write_text(good)
    G.run_main(res, out, 2, NOTE2)


def test_c2_run_records_bound_and_signed(tmp_path: Path) -> None:
    res, out = _all_c2(tmp_path)
    f = _run_file(res, 17, 2)
    good = f.read_text()
    name = f"topas-c2/runs/{c2_run_id(17, 2)}.json"
    rec_mut = lambda k, v: (lambda d: d["record"].update({k: v}))  # noqa: E731
    muts = {
        "record.run_id": rec_mut("run_id", "REF-x"),
        "record.code_sha": rec_mut("code_sha", "d" * 40),
        "record.configuration_id": rec_mut("configuration_id", "0" * 64),
        "record.seconds": rec_mut("seconds", 99.0),
        "record.started_at": rec_mut("started_at", "2026-12-08T10:00:00+00:00"),
        "record.finished_at": rec_mut("finished_at", "2026-12-08T10:00:12+00:00"),
        "log": lambda d: d["log"].update(histories_reported=4999),
        "record.succeeded": rec_mut("succeeded", False),
        "record.succeeded/exit_code": rec_mut("exit_code", 1),
        "record.succeeded/exit_code/timed_out": rec_mut("timed_out", True),
        "bundle": lambda d: d.update(bundle="v3009c2-17-p3"),
        "bundle_files": lambda d: d["bundle_files"].update({"input.txt": "0" * 64}),
        "record.attestation": rec_mut("output_files_sha256", "0" * 64),  # signed field
        "record.output_files_sha256": lambda d: d["transfer_files"].pop("work/flu_z1.csv"),
    }
    for field, fn in muts.items():
        f.write_text(good)
        _edit_json(f, fn)
        with pytest.raises(G.GradeError, match=rf"{name}: field {field.replace('.', '[.]')}"):
            G.c2_gate(res, NOTE2)
        with pytest.raises(G.GradeError, match=name):
            G.run_main(res, out, 2, NOTE2)
    f.write_text(good)
    f.unlink()
    with pytest.raises(G.GradeError, match=rf"{name}: missing"):
        G.c2_gate(res, NOTE2)
    f.write_text(good)
    # an unsigned record, and one signed by an untrusted key
    _edit_json(f, lambda d: d["record"].pop("attestation"))
    with pytest.raises(G.GradeError, match="attestation not verified"):
        G.c2_gate(res, NOTE2)
    f.write_text(good)
    other = attest.generate_keypair()
    _edit_json(
        f,
        lambda d: d.update(
            record=attest.sign_record(
                {k: v for k, v in d["record"].items() if k != "attestation"},
                other,
                "reference-runner",
            )
        ),
    )
    with pytest.raises(G.GradeError, match="attestation not verified"):
        G.c2_gate(res, NOTE2)
    f.write_text(good)
    # the digest of every runs file reaches the outputs
    m = G.run_main(res, out, 2, NOTE2)
    assert m["input_digests"][name] == hashlib.sha256(good.encode()).hexdigest()
    assert sum(k.startswith("topas-c2/runs/") for k in m["input_digests"]) == 37
    # a THIN bundle must have produced its PA / PV scorer files
    g = _run_file(res, 19, 0)

    def resign(d: dict[str, Any]) -> None:
        outs = {k[5:]: v for k, v in d["transfer_files"].items() if k != "work/flu_pa_z1.csv"}
        rec = {k: v for k, v in d["record"].items() if k != "attestation"}
        d["record"] = attest.sign_record(
            {**rec, "output_files_sha256": outs}, KEY, "reference-runner"
        )

    _edit_json(g, resign)
    with pytest.raises(G.GradeError, match="scorer outputs missing"):
        G.c2_gate(res, NOTE2)


def test_c2_smoke_bound_to_run_record(tmp_path: Path) -> None:
    res, out = _all_c2(tmp_path)
    rel = "topas-c2/pa-smoke.json"
    good = (res / rel).read_text()
    muts = {
        "run_id": lambda d: d.update(run_id=c2_run_id(11, 4)),
        "code_sha": lambda d: d.update(code_sha="d" * 40),
        "configuration_id": lambda d: d.update(configuration_id="0" * 64),
        "work_sha256": lambda d: d.update(work_sha256="0" * 64),
        "bundle": lambda d: d.update(bundle="v3009c2-11-p4"),
        "frozen_bundle_set_digest": lambda d: d.update(frozen_bundle_set_digest="e" * 64),
        "histories": lambda d: d.update(histories=5000),
        "scorers": lambda d: d.update(scorers={}),
        "scorers ": lambda d: d.update(scorers={"z1": {"bitwise_equal": False}}),
        "scorers  ": lambda d: d.update(scorers={"z1": {}}),
        "part": lambda d: d.update(part=4),
    }
    for fn in muts.values():
        (res / rel).write_text(good)
        _edit_json(res / rel, fn)
        with pytest.raises(G.GradeError, match=r"PA smoke gate not passed.*pa-smoke.json"):
            G.c2_gate(res, NOTE2)
        with pytest.raises(G.GradeError, match="PA smoke gate not passed"):
            G.run_main(res, out, 2, NOTE2)
    (res / rel).write_text(good)
    G.run_main(res, out, 2, NOTE2)
    # a self-consistent forged smoke + smoke run record is still refused (bad signature)
    _edit_json(_run_file(res, 11, 13), lambda d: d["record"].update(seconds=1.0))
    with pytest.raises(G.GradeError, match="runs/.*field record.seconds"):
        G.c2_gate(res, NOTE2)


def test_c2_case_records_bound_to_run_records(tmp_path: Path) -> None:
    res, out = _all_c2(tmp_path)
    for rel, case, role in (("topas-c2/case-19.json", 19, "evidence"),
                            ("topas-c2/report-only/case-12.json", 12, "report-only")):  # fmt: skip
        f = res / rel
        good = f.read_text()
        muts = {
            "n_total": lambda d: d.update(n_total=19999),
            "histories_per_part": lambda d: d.update(histories_per_part=4000),
            "log_totals": lambda d: d["log_totals"].update(g4exception_blocks=0),
            "log_totals by id": lambda d: d["log_totals"]["g4exception_by_id"].update(x=1),
            "run_ids": lambda d: d.update(run_ids=d["run_ids"][::-1]),
        }
        for fn in muts.values():
            f.write_text(good)
            _edit_json(f, fn)
            with pytest.raises(G.GradeError, match=rel):
                if role == "evidence":
                    G.verify_topas(res, [case], NOTE2)
                else:
                    G.run_main(res, out, 2, NOTE2)
        f.write_text(good)
    # the aggregate keeping the listed run ids while a run's log was changed in the index only
    idx = res / "topas-c2/index.json"
    _edit_json(idx, lambda d: [r["log"].update(histories_reported=1) for r in d["runs"]
                               if r["case"] == 19 and r["part"] == 0])  # fmt: skip
    with pytest.raises(G.GradeError, match=r"runs/.*: field log"):
        G.run_main(res, out, 2, NOTE2)
    assert not (out / "main-c2.json").exists()


def test_pv_isotope_table_equals_the_generator_and_reader_tables() -> None:
    """The grader's expected THIN-PV output names come from its own copy of ``PV_ISOTOPES``; it must
    equal the generator's (which writes the scorers) and the reader's (which sums them)."""
    gen = _mod(
        "_v3009_gen_for_grade_test", ROOT / "validation/scripts/nuclear/gen_v3009_topas_bundles.py"
    )
    io = _mod("_v3009_io_for_grade_test", ROOT / "validation/scripts/nuclear/v3009_topas_io.py")
    assert G.PV_ISOTOPES == gen.PV_ISOTOPES == io.PV_ISOTOPES
    assert set(G.PV_ISOTOPES) == {4, 5, 6, 7}


# ------------------------------------------------- campaign-2 REGENERATION (review REVIEW-93f42efa)
def c2_full_runs(cache: Path) -> list[tuple[int, int, str]]:
    """The 37 signed synthetic runs of ``G.c2_expected_map`` (He/C/O by case, THIN as designed)."""
    runs = []
    for (c, p), _role in sorted(G.c2_expected_map().items()):
        thin = c in G.THIN_CASES or c in G.BLIND_THIN
        z_p = G.Z_P[G.ALL_CASES[c][0]]
        runs.append((c, p, SY.make_run(cache, c, p, z_p=z_p, thin=thin, c2=True)))
    return runs


C1_DIR, C1_RUNS = "_c1-topas", "_c1-runs.txt"


def c1_full_runs(cache: Path) -> list[tuple[int, int, str]]:
    """The 52 signed synthetic campaign-1 runs (13 cases x 4 parts; THIN cases 11-13)."""
    return [
        (c, p, SY.make_run(cache, c, p, z_p=G.Z_P[G.CASES[c][0]], thin=c in G.THIN_CASES))
        for c in sorted(G.CASES)
        for p in range(4)
    ]


@pytest.fixture(scope="module")
def real_c2(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, dict[str, str]]:
    cache = tmp_path_factory.mktemp("c2cache")
    runs1 = c1_full_runs(cache)  # the signed campaign-1 runs and their records (topas/)
    recs1 = SY.REC.build_records(runs1, cache, root=ROOT, git=SY.FakeGit().git(), trust=SY.TRUST)
    SY.REC.write_records(recs1, cache / C1_DIR)
    (cache / C1_RUNS).write_text("".join(f"{c} {p} {r}\n" for c, p, r in runs1))
    recs = SY.REC.build_records_c2(c2_full_runs(cache), cache, root=ROOT,
                                   git=SY.FakeGit(c2=True).git(), trust=SY.TRUST)  # fmt: skip
    return cache, recs


@pytest.fixture
def regen_ctx(monkeypatch: pytest.MonkeyPatch, real_c2: tuple[Path, dict[str, str]]) -> Any:
    monkeypatch.setitem(G.C2_REGEN, "cache", real_c2[0])
    monkeypatch.setitem(G.C2_REGEN, "git", SY.FakeGit(c2=True).git())
    monkeypatch.setitem(G.C2_REGEN, "git_c1", SY.FakeGit().git())
    monkeypatch.setitem(G.C2_REGEN, "trust", SY.TRUST)
    return real_c2


def _regen_tree(tmp_path: Path, ctx: tuple[Path, dict[str, str]]) -> tuple[Path, Path]:
    res = write_tree(tmp_path, lambda nm, s: controls_fail(nm, s), c2=True, real=ctx)
    return res, tmp_path / "grading"


def _redump(res: Path, rel: str, fn: Any) -> None:
    """Edit ``rel`` with the records module's own serialization (only the edited value differs)."""
    dumps_ = SY.REC._dumps_module(res).dumps
    p = res / rel
    d = json.loads(p.read_text())
    assert dumps_(d) == p.read_text()  # the round trip is exact: the edit is the only change
    fn(d)
    p.write_text(dumps_(d))


def _bump_first_float(d: Any) -> bool:
    if isinstance(d, dict):
        for k, v in d.items():
            if isinstance(v, float):
                d[k] = v * 1.5 + 0.001
                return True
            if _bump_first_float(v):
                return True
    return False


def test_c2_regen_full_chain_records_the_regeneration(
    tmp_path: Path, regen_ctx: tuple[Path, dict[str, str]]
) -> None:
    res, out = _regen_tree(tmp_path, regen_ctx)
    n = SY.NOTE2
    G.run_cons5(res, out, 2, n)
    main = G.run_main(res, out, 2, n)
    held = G.run_heldout(res, out, 2, n)
    blind = G.run_blind(res, out, n)
    recs = regen_ctx[1]
    pairs = sorted([p, G.sha(t.encode())] for p, t in recs.items())
    want = {"regenerated": True, "n_files": len(recs), "sha256_of_all": G._digest(pairs)}
    c1 = regen_ctx[0] / C1_DIR
    pairs1 = sorted([p.relative_to(c1).as_posix(), G.sha(p.read_bytes())]
                    for p in c1.rglob("*") if p.is_file())  # fmt: skip
    want1 = {"regenerated": True, "n_files": 52 + 2 + 13, "sha256_of_all": G._digest(pairs1)}
    assert len(recs) == 37 + 6 + 3 + 3  # runs, case + report-only records, smoke, index, summary
    for rec in (main, held, blind):
        assert rec["topas_c2_regeneration"] == want
        assert rec["topas_c1_regeneration"] == want1
        assert str(tmp_path) not in json.dumps(rec["topas_c2_regeneration"])


def test_c2_regen_edited_point_value_is_rejected(
    tmp_path: Path, regen_ctx: tuple[Path, dict[str, str]]
) -> None:
    for rel in ("topas-c2/case-19.json", "topas-c2/report-only/case-12.json"):
        res, out = _regen_tree(tmp_path / rel.replace("/", "_"), regen_ctx)
        _redump(res, rel, lambda d: _bump_first_float(d["point"]))
        match = r"does not regenerate.*differs: " + rel[9:]
        with pytest.raises(G.GradeError, match=match):
            G.run_main(res, out, 2, SY.NOTE2)
        with pytest.raises(G.GradeError, match=match):
            G.controls_c2(res, SY.NOTE2)
        assert not (out / "main-c2.json").exists()


def test_c2_regen_edited_campaign1_point_value_is_rejected(
    tmp_path: Path, regen_ctx: tuple[Path, dict[str, str]]
) -> None:
    for case in (5, 11):
        rel = f"topas/case-{case}.json"
        res, out = _regen_tree(tmp_path / str(case), regen_ctx)
        _redump(res, rel, lambda d: _bump_first_float(d["point"]))  # run ids intact
        match = r"topas \(campaign 1\) does not regenerate.*differs: " + rel[6:]
        with pytest.raises(G.GradeError, match=match):
            G.run_main(res, out, 2, SY.NOTE2)
        with pytest.raises(G.GradeError, match=match):
            G.controls_c2(res, SY.NOTE2)
        with pytest.raises(G.GradeError, match=match):
            G.grade_c2(res, "blind", SY.NOTE2, {"controls": {}})
        assert not (out / "main-c2.json").exists()


def test_c2_regen_campaign1_index_must_match_runs_file(
    tmp_path: Path, regen_ctx: tuple[Path, dict[str, str]]
) -> None:
    def edit(res: Path, fn: Any) -> None:
        _redump(res, "topas/index.json", fn)

    def swap(d: dict[str, Any]) -> None:  # a valid run id moved between two parts
        a, b = d["runs"][0], d["runs"][1]
        a["run_id"], b["run_id"] = b["run_id"], a["run_id"]

    def drop(d: dict[str, Any]) -> None:
        del d["runs"][5]

    def foreign(d: dict[str, Any]) -> None:
        d["runs"][2]["run_id"] = "REF-foreign-00000000"

    for i, fn in enumerate((swap, drop, foreign)):
        res, out = _regen_tree(tmp_path / str(i), regen_ctx)
        edit(res, fn)
        with pytest.raises(G.GradeError, match=r"topas/index.json does not list exactly"):
            G.c1_regenerate(res)
        with pytest.raises(G.GradeError, match="does not list exactly"):
            G.run_main(res, out, 2, SY.NOTE2)
        assert not (out / "main-c2.json").exists()
    res, out = _regen_tree(tmp_path / "runs-file", regen_ctx)  # the runs file edited instead
    f = res / G.C1_RUNS_FILE
    f.write_text("".join(f.read_text().splitlines(keepends=True)[:-1]))
    with pytest.raises(G.GradeError, match="does not list exactly"):
        G.run_main(res, out, 2, SY.NOTE2)
    res, out = _regen_tree(tmp_path / "extra", regen_ctx)  # extra files; the pfilt record is exempt
    (res / "topas/filter-consistency.json").write_text("{}\n")
    G.c1_regenerate(res)
    (res / "topas/notes.txt").write_text("x")
    with pytest.raises(G.GradeError, match=r"campaign 1\) does not regenerate.*extra: notes.txt"):
        G.c1_regenerate(res)


def test_c2_regen_edited_smoke_detail_is_rejected(
    tmp_path: Path, regen_ctx: tuple[Path, dict[str, str]]
) -> None:
    res, out = _regen_tree(tmp_path, regen_ctx)

    def edit(d: dict[str, Any]) -> None:  # bitwise_equal stays true: the cheap pre-check passes
        d["scorers"]["z1"]["n_bins_differing"] = 3
        d["scorers"]["z1"]["values_identical"] = False

    _redump(res, "topas-c2/pa-smoke.json", edit)
    with pytest.raises(G.GradeError, match=r"does not regenerate.*differs: pa-smoke.json"):
        G.run_main(res, out, 2, SY.NOTE2)


def test_c2_regen_relabelled_signed_run_is_rejected(
    tmp_path: Path, regen_ctx: tuple[Path, dict[str, str]]
) -> None:
    res, out = _regen_tree(tmp_path, regen_ctx)
    index = json.loads((res / "topas-c2/index.json").read_text())
    ent = {(e["case"], e["part"]): e for e in index["runs"]}
    a, b = ent[(16, 0)], ent[(16, 1)]  # valid signed runs of case 16, listed under each other
    a["run_id"], b["run_id"] = b["run_id"], a["run_id"]
    with pytest.raises(G.GradeError, match="does not regenerate from the signed runs"):
        G.c2_regenerate(res, index)
    other = ent[(17, 0)]  # a valid signed run of another case under case 16 part 0
    index2 = json.loads((res / "topas-c2/index.json").read_text())
    next(e for e in index2["runs"] if (e["case"], e["part"]) == (16, 0))["run_id"] = other["run_id"]
    with pytest.raises(G.GradeError, match="does not regenerate from the signed runs"):
        G.c2_regenerate(res, index2)
    (res / "topas-c2/index.json").write_text(json.dumps(index2))
    with pytest.raises(G.GradeError):
        G.run_main(res, out, 2, SY.NOTE2)


def test_c2_regen_extra_file_in_topas_c2_is_rejected(
    tmp_path: Path, regen_ctx: tuple[Path, dict[str, str]]
) -> None:
    for i, name in enumerate(("extra.json", "report-only/case-99.json", "notes.txt")):
        res, out = _regen_tree(tmp_path / str(i), regen_ctx)
        (res / "topas-c2" / name).write_text("{}\n")
        with pytest.raises(G.GradeError, match=r"does not regenerate.*extra: " + name):
            G.run_main(res, out, 2, SY.NOTE2)


def test_c2_regen_missing_cache_run_is_rejected(
    tmp_path: Path, regen_ctx: tuple[Path, dict[str, str]], monkeypatch: pytest.MonkeyPatch
) -> None:
    res, out = _regen_tree(tmp_path, regen_ctx)
    monkeypatch.setitem(G.C2_REGEN, "cache", tmp_path / "empty-cache")
    with pytest.raises(G.GradeError, match="does not regenerate from the signed runs"):
        G.run_main(res, out, 2, SY.NOTE2)


# -- FX39 (finding I2): grading uses the verified snapshot of the TOPAS records ----------------
@pytest.mark.parametrize("rel", ["topas-c2/case-16.json", "topas-c2/report-only/case-12.json",
                                 "topas/case-1.json",
                                 f"topas-c2/runs/{c2_run_id(16, 0)}.json"])  # fmt: skip
def test_fx39_change_after_regeneration_does_not_reach_the_grade(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, rel: str
) -> None:
    res, out = _all_c2(tmp_path)
    which = "blind" if rel.endswith("case-16.json") else "main"
    main = G.run_main(res, out, 2, NOTE2)
    ref = G.grade_c2(res, which, NOTE2, main)
    original = (res / rel).read_bytes()
    name = "c1_regenerate" if rel.startswith("topas/") else "c2_regenerate"
    real = getattr(G, name)
    first: dict[str, bytes] = {}  # the regeneration is from the signed runs: it does not change

    def regenerate_then_change(*a: Any) -> dict[str, bytes]:
        if not first:
            first.update(real(*a))
        (res / rel).write_bytes(original + b"\n ")
        return dict(first)

    monkeypatch.setattr(G, name, regenerate_then_change)
    # the snapshot is the verified record: the replacement is read by neither grade nor digest
    got = G.grade_c2(res, which, NOTE2, main)
    assert (res / rel).read_bytes() != original
    assert got == ref
    assert got["input_digests"][rel] == G.sha(original)


def test_fx39_bytes_read_before_regeneration_must_be_the_regenerated_ones(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    res, _out = _all_c2(tmp_path)
    real = G.c2_regenerate
    rel = "topas-c2/index.json"

    def regenerate_other(*a: Any) -> dict[str, bytes]:
        return {**real(*a), rel: b"{}"}

    monkeypatch.setattr(G, "c2_regenerate", regenerate_other)
    with pytest.raises(G.GradeError, match="differ from the record regenerated"):
        G.c2_gate(res, NOTE2)


# -- FX39 (G-1, G-2): one read of the seal manifest and of main-c2.json ------------------------
def test_fx39_summaries_use_the_manifest_checked_against_the_note(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    res, _out = _all_c2(tmp_path)
    name = "summary-case1.json"
    real = G.verify_seal_c2

    def then_change(*a: Any) -> dict[str, Any]:
        man = real(*a)
        f = res / name
        f.write_bytes(f.read_bytes() + b"\n")  # the summary and the manifest changed to match
        disk = json.loads((res / "seal-manifest.json").read_text())
        disk["digests"][f"summary/{name}"] = G.sha(f.read_bytes())
        (res / "seal-manifest.json").write_text(json.dumps(disk))
        return man

    monkeypatch.setattr(G, "verify_seal_c2", then_change)
    with pytest.raises(G.GradeError, match="sha256 differs from seal-manifest.json"):
        G.verify_summaries(res, [name], NOTE2)


def test_fx39_cons5_takes_names_and_digests_from_one_manifest(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    res, out = _all_c2(tmp_path)
    G.run_cons5(res, out, 2, NOTE2)
    real = G.verify_summaries

    def change_then_verify(*a: Any, **k: Any) -> dict[str, Any]:
        f = res / "seal-manifest.json"
        disk = json.loads(f.read_text())
        del disk["digests"]["summary/summary-case1.json"]
        f.write_text(json.dumps(disk))
        return real(*a, **k)

    monkeypatch.setattr(G, "verify_summaries", change_then_verify)
    G.run_cons5(res, tmp_path / "again", 2, NOTE2)
    assert (tmp_path / "again/cons5-c2.json").read_bytes() == (out / "cons5-c2.json").read_bytes()


def test_fx39_cons5_reads_the_seal_manifest_once(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    res, out = _all_c2(tmp_path)
    reads: list[str] = []
    real_text, real_bytes = Path.read_text, Path.read_bytes

    def count(p: Path) -> None:
        if p == res / "seal-manifest.json":
            reads.append(p.name)

    def read_text(self: Path, *a: Any, **k: Any) -> str:
        count(self)
        return real_text(self, *a, **k)

    def read_bytes(self: Path) -> bytes:
        count(self)
        return real_bytes(self)

    monkeypatch.setattr(Path, "read_text", read_text)
    monkeypatch.setattr(Path, "read_bytes", read_bytes)
    G.run_cons5(res, out, 2, NOTE2)
    assert len(reads) == 1


# -- FX40 (J1) / FX41 (K1, K2): the campaign-2 seal note and manifest are pinned in the grader ---
SEALED = G.RESULTS


def _sealed_copy(tmp_path: Path) -> Path:
    """The committed seal manifest and sealed summaries of campaign 2, copied."""
    res = tmp_path / "results"
    res.mkdir()
    for f in [SEALED / "seal-manifest.json", *SEALED.glob("summary-*.json")]:
        shutil.copyfile(f, res / f.name)
    return res


def _no_process(monkeypatch: pytest.MonkeyPatch) -> None:
    """Every git lookup of these scripts starts a process through ``subprocess.Popen``."""

    def refuse(*a: Any, **k: Any) -> Any:
        raise AssertionError(f"a process was started: {a[:1]}")

    monkeypatch.setattr(subprocess, "Popen", refuse)


def _edit_manifest(res: Path, fn: Any) -> None:
    f = res / "seal-manifest.json"
    man = json.loads(f.read_text())
    fn(man["digests"])
    f.write_text(json.dumps(man))


def _changed_summary(res: Path) -> None:
    f = res / "summary-case1.json"
    f.write_bytes(f.read_bytes() + b"\n")
    _reseal(res, f.name)


def _missing_unit(res: Path) -> None:
    _edit_manifest(res, lambda d: d.pop("summary/summary-case1.json"))


def _additional_unit(res: Path) -> None:
    shutil.copyfile(res / "summary-case1.json", res / "summary-case99.json")
    _edit_manifest(res, lambda d: d.update(
        {"summary/summary-case99.json": d["summary/summary-case1.json"]}))  # fmt: skip


@pytest.mark.parametrize(
    "cmd,change",
    [
        pytest.param("cons5", _changed_summary, id="cons5-changed-summary"),
        pytest.param("main", _changed_summary, id="main-changed-summary"),
        pytest.param("cons5", lambda res: _edit_manifest(res, dict.clear), id="cons5-empty-map"),
        pytest.param("cons5", _missing_unit, id="cons5-missing-unit"),
    ],
)
def test_fx40_altered_seal_manifest_is_refused(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    cmd: str,
    change: Any,
) -> None:
    _no_process(monkeypatch)
    res, out = _sealed_copy(tmp_path), tmp_path / "grading"
    change(res)
    assert G.main([cmd, "--campaign", "2", "--results", str(res), "--out", str(out)]) == 2
    assert "sealed campaign-2 manifest pinned in the grader" in capsys.readouterr().err
    assert not out.exists()


@pytest.mark.parametrize("change", [_missing_unit, _additional_unit])
def test_fx40_cons5_requires_exactly_the_sealed_units(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, change: Any
) -> None:
    monkeypatch.setattr(G, "require_sealed_manifest_c2", lambda raw, note: None)
    res, out = _sealed_copy(tmp_path), tmp_path / "grading"
    change(res)
    note = G.parse_note2(G.PLAN.read_text())
    with pytest.raises(G.GradeError, match="exactly the 33 sealed units"):
        G.run_cons5(res, out, 2, note)
    assert not out.exists()


def test_fx41_pins_equal_the_committed_note_and_manifest() -> None:
    assert G.parse_note2(G.PLAN.read_text()) == G.C2_SEAL_NOTE
    assert G.dumps(G.parse_note2(G.PLAN.read_text())) == G.dumps(G.C2_SEAL_NOTE)
    assert G.sha((SEALED / "seal-manifest.json").read_bytes()) == G.C2_SEAL_MANIFEST_SHA256


def _altered_plan(tmp_path: Path, key: str, value: Any) -> Path:
    """The committed plan with one value of the JSON line of seal note 2 changed."""
    lines = G.PLAN.read_text().split("\n")
    (i,) = [i for i, ln in enumerate(lines) if ln.startswith('{"campaign": 2, "evidence_sha"')]
    note = json.loads(lines[i])
    assert key in note and json.dumps(note[key]) != json.dumps(value)
    lines[i] = json.dumps({**note, key: value})
    plan = tmp_path / "plan.md"
    plan.write_text("\n".join(lines))
    assert G.dumps(G.parse_note2(plan.read_text())) != G.dumps(G.C2_SEAL_NOTE)
    return plan


NOTE_ALTERATIONS = [(k, "0" + v[1:] if v[0] != "0" else "1" + v[1:])
                    for k, v in G.C2_SEAL_NOTE.items() if k != "campaign"] + [
    ("campaign", 2.0)
]  # fmt: skip


@pytest.mark.parametrize("cmd", ["cons5", "main"])
@pytest.mark.parametrize("key,value", NOTE_ALTERATIONS, ids=[k for k, _ in NOTE_ALTERATIONS])
def test_fx41_altered_seal_note_is_refused(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    cmd: str,
    key: str,
    value: Any,
) -> None:
    _no_process(monkeypatch)
    res, out = _sealed_copy(tmp_path), tmp_path / "grading"
    plan = _altered_plan(tmp_path, key, value)
    args = ["--campaign", "2", "--plan", str(plan), "--results", str(res), "--out", str(out)]
    assert G.main([cmd, *args]) == 2
    assert "differs from the seal note 2 pinned in the grader" in capsys.readouterr().err
    assert not out.exists()


def test_fx41_another_seal_with_matching_manifest_and_summary_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    _no_process(monkeypatch)
    res, out = _sealed_copy(tmp_path), tmp_path / "grading"
    _changed_summary(res)
    man = json.loads((res / "seal-manifest.json").read_text())
    assert sum(k.startswith("summary/summary-") for k in man["digests"]) == 33
    plan = _altered_plan(tmp_path, "seal_manifest_commit", "0" * 40)
    args = ["--campaign", "2", "--plan", str(plan), "--results", str(res), "--out", str(out)]
    assert G.main(["cons5", *args]) == 2
    assert "differs from the seal note 2 pinned in the grader" in capsys.readouterr().err
    assert not out.exists()


def test_fx41_committed_manifest_gives_the_committed_cons5(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _no_process(monkeypatch)
    assert len(G.C2_SEALED_SUMMARIES) == 33
    res, out = _sealed_copy(tmp_path), tmp_path / "grading"
    assert G.main(["cons5", "--campaign", "2", "--results", str(res), "--out", str(out)]) == 0
    assert (out / "cons5-c2.json").read_bytes() == (SEALED / "grading/cons5-c2.json").read_bytes()
