"""V3-007 S8 evidence records: layout, verdicts, commits, signatures and hygiene.

CI-cheap (JSON parsing only, no transport). Every verdict asserted here is the one the READMEs of
``validation/results/results-format/v3-007`` state. Not a clinical claim.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2] / "validation" / "results" / "results-format" / "v3-007"
LV, HR = ROOT / "lv", ROOT / "hr"
LV_SHA = "dc6c88096085bb48df1c51c248d4cf7d534b50c0"
HR_SHA = "7b79878d4a2489977e2004baffee803254a1aab5"
TREE = "3845bd83165b96cb12f23394069cff76ab6533db"
HOME = re.compile(r"/home/|/Users/|/root/")

LV_SUMMARIES = "r0k0 r1k0 r2k0 r4k0 r4k1 r4k2 r6k0 r6k1 r6k2 r7k0 r8k0 r11k0".split()
HR_SUMMARIES = "r0k0 r1k0 r2k0 r3k0 r3k0-cpu r4k0 r5k0 r5k1 r5k2 r10k0".split()
HR_RECORDS = {  # run id -> (commit, succeeded, exit code)
    "RUN-20261128T214933Z-6a119610": ("dc6c8809", True, 0),
    "RUN-20261128T215257Z-ddd3488c": ("dc6c8809", False, 1),
    "RUN-20261128T215646Z-39598676": ("7b79878d", True, 0),
    "RUN-20261128T215733Z-476e91a9": ("7b79878d", True, 0),
    "RUN-20261128T220447Z-e1186f04": ("7b79878d", True, 0),
}
REQUIRED_METRICS = (
    "wall_seconds", "histories_per_second", "cold_start_seconds", "compilation_seconds",
    "host_seconds", "gpu_kernel_seconds", "gpu_peak_mib", "host_peak_mib", "save_seconds",
    "bundle_bytes",
)  # fmt: skip


def _j(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def test_layout_has_the_files_the_readmes_name() -> None:
    names = [LV / f"{n}.summary.json" for n in LV_SUMMARIES]
    names += [LV / n for n in ("compare-lv.json", "coverage-UNC-2.json", "scaling-UNC-3.json")]
    names += [LV / f"clean-process-r{i}k0.json" for i in range(3)]
    names += [LV / "repro" / "reproduce-r11k0.json", LV / "attempt-1-9ddf795d" / "compare-lv.json"]
    names += [HR / f"{n}.summary.json" for n in HR_SUMMARIES]
    names += [HR / n for n in ("compare-hr.json", "coverage-UNC-2-HR.json", "coverage-PAR-2.json")]
    names += [HR / "prov7.json", HR / "mem1-warp-cuda.json", HR / "vc-predictions.json"]
    names += [HR / f"pytest-{n}.json" for n in ("CAP-1-HR", "REG-1-HR", "A9-HR")]
    names += [HR / f"host-summary-part{p}.json" for p in (1, 2, 3)]
    names += [HR / f"clean-process-r{i}k0.json" for i in (0, 1, 3)]
    names += [ROOT / "README.md", HR / "README.md"]
    names += [HR / "attempt-1-part2-dc6c8809" / "host-summary-part2.json"]
    missing = [str(p.relative_to(ROOT)) for p in names if not p.is_file()]
    assert not missing, missing


def test_no_array_or_bundle_in_the_evidence_root() -> None:
    assert not list(ROOT.rglob("*.npz")) and not list(ROOT.rglob("*.npy"))
    assert not [p for p in ROOT.rglob("*") if p.is_dir() and p.name.endswith(".ionmc")]
    assert not list(ROOT.rglob("manifest.json")) and not list(ROOT.rglob("result.json"))


@pytest.mark.parametrize(
    "tier,names,sha", [("lv", LV_SUMMARIES, LV_SHA), ("hr", HR_SUMMARIES, HR_SHA)]
)
def test_run_summaries_exit_codes_and_commit(tier: str, names: list[str], sha: str) -> None:
    base = LV if tier == "lv" else HR
    for n in names:
        s = _j(base / f"{n}.summary.json")
        assert s["code"]["git_commit"] == sha, n
        assert s["code"]["package_tree_oid"] == TREE, n
        assert s["code"]["git_dirty"] is False and s["code"]["source"] == "git", n
        assert set(s["exit_codes"].values()) <= {0}, (n, s["exit_codes"])


def test_lv_and_hr_verdict_records() -> None:
    recs = [
        LV / "compare-lv.json", LV / "coverage-UNC-2.json", LV / "scaling-UNC-3.json",
        LV / "repro" / "reproduce-r11k0.json", HR / "compare-hr.json",
        HR / "coverage-UNC-2-HR.json", HR / "coverage-PAR-2.json", HR / "prov7.json",
        HR / "mem1-warp-cuda.json",
        *(LV / f"clean-process-r{i}k0.json" for i in range(3)),
        *(HR / f"clean-process-r{i}k0.json" for i in (0, 1, 3)),
    ]  # fmt: skip
    for p in recs:
        assert _j(p)["verdict"] == "PASS", p.name
    for tier in (LV, HR):
        c = _j(tier / ("compare-lv.json" if tier is LV else "compare-hr.json"))
        assert all(not p["not_allowed"] for p in c["pairs"]), tier.name
        assert c["par"]["PAR-1"]["verdict"] == "PASS" and c["par"]["PAR-1"]["max_abs_z"] <= 4.0
    assert _j(HR / "compare-hr.json")["par"]["PAR-2"]["verdict"] == "PASS"
    assert _j(LV / "repro" / "reproduce-r11k0.json")["arrays_equal"] is True
    assert _j(HR / "prov7.json")["bundle_code"]["git_commit"] == HR_SHA
    for g in _j(HR / "mem1-warp-cuda.json")["groups"]:
        assert g["ok"] and g["peak_bytes"] <= g["estimate_bytes"] <= 1.5 * g["peak_bytes"]


def test_pytest_records_and_zero_skips() -> None:
    expect = {"CAP-1-HR": 33, "REG-1-HR": 5, "A9-HR": 1}
    for name, passed in expect.items():
        r = _j(HR / f"pytest-{name}.json")
        assert r["exit_code"] == 0 and r["zero_skip_ok"] is True, name
        assert r["counts"]["passed"] == passed and "skipped" not in r["counts"], name


def test_host_summaries_and_failed_first_attempt() -> None:
    for p in (1, 2, 3):
        h = _j(HR / f"host-summary-part{p}.json")
        assert h["verdict"] == "PASS" and h["failures"] == [] and h["partial"] is False
        assert h["sha"] == HR_SHA and h["tree_oid"] == TREE
        assert all(r["outcome"] in ("PASS", "recorded") for r in h["rows"].values())
    assert (
        _j(HR / "host-summary-part2.json")["rows"]["A9-HR"]["persisted"]["backend"] == "warp-cuda"
    )
    bad = _j(HR / "attempt-1-part2-dc6c8809" / "host-summary-part2.json")
    assert bad["verdict"] == "FAIL" and bad["sha"] == LV_SHA
    assert bad["rows"]["MEM-1-HR"]["outcome"] == "FAIL"
    assert _j(HR / "attempt-1-part2-dc6c8809" / "pytest-CAP-1-HR.json")["exit_code"] == 0


def test_host_records_are_signed_with_the_expected_shas() -> None:
    files = sorted((HR / "host-records").glob("*.json"))
    assert {f.stem for f in files} == set(HR_RECORDS)
    for f in files:
        short, ok, code = HR_RECORDS[f.stem]
        r = _j(f)
        assert r["attestation"]["signer"] == "host-runner", f.stem
        assert r["sha"].startswith(short) and r["sha_after"] == r["sha"], f.stem
        assert r["succeeded"] is ok and r["exit_code"] == code, f.stem
        assert r["dirty_before"] is False and r["timed_out"] is False, f.stem


def test_perf_records_carry_every_metric() -> None:
    files = sorted(HR.glob("perf-r9k*.json"))
    assert len(files) == 21
    for f in files:
        r = _j(f)
        m = r["metrics"]
        assert r["gating"] is False and r["partial"] is False and r["missing"] == [], f.name
        assert r["exit_code"] == 0 and r["bundle_verified"] is True, f.name
        assert all(m.get(k) is not None for k in REQUIRED_METRICS), f.name
        assert m["kernel_timing_method"] == "cuda-events", f.name
        assert r["cold_cache"]["entries_before"] == 0, f.name
        assert r["code"]["git_commit"] == HR_SHA, f.name


def test_preserved_lv_failure_names_exactly_the_ten_sparse_pointers() -> None:
    c = _j(LV / "attempt-1-9ddf795d" / "compare-lv.json")
    assert c["verdict"] == "FAIL"
    for pair in c["pairs"]:
        na = pair["not_allowed"]
        assert len(na) == 10 and len(set(na)) == 10
        assert "/influence/nnz" in na
        assert (
            sum(p.startswith("/arrays/") and p.endswith("/shape/1") for p in na)
            + sum(p.startswith("/arrays/") and p.endswith("/shape/0") for p in na)
            == 9
        ), na


def test_records_contain_no_home_path() -> None:
    bad = []
    for p in list(ROOT.rglob("*.summary.json")) + list(ROOT.rglob("compare-*.json")):
        if HOME.search(p.read_text(encoding="utf-8")):
            bad.append(str(p.relative_to(ROOT)))
    assert not bad, bad
