"""V3-007 S8 evidence records: layout, verdicts, commits, signatures and hygiene.

CI-cheap (JSON parsing only, no transport). Every verdict asserted here is the one the READMEs of
``validation/results/results-format/v3-007`` state. Not a clinical claim.
"""

from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path
from typing import Any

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
    records = (HR / "host-records").glob("*.json")
    files = sorted(f for f in records if not f.name.endswith(".output-manifest.json"))
    assert {f.stem for f in files} == set(HR_RECORDS)
    for f in files:
        short, ok, code = HR_RECORDS[f.stem]
        r = _j(f)
        assert r["attestation"]["signer"] == "host-runner", f.stem
        assert r["sha"].startswith(short) and r["sha_after"] == r["sha"], f.stem
        assert r["succeeded"] is ok and r["exit_code"] == code, f.stem
        assert r["dirty_before"] is False and r["timed_out"] is False, f.stem


REPO = Path(__file__).resolve().parents[2]
TRUST = REPO / "infrastructure" / "keys" / "trusted_attestation_keys.json"
HOST_RUNNER_KEY_ID = "4d02f521f3fb9344"
# which signed run publishes which committed HR files (the three final parts at 7b79878d; the
# preserved first part 2 at dc6c8809)
FINAL_RUNS = (
    "RUN-20261128T220447Z-e1186f04",
    "RUN-20261128T215646Z-39598676",
    "RUN-20261128T215733Z-476e91a9",
)
ATTEMPT1_RUN = "RUN-20261128T215257Z-ddd3488c"


def _attest() -> Any:
    if str(REPO) not in sys.path:
        sys.path.insert(0, str(REPO))
    from infrastructure.experiment_v3 import attest

    return attest


def _sha256(path: Path) -> str:
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def _manifest_digest(entries: dict[str, str]) -> str:
    """The host runner's rule (``infrastructure/host_runner/host_runner.py``
    ``output_manifest_sha256``): sha256 over the lines ``f"{relative path}\\0{sha256}\\n"`` of
    every regular output file, sorted AS PATHS (componentwise, as ``pathlib`` orders them: a
    bundle directory ``r9k0/`` sorts before ``r9k0-cold.perf.json``; a plain string sort differs,
    which is why ``r2_io.published_manifest`` does not reproduce runs with such siblings)."""
    keyed = {Path(k): v for k, v in entries.items()}
    lines = "".join(f"{k.as_posix()}\0{keyed[k]}\n" for k in sorted(keyed))
    return hashlib.sha256(lines.encode("utf-8")).hexdigest()


def test_host_records_verify_against_the_trusted_key() -> None:
    """Every host-runner record carries a valid Ed25519 attestation by the trusted host-runner
    key (``infrastructure/keys/trusted_attestation_keys.json``), checked with the repository's
    verifier, never by the record's own ``signer`` string."""
    trusted = _attest().load_trusted(TRUST)
    for run_id in HR_RECORDS:
        rec = _j(HR / "host-records" / f"{run_id}.json")
        status, why = _attest().classify_record(rec, trusted, "host-runner")
        assert status == "verified", f"{run_id}: {status} ({why})"
        assert rec["attestation"]["key_id"] == HOST_RUNNER_KEY_ID, run_id
        assert rec["run_id"] == run_id and rec["task_id"] == "V3-007", run_id
        assert rec["committed_state_unchanged"] is True, run_id


def test_committed_output_manifests_reproduce_the_signed_digests() -> None:
    """``<run>.output-manifest.json`` lists every published output file of the run with its
    sha256 (the bundles stay uncommitted, REG-4); the digest recomputed from that list by the
    runner's rule equals the signed ``output_manifest_sha256`` of the verified record, so the
    entry list is bound to the signature."""
    for run_id in HR_RECORDS:
        rec = _j(HR / "host-records" / f"{run_id}.json")
        man = _j(HR / "host-records" / f"{run_id}.output-manifest.json")
        assert man["run_id"] == run_id and man["entries"], run_id
        assert all(re.fullmatch(r"[0-9a-f]{64}", v) for v in man["entries"].values()), run_id
        assert all(not k.startswith("/") for k in man["entries"]), run_id  # relative paths only
        assert _manifest_digest(man["entries"]) == rec["output_manifest_sha256"], run_id
        assert man["output_manifest_sha256"] == rec["output_manifest_sha256"], run_id


def test_every_committed_hr_file_is_bound_to_a_signed_manifest_entry() -> None:
    """Every record, log and prediction file under hr/ (except the READMEs and the host records
    themselves) is byte-identical to the entry of the signed output manifest of the run that
    produced it: the final parts at 7b79878d, the preserved first part 2 at dc6c8809."""
    mans = {r: _j(HR / "host-records" / f"{r}.output-manifest.json")["entries"] for r in HR_RECORDS}
    checked = 0
    for p in sorted(HR.rglob("*")):
        if not p.is_file() or "host-records" in p.parts or p.name == "README.md":
            continue
        rel = p.relative_to(HR).as_posix()
        if rel.startswith("attempt-1-part2-dc6c8809/"):
            key, runs = "validation/generated/inf7-hr/" + rel.split("/", 1)[1], (ATTEMPT1_RUN,)
        else:
            key, runs = "validation/generated/inf7-hr/" + rel, FINAL_RUNS
        digest = _sha256(p)
        assert any(mans[r].get(key) == digest for r in runs), f"{rel}: not bound to {runs}"
        checked += 1
    assert checked >= 150, checked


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
