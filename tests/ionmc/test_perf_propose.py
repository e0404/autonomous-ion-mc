# ruff: noqa: E501
"""CI-safe tests of the fail-closed evidence-lineage check of ``perf_propose`` (A-10 clarification 1 (5))."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[2]
SHA = "a" * 40
TREE = "b" * 40


def _mod() -> Any:
    name = "perf_propose_lineage_under_test"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(
        name, REPO / "benchmarks/transport/perf_propose.py"
    )
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def _runs() -> list[dict[str, Any]]:
    return [
        {
            "r": r,
            "kind": "timed",
            "exit_code": 0,
            "histories_per_second": 50.0 + r,
            "wall_seconds": 100.0,
            "host_peak_mib": 900.0,
        }
        for r in range(3)
    ]


def _pt(p: int, workload: str, backend: str, n: int, status: str = "RECORDED") -> dict[str, Any]:
    refusal = None if status == "RECORDED" else {"class": "BudgetRefusal", "message": "synthetic"}
    return {"p": p, "workload": workload, "backend": backend, "variant": "", "status": status, "refusal": refusal,
            "run": {"n": n}, "runs": _runs() if status == "RECORDED" else [], "accuracy": {"max_voxel_rel_se": 0.02}}  # fmt: skip


def _rec(job: str = "J3", attempt: int = 1, status: str = "RECORDED", **kw: Any) -> dict[str, Any]:
    pts = (
        [_pt(0, "CF-DL", "python", 1000)]
        if job == "J3"
        else [_pt(2, "CF-DL", "warp-cpu", 8304, "NOT_RUNNABLE")]
    )
    rec = {"schema": "ionmc-perf-calib-1", "job": job, "attempt": attempt, "status": status, "dirty": False,
           "code_sha": SHA, "src_ionmc_tree": TREE,
           "inputs": [{"path": "x.py", "sha256": "c" * 64}], "points": pts}  # fmt: skip
    rec.update(kw)
    return rec


def _refused(records: list[dict[str, Any]], needle: str) -> None:
    out = _mod().propose(records)
    assert out["status"] == "REFUSED" and out["proposal"] is None
    assert any(needle in r for r in out["refused"]), out["refused"]


def test_propose_lineage_accepted() -> None:
    out = _mod().propose([_rec("J3"), _rec("J2", status="NOT_RUNNABLE")])
    assert out["schema"] == "ionmc-perf-proposal-1"
    assert out["measurement_sha"] == SHA and out["src_ionmc_tree"] == TREE
    assert set(out["record_hashes"]) == {"J3-attempt-1", "J2-attempt-1"}
    assert all(len(h) == 64 for h in out["record_hashes"].values())


def test_propose_not_runnable_cells_have_null_targets() -> None:
    out = _mod().propose([_rec("J3"), _rec("J2", status="NOT_RUNNABLE")])
    cell = next(c for c in out["cells"] if c["workload"] == "CF-DL" and c["backend"] == "warp-cpu")
    assert cell["targets"]["histories_per_second"]["value"] is None
    assert "BudgetRefusal" in cell["null_reasons"]["histories_per_second"]


def test_propose_refuses_mixed_sha_and_tree() -> None:
    _refused(
        [_rec("J3"), _rec("J2", status="NOT_RUNNABLE", code_sha="d" * 40)], "more than one code SHA"
    )
    _refused(
        [_rec("J3"), _rec("J2", status="NOT_RUNNABLE", src_ionmc_tree="e" * 40)],
        "more than one src/ionmc tree",
    )


def test_propose_refuses_dirty_smoke_and_bad_status() -> None:
    _refused([_rec("J3", dirty=True)], "dirty")
    _refused([_rec("J3", dirty=None)], "dirty")
    _refused([_rec("J3", smoke=True)], "smoke")
    _refused([_rec("J3", status="FAILED-SMOKE", smoke=True)], "smoke")
    _refused([_rec("J3"), _rec("J2", status="PARTIAL")], "not in")
    _refused([_rec("J3", schema="other")], "schema")
    _refused([], "no records")


def test_propose_failed_needs_superseding_attempt() -> None:
    _refused([_rec("J3", status="FAILED")], "FAILED with no superseding attempt")
    _refused([_rec("J3", attempt=2)], "attempt 2 without a present attempt 1")
    _refused([_rec("J3"), _rec("J3", attempt=2)], "does not supersede")
    _refused([_rec("J3"), _rec("J3")], "more than one record")
    ok = _mod().propose([_rec("J3", status="FAILED"), _rec("J3", attempt=2)])
    assert ok["measurement_sha"] == SHA and set(ok["record_hashes"]) == {"J3-attempt-2"}
    _refused(
        [_rec("J3", status="FAILED", code_sha="d" * 40), _rec("J3", attempt=2)],
        "more than one code SHA",
    )


def test_propose_refuses_missing_exit_code_and_input_hash() -> None:
    rec = _rec("J3")
    del rec["points"][0]["runs"][1]["exit_code"]
    _refused([rec], "child exit code")
    rec = _rec("J3")
    rec["points"][0]["runs"][0]["exit_code"] = 1
    _refused([rec], "child exit code")
    _refused([_rec("J3", inputs=[{"path": "x.py", "sha256": None}])], "input hashes")
    rec = _rec("J3")
    del rec["inputs"]
    _refused([rec], "input hashes")
    rec = _rec("J3")
    rec["code_sha"] = None
    _refused([rec], "code_sha")


def test_propose_cli_refusal_exits_nonzero_without_markdown(tmp_path: Path) -> None:
    P = _mod()
    d = tmp_path / "recs"
    d.mkdir()
    (d / "J3.json").write_text(json.dumps(_rec("J3", dirty=True)))
    out, md = tmp_path / "t.json", tmp_path / "t.md"
    assert P.main(["propose", "--records", str(d), "--out", str(out), "--markdown", str(md)]) != 0
    assert not md.exists()
    assert json.loads(out.read_text())["status"] == "REFUSED"
    md2 = tmp_path / "t2.md"
    assert (
        P.main(["propose", "--records", str(d), "--markdown", str(md2)]) != 0 and not md2.exists()
    )


def test_propose_cli_accepted_writes_markdown(tmp_path: Path) -> None:
    P = _mod()
    d = tmp_path / "recs"
    d.mkdir()
    (d / "J3.json").write_text(json.dumps(_rec("J3")))
    out, md = tmp_path / "t.json", tmp_path / "t.md"
    assert P.main(["propose", "--records", str(d), "--out", str(out), "--markdown", str(md)]) == 0
    assert SHA in md.read_text()


def test_propose_file_hash_matches_bytes(tmp_path: Path) -> None:
    import hashlib

    P = _mod()
    f = tmp_path / "J3.json"
    f.write_text(json.dumps(_rec("J3")))
    digest = hashlib.sha256(f.read_bytes()).hexdigest()
    (tmp_path / "summary.json").write_text(
        json.dumps({"jobs": [{"job": "J3", "attempt": 1, "record_sha256": digest}]})
    )
    recs, digs, declared = P.load_record_files(tmp_path)
    out = P.propose(recs, digs, declared)
    assert out["record_hashes"] == {"J3-attempt-1": digest} == out["record_file_sha256"]


def test_propose_tampered_file_refused(tmp_path: Path) -> None:
    import hashlib

    P = _mod()
    f = tmp_path / "J3.json"
    f.write_text(json.dumps(_rec("J3")))
    digest = hashlib.sha256(f.read_bytes()).hexdigest()
    (tmp_path / "summary.json").write_text(
        json.dumps({"jobs": [{"job": "J3", "attempt": 1, "record_sha256": digest}]})
    )
    f.write_text(json.dumps(_rec("J3", label="tampered")))
    recs, digs, declared = P.load_record_files(tmp_path)
    out = P.propose(recs, digs, declared)
    assert out["status"] == "REFUSED" and any("record_sha256" in r for r in out["refused"])


def test_propose_j0_validate_only_is_lineage_checked_and_yields_no_target() -> None:
    j0 = _rec("J0", validate_only=True, points=[_pt(2, "CF-DL", "warp-cpu", 1000, "VALIDATE_OK")])
    out = _mod().propose([j0])
    assert (
        out["status"] != "REFUSED"
        and out["record_ids"] == []
        and "J0-attempt-1" not in out["record_hashes"]
    )
    assert all(c["record_id"] is None for c in out["cells"])
    out = _mod().propose([_rec("J3"), j0])
    assert out["record_ids"] == ["J3-attempt-1"]
    _refused([_rec("J3"), {**j0, "code_sha": "f" * 40}], "more than one code SHA")
    _refused([_rec("J3"), {**j0, "dirty": True}], "dirty")
