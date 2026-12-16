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
           "code_sha": SHA, "src_ionmc_tree": TREE, "scripts_tree_sha256": "f" * 64,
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


def test_propose_refuses_mixed_tree_but_not_mixed_evidence_commit_sha() -> None:
    # A-10 clarification 2 (1): one measurement tree; job commits may differ by evidence commits (git-checked
    # by anchor_reasons), so the pure rule accepts two SHAs with one tree and states no single measurement SHA
    out = _mod().propose([_rec("J3"), _rec("J2", status="NOT_RUNNABLE", code_sha="d" * 40)])
    assert (
        out["status"] != "REFUSED" and out["measurement_sha"] is None and out["anchored"] is False
    )
    _refused(
        [_rec("J3"), _rec("J2", status="NOT_RUNNABLE", scripts_tree_sha256="0" * 64)],
        "more than one scripts tree",
    )
    _refused([_rec("J3", scripts_tree_sha256=None)], "scripts_tree_sha256")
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
        [_rec("J3", status="FAILED", src_ionmc_tree="d" * 40), _rec("J3", attempt=2)],
        "more than one src/ionmc tree",
    )


def test_propose_refuses_missing_exit_code_and_input_hash() -> None:
    rec = _rec("J3")
    del rec["points"][0]["runs"][1]["exit_code"]
    _refused([rec], "child exit code")
    rec = _rec("J3")
    rec["points"][0]["runs"][0]["exit_code"] = 1
    _refused([rec], "child exit code")
    _refused([_rec("J3", inputs=[{"path": "x.py", "sha256": None}])], "input hashes")
    _refused([_rec("J3", inputs=[{"path": "x.py", "sha256": "c" * 63}])], "input hashes")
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


def _head() -> str:
    import subprocess

    return subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True, check=True
    ).stdout.strip()


def _git_sha256(sha: str, path: str) -> str:
    import hashlib
    import subprocess

    blob = subprocess.run(
        ["git", "show", f"{sha}:{path}"], cwd=REPO, capture_output=True, check=True
    ).stdout
    return hashlib.sha256(blob).hexdigest()


VM_SEED = bytes(range(32, 64))  # throwaway validation-manager key of the synthetic inventories


def _signed_inventory(root: Path, vid: str, hosts: Path, rids: list[str] | None = None) -> str:
    """A synthetic signed inventory record (the local-validation shape, signed with a throwaway validation-manager
    key by the shared ``attest.sign_record``: canonical JSON of the record without ``attestation``) listing
    ``rids`` (default: every materialized record) with their file digests; returns its sha256."""
    import hashlib
    import importlib

    at = importlib.import_module("infrastructure.experiment_v3.attest")
    rids = sorted(f.stem for f in hosts.glob("*.json")) if rids is None else sorted(rids)
    pairs = [[r, hashlib.sha256((hosts / f"{r}.json").read_bytes()).hexdigest()] for r in rids]
    rec = {"schema_version": 1, "validation_id": vid, "task_id": "V3-009",
           "recorded_at_utc": "2026-12-16T00:00:00+00:00", "suite": "v3-009-perfcal-inventory", "status": "passed",
           "summary": "perfcal inventory", "details": {"inventory": {"total_runs": len(pairs), "records": pairs}},
           "git_branch": "task/x", "git_sha": _head(), "worktree": "/x"}  # fmt: skip
    root.mkdir(parents=True, exist_ok=True)
    f = root / f"{vid}.json"
    f.write_text(
        json.dumps(at.sign_record(rec, at.keypair_from_seed(VM_SEED), "validation-manager"))
    )
    return hashlib.sha256(f.read_bytes()).hexdigest()


def _trust(at: Any, kp: Any) -> dict[str, Any]:
    vm = at.keypair_from_seed(VM_SEED)
    return {
        "host-runner": {kp.key_id: kp.public_key.hex()},
        "validation-manager": {vm.key_id: vm.public_key.hex()},
    }


def _anchored_dir(
    tmp_path: Path, monkeypatch: Any, summary: bool = True, attempt: int = 1, **kw: Any
) -> tuple[Path, Path]:
    """An anchored tracked dir: one record at HEAD whose input is a file committed at HEAD, bound as ``bind`` does
    (``published_sha256`` / ``output_manifest_sha256`` seal) to a synthetic host-run record SIGNED with a throwaway
    ed25519 key whose trust map is injected into the shared verifier (``perf_calibration.pinned_trust``), and
    summary.json."""
    import hashlib
    import importlib

    pc = _mod()._perfcal()
    if str(REPO) not in sys.path:
        sys.path.insert(0, str(REPO))
    at = importlib.import_module("infrastructure.experiment_v3.attest")
    head = _head()
    d, hosts = tmp_path / "recs", tmp_path / "hosts"
    d.mkdir(parents=True)
    hosts.mkdir()
    inp = "benchmarks/transport/perf_propose.py"
    rec = _rec("J3", code_sha=head, cumulative_hours_in=0.0, j0_path=None, attempt=attempt,
               inputs=[{"path": inp, "sha256": _git_sha256(head, inp)}])  # fmt: skip
    inv_root = tmp_path / "inv"
    rec.update(host_runs_total=0, host_run_ids_seen=[], inventory_id="VAL-run-p1",
               inventory_sha256=_signed_inventory(inv_root, "VAL-run-p1", hosts, []))  # fmt: skip
    rec.update(kw)
    psha = hashlib.sha256(pc.dumps(rec).encode()).hexdigest()
    # the published outputs are not reachable here: the retained manifest map is the seal
    pm = {
        f"{pc.DEFAULT_OUT_REL}/J3-attempt-{attempt}.json": psha,
        "benchmarks/generated/x.log": "e" * 64,
    }
    manifest = pc.manifest_digest(pm)
    kp = at.keypair_from_seed(bytes(range(32)))
    hr = at.sign_record({"task_id": "V3-009", "sha": head, "sha_after": head, "run_id": "RUN-p1",
                         "argv": pc.expected_argv("J3", attempt, 0.0, None, 0, "VAL-run-p1"), "exit_code": 0, "succeeded": True,
                         "timed_out": False, "dirty_before": False, "dirty_after": False,
                         "committed_state_unchanged": True, "duration_seconds": 60.0,
                         "output_manifest_sha256": manifest}, kp, "host-runner")  # fmt: skip
    (hosts / "RUN-p1.json").write_text(json.dumps(hr))
    monkeypatch.setattr(pc, "pinned_trust", lambda: _trust(at, kp))
    hsha = hashlib.sha256((hosts / "RUN-p1.json").read_bytes()).hexdigest()
    bsha = _signed_inventory(inv_root, "VAL-bind-p1", hosts, ["RUN-p1"])
    bound = {**rec, "run_id": "RUN-p1", "host_record_sha256": hsha, "signed_duration_seconds": 60.0,
             "published_sha256": psha, "output_manifest_sha256": manifest, "published_manifest": pm,
             "bind_inventory_id": "VAL-bind-p1", "bind_inventory_sha256": bsha}  # fmt: skip
    f = d / f"J3-attempt-{attempt}.json"
    f.write_text(pc.dumps(bound))
    if summary:
        _write_summary(d)
    return d, hosts


def _write_summary(d: Path) -> None:
    import hashlib

    jobs: list[dict[str, Any]] = []
    failed: list[dict[str, Any]] = []
    for f in sorted(d.glob("J*.json")):
        r = json.loads(f.read_text())
        (failed if f.name.endswith(".failed.json") else jobs).append(
            {"job": r["job"], "attempt": r["attempt"], "run_id": r["run_id"],
             "host_record_sha256": r["host_record_sha256"],
             "record_sha256": hashlib.sha256(f.read_bytes()).hexdigest()})  # fmt: skip
    (d / "summary.json").write_text(
        json.dumps(
            {
                "schema": "ionmc-perf-calib-summary-1",
                "jobs": jobs,
                "failed_attempts": failed,
                "host_runs_total_final": len(list((d.parent / "hosts").glob("*.json"))),
                "inventory_final_id": "VAL-final",
                "inventory_final_sha256": _signed_inventory(
                    d.parent / "inv", "VAL-final", d.parent / "hosts"
                ),
            }
        )
    )


def _cli(d: Path, hosts: Path, tmp_path: Path) -> tuple[int, Path, Path]:
    out, md = tmp_path / "t.json", tmp_path / "t.md"
    rc = _mod().main(["propose", "--records", str(d), "--out", str(out), "--markdown", str(md),
                      "--host-records", str(hosts), "--inventory-root", str(hosts.parent / "inv")])  # fmt: skip
    return rc, out, md


def test_propose_cli_accepted_writes_markdown(tmp_path: Path, monkeypatch: Any) -> None:
    d, hosts = _anchored_dir(tmp_path, monkeypatch)
    rc, out, md = _cli(d, hosts, tmp_path)
    assert rc == 0 and _head() in md.read_text()
    assert json.loads(out.read_text())["anchored"] is True


def test_propose_cli_refuses_lone_unanchored_record(tmp_path: Path) -> None:
    d = tmp_path / "recs"
    d.mkdir()
    (d / "J3-attempt-1.json").write_text(json.dumps(_rec("J3")))
    rc, out, md = _cli(d, tmp_path, tmp_path)
    assert rc != 0 and not md.exists()
    assert any("summary.json missing" in r for r in json.loads(out.read_text())["refused"])


def test_propose_cli_refuses_tampered_input_and_missing_host_record(
    tmp_path: Path, monkeypatch: Any
) -> None:
    d, hosts = _anchored_dir(
        tmp_path / "a",
        monkeypatch,
        inputs=[{"path": "benchmarks/transport/perf_propose.py", "sha256": "c" * 64}],
    )
    rc, out, md = _cli(d, hosts, tmp_path / "a")
    assert rc != 0 and not md.exists()
    assert any(
        "differs from the artifact bytes" in r for r in json.loads(out.read_text())["refused"]
    )
    d, hosts = _anchored_dir(tmp_path / "b", monkeypatch)
    (hosts / "RUN-p1.json").unlink()
    rc, out, md = _cli(d, hosts, tmp_path / "b")
    assert rc != 0 and any("not materialized" in r for r in json.loads(out.read_text())["refused"])
    d, hosts = _anchored_dir(tmp_path / "c", monkeypatch, summary=False)
    rc, out, md = _cli(d, hosts, tmp_path / "c")
    assert rc != 0 and any(
        "summary.json missing" in r for r in json.loads(out.read_text())["refused"]
    )


def test_render_markdown_refuses_unanchored_proposal() -> None:
    import pytest

    with pytest.raises(SystemExit, match="not anchored"):
        _mod().render_markdown(_mod().propose([_rec("J3")]))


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
    _refused([_rec("J3"), {**j0, "src_ionmc_tree": "f" * 40}], "more than one src/ionmc tree")
    _refused([_rec("J3"), {**j0, "dirty": True}], "dirty")


def test_propose_cli_refuses_unsigned_untrusted_and_mutated_metric(
    tmp_path: Path, monkeypatch: Any
) -> None:
    pc = _mod()._perfcal()
    # a mutated metric in the bound record (summary digest updated): only the published_sha256 seal catches it
    d, hosts = _anchored_dir(tmp_path / "a", monkeypatch)
    f = d / "J3-attempt-1.json"
    rec = json.loads(f.read_text())
    rec["points"][0]["runs"][0]["histories_per_second"] = 500.0
    f.write_text(pc.dumps(rec))
    _write_summary(d)
    rc, out, md = _cli(d, hosts, tmp_path / "a")
    assert rc != 0 and not md.exists()
    assert any("published_sha256 seal" in r for r in json.loads(out.read_text())["refused"])
    # the injected trust does not know the key: the shared verifier refuses
    d, hosts = _anchored_dir(tmp_path / "b", monkeypatch)
    monkeypatch.setattr(pc, "pinned_trust", lambda: {"host-runner": {}})
    rc, out, md = _cli(d, hosts, tmp_path / "b")
    assert rc != 0 and any("unverified" in r for r in json.loads(out.read_text())["refused"])
    # a summary entry without record_sha256
    d, hosts = _anchored_dir(tmp_path / "c", monkeypatch)
    sj = json.loads((d / "summary.json").read_text())
    del sj["jobs"][0]["record_sha256"]
    (d / "summary.json").write_text(json.dumps(sj))
    rc, out, md = _cli(d, hosts, tmp_path / "c")
    assert rc != 0 and any("record_sha256" in r for r in json.loads(out.read_text())["refused"])


def test_propose_cli_refuses_duplicate_and_malformed_summary_entries(
    tmp_path: Path, monkeypatch: Any
) -> None:
    """REVIEW-b9828aea F3: raw summary entries are validated before any map is built."""
    for sub, edit, needle in (
        ("a", lambda js: js + [dict(js[0])], "more than once"),
        ("b", lambda js: [{**js[0], "record_sha256": "A" * 64}], "invalid"),
        ("c", lambda js: [{**js[0], "attempt": True}], "invalid"),
        ("d", lambda js: [{**js[0], "job": "J33"}], "invalid"),
        ("e", lambda js: [{**js[0], "record_sha256": "0" * 64}], "file digest differs"),
        ("f", lambda js: js + [{**js[0], "job": "J4"}], "absent"),
    ):
        d, hosts = _anchored_dir(tmp_path / sub, monkeypatch)
        sj = json.loads((d / "summary.json").read_text())
        sj["jobs"] = edit(sj["jobs"])
        (d / "summary.json").write_text(json.dumps(sj))
        rc, out, md = _cli(d, hosts, tmp_path / sub)
        refused = json.loads(out.read_text())["refused"]
        assert rc != 0 and not md.exists() and any(needle in r for r in refused), (sub, refused)


def _failed_attempt_1(d: Path, hosts: Path, monkeypatch: Any) -> None:
    """A bound FAILED attempt 1 of J3 (as ``perf_calibration.bind_failed`` writes it) with its signed host record."""
    import hashlib
    import importlib

    pc = _mod()._perfcal()
    at = importlib.import_module("infrastructure.experiment_v3.attest")
    kp = at.keypair_from_seed(bytes(range(32)))
    head = _head()
    inv_root = d.parent / "inv"
    run_sha = _signed_inventory(inv_root, "VAL-run-p0", hosts, [])
    hr = at.sign_record({"task_id": "V3-009", "sha": head, "run_id": "RUN-p0", "stderr": "boom",
                         "argv": pc.expected_argv("J3", 1, 0.0, None, 0, "VAL-run-p0"), "exit_code": 1, "succeeded": False,
                         "timed_out": False, "dirty_before": False, "duration_seconds": 30.0}, kp, "host-runner")  # fmt: skip
    (hosts / "RUN-p0.json").write_text(json.dumps(hr))
    bind_sha = _signed_inventory(inv_root, "VAL-bind-p0", hosts, ["RUN-p0"])
    rec = {"schema": _mod().FAILED_RECORD_SCHEMA, "job": "J3", "attempt": 1, "status": "FAILED", "dirty": False,
           "smoke": False, "code_sha": head, "src_ionmc_tree": TREE, "scripts_tree_sha256": "f" * 64,
           "cumulative_hours_in": 0.0, "host_runs_total": 0, "inventory_id": "VAL-run-p0", "inventory_sha256": run_sha,
           "bind_inventory_id": "VAL-bind-p0", "bind_inventory_sha256": bind_sha, "j0_path": None, "run_id": "RUN-p0",
           "host_record_sha256": hashlib.sha256((hosts / "RUN-p0.json").read_bytes()).hexdigest(),
           "signed_duration_seconds": 30.0, "exit_code": 1, "timed_out": False, "succeeded": False,
           "stderr_tail": "boom"}  # fmt: skip
    (d / "J3-attempt-1.failed.json").write_text(pc.dumps(rec))


def test_propose_failed_attempt_supersedes_and_is_never_a_target_input(
    tmp_path: Path, monkeypatch: Any
) -> None:
    d, hosts = _anchored_dir(tmp_path / "a", monkeypatch, summary=False, attempt=2)
    _failed_attempt_1(d, hosts, monkeypatch)
    _write_summary(d)
    rc, out, md = _cli(d, hosts, tmp_path / "a")
    assert rc == 0, json.loads(out.read_text()).get("refused")
    doc = json.loads(out.read_text())
    assert doc["record_ids"] == ["J3-attempt-2"] and "J3-attempt-1" not in doc["record_hashes"]
    # attempt 2 without the failed attempt 1: refused
    d, hosts = _anchored_dir(tmp_path / "b", monkeypatch, attempt=2)
    rc, out, md = _cli(d, hosts, tmp_path / "b")
    assert rc != 0 and any(
        "without a present attempt 1" in r for r in json.loads(out.read_text())["refused"]
    )
    # a tampered failed binding: refused by the shared verifier
    d, hosts = _anchored_dir(tmp_path / "c", monkeypatch, summary=False, attempt=2)
    _failed_attempt_1(d, hosts, monkeypatch)
    f = d / "J3-attempt-1.failed.json"
    f.write_text(
        f.read_text().replace('"signed_duration_seconds": 30.0', '"signed_duration_seconds": 3.0')
    )
    _write_summary(d)
    rc, out, md = _cli(d, hosts, tmp_path / "c")
    assert rc != 0 and any(
        "signed_duration_seconds" in r for r in json.loads(out.read_text())["refused"]
    )


def test_propose_cli_refuses_summary_with_stale_host_runs_total_final(
    tmp_path: Path, monkeypatch: Any
) -> None:
    """REVIEW-467ac7ec F1, clarification 3: the summary's final signed inventory must equal the materialized
    records (each verified); an unsigned materialized record refuses (REVIEW-be2a56b9 F2)."""
    import importlib

    at = importlib.import_module("infrastructure.experiment_v3.attest")
    d, hosts = _anchored_dir(tmp_path / "a", monkeypatch)
    (hosts / "RUN-other.json").write_text(json.dumps({"task_id": "V3-009", "run_id": "RUN-other"}))
    rc, out, md = _cli(d, hosts, tmp_path / "a")
    refused = json.loads(out.read_text())["refused"]
    assert (
        rc != 0 and not md.exists() and any("RUN-other.json is unverified" in r for r in refused)
    ), refused
    hr = {"task_id": "V3-009", "run_id": "RUN-other", "sha": _head(), "argv": ["x"]}
    kp = at.keypair_from_seed(bytes(range(32)))
    (hosts / "RUN-other.json").write_text(json.dumps(at.sign_record(hr, kp, "host-runner")))
    rc, out, md = _cli(d, hosts, tmp_path / "a2")
    refused = json.loads(out.read_text())["refused"]
    assert rc != 0 and any("inventory stale" in r for r in refused), refused
    (hosts / "RUN-other.json").unlink()
    rc, out, md = _cli(d, hosts, tmp_path / "b")
    assert rc == 0, json.loads(out.read_text()).get("refused")
