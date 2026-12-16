# ruff: noqa: E501
"""CI-safe tests of the perf_calibration.py --smoke option (no transport, no tables, no host)."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

import pytest

REPO = Path(__file__).resolve().parents[2]


def _pc() -> Any:
    name = "perfcal_smoke_under_test"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(
        name, REPO / "benchmarks/transport/perf_calibration.py"
    )
    assert spec is not None and spec.loader is not None
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


def test_perfcal_smoke_point_caps_and_leaves_frozen_data() -> None:
    pc = _pc()
    before = repr(pc.JOBS)
    for j, pts in pc.JOBS.items():
        for pt in pts:
            if j in (0, 1):
                continue
            s = pc.smoke_point(pt)
            assert (
                isinstance(s.n, int)
                and s.n <= max(40, pt.nbeamlets)
                and s.n % max(pt.nbeamlets, 1) == 0
            )
            assert s.n_batches == 2 and s.budget == "33"
            assert s.grid_mm in (None, 4.0)
            assert len({k for _, k in s.runs}) == len(s.runs)
    assert repr(pc.JOBS) == before


def test_perfcal_summarize_refuses_smoke_records(tmp_path: Path) -> None:
    pc = _pc()
    (tmp_path / "J2-smoke-p0.json").write_text(
        json.dumps({"job": "J2", "smoke": True, "status": "FAILED-SMOKE"})
    )
    with pytest.raises(SystemExit, match="smoke"):
        pc.summarize(tmp_path, tmp_path, {}, tmp_path)


def test_perfcal_frozen_batches_have_no_fallback_in_stubbed_validate() -> None:
    pc = _pc()
    seen: list[int] = []

    def refusing(n: int, b: int, budget: int | None) -> dict[str, Any]:
        seen.append(b)
        msg = "per-batch accumulators need 99999999999 bytes"
        return {
            "accepted": False,
            "class": "UnsupportedCombinationError",
            "message": msg,
            "accumulator_bytes": 99999999999,
        }

    pt = pc.JOBS[2][0]  # CF-DL 2 mm, N = 1000, frozen n_batches = 20
    r = pc.runnable(pt, refusing, None, 1e9, 1e9)
    assert not r["runnable"] and set(seen) == {pt.n_batches} and r["refusal"]["rule"] == "b"
    for j in (2, 3, 6, 7, 8):  # every cell with a stated n_batches is tried at that value only
        for q in pc.JOBS[j]:
            if isinstance(q.n, int) and isinstance(q.n_batches, int):
                seen.clear()
                pc.runnable(q, refusing, None, 1e9, 1e9)
                assert set(seen) == {q.n_batches}, (j, q.p)


def test_perfcal_j0_coverage_cells_are_seedless_and_expected_to_refuse() -> None:
    pc = _pc()
    assert [(p.n, p.n_batches) for p in pc.J0_COVERAGE] == [(1000, 2), (1000, 10)]
    assert not any(e["job"] == "J0" for e in pc.planned_ledger()["entries"])
    # J0 cell statuses: VALIDATE_OK (accepted) / NOT_RUNNABLE (refused); never RECORDED
    assert "VALIDATE_OK" in pc.STATUS_WORDS


# -- A-10 clarification 2: bind / summarize / load_refs against synthetic signed host-run records --------------
RID = "RUN-test-perfcal-1"


def _attest() -> Any:
    if str(REPO) not in sys.path:
        sys.path.insert(0, str(REPO))
    import importlib

    return importlib.import_module("infrastructure.experiment_v3.attest")


def _head() -> str:
    import subprocess

    return subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True, check=True
    ).stdout.strip()


def _job_record(pc: Any, job: str = "J3", attempt: int = 1, cum: float = 0.0,
                seen: list[str] | None = None) -> dict[str, Any]:  # fmt: skip
    seeds = [
        {**{k: e[k] for k in ("p", "r", "attempt", "seed")}, "status": "consumed"}
        for e in pc.all_seeds()
        if e["job"] == job and e["attempt"] == attempt
    ]
    pt = {
        "p": 0,
        "status": "RECORDED",
        "metrics": {"wall_seconds": 10.0},
        "workload": "CF-DL",
        "backend": "python",
        "precision": "float64",
        "variant": "",
        "run": {"n": 100, "n_batches": 2},
        "geometry": {"scoring_grid_mm": 2.0},
    }
    return {
        "schema": pc.SCHEMA,
        "job": job,
        "attempt": attempt,
        "smoke": False,
        "dirty": False,
        "status": "RECORDED",
        "code_sha": _head(),
        **pc.measurement_tree("HEAD"),
        "cumulative_hours_in": round(cum, 2),
        "cumulative_hours_supplied": round(cum, 2),
        "cumulative_hours_derived": cum,
        "host_runs_total": len(seen or []),
        "host_run_ids_seen": sorted(seen or []),
        "j0_path": None,
        "inputs": [],
        "seeds": seeds,
        "points": [pt],
    }


def _setup(tmp_path: Path, mutate: dict[str, Any] | None = None, rid: str = RID,
           job: str = "J3", signed: bool = True, cum: float = 0.0, attempt: int = 1,
           seen: list[str] | None = None) -> dict[str, Any]:  # fmt: skip
    """A published job record, its synthetic signed host-run record (throwaway key, injected trust) and a
    tracked results dir holding the planned seed ledger. ``seen`` defaults to the host runs already materialized
    (the run's ``--host-runs-total`` = their number; REVIEW-467ac7ec F1)."""
    pc, at = _pc(), _attest()
    root, hosts, results = tmp_path / "root", tmp_path / "hosts", tmp_path / "results"
    if seen is None:
        seen = (
            sorted(f.stem for f in hosts.glob("*.json") if f.stem != rid) if hosts.is_dir() else []
        )
    rec = _job_record(pc, job, attempt, cum=cum, seen=seen)
    pub = root / "benchmarks/generated" / rid / pc.STEP / pc.record_name(job, attempt)
    pub.parent.mkdir(parents=True, exist_ok=True)
    pub.write_text(pc.dumps(rec))
    digest, _ = pc._r2_io().published_manifest(root, rid)
    hr = {"task_id": "V3-009", "sha": rec["code_sha"], "sha_after": rec["code_sha"], "run_id": rid,
          "argv": pc.expected_argv(job, attempt, cum, None, len(seen)), "exit_code": 0, "succeeded": True, "timed_out": False,
          "dirty_before": False, "dirty_after": False, "committed_state_unchanged": True,
          "duration_seconds": 123.0, "output_manifest_sha256": digest, **(mutate or {})}  # fmt: skip
    kp = at.keypair_from_seed(bytes(range(32)))
    if signed:
        hr = at.sign_record(hr, kp, "host-runner")
    hosts.mkdir(exist_ok=True)
    (hosts / f"{rid}.json").write_text(json.dumps(hr))
    results.mkdir(exist_ok=True)
    if not (results / pc.LEDGER_NAME).exists():
        (results / pc.LEDGER_NAME).write_text(pc.dumps(pc.planned_ledger()))
    trust = {"host-runner": {kp.key_id: kp.public_key.hex()}}
    return {"pc": pc, "root": root, "hosts": hosts, "results": results, "trust": trust, "rec": rec}


def _bind(s: dict[str, Any], rid: str = RID, job: str = "J3", **kw: Any) -> Path:
    out: Path = s["pc"].bind(job, 1, rid, results=s["results"], host_records=s["hosts"],
                              samples_root=s["root"], trust=s["trust"], **kw)  # fmt: skip
    return out


def test_bind_writes_once_and_consumes_seeds(tmp_path: Path) -> None:
    s = _setup(tmp_path)
    dest = _bind(s)
    out = json.loads(dest.read_text())
    assert dest.name == "J3-attempt-1.json" and out["run_id"] == RID
    assert out["signed_duration_seconds"] == 123.0 and len(out["host_record_sha256"]) == 64
    assert out["scripts_tree_sha256"] == s["pc"].measurement_tree("HEAD")["scripts_tree_sha256"]
    led = json.loads((s["results"] / s["pc"].LEDGER_NAME).read_text())
    mine = [e for e in led["entries"] if e["job"] == "J3" and e["attempt"] == 1]
    assert mine and all(e["status"] == "consumed" and e["run_id"] == RID for e in mine)
    with pytest.raises(SystemExit, match="write-once"):
        _bind(s)
    with pytest.raises(SystemExit, match="already bound"):
        s["pc"].bind("J3", 2, RID, results=s["results"], host_records=s["hosts"],
                     samples_root=s["root"], trust=s["trust"])  # fmt: skip


@pytest.mark.parametrize(
    ("mutate", "needle"),
    [
        (
            {"argv": ["/usr/bin/python", *_pc().expected_argv("J3", 1, 0.0, None, 0)[1:]]},
            "not exactly",
        ),
        ({"argv": _pc().expected_argv("J3", 1, 0.25, None, 0)}, "not exactly"),
        ({"argv": _pc().expected_argv("J3", 1, 0.0, None, 1)}, "not exactly"),
        ({"exit_code": 1}, "exit_code"),
        ({"exit_code": False}, "exit_code"),
        ({"succeeded": False}, "succeeded"),
        ({"timed_out": True}, "timed_out"),
        ({"dirty_before": True}, "dirty_before"),
        ({"dirty_after": True}, "dirty_after"),
        ({"committed_state_unchanged": False}, "committed_state_unchanged"),
        ({"sha_after": "0" * 40}, "sha_after"),
        ({"sha": "0" * 40}, "identity mismatch"),
        ({"task_id": "V3-008"}, "identity mismatch"),
        ({"output_manifest_sha256": "0" * 64}, "identity mismatch"),
        ({"duration_seconds": 0}, "positive"),
        ({"duration_seconds": -5.0}, "positive"),
        ({"duration_seconds": float("nan")}, "positive"),
        ({"duration_seconds": "123"}, "positive"),
    ],
)
def test_bind_refuses_host_record_defects(
    tmp_path: Path, mutate: dict[str, Any], needle: str
) -> None:
    s = _setup(tmp_path, mutate)
    with pytest.raises(SystemExit, match=needle):
        _bind(s)
    assert not (s["results"] / "J3-attempt-1.json").exists()


def test_bind_refuses_unsigned_untrusted_missing_and_tampered(tmp_path: Path) -> None:
    s = _setup(tmp_path / "a", signed=False)
    with pytest.raises(SystemExit, match="unverified"):
        _bind(s)
    s = _setup(tmp_path / "b")
    with pytest.raises(SystemExit, match="unverified"):
        s["pc"].bind("J3", 1, RID, results=s["results"], host_records=s["hosts"],
                     samples_root=s["root"], trust={"host-runner": {}})  # fmt: skip
    (s["hosts"] / f"{RID}.json").unlink()
    with pytest.raises(SystemExit, match="not materialized"):
        _bind(s)
    s = _setup(tmp_path / "c")
    pub = s["root"] / "benchmarks/generated" / RID / s["pc"].STEP / "J3-attempt-1.json"
    pub.write_text(
        pub.read_text().replace('"cumulative_hours_in": 0.0', '"cumulative_hours_in": 0.25')
    )
    with pytest.raises(
        SystemExit, match="identity mismatch"
    ):  # the manifest digest no longer matches
        _bind(s)


def test_bind_and_run_refuse_measurement_tree_mismatch(tmp_path: Path) -> None:
    s = _setup(tmp_path)
    other = {"src_ionmc_tree": "x" * 40, "scripts_tree_sha256": "y" * 64}
    with pytest.raises(SystemExit, match="current commit"):
        _bind(s, current_tree=other)
    _bind(s)
    with pytest.raises(SystemExit, match="measurement tree"):
        s["pc"].check_prior_trees(s["results"], other)
    s["pc"].check_prior_trees(s["results"], s["pc"].measurement_tree("HEAD"))


def test_load_refs_uses_bound_records_only(tmp_path: Path) -> None:
    s = _setup(tmp_path)
    pc = s["pc"]
    _bind(s)
    (s["results"] / "J4-attempt-1.json").write_text(pc.dumps(_job_record(pc, "J4")))  # unbound
    notes: list[str] = []
    refs = pc.load_refs(s["results"], notes, s["hosts"], s["trust"])
    assert len(refs) == 1 and refs[0]["wall"] == 10.0
    assert any(n.startswith("J4-attempt-1.json") and "no binding" in n for n in notes)
    notes.clear()
    assert pc.load_refs(s["results"], notes, tmp_path / "empty", s["trust"]) == []
    assert any("not materialized" in n for n in notes)


def test_summarize_bound_only_signed_wall_and_refusals(tmp_path: Path) -> None:
    s = _setup(tmp_path)
    pc = s["pc"]
    _bind(s)
    gen = tmp_path / "gen"
    gen.mkdir()
    doc = pc.summarize(s["results"], s["hosts"], s["trust"], gen)
    assert [j["run_id"] for j in doc["jobs"]] == [RID]
    assert doc["cumulative_host_h"] == pytest.approx(123.0 / 3600)
    with pytest.raises(SystemExit, match="not materialized"):
        pc.summarize(s["results"], tmp_path / "empty", s["trust"], gen)
    (gen / pc.STEP).mkdir()
    (gen / pc.STEP / "J5-attempt-1.json").write_text(pc.dumps(_job_record(pc, "J5")))
    with pytest.raises(SystemExit, match="no tracked binding"):
        pc.summarize(s["results"], s["hosts"], s["trust"], gen)
    (gen / pc.STEP / "J5-attempt-1.json").unlink()
    bound = json.loads((s["results"] / "J3-attempt-1.json").read_text())
    (s["results"] / "J4-attempt-1.json").write_text(pc.dumps({**bound, "job": "J4"}))
    with pytest.raises(SystemExit, match="bound twice"):
        pc.summarize(s["results"], s["hosts"], s["trust"], gen)
    (s["results"] / "J4-attempt-1.json").write_text(pc.dumps(_job_record(pc, "J4")))
    with pytest.raises(SystemExit, match="no binding"):
        pc.summarize(s["results"], s["hosts"], s["trust"], gen)


def test_bind_stores_the_seal_and_verify_bound_checks_it(tmp_path: Path) -> None:
    s = _setup(tmp_path)
    pc = s["pc"]
    out = json.loads(_bind(s).read_text())
    assert set(pc.BIND_FIELDS) <= set(out) and pc.body_sha256(out) == out["published_sha256"]
    pub = s["root"] / "benchmarks/generated" / RID / pc.STEP / "J3-attempt-1.json"
    assert out["published_sha256"] == pc.sha256_file(pub)
    assert out["output_manifest_sha256"] == pc._r2_io().published_manifest(s["root"], RID)[0]
    res = pc.verify_bound(out, s["hosts"], s["trust"], s["root"])
    assert res["signed_duration_seconds"] == 123.0 and "reachable and equal" in res["manifest_seal"]
    assert out["published_manifest"] == pc._r2_io().published_manifest(s["root"], RID)[1]
    assert pc.manifest_digest(out["published_manifest"]) == out["output_manifest_sha256"]
    res = pc.verify_bound(out, s["hosts"], s["trust"], tmp_path / "nowhere")
    assert "not reachable" in res["manifest_seal"]
    pub.write_text(pub.read_text().replace('"wall_seconds": 10.0', '"wall_seconds": 12.0'))
    with pytest.raises(SystemExit, match="manifest seal"):
        pc.verify_bound(out, s["hosts"], s["trust"], s["root"])
    with pytest.raises(SystemExit, match="published_sha256"):
        pc.verify_bound(
            {k: v for k, v in out.items() if k != "output_manifest_sha256"}, s["hosts"], s["trust"]
        )


def test_mutated_metric_in_bound_record_is_refused(tmp_path: Path) -> None:
    s = _setup(tmp_path)
    pc = s["pc"]
    dest = _bind(s)
    rec = json.loads(dest.read_text())
    rec["points"][0]["metrics"]["wall_seconds"] = 11.0
    dest.write_text(pc.dumps(rec))
    notes: list[str] = []
    assert pc.load_refs(s["results"], notes, s["hosts"], s["trust"]) == []
    assert any("published_sha256 seal" in n for n in notes)
    gen = tmp_path / "gen"
    gen.mkdir()
    with pytest.raises(SystemExit, match="published_sha256 seal"):
        pc.summarize(s["results"], s["hosts"], s["trust"], gen)
    with pytest.raises(SystemExit, match="published_sha256 seal"):
        pc.derived_cumulative_hours(s["results"], s["hosts"], s["trust"])


def test_cumulative_hours_are_derived_from_bound_signed_durations(tmp_path: Path) -> None:
    s = _setup(tmp_path)
    pc = s["pc"]
    assert pc.derived_cumulative_hours(s["results"], s["hosts"], s["trust"]) == 0.0
    _bind(s)
    h = 123.0 / 3600
    assert pc.derived_cumulative_hours(s["results"], s["hosts"], s["trust"]) == pytest.approx(h)
    assert pc.check_cumulative(round(h, 2), s["results"], s["hosts"], s["trust"]) == pytest.approx(
        h
    )
    with pytest.raises(SystemExit, match="differs from the derived"):
        pc.check_cumulative(0.5, s["results"], s["hosts"], s["trust"])
    # J4 run with a supplied 0.00 h while J3 is bound: bind refuses
    s4 = _setup(tmp_path, rid="RUN-test-perfcal-2", job="J4", cum=0.0)
    with pytest.raises(SystemExit, match="differs from the derived"):
        _bind(s4, rid="RUN-test-perfcal-2", job="J4")
    # a run that states a derived value other than the bound records give: refused
    s4 = _setup(tmp_path / "b", rid="RUN-test-perfcal-3", job="J3", cum=0.004)
    with pytest.raises(SystemExit, match="cumulative_hours_derived"):
        _bind(s4, rid="RUN-test-perfcal-3")
    s5 = _setup(tmp_path, rid="RUN-test-perfcal-4", job="J5", cum=h)
    out = json.loads(_bind(s5, rid="RUN-test-perfcal-4", job="J5").read_text())
    assert out["cumulative_hours_supplied"] == 0.03 and out[
        "cumulative_hours_derived"
    ] == pytest.approx(h)
    assert pc.derived_cumulative_hours(s["results"], s["hosts"], s["trust"]) == pytest.approx(2 * h)


def test_seal_holds_without_the_run_directory(tmp_path: Path) -> None:
    """REVIEW-b9828aea F1: the retained published_manifest reproduces the signed digest; no RUN dir needed."""
    s = _setup(tmp_path)
    pc = s["pc"]
    out = json.loads(_bind(s).read_text())
    nowhere = tmp_path / "nowhere"
    assert "not reachable" in pc.verify_bound(out, s["hosts"], s["trust"], nowhere)["manifest_seal"]
    name = f"{pc.DEFAULT_OUT_REL}/J3-attempt-1.json"
    # a mutated metric with published_sha256 recomputed: the retained manifest entry differs
    bad = json.loads(json.dumps(out))
    bad["points"][0]["metrics"]["wall_seconds"] = 11.0
    bad["published_sha256"] = pc.body_sha256(bad)
    with pytest.raises(SystemExit, match="manifest entry mismatch"):
        pc.verify_bound(bad, s["hosts"], s["trust"], nowhere)
    # ... and the retained entry updated too: the retained map no longer reproduces the digest
    bad["published_manifest"][name] = bad["published_sha256"]
    with pytest.raises(SystemExit, match="manifest digest mismatch"):
        pc.verify_bound(bad, s["hosts"], s["trust"], nowhere)
    # ... and output_manifest_sha256 recomputed: the signed host record refuses it
    bad["output_manifest_sha256"] = pc.manifest_digest(bad["published_manifest"])
    with pytest.raises(SystemExit, match="identity mismatch"):
        pc.verify_bound(bad, s["hosts"], s["trust"], nowhere)
    # a mutated retained map alone (an extra entry): digest mismatch with the signed record
    bad = json.loads(json.dumps(out))
    bad["published_manifest"]["benchmarks/generated/extra.txt"] = "0" * 64
    with pytest.raises(SystemExit, match="manifest digest mismatch"):
        pc.verify_bound(bad, s["hosts"], s["trust"], nowhere)
    bad = {k: v for k, v in out.items() if k != "published_manifest"}
    with pytest.raises(SystemExit, match="published_manifest"):
        pc.verify_bound(bad, s["hosts"], s["trust"], nowhere)


FAIL = {"exit_code": 1, "succeeded": False, "stderr": "x" * 2500 + "Traceback: boom"}


def test_bind_failed_counts_signed_time_and_gates_attempt_2(tmp_path: Path) -> None:
    """REVIEW-b9828aea F2: a FAILED attempt is bound, its signed time counts, and only it unlocks attempt 2."""
    s = _setup(tmp_path, FAIL)
    pc, kw = s["pc"], {"results": s["results"], "host_records": s["hosts"], "trust": s["trust"]}
    assert pc.unbound_calibration_runs(s["hosts"], s["results"]) == [RID]
    with pytest.raises(SystemExit, match="bound neither"):
        pc.host_preflight("J4", 1, s["results"], s["hosts"], s["trust"], host_runs_total=1)
    with pytest.raises(SystemExit, match="needs a bound failed attempt 1"):
        pc.bind_failed("J3", 2, RID, **kw)
    with pytest.raises(SystemExit, match="at most two attempts"):
        pc.check_attempt("J3", 3, s["results"], s["hosts"], s["trust"])
    with pytest.raises(SystemExit, match="exit_code"):  # a failed run cannot be bound as a success
        _bind(s)
    dest = pc.bind_failed("J3", 1, RID, **kw)
    rec = json.loads(dest.read_text())
    assert (
        dest.name == "J3-attempt-1.failed.json"
        and rec["status"] == "FAILED"
        and "points" not in rec
    )
    assert (
        rec["signed_duration_seconds"] == 123.0
        and rec["exit_code"] == 1
        and rec["succeeded"] is False
    )
    assert len(rec["stderr_tail"]) == 2000 and rec["stderr_tail"].endswith("boom")
    led = json.loads((s["results"] / pc.LEDGER_NAME).read_text())
    mine = [e for e in led["entries"] if e["job"] == "J3" and e["attempt"] == 1]
    assert mine and all(e["status"] == "consumed" and e["record"] == dest.name for e in mine)
    assert pc.unbound_calibration_runs(s["hosts"], s["results"]) == []
    h = 123.0 / 3600
    assert pc.derived_cumulative_hours(s["results"], s["hosts"], s["trust"]) == pytest.approx(h)
    with pytest.raises(SystemExit, match="already bound"):
        pc.bind_failed("J3", 1, RID, **kw)
    with pytest.raises(SystemExit, match="already bound"):
        pc.check_attempt("J3", 1, s["results"], s["hosts"], s["trust"])
    # attempt 2 succeeds after the bound failed attempt 1; the step hours count both
    s2 = _setup(tmp_path, rid="RUN-test-perfcal-9", cum=h, attempt=2)
    out = s["pc"].bind("J3", 2, "RUN-test-perfcal-9", results=s["results"], host_records=s["hosts"],
                       samples_root=s2["root"], trust=s["trust"])  # fmt: skip
    assert out.name == "J3-attempt-2.json"
    assert pc.derived_cumulative_hours(s["results"], s["hosts"], s["trust"]) == pytest.approx(2 * h)
    gen = tmp_path / "gen"
    gen.mkdir()
    doc = pc.summarize(s["results"], s["hosts"], s["trust"], gen)
    assert [
        (f["job"], f["attempt"], f["signed_duration_seconds"]) for f in doc["failed_attempts"]
    ] == [("J3", 1, 123.0)]
    assert doc["cumulative_host_h"] == pytest.approx(2 * h) and len(doc["jobs"]) == 1
    # a tampered failed binding no longer re-verifies (the cumulative hours refuse)
    dest.write_text(dest.read_text().replace('"exit_code": 1', '"exit_code": 2'))
    with pytest.raises(SystemExit, match="exit_code"):
        pc.derived_cumulative_hours(s["results"], s["hosts"], s["trust"])


def test_bind_failed_refuses_a_success_and_a_dirty_run(tmp_path: Path) -> None:
    s = _setup(tmp_path / "a")
    kw = {"results": s["results"], "host_records": s["hosts"], "trust": s["trust"]}
    with pytest.raises(SystemExit, match="not a failure"):
        s["pc"].bind_failed("J3", 1, RID, **kw)
    s = _setup(tmp_path / "b", {**FAIL, "dirty_before": True})
    kw = {"results": s["results"], "host_records": s["hosts"], "trust": s["trust"]}
    with pytest.raises(SystemExit, match="dirty_before"):
        s["pc"].bind_failed("J3", 1, RID, **kw)
    s = _setup(tmp_path / "c", {**FAIL, "argv": s["pc"].expected_argv("J3", 1, 0.25, None, 0)})
    kw = {"results": s["results"], "host_records": s["hosts"], "trust": s["trust"]}
    with pytest.raises(SystemExit, match="not exactly"):
        s["pc"].bind_failed("J3", 1, RID, **kw)
    assert not (s["results"] / "J3-attempt-1.failed.json").exists()


def _other_run(hosts: Path, rid: str, argv: list[str] | None = None) -> None:
    """A materialized V3-009 host-run record of another run (unsigned: the inventory only counts it)."""
    hosts.mkdir(parents=True, exist_ok=True)
    (hosts / f"{rid}.json").write_text(
        json.dumps({"task_id": "V3-009", "run_id": rid, "argv": argv or ["x"]})
    )


def test_preflight_requires_the_exact_materialized_inventory(tmp_path: Path) -> None:
    """REVIEW-467ac7ec F1: --host-runs-total N must equal the materialized V3-009 records, all bound."""
    s = _setup(tmp_path)
    pc, kw = s["pc"], {"host_records": s["hosts"], "trust": s["trust"]}
    _other_run(s["hosts"], "RUN-elsewhere-task")
    (s["hosts"] / "RUN-elsewhere-task.json").write_text(
        json.dumps({"task_id": "V3-008", "run_id": "RUN-x"})
    )
    with pytest.raises(SystemExit, match="required"):
        pc.host_preflight("J4", 1, s["results"], **kw, host_runs_total=None)
    with pytest.raises(SystemExit, match="inventory stale"):
        pc.host_preflight("J4", 1, s["results"], **kw, host_runs_total=0)
    with pytest.raises(SystemExit, match="archive not fully materialized"):
        pc.host_preflight("J4", 1, s["results"], **kw, host_runs_total=2)
    with pytest.raises(SystemExit, match="bound neither"):
        pc.host_preflight("J4", 1, s["results"], **kw, host_runs_total=1)
    _bind(s)
    assert pc.host_preflight("J4", 1, s["results"], **kw, host_runs_total=1) == [RID]
    _other_run(s["hosts"], "RUN-later")
    with pytest.raises(SystemExit, match="inventory stale"):
        pc.host_preflight("J4", 1, s["results"], **kw, host_runs_total=1)


def test_bind_refuses_a_run_seen_by_its_own_job_or_an_incomplete_inventory(tmp_path: Path) -> None:
    s = _setup(tmp_path / "a", seen=[RID])
    with pytest.raises(SystemExit, match="among the host runs its own job saw"):
        _bind(s)
    s = _setup(tmp_path / "b", seen=["RUN-missing"])
    with pytest.raises(SystemExit, match="archive not fully materialized"):
        _bind(s)
    s = _setup(tmp_path / "c", seen=["RUN-a", "RUN-a"])
    with pytest.raises(SystemExit, match="sorted distinct"):
        _bind(s)
    assert not (s["results"] / "J3-attempt-1.json").exists()
    # a failed run whose signed N claims more prior runs than are materialized now
    s = _setup(tmp_path / "d", {**FAIL, "argv": _pc().expected_argv("J3", 1, 0.0, None, 1)})
    with pytest.raises(SystemExit, match="archive not fully materialized"):
        s["pc"].bind_failed(
            "J3", 1, RID, results=s["results"], host_records=s["hosts"], trust=s["trust"]
        )


def test_summarize_checks_inventory_monotone_and_coverage(tmp_path: Path) -> None:
    _other_run(tmp_path / "hosts", "RUN-pre")
    s = _setup(tmp_path)  # J3 started after RUN-pre: N = 1
    pc = s["pc"]
    _bind(s)
    gen = tmp_path / "gen"
    gen.mkdir()
    doc = pc.summarize(s["results"], s["hosts"], s["trust"], gen)
    assert doc["host_runs_total_final"] == 2 and doc["jobs"][0]["host_runs_total"] == 1
    # a materialized calibration run neither seen nor bound
    _other_run(s["hosts"], "RUN-stray", _pc().expected_argv("J5", 1, 0.0, None, 0))
    with pytest.raises(SystemExit, match="neither seen by a bound job nor bound"):
        pc.summarize(s["results"], s["hosts"], s["trust"], gen)
    (s["hosts"] / "RUN-stray.json").unlink()
    # a later job (more cumulative hours) states a smaller N: inventory stale
    s4 = _setup(tmp_path, rid="RUN-test-perfcal-2", job="J4", cum=123.0 / 3600, seen=[])
    _bind(s4, rid="RUN-test-perfcal-2", job="J4")
    with pytest.raises(SystemExit, match="decreases in start order"):
        pc.summarize(s["results"], s["hosts"], s["trust"], gen)


def test_bind_failed_j0_is_seedless_and_unlocks_attempt_2(tmp_path: Path) -> None:
    """REVIEW-467ac7ec F2: J0 draws no seeds; its signed failure binds without a ledger entry."""
    s = _setup(tmp_path, FAIL, job="J0")
    pc, kw = s["pc"], {"results": s["results"], "host_records": s["hosts"], "trust": s["trust"]}
    with pytest.raises(SystemExit, match="needs a bound failed attempt 1"):
        pc.check_attempt("J0", 2, s["results"], s["hosts"], s["trust"])
    rec = json.loads(pc.bind_failed("J0", 1, RID, **kw).read_text())
    assert rec["seeds"] == [] and rec["seedless"] is True and rec["host_runs_total"] == 0
    assert pc.derived_cumulative_hours(s["results"], s["hosts"], s["trust"]) == pytest.approx(
        123.0 / 3600
    )
    pc.check_attempt("J0", 2, s["results"], s["hosts"], s["trust"])  # attempt 2 of J0 is permitted
    assert pc.host_preflight("J0", 2, s["results"], **{k: kw[k] for k in ("host_records", "trust")},
                             host_runs_total=1) == [RID]  # fmt: skip
    # J1-J9 keep the seed requirement
    s3 = _setup(tmp_path / "j3", FAIL)
    (s3["results"] / pc.LEDGER_NAME).write_text(pc.dumps({**pc.planned_ledger(), "entries": []}))
    with pytest.raises(SystemExit, match="planned seeds of J3 attempt 1 are absent"):
        pc.bind_failed(
            "J3", 1, RID, results=s3["results"], host_records=s3["hosts"], trust=s3["trust"]
        )
