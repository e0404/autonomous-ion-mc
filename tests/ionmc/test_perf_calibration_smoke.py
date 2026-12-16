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
        pc.summarize(tmp_path, tmp_path, {}, tmp_path, inventory_id="VAL-unused")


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
HR_SEED = bytes(range(32))  # throwaway host-runner key
VM_SEED = bytes(
    range(32, 64)
)  # throwaway validation-manager key of the synthetic signed inventories


def _vid(rid: str) -> str:
    """The validation id of the synthetic inventory a run of ``rid`` states in its argv."""
    return f"VAL-run-{rid}"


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


def _sign_inv(root: Path, hosts: Path, vid: str, rids: list[str] | None = None, *,
              mutate: dict[str, Any] | None = None, signer: str = "validation-manager",
              total: int | None = None, seed: bytes = VM_SEED) -> str:  # fmt: skip
    """A synthetic signed inventory record ``<root>/<vid>.json`` in the local-validation shape, signed by the shared
    ``attest.sign_record`` (canonical JSON of the record without ``attestation``) with a throwaway key; lists
    ``rids`` (default: every materialized record) with their file digests ("0" * 64 for an absent file)."""
    pc, at = _pc(), _attest()
    rids = sorted(f.stem for f in hosts.glob("*.json")) if rids is None else sorted(rids)
    pairs = [
        [r, pc.sha256_file(hosts / f"{r}.json") if (hosts / f"{r}.json").is_file() else "0" * 64]
        for r in rids
    ]
    rec = {"schema_version": 1, "validation_id": vid, "task_id": "V3-009",
           "recorded_at_utc": "2026-12-16T00:00:00+00:00", "suite": pc.INVENTORY_SUITE, "status": "passed",
           "summary": "perfcal inventory",
           "details": {"inventory": {"total_runs": len(pairs) if total is None else total, "records": pairs}},
           "git_branch": "task/x", "git_sha": _head(), "worktree": "/x", **(mutate or {})}  # fmt: skip
    root.mkdir(parents=True, exist_ok=True)
    (root / f"{vid}.json").write_text(
        json.dumps(at.sign_record(rec, at.keypair_from_seed(seed), signer))
    )
    return vid


def _job_record(pc: Any, job: str = "J3", attempt: int = 1, cum: float = 0.0,
                seen: list[str] | None = None, inv: tuple[str, str] | None = None) -> dict[str, Any]:  # fmt: skip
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
        "inventory_id": inv[0] if inv else None,
        "inventory_sha256": inv[1] if inv else None,
        "j0_path": None,
        "inputs": [],
        "seeds": seeds,
        "points": [pt],
    }


def _setup(tmp_path: Path, mutate: dict[str, Any] | None = None, rid: str = RID,
           job: str = "J3", signed: bool = True, cum: float = 0.0, attempt: int = 1,
           seen: list[str] | None = None, inv_mutate: dict[str, Any] | None = None) -> dict[str, Any]:  # fmt: skip
    """A published job record, its synthetic signed host-run record (throwaway key, injected trust) and a
    tracked results dir holding the planned seed ledger. ``seen`` defaults to the host runs already materialized
    (the run's ``--host-runs-total`` = their number; REVIEW-467ac7ec F1)."""
    pc, at = _pc(), _attest()
    root, hosts, results = tmp_path / "root", tmp_path / "hosts", tmp_path / "results"
    if seen is None:
        seen = (
            sorted(f.stem for f in hosts.glob("*.json") if f.stem != rid) if hosts.is_dir() else []
        )
    inv_root = tmp_path / "inv"
    vid = _sign_inv(
        inv_root, hosts, _vid(rid), sorted(set(seen)), total=len(seen), mutate=inv_mutate
    )
    rec = _job_record(
        pc, job, attempt, cum=cum, seen=seen, inv=(vid, pc.sha256_file(inv_root / f"{vid}.json"))
    )
    pub = root / "benchmarks/generated" / rid / pc.STEP / pc.record_name(job, attempt)
    pub.parent.mkdir(parents=True, exist_ok=True)
    pub.write_text(pc.dumps(rec))
    digest, _ = pc._r2_io().published_manifest(root, rid)
    hr = {"task_id": "V3-009", "sha": rec["code_sha"], "sha_after": rec["code_sha"], "run_id": rid,
          "argv": pc.expected_argv(job, attempt, cum, None, len(seen), vid), "exit_code": 0, "succeeded": True, "timed_out": False,
          "dirty_before": False, "dirty_after": False, "committed_state_unchanged": True,
          "duration_seconds": 123.0, "output_manifest_sha256": digest, **(mutate or {})}  # fmt: skip
    kp = at.keypair_from_seed(HR_SEED)
    if signed:
        hr = at.sign_record(hr, kp, "host-runner")
    hosts.mkdir(exist_ok=True)
    (hosts / f"{rid}.json").write_text(json.dumps(hr))
    results.mkdir(exist_ok=True)
    if not (results / pc.LEDGER_NAME).exists():
        (results / pc.LEDGER_NAME).write_text(pc.dumps(pc.planned_ledger()))
    vm = at.keypair_from_seed(VM_SEED)
    trust = {
        "host-runner": {kp.key_id: kp.public_key.hex()},
        "validation-manager": {vm.key_id: vm.public_key.hex()},
    }
    return {
        "pc": pc,
        "root": root,
        "hosts": hosts,
        "results": results,
        "trust": trust,
        "rec": rec,
        "inv": inv_root,
    }


def _bind(s: dict[str, Any], rid: str = RID, job: str = "J3", attempt: int = 1, vid: str | None = None,
          **kw: Any) -> Path:  # fmt: skip
    """``bind`` with a bind inventory recorded after the run (default: every materialized record)."""
    name = (
        f"VAL-bind-{rid}-{attempt}"  # reused once recorded (a re-bind attempt must not re-sign it)
    )
    vid = vid or (
        name if (s["inv"] / f"{name}.json").is_file() else _sign_inv(s["inv"], s["hosts"], name)
    )
    out: Path = s["pc"].bind(job, attempt, rid, results=s["results"], host_records=s["hosts"],
                              samples_root=s["root"], trust=s["trust"], inventory_id=vid,
                              inventory_root=s["inv"], **kw)  # fmt: skip
    return out


def _bf(
    s: dict[str, Any], job: str = "J3", attempt: int = 1, rid: str = RID, vid: str | None = None
) -> Path:
    name = f"VAL-bindf-{rid}-{attempt}"
    vid = vid or (
        name if (s["inv"] / f"{name}.json").is_file() else _sign_inv(s["inv"], s["hosts"], name)
    )
    out: Path = s["pc"].bind_failed(job, attempt, rid, results=s["results"], host_records=s["hosts"],
                                     trust=s["trust"], inventory_id=vid, inventory_root=s["inv"])  # fmt: skip
    return out


def _sum(s: dict[str, Any], gen: Path, hosts: Path | None = None) -> dict[str, Any]:
    vid = _sign_inv(s["inv"], s["hosts"], "VAL-final")
    out: dict[str, Any] = s["pc"].summarize(s["results"], hosts or s["hosts"], s["trust"], gen, inventory_id=vid,
                                            inventory_root=s["inv"])  # fmt: skip
    return out


def _pre(s: dict[str, Any], job: str = "J4", attempt: int = 1, n: Any = "all",
         vid: str | None = None) -> tuple[list[str], dict[str, Any]]:  # fmt: skip
    """``host_preflight`` with an inventory recorded now (default: every materialized record; N = its count)."""
    vid = vid or _sign_inv(s["inv"], s["hosts"], "VAL-pre")
    if n == "all":
        n = json.loads((s["inv"] / f"{vid}.json").read_text())["details"]["inventory"]["total_runs"]
    out: tuple[list[str], dict[str, Any]] = s["pc"].host_preflight(
        job, attempt, s["results"], s["hosts"], s["trust"], host_runs_total=n, inventory_id=vid,
        inventory_root=s["inv"])  # fmt: skip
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
        _bind(s, attempt=2)


@pytest.mark.parametrize(
    ("mutate", "needle"),
    [
        (
            {
                "argv": [
                    "/usr/bin/python",
                    *_pc().expected_argv("J3", 1, 0.0, None, 0, _vid(RID))[1:],
                ]
            },
            "not exactly",
        ),
        ({"argv": _pc().expected_argv("J3", 1, 0.25, None, 0, _vid(RID))}, "not exactly"),
        ({"argv": _pc().expected_argv("J3", 1, 0.0, None, 1, _vid(RID))}, "not exactly"),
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
        _bind({**s, "trust": {"host-runner": {}}})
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
    doc = _sum(s, gen)
    assert [j["run_id"] for j in doc["jobs"]] == [RID]
    assert doc["cumulative_host_h"] == pytest.approx(123.0 / 3600)
    with pytest.raises(SystemExit, match="is not materialized"):
        _sum(s, gen, tmp_path / "empty")
    (gen / pc.STEP).mkdir()
    (gen / pc.STEP / "J5-attempt-1.json").write_text(pc.dumps(_job_record(pc, "J5")))
    with pytest.raises(SystemExit, match="no tracked binding"):
        _sum(s, gen)
    (gen / pc.STEP / "J5-attempt-1.json").unlink()
    bound = json.loads((s["results"] / "J3-attempt-1.json").read_text())
    (s["results"] / "J4-attempt-1.json").write_text(pc.dumps({**bound, "job": "J4"}))
    with pytest.raises(SystemExit, match="bound twice"):
        _sum(s, gen)
    (s["results"] / "J4-attempt-1.json").write_text(pc.dumps(_job_record(pc, "J4")))
    with pytest.raises(SystemExit, match="no binding"):
        _sum(s, gen)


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
        _sum(s, gen)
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
    pc = s["pc"]
    assert pc.unbound_calibration_runs(s["hosts"], s["results"], s["trust"]) == [RID]
    with pytest.raises(SystemExit, match="bound neither"):
        _pre(s)
    with pytest.raises(SystemExit, match="needs a bound failed attempt 1"):
        _bf(s, attempt=2)
    with pytest.raises(SystemExit, match="at most two attempts"):
        pc.check_attempt("J3", 3, s["results"], s["hosts"], s["trust"])
    with pytest.raises(SystemExit, match="exit_code"):  # a failed run cannot be bound as a success
        _bind(s)
    dest = _bf(s)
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
    assert pc.unbound_calibration_runs(s["hosts"], s["results"], s["trust"]) == []
    h = 123.0 / 3600
    assert pc.derived_cumulative_hours(s["results"], s["hosts"], s["trust"]) == pytest.approx(h)
    with pytest.raises(SystemExit, match="already bound"):
        _bf(s)
    with pytest.raises(SystemExit, match="already bound"):
        pc.check_attempt("J3", 1, s["results"], s["hosts"], s["trust"])
    # attempt 2 succeeds after the bound failed attempt 1; the step hours count both
    s2 = _setup(tmp_path, rid="RUN-test-perfcal-9", cum=h, attempt=2)
    assert s2["root"] == s["root"]
    out = _bind(s, rid="RUN-test-perfcal-9", attempt=2)
    assert out.name == "J3-attempt-2.json"
    assert pc.derived_cumulative_hours(s["results"], s["hosts"], s["trust"]) == pytest.approx(2 * h)
    gen = tmp_path / "gen"
    gen.mkdir()
    doc = _sum(s, gen)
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
    with pytest.raises(SystemExit, match="not a failure"):
        _bf(s)
    s = _setup(tmp_path / "b", {**FAIL, "dirty_before": True})
    with pytest.raises(SystemExit, match="dirty_before"):
        _bf(s)
    s = _setup(
        tmp_path / "c", {**FAIL, "argv": s["pc"].expected_argv("J3", 1, 0.25, None, 0, _vid(RID))}
    )
    with pytest.raises(SystemExit, match="not exactly"):
        _bf(s)
    assert not (s["results"] / "J3-attempt-1.failed.json").exists()


def _other_run(hosts: Path, rid: str, argv: list[str] | None = None) -> None:
    """A materialized, signed V3-009 host-run record of another run (REVIEW-be2a56b9 F2: every one is verified)."""
    at = _attest()
    hosts.mkdir(parents=True, exist_ok=True)
    hr = {"task_id": "V3-009", "sha": _head(), "run_id": rid, "argv": argv or ["x"]}
    (hosts / f"{rid}.json").write_text(
        json.dumps(at.sign_record(hr, at.keypair_from_seed(HR_SEED), "host-runner"))
    )


def test_preflight_verifies_the_signed_inventory_first(tmp_path: Path) -> None:
    """A-10 clarification 3 (REVIEW-be2a56b9 F1/F2): the signed inventory equals the materialized records, every
    materialized record verifies, N = total_runs; only then the classification (all calibration runs bound)."""
    s = _setup(tmp_path)
    pc, inv, hosts = s["pc"], s["inv"], s["hosts"]
    with pytest.raises(SystemExit, match="required"):
        _pre(s, n=None)
    with pytest.raises(SystemExit, match="differs from total_runs"):
        _pre(s, n=0)
    with pytest.raises(SystemExit, match="bound neither"):
        _pre(s)
    _bind(s)
    seen, got = _pre(s)
    assert (
        seen == [RID]
        and got["total_runs"] == 1
        and got["records"] == {RID: pc.sha256_file(hosts / f"{RID}.json")}
    )
    assert got["inventory_sha256"] == pc.sha256_file(inv / "VAL-pre.json")
    # an unsigned (or other-task) host record in the cache refuses the step, listed or not
    (hosts / "RUN-unsigned.json").write_text(
        json.dumps({"task_id": "V3-009", "run_id": "RUN-unsigned"})
    )
    with pytest.raises(SystemExit, match="RUN-unsigned.json is unverified"):
        _pre(s)
    (hosts / "RUN-unsigned.json").unlink()
    _other_run(hosts, "RUN-elsewhere", ["x"])
    hr = json.loads((hosts / "RUN-elsewhere.json").read_text())
    at = _attest()
    hr = at.sign_record({**hr, "task_id": "V3-008"}, at.keypair_from_seed(HR_SEED), "host-runner")
    (hosts / "RUN-elsewhere.json").write_text(json.dumps(hr))
    with pytest.raises(
        SystemExit, match="RUN-elsewhere.json is invalid: signed identity mismatch: task_id"
    ):
        _pre(s)
    (hosts / "RUN-elsewhere.json").unlink()
    # a run materialized after the inventory was recorded: stale; a listed run not materialized: incomplete
    old = _sign_inv(inv, hosts, "VAL-old")
    _other_run(hosts, "RUN-later")
    with pytest.raises(SystemExit, match="inventory stale"):
        _pre(s, n=1, vid=old)
    with pytest.raises(SystemExit, match="archive not fully materialized"):
        _pre(s, n=3, vid=_sign_inv(inv, hosts, "VAL-ghost", [RID, "RUN-later", "RUN-ghost"]))
    # same signed content, other bytes: digest mismatch
    vid = _sign_inv(inv, hosts, "VAL-dig")
    (hosts / "RUN-later.json").write_text(
        json.dumps(json.loads((hosts / "RUN-later.json").read_text()), indent=1)
    )
    with pytest.raises(SystemExit, match="digest mismatch"):
        _pre(s, vid=vid)
    assert _pre(s)[0] == sorted([RID, "RUN-later"])
    # the inventory record itself
    for vid, needle in (
        (_sign_inv(inv, hosts, "VAL-s1", signer="host-runner", seed=HR_SEED), "is invalid: signer"),
        (_sign_inv(inv, hosts, "VAL-s2", seed=bytes(range(64, 96))), "is unverified"),
        (_sign_inv(inv, hosts, "VAL-s3", mutate={"suite": "v3-009-other"}), "suite"),
        (_sign_inv(inv, hosts, "VAL-s4", mutate={"task_id": "V3-008"}), "task_id"),
        (_sign_inv(inv, hosts, "VAL-s5", mutate={"status": "failed"}), "status"),
        (_sign_inv(inv, hosts, "VAL-s6", mutate={"git_sha": "0" * 40}), "recorded at 0000"),
        (_sign_inv(inv, hosts, "VAL-s7", total=5), "count mismatch"),
        (_sign_inv(inv, hosts, "VAL-s8", mutate={"validation_id": "VAL-other"}), "validation_id"),
    ):
        with pytest.raises(SystemExit, match=needle):
            _pre(s, n=2, vid=vid)
    raw = json.loads((inv / "VAL-pre.json").read_text())
    raw["details"]["inventory"]["records"].reverse()  # tampered after signing: the signature breaks
    (inv / "VAL-t.json").write_text(json.dumps({**raw, "validation_id": "VAL-t"}))
    with pytest.raises(SystemExit, match="is invalid"):
        _pre(s, n=2, vid="VAL-t")
    with pytest.raises(SystemExit, match="not at"):
        _pre(s, n=2, vid="VAL-absent")


def test_bind_requires_a_later_monotone_inventory_listing_the_run(tmp_path: Path) -> None:
    s = _setup(tmp_path / "a", seen=[RID])
    with pytest.raises(SystemExit, match="among the host runs its own job saw"):
        _bind(s)
    s = _setup(
        tmp_path / "b", seen=["RUN-missing"]
    )  # the run's inventory lists a run absent from the bind one
    with pytest.raises(SystemExit, match="not a superset"):
        _bind(s)
    s = _setup(tmp_path / "c", seen=["RUN-a", "RUN-a"])
    with pytest.raises(SystemExit, match="count mismatch"):
        _bind(s)
    assert not (s["results"] / "J3-attempt-1.json").exists()
    # the bind inventory must list the bound run (recorded after it) and verify at HEAD
    s = _setup(tmp_path / "d")
    with pytest.raises(SystemExit, match="not listed in inventory"):
        _bind(s, vid=_sign_inv(s["inv"], s["hosts"], "VAL-before", []))
    with pytest.raises(SystemExit, match="recorded at"):
        _bind(s, vid=_sign_inv(s["inv"], s["hosts"], "VAL-oldsha", mutate={"git_sha": "1" * 40}))
    dest = _bind(s)
    out = json.loads(dest.read_text())
    assert out["inventory_id"] == _vid(RID) and out["bind_inventory_id"] == f"VAL-bind-{RID}-1"
    assert out["bind_inventory_sha256"] == s["pc"].sha256_file(s["inv"] / f"VAL-bind-{RID}-1.json")
    # non-monotone: a run listed by an earlier inventory has vanished from the later one
    _other_run(tmp_path / "e" / "hosts", "RUN-pre")
    s = _setup(tmp_path / "e")
    _bind(s)
    (s["hosts"] / "RUN-pre.json").unlink()
    s4 = _setup(tmp_path / "e", rid="RUN-test-perfcal-2", job="J4", cum=123.0 / 3600, seen=[RID])
    with pytest.raises(SystemExit, match="not a superset of the earlier inventory"):
        _bind(s4, rid="RUN-test-perfcal-2", job="J4")
    # a failed run whose signed N disagrees with its inventory
    s = _setup(
        tmp_path / "f", {**FAIL, "argv": _pc().expected_argv("J3", 1, 0.0, None, 1, _vid(RID))}
    )
    with pytest.raises(SystemExit, match="differs from total_runs"):
        _bf(s)


def test_bind_and_bind_failed_refuse_a_run_inventory_of_another_commit(tmp_path: Path) -> None:
    """REVIEW-8da50aff: the run's own (pre-job) inventory must be recorded at the run's exact clean commit (the
    signed host record's ``sha``), for a successful (``bind``) and a failed (``bind-failed``) run alike."""
    other = {"git_sha": "1" * 40}
    s = _setup(tmp_path / "a", inv_mutate=other)
    with pytest.raises(
        SystemExit, match=f"was recorded at {'1' * 40}, not at the run's commit {_head()}"
    ):
        _bind(s)
    assert not (s["results"] / "J3-attempt-1.json").exists()
    s = _setup(tmp_path / "b", FAIL, inv_mutate=other)
    with pytest.raises(
        SystemExit, match=f"was recorded at {'1' * 40}, not at the run's commit {_head()}"
    ):
        _bf(s)
    assert not (s["results"] / "J3-attempt-1.failed.json").exists()
    # unchanged positive cases: the run inventory at the run's commit binds
    assert _bind(_setup(tmp_path / "c")).name == "J3-attempt-1.json"
    assert _bf(_setup(tmp_path / "d", FAIL)).name == "J3-attempt-1.failed.json"


def test_bind_failed_stores_inventories_and_refuses_a_tampered_signed_argv(tmp_path: Path) -> None:
    s = _setup(tmp_path / "a", FAIL)
    rec = json.loads(_bf(s).read_text())
    assert rec["inventory_id"] == _vid(RID) and rec["bind_inventory_id"] == f"VAL-bindf-{RID}-1"
    assert len(rec["inventory_sha256"]) == 64 and len(rec["bind_inventory_sha256"]) == 64
    s["pc"].verify_failed_bound(rec, s["hosts"], s["trust"])
    s = _setup(tmp_path / "b", FAIL)
    f = s["hosts"] / f"{RID}.json"
    hr = json.loads(f.read_text())
    hr["argv"][hr["argv"].index("--inventory") + 1] = "VAL-other"  # not re-signed
    f.write_text(json.dumps(hr))
    _sign_inv(s["inv"], s["hosts"], "VAL-other", [])
    with pytest.raises(SystemExit, match="is invalid: payload hash mismatch"):
        _bf(s)
    assert not (s["results"] / "J3-attempt-1.failed.json").exists()


def test_summarize_checks_inventory_monotone_and_coverage(tmp_path: Path) -> None:
    _other_run(tmp_path / "hosts", "RUN-pre")
    s = _setup(tmp_path)  # J3 started after RUN-pre: N = 1
    _bind(s)
    gen = tmp_path / "gen"
    gen.mkdir()
    doc = _sum(s, gen)
    assert doc["host_runs_total_final"] == 2 and doc["jobs"][0]["host_runs_total"] == 1
    # a materialized calibration run neither seen nor bound
    _other_run(s["hosts"], "RUN-stray", _pc().expected_argv("J5", 1, 0.0, None, 0, "VAL-x"))
    with pytest.raises(SystemExit, match="neither seen by a bound job nor bound"):
        _sum(s, gen)
    (s["hosts"] / "RUN-stray.json").unlink()
    # a later job (more cumulative hours) states a smaller N: inventory stale
    s4 = _setup(tmp_path, rid="RUN-test-perfcal-2", job="J4", cum=123.0 / 3600, seen=[])
    _bind(s4, rid="RUN-test-perfcal-2", job="J4")
    with pytest.raises(SystemExit, match="decreases in start order"):
        _sum(s, gen)


def test_bind_failed_j0_is_seedless_and_unlocks_attempt_2(tmp_path: Path) -> None:
    """REVIEW-467ac7ec F2: J0 draws no seeds; its signed failure binds without a ledger entry."""
    s = _setup(tmp_path, FAIL, job="J0")
    pc = s["pc"]
    with pytest.raises(SystemExit, match="needs a bound failed attempt 1"):
        pc.check_attempt("J0", 2, s["results"], s["hosts"], s["trust"])
    rec = json.loads(_bf(s, "J0").read_text())
    assert rec["seeds"] == [] and rec["seedless"] is True and rec["host_runs_total"] == 0
    assert pc.derived_cumulative_hours(s["results"], s["hosts"], s["trust"]) == pytest.approx(
        123.0 / 3600
    )
    pc.check_attempt("J0", 2, s["results"], s["hosts"], s["trust"])  # attempt 2 of J0 is permitted
    assert _pre(s, "J0", 2)[0] == [RID]
    # J1-J9 keep the seed requirement
    s3 = _setup(tmp_path / "j3", FAIL)
    (s3["results"] / pc.LEDGER_NAME).write_text(pc.dumps({**pc.planned_ledger(), "entries": []}))
    with pytest.raises(SystemExit, match="planned seeds of J3 attempt 1 are absent"):
        _bf(s3)
