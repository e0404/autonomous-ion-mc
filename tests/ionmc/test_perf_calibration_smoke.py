# ruff: noqa: E501
"""CI-safe tests of the perf_calibration.py --smoke option (no transport, no tables, no host)."""

from __future__ import annotations

import importlib.util
import json
import subprocess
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
RID = "RUN-20261216T000001Z-0000000a"
HR_SEED = bytes(range(32))  # throwaway host-runner key (host records and archive inventories)
VM_SEED = bytes(range(32, 64))  # throwaway key of a wrong signer
PRE = "RUN-20261215T000000Z-00000001"  # an archived run before the calibration runs
STRAY = "RUN-20261215T000000Z-00000002"
GHOST = "RUN-20261214T000000Z-0000000e"  # an incomplete archived run (no record.json)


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


def _block(hosts: Path, rids: list[str], incomplete: list[str] | None = None) -> dict[str, Any]:
    """An ``archive_inventory`` block (V3-INFRA-009 shape, before file_sha256/path) listing ``rids`` with the sha256
    of their materialized files ("0" * 64 when absent) and ``incomplete`` as null entries."""
    pc = _pc()
    hrr = pc._hrr()
    ents: dict[str, str | None] = {
        r: pc.sha256_file(hosts / f"{r}.json") if (hosts / f"{r}.json").is_file() else "0" * 64
        for r in rids
    }
    ents.update(dict.fromkeys(incomplete or []))
    inc = sorted(incomplete or [])
    return {"schema": hrr.ARCHIVE_INVENTORY_SCHEMA, "total_runs": len(ents), "complete_runs": len(ents) - len(inc),
            "incomplete_run_ids": inc, "records": [[r, ents[r]] for r in sorted(ents)],
            "digest": hrr.archive_digest(ents)}  # fmt: skip


def _inv_file(path: Path, run_id: str, block: dict[str, Any], *, signer: str = "host-runner",
              seed: bytes = HR_SEED, mutate: dict[str, Any] | None = None) -> dict[str, Any]:  # fmt: skip
    """A host-runner-signed archive inventory file (the host runner's payload rule: ``attest.sign_record``, canonical
    JSON without ``attestation``); returns the record block with ``file_sha256`` / ``path``."""
    at = _attest()
    doc = {"schema": block["schema"], "task_id": "V3-009", "run_id": run_id, "generated_at_utc": "2026-12-16T00:00:00Z",
           **{k: block[k] for k in ("total_runs", "complete_runs", "incomplete_run_ids", "records", "digest")},
           **(mutate or {})}  # fmt: skip
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(at.sign_record(doc, at.keypair_from_seed(seed), signer)))
    return {**block, "file_sha256": _pc().sha256_file(path), "path": str(path)}


def _job_record(pc: Any, job: str = "J3", attempt: int = 1, cum: float = 0.0, seen: list[str] | None = None,
                arch: dict[str, Any] | None = None, rid: str | None = None) -> dict[str, Any]:  # fmt: skip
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
        "archive_inventory_digest": arch["digest"] if arch else None,
        "archive_total_runs": arch["total_runs"] if arch else None,
        "archive_file_sha256": arch["file_sha256"] if arch else None,
        "archive_run_id": rid if arch else None,
        "j0_path": None,
        "inputs": [],
        "seeds": seeds,
        "points": [pt],
    }


def _setup(tmp_path: Path, mutate: dict[str, Any] | None = None, rid: str = RID, job: str = "J3",
           signed: bool = True, cum: float = 0.0, attempt: int = 1, seen: list[str] | None = None,
           incomplete: list[str] | None = None, archive: bool = True,
           rec_mutate: dict[str, Any] | None = None) -> dict[str, Any]:  # fmt: skip
    """A published job record, its synthetic signed host-run record (throwaway key, injected trust) carrying the
    ``archive_inventory`` block of its host-runner-signed inventory file (V3-INFRA-009), and a tracked results dir
    holding the planned seed ledger. ``seen`` defaults to the host runs already materialized (the run's
    ``--host-runs-total`` = their number plus ``incomplete``)."""
    pc, at = _pc(), _attest()
    root, hosts, results = tmp_path / "root", tmp_path / "hosts", tmp_path / "results"
    if seen is None:
        seen = (
            sorted(f.stem for f in hosts.glob("*.json") if f.stem != rid) if hosts.is_dir() else []
        )
    arch = _inv_file(tmp_path / "inv" / f"{rid}.json", rid, _block(hosts, seen, incomplete))
    listed = sorted({*seen, *(incomplete or [])})
    rec = {
        **_job_record(pc, job, attempt, cum=cum, seen=listed, arch=arch, rid=rid),
        **(rec_mutate or {}),
    }
    pub = root / "benchmarks/generated" / rid / pc.STEP / pc.record_name(job, attempt)
    pub.parent.mkdir(parents=True, exist_ok=True)
    pub.write_text(pc.dumps(rec))
    digest, _ = pc._r2_io().published_manifest(root, rid)
    hr = {"task_id": "V3-009", "sha": rec["code_sha"], "sha_after": rec["code_sha"], "run_id": rid,
          "argv": pc.expected_argv(job, attempt, cum, None, len(listed)), "exit_code": 0, "succeeded": True,
          "timed_out": False, "dirty_before": False, "dirty_after": False, "committed_state_unchanged": True,
          "duration_seconds": 123.0, "output_manifest_sha256": digest,
          **({"archive_inventory": arch} if archive else {}), **(mutate or {})}  # fmt: skip
    kp = at.keypair_from_seed(HR_SEED)
    if signed:
        hr = at.sign_record(hr, kp, "host-runner")
    hosts.mkdir(exist_ok=True)
    (hosts / f"{rid}.json").write_text(json.dumps(hr))
    results.mkdir(exist_ok=True)
    if not (results / pc.LEDGER_NAME).exists():
        (results / pc.LEDGER_NAME).write_text(pc.dumps(pc.planned_ledger()))
    trust = {"host-runner": {kp.key_id: kp.public_key.hex()}}
    return {"pc": pc, "root": root, "hosts": hosts, "results": results, "trust": trust, "rec": rec, "arch": arch,
            "tmp": tmp_path}  # fmt: skip


def _bind(s: dict[str, Any], rid: str = RID, job: str = "J3", attempt: int = 1, **kw: Any) -> Path:
    out: Path = s["pc"].bind(job, attempt, rid, results=s["results"], host_records=s["hosts"],
                              samples_root=s["root"], trust=s["trust"], **kw)  # fmt: skip
    return out


def _bf(s: dict[str, Any], job: str = "J3", attempt: int = 1, rid: str = RID) -> Path:
    out: Path = s["pc"].bind_failed(job, attempt, rid, results=s["results"], host_records=s["hosts"],
                                     trust=s["trust"])  # fmt: skip
    return out


def _sum(s: dict[str, Any], gen: Path, hosts: Path | None = None) -> dict[str, Any]:
    out: dict[str, Any] = s["pc"].summarize(s["results"], hosts or s["hosts"], s["trust"], gen)
    return out


def _pre(s: dict[str, Any], job: str = "J4", attempt: int = 1, n: Any = "all", rids: list[str] | None = None,
         incomplete: list[str] | None = None, run_id: str = "RUN-20261216T010000Z-000000ff",
         **file_kw: Any) -> dict[str, Any]:  # fmt: skip
    """``host_preflight`` with a host-runner-signed inventory file written now (default: every materialized
    record; N = its total_runs)."""
    if rids is None:
        rids = sorted(f.stem for f in s["hosts"].glob("*.json"))
    path = s["tmp"] / "pre" / f"{run_id}.json"
    blk = _inv_file(path, run_id, _block(s["hosts"], rids, incomplete), **file_kw)
    out: dict[str, Any] = s["pc"].host_preflight(
        job, attempt, s["results"], s["hosts"], s["trust"],
        host_runs_total=blk["total_runs"] if n == "all" else n, inventory_path=path)  # fmt: skip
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
                    *_pc().expected_argv("J3", 1, 0.0, None, 0)[1:],
                ]
            },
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
    s4 = _setup(tmp_path, rid="RUN-20261216T000002Z-0000000b", job="J4", cum=0.0)
    with pytest.raises(SystemExit, match="differs from the derived"):
        _bind(s4, rid="RUN-20261216T000002Z-0000000b", job="J4")
    # a run that states a derived value other than the bound records give: refused
    s4 = _setup(tmp_path / "b", rid="RUN-20261216T000003Z-0000000c", job="J3", cum=0.004)
    with pytest.raises(SystemExit, match="cumulative_hours_derived"):
        _bind(s4, rid="RUN-20261216T000003Z-0000000c")
    s5 = _setup(tmp_path, rid="RUN-20261216T000004Z-0000000d", job="J5", cum=h)
    out = json.loads(_bind(s5, rid="RUN-20261216T000004Z-0000000d", job="J5").read_text())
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
    s2 = _setup(tmp_path, rid="RUN-20261216T000009Z-00000009", cum=h, attempt=2)
    assert s2["root"] == s["root"]
    out = _bind(s, rid="RUN-20261216T000009Z-00000009", attempt=2)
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
    s = _setup(tmp_path / "c", {**FAIL, "argv": s["pc"].expected_argv("J3", 1, 0.25, None, 0)})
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


def test_preflight_verifies_the_host_runner_archive_inventory(tmp_path: Path) -> None:
    """A-10 clarification 4 (2): the host-runner-signed inventory file verifies, N = total_runs, the materialized
    records equal the listed complete entries byte for byte; only then the classification."""
    _other_run(tmp_path / "hosts", PRE)
    s = _setup(tmp_path)
    pc = s["pc"]
    _bind(s)
    got = _pre(s)
    path = tmp_path / "pre" / "RUN-20261216T010000Z-000000ff.json"
    assert got["host_run_ids_seen"] == [PRE, RID] and got["archive_total_runs"] == 2
    assert got["archive_file_sha256"] == pc.sha256_file(path) and got["not_runnable_reason"] is None
    assert got["archive_run_id"] == "RUN-20261216T010000Z-000000ff"
    assert got["archive_inventory_digest"] == json.loads(path.read_text())["digest"]
    for kw, needle in (
        (
            {"signer": "validation-manager", "seed": VM_SEED},
            r"archive inventory .* is (unverified|invalid)",
        ),
        ({"seed": VM_SEED}, r"archive inventory .* is (unverified|invalid)"),
        ({"mutate": {"schema": "ionmc-other-1"}}, "archive inventory schema"),
        ({"mutate": {"task_id": "V3-008"}}, "task_id"),
        ({"run_id": "RUN-test-1"}, "not a host-runner run id"),
        ({"n": 3}, "differs from total_runs"),
        ({"mutate": {"digest": "0" * 64}}, "inconsistent"),
        ({"mutate": {"total_runs": 3}}, "inconsistent"),
        ({"rids": [PRE, RID, STRAY]}, f"not fully materialized: {STRAY}"),
        ({"rids": [RID]}, f"materialized {PRE}.json is not listed"),
    ):
        with pytest.raises(SystemExit, match=needle):
            _pre(s, **kw)
    with pytest.raises(SystemExit, match="IONMC_HOST_ARCHIVE_INVENTORY is not set"):
        pc.host_preflight(
            "J4", 1, s["results"], s["hosts"], s["trust"], host_runs_total=2, inventory_path=None
        )
    # a materialized file that differs from the listed digest (another validly signed record of PRE)
    blk_path = tmp_path / "pre2" / "RUN-20261216T010001Z-000000fe.json"
    blk = _inv_file(blk_path, "RUN-20261216T010001Z-000000fe", _block(s["hosts"], [PRE, RID]))
    _other_run(s["hosts"], PRE, ["y"])
    with pytest.raises(SystemExit, match=f"materialized {PRE}.json digest differs"):
        pc.host_preflight("J4", 1, s["results"], s["hosts"], s["trust"], host_runs_total=blk["total_runs"],
                          inventory_path=blk_path)  # fmt: skip


def test_preflight_incomplete_archived_run_is_not_runnable(
    tmp_path: Path, monkeypatch: Any
) -> None:
    """Clarification 4 (2): an incomplete archived run makes the job NOT_RUNNABLE; the record is written."""
    s = _setup(tmp_path)
    pc = s["pc"]
    _bind(s)
    got = _pre(s, incomplete=[GHOST])
    assert got["not_runnable_reason"] == f"archive has an incomplete run: {GHOST}"
    assert got["host_run_ids_seen"] == sorted([GHOST, RID]) and got[
        "archive_incomplete_run_ids"
    ] == [GHOST]

    class _D:
        EVIDENCE_TABLE_ID = "t"

        @staticmethod
        def thread_probe() -> dict[str, Any]:
            return {"threads": 1}

        @staticmethod
        def observed_host_env() -> dict[str, str]:
            return {}

    for name, val in (("load_driver", lambda: _D), ("proton_table_id", lambda c: None), ("versions", dict),
                      ("hardware", dict), ("b1_refs", list)):  # fmt: skip
        monkeypatch.setattr(pc, name, val)
    monkeypatch.setenv("IONMC_CACHE_DIR", str(tmp_path / "cache"))
    out = tmp_path / "gen-out"
    import argparse
    import shutil

    args = argparse.Namespace(job="J4", attempt=1, smoke=False, validate_only=False, out=str(out), point=None,
                              cumulative_hours=0.03, budget_hours=8.0, records_dir=str(s["results"]), j0=None,
                              cumulative_hours_derived=123.0 / 3600, host_runs_total=2, archive=got,
                              host_run_ids_seen=got["host_run_ids_seen"])  # fmt: skip
    try:
        assert pc.run_job(args) == 0
        rec = json.loads((out / "J4-attempt-1.json").read_text())
    finally:
        shutil.rmtree(out, ignore_errors=True)
    assert rec["status"] == "NOT_RUNNABLE" and rec["points"] == [] and rec["seeds"] == []
    assert rec["not_runnable_reason"] == got["not_runnable_reason"]
    assert {k: rec[k] for k in pc.ARCHIVE_RESULT_KEYS} == {
        k: got[k] for k in pc.ARCHIVE_RESULT_KEYS
    }


def test_dry_run_without_the_archive_inventory_notes_not_a_host_run(
    monkeypatch: Any, capsys: Any
) -> None:
    pc = _pc()
    monkeypatch.delenv("IONMC_HOST_ARCHIVE_INVENTORY", raising=False)
    assert pc.main(["run", "--dry-run"]) == 0
    assert "archive inventory: not a host run" in capsys.readouterr().out
    assert (
        pc.archive_result_fields(None)["archive_inventory_note"]
        == "archive inventory: not a host run"
    )


def test_bind_checks_the_signed_archive_membership(tmp_path: Path) -> None:
    """Clarification 4 (3): bind recomputes the entries from the materialized records, the pinned
    check_archive_inventory passes, the result states the record's digest and run id, monotone, stored copy."""
    _other_run(tmp_path / "hosts", PRE)
    s = _setup(tmp_path)
    out = json.loads(_bind(s).read_text())
    assert out["archive_inventory"] == {"run_id": RID, "digest": s["arch"]["digest"], "total_runs": 1,
                                        "complete_runs": 1, "file_sha256": s["arch"]["file_sha256"]}  # fmt: skip
    assert (
        "archive_inventory" in s["pc"].BIND_FIELDS
        and s["pc"].body_sha256(out) == out["published_sha256"]
    )
    bad = {**out, "archive_inventory": {**out["archive_inventory"], "total_runs": 2}}
    with pytest.raises(SystemExit, match="archive_inventory of the binding differs"):
        s["pc"].verify_bound(bad, s["hosts"], s["trust"])
    # a listed run not materialized
    s2 = _setup(tmp_path / "a", seen=[STRAY])
    with pytest.raises(SystemExit, match=f"archive run {STRAY} listed by .* is not materialized"):
        _bind(s2)
    # a listed materialized record whose bytes differ from the listed digest
    _other_run(tmp_path / "b" / "hosts", PRE)
    s3 = _setup(tmp_path / "b")
    _other_run(s3["hosts"], PRE, ["y"])
    with pytest.raises(SystemExit, match=f"materialized {PRE}.json digest differs"):
        _bind(s3)
    # the job result's digest / run id differ from the signed record's
    s4 = _setup(tmp_path / "c", rec_mutate={"archive_inventory_digest": "0" * 64})
    with pytest.raises(SystemExit, match="archive_inventory_digest"):
        _bind(s4)
    s5 = _setup(tmp_path / "d", rec_mutate={"archive_run_id": "RUN-20261216T000005Z-00000005"})
    with pytest.raises(SystemExit, match="archive_run_id"):
        _bind(s5)
    # an older host runner: no archive_inventory block
    s6 = _setup(tmp_path / "e", archive=False)
    with pytest.raises(SystemExit, match="carries no valid archive_inventory"):
        _bind(s6)
    # an earlier bound run absent from the later run's membership (not monotone)
    rid2 = "RUN-20261216T000002Z-0000000b"
    s7 = _setup(tmp_path, rid=rid2, job="J4", cum=123.0 / 3600, seen=[PRE])
    with pytest.raises(SystemExit, match=f"earlier bound runs absent .*{RID}"):
        _bind(s7, rid=rid2, job="J4")
    assert not (s["results"] / "J4-attempt-1.json").exists()


def test_bind_failed_checks_the_signed_archive_membership(tmp_path: Path) -> None:
    s = _setup(tmp_path, FAIL)
    rec = json.loads(_bf(s).read_text())
    assert (
        rec["archive_inventory"]["run_id"] == RID
        and rec["archive_inventory"]["digest"] == s["arch"]["digest"]
    )
    assert "inventory_id" not in rec and "bind_inventory_id" not in rec
    f = s["results"] / "J3-attempt-1.failed.json"
    f.write_text(f.read_text().replace(s["arch"]["digest"], "0" * 64))
    with pytest.raises(SystemExit, match="archive_inventory of the failed binding differs"):
        s["pc"].verify_failed_bound(json.loads(f.read_text()), s["hosts"], s["trust"])
    s2 = _setup(tmp_path / "a", FAIL, seen=[STRAY])
    with pytest.raises(SystemExit, match="is not materialized"):
        _bf(s2)
    _other_run(tmp_path / "b" / "hosts", PRE)
    s3 = _setup(tmp_path / "b", FAIL)
    _other_run(s3["hosts"], PRE, ["y"])
    with pytest.raises(SystemExit, match="digest differs"):
        _bf(s3)
    s4 = _setup(tmp_path / "c", FAIL, archive=False)
    with pytest.raises(SystemExit, match="carries no valid archive_inventory"):
        _bf(s4)
    s5 = _setup(tmp_path / "d")
    _bind(s5)
    rid2 = "RUN-20261216T000002Z-0000000b"
    _setup(tmp_path / "d", FAIL, rid=rid2, job="J4", cum=123.0 / 3600, seen=[])
    with pytest.raises(SystemExit, match="earlier bound runs absent"):
        _bf(s5, "J4", rid=rid2)


def test_summarize_final_coverage_and_archive_incomplete(tmp_path: Path) -> None:
    _other_run(tmp_path / "hosts", PRE)
    s = _setup(tmp_path)  # J3 started after PRE: N = 1
    _bind(s)
    gen = tmp_path / "gen"
    gen.mkdir()
    doc = _sum(s, gen)
    assert doc["host_runs_total_final"] == 2 and doc["jobs"][0]["host_runs_total"] == 1
    assert doc["inventory_final"] == {"run_id": RID, "digest": s["arch"]["digest"], "total_runs": 1}
    assert doc["archive_incomplete"] is False and "inventory_final_id" not in doc
    # a materialized calibration run neither seen nor bound
    _other_run(s["hosts"], STRAY, _pc().expected_argv("J5", 1, 0.0, None, 0))
    with pytest.raises(SystemExit, match="neither seen by a bound job nor bound"):
        _sum(s, gen)
    (s["hosts"] / f"{STRAY}.json").unlink()
    # final coverage: the last bound run by run id must list every other bound run
    t = tmp_path / "f"
    rid2 = "RUN-20261216T000002Z-0000000b"
    s2 = _setup(t, rid=rid2, job="J4")
    _bind(s2, rid=rid2, job="J4")
    s1 = _setup(t, rid=RID, cum=123.0 / 3600)  # lists rid2; but RID sorts first
    _bind(s1)
    with pytest.raises(SystemExit, match="final archive inventory .* does not list the bound runs"):
        _sum(s1, tmp_path / "gen")
    # archive_incomplete: a NOT_RUNNABLE record citing an incomplete run; every later job is NOT_RUNNABLE
    t = tmp_path / "g"
    reason = f"archive has an incomplete run: {GHOST}"
    nr = {"status": "NOT_RUNNABLE", "not_runnable_reason": reason, "points": [], "seeds": []}
    s1 = _setup(t, incomplete=[GHOST], rec_mutate=nr)
    _bind(s1)
    # a later run claiming a complete archive is refused at bind (no later statement clears it)
    s2 = _setup(t, rid=rid2, job="J4", cum=123.0 / 3600)
    with pytest.raises(
        SystemExit, match=f"archive has an incomplete run: {GHOST} \\(reported by {RID}\\)"
    ):
        _bind(s2, rid=rid2, job="J4")
    s2 = _setup(t, rid=rid2, job="J4", cum=123.0 / 3600, incomplete=[GHOST], rec_mutate=nr)
    _bind(s2, rid=rid2, job="J4")
    doc = _sum(s1, tmp_path / "gen")
    assert doc["archive_incomplete"] is True and doc["archive_incomplete_run_ids"] == [GHOST]
    assert doc["archive_incomplete_reported_by"] == RID
    full = f"{reason} (reported by {RID})"
    assert [(j["job"], j["status"], j["not_runnable_reason"]) for j in doc["jobs"]] == [
        ("J3", "NOT_RUNNABLE", full), ("J4", "NOT_RUNNABLE", full)]  # fmt: skip


def test_incomplete_reported_by_a_failed_attempt_is_never_cleared(tmp_path: Path) -> None:
    """REVIEW-f86fa411: incompleteness comes from EVERY bound record's signed host record, failed attempts included;
    a later run claiming completeness is refused at bind; a job that ran despite an incomplete archive is refused."""
    s = _setup(
        tmp_path, FAIL, incomplete=[GHOST]
    )  # failed before its NOT_RUNNABLE result was written
    _bf(s)
    rid9 = "RUN-20261216T000009Z-00000009"
    h = 123.0 / 3600
    s9 = _setup(tmp_path, rid=rid9, attempt=2, cum=h)  # claims a complete archive
    with pytest.raises(
        SystemExit, match=f"archive has an incomplete run: {GHOST} \\(reported by {RID}\\)"
    ):
        _bind(s9, rid=rid9, attempt=2)
    s9 = _setup(
        tmp_path, rid=rid9, attempt=2, cum=h, incomplete=[GHOST]
    )  # ran despite it (RECORDED)
    with pytest.raises(SystemExit, match="disagrees with its signed archive inventory"):
        _bind(s9, rid=rid9, attempt=2)
    reason = f"archive has an incomplete run: {GHOST}"
    nr = {"status": "NOT_RUNNABLE", "not_runnable_reason": reason, "points": [], "seeds": []}
    s9 = _setup(tmp_path, rid=rid9, attempt=2, cum=h, incomplete=[GHOST], rec_mutate=nr)
    _bind(s9, rid=rid9, attempt=2)
    doc = _sum(s, tmp_path / "gen")
    assert doc["archive_incomplete"] is True and doc["archive_incomplete_run_ids"] == [GHOST]
    assert (
        doc["archive_incomplete_reported_by"] == RID and doc["failed_attempts"][0]["run_id"] == RID
    )
    assert [(j["run_id"], j["status"]) for j in doc["jobs"]] == [(rid9, "NOT_RUNNABLE")]
    assert doc["jobs"][0]["not_runnable_reason"] == f"{reason} (reported by {RID})"
    # a success record whose signed inventory has an incomplete entry: both sources must agree in summarize too
    t = tmp_path / "s"
    s1 = _setup(t, incomplete=[GHOST], rec_mutate=nr)
    _bind(s1)
    f = s1["results"] / "J3-attempt-1.json"
    rec = json.loads(f.read_text())
    rec["status"] = "RECORDED"
    rec["published_sha256"] = s1["pc"].body_sha256(rec)
    f.write_text(s1["pc"].dumps(rec))
    with pytest.raises(SystemExit):  # the tampered result no longer re-verifies against its seal
        _sum(s1, tmp_path / "gen")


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
    assert _pre(s, "J0", 2)["host_run_ids_seen"] == [RID]
    # J1-J9 keep the seed requirement
    s3 = _setup(tmp_path / "j3", FAIL)
    (s3["results"] / pc.LEDGER_NAME).write_text(pc.dumps({**pc.planned_ledger(), "entries": []}))
    with pytest.raises(SystemExit, match="planned seeds of J3 attempt 1 are absent"):
        _bf(s3)


def _tree_rec(
    pc: Any, name: str, tree: dict[str, str], failed: bool = False, run_id: str | None = "RUN-x"
) -> dict[str, Any]:
    return {"schema": pc.FAILED_SCHEMA if failed else "ionmc-perf-calib-1", "status": "FAILED" if failed else "RECORDED",
            "run_id": run_id, **tree}  # fmt: skip


def test_check_prior_trees_refuses_a_measured_or_foreign_job_tree(tmp_path: Path) -> None:
    """A-10 clarification 5 (3): a job record at a foreign tree, or a FAILED attempt sharing its tree with a job
    record, refuses (the tolerated case needs a verified binding: see the summarize test below)."""
    pc = _pc()
    cur = {"src_ionmc_tree": "a" * 40, "scripts_tree_sha256": "b" * 64}
    old = {"src_ionmc_tree": "a" * 40, "scripts_tree_sha256": "c" * 64}

    def put(d: Path, name: str, rec: dict[str, Any]) -> None:
        d.mkdir(exist_ok=True)
        (d / name).write_text(json.dumps(rec))

    d2 = tmp_path / "shared"
    put(d2, "J0-attempt-1.failed.json", _tree_rec(pc, "f", old, failed=True))
    put(
        d2, "J3-attempt-1.json", _tree_rec(pc, "j", old)
    )  # a job record measured at the failed attempt's tree
    with pytest.raises(SystemExit, match="measurement tree"):
        pc.check_prior_trees(d2, cur)
    d3 = tmp_path / "job-foreign"
    put(d3, "J3-attempt-1.json", _tree_rec(pc, "j", old))
    with pytest.raises(SystemExit, match="measurement tree"):
        pc.check_prior_trees(d3, cur)
    d4 = tmp_path / "failed-wrong-status"  # only a genuine FAILED record is tolerated
    put(
        d4,
        "J0-attempt-1.failed.json",
        {**_tree_rec(pc, "f", old, failed=True), "status": "RECORDED"},
    )
    with pytest.raises(SystemExit, match="measurement tree"):
        pc.check_prior_trees(d4, cur)
    d5 = tmp_path / "failed-same-tree"
    put(d5, "J0-attempt-1.failed.json", _tree_rec(pc, "f", cur, failed=True))
    pc.check_prior_trees(d5, cur)


def _earlier_commit(pc: Any) -> str:
    """A real earlier commit that touched the calibration script (its measurement tree differs from HEAD's)."""
    old = subprocess.run(["git", "log", "-n1", "--skip=1", "--format=%H", "--", "benchmarks/transport/perf_calibration.py"],
                         capture_output=True, text=True, cwd=REPO, check=False).stdout.strip()  # fmt: skip
    if len(old) != 40 or pc.measurement_tree(old) == pc.measurement_tree("HEAD"):
        pytest.skip("history lacks an earlier commit with another measurement tree")
    return old


def test_summarize_tolerates_a_pre_measurement_failed_attempt_only(tmp_path: Path) -> None:
    """A-10 clarification 5 (3), end to end: a bound FAILED attempt 1 at the REAL tree of an earlier commit with no
    job record there summarizes next to a RECORDED attempt 2 at the current tree (its hours still counted, marked
    ``pre_measurement``); a failed binding whose tree digest was edited after binding is refused by
    ``verify_failed_bound`` (so by ``summarize`` and ``check_prior_trees``)."""
    pc0 = _pc()
    old = _earlier_commit(pc0)
    s = _setup(tmp_path, {**FAIL, "sha": old})
    pc = s["pc"]
    h = 123.0 / 3600
    dest = pc.bind_failed(
        "J3", 1, RID, results=s["results"], host_records=s["hosts"], trust=s["trust"], head=old
    )
    assert (
        json.loads(dest.read_text())["scripts_tree_sha256"]
        == pc.measurement_tree(old)["scripts_tree_sha256"]
    )
    rid2 = "RUN-20261216T000009Z-00000009"
    _setup(tmp_path, rid=rid2, cum=h, attempt=2)
    _bind(s, rid=rid2, attempt=2)
    cur = pc.measurement_tree("HEAD")
    pc.check_prior_trees(
        s["results"], cur, s["hosts"], s["trust"]
    )  # tolerated: verified, no job record at its tree
    gen = tmp_path / "gen"
    gen.mkdir()
    doc = _sum(s, gen)
    assert [e["pre_measurement"] for e in doc["failed_attempts"]] == [True]
    assert doc["cumulative_host_h"] == pytest.approx(2 * h) and len(doc["jobs"]) == 1
    good = dest.read_text()
    dest.write_text(pc.dumps({**json.loads(good), "scripts_tree_sha256": "0" * 64}))
    with pytest.raises(SystemExit, match="differ from measurement_tree"):
        pc.check_prior_trees(s["results"], cur, s["hosts"], s["trust"])
    with pytest.raises(SystemExit, match="differ from measurement_tree"):
        _sum(s, gen)
    dest.write_text(good)
    # bind refuses a job record at a tree its commit does not have, so the shared predicate is checked directly:
    # a job record at the failed attempt's tree makes it a measured failure (summarize then keeps it in the tree set)
    fa = {
        "schema": pc.FAILED_SCHEMA,
        "status": "FAILED",
        "src_ionmc_tree": "a" * 40,
        "scripts_tree_sha256": "0" * 64,
    }
    job_cur = {"status": "RECORDED", "src_ionmc_tree": "a" * 40, "scripts_tree_sha256": "b" * 64}
    assert pc.pre_measurement_failures([fa, job_cur]) == {0}
    assert (
        pc.pre_measurement_failures([fa, job_cur, {**job_cur, "scripts_tree_sha256": "0" * 64}])
        == set()
    )
    assert (
        pc.pre_measurement_failures(
            [fa, {**job_cur, "status": "NOT_RUNNABLE", "scripts_tree_sha256": "0" * 64}]
        )
        == set()
    )
