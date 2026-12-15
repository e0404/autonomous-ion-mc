"""V3-009 S8a: the TOPAS records aggregator on synthetic runs (signed records, bindings,
determinism).

Synthetic fixture in ``tmp_path``: runs signed by a throwaway key, outputs from the synthetic
TOPAS writers of ``test_v3_009_topas_io.py``, the real committed bundles and frozen manifest (read
only) and an injected fake git. Not a clinical claim."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import sys
from pathlib import Path
from typing import Any

import pytest

HERE = Path(__file__).resolve().parent
SELF_ROOT = HERE.parents[1]
ROOT = Path(os.environ.get("V3009_REPO_ROOT", SELF_ROOT))  # the repository (read only)
sys.path.insert(0, str(ROOT))
from infrastructure.experiment_v3 import attest, common  # noqa: E402


def _mod(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


REC = _mod("_v3009_records_test", SELF_ROOT / "validation/scripts/nuclear/v3009_topas_records.py")
TIO = _mod("_v3009_topas_io_helpers", ROOT / "tests/ionmc/test_v3_009_topas_io.py")
CODE = "c0de" * 10
SEAL_COMMIT = "5ea1" * 10
SEALING_HEAD = "beef" * 10
KEY = attest.generate_keypair()
TRUST = {"reference-runner": {KEY.key_id: KEY.public_key.hex()}}
PLAN = (
    "intro\n```json\n"
    + json.dumps(
        {k: "x" * 7 for k in REC.SEAL_KEYS}
        | {"seal_manifest_commit": SEAL_COMMIT, "sealing_head_sha": SEALING_HEAD}
    )
    + "\n```\n"
)
SEAL_MANIFEST = json.dumps({"seal_sha": SEALING_HEAD}).encode()
FROZEN = (ROOT / REC.FROZEN_REL).read_bytes()
TRUST_FILE = json.dumps(
    {"reference-runner": [{"key_id": KEY.key_id, "public_key": KEY.public_key.hex()}]}
).encode()


class FakeGit:
    """Blobs of the synthetic repository: bundles and the frozen manifest from the worktree."""

    def __init__(self) -> None:
        self.over: dict[tuple[str, str], bytes] = {}
        self.descendants = {CODE}

    def blob(self, rev: str, path: str) -> bytes:
        if (rev, path) in self.over:
            return self.over[(rev, path)]
        fixed = {
            REC.PLAN_REL: PLAN.encode(),
            REC.SEAL_MANIFEST_REL: SEAL_MANIFEST,
            REC.TRUST_REL: TRUST_FILE,
            REC.FROZEN_REL: FROZEN,
        }
        return fixed[path] if path in fixed else (ROOT / path).read_bytes()

    def blob_id(self, rev: str, path: str) -> str:
        return hashlib.sha1(self.blob(rev, path)).hexdigest()

    def rev_parse(self, rev: str) -> str:
        return rev

    def is_ancestor(self, a: str, b: str) -> bool:
        return a == SEAL_COMMIT and b in self.descendants

    def git(self) -> Any:
        return REC.Git(self.blob, self.blob_id, self.rev_parse, self.is_ancestor)


HAD012 = """G4WT0 >
-------- WWWW ------- G4Exception-START -------- WWWW -------
*** G4Exception : had012
      issued by : G4HadronicProcess:CheckResult()
Warning: Bad energy non-conservation detected, will re-sample the interaction

*** This is just a warning message. ***
-------- WWWW -------- G4Exception-END --------- WWWW -------
"""


def stdout_text(histories: int, extra: str = HAD012) -> str:
    return (
        "G4WT0 > Begin processing for Run: 0, History: 0\n"
        + extra
        + "\nTOPAS run sequence complete.\n"
        + f"Particle source Beam: Total number of histories: {histories}\n"
        + "Particle source Demo: Total number of histories: 0\n"
    )


def make_run(
    cache: Path,
    case: int,
    part: int,
    *,
    z_p: int = 2,
    thin: bool = False,
    sign: bool = True,
    code: str = CODE,
    stdout: str | None = None,
    stderr: str = "",
) -> str:
    bundle = ROOT / REC.BUNDLES_REL / f"v3009-{case}-p{part}"
    case_json = json.loads((bundle / "case.json").read_text())
    req = {
        "case": case_json,
        "code_sha": code,
        "dirty": False,
        "schema_version": 2,
        "input_files": {
            f: {
                "sha256": hashlib.sha256((bundle / f).read_bytes()).hexdigest(),
                "bytes": (bundle / f).stat().st_size,
            }
            for f in ("case.json", "input.txt")
        },
    }
    cfg = common.digest(req)
    rid = f"REF-{cfg[:20]}-{part:08x}"
    d = cache / rid
    work = d / "work"
    TIO._write_part(work, case_json, z_p, thin, 1.0 + 0.01 * part, 5000)
    for f in ("case.json", "input.txt"):
        (work / f).write_bytes((bundle / f).read_bytes())
    raw = json.dumps(req, sort_keys=True).encode()
    (d / "request.json").write_bytes(raw)
    inv = common.inventory(work, allow_internal_links=True)
    out_b = (stdout if stdout is not None else stdout_text(case_json["histories"])).encode()
    (d / "stdout.txt").write_bytes(out_b)
    (d / "stderr.txt").write_bytes(stderr.encode())
    rec: dict[str, Any] = {
        "schema_version": 3,
        "run_id": rid,
        "code_sha": code,
        "configuration_id": cfg,
        "engine": "topas",
        "task_id": "v3-009",
        "succeeded": True,
        "exit_code": 0,
        "timed_out": False,
        "missing_outputs": [],
        "seconds": 12.5,
        "started_at": "2026-12-07T10:00:00+00:00",
        "finished_at": "2026-12-07T10:00:12+00:00",
        "output_files_sha256": common.digest(inv),
        "output_count": len(inv),
        "request_sha256": hashlib.sha256(raw).hexdigest(),
        "error": None,
        "stdout_sha256": hashlib.sha256(out_b).hexdigest(),
        "stderr_sha256": hashlib.sha256(stderr.encode()).hexdigest(),
        "stderr": {"bytes": len(stderr.encode()), "text": stderr, "truncated": False},
    }
    if sign:
        rec = attest.sign_record(rec, KEY, "reference-runner")
    (d / "record.json").write_text(json.dumps(rec))
    (d / "transfer-manifest.json").write_text(
        json.dumps({"engine": "topas", "files": {f"work/{k}": v for k, v in inv.items()}})
    )
    return rid


def make_case(cache: Path, case: int = 1, parts: tuple[int, ...] = (0, 1, 2, 3), **kw: Any):
    return [(case, p, make_run(cache, case, p, **kw)) for p in parts]


def build(
    runs: list[tuple[int, int, str]], cache: Path, fg: FakeGit | None = None
) -> dict[str, str]:
    fg = fg or FakeGit()
    # cases=(1,): the synthetic fixtures hold case 1 only (the default is the full 1-13 set)
    return REC.build_records(runs, cache, root=ROOT, git=fg.git(), trust=TRUST, cases=(1,))


def test_build_records_and_determinism(tmp_path: Path) -> None:
    runs = make_case(tmp_path)
    r1 = build(runs, tmp_path)
    assert sorted(r1) == sorted(
        ["index.json", "summary.json", "case-1.json"] + [f"runs/{rid}.json" for _, _, rid in runs]
    )
    assert r1 == build(runs, tmp_path)  # byte-for-byte reproducible
    case = json.loads(r1["case-1.json"])
    assert case["schema"] == REC.CASE_SCHEMA and case["k_parts"] == 4 and case["n_total"] == 20000
    assert case["z_p"] == 2 and case["thin"] is False and len(case["run_ids"]) == 4
    assert case["point"]["r80_t_mm"] is not None and "CutForElectron = 0.05 mm" in case["cuts"]
    idx = json.loads(r1["index.json"])
    assert idx["schema"] == REC.INDEX_SCHEMA and idx["seal"]["seal_manifest_commit"] == SEAL_COMMIT
    assert idx["frozen_bundle_set_digest"] == json.loads(FROZEN)["bundle_set_digest"]
    run = json.loads(r1[f"runs/{runs[0][2]}.json"])
    assert run["log"] == {
        "g4exception_blocks": 1,
        "g4exception_by_id": {"had012": 1},
        "killed_or_stuck_lines": 0,
        "histories_reported": 5000,
    }
    assert case["log_totals"]["g4exception_by_id"] == {"had012": 4}
    assert case["log_totals"]["histories_reported"] == 20000
    assert json.loads(r1["index.json"])["runs"][0]["log"] == run["log"]
    assert run["record"]["attestation"]["signer"] == "reference-runner"
    assert run["bundle"] == "v3009-1-p0" and set(run["bundle_files"]) == {"case.json", "input.txt"}
    for text in r1.values():
        assert "NaN" not in text and "Infinity" not in text
    # write + check
    out = tmp_path / "out"
    REC.write_records(r1, out)
    assert REC.check_records(r1, out) == []
    (out / "summary.json").write_text("{}\n")
    assert REC.check_records(r1, out) == ["differs: summary.json"]
    (out / "summary.json").write_text(r1["summary.json"])
    (out / "extra.json").write_text("{}")
    assert REC.check_records(r1, out) == ["extra: extra.json"]
    (out / "extra.json").unlink()
    (out / "case-1.json").unlink()
    assert REC.check_records(r1, out) == ["missing: case-1.json"]


def refuse(
    runs: list[tuple[int, int, str]], cache: Path, match: str, fg: FakeGit | None = None
) -> None:
    with pytest.raises(REC.RecordsError, match=match):
        build(runs, cache, fg)


def test_unsigned_record_refused(tmp_path: Path) -> None:
    runs = make_case(tmp_path, sign=False)
    refuse(runs, tmp_path, "not verified")


def test_record_identity_mismatches(tmp_path: Path) -> None:
    runs = make_case(tmp_path)
    rid0 = runs[0][2]
    rec = json.loads((tmp_path / rid0 / "record.json").read_text())
    other = dict(rec)
    other["code_sha"] = "d" * 40  # signed fields changed after signing
    (tmp_path / rid0 / "record.json").write_text(json.dumps(other))
    refuse(runs, tmp_path, "not verified")
    # a genuine record of another run presented for this id
    (tmp_path / rid0 / "record.json").write_text(
        (tmp_path / runs[1][2] / "record.json").read_text()
    )
    refuse(runs, tmp_path, "run id differs|not verified")


def test_configuration_binding(tmp_path: Path) -> None:
    runs = make_case(tmp_path)
    rid = runs[0][2]
    p = tmp_path / rid / "request.json"
    req = json.loads(p.read_text())
    req["dirty"] = True  # the request is no longer the configuration the record signed
    p.write_text(json.dumps(req, sort_keys=True))
    refuse(runs, tmp_path, "request.json is not the configuration")


def test_tampered_work_file_refused(tmp_path: Path) -> None:
    runs = make_case(tmp_path)
    f = tmp_path / runs[2][2] / "work" / "flu_z1.csv"
    f.write_text(f.read_text() + "\n")
    refuse(runs, tmp_path, "inventory digest differs")


def test_bundle_must_equal_frozen_manifest_and_head(tmp_path: Path) -> None:
    runs = make_case(tmp_path)
    fg = FakeGit()
    fg.over[("HEAD", f"{REC.BUNDLES_REL}/v3009-1-p0/input.txt")] = b"changed\n"
    refuse(runs, tmp_path, "!= bundle at HEAD", fg)
    fg2 = FakeGit()
    man = json.loads(FROZEN)
    man["bundles"]["v3009-1-p1"]["input.txt"] = "0" * 64
    for rev in ("HEAD", CODE):  # consistent at both revisions: only the bundle entry is wrong
        fg2.over[(rev, REC.FROZEN_REL)] = json.dumps(man).encode()
    refuse(runs, tmp_path, "bundle bytes differ from the frozen manifest", fg2)


def test_wrong_seed_refused(tmp_path: Path) -> None:
    runs = make_case(tmp_path)
    runs[1] = (1, 0, runs[1][2])  # part 1's run listed as part 0 -> duplicate then wrong bundle
    with pytest.raises(REC.RecordsError):
        REC.parse_runs("\n".join(f"{c} {p} {r}" for c, p, r in runs))
    runs2 = make_case(tmp_path / "b")
    swapped = [(1, 0, runs2[1][2]), (1, 1, runs2[0][2]), runs2[2], runs2[3]]
    refuse(swapped, tmp_path / "b", "frozen manifest|seed|run id|bundle")


def test_code_sha_must_descend_from_seal(tmp_path: Path) -> None:
    runs = make_case(tmp_path)
    fg = FakeGit()
    fg.descendants = set()
    refuse(runs, tmp_path, "does not descend from the seal commit", fg)


def test_seal_blob_equals_seal_commit_and_frozen_blob_equals_head_at_code_sha(
    tmp_path: Path,
) -> None:
    runs = make_case(tmp_path)
    fg = FakeGit()
    fg.over[(CODE, REC.SEAL_MANIFEST_REL)] = b'{"seal_sha": "other"}'
    refuse(runs, tmp_path, "seal-manifest.json changed between the seal commit and code_sha", fg)
    fg2 = FakeGit()
    fg2.over[(CODE, REC.FROZEN_REL)] = FROZEN + b" "
    refuse(runs, tmp_path, "topas-frozen-bundles.json changed since code_sha", fg2)
    fg3 = FakeGit()
    fg3.over[(SEAL_COMMIT, REC.SEAL_MANIFEST_REL)] = b'{"seal_sha": "other"}'
    fg3.over[(CODE, REC.SEAL_MANIFEST_REL)] = b'{"seal_sha": "other"}'
    refuse(runs, tmp_path, "seal_sha != note", fg3)


def test_campaign1_binds_to_sealed_c1_manifest_after_reseal(tmp_path: Path) -> None:
    runs = make_case(tmp_path)
    fg = FakeGit()
    # seal 2 replaced the manifest at HEAD; the run's code_sha still carries the sealed blob
    fg.over[("HEAD", REC.SEAL_MANIFEST_REL)] = b'{"seal_sha": "resealed"}'
    assert build(runs, tmp_path, fg)
    fg2 = FakeGit()
    fg2.over[("HEAD", REC.SEAL_MANIFEST_REL)] = b'{"seal_sha": "resealed"}'
    fg2.over[(CODE, REC.SEAL_MANIFEST_REL)] = b'{"seal_sha": "resealed"}'  # != the seal commit's
    refuse(runs, tmp_path, "changed between the seal commit and code_sha", fg2)


def test_campaign2_not_implemented_refused(tmp_path: Path) -> None:
    runs = make_case(tmp_path)
    note2 = json.loads(PLAN.split("```json")[1].split("```")[0]) | {"campaign": 2}
    fg = FakeGit()
    plan2 = PLAN + "```json\n" + json.dumps(note2) + "\n```\n"
    fg.over[("HEAD", REC.PLAN_REL)] = plan2.encode()
    with pytest.raises(REC.RecordsError, match="campaign 2 records are not implemented yet"):
        REC.build_records(
            runs, tmp_path, root=ROOT, git=fg.git(), trust=TRUST, cases=(1,), campaign=2
        )


def test_k_and_duplicates_refused(tmp_path: Path) -> None:
    runs = make_case(tmp_path, parts=(0, 1, 2))
    refuse(runs, tmp_path, "K = 4")
    with pytest.raises(REC.RecordsError, match="duplicate"):
        REC.parse_runs("1 0 REF-a\n1 0 REF-b\n")
    with pytest.raises(REC.RecordsError, match="cannot parse"):
        REC.parse_runs("1 0 notaref\n")
    assert REC.parse_runs("# c\n1 0 REF-a ok 39.9s eb64e763\n\n2 3 REF-b\n") == [
        (1, 0, "REF-a"),
        (2, 3, "REF-b"),
    ]


def test_seal_note_parsing() -> None:
    assert REC.parse_seal_note(PLAN)["seal_manifest_commit"] == SEAL_COMMIT
    with pytest.raises(REC.RecordsError, match="exactly one"):
        REC.parse_seal_note("no note here")
    with pytest.raises(REC.RecordsError):
        REC.parse_seal_note(PLAN + PLAN)


def test_seal_note_campaign_selection_and_exact_keys() -> None:
    base = json.loads(PLAN.split("```json")[1].split("```")[0])
    note2 = base | {"campaign": 2, "seal_manifest_commit": "2" * 40}

    def plan(*notes: dict) -> str:
        return "".join(f"```json\n{json.dumps(n)}\n```\n" for n in notes)

    both = plan(base, note2)
    assert REC.parse_seal_note(both)["seal_manifest_commit"] == SEAL_COMMIT
    got2 = REC.parse_seal_note(both, campaign=2)
    assert got2["seal_manifest_commit"] == "2" * 40 and got2["campaign"] == 2
    with pytest.raises(REC.RecordsError, match="exactly one seal note for campaign 1, found 2"):
        REC.parse_seal_note(plan(base, base))
    with pytest.raises(REC.RecordsError, match="campaign 2, found 0"):
        REC.parse_seal_note(plan(base), campaign=2)
    with pytest.raises(REC.RecordsError, match="exactly the keys"):
        REC.parse_seal_note(plan(note2 | {"extra": "x"}), campaign=2)
    with pytest.raises(REC.RecordsError, match="exactly the keys"):
        REC.parse_seal_note(plan(base | {"extra": "x"}))
    with pytest.raises(REC.RecordsError, match="campaign must be 1 or 2"):
        REC.parse_seal_note(plan(base, note2 | {"campaign": 3}))
    with pytest.raises(REC.RecordsError, match="exactly the keys"):
        REC.parse_seal_note(plan({k: v for k, v in note2.items() if k != "validation_id"}), 2)


def test_failed_run_fields_refused(tmp_path: Path) -> None:
    runs = make_case(tmp_path)
    rid = runs[0][2]
    rec = json.loads((tmp_path / rid / "record.json").read_text())
    rec.pop("attestation")
    for field, val, msg in (("timed_out", True, "timeout"), ("exit_code", 1, "did not succeed")):
        bad = dict(rec) | {field: val}
        (tmp_path / rid / "record.json").write_text(
            json.dumps(attest.sign_record(bad, KEY, "reference-runner"))
        )
        refuse(runs, tmp_path, msg)


def test_pfilt_record_binds_and_reports(tmp_path: Path) -> None:
    rid = make_run(tmp_path, 4, 12, z_p=6)
    work = tmp_path / rid / "work"
    n = 1000
    case = json.loads((work / "case.json").read_text())
    assert case["histories"] == n
    TIO._write_filt(work, 6, 200, n=n)
    for f in work.glob("lat_*"):
        f.unlink()
    # outputs expected by the bound record are re-inventoried: sign a fresh record for the new files
    rec = json.loads((tmp_path / rid / "record.json").read_text())
    rec.pop("attestation")
    inv = common.inventory(work, allow_internal_links=True)
    rec["output_files_sha256"], rec["output_count"] = common.digest(inv), len(inv)
    (tmp_path / rid / "record.json").write_text(
        json.dumps(attest.sign_record(rec, KEY, "reference-runner"))
    )
    (tmp_path / rid / "transfer-manifest.json").write_text(
        json.dumps({"files": {f"work/{k}": v for k, v in inv.items()}})
    )
    text = REC.pfilt_record(rid, tmp_path, root=ROOT, git=FakeGit().git(), trust=TRUST)
    out = json.loads(text)
    assert out["bundle"] == "v3009-4-p12" and out["filter_consistency"]["all_pass"] in (True, False)
    assert "NaN" not in text


def _resign(cache: Path, rid: str, **fields: Any) -> None:
    rec = json.loads((cache / rid / "record.json").read_text())
    rec.pop("attestation")
    rec.update(fields)
    (cache / rid / "record.json").write_text(
        json.dumps(attest.sign_record(rec, KEY, "reference-runner"))
    )


def test_log_tampering_and_content_refused(tmp_path: Path) -> None:
    runs = make_case(tmp_path)
    p = tmp_path / runs[0][2] / "stdout.txt"
    p.write_text(p.read_text() + "x\n")  # the signed record binds the full log
    refuse(runs, tmp_path, "stdout.txt sha256 differs")
    q = tmp_path / "b"
    q.mkdir()
    bad = [
        (stdout_text(5000, "Track stuck or not moving\n"), "killed/stuck"),
        (stdout_text(5000, "Track KILLED by the step limit\n"), "killed/stuck"),
        (stdout_text(4999), "histories reported"),
        (stdout_text(5000).replace("TOPAS run sequence complete.\n", ""), "not complete"),
    ]
    for i, (text, msg) in enumerate(bad):
        c = q / str(i)
        c.mkdir()
        refuse(make_case(c, parts=(0, 1, 2, 3), stdout=text), c, msg)
    c = q / "err"
    c.mkdir()
    refuse(make_case(c, stderr="boom\n"), c, "stderr is not empty")
    c = q / "sha"
    c.mkdir()
    runs = make_case(c)
    _resign(c, runs[1][2], stderr_sha256="0" * 64)
    refuse(runs, c, "stderr.txt sha256 differs")


EVIDENCE_CODE_SHA = "96720385e00995e76767b39f0178d311bfba20ba"
# the first run (case 1 part 0) ran at the earlier seal descendant eb64e763 (an ancestor)
FIRST_RUN_CODE_SHA = "eb64e7630c02100875a3544a248b0e884fc555f8"
PFILT_RUN_ID = "REF-b0f042348b128d68ad08-da6e0742"


def test_committed_topas_records_regenerate_from_the_cache_lv_tier() -> None:
    """LV tier only (IONMC_LV_TIER=1 and the 52 materialized runs of topas-evidence-runs.txt in
    ``.ionmc-cache/reference-runs``): regenerate the records from the signed runs, the committed
    bundles and the sealed code, and require byte equality with the committed directory.  Skipped
    wherever the cache is absent (CI)."""
    if os.environ.get("IONMC_LV_TIER") != "1":
        pytest.skip("LV tier only: set IONMC_LV_TIER=1 (needs the materialized TOPAS runs)")
    runs_file = ROOT / "validation/results/nuclear/v3-009/topas-evidence-runs.txt"
    cache = ROOT / ".ionmc-cache/reference-runs"
    runs = REC.parse_runs(runs_file.read_text())
    assert len(runs) == 52
    missing = [rid for _, _, rid in runs if not (cache / rid / "record.json").is_file()]
    if missing:
        pytest.skip(f"TOPAS run cache incomplete ({len(missing)} of 52 run dirs missing)")
    out = ROOT / REC.OUT_REL
    records = REC.build_records(runs, cache, root=ROOT)
    assert REC.check_records(records, out) == []
    index = json.loads((out / "index.json").read_text())
    assert len(index["runs"]) == 52
    by_sha = {(r["case"], r["part"]): r["code_sha"] for r in index["runs"]}
    assert by_sha.pop((1, 0)) == FIRST_RUN_CODE_SHA
    assert set(by_sha.values()) == {EVIDENCE_CODE_SHA} and len(by_sha) == 51
    pfilt = json.loads((out / "filter-consistency.json").read_text())
    assert pfilt["run_id"] == PFILT_RUN_ID


def test_exactly_cases_1_to_13_and_unique_run_ids_required(tmp_path: Path) -> None:
    runs = make_case(tmp_path)
    fg = FakeGit()
    # default (the real evidence set): case 1 alone is a missing-cases refusal
    with pytest.raises(
        REC.RecordsError, match=r"missing \[2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13\]"
    ):
        REC.build_records(runs, tmp_path, root=ROOT, git=fg.git(), trust=TRUST)
    # an extra case beyond the expected set
    extra = runs + [(14, p, f"REF-extra-{p}") for p in range(4)]
    refuse(extra, tmp_path, r"extra \[14\]")
    # a missing case (expected 1 and 2, only 1 present)
    with pytest.raises(REC.RecordsError, match=r"missing \[2\]"):
        REC.build_records(runs, tmp_path, root=ROOT, git=fg.git(), trust=TRUST, cases=(1, 2))
    # the same run id listed for two (case, part) slots
    dup = [runs[0], (1, 1, runs[0][2]), runs[2], runs[3]]
    refuse(dup, tmp_path, "duplicate run ids")
    # the full set needs 52 unique ids: 13 cases x 4 parts
    full = [(c, p, f"REF-{c}-{p}") for c in range(1, 14) for p in range(4)]
    assert len({r for _c, _p, r in full}) == 52
    full[5] = (full[5][0], full[5][1], full[4][2])
    with pytest.raises(REC.RecordsError, match="duplicate run ids"):
        REC.build_records(full, tmp_path, root=ROOT, git=fg.git(), trust=TRUST)
