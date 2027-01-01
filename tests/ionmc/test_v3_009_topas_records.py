"""V3-009 S8a: the TOPAS records aggregator on synthetic runs (signed records, bindings,
determinism).

Synthetic fixture in ``tmp_path``: runs signed by a throwaway key, outputs from the synthetic
TOPAS writers of ``test_v3_009_topas_io.py``, the real committed bundles and frozen manifest (read
only) and an injected fake git. Not a clinical claim."""

from __future__ import annotations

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


S = _mod("_v3009_synth_for_records", HERE / "_v3_009_synth.py")  # shared synthetic signed cache
REC, TIO = S.REC, S.TIO
CODE, SEAL_COMMIT, SEALING_HEAD, KEY, TRUST = S.CODE, S.SEAL_COMMIT, S.SEALING_HEAD, S.KEY, S.TRUST
PLAN, SEAL_MANIFEST, FROZEN, FROZEN_C2 = S.PLAN, S.SEAL_MANIFEST, S.FROZEN, S.FROZEN_C2
SEAL2_COMMIT, SEALING_HEAD2, NOTE2, PLAN2 = S.SEAL2_COMMIT, S.SEALING_HEAD2, S.NOTE2, S.PLAN2
SEAL_MANIFEST2, TRUST_FILE = S.SEAL_MANIFEST2, S.TRUST_FILE
FakeGit, HAD012, stdout_text, make_run, make_case = (
    S.FakeGit,
    S.HAD012,
    S.stdout_text,
    S.make_run,
    S.make_case,
)
c2_runs = S.c2_runs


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
    with pytest.raises(REC.RecordsError, match="campaign must be 1, 2 or 3"):
        REC.parse_seal_note(plan(base, note2 | {"campaign": 4}))
    # A-13 clarification 12 (b): a campaign-3 note (campaign-2 keys) parses for campaign 3 and
    # leaves the campaign-1 and campaign-2 notes untouched.
    note3 = note2 | {"campaign": 3, "seal_manifest_commit": "c" * 40}
    three = plan(base, note2) + plan(note3)
    assert REC.parse_seal_note(three)["seal_manifest_commit"] == base["seal_manifest_commit"]
    assert REC.parse_seal_note(three, campaign=2) == got2
    got3 = REC.parse_seal_note(three, campaign=3)
    assert got3["campaign"] == 3 and got3["seal_manifest_commit"] == "c" * 40
    with pytest.raises(REC.RecordsError, match="exactly the keys"):
        REC.parse_seal_note(plan(note3 | {"extra": "x"}), campaign=3)
    with pytest.raises(REC.RecordsError, match="expected exactly one seal note for campaign 3"):
        REC.parse_seal_note(plan(base, note2), campaign=3)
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


def test_pfilt_filt_file_replaced_after_binding_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    rid = make_run(tmp_path, 4, 12, z_p=6)
    work = tmp_path / rid / "work"
    TIO._write_filt(work, 6, 200, n=1000)
    inv = common.inventory(work, allow_internal_links=True)
    _resign(tmp_path, rid, output_files_sha256=common.digest(inv), output_count=len(inv))
    (tmp_path / rid / "transfer-manifest.json").write_text(
        json.dumps({"files": {f"work/{k}": v for k, v in inv.items()}})
    )
    bind = REC.bind_run

    def bind_then_replace(*args: Any, **kwargs: Any) -> Any:
        b = bind(*args, **kwargs)  # record and inventory verified here
        p = work / "flu_ancestor.csv"
        p.write_text(p.read_text() + "# replaced\n")  # before the scorer files are read
        return b

    monkeypatch.setattr(REC, "bind_run", bind_then_replace)
    with pytest.raises(REC.RecordsError, match="flu_ancestor.csv differs from the signed work"):
        REC.pfilt_record(rid, tmp_path, root=ROOT, git=FakeGit().git(), trust=TRUST)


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


# ----------------------------------------------------------------------------- campaign 2
def build_c2(
    runs: list[tuple[int, int, str]], cache: Path, fg: FakeGit | None = None
) -> dict[str, str]:
    fg = fg or FakeGit(c2=True)
    return REC.build_records_c2(
        runs, cache, root=ROOT, git=fg.git(), trust=TRUST, cases=(19,), report_only=(11,)
    )


def test_campaign2_binds_to_note2_and_u_manifest(tmp_path: Path) -> None:
    runs = c2_runs(tmp_path)
    r = build_c2(runs, tmp_path)
    idx = json.loads(r["index.json"])
    assert idx["schema"] == REC.INDEX_SCHEMA_C2 and idx["campaign"] == 2
    assert idx["seal"] == {k: NOTE2[k] for k in (*REC.SEAL_KEYS, "campaign")}  # note 2, not note 1
    assert idx["seal"]["seal_manifest_commit"] == SEAL2_COMMIT
    assert idx["frozen_bundle_set_digest"] == json.loads(FROZEN_C2)["bundle_set_digest"]
    assert [x["role"] for x in idx["runs"]].count("evidence") == 4
    assert [x["role"] for x in idx["runs"]].count("report-only") == 4
    assert [x["role"] for x in idx["runs"]].count("pa-smoke") == 1
    assert json.loads(r[f"runs/{runs[0][2]}.json"])["bundle"] == "v3009c2-19-p0"
    # via the dispatching entry point: the narrowed fixture is not the real set
    with pytest.raises(REC.RecordsError, match="must be exactly"):
        REC.build_records(
            runs, tmp_path, root=ROOT, git=FakeGit(c2=True).git(), trust=TRUST, campaign=2
        )
    # U is not an ancestor of code_sha
    fg = FakeGit(c2=True)
    fg.seals = {SEAL_COMMIT}
    with pytest.raises(REC.RecordsError, match="does not descend from the seal commit"):
        build_c2(runs, tmp_path, fg)
    # the seal-manifest blob at code_sha differs from the blob at U
    fg = FakeGit(c2=True)
    fg.over[(CODE, REC.SEAL_MANIFEST_REL)] = b'{"seal_sha": "other"}'
    with pytest.raises(REC.RecordsError, match="changed between the seal commit and code_sha"):
        build_c2(runs, tmp_path, fg)
    # that manifest's seal_sha is not the note's sealing head
    fg = FakeGit(c2=True)
    wrong = json.dumps({"seal_sha": SEALING_HEAD}).encode()  # the campaign-1 sealing head
    fg.over[(SEAL2_COMMIT, REC.SEAL_MANIFEST_REL)] = wrong
    fg.over[(CODE, REC.SEAL_MANIFEST_REL)] = wrong
    with pytest.raises(REC.RecordsError, match="seal_sha != note"):
        build_c2(runs, tmp_path, fg)
    # the c2 frozen manifest changed since code_sha
    fg = FakeGit(c2=True)
    fg.over[(CODE, REC.FROZEN_C2_REL)] = FROZEN_C2 + b" "
    with pytest.raises(
        REC.RecordsError, match="topas-frozen-bundles-c2.json changed since code_sha"
    ):
        build_c2(runs, tmp_path, fg)
    # a campaign-1 bundle is not a campaign-2 bundle (the c2 manifest has no v3009-* entries)
    assert all(n.startswith("v3009c2-") for n in json.loads(FROZEN_C2)["bundles"])
    # no c2 note in the plan: refused (note 2 is required)
    fg = FakeGit()
    with pytest.raises(REC.RecordsError, match="exactly one seal note for campaign 2"):
        build_c2(runs, tmp_path, fg)


def test_c2_records_content_and_pa_smoke(tmp_path: Path) -> None:
    runs = c2_runs(tmp_path)
    r = build_c2(runs, tmp_path)
    assert sorted(r) == sorted(
        ["index.json", "summary.json", "case-19.json", "report-only/case-11.json", "pa-smoke.json"]
        + [f"runs/{rid}.json" for _, _, rid in runs]
    )
    c19 = json.loads(r["case-19.json"])
    assert "report_only" not in c19 and c19["n_total"] == 20000 and c19["thin"] is True
    for key in (
        "thin_partial_pa",
        "thin_partial_pv",
        "pa_equals_thin_max_rel",
        "pv_removed_fraction",
    ):
        assert key in c19["point"] and key in c19["se_part_to_part"]
    assert c19["point"]["pv_removed_fraction"]["z1"] == pytest.approx(0.4)
    assert c19["point"]["pa_equals_thin_max_rel"] == 0.0
    ro = json.loads(r["report-only/case-11.json"])
    assert ro["report_only"] is True and len(ro["run_ids"]) == 4 and ro["case"] == 11
    assert ro["run_ids"] == [rid for c, p, rid in runs if c == 11 and 4 <= p <= 7]
    sm = json.loads(r["pa-smoke.json"])
    assert sm["schema"] == REC.PA_SMOKE_SCHEMA and sm["histories"] == 1000
    assert sm["bitwise_equal"] is True and sm["bundle"] == "v3009c2-11-p13"
    assert sm["scorers"]["z1"] == {
        "data_rows_identical": True, "values_identical": True, "bitwise_equal": True,
        "n_bins_differing": 0,
    }  # fmt: skip
    summ = json.loads(r["summary.json"])
    assert list(summ["cases"]) == ["19"] and list(summ["report_only"]) == ["11"]
    assert sm["campaign"] == 2 and sm["seal"] == c19["seal"] and sm["verdict"].startswith("PASS")
    assert build_c2(runs, tmp_path) == r  # deterministic


def test_c2_exactly_cases_16_to_21_plus_report_only_and_smoke(tmp_path: Path) -> None:
    runs = c2_runs(tmp_path)
    fg = FakeGit(c2=True)
    assert REC.C2_BLIND_CASES == (16, 17, 18, 19, 20, 21)
    assert REC.C2_REPORT_ONLY_CASES == (11, 12, 13) and REC.C2_REPORT_ONLY_PARTS == (4, 5, 6, 7)
    assert REC.C2_SMOKE == (11, 13) and REC.C2_SMOKE_HISTORIES == 1000
    # the smoke missing
    with pytest.raises(REC.RecordsError, match=r"missing \[\(11, 13\)\]"):
        build_c2(runs[:-1], tmp_path, fg)
    # a report-only part missing, a blind part missing
    with pytest.raises(REC.RecordsError, match=r"missing \[\(11, 7\)\]"):
        build_c2([r for r in runs if (r[0], r[1]) != (11, 7)], tmp_path, fg)
    with pytest.raises(REC.RecordsError, match=r"missing \[\(19, 3\)\]"):
        build_c2([r for r in runs if (r[0], r[1]) != (19, 3)], tmp_path, fg)
    # an extra campaign-1 evidence part, an extra part of a blind case
    with pytest.raises(REC.RecordsError, match=r"extra \[\(1, 0\)\]"):
        build_c2([*runs, (1, 0, "REF-extra")], tmp_path, fg)
    with pytest.raises(REC.RecordsError, match=r"extra \[\(19, 4\)\]"):
        build_c2([*runs, (19, 4, "REF-extra")], tmp_path, fg)
    # duplicates
    with pytest.raises(REC.RecordsError, match="duplicate run ids"):
        build_c2([*runs[:-1], (11, 13, runs[0][2])], tmp_path, fg)
    with pytest.raises(REC.RecordsError, match="duplicate run for a"):
        build_c2([*runs, (19, 0, "REF-other")], tmp_path, fg)
    # the real set is 37 runs: 24 + 12 + 1
    assert len(REC.C2_BLIND_CASES) * 4 + len(REC.C2_REPORT_ONLY_CASES) * 4 + 1 == 37


def test_c1_records_byte_identical_with_campaign_flag_default(tmp_path: Path) -> None:
    runs = make_case(tmp_path)
    default = build(runs, tmp_path)
    explicit = REC.build_records(
        runs, tmp_path, root=ROOT, git=FakeGit().git(), trust=TRUST, cases=(1,), campaign=1
    )
    assert default == explicit
    idx = json.loads(default["index.json"])
    assert idx["schema"] == REC.INDEX_SCHEMA and "campaign" not in idx
    assert idx["seal"]["seal_manifest_commit"] == SEAL_COMMIT
    assert sorted(default) == sorted(
        ["index.json", "summary.json", "case-1.json"] + [f"runs/{rid}.json" for _, _, rid in runs]
    )
    assert REC.OUT_REL.endswith("v3-009/topas") and REC.OUT_C2_REL.endswith("v3-009/topas-c2")


def test_c2_build_prints_no_point_values(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    cache = tmp_path / "cache"
    runs = c2_runs(cache)
    fg = FakeGit(c2=True)
    monkeypatch.setattr(REC, "default_git", lambda *a, **k: fg.git())
    monkeypatch.setattr(REC, "pinned_trust", lambda git: TRUST)
    monkeypatch.setattr(REC, "C2_BLIND_CASES", (19,))
    monkeypatch.setattr(REC, "C2_REPORT_ONLY_CASES", (11,))
    runs_file = tmp_path / "runs.txt"
    runs_file.write_text("".join(f"{c} {p} {rid}  # note\n" for c, p, rid in runs))
    out = tmp_path / "out"
    base = ["--campaign", "2", "--runs", str(runs_file), "--cache", str(cache), "--out", str(out)]
    smoke_rid = next(rid for c, p, rid in runs if (c, p) == (11, 13))
    assert (
        REC.main(
            [
                "smoke",
                "--campaign",
                "2",
                "--run",
                smoke_rid,
                "--cache",
                str(cache),
                "--out",
                str(out),
            ]
        )
        == 0
    )
    capsys.readouterr()
    assert REC.main(["build", *base]) == 0
    printed = capsys.readouterr()
    assert printed.out.strip() == f"wrote 14 records under {out}" and printed.err == ""
    case19 = json.loads((out / "case-19.json").read_text())
    point = case19["point"]["thin_partial"]["z1"]
    assert repr(point) not in printed.out and f"{point:.6g}"[:6] not in printed.out
    assert REC.main(["check", *base]) == 0
    printed = capsys.readouterr()
    assert printed.out.strip() == "records match a fresh regeneration"
    (out / "case-19.json").write_text("{}\n")
    assert REC.main(["check", *base]) == 1
    printed = capsys.readouterr()
    assert printed.out.splitlines() == ["differs: case-19.json", "RECORDS DIFFER"]


def test_build_c2_refuses_unequal_smoke(tmp_path: Path) -> None:
    runs = c2_runs(tmp_path, pa=1.0001)
    with pytest.raises(
        REC.RecordsError, match=r"PA smoke not bitwise equal: STOP \(A-7\(iv\) item 6\)"
    ):
        build_c2(runs, tmp_path)


def test_c2_case_records_carry_campaign_and_seal(tmp_path: Path) -> None:
    r = build_c2(c2_runs(tmp_path), tmp_path)
    seal = json.loads(r["index.json"])["seal"]
    for rel in ("case-19.json", "report-only/case-11.json"):
        rec = json.loads(r[rel])
        assert rec["campaign"] == 2 and rec["seal"] == seal
    assert seal["seal_manifest_commit"]


def _replace_after_bind(monkeypatch: pytest.MonkeyPatch, rid: str) -> None:
    """Rewrite ``work/flu_z1.csv`` of run ``rid`` once its record and inventory are verified."""
    bind = REC.bind_run

    def bind_then_replace(run_dir: Path, run_id: str, *args: Any, **kwargs: Any) -> Any:
        b = bind(run_dir, run_id, *args, **kwargs)
        if run_id == rid:
            p = Path(run_dir) / "work" / "flu_z1.csv"
            p.write_bytes(p.read_bytes() + b"\n")
        return b

    monkeypatch.setattr(REC, "bind_run", bind_then_replace)


def test_c1_scorer_file_replaced_after_binding_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    runs = make_case(tmp_path)
    _replace_after_bind(monkeypatch, runs[1][2])
    refuse(runs, tmp_path, "flu_z1.csv differs from the signed work inventory")


@pytest.mark.parametrize("index", [0, 4, 8], ids=["blind", "report-only", "pa-smoke"])
def test_c2_scorer_file_replaced_after_binding_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, index: int
) -> None:
    runs = c2_runs(tmp_path)
    _replace_after_bind(monkeypatch, runs[index][2])
    with pytest.raises(REC.RecordsError, match="flu_z1.csv differs from the signed work inventory"):
        build_c2(runs, tmp_path)


def _smoke_env(monkeypatch: pytest.MonkeyPatch) -> None:
    fg = FakeGit(c2=True)
    monkeypatch.setattr(REC, "default_git", lambda *a, **k: fg.git())
    monkeypatch.setattr(REC, "pinned_trust", lambda git: TRUST)


def test_smoke_command_writes_record_and_exit_code(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    _smoke_env(monkeypatch)
    for name, pa, code, equal in (("eq", 1.0, 0, True), ("ne", 1.0001, 2, False)):
        cache, out = tmp_path / f"cache-{name}", tmp_path / f"out-{name}"
        rid = make_run(cache, 11, 13, thin=True, c2=True, pa=pa)
        rc = REC.main(
            ["smoke", "--campaign", "2", "--run", rid, "--cache", str(cache), "--out", str(out)]
        )
        assert rc == code
        rec = json.loads((out / "pa-smoke.json").read_text())  # written in every case
        assert rec["bitwise_equal"] is equal and rec["run_id"] == rid
        assert rec["campaign"] == 2 and rec["case"] == 11 and rec["part"] == 13
        assert rec["seal"]["seal_manifest_commit"] and rec["configuration_id"]
        assert rec["frozen_bundle_set_digest"]
        assert rec["verdict"] == (
            "PASS (FluPAZ == FluZ bitwise)" if equal else "STOP (A-7(iv) item 6): FluPAZ != FluZ"
        )
        if not equal:
            assert rec["scorers"]["z1"]["n_bins_differing"] > 0
        printed = capsys.readouterr()
        assert rec["verdict"] in printed.out and "0.0001" not in printed.out
    # --campaign 2 and --run are required
    assert REC.main(["smoke", "--run", rid, "--out", str(out)]) == 2


def test_build_c2_refuses_without_passed_smoke_gate(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _smoke_env(monkeypatch)
    monkeypatch.setattr(REC, "C2_BLIND_CASES", (19,))
    monkeypatch.setattr(REC, "C2_REPORT_ONLY_CASES", (11,))
    cache, out = tmp_path / "cache", tmp_path / "out"
    runs = c2_runs(cache)
    runs_file = tmp_path / "runs.txt"
    runs_file.write_text("".join(f"{c} {p} {rid}\n" for c, p, rid in runs))
    base = [
        "build",
        "--campaign",
        "2",
        "--runs",
        str(runs_file),
        "--cache",
        str(cache),
        "--out",
        str(out),
    ]
    smoke_rid = next(rid for c, p, rid in runs if (c, p) == (11, 13))
    out.mkdir()
    assert REC.main(base) == 2 and not (out / "case-19.json").exists()  # no pa-smoke.json
    gate = out / "pa-smoke.json"
    for rec in (
        {"bitwise_equal": False, "run_id": smoke_rid},
        {"bitwise_equal": True, "run_id": "REF-other"},
    ):
        gate.write_text(json.dumps(rec))
        assert REC.main(base) == 2 and not (out / "case-19.json").exists()
    with pytest.raises(REC.RecordsError, match="PA smoke gate not passed before the blind runs"):
        REC._require_passed_smoke(out, runs)
    assert (
        REC.main(
            [
                "smoke",
                "--campaign",
                "2",
                "--run",
                smoke_rid,
                "--cache",
                str(cache),
                "--out",
                str(out),
            ]
        )
        == 0
    )
    assert REC.main(base) == 0 and (out / "case-19.json").exists()
