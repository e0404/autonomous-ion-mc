"""V3-009 campaign 3: seal note 3, the seal topology and the single-run binding of the TOPAS
records builder (A-13 clarifications 6 (a)(b), 12 (a)(b)) on a synthetic git graph. One test per
refusal. The builder does not resolve review or validation records: that is the manual Status-line
check of clarification 12 (b) (decision D-5); only the id formats are checked here. Not a clinical
claim."""

from __future__ import annotations

import importlib.util
import json
import re
import sys
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pytest

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("_v3009_synth_c3_t", HERE / "_v3_009_synth_c3.py")
assert spec is not None and spec.loader is not None
W = importlib.util.module_from_spec(spec)
sys.modules["_v3009_synth_c3_t"] = W
spec.loader.exec_module(W)
REC, ROOT, TRUST = W.REC, W.ROOT, W.TRUST
LABEL = "TOPAS bundle or run before the seal"
SEAL = REC.parse_seal_note(W.PLAN3, 3)


def sealed_error(fg: Any, match: str, seal: dict[str, Any] | None = None) -> None:
    with pytest.raises(REC.RecordsError, match=match) as ei:
        REC.verify_seal_c3(seal or SEAL, fg.git(), "HEAD")
    assert LABEL in str(ei.value)


def test_accepted_seal_topology_and_names() -> None:
    fg = W.FakeGit3()
    out = REC.verify_seal_c3(SEAL, fg.git(), "HEAD")
    assert (out["U"], out["T"], out["P3"], out["S"]) == (W.U, W.T, W.P3, W.EVID)
    assert out["seal_note_commit"] == W.N and len(out["manifest_sha256"]) == 64
    assert REC.FROZEN_C3_REL.endswith("topas-frozen-bundles-c3.json")
    assert REC.OUT_C3_REL.endswith("v3-009/topas-c3")
    assert REC.C3_SEAL_MANIFEST_REL.endswith("v3-009/c3/seal-manifest.json")
    assert REC.C3_CASES == (22, 23, 24, 25, 26, 27) and REC.C3_THIN == (25, 26, 27)
    assert REC.C3_PARTS == (0, 1, 2, 3)
    gen = REC._modules(ROOT)[3]
    assert set(REC.C3_CASES) == set(gen.C3_CASES) and set(REC.C3_THIN) == set(gen.C3_THIN)


def test_a1_parent_of_u_is_t_not_p3() -> None:
    fg = W.FakeGit3()
    fg.parent_of[W.U] = [W.T]
    sealed_error(fg, "sole parent")


def test_a2_sealing_head_is_p3() -> None:
    sealed_error(W.FakeGit3(), "bind_sha", SEAL | {"sealing_head_sha": W.P3})


def test_a3_evidence_sha_mismatch() -> None:
    sealed_error(W.FakeGit3(), "evidence_sha", SEAL | {"evidence_sha": W.sha("other")})


def test_a4_two_adders_of_the_c3_manifest() -> None:
    fg = W.FakeGit3()
    fg.adds[REC.C3_SEAL_MANIFEST_REL] = [W.U, W.R]
    sealed_error(fg, "unique adder")


def test_a4b_u_is_not_the_adder() -> None:
    fg = W.FakeGit3()
    fg.adds[REC.C3_SEAL_MANIFEST_REL] = [W.R]
    sealed_error(fg, "unique adder")


def _note_plan(note: dict[str, Any] | None, *, extra_note: bool = False) -> str:
    plan = W.PLAN_OLD
    if note is not None:
        plan += "campaign 3\n```json\n" + json.dumps(note) + "\n```\n"
    return plan


@pytest.mark.parametrize(
    "mutate",
    [
        lambda n: n.pop("campaign"),  # campaign missing: a campaign-1 note shape
        lambda n: n.update(campaign=2),
        lambda n: n.update(campaign=4),
        lambda n: n.update(campaign=True),
        lambda n: n.pop("validation_id"),  # a campaign-2 key missing
        lambda n: n.update(extra="x"),
    ],
)
def test_a6_note_shape_refused(mutate: Callable[[dict[str, Any]], Any]) -> None:
    note = dict(W.NOTE3)
    mutate(note)
    with pytest.raises(REC.RecordsError):
        REC.parse_seal_note(_note_plan(note), 3)


def test_a6_missing_and_duplicate_note3_refused() -> None:
    with pytest.raises(REC.RecordsError, match="exactly one seal note"):
        REC.parse_seal_note(_note_plan(None), 3)
    with pytest.raises(REC.RecordsError, match="exactly one seal note"):
        REC.parse_seal_note(W.PLAN3 + "```json\n" + json.dumps(W.NOTE3) + "\n```\n", 3)


def test_b1_u_not_an_ancestor_of_the_review_head() -> None:
    fg = W.FakeGit3()
    other = W.sha("detached-review")
    fg.parent_of[other] = [W.P3]
    sealed_error(fg, "ancestor of seal_review_head", SEAL | {"seal_review_head": other})


def test_b2_review_and_validation_id_formats_only() -> None:
    # the builder does not resolve records (manual Status-line check, D-5); only formats
    assert SEAL["seal_review_id"].startswith("REVIEW-") and SEAL["validation_id"].startswith("VAL-")
    for k, bad in (
        ("seal_review_id", "REVIEW-1"),
        ("validation_id", "VAL-1"),
        ("seal_review_head", "fdd94b95"),
        ("sealing_head_sha", ""),
    ):
        sealed_error(W.FakeGit3(), k, SEAL | {k: bad})
    REC.verify_seal_c3(SEAL | {"seal_review_id": "REVIEW-" + "0" * 32}, W.FakeGit3().git())


def test_b3_bundle_added_before_the_seal_note_commit() -> None:
    fg = W.FakeGit3()
    fg.adds[REC.FROZEN_C3_REL] = [W.R]
    sealed_error(fg, "descend from the seal note")
    fg = W.FakeGit3()
    fg.adds[W.bundle_paths()[0]] = [W.N]  # the note commit itself is not a descendant
    sealed_error(fg, "descend from the seal note")


def test_b3_bundle_without_an_adder_and_no_unique_note_commit() -> None:
    fg = W.FakeGit3()
    fg.adds[W.bundle_paths()[1]] = []
    sealed_error(fg, "no adding commit")
    fg = W.FakeGit3()
    fg.touches[W.R] = {REC.PLAN_REL}
    fg.plan_at[W.R] = W.PLAN3.encode()  # the note is introduced at R; N no longer introduces it
    assert REC.verify_seal_c3(SEAL, fg.git())["seal_note_commit"] == W.R
    fg = W.FakeGit3()
    fg.plan_at[W.N] = W.PLAN_OLD.encode()  # no commit introduces the note
    with pytest.raises(REC.RecordsError, match="exactly one seal-note commit"):
        REC.verify_seal_c3(SEAL, fg.git())


def test_c5_commit_reachable_from_u_touches_a_c3_bundle_or_manifest() -> None:
    for path in (f"{REC.BUNDLES_REL}/v3009c3-22-p0/case.json", REC.FROZEN_C3_REL):
        fg = W.FakeGit3()
        fg.touches[W.T] = {path}
        sealed_error(fg, "touches a c3 bundle")
    fg = W.FakeGit3()
    fg.touches[W.B] = {f"{REC.BUNDLES_REL}/v3009c3-22-p0/case.json"}  # after U: fine
    REC.verify_seal_c3(SEAL, fg.git())


def test_git_lookups_required_for_campaign_3() -> None:
    fg = W.FakeGit3()
    g = REC.Git(fg.blob, fg.blob_id, fg.rev_parse, fg.is_ancestor)  # the old 4-field construction
    sealed_error_git = pytest.raises(REC.RecordsError, match="required")
    with sealed_error_git as ei:
        REC.verify_seal_c3(SEAL, g)
    assert LABEL in str(ei.value)


# ------------------------------------------------------------------------------- single run
def bind(
    tmp_path: Path,
    fg: Any | None = None,
    *,
    case: int = 22,
    part: int = 0,
    code: str = W.CODE,
    req_edit: Callable[[dict[str, Any]], None] | None = None,
    seal: dict[str, Any] | None = None,
    manifest_edit: Callable[[dict[str, Any]], None] | None = None,
    **kw: Any,
) -> dict[str, Any]:
    fg = fg or W.FakeGit3()
    rid = W.S.make_run(
        tmp_path, case, part, code=code, prefix="v3009c3", req_edit=req_edit,
        thin=case in REC.C3_THIN, **kw,
    )  # fmt: skip
    manifest = json.loads(W.FROZEN_C3)
    if manifest_edit:
        manifest_edit(manifest)
    return REC.bind_run(
        tmp_path / rid, rid, case, part, manifest=manifest, seal=seal or SEAL, git=fg.git(),
        trust=TRUST, root=ROOT, campaign=3,
    )  # fmt: skip


def refused(tmp_path: Path, match: str, **kw: Any) -> None:
    with pytest.raises(REC.RecordsError, match=match) as ei:
        bind(tmp_path, **kw)
    assert LABEL in str(ei.value)


def test_accepted_single_run(tmp_path: Path) -> None:
    out = bind(tmp_path)
    assert out["bundle"] == "v3009c3-22-p0" and out["case"] == 22 and out["part"] == 0
    thin = bind(tmp_path, case=25, part=3)
    assert thin["bundle"] == "v3009c3-25-p3"


def test_c1_code_sha_not_an_ancestor_of_head(tmp_path: Path) -> None:
    fg = W.FakeGit3()
    z = W.sha("orphan")
    fg.parent_of[z] = [W.R]
    refused(tmp_path, "not an ancestor", fg=fg, code=z)


def test_c2_code_sha_is_u(tmp_path: Path) -> None:
    refused(tmp_path, "seal commit U itself", code=W.U)


def test_c3_code_sha_does_not_descend_from_the_review_head(tmp_path: Path) -> None:
    fg = W.FakeGit3()
    x = W.sha("branch-off-u")
    fg.parent_of[x] = [W.U]
    fg.parent_of[W.HEAD] = [W.CODE, x]
    refused(tmp_path, "seal review head", fg=fg, code=x)


def test_c4_seal_manifest_blob_differs_at_code_sha(tmp_path: Path) -> None:
    fg = W.FakeGit3()
    fg.over[(W.CODE, REC.C3_SEAL_MANIFEST_REL)] = W.SEAL_MANIFEST3 + b" "
    refused(tmp_path, "changed between the seal commit", fg=fg)


def test_c6_request_input_hash_differs_from_the_frozen_manifest(tmp_path: Path) -> None:
    def edit(req: dict[str, Any]) -> None:
        req["input_files"]["input.txt"]["sha256"] = "0" * 64

    refused(tmp_path, "request input input.txt", req_edit=edit)


def test_c7_binding_failures(tmp_path: Path) -> None:
    def setk(k: str, v: Any) -> Callable[[dict[str, Any]], None]:
        return lambda req: req.__setitem__(k, v)

    refused(tmp_path / "dirty", "request code_sha/dirty", req_edit=setk("dirty", True))
    refused(
        tmp_path / "case", "request case != case.json", req_edit=lambda r: r["case"].update(x=1)
    )
    # the seed binding: the bundle of part 1 carries the part-1 seed; asking for part 2 differs
    rid = W.S.make_run(tmp_path / "seed", 22, 1, code=W.CODE, prefix="v3009c3")
    with pytest.raises(REC.RecordsError, match="bundle seed|work/") as ei:
        REC.bind_run(
            tmp_path / "seed" / rid, rid, 22, 2, manifest=json.loads(W.FROZEN_C3), seal=SEAL,
            git=W.FakeGit3().git(), trust=TRUST, root=ROOT, campaign=3,
        )  # fmt: skip
    assert LABEL in str(ei.value)
    # histories: the log must report the bundle's histories
    refused(tmp_path / "hist", "histories reported", stdout=W.S.stdout_text(7))


@pytest.mark.parametrize(
    ("edit", "match"),
    [
        (lambda r: r.update(engine="ionmc"), "engine/task"),
        (lambda r: r.update(task_id="v3-008"), "engine/task"),
        (lambda r: r.update(exit_code=1), "did not succeed"),
        (lambda r: r.update(timed_out=True), "timeout"),
    ],
)
def test_c7_record_fields(
    tmp_path: Path, edit: Callable[[dict[str, Any]], None], match: str
) -> None:
    # re-sign a tampered record: edit the signed record, then sign it again with the test key
    rid = W.S.make_run(tmp_path, 22, 0, code=W.CODE, prefix="v3009c3", sign=False)
    d = tmp_path / rid
    rec = json.loads((d / "record.json").read_text())
    edit(rec)
    signed = W.S.attest.sign_record(rec, W.S.KEY, "reference-runner")
    (d / "record.json").write_text(json.dumps(signed))
    with pytest.raises(REC.RecordsError, match=match) as ei:
        REC.bind_run(
            d, rid, 22, 0, manifest=json.loads(W.FROZEN_C3), seal=SEAL, git=W.FakeGit3().git(),
            trust=TRUST, root=ROOT, campaign=3,
        )  # fmt: skip
    assert LABEL in str(ei.value)


def test_c7_unsigned_and_wrong_case_refused(tmp_path: Path) -> None:
    refused(tmp_path / "u", "not verified", sign=False)
    rid = W.S.make_run(tmp_path / "c", 22, 0, code=W.CODE, prefix="v3009c3")
    with pytest.raises(REC.RecordsError, match="work/|bundle|case") as ei:
        REC.bind_run(
            tmp_path / "c" / rid, rid, 23, 0, manifest=json.loads(W.FROZEN_C3), seal=SEAL,
            git=W.FakeGit3().git(), trust=TRUST, root=ROOT, campaign=3,
        )  # fmt: skip
    assert LABEL in str(ei.value)


def test_note_bind_sha_must_match_the_manifest_at_u(tmp_path: Path) -> None:
    fg = W.FakeGit3()
    fg.seal_manifest = json.dumps(
        {"seal_sha": W.P3, "bind_sha": W.P3, "evidence_sha": W.EVID}
    ).encode()
    refused(tmp_path, "bind_sha != note", fg=fg)


def test_campaign3_builder_not_in_this_unit() -> None:
    with pytest.raises(REC.RecordsError, match=LABEL):
        REC.build_records([], Path("."), campaign=3)


def test_real_seal_note_3_parses_and_has_expected_formats() -> None:
    plan = (ROOT / REC.PLAN_REL).read_text()
    note = REC.parse_seal_note(plan, 3)
    assert note["campaign"] == 3 and re.fullmatch(r"REVIEW-[0-9a-f]{32}", note["seal_review_id"])
    assert re.fullmatch(r"VAL-\d{8}-\d{6}-[0-9A-F]{6}", note["validation_id"])
    keys = ("evidence_sha", "sealing_head_sha", "seal_manifest_commit", "seal_review_head")
    assert all(re.fullmatch(r"[0-9a-f]{40}", note[k]) for k in keys)
