# ruff: noqa: E501
"""V3-009 A-15 (7): disposition writer, H1 caveat pin, search-record pin (synthetic tests; the plan
text and the committed A-14 records are read, never modified).  Not a clinical claim."""

from __future__ import annotations

import importlib.util
import json
import re
import shutil
import subprocess
import sys
from datetime import UTC, datetime, timedelta
from pathlib import Path
from typing import Any

import pytest

NUC = Path(__file__).resolve().parents[2] / "validation" / "scripts" / "nuclear"


def _load(name: str) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, NUC / f"{name}.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


M = _load("v3009_b2_a15")
C3 = M.C3
ROOT = M.ROOT
RAW_PLAN = (ROOT / M.PLAN_REL).read_text(encoding="utf-8")


def plan_without_hold(text: str) -> str:
    """The real plan with its committed A-13 item (13) hold-marker lines removed (exactly the lines
    ``C3._hold_lines`` matches); fixtures add their own synthetic marker."""
    return "".join(
        ln
        for ln in text.splitlines(keepends=True)
        if not (ln.startswith("- 2026-12-") and C3.HOLD_LITERAL in ln and C3.HOLD_IR in ln)
    )


REAL_PLAN = plan_without_hold(RAW_PLAN)
REVIEW = "REVIEW-" + "ab" * 16
STATUS_LINE = f"- 2026-12-22 (A-15 condition (ii): Codex {REVIEW}; B2 reviewer; H1-12C FIRED and uncorrected). Not a clinical claim."
SECTION = C3.plan_section_bytes(REAL_PLAN, M.A15_HEADING)
assert SECTION is not None


def plan_with(status: str | None = STATUS_LINE, text: str = REAL_PLAN) -> str:
    return text if status is None else text.rstrip("\n") + "\n" + status + "\n"


@pytest.fixture
def env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    rec = tmp_path / "records"
    rec.mkdir()
    for n in M.A14_RECORD_SHA256:
        shutil.copy(M.RECORDS_DIR / n, rec / n)
    plan = tmp_path / "plan.md"
    plan.write_text(plan_with(), encoding="utf-8")
    hold = tmp_path / "hold" / "hold-disposition.json"
    return {"rec": rec, "plan": plan, "hold": hold, "tmp": tmp_path, "mp": monkeypatch}


def run(env: dict[str, Any], review: str = REVIEW) -> dict[str, Any]:
    return M.disposition(review, env["plan"], env["rec"], env["hold"], allow_dirty=True)


def refused(env: dict[str, Any], review: str = REVIEW) -> None:
    with pytest.raises(SystemExit) as e:
        run(env, review)
    assert e.value.code == 2
    assert not env["hold"].exists()


def marker_plan(blob: bytes, plan_text: str) -> str:
    dsha = M.sha256_bytes(blob)
    ln = (f"- 2026-12-23 (A-13 item (13) hold cleared; {C3.HOLD_IR} answered by the operator; no model change; "
          f"H1-12C FIRED and uncorrected (A-15; 12C only; 4He and 16O NOT_EVALUABLE); response sha256 "
          f"{M.RESPONSE_SHA256}; disposition sha256 {dsha}). Not a clinical claim.")  # fmt: skip
    return plan_text.rstrip("\n") + "\n" + ln + "\n"


def test_success_record_validates_and_hold_clears_after_marker(env: dict[str, Any]) -> None:
    rec = run(env)
    blob = env["hold"].read_bytes()
    loaded = C3.hold_disposition_load(blob)
    assert loaded == rec and set(rec) == set(C3._HOLD_DISP_KEYS)
    assert rec["disposition"] == "no_model_change" and rec["amendment_heading"] == M.A15_HEADING
    assert rec["amendment_text_sha256"] == M.sha256_bytes(SECTION) and rec["review_id"] == REVIEW
    assert rec["response_sha256"] == M.RESPONSE_SHA256 and rec["request_id"] == C3.HOLD_IR
    files = {C3.HOLD_REQUEST_REL: (ROOT / C3.HOLD_REQUEST_REL).read_bytes(),
             C3.HOLD_RESPONSE_REL: (ROOT / C3.HOLD_RESPONSE_REL).read_bytes(),
             C3.HOLD_DISPOSITION_REL: blob}  # fmt: skip
    now = datetime.now(UTC) + timedelta(days=1)
    plan_text = env["plan"].read_text(encoding="utf-8")
    why, _ = C3.hold_evaluate(plan_text, now, blob=files.get)
    assert why is not None  # no marker line yet: the hold stays open
    why, info = C3.hold_evaluate(marker_plan(blob, plan_text), now, blob=files.get)
    assert why is None and info["hold_outcome"] == "answered"
    assert info["hold_amendment_heading"] == M.A15_HEADING


def test_real_plan_hold_marker_is_bound_to_the_committed_disposition() -> None:
    lines = C3._hold_lines(RAW_PLAN)
    assert len(lines) == 1 and C3._hold_lines(REAL_PLAN) == []
    (ln,) = lines
    assert "H1-12C" in ln and "uncorrected" in ln
    disp = (ROOT / C3.HOLD_DISPOSITION_REL).read_bytes()
    dsha = M.sha256_bytes(disp)
    assert dsha in ln and M.RESPONSE_SHA256 in ln

    def head_blob(rel: str) -> bytes | None:
        r = subprocess.run(
            ["git", "show", f"HEAD:{rel}"], cwd=ROOT, capture_output=True, check=False
        )
        return r.stdout if r.returncode == 0 else None

    assert head_blob(C3.HOLD_DISPOSITION_REL) == disp
    why, info = C3.hold_evaluate(RAW_PLAN, datetime.now(UTC) + timedelta(days=1), blob=head_blob)
    assert why is None and info["hold_outcome"] == "answered"
    assert info["hold_disposition_sha256"] == dsha


def test_disposition_written_once(env: dict[str, Any]) -> None:
    run(env)
    with pytest.raises(SystemExit) as e:
        run(env)
    assert e.value.code == 2


def test_wrong_row(env: dict[str, Any]) -> None:
    p = env["rec"] / "triggers-a14.json"
    t = json.loads(p.read_text())
    t["nodes_d1"] = [dict(n, deviates=False) for n in t["nodes_d1"]]
    p.write_text(json.dumps(t))
    env["mp"].setitem(M.A14_RECORD_SHA256, "triggers-a14.json", M.sha256_bytes(p.read_bytes()))
    plan = plan_with(
        text=REAL_PLAN.replace(
            "e404d02d26cbe08edb79233c1f51ddce3d915d855a22aabff59ca2cb585793d2",
            M.A14_RECORD_SHA256["triggers-a14.json"],
        )
    )
    env["plan"].write_text(plan, encoding="utf-8")
    refused(env)


def test_altered_record(env: dict[str, Any]) -> None:
    p = env["rec"] / "d1-a14.json"
    p.write_bytes(p.read_bytes() + b" ")
    refused(env)


def test_plan_status_entry_must_carry_hashes(env: dict[str, Any]) -> None:
    h = M.A14_RECORD_SHA256["d2-a14.json"]
    env["plan"].write_text(plan_with(text=REAL_PLAN.replace(h, "0" * 64)), encoding="utf-8")
    refused(env)


@pytest.mark.parametrize("what", ["absent", "duplicated", "search_hash", "no_status", "dup_status",
                                  "other_review", "bad_review", "template_h1", "template_unc", "response",
                                  "hold_exists", "dirty"])  # fmt: skip
def test_refusals(env: dict[str, Any], what: str) -> None:
    review = "REVIEW-xyz" if what == "bad_review" else REVIEW
    if what == "absent":
        env["plan"].write_text(
            plan_with(text=REAL_PLAN.replace(M.A15_HEADING, M.A15_HEADING + " X")), encoding="utf-8"
        )
    elif what == "duplicated":
        env["plan"].write_text(
            plan_with(text=REAL_PLAN + "\n" + M.A15_HEADING + "\nagain\n"), encoding="utf-8"
        )
    elif what == "search_hash":
        f = env["tmp"] / "search.md"
        f.write_text("altered", encoding="utf-8")
        env["mp"].setattr(M, "SEARCH_RECORD_PATH", f)
    elif what == "no_status":
        env["plan"].write_text(plan_with(None), encoding="utf-8")
    elif what == "dup_status":
        env["plan"].write_text(plan_with(STATUS_LINE + "\n" + STATUS_LINE), encoding="utf-8")
    elif what == "other_review":
        env["plan"].write_text(
            plan_with(STATUS_LINE.replace(REVIEW, "REVIEW-" + "cd" * 16)), encoding="utf-8"
        )
    elif what in ("template_h1", "template_unc"):
        lit = "H1-12C" if what == "template_h1" else "uncorrected"
        sec = SECTION.decode("utf-8")
        tl = M._template_lines(SECTION)[0]
        assert lit in tl
        env["plan"].write_text(
            plan_with(text=REAL_PLAN.replace(sec, sec.replace(tl, tl.replace(lit, "x")))),
            encoding="utf-8",
        )
    elif what == "response":
        f = env["tmp"] / "response.json"
        f.write_text("{}", encoding="utf-8")
        env["mp"].setattr(M, "RESPONSE_PATH", f)
    elif what == "hold_exists":
        env["hold"].parent.mkdir()
        env["hold"].write_text("{}")
    elif what == "dirty":
        env["mp"].setattr(M, "git_porcelain", lambda: " M x\n")
        with pytest.raises(SystemExit) as e:
            M.disposition(REVIEW, env["plan"], env["rec"], env["hold"])
        assert e.value.code == 2 and not env["hold"].exists()
        return
    if what == "hold_exists":
        with pytest.raises(SystemExit) as e:
            run(env, review)
        assert e.value.code == 2
        return
    refused(env, review)


def test_cli_refuses_bad_review_id(env: dict[str, Any]) -> None:
    with pytest.raises(SystemExit) as e:
        M.main(["disposition", "--review-id", "nope", "--plan", str(env["plan"]), "--out", str(env["rec"]),
                "--hold-file", str(env["hold"])])  # fmt: skip
    assert e.value.code == 2 and not env["hold"].exists()


def test_cli_has_no_dirty_override() -> None:
    with pytest.raises(SystemExit):
        M.main(["disposition", "--review-id", REVIEW, "--allow-dirty"])


# --- pins to the plan text -----------------------------------------------------------------------
def test_h1_caveat_pinned_to_the_plan_section() -> None:
    sec = SECTION.decode("utf-8")
    i = sec.index('exactly: "') + len('exactly: "')
    assert sec[i : sec.index('"\n', i)] == C3.H1_CAVEAT
    assert "H1-12C FIRED and uncorrected" in C3.H1_CAVEAT and "(A-15 (5))" in C3.H1_CAVEAT


def test_support_exclusion_constant_matches_plan() -> None:
    assert C3.A15_SWITCH_SUPPORT_EXCLUDED == (("BUILD-Z", "C", 1), ("BUILD-Z", "C", 2))
    assert (
        'A15_SWITCH_SUPPORT_EXCLUDED = (("BUILD-Z", "C", 1), ("BUILD-Z", "C", 2))'
        in SECTION.decode("utf-8")
    )


def test_search_record_hash_in_plan_and_on_disk() -> None:
    assert M.A15_SEARCH_RECORD_SHA256 in SECTION.decode("utf-8")
    assert (
        M.sha256_bytes((ROOT / M.A15_SEARCH_RECORD_REL).read_bytes()) == M.A15_SEARCH_RECORD_SHA256
    )


def test_a14_record_hashes_in_status_entry_and_on_disk() -> None:
    for n, h in M.A14_RECORD_SHA256.items():
        assert h in REAL_PLAN and M.sha256_bytes((M.RECORDS_DIR / n).read_bytes()) == h


def test_response_sha_matches_committed_response() -> None:
    assert M.sha256_bytes((ROOT / C3.HOLD_RESPONSE_REL).read_bytes()) == M.RESPONSE_SHA256


def test_marker_template_contains_h1_and_uncorrected_and_heading_once() -> None:
    (tl,) = M._template_lines(SECTION)
    assert "H1-12C" in tl and "uncorrected" in tl and REAL_PLAN.count(M.A15_HEADING) == 1


def test_seal_manifest_carries_h1_caveat() -> None:
    src = (NUC / "v3009_c3.py").read_text(encoding="utf-8")
    assert re.search(r'"h1_caveat": H1_CAVEAT', src) and 'm.get("h1_caveat") == H1_CAVEAT' in src
