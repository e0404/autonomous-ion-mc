"""V3-009 A-13 clarification 4: ``v3009_c3.py`` host side (``rehearse``, ``run --unit``,
``run --par-hist``, ``seeds --par-hist``), the hold marker, the host gates, the planned argv and the
arm configuration.  Synthetic: temporary roots, monkeypatched gates and transport; no history is
transported at a fresh case and no real nuclear table is loaded.  Not a clinical claim.
"""

from __future__ import annotations

import builtins
import dataclasses
import hashlib
import importlib.util
import json
import pickle
import subprocess
import sys
import types
from datetime import UTC, datetime, timedelta
from pathlib import Path
from typing import Any

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCRIPTS = ROOT / "validation" / "scripts" / "nuclear"
PLAN = ROOT / "validation" / "plans" / "v3-009-acceptance.md"
REAL_LEDGER = ROOT / "validation" / "results" / "nuclear" / "v3-009" / "c3" / "seed-ledger-c3.json"


def _load(name: str, path: Path) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


C = _load("v3009_c3", SCRIPTS / "v3009_c3.py")
D = C.D
IR = "IR-20261220-163255-DFBCA9"
EARLIEST = datetime(2026, 12, 23, 16, 32, 55, tzinfo=UTC)


def marker(body: str, lead: str = "- 2026-12-23 ") -> str:
    return f"{lead}Status: A-13 item (13) hold cleared ({IR}); {body}."


IR_REQ = json.dumps({"request_id": IR, "status": "resolved"}).encode()
# the ACTUAL committed Option-C response bytes (W21 F1): never a synthetic stand-in
IR_RESP = subprocess.run(
    ["git", "show", f"HEAD:{C.HOLD_RESPONSE_REL}"], cwd=ROOT, check=True, capture_output=True
).stdout
IR_SHA = hashlib.sha256(IR_RESP).hexdigest()
AMEND_HEADING = "### Amendment A-14 (test fixture): Option C, no model change"
AMEND_SECTION = AMEND_HEADING + "\nThe committed response provides data; no model change.\n"
AMEND_TEXT_SHA = hashlib.sha256(AMEND_SECTION.encode()).hexdigest()


def disposition_doc(**kw: Any) -> dict[str, Any]:
    doc = {"schema": C.SCHEMA_HOLD_DISPOSITION, "request_id": IR, "response_sha256": IR_SHA,
           "disposition": "no_model_change", "amendment_heading": AMEND_HEADING,
           "amendment_text_sha256": AMEND_TEXT_SHA, "review_id": "REVIEW-" + "ab" * 16,
           "recorded_at_utc": "2026-12-21T09:00:00Z"}  # fmt: skip
    doc.update(kw)
    return doc


def disposition_bytes(**kw: Any) -> bytes:
    return json.dumps(disposition_doc(**kw), indent=2).encode()


DISP = disposition_bytes()
DISP_SHA = hashlib.sha256(DISP).hexdigest()
ANSWERED = (f"answered by the operator; no model change; response sha256 {IR_SHA}; "
            f"disposition sha256 {DISP_SHA}")  # fmt: skip
IR_FILES = {C.HOLD_REQUEST_REL: IR_REQ, C.HOLD_RESPONSE_REL: IR_RESP, C.HOLD_DISPOSITION_REL: DISP}
RESOLVED_BLOB = IR_FILES.get


def no_ir(rel: str) -> bytes | None:
    return None


PLAN_OK = "intro\n" + marker("default (B) recorded at 2026-12-23T16:32:55Z") + "\nend\n"


# --- T1 a13 hash ---------------------------------------------------------------------------------
def test_a13_hash_literal_and_clarification_independence() -> None:
    lit = "12640639e116a4117afdf3b31129ff8751b940895786e8fc12385bc32e2d672d"
    assert C.A13_HASH_EXPECTED == lit == C.a13_rule_text_sha256(PLAN)
    text = PLAN.read_text(encoding="utf-8")
    fake = text + "\n**[2026-12-22, A-13 clarification 5 (fake)]**\n\n(a) anything.\n"
    assert C.B.sha256_bytes(C.a13_rule_text(fake).encode()) == lit
    assert json.loads(REAL_LEDGER.read_text())["a13_rule_text_sha256"] == lit


# --- T2 ledger bytes, never written --------------------------------------------------------------
def test_ledger_constant_matches_committed_bytes() -> None:
    assert C.B.sha256_bytes(REAL_LEDGER.read_bytes()) == C.C3_LEDGER_SHA256
    assert C.C3_SRC_TREE == "f272f9f96a68b1c45bab835561b75fe80cb76a0c"


def plan_without_hold(text: str) -> str:
    """The real plan minus its committed A-13 item (13) hold-marker lines (those ``C._hold_lines``
    matches); fixtures add their own synthetic marker."""
    return "".join(
        ln
        for ln in text.splitlines(keepends=True)
        if not (ln.startswith("- 2026-12-") and C.HOLD_LITERAL in ln and C.HOLD_IR in ln)
    )


def gate_root(tmp: Path, mp: pytest.MonkeyPatch) -> Path:
    """A temporary root with the real plan, the real ledger bytes and a predicates stub, and every
    gate input monkeypatched to its passing value."""
    root = tmp / "root"
    (root / C.C3_REL).mkdir(parents=True)
    (root / C.PLAN_REL).parent.mkdir(parents=True)
    (root / C.PLAN_REL).write_text(
        plan_without_hold(PLAN.read_text(encoding="utf-8")), encoding="utf-8"
    )
    (root / C.C3_REL / C.LEDGER_NAME).write_bytes(REAL_LEDGER.read_bytes())
    (root / C.C3_REL / C.PRED_NAME).write_text("{}")
    mp.setattr(C, "ROOT", root)

    def blob(rel: str, rev: str = "HEAD") -> bytes | None:  # the working tree stands for HEAD here
        f = root / rel
        return IR_FILES[rel] if rel in IR_FILES else (f.read_bytes() if f.is_file() else None)

    mp.setattr(C, "head_blob", blob)
    mp.setattr(C, "git_status_entries", lambda: [])
    ident = {"code_sha": "a" * 40, "src_ionmc_tree": C.C3_SRC_TREE}
    mp.setattr(C, "code_identity", lambda: dict(ident))
    mp.setattr(D, "observed_host_env", lambda: {k: "1" for k in C.THREAD_VARS})
    mp.setenv("IONMC_SINGLE_PROCESS", "1")
    mp.setattr(C, "ENV_BEFORE_NUMPY", True)
    mp.setattr(C, "host_thread_probe", lambda: dict(D.FROZEN_THREAD_PROBE))
    return root


def test_no_code_path_writes_the_ledger(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    root = gate_root(tmp_path, monkeypatch)
    ledger = root / C.C3_REL / C.LEDGER_NAME
    before = ledger.read_bytes()
    writes: list[str] = []
    real_open = builtins.open
    real_wb, real_wt, real_popen = Path.write_bytes, Path.write_text, Path.open

    def spy_open(f: Any, mode: str = "r", *a: Any, **k: Any) -> Any:
        if any(c in str(mode) for c in "wax+"):
            writes.append(str(f))
        return real_open(f, mode, *a, **k)

    def spy_popen(self: Path, mode: str = "r", *a: Any, **k: Any) -> Any:
        if any(c in str(mode) for c in "wax+"):
            writes.append(str(self))
        return real_popen(self, mode, *a, **k)

    def spy_wb(self: Path, *a: Any, **k: Any) -> Any:
        writes.append(str(self))
        return real_wb(self, *a, **k)

    def spy_wt(self: Path, *a: Any, **k: Any) -> Any:
        writes.append(str(self))
        return real_wt(self, *a, **k)

    with monkeypatch.context() as mp:
        mp.setattr(builtins, "open", spy_open)
        mp.setattr(Path, "open", spy_popen)
        mp.setattr(Path, "write_bytes", spy_wb)
        mp.setattr(Path, "write_text", spy_wt)
        ctx = C.c3_host_gate("evidence")
        with pytest.raises(SystemExit):
            C.cmd_run_unit("c3-case22-B")  # refuses at the hold marker (no marker in the plan)
    assert ctx["ledger_sha256"] == C.C3_LEDGER_SHA256
    assert str(ledger) not in writes and ledger.read_bytes() == before
    src = (SCRIPTS / "v3009_c3.py").read_text(encoding="utf-8")
    assert "LEDGER_NAME" not in "".join(
        ln for ln in src.splitlines() if "write_json(" in ln or "write_bytes(" in ln
    ).replace("PARHIST_LEDGER_NAME", "")


# --- T3 hold marker ------------------------------------------------------------------------------
NOW = EARLIEST + timedelta(days=1)


@pytest.mark.parametrize(
    ("text", "now", "ok"),
    [
        ("no marker here\n- 2026-12-21 something else\n", NOW, False),
        (PLAN_OK + marker(ANSWERED) + "\n", NOW, False),  # two
        ("- 2026-12-23 hold cleared (A-13 item (13) hold cleared; no IR)\n", NOW, False),
        (marker("default (B) recorded at 2026-12-23 16:32"), NOW, False),  # malformed instant
        (marker("default (B) recorded at 2026-12-23T16:32:54Z"), NOW, False),  # early instant
        (
            marker("default (B) recorded at 2026-12-23T16:32:55Z"),
            EARLIEST - timedelta(seconds=1),
            False,
        ),
        (
            marker("default (B) recorded at 2026-12-24T00:00:00Z"),
            EARLIEST + timedelta(hours=1),
            False,
        ),
        (marker("recorded something else"), NOW, False),
        (
            marker(
                "answered by the operator; no model change; default (B) recorded at "
                "2026-12-23T16:32:55Z"
            ),
            NOW,
            False,
        ),  # both outcomes
        (
            marker("default (B) recorded at 2026-12-23T16:32:55Z", lead="  - 2026-12-23 "),
            NOW,
            False,
        ),
        (marker("default (B) recorded at 2026-12-23T16:32:55Z", lead="- 2027-01-02 "), NOW, False),
        (marker("answered, data make H2 evaluable"), NOW, False),
        (PLAN_OK, EARLIEST, True),
        (PLAN_OK, NOW, True),
        ("intro\n" + marker(ANSWERED) + "\n\n" + AMEND_SECTION, EARLIEST - timedelta(days=2), True),
    ],
)
def test_hold_cleared_cases(text: str, now: datetime, ok: bool) -> None:
    why = C.hold_cleared(text, now, blob=RESOLVED_BLOB if "response sha256" in text else no_ir)
    assert (why is None) is ok, why
    if not ok:
        assert isinstance(why, str) and why


def test_hold_naive_clock_is_a_programming_error() -> None:
    with pytest.raises(ValueError):
        C.hold_cleared(PLAN_OK, datetime(2027, 1, 1), blob=no_ir)  # noqa: DTZ001


# --- the marker is bound to the committed intervention resolution (forged-marker regressions)
ANS_NOW = datetime(2026, 12, 21, 12, 0, tzinfo=UTC)  # after the resolution instant
ANS_PLAN = "intro\n" + marker(ANSWERED) + "\n\n" + AMEND_SECTION
ANS_SUFFIX = "\n" + marker(ANSWERED) + "\n\n" + AMEND_SECTION


def blob_of(**files: bytes | None) -> Any:
    table = {C.HOLD_REQUEST_REL: files.get("req"), C.HOLD_RESPONSE_REL: files.get("resp")}
    return table.get


def resp_for(**kw: Any) -> bytes:
    doc = {"request_id": IR, "resolved_at_utc": "2026-12-20T17:00:00+00:00", "response": "go", **kw}
    return json.dumps(doc).encode()


def test_hold_answered_is_cleared_only_with_the_bound_resolution_record() -> None:
    why, info = C.hold_evaluate(ANS_PLAN, ANS_NOW, blob=RESOLVED_BLOB)
    assert why is None and info == {
        "hold_outcome": "answered",
        "hold_response_sha256": IR_SHA,
        "hold_disposition_sha256": DISP_SHA,
        "hold_amendment_heading": AMEND_HEADING,
    }
    open_req = json.dumps({"request_id": IR, "status": "open"}).encode()
    other_resp = resp_for(request_id="IR-20261101-000000-AAAAAA")
    other_sha = f"answered by the operator; no model change; response sha256 {'0' * 64}"
    cases = {
        "no response.json": blob_of(req=IR_REQ),
        "response for another request": blob_of(req=IR_REQ, resp=other_resp),
        "request still open": blob_of(req=open_req, resp=IR_RESP),
        "no request.json": blob_of(resp=IR_RESP),
        "response not committed (working tree only)": lambda rel: (
            IR_REQ if rel == C.HOLD_REQUEST_REL else None
        ),
        "unparseable resolved_at_utc": blob_of(req=IR_REQ, resp=resp_for(resolved_at_utc="soon")),
        "request.json for another id": blob_of(
            req=json.dumps({"request_id": "IR-x", "status": "resolved"}).encode(), resp=IR_RESP
        ),
    }
    for what, b in cases.items():
        why, info = C.hold_evaluate(ANS_PLAN, ANS_NOW, blob=b)
        assert why is not None and info["hold_outcome"] is None, what
    # the quoted sha256 is not the committed response's
    plan = "intro\n" + marker(other_sha) + "\n\n" + AMEND_SECTION
    assert C.hold_cleared(plan, ANS_NOW, blob=RESOLVED_BLOB) is not None
    # a marker without any sha, and one with a truncated sha
    bare = "intro\n" + marker("answered by the operator; no model change") + "\n\n" + AMEND_SECTION
    assert C.hold_cleared(bare, ANS_NOW, blob=RESOLVED_BLOB) is not None
    short = "intro\n" + marker(f"{ANSWERED[:-1]}") + "\n\n" + AMEND_SECTION
    assert C.hold_cleared(short, ANS_NOW, blob=RESOLVED_BLOB) is not None
    # the clock must not be before the resolution
    assert C.hold_cleared(ANS_PLAN, datetime(2026, 12, 20, 16, 0, tzinfo=UTC), blob=RESOLVED_BLOB)
    # the committed blob is what counts, not the working tree: the default reader is `git show`
    assert C.head_blob("no/such/file.json") is None


# --- W21 F1: the answered outcome needs a committed, write-once disposition record
def _ans(
    plan: str = ANS_PLAN, disp: bytes | None = DISP, now: datetime = ANS_NOW
) -> tuple[Any, Any]:
    files = dict(IR_FILES)
    if disp is None:
        files.pop(C.HOLD_DISPOSITION_REL)
    else:
        files[C.HOLD_DISPOSITION_REL] = disp
    return C.hold_evaluate(plan, now, blob=files.get)


def _plan_for(disp: bytes, section: str = AMEND_SECTION) -> str:
    dsha = hashlib.sha256(disp).hexdigest()
    ans = ANSWERED.replace(DISP_SHA, dsha)
    return "intro\n" + marker(ans) + "\n\n" + section


def test_hold_correct_response_marker_without_disposition_is_not_cleared() -> None:
    why, info = _ans(disp=None)
    assert why is not None and "hold-disposition.json" in why and info["hold_outcome"] is None


def test_hold_disposition_model_changed_is_not_cleared() -> None:
    disp = disposition_bytes(disposition="model_changed")
    why, _ = _ans(plan=_plan_for(disp), disp=disp)
    assert why == "the amendment changed the model: B1-R re-run required"


def test_hold_disposition_response_sha_mismatch_is_refused() -> None:
    disp = disposition_bytes(response_sha256="0" * 64)
    why, _ = _ans(plan=_plan_for(disp), disp=disp)
    assert why is not None and "response_sha256" in why
    other = disposition_bytes(request_id="IR-20261101-000000-AAAAAA")
    why, _ = _ans(plan=_plan_for(other), disp=other)
    assert why is not None  # load refuses: wrong request id


def test_hold_amendment_section_sha_mismatch_is_refused() -> None:
    disp = disposition_bytes(amendment_text_sha256="1" * 64)
    why, _ = _ans(plan=_plan_for(disp), disp=disp)
    assert why is not None and "amendment section" in why
    # the section was edited after the disposition was recorded
    why, _ = _ans(plan=ANS_PLAN.replace("no model change.", "a model change."))
    assert why is not None and "amendment section" in why
    # heading absent / duplicated
    why, _ = _ans(plan=ANS_PLAN.replace(AMEND_HEADING, "### other"))
    assert why is not None and "exactly once" in why
    why, _ = _ans(plan=ANS_PLAN + "\n" + AMEND_SECTION)
    assert why is not None and "exactly once" in why


def test_hold_marker_must_quote_the_disposition_sha_and_clock_must_follow_it() -> None:
    no_disp_sha = "intro\n" + marker(
        f"answered by the operator; no model change; response sha256 {IR_SHA}"
    )
    why, _ = _ans(plan=no_disp_sha + "\n\n" + AMEND_SECTION)
    assert why is not None and "disposition sha256" in why
    why, _ = _ans(
        now=datetime(2026, 12, 21, 8, 58, tzinfo=UTC)
    )  # after resolution, before recording
    assert why is not None and "disposition record" in why


def test_hold_disposition_load_refuses_schema_and_field_problems() -> None:
    assert C.hold_disposition_load(DISP)["disposition"] == "no_model_change"
    bad = [None, b"[]", b"not json", disposition_bytes(schema="x"), disposition_bytes(review_id="REVIEW-1"),  # noqa: E501
           disposition_bytes(disposition="maybe"), disposition_bytes(recorded_at_utc="soon"),
           disposition_bytes(recorded_at_utc="2026-12-21T10:00:00"),
           disposition_bytes(amendment_text_sha256="zz"), disposition_bytes(amendment_heading="text"),  # noqa: E501
           json.dumps({**disposition_doc(), "extra": 1}).encode(),
           json.dumps({k: v for k, v in disposition_doc().items() if k != "review_id"}).encode()]  # fmt: skip  # noqa: E501
    for b in bad:
        with pytest.raises(SystemExit) as exc:
            C.hold_disposition_load(b)
        assert exc.value.code == 2


def test_hold_plan_section_bytes() -> None:
    text = "a\n## top\nx\n### H\nbody\nmore\n### next\nz\n"
    assert C.plan_section_bytes(text, "### H") == b"### H\nbody\nmore\n"
    assert C.plan_section_bytes(text, "### missing") is None
    assert C.plan_section_bytes(text + "### H\n", "### H") is None
    assert C.plan_section_bytes("### H\nlast\n", "### H") == b"### H\nlast\n"


def test_hold_default_b_is_closed_once_an_answer_is_committed() -> None:
    why, info = C.hold_evaluate(PLAN_OK, NOW, blob=no_ir)
    assert why is None and info == {
        "hold_outcome": "default-B",
        "hold_response_sha256": None,
        "hold_disposition_sha256": None,
        "hold_amendment_heading": None,
    }
    assert (
        C.hold_cleared(PLAN_OK, NOW, blob=RESOLVED_BLOB) is not None
    )  # a response.json is committed
    resolved_only = blob_of(req=IR_REQ)
    assert C.hold_cleared(PLAN_OK, NOW, blob=resolved_only) is not None  # request resolved
    open_req = json.dumps({"request_id": IR, "status": "open"}).encode()
    assert C.hold_cleared(PLAN_OK, NOW, blob=blob_of(req=open_req)) is None  # still open: default-B


def test_live_plan_hold_state_is_refused_until_the_marker_is_committed() -> None:
    text = PLAN.read_text(encoding="utf-8")
    lines = C._hold_lines(text)
    assert len(lines) in (0, 1)  # never two
    if not lines:
        assert C.hold_cleared(text, datetime.now(UTC)) is not None


def test_rehearse_and_run_refuse_before_any_transport_import(tmp_path: Path) -> None:
    plan = tmp_path / "root" / C.PLAN_REL
    plan.parent.mkdir(parents=True)
    plan.write_text("a plan without the hold marker\n", encoding="utf-8")
    code = (
        "import sys, json, importlib.util\n"
        f"spec = importlib.util.spec_from_file_location('c3', {str(SCRIPTS / 'v3009_c3.py')!r})\n"
        "C = importlib.util.module_from_spec(spec); sys.modules['c3'] = C\n"
        "spec.loader.exec_module(C)\n"
        "pre = ('ionmc.transport', 'ionmc.simulation')\n"
        "before = {k for k in sys.modules if k.startswith(pre)}\n"
        f"C.ROOT = __import__('pathlib').Path({str(tmp_path / 'root')!r})\n"
        "C.c3_host_gate = lambda mode: {'ledger_doc': {'entries': []}}\n"
        "codes = []\n"
        "for argv in (['rehearse'], ['run', '--unit', 'c3-case22-B'],\n"
        "             ['run', '--par-hist', '--case', 'he150', '--arm', 'B']):\n"
        "    try:\n"
        "        C.main(argv)\n"
        "    except SystemExit as e:\n"
        "        codes.append(e.code)\n"
        "after = {k for k in sys.modules if k.startswith(pre)}\n"
        "print('RES', json.dumps([codes, sorted(after - before)]))\n"
    )
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, cwd=ROOT)
    assert r.returncode == 0, r.stderr[-2000:]
    assert r.stdout.strip().splitlines()[-1] == "RES [[2, 2, 2], []]", r.stdout[-500:]
    assert "hold" in r.stderr


# --- T4 gates ------------------------------------------------------------------------------------
def test_gate_passes_and_each_defect_refuses(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = gate_root(tmp_path, monkeypatch)
    ctx = C.c3_host_gate("rehearsal")
    assert ctx["code_sha"] == "a" * 40 and ctx["a13_rule_text_sha256"] == C.A13_HASH_EXPECTED
    assert ctx["predicates_sha256"] == C.B.sha256_bytes(b"{}") and ctx["mode"] == "rehearsal"

    def refuses(mp: pytest.MonkeyPatch) -> None:
        with pytest.raises(SystemExit) as exc:
            C.c3_host_gate("evidence")
        assert exc.value.code == 2

    for entry in (
        [(" M", ("src/ionmc/x.py",))],
        [("??", (f"{C.C3_REL}/{C.PRED_NAME}",))],  # a C3 record is tolerated by sandbox only
        [("??", (f"{C.C3_REL}/{C.REHEARSAL_NAME}",))],
    ):
        with monkeypatch.context() as mp:
            mp.setattr(C, "git_status_entries", lambda e=entry: e)
            refuses(mp)
    with monkeypatch.context() as mp:
        mp.setattr(C, "code_identity", lambda: {"code_sha": "a" * 40, "src_ionmc_tree": "c" * 40})
        refuses(mp)
    with monkeypatch.context() as mp:
        mp.setattr(D, "observed_host_env", lambda: {k: "2" for k in C.THREAD_VARS})
        refuses(mp)
    with monkeypatch.context() as mp:
        mp.delenv("IONMC_SINGLE_PROCESS")
        refuses(mp)
    with monkeypatch.context() as mp:
        mp.setattr(C, "ENV_BEFORE_NUMPY", False)
        refuses(mp)
    with monkeypatch.context() as mp:
        mp.setattr(C, "host_thread_probe", lambda: {"threads": 9})
        refuses(mp)
    plan = root / C.PLAN_REL
    plan.write_text(plan.read_text().replace(C.RULE_HEADER, C.RULE_HEADER + " altered", 1))
    with pytest.raises(SystemExit) as exc:
        C.c3_host_gate("evidence")
    assert exc.value.code == 2
    plan.write_bytes(PLAN.read_bytes())
    ledger = root / C.C3_REL / C.LEDGER_NAME
    ledger.write_bytes(ledger.read_bytes() + b" ")
    with pytest.raises(SystemExit) as exc:
        C.c3_host_gate("evidence")
    assert exc.value.code == 2
    ledger.write_bytes(REAL_LEDGER.read_bytes())
    (root / C.C3_REL / C.PRED_NAME).unlink()
    with pytest.raises(SystemExit) as exc:
        C.c3_host_gate("evidence")
    assert exc.value.code == 2


def test_dirty_tolerance_extended_for_sandbox_only(monkeypatch: pytest.MonkeyPatch) -> None:
    names = [C.REHEARSAL_NAME, C.BINDING_NAME, C.PARHIST_LEDGER_NAME, "seal-stop.json",
             "seal-manifest.json", "summary-c3-case22-B.json", "par-hist-he150-K.json"]  # fmt: skip
    monkeypatch.setattr(
        C, "git_status_entries", lambda: [("??", (f"{C.C3_REL}/{n}",)) for n in names]
    )
    C.require_clean_tree()
    C.require_clean_tree("sandbox")
    with pytest.raises(SystemExit) as exc:
        C.require_clean_tree("host")
    assert exc.value.code == 2
    for bad in ("summary-nope.json", "par-hist-he150-X.json", "sub/seal-stop.json", "x.json"):
        monkeypatch.setattr(C, "git_status_entries", lambda b=bad: [("??", (f"{C.C3_REL}/{b}",))])
        with pytest.raises(SystemExit):
            C.require_clean_tree()


# --- T5 argv -------------------------------------------------------------------------------------
def test_expected_argv_exact() -> None:
    py, me = D.HOST_PYTHON, C.SELF_REL
    assert C.expected_argv_c3({"cmd": "rehearse"}) == [py, me, "rehearse"]
    units = [u["unit"] for u in C.c3_units()]
    assert len(units) == len(set(units)) == 28
    for u in units:
        assert C.expected_argv_c3({"cmd": "run", "unit": u}) == [py, me, "run", "--unit", u]
    n = 0
    for case in ("he150", "c250", "o300"):
        for arm in ("B", "K"):
            e = {"cmd": "run", "par_hist": True, "case": case, "arm": arm}
            assert C.expected_argv_c3(e) == [
                py,
                me,
                "run",
                "--par-hist",
                "--case",
                case,
                "--arm",
                arm,
            ]
            n += 1
    assert n == 6
    for bad in ({"cmd": "run", "unit": "nope"}, {"cmd": "seeds"},
                {"cmd": "run", "par_hist": True, "case": "he150", "arm": "X"},
                {"cmd": "run", "par_hist": True, "case": "c350", "arm": "B"}):  # fmt: skip
        with pytest.raises(SystemExit) as exc:
            C.expected_argv_c3(bad)
        assert exc.value.code == 2


# --- T7 arms and plans ---------------------------------------------------------------------------
def test_arm_config_and_unit_plan() -> None:
    assert D.EVIDENCE_TABLE_ID == C.DEFAULT_TABLE_ID and D.EVIDENCE_PHYSICS_EXTRA == {}
    k_units = [u for u in C.c3_units() if u["arm"] == "K"]
    assert len(k_units) == 4
    for u in C.c3_units():
        C.check_pairing(u)
        tab, extra, nuclear = C.arm_config(u)
        if u["control"] == "nuclear-off":
            assert (tab, extra, nuclear) == (None, {}, False)
            assert u["unit"].startswith("c3-tdfulln-")
        elif u["model"] == "M_K":
            assert tab == C.CANDIDATE_TABLE_ID and nuclear is True
            assert extra == {"nuclear_ion_candidate": "a12-k"}
        else:
            assert tab == C.DEFAULT_TABLE_ID and extra == {} and nuclear is True
        for sh in (0, 1):
            pe, pr = C.unit_plan(u, sh, "evidence"), C.unit_plan(u, sh, "rehearsal")
            assert pr["n"] == 100 and pr["batches"] == 2 and pr["n"] // pr["batches"] == 50
            assert pe["n"] == u["n"] and pe["n"] // pe["batches"] == 50
            assert pe["nuclear"] == (u["control"] != "nuclear-off")
            ent = next(
                e for e in C.evidence_entries() if e["unit"] == u["unit"] and e["shard"] == sh
            )
            assert pe["seed"] == ent["seed"] and pe["n"] == ent["n"]
            rent = next(
                e for e in C.rehearsal_entries() if e["unit"] == u["unit"] and e["shard"] == sh
            )
            assert pr["seed"] == rent["seed"]
    arms = {(u["case"], u["arm"]) for u in k_units}
    assert arms == {(23, "K"), (24, "K"), (26, "K"), (27, "K")}
    tdc = next(u for u in C.c3_units() if u["unit"] == "c3-tdfulln-C")
    assert tdc["model"] == "M_K"  # ledger model is informational for the nuclear-off control


# --- T6 pairing, seed, one-shot, refusals --------------------------------------------------------
def test_pairing_refusals() -> None:
    u = next(x for x in C.c3_units() if x["unit"] == "c3-case22-B")
    for bad in ({**u, "arm": "K", "model": "M_K"}, {**u, "model": "M_K"},
                {**u, "arm": "K", "model": "M_B", "case": 23}):  # fmt: skip
        with pytest.raises(SystemExit) as exc:
            C.check_pairing(bad)
        assert exc.value.code == 2
    with pytest.raises(SystemExit):
        C.unit_by_name("c3-case22-K")


def test_run_unit_refusals_and_success_path(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = gate_root(tmp_path, monkeypatch)
    (root / C.PLAN_REL).write_text((root / C.PLAN_REL).read_text() + ANS_SUFFIX)
    monkeypatch.setattr(C, "a13_rule_text_sha256", lambda *_a: C.A13_HASH_EXPECTED)
    ran: list[tuple[str, int, int]] = []

    def fake_shard(p: Any, mode: str, ctx: Any, extra: Any = None) -> tuple[Path, dict[str, Any]]:
        ran.append((p["unit"], p["shard"], p["seed"]))
        return root, {}

    monkeypatch.setattr(C, "run_shard_c3", fake_shard)
    monkeypatch.setattr(C, "build_eff", lambda p: object())
    monkeypatch.setattr(D, "eff_digest", lambda eff: "d" * 64)
    monkeypatch.setattr(C, "_git_ok", lambda *a: True)

    def refuses(unit: str = "c3-case23-K") -> None:
        with pytest.raises(SystemExit) as exc:
            C.cmd_run_unit(unit)
        assert exc.value.code == 2 and not ran

    refuses()  # no rehearsal record
    reh = {"verdict": "STOP", "code_sha": "e" * 40, "src_ionmc_tree": C.C3_SRC_TREE,
           "units": {u["unit"]: {"eff_digest": "d" * 64} for u in C.c3_units()}}  # fmt: skip
    rpath = root / C.C3_REL / C.REHEARSAL_NAME
    rpath.write_text(json.dumps(reh))
    refuses()  # no committed signed host-record copy
    (root / C.C3_REL / C.REHEARSAL_HOST_RECORD_NAME).write_text("{}")
    monkeypatch.setattr(D, "pinned_trust", lambda: {})
    monkeypatch.setattr(
        C, "rehearsal_validate_c3", lambda *a, **k: None
    )  # tested apart (seal file)
    # W21 F2: the signed-artifact recomputation (genuine = the committed record; tested apart)
    monkeypatch.setattr(
        C, "compute_rehearsal_record", lambda g, h, **k: json.loads(rpath.read_text())
    )
    refuses()  # verdict STOP
    rpath.write_text(json.dumps({**reh, "verdict": "PASS", "src_ionmc_tree": "0" * 40}))
    refuses()  # rehearsed tree differs
    rpath.write_text(json.dumps({**reh, "verdict": "PASS"}))
    with monkeypatch.context() as mp:  # a self-consistent forgery differs from the recomputation
        mp.setattr(
            C, "compute_rehearsal_record", lambda g, h, **k: {**reh, "verdict": "PASS", "units": {}}
        )
        refuses()
    with monkeypatch.context() as mp:
        mp.setattr(C, "rehearsal_validate_c3", lambda *a, **k: "a flipped within_bounds")
        refuses()  # the record is not a fully validated PASS
    with monkeypatch.context() as mp:
        mp.setattr(C, "_git_ok", lambda *a: False)
        refuses()  # code differs from the rehearsed code
    with monkeypatch.context() as mp:
        mp.setattr(D, "eff_digest", lambda eff: "f" * 64)
        refuses()  # digest differs from the rehearsal digest
    refuses("c3-case22-K")  # unknown unit
    out = root / "validation" / "generated" / "v3009" / "c3-evidence"
    out.mkdir(parents=True)
    (out / "c3-case23-K-s0.json").write_text("{}")
    refuses()  # one-shot: a local partial exists
    (out / "c3-case23-K-s0.json").unlink()
    (root / C.C3_REL / C.BINDING_NAME).write_text(
        json.dumps({"entries": [{"unit": "c3-case23-K"}]})
    )
    refuses()  # one-shot: bound
    (root / C.C3_REL / C.BINDING_NAME).unlink()
    led = root / C.C3_REL / C.LEDGER_NAME
    doc = json.loads(led.read_text())
    ctx_doc = json.loads(led.read_text())
    ctx_doc["entries"][0]["status"] = "consumed"
    with pytest.raises(SystemExit):  # status consumed: refused by the require (direct call)
        C.require_unit_unconsumed(C.unit_by_name("c3-case22-B"), {"ledger_doc": ctx_doc})
    ctx_doc = json.loads(led.read_text())
    ctx_doc["entries"][0]["seed"] += 1
    with pytest.raises(SystemExit):
        C.require_unit_unconsumed(C.unit_by_name("c3-case22-B"), {"ledger_doc": ctx_doc})
    assert doc["entries"][0]["status"] == "planned"
    assert C.cmd_run_unit("c3-case23-K") == 0
    ents = {e["shard"]: e["seed"] for e in C.evidence_entries() if e["unit"] == "c3-case23-K"}
    assert ran == [("c3-case23-K", 0, ents[0]), ("c3-case23-K", 1, ents[1])]


def test_run_unit_reads_the_head_blob_not_the_working_tree(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = gate_root(tmp_path, monkeypatch)
    committed = {"verdict": "PASS", "code_sha": "e" * 40, "src_ionmc_tree": C.C3_SRC_TREE}
    seen: list[bytes] = []
    blobs = {
        f"{C.C3_REL}/{C.REHEARSAL_NAME}": json.dumps(committed).encode(),
        f"{C.C3_REL}/{C.REHEARSAL_HOST_RECORD_NAME}": b"{}",
        f"{C.C3_REL}/{C.LEDGER_NAME}": REAL_LEDGER.read_bytes(),
    }
    monkeypatch.setattr(C, "head_blob", lambda rel, rev="HEAD": blobs.get(rel))
    monkeypatch.setattr(D, "pinned_trust", lambda: {})
    monkeypatch.setattr(C, "_git_ok", lambda *a: True)

    def validate(rec: Any, hraw: bytes, ledger: Any, **kw: Any) -> str | None:
        seen.append(hraw)
        return None if rec == committed else "differs from the committed blob"

    monkeypatch.setattr(C, "rehearsal_validate_c3", validate)
    monkeypatch.setattr(C, "compute_rehearsal_record", lambda g, h, **k: dict(committed))
    # a dirty working-tree edit (a forged STOP-free record) does not change the outcome
    (root / C.C3_REL / C.REHEARSAL_NAME).write_text(json.dumps({**committed, "forged": 1}))
    doc, sha = C.require_rehearsal_pass({"src_ionmc_tree": C.C3_SRC_TREE})
    assert (
        doc == committed
        and sha == hashlib.sha256(blobs[f"{C.C3_REL}/{C.REHEARSAL_NAME}"]).hexdigest()
    )
    assert seen == [b"{}"]
    del blobs[f"{C.C3_REL}/{C.REHEARSAL_NAME}"]  # not committed: the working-tree file is ignored
    with pytest.raises(SystemExit) as exc:
        C.require_rehearsal_pass({"src_ionmc_tree": C.C3_SRC_TREE})
    assert exc.value.code == 2


# --- seeds --par-hist ----------------------------------------------------------------------------
LEDGER_FILES = C.LEDGER_SOURCES


def fake_root(tmp: Path) -> Path:
    root = tmp / "root"
    for rel in LEDGER_FILES:
        p = root / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps({"entries": []}), encoding="utf-8")
    for rel, _ in C.TOPAS_MANIFESTS:
        p = root / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps({"bundles": {}}), encoding="utf-8")
    return root


def test_parhist_seed_formula_and_write_once(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = fake_root(tmp_path)
    monkeypatch.setattr(C, "ROOT", root)
    monkeypatch.setattr(C, "git_status_entries", lambda: [])
    monkeypatch.setattr(
        C, "code_identity", lambda: {"code_sha": "a" * 40, "src_ionmc_tree": "b" * 40}
    )
    ents = C.parhist_entries()
    assert [e["seed"] for e in ents] == [20904500, 20904501, 20904510, 20904511, 20904520, 20904521]
    assert [(e["case"], e["arm"]) for e in ents] == [(c, a) for c in ("he150", "c250", "o300")
                                                      for a in ("B", "K")]  # fmt: skip
    out = tmp_path / "c3"
    assert C.cmd_seeds_parhist(out, PLAN) == 0
    path = out / C.PARHIST_LEDGER_NAME
    doc = json.loads(path.read_text())
    assert C.parhist_validate(doc) is None and doc["guard"]["checked"] is True
    assert (
        doc["footer"] == "Not a clinical claim."
        and doc["a13_rule_text_sha256"] == C.A13_HASH_EXPECTED
    )
    before = path.read_bytes()
    with pytest.raises(SystemExit) as exc:
        C.cmd_seeds_parhist(out, PLAN)
    assert exc.value.code == 2 and path.read_bytes() == before
    doc["entries"][0]["seed"] += 1
    assert C.parhist_validate(doc) is not None
    # collision: a committed ledger already holds a row-45 seed -> refused before any write
    bad = root / C.LEDGER_SOURCES[0]
    bad.write_text(json.dumps({"entries": [{"seed": 20904500, "r": 45, "k": 0}]}))
    with pytest.raises(SystemExit) as exc:
        C.cmd_seeds_parhist(tmp_path / "c3b", PLAN)
    assert exc.value.code == 2 and not (tmp_path / "c3b").exists()
    with pytest.raises(SystemExit):  # a parhist seed outside row 45 is a guard hit
        C.collision_guard([], [], [], root=fake_root(tmp_path / "z"),
                          parhist=[{"seed": 20900001, "r": 35, "k": 1}])  # fmt: skip


def test_cli_option_combinations_refused(tmp_path: Path) -> None:
    bad_argvs = [
        ["rehearse", "--unit", "x"],
        ["run"],
        ["run", "--unit", "c3-case22-B", "--case", "he150"],
        ["run", "--par-hist", "--case", "he150"],
        ["predicates", "--par-hist"],
        ["rehearse", "--out", str(tmp_path)],
    ]
    for argv in bad_argvs:
        with pytest.raises(SystemExit) as exc:
            C.main(argv)
        assert exc.value.code == 2, argv


# --- run --par-hist (stubbed b1) -----------------------------------------------------------------
def test_run_parhist_stubbed(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    root = gate_root(tmp_path, monkeypatch)
    (root / C.PLAN_REL).write_text((root / C.PLAN_REL).read_text() + ANS_SUFFIX)
    monkeypatch.setattr(C, "a13_rule_text_sha256", lambda *_a: C.A13_HASH_EXPECTED)
    ph = root / C.C3_REL / C.PARHIST_LEDGER_NAME
    with pytest.raises(SystemExit) as exc:
        C.cmd_run_parhist("he150", "B")  # no seed ledger
    assert exc.value.code == 2
    ph.write_text(json.dumps({"schema": 1, "family": "frag9", "base": C.BASE, "row": 45,
                              "entries": C.parhist_entries()}))  # fmt: skip
    calls: list[tuple[str, int, str]] = []
    fake_eff = types.SimpleNamespace(ion_nuclear=None)

    def make_eff(case: Any, n: int, nb: int, seed: int, **kw: Any) -> Any:
        calls.append((case[0], seed, kw.get("candidate", "none")))
        return fake_eff

    b1 = types.SimpleNamespace(
        PAR_HIST_N=200, PAR_HIST_B=10, PC={"he150": ("He", 150.0, 1), "c250": ("C", 250.0, 2),
                                           "o300": ("O", 300.0, 3)},
        make_eff=make_eff, measure_par_hist=lambda ed, ep, n: {"n": n, "pass": True},
        dumps=lambda r: json.dumps(r, indent=1))  # fmt: skip
    monkeypatch.setitem(sys.modules, "v3009_b1", b1)
    monkeypatch.setattr(D, "eff_digest", lambda e: "d" * 64)
    assert C.cmd_run_parhist("c250", "K") == 0
    assert calls == [("C", 20904511, "a12-k"), ("C", 20904511, "a12-k")]
    out = root / "validation/generated/v3009/c3-evidence/par-hist-c250-K.json"
    rec = json.loads(out.read_text())
    assert rec["verdict"] == "PASS" and rec["seeds"] == [20904511] and rec["seed_row"] == 45
    assert rec["footer"] == "Not a clinical claim." and "source" not in json.dumps(rec).replace(
        "sources", ""
    )
    assert rec["a13_rule_text_sha256"] == C.A13_HASH_EXPECTED and rec["hold_marker_sha256"]
    assert rec["hold_outcome"] == "answered" and rec["hold_response_sha256"] == IR_SHA
    with pytest.raises(SystemExit) as exc:
        C.cmd_run_parhist("c250", "K")  # one-shot
    assert exc.value.code == 2


# --- T14 record fields, no `source`, footer ------------------------------------------------------
def test_shard_record_and_partial_files(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    root = gate_root(tmp_path, monkeypatch)
    ctx = {**C.c3_host_gate("rehearsal"), "hold_marker_sha256": "m" * 64}
    cand = {
        "name": "a12-k",
        "table_id": C.CANDIDATE_TABLE_ID,
        "labels": ["single-node", "same-technique"],
        "k1_status": "UNVALIDATED",
    }
    s_k = {"npz_sha256": "n" * 64, "ion_candidate": cand}
    table = types.SimpleNamespace(table_id=C.CANDIDATE_TABLE_ID)
    eff = types.SimpleNamespace(
        ion_nuclear=types.SimpleNamespace(table=table, summary=lambda: s_k),
        run=types.SimpleNamespace(memory_budget_bytes=C.C3_MEMORY_BUDGET),
    )
    eff_summary = {"nuclear": {"nuclear_control": "none"}}
    res = types.SimpleNamespace(
        energy_balance=types.SimpleNamespace(initial_mev=1.0),
        valid=True,
        effective_config=types.SimpleNamespace(summary=lambda: eff_summary),
    )
    part = types.SimpleNamespace(meta={"backend_qualification": "q"})
    pickled = {"edep": np.zeros(3)}
    monkeypatch.setattr(C, "build_eff", lambda p: eff)
    monkeypatch.setattr(C, "require_c3_frozen", lambda what: None)
    monkeypatch.setattr(D, "_finish", lambda e, parts: res)
    monkeypatch.setattr(D, "_sig", lambda e: [])
    monkeypatch.setattr(D, "_accounting", lambda r: {"cons5": None})
    monkeypatch.setattr(D, "eff_digest", lambda e: "d" * 64)
    seen: list[tuple[int, int]] = []

    def fake_range(e: Any, h0: int, h1: int) -> Any:
        seen.append((h0, h1))
        return types.SimpleNamespace(meta=part.meta, payload=pickled)

    monkeypatch.setattr("ionmc.transport.run.run_range", fake_range)
    u = C.unit_by_name("c3-case23-K")
    p = C.unit_plan(u, 1, "rehearsal")
    path, rec = C.run_shard_c3(p, "rehearsal", ctx)
    assert seen == [(0, 100)]
    assert path == root / "validation/generated/v3009/c3-rehearsal/c3-case23-K-s1.json"
    stored = json.loads(path.read_text())
    assert (path.parent / "c3-case23-K-s1.pkl").is_file() and stored["pkl_sha256"]
    assert pickle.loads((path.parent / "c3-case23-K-s1.pkl").read_bytes()).meta == part.meta  # noqa: S301
    assert stored["footer"] == "Not a clinical claim." and stored["backend"] == "warp-cpu"
    assert stored["precision"] == "float64" and stored["backend_qualification"] == "q"
    assert stored["table_id"] == C.CANDIDATE_TABLE_ID and stored["npz_sha256"] == "n" * 64
    assert stored["ion_candidate"]["k1_status"] == "UNVALIDATED" and stored["labels"]
    assert stored["plan"]["seed"] == p["seed"] and stored["ledger_sha256"] == C.C3_LEDGER_SHA256
    assert "source" not in rec and "source" not in stored
    assert (
        rec["memory_budget_bytes"] == stored["memory_budget_bytes"] == C.C3_MEMORY_BUDGET == 2**33
    )
    with pytest.raises(SystemExit):
        C._walk_no_source({"a": [{"source": 1}]})
    # the nuclear-off control: no table, note carries the ledger model
    td = C.unit_plan("c3-tdfulln-C", 0, "evidence")
    off = types.SimpleNamespace(
        ion_nuclear=None, run=types.SimpleNamespace(memory_budget_bytes=C.C3_MEMORY_BUDGET)
    )
    r2 = C.shard_record(td, off, part, res, 1.0, ctx, {})
    assert r2["table_id"] is None and r2["ledger_model"] == "M_K" and "nuclear off" in r2["note"]
    assert (
        "ion_candidate" not in r2
        and "labels" not in r2
        and td["n"] == 5000
        and td["batches"] == 100
    )


def test_rehearse_loop_prints_cons5_and_refuses_a_consumed_rehearsal(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    root = gate_root(tmp_path, monkeypatch)
    (root / C.PLAN_REL).write_text((root / C.PLAN_REL).read_text() + ANS_SUFFIX)
    monkeypatch.setattr(C, "a13_rule_text_sha256", lambda *_a: C.A13_HASH_EXPECTED)
    fractions = {k: 0.0 for k in C.GRADE.COUNT_BOUNDS}
    fractions[C.GRADE.ENERGY_FRACTION] = 0.0
    block = {
        "bounds": C.GRADE.FROZEN_STORED_BOUNDS,
        "n_histories": 100,
        "counts": {k: 0 for k in (*C.GRADE.COUNT_BOUNDS, *C.GRADE.FROZEN_EXACT_ZERO)},
        "fractions": fractions,
    }
    plans: list[tuple[str, int, int]] = []

    def fake_shard(p: Any, mode: str, ctx: Any, extra: Any = None) -> tuple[Path, dict[str, Any]]:
        plans.append((p["unit"], p["shard"], p["seed"]))
        acc = None if p["control"] == "nuclear-off" else {"cons5": block}
        return root, {"plan": p, "n": p["n"], "accounting": acc}

    monkeypatch.setattr(C, "run_shard_c3", fake_shard)
    assert C.cmd_rehearse() == 0
    assert len(plans) == 56 and [x[2] for x in plans] == list(range(20906000, 20906056))
    lines = [ln for ln in capsys.readouterr().out.splitlines() if ln.startswith("CONS-5")]
    assert len(lines) == 28
    assert sum("nuclear-off (no counters, exempt)" in ln for ln in lines) == 3
    assert sum("within bounds" in ln for ln in lines) == 25
    # a violation or missing counters outside the nuclear-off units is reported, never an exit code
    u = C.unit_by_name("c3-case22-B")
    bad = {**block, "counts": {**block["counts"], "queue_overflow": 1}}
    st = C.cons5_status(u, [{"plan": {"shard": 0}, "n": 100, "accounting": {"cons5": bad}}] * 2)
    assert st["violations"] == ["queue_overflow"]
    assert C.cons5_status(u, [{"plan": {"shard": 0}, "n": 100, "accounting": None}])[
        "violations"
    ] == ["no_counters"]
    over = {
        **block,
        "counts": {**block["counts"], "generation_cap_overflow": 1},
        "fractions": {**block["fractions"], "generation_cap_overflow": 0.01},
    }
    assert C.cons5_status(u, [{"plan": {"shard": 0}, "n": 100, "accounting": {"cons5": over}}])[
        "violations"
    ] == ["generation_cap_overflow"]
    (root / C.C3_REL / C.REHEARSAL_NAME).write_text("{}")
    plans.clear()
    with pytest.raises(SystemExit) as exc:
        C.cmd_rehearse()
    assert exc.value.code == 2 and not plans


# --- T13 R2 equivalence: run_qualification (python eff) == run_range (warp-cpu eff) --------------
def test_run_qualification_equals_run_range_on_warp_cpu(tmp_path: Path) -> None:
    pin = _load("v3009_pyref_pin", HERE / "_v3_009_pyref_pin.py")
    world = pin.world_module().get_world()
    from ionmc.transport import warp_ion_nuclear as wn
    from ionmc.transport.run import run_range

    with pytest.MonkeyPatch.context() as mp:
        eff = pin.CONFIGS["P2"][3](world, mp)
        eff_w = dataclasses.replace(eff, backend="warp-cpu")
        n = 6
        qual = wn.run_qualification(eff, 0, n)
        pub = run_range(eff_w, 0, n)
    assert qual.meta["backend_qualification"] == "b1-unqualified"
    assert pub.meta["backend_qualification"] == wn.BACKEND_QUALIFICATION

    def same(a: Any, b: Any) -> bool:
        if isinstance(a, list | tuple):
            return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b, strict=True))
        x, y = np.ascontiguousarray(a), np.ascontiguousarray(b)
        return x.shape == y.shape and x.tobytes() == y.tobytes()

    for name in ("edep", "channel_acc"):
        assert same(getattr(qual, name), getattr(pub, name)), name
    assert np.asarray(qual.edep[0]).size > 0
    assert list(qual.counter_sums) == list(pub.counter_sums)


# --- W23: the terminal witness host command ---
def test_witness_argv_is_canonical_and_a_host_command() -> None:
    assert "witness" in C.HOST_CMDS
    assert C.expected_argv_c3({"cmd": "witness"}) == [D.HOST_PYTHON, C.SELF_REL, "witness"]
    assert C._c3_argv_kinds()[tuple(C.expected_argv_c3({"cmd": "witness"}))] == (
        "witness",
        "witness",
    )


def test_witness_writes_one_artifact_and_respects_the_host_gate(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    root = gate_root(tmp_path, monkeypatch)
    monkeypatch.setattr(C, "a13_rule_text_sha256", lambda *_a: C.A13_HASH_EXPECTED)
    with pytest.raises(SystemExit) as exc:  # the hold is not cleared (no marker in the plan)
        C.cmd_witness()
    assert exc.value.code == 2 and "hold" in capsys.readouterr().err
    out = root / "validation" / "generated" / "v3009" / C.WITNESS_SUBDIR / C.WITNESS_NAME
    assert not out.exists()
    (root / C.PLAN_REL).write_text((root / C.PLAN_REL).read_text() + ANS_SUFFIX)
    assert C.cmd_witness() == 0
    doc = json.loads(out.read_text())
    assert (
        doc["schema"] == C.SCHEMA_WITNESS == "ionmc-c3-witness-1" and doc["note"] == C.WITNESS_NOTE
    )
    assert doc["ledger_sha256"] == C.C3_LEDGER_SHA256 and doc["a13_hash"] == C.A13_HASH_EXPECTED
    assert set(doc) == {"schema", "code_sha", "utc", "ledger_sha256", "a13_hash", "note"}
    assert not (root / "validation" / "generated" / C.CLOSURE_NAME).exists()  # V7: no closure at S
    # T11: the job-level "already exists" guard is deleted (inert under the real runner, which
    # mounts a fresh, empty validation/generated into every job); the seal side enforces
    # uniqueness (W26 tests)
    out.unlink()  # the fresh mount of the next job
    assert C.cmd_witness() == 0
    assert "inert" in (C.cmd_witness.__doc__ or "")


# --- W24: the second witness at T ---
def test_witness_at_t_is_allowed_once_and_refused_after_seal_witness(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    root = gate_root(tmp_path, monkeypatch)
    monkeypatch.setattr(C, "a13_rule_text_sha256", lambda *_a: C.A13_HASH_EXPECTED)
    (root / C.PLAN_REL).write_text((root / C.PLAN_REL).read_text() + ANS_SUFFIX)
    gen = root / "validation" / "generated"
    assert C.cmd_witness() == 0  # W_S (S-like: no binding committed)
    out = gen / "v3009" / C.WITNESS_SUBDIR / C.WITNESS_NAME
    assert not (gen / C.CLOSURE_NAME).exists()  # V7: W_S declares no closure
    out.unlink()  # a fresh generated tree per job
    (root / C.C3_REL / C.BINDING_NAME).write_text("{}")  # T-like: the binding is committed
    assert C.cmd_witness() == 0  # W_T
    closure_raw = (gen / C.CLOSURE_NAME).read_text()  # V7: W_T declares the closure
    want = {"schema": "ionmc-host-closure-1", "task_id": "V3-009", "shas": [],
            "argv_prefixes": [[D.HOST_PYTHON, C.SELF_REL]], "reason": C.CLOSURE_REASON}  # fmt: skip
    assert closure_raw == json.dumps(want, indent=2, sort_keys=True) + "\n"
    assert len(C.CLOSURE_REASON) <= 500 and "addendum 3" in C.CLOSURE_REASON
    assert C.CLOSURE_PREFIX == C.expected_argv_c3({"cmd": "witness"})[:2]
    assert C.INFRA010_MERGE_SHA == "dd00c1491b01f0857042d349a687bfdeb1081b5c"
    out.unlink()
    manifest = root / C.C3_REL / C.SEAL_MANIFEST_NAME
    manifest.write_text(
        json.dumps({"schema": "x"})
    )  # a manifest without seal_witness: still T-like
    assert C.cmd_witness() == 0
    out.unlink()
    manifest.write_text(json.dumps({"seal_witness": {"run_id": "RUN-x"}}))  # U
    capsys.readouterr()
    with pytest.raises(SystemExit):
        C.cmd_witness()
    assert "seal_witness" in capsys.readouterr().err


# --- A-13 clarification 8: campaign-3 freeze and the `rehearse --gates` pre-flight ---------------
def _current_driver_sha() -> str:
    return hashlib.sha256((SCRIPTS / "v3009_driver.py").read_bytes()).hexdigest()


def test_require_c3_frozen_passes_at_head_and_refuses_tree_or_cap_mismatch(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # FX34: the historical campaign-3 driver pin no longer matches HEAD (positive control only)
    monkeypatch.setattr(C, "C3_DRIVER_SHA256", _current_driver_sha())
    monkeypatch.setattr(D, "git_src_tree", lambda: C.C3_SRC_TREE)
    C.require_c3_frozen("c3 shard")  # the real cap check, the (stubbed) campaign-3 tree
    with monkeypatch.context() as mp:
        mp.setattr(D, "git_src_tree", lambda: "c" * 40)
        with pytest.raises(SystemExit) as exc:
            C.require_c3_frozen("c3 shard")
        assert exc.value.code == 2
    with monkeypatch.context() as mp:
        mp.setattr(D, "frozen_cap", lambda: 5)
        with pytest.raises(SystemExit) as exc:
            C.require_c3_frozen("c3 shard")
        assert exc.value.code == 2
    with monkeypatch.context() as mp:
        mp.setattr(D, "frozen_cap", lambda: None)
        with pytest.raises(SystemExit):
            C.require_c3_frozen("c3 shard")


def test_require_c3_frozen_binds_the_driver_bytes(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(D, "git_src_tree", lambda: C.C3_SRC_TREE)
    monkeypatch.setattr(C, "ROOT", ROOT)
    monkeypatch.setattr(C, "C3_DRIVER_SHA256", _current_driver_sha())
    C.require_c3_frozen("c3 shard")  # positive control: the driver bytes at HEAD
    monkeypatch.setattr(C, "C3_DRIVER_SHA256", "0" * 64)
    with pytest.raises(SystemExit) as exc:
        C.require_c3_frozen("c3 shard")
    assert exc.value.code == 2


def test_require_c3_frozen_refuses_at_head_with_the_real_constants() -> None:
    """FX34 (c): campaign 3 is complete; the historical pins are kept and refuse at HEAD."""
    with pytest.raises(SystemExit) as exc:
        C.require_c3_frozen("c3 shard")
    assert exc.value.code == 2


def test_rehearse_gates_preflight_passes_and_refuses_a_tree_mismatch(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    root = gate_root(tmp_path, monkeypatch)
    (root / C.PLAN_REL).write_text((root / C.PLAN_REL).read_text() + ANS_SUFFIX)
    monkeypatch.setattr(C, "a13_rule_text_sha256", lambda *_a: C.A13_HASH_EXPECTED)
    monkeypatch.setattr(D, "git_src_tree", lambda: C.C3_SRC_TREE)
    drv = root / "validation/scripts/nuclear/v3009_driver.py"
    drv.parent.mkdir(parents=True)
    drv.write_bytes((SCRIPTS / "v3009_driver.py").read_bytes())
    # FX34: the historical campaign-3 driver pin no longer matches HEAD (positive control only)
    monkeypatch.setattr(C, "C3_DRIVER_SHA256", _current_driver_sha())
    built: list[Any] = []
    monkeypatch.setattr(C, "build_eff", lambda p: built.append(p))
    before = sorted(p.relative_to(root) for p in root.rglob("*"))
    assert C.main(["rehearse", "--gates"]) == 0
    assert "gates OK (56 unit plans)" in capsys.readouterr().out
    assert len(built) == 56 and {b["shard"] for b in built} == {0, 1}
    assert sorted(p.relative_to(root) for p in root.rglob("*")) == before  # writes nothing
    monkeypatch.setattr(D, "git_src_tree", lambda: "c" * 40)
    built.clear()
    with pytest.raises(SystemExit) as exc:
        C.main(["rehearse", "--gates"])
    assert exc.value.code == 2 and not built


def test_gates_option_is_a_bare_rehearse_only(monkeypatch: pytest.MonkeyPatch) -> None:
    called: list[str] = []

    def trap(name: str) -> Any:
        def f(*_a: Any, **_k: Any) -> int:
            called.append(name)
            raise AssertionError("must not be called")

        return f

    for h in ("cmd_rehearse_bind", "cmd_seal", "cmd_seal_bind", "cmd_seal_verify", "cmd_rehearse",
              "cmd_run_unit", "cmd_run_parhist", "cmd_witness", "cmd_rehearse_gates"):  # fmt: skip
        monkeypatch.setattr(C, h, trap(h))
    for argv in (
        ["run", "--unit", "c3-case22-B", "--gates"],
        ["seeds", "--gates"],
        ["seal", "--gates"],
        ["witness", "--gates"],
        ["rehearse", "--gates", "--bind"],
        ["rehearse", "--gates", "--verify"],
        ["rehearse", "--gates", "--unit", "c3-case22-B"],
        ["rehearse", "--gates", "--par-hist"],
        ["rehearse", "--gates", "--case", "he150"],
        ["rehearse", "--gates", "--arm", "B"],
        ["rehearse", "--gates", "--out", "x"],
        ["rehearse", "--gates", "--out", str(C.ROOT / C.C3_REL)],  # the canonical default path
        ["rehearse", "--gates", "--gates"],
        ["rehearse", "--gates", "--generated", "x"],
        ["rehearse", "--gates", "--host-records", "x"],
        ["rehearse", "--gates", "--ci-json", "x"],
        ["rehearse", "--gates", "--parhist-log", "x"],
        ["rehearse", "--gates", "--val-json", "x"],
        ["rehearse", "--gates", "--probe-unit", "c3-case24-B"],
        ["seal", "--probe-unit", "c3-case24-B"],
        ["seal", "--verify", "--probe-unit", "c3-case24-B"],
        ["rehearse", "--bind", "--probe-unit", "c3-case24-B"],
        ["rehearse", "--probe-unit", "c3-case24-B"],
        ["run", "--unit", "c3-case22-B", "--probe-unit", "c3-case24-B"],
        ["witness", "--probe-unit", "c3-case24-B"],
        ["seeds", "--probe-unit", "c3-case24-B"],
        ["predicates", "--probe-unit", "c3-case24-B"],
    ):
        with pytest.raises(SystemExit) as exc:
            C.main(argv)
        assert exc.value.code == 2, argv
    assert called == []
