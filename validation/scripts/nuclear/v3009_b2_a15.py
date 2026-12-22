"""V3-009 amendment A-15 (disposition of the A-14 FIRED row: H1-12C FIRED and uncorrected), item (7).

Subcommand ``disposition --review-id REVIEW-<32 hex>`` writes the write-once hold-disposition record
``c3/hold-disposition.json`` (``no_model_change``) bound to the A-15 section.  The A-14 writer
(``v3009_b2_a14.py disposition``) refuses FIRED rows by design and is untouched.  Fail closed: exit 2
with a one-line reason.  (12C only; 4He and 16O NOT_EVALUABLE.)  Not a clinical claim.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import re
import subprocess
import sys
from collections.abc import Sequence
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PLAN_REL = "validation/plans/v3-009-acceptance.md"
A14_REL = "validation/results/nuclear/v3-009/b2-a14"
A15_HEADING = (
    "### Amendment A-15 — disposition of the A-14 FIRED row: H1-12C FIRED and uncorrected (2026-12-22)"
)
A15_SEARCH_RECORD_REL = "validation/plans/v3-009-a15-source-search.md"
A15_SEARCH_RECORD_SHA256 = "70d7f3ab0f6b40de76dd8ae730d4f5570b3e8be1f076bb32ec6f964eb11f3363"
A14_RECORD_SHA256 = {
    "d1-a14.json": "45d8d16d5cb8732cad585fb3a8d1b6de719a5cb70c69925602c6b0e52229641a",
    "d2-a14.json": "877b884485a9e392e364c6fc261c0e91c47bd019a0e0477cce6b459873b6f842",
    "triggers-a14.json": "e404d02d26cbe08edb79233c1f51ddce3d915d855a22aabff59ca2cb585793d2",
}
RESPONSE_SHA256 = "68364ca3c4b37b16f4ef4d2dbc4089c978a52b3e590e44a3bcf21ed08225a537"
STATUS_LITERAL = "A-15 condition (ii)"
TEMPLATE_LITERAL = "A-13 item (13) hold cleared"
REVIEW_ID_RE = re.compile(r"REVIEW-[0-9a-f]{32}")


def _load_by_path(name: str, path: Path) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


C3 = _load_by_path("v3009_c3", HERE / "v3009_c3.py")
A14 = _load_by_path("v3009_b2_a14", HERE / "v3009_b2_a14.py")

# canonical locations (module globals; tests patch them)
RECORDS_DIR = ROOT / A14_REL
SEARCH_RECORD_PATH = ROOT / A15_SEARCH_RECORD_REL
RESPONSE_PATH = ROOT / C3.HOLD_RESPONSE_REL
HOLD_FILE_DEFAULT = ROOT / C3.HOLD_DISPOSITION_REL


def refuse(msg: str) -> SystemExit:
    print(f"refused: {msg}", file=sys.stderr)
    return SystemExit(2)


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def utc_now() -> str:
    return datetime.now(UTC).isoformat(timespec="seconds").replace("+00:00", "Z")


def dumps(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def git_porcelain() -> str:
    r = subprocess.run(["git", "status", "--porcelain"], cwd=ROOT, capture_output=True, text=True, check=False)
    if r.returncode != 0:
        raise refuse(f"git status failed: {r.stderr.strip()}")
    return r.stdout


def _status_lines(plan_text: str) -> list[str]:
    return [ln for ln in plan_text.splitlines() if ln.startswith("- 2026-12-")]


def _template_lines(section: bytes) -> list[str]:
    return [ln for ln in section.decode("utf-8").splitlines()
            if ln[:1].isspace() and TEMPLATE_LITERAL in ln]  # fmt: skip


def _check_records(plan_text: str, records_dir: Path) -> dict[str, Any]:
    status = [ln for ln in plan_text.splitlines() if ln.startswith("- ") and "A-14 results recorded" in ln]
    if len(status) != 1:
        raise refuse(f"{len(status)} 'A-14 results recorded' Status entries in the plan (one is required)")
    raw: dict[str, bytes] = {}
    for name, want in A14_RECORD_SHA256.items():
        if want not in status[0]:
            raise refuse(f"{name} sha256 is not in the A-14 results Status entry")
        p = records_dir / name
        if not p.is_file():
            raise refuse(f"{p} is missing")
        raw[name] = p.read_bytes()
        if sha256_bytes(raw[name]) != want:
            raise refuse(f"{name} differs from its recorded sha256")
    trg = json.loads(raw["triggers-a14.json"])
    try:
        derived = A14._finite_or_none(A14.outcomes(trg["nodes_d1"], trg["nodes_d2"]))
    except (KeyError, TypeError, ValueError):
        raise refuse("triggers-a14.json nodes cannot be re-derived") from None
    for k in ("per_hypothesis_projectile", "hypothesis_status", "h5_reading_c11"):
        if trg.get(k) != derived[k]:
            raise refuse(f"recorded {k} differs from the outcomes re-derived from the recorded nodes")
    per = derived["per_hypothesis_projectile"]
    if per["H1"]["C"]["outcome"] != "FIRED" or per["H2"]["C"]["outcome"] != "NOT_FIRED":
        raise refuse("the 12C row is not (H1 FIRED, H2 NOT_FIRED)")
    return dict(trg)


def disposition(review_id: str, plan: Path, out: Path | None = None, hold_file: Path | None = None,
                *, allow_dirty: bool = False) -> dict[str, Any]:  # fmt: skip
    """A-15 (7).  ``allow_dirty`` exists for synthetic tests only (never a CLI option)."""
    out = out if out is not None else RECORDS_DIR
    hold_file = hold_file if hold_file is not None else HOLD_FILE_DEFAULT
    if not REVIEW_ID_RE.fullmatch(review_id):
        raise refuse("review id is not REVIEW-<32 hex>")
    plan_text = plan.read_text(encoding="utf-8")
    _check_records(plan_text, out)
    section = C3.plan_section_bytes(plan_text, A15_HEADING)
    if section is None or plan_text.count(A15_HEADING) != 1:
        raise refuse("the A-15 heading is not exactly once in the plan")
    if A15_SEARCH_RECORD_SHA256 not in section.decode("utf-8"):
        raise refuse("the A-15 section does not print the search-record sha256")
    if not SEARCH_RECORD_PATH.is_file() or sha256_bytes(SEARCH_RECORD_PATH.read_bytes()) != A15_SEARCH_RECORD_SHA256:
        raise refuse("the committed A-15 search record differs from its recorded sha256")
    tmpl = _template_lines(section)
    if len(tmpl) != 1 or "H1-12C" not in tmpl[0] or "uncorrected" not in tmpl[0]:
        raise refuse("the A-15 (8) (b) marker template lacks 'H1-12C' or 'uncorrected'")
    rev = [ln for ln in _status_lines(plan_text) if STATUS_LITERAL in ln and review_id in ln]
    if len(rev) != 1:
        raise refuse(f"{len(rev)} Status lines with '{STATUS_LITERAL}' and the review id (exactly one is required)")
    if not RESPONSE_PATH.is_file() or sha256_bytes(RESPONSE_PATH.read_bytes()) != RESPONSE_SHA256:
        raise refuse("the committed IR response.json differs from the recorded response sha256")
    if not allow_dirty and git_porcelain().strip():
        raise refuse("working tree is not clean")
    if hold_file.exists():
        raise refuse(f"{hold_file} exists (written once)")
    rec = {"schema": C3.SCHEMA_HOLD_DISPOSITION, "request_id": C3.HOLD_IR, "response_sha256": RESPONSE_SHA256,
           "disposition": "no_model_change", "amendment_heading": A15_HEADING,
           "amendment_text_sha256": sha256_bytes(section), "review_id": review_id,
           "recorded_at_utc": utc_now()}  # fmt: skip
    blob = dumps(rec).encode("utf-8")
    C3.hold_disposition_load(blob)
    hold_file.parent.mkdir(parents=True, exist_ok=True)
    tmp = hold_file.with_name(hold_file.name + ".tmp")
    tmp.write_bytes(blob)
    tmp.replace(hold_file)
    print(f"hold-disposition.json sha256 {sha256_bytes(blob)}")
    return rec


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0] if __doc__ else "")
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("disposition")
    d.add_argument("--review-id", required=True)
    d.add_argument("--plan", type=Path, default=ROOT / PLAN_REL)
    d.add_argument("--out", type=Path, default=None)
    d.add_argument("--hold-file", type=Path, default=None)
    a = ap.parse_args(argv)
    rec = disposition(a.review_id, a.plan, a.out, a.hold_file)
    print(f"disposition written: {rec['disposition']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
