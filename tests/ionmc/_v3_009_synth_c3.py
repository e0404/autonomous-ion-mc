"""Campaign-3 synthetic world of the V3-009 records tests: a fake git graph (T, P3, U, review head,
seal-note commit, bundle commit, code, HEAD), the campaign-3 seal note and seal manifest, built on
``_v3_009_synth.py`` (shared, unchanged apart from two additive ``make_run`` keywords). The real
committed c3 bundles and frozen manifest are read only. Not a clinical claim."""

from __future__ import annotations

import fnmatch
import hashlib
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent


def _mod(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


S = _mod("_v3009_synth_for_c3", HERE / "_v3_009_synth.py")
REC, ROOT, TRUST, TRUST_FILE, FakeGit = S.REC, S.ROOT, S.TRUST, S.TRUST_FILE, S.FakeGit
FROZEN_C3 = (ROOT / REC.FROZEN_C3_REL).read_bytes()


def sha(name: str) -> str:
    return hashlib.sha1(name.encode()).hexdigest()


OLD, T, P3, U, R, N, B, PRE, CODE, HEAD = (
    sha(n)
    for n in ("old", "T", "P3", "U", "review-head", "note", "bundles", "pre-run", "code", "head")
)  # CODE is the designated run HEAD: the plan-only commit (parent PRE) that adds the run-head note
EVID = sha("S")
REVIEW_ID = "REVIEW-" + "ab12" * 8
VAL_ID = "VAL-20261225-053651-77A645"
NOTE3 = {
    "campaign": 3, "evidence_sha": EVID, "sealing_head_sha": T, "seal_manifest_commit": U,
    "seal_review_id": REVIEW_ID, "seal_review_head": R, "validation_id": VAL_ID,
}  # fmt: skip
SEAL_MANIFEST3 = json.dumps(
    {"seal_sha": P3, "bind_sha": T, "evidence_sha": EVID, "h1_caveat": REC._c3_module().H1_CAVEAT}
).encode()
PLAN_OLD = S.PLAN2
PLAN3 = PLAN_OLD + "campaign 3\n```json\n" + json.dumps(NOTE3) + "\n```\n"
RUN_ORDER = [list(x) for x in REC.RUN_ORDER_C3]


def run_head_note(**kw: Any) -> dict[str, Any]:
    return {"campaign": 3, "kind": "run-head-note", "order": RUN_ORDER, "parent_sha": PRE} | kw


def with_note(plan: str, *notes: dict[str, Any]) -> str:
    return plan + "".join(
        "run head\n```json\n" + json.dumps(n, sort_keys=True) + "\n```\n" for n in notes
    )


PLAN3R = with_note(PLAN3, run_head_note())


def bundle_paths() -> list[str]:
    man = json.loads(FROZEN_C3)
    return [
        f"{REC.BUNDLES_REL}/{b}/{f}"
        for b in sorted(man["bundles"])
        for f in ("case.json", "input.txt")
    ]


class FakeGit3:
    """A synthetic campaign-3 history: OLD (plan with notes 1, 2) -> T -> P3 -> U (adds the seal
    manifest) -> R (review head) -> N (adds note 3 to the plan) -> B (adds the c3 bundles and
    frozen manifest) -> CODE -> HEAD. ``parent_of``, ``adds`` and ``touches`` are editable."""

    def __init__(self) -> None:
        chain = [OLD, T, P3, U, R, N, B, PRE, CODE, HEAD]
        self.parent_of: dict[str, list[str]] = {
            c: [p] for p, c in zip(chain, chain[1:], strict=False)
        }
        self.parent_of[OLD] = []
        self.adds: dict[str, list[str]] = {REC.C3_SEAL_MANIFEST_REL: [U]}
        for path in [REC.FROZEN_C3_REL, *bundle_paths()]:
            self.adds[path] = [B]
        self.touches: dict[str, set[str]] = {
            OLD: {REC.PLAN_REL},
            N: {REC.PLAN_REL},
            CODE: {REC.PLAN_REL},
        }
        self.over: dict[tuple[str, str], bytes] = {}
        self.plan_at: dict[str, bytes] = {c: PLAN_OLD.encode() for c in (OLD, T, P3, U, R)}
        self.plan_at |= {
            c: PLAN3.encode() for c in (N, B, PRE)
        }  # CODE and HEAD: PLAN3R (the default)
        self.seal_manifest = SEAL_MANIFEST3
        self.no_plan: set[str] = set()  # commits at which the plan file does not exist
        self.unreadable_plan: set[str] = set()  # commits at which reading the plan fails otherwise

    def blob(self, rev: str, path: str) -> bytes:
        if (rev, path) in self.over:
            return self.over[(rev, path)]
        if path == REC.PLAN_REL:
            if self.rev_parse(rev) in self.no_plan:  # as default_git's blob: MissingPath
                raise REC.MissingPath(f"{path} does not exist at {rev}")
            if self.rev_parse(rev) in self.unreadable_plan:  # any other git read failure
                raise REC.RecordsError(f"{path} is not readable at {rev}: corrupt object")
            return self.plan_at.get(self.rev_parse(rev), PLAN3R.encode())
        fixed = {
            REC.C3_SEAL_MANIFEST_REL: self.seal_manifest,
            REC.FROZEN_C3_REL: FROZEN_C3,
            REC.TRUST_REL: TRUST_FILE,
        }
        return fixed[path] if path in fixed else (ROOT / path).read_bytes()

    def blob_id(self, rev: str, path: str) -> str:
        return hashlib.sha1(self.blob(rev, path)).hexdigest()

    def rev_parse(self, rev: str) -> str:
        return HEAD if rev == "HEAD" else rev

    def parents(self, rev: str) -> list[str]:
        return list(self.parent_of[self.rev_parse(rev)])

    def is_ancestor(self, a: str, b: str) -> bool:
        a, b = self.rev_parse(a), self.rev_parse(b)
        todo, seen = [b], set()
        while todo:
            c = todo.pop()
            if c == a:
                return True
            if c not in seen:
                seen.add(c)
                todo.extend(self.parent_of.get(c, []))
        return False

    def reachable(self, rev: str) -> set[str]:
        todo, seen = [self.rev_parse(rev)], set()
        while todo:
            c = todo.pop()
            if c not in seen:
                seen.add(c)
                todo.extend(self.parent_of.get(c, []))
        return seen

    def rev_list(self, head: str, base: str) -> list[str]:
        return sorted(self.reachable(head) - self.reachable(base))

    def adders(self, rev: str, path: str) -> list[str]:
        return [c for c in self.adds.get(path, []) if self.is_ancestor(c, rev)]

    def touching(self, rev: str, specs: list[str]) -> list[str]:
        return [
            c
            for c, paths in self.touches.items()
            if self.is_ancestor(c, rev) and any(fnmatch.fnmatch(p, s) for p in paths for s in specs)
        ]

    def set_plan(self, text: str) -> None:
        """The plan at the run head and at HEAD."""
        self.plan_at[CODE] = self.plan_at[HEAD] = text.encode()

    def changed(self, rev: str) -> list[str]:
        return sorted(self.touches.get(self.rev_parse(rev), set()))

    def git(self) -> Any:
        return REC.Git(
            self.blob, self.blob_id, self.rev_parse, self.is_ancestor,
            self.parents, self.adders, self.touching, self.changed, self.rev_list,
        )  # fmt: skip
