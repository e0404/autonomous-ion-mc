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


OLD, T, P3, U, R, N, B, CODE, HEAD = (
    sha(n) for n in ("old", "T", "P3", "U", "review-head", "note", "bundles", "code", "head")
)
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
        chain = [OLD, T, P3, U, R, N, B, CODE, HEAD]
        self.parent_of: dict[str, list[str]] = {
            c: [p] for p, c in zip(chain, chain[1:], strict=False)
        }
        self.parent_of[OLD] = []
        self.adds: dict[str, list[str]] = {REC.C3_SEAL_MANIFEST_REL: [U]}
        for path in [REC.FROZEN_C3_REL, *bundle_paths()]:
            self.adds[path] = [B]
        self.touches: dict[str, set[str]] = {OLD: {REC.PLAN_REL}, N: {REC.PLAN_REL}}
        self.over: dict[tuple[str, str], bytes] = {}
        self.plan_at: dict[str, bytes] = {c: PLAN_OLD.encode() for c in (OLD, T, P3, U, R)}
        self.seal_manifest = SEAL_MANIFEST3

    def blob(self, rev: str, path: str) -> bytes:
        if (rev, path) in self.over:
            return self.over[(rev, path)]
        if path == REC.PLAN_REL:
            return self.plan_at.get(rev, PLAN3.encode())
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

    def adders(self, rev: str, path: str) -> list[str]:
        return [c for c in self.adds.get(path, []) if self.is_ancestor(c, rev)]

    def touching(self, rev: str, specs: list[str]) -> list[str]:
        return [
            c
            for c, paths in self.touches.items()
            if self.is_ancestor(c, rev) and any(fnmatch.fnmatch(p, s) for p in paths for s in specs)
        ]

    def git(self) -> Any:
        return REC.Git(
            self.blob, self.blob_id, self.rev_parse, self.is_ancestor,
            self.parents, self.adders, self.touching,
        )  # fmt: skip
