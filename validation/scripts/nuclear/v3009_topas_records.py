"""V3-009 S8a: committed, aggregates-only TOPAS evidence records (plan B.3/B.7/C/G; REG-4).

``build`` binds every TOPAS run of the evidence set to its signed run record, the committed frozen
bundles and the sealed code, then writes (under ``validation/results/nuclear/v3-009/topas/``) the
run records, the per-case combined observables (``v3009_topas_io.combine_parts``), a summary and
an index; ``check`` regenerates and compares byte for byte; ``pfilt`` records the P-FILT smoke
consistency. Fails closed (``RecordsError``, nonzero exit, no partial output) on ANY binding
failure. No ionmc quantity is read or compared here (grading is S8b). Not a clinical claim.

Run binding (per run, mirroring ``r2_io.load_run``): signed record (``reference-runner``) verified
against the committed trust file at HEAD with the run's own run id / code_sha / configuration_id;
engine ``topas``, task ``v3-009``, succeeded, exit 0, not timed out, no missing outputs;
``configuration_id`` = digest of ``request.json`` and ``request_sha256`` = sha256 of its bytes;
``output_files_sha256`` / ``output_count`` recomputed from the files on disk under ``work/``
(``common.digest(common.inventory(work))``); ``work/case.json`` and ``work/input.txt`` equal the
committed bundle files at HEAD and the frozen-manifest entries; the request names the same case,
histories, seed (20907000 + 100 part + case), code_sha and is not dirty; ``code_sha`` descends
from the seal-manifest commit; the seal manifest blob at it equals that of the seal commit itself and
the frozen-bundle manifest blob equals that at HEAD (it post-dates the seal commit). Seal 2 replaced
the manifest at HEAD on 2026-12-15; campaign-1 runs bind to the sealed blob at their seal commit."""

from __future__ import annotations

import argparse
import contextlib
import datetime
import hashlib
import importlib
import importlib.util
import io
import json
import os
import pwd
import re
import secrets
import shlex
import stat
import subprocess
import sys
import tempfile
from collections.abc import Callable, Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Any, NamedTuple, TypeVar

CACHE_REL = ".ionmc-cache/ionmc-data"  # worktree data cache (clarification 14 (b)(1)(2))


def bootstrap_env(root: Path) -> dict[str, str]:
    """The data-cache environment of the records builder (A-13 clarification 14 (b)(1)): the worktree
    data cache and the require-data flag, the same two assignments as the bootstrap of ``v3009_c3.py``."""
    return {"IONMC_CACHE_DIR": str(root / CACHE_REL), "IONMC_REQUIRE_DATA": "1"}


if __name__ == "__main__":  # before any ionmc / v3009_* import (those are lazy, see ``_modules``)
    os.environ.update(bootstrap_env(Path(__file__).resolve().parents[3]))

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
# corrections 12 (2), 13 (2), 14 (2), 15 (4): the chain is checked up to the effective user's home
# directory, taken from the password database (not the HOME variable), and its parent. It is looked
# up only when the campaign-3 destination is inspected (``_anchor``); tests set DEST_ANCHOR.
DEST_ANCHOR: Path | None = None
DEST_ROOT: Path = ROOT  # correction 14 (3): --out lies inside the repository root
# correction 17 (2): host-side attestation by the operator, IR-20261229-142345-CE7221, 2026-12-29
ANCHOR_PARENT_ATTESTED: dict[str, int | str] = {
    "path": "/home", "dev": 2096, "ino": 16386, "uid": 0, "mode": 0o755,
}  # fmt: skip
ANCHOR_HOST_ATTESTED: dict[str, int | str] = {  # for the record only
    "path": "/home/wahln", "dev": 2096, "ino": 40999, "uid": 1000, "mode": 0o750,
}  # fmt: skip
ATTESTATION_REQUEST = "IR-20261229-142345-CE7221"
RESULTS_REL = "validation/results/nuclear/v3-009"
OUT_REL = f"{RESULTS_REL}/topas"
SEAL_MANIFEST_REL = f"{RESULTS_REL}/seal-manifest.json"
OUT_C2_REL = f"{RESULTS_REL}/topas-c2"
FROZEN_REL = f"{RESULTS_REL}/topas-frozen-bundles.json"
FROZEN_C2_REL = f"{RESULTS_REL}/topas-frozen-bundles-c2.json"
FROZEN_C3_REL = f"{RESULTS_REL}/topas-frozen-bundles-c3.json"
OUT_C3_REL = f"{RESULTS_REL}/topas-c3"
C3_SEAL_MANIFEST_REL = f"{RESULTS_REL}/c3/seal-manifest.json"
PLAN_REL = "validation/plans/v3-009-acceptance.md"
TRUST_REL = "infrastructure/keys/trusted_attestation_keys.json"
BUNDLES_REL = "validation/reference_cases/topas"
INDEX_SCHEMA = "ionmc-v3009-topas-records-index-1"
CASE_SCHEMA = "ionmc-v3009-topas-case-1"
INDEX_SCHEMA_C2 = "ionmc-v3009-topas-records-index-c2-1"
SUMMARY_SCHEMA_C2 = "ionmc-v3009-topas-summary-c2-1"
PA_SMOKE_SCHEMA = "ionmc-v3009-topas-pa-smoke-1"
MANIFEST_SCHEMA_C2 = "ionmc-v3009-topas-frozen-bundles-c2-1"
# campaign 2 (amendment A-7(iv)): blind cases 16-21 parts 0-3, report-only THIN re-runs of 11-13
# parts 4-7, one non-evidence PA smoke (case 11 part 13, 1000 histories)
C2_BLIND_CASES = (16, 17, 18, 19, 20, 21)
C2_BLIND_THIN = (19, 20, 21)
C2_REPORT_ONLY_CASES = (11, 12, 13)
C2_REPORT_ONLY_PARTS = (4, 5, 6, 7)
C2_SMOKE = (11, 13)
C2_SMOKE_HISTORIES = 1000
# campaign 3 (amendment A-13 item (4)): blind cases 22-27 parts 0-3; the (ion, MeV/u) table is the
# bundle generator's (gen_v3009_topas_bundles.C3_CASES), not repeated here
C3_CASES = (22, 23, 24, 25, 26, 27)
C3_THIN = (25, 26, 27)
C3_PARTS = (0, 1, 2, 3)
# the STOP labels of A-13 clarification 12 (d): a clarification 6 (b) refusal (code_sha ancestry or
# descent, seal-manifest blob, request input hashes vs the frozen manifest, seal-note topology) is
# STOP_C3; every other campaign-3 builder refusal is the item (15) STOP, STOP_REF
STOP_C3 = "TOPAS bundle or run before the seal"
STOP_REF = "REF infrastructure failure"
C3_REL = f"{RESULTS_REL}/c3"
C3_LEDGER_REL = f"{C3_REL}/seed-ledger-c3.json"
C3_GPU = False  # frozen run settings of clarification 12 (d), enforced in the signed request.json
C3_TIMEOUT_SECONDS = 1800
REF_CAP_S = 36000  # clarification 12 (d): summed REF duration of all attempts, 10 h (item (15) STOP)
INDEX_SCHEMA_C3 = "ionmc-v3009-topas-records-index-c3-1"
SUMMARY_SCHEMA_C3 = "ionmc-v3009-topas-summary-c3-1"
SEAL_OUTCOME_SCHEMA_C3 = "ionmc-v3009-topas-c3-seal-outcome-1"
SEED_BINDING_SCHEMA_C3 = "ionmc-v3009-topas-c3-seed-binding-1"
REFUSAL_SCHEMA_C3 = "ionmc-v3009-topas-c3-refusal-1"
DIGEST_ONLY_MARK = "[digest-only, not rebuilt]"
EVIDENCE_PARTS = (0, 1, 2, 3)
EVIDENCE_HISTORIES = 5000
THIN_CASES = (11, 12, 13)
PFILT = (4, 12)
SEAL_KEYS = (
    "evidence_sha",
    "sealing_head_sha",
    "seal_manifest_commit",
    "seal_review_id",
    "seal_review_head",
    "validation_id",
)


class RecordsError(ValueError):
    """A binding or structure check failed (fail closed; nothing is written)."""


class MissingPath(RecordsError):
    """A path does not exist at a commit (the one git read failure that the run-head-note scan may
    treat as "no plan, no note"; every other read failure propagates as a refusal)."""


class Git(NamedTuple):
    """The git lookups (injectable in tests)."""

    blob: Callable[[str, str], bytes]  # (rev, path) -> bytes
    blob_id: Callable[[str, str], str]  # (rev, path) -> object id
    rev_parse: Callable[[str], str]
    is_ancestor: Callable[[str, str], bool]
    # campaign 3 only (None refuses campaign 3): the parents of a commit; the commits in rev's
    # history that ADD a path; the commits reachable from rev that touch any of the pathspecs
    parents: Callable[[str], list[str]] | None = None
    adders: Callable[[str, str], list[str]] | None = None
    touching: Callable[[str, list[str]], list[str]] | None = None
    # the paths a commit changes (run-head note resolution: the note commit touches only the plan)
    changed: Callable[[str], list[str]] | None = None
    # the SHAs of every commit reachable from ``head`` and not from ``base`` (all parents, merges included)
    rev_list: Callable[[str, str], list[str]] | None = None


def default_git(root: Path = ROOT) -> Git:
    def run(*a: str) -> subprocess.CompletedProcess[bytes]:
        return subprocess.run(["git", *a], cwd=root, capture_output=True, check=False)

    def blob(rev: str, path: str) -> bytes:
        r = run("show", f"{rev}:{path}")
        if r.returncode:
            probe = run("ls-tree", rev, "--", path)  # exit 0 and no entry: the path is absent at rev
            if probe.returncode == 0 and not probe.stdout.strip():
                raise MissingPath(f"{path} does not exist at {rev}")
            err = r.stderr.decode(errors="replace").strip()
            raise RecordsError(f"{path} is not readable at {rev}: {err}")
        return r.stdout

    def blob_id(rev: str, path: str) -> str:
        r = run("rev-parse", f"{rev}:{path}")
        if r.returncode:
            raise RecordsError(f"{path} has no blob at {rev}")
        return r.stdout.decode().strip()

    def rev_parse(rev: str) -> str:
        r = run("rev-parse", "--verify", f"{rev}^{{commit}}")
        if r.returncode:
            raise RecordsError(f"unknown commit {rev}")
        return r.stdout.decode().strip()

    def is_ancestor(a: str, b: str) -> bool:
        return run("merge-base", "--is-ancestor", a, b).returncode == 0

    def parents(rev: str) -> list[str]:
        r = run("rev-list", "--parents", "-n", "1", rev)
        if r.returncode:
            raise RecordsError(f"unknown commit {rev}")
        return r.stdout.decode().split()[1:]

    def adders(rev: str, path: str) -> list[str]:
        r = run("log", "--full-history", "--diff-filter=A", "--format=%H", rev, "--", path)
        if r.returncode:
            raise RecordsError(f"git log failed for {path} at {rev}")
        return r.stdout.decode().split()

    def touching(rev: str, specs: list[str]) -> list[str]:
        r = run("log", "--full-history", "--format=%H", rev, "--", *specs)
        if r.returncode:
            raise RecordsError(f"git log failed for {specs} at {rev}")
        return r.stdout.decode().split()

    def changed(rev: str) -> list[str]:
        r = run("diff-tree", "--no-commit-id", "--name-only", "-r", "--root", rev)
        if r.returncode:
            raise RecordsError(f"git diff-tree failed for {rev}")
        return r.stdout.decode().split("\n")[:-1] if r.stdout else []

    def rev_list(head: str, base: str) -> list[str]:
        r = run("rev-list", head, f"^{base}")
        if r.returncode:
            raise RecordsError(f"git rev-list failed for {head} ^{base}")
        return r.stdout.decode().split()

    return Git(blob, blob_id, rev_parse, is_ancestor, parents, adders, touching, changed, rev_list)


def _load(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


_MODS: dict[Path, tuple[Any, Any, Any, Any]] = {}


def _modules(root: Path) -> tuple[Any, Any, Any, Any]:
    """(common, reference_run_records, topas_io, bundle generator) of the repository root."""
    if root not in _MODS:
        if str(root) not in sys.path:
            sys.path.insert(0, str(root))
        from infrastructure.experiment_v3 import common  # noqa: PLC0415
        from infrastructure.validation import reference_run_records as rrr  # noqa: PLC0415

        nuc = root / "validation/scripts/nuclear"
        io = _load("_v3009_topas_io_rec", nuc / "v3009_topas_io.py")
        gen = _load("_gen_v3009_topas_rec", nuc / "gen_v3009_topas_bundles.py")
        _MODS[root] = (common, rrr, io, gen)
    return _MODS[root]


def pinned_trust(git: Git) -> dict[str, dict[str, str]]:
    data = json.loads(git.blob("HEAD", TRUST_REL))
    return {s: {e["key_id"]: e["public_key"] for e in ents} for s, ents in data.items()}


def parse_seal_note(plan_text: str, campaign: int = 1) -> dict[str, Any]:
    """The fenced ```json seal note of the plan for ``campaign`` (1, 2 or 3).

    Candidates are the blocks that parse to a dict with ``seal_manifest_commit``; a candidate's
    campaign is ``d.get("campaign", 1)``. Campaign 1 carries exactly ``SEAL_KEYS``; campaigns 2
    and 3 exactly ``SEAL_KEYS`` plus ``campaign`` (A-13 clarification 12 (b): the campaign-3 note
    carries the campaign-2 keys; its field semantics are those of clarification 12 (a))."""
    cands = []
    for chunk in plan_text.split("```json")[1:]:
        body = chunk.split("```", 1)[0]
        try:
            d = json.loads(body)
        except ValueError:
            continue
        if isinstance(d, dict) and "seal_manifest_commit" in d:
            c = d.get("campaign", 1)
            if not isinstance(c, int) or isinstance(c, bool) or c not in (1, 2, 3):
                raise RecordsError(f"the seal note campaign must be 1, 2 or 3, got {c!r}")
            cands.append((c, d))
    found = [d for c, d in cands if c == campaign]
    if len(found) != 1:
        raise RecordsError(
            f"expected exactly one seal note for campaign {campaign}, found {len(found)}"
        )
    note = found[0]
    keys = set(SEAL_KEYS) | ({"campaign"} if campaign in (2, 3) else set())
    if set(note) != keys:
        raise RecordsError(f"the campaign-{campaign} seal note must carry exactly the keys {sorted(keys)}")
    if any(not isinstance(note[k], str) for k in SEAL_KEYS):
        raise RecordsError(f"the seal note must carry the string keys {SEAL_KEYS}")
    out: dict[str, Any] = {k: note[k] for k in SEAL_KEYS}
    if campaign in (2, 3):
        out["campaign"] = campaign
    return out


_HEX40 = re.compile(r"[0-9a-f]{40}")
_REVIEW_ID = re.compile(r"REVIEW-[0-9a-f]{32}")
_VALIDATION_ID = re.compile(r"VAL-\d{8}-\d{6}-[0-9A-F]{6}")


def _seal_note_commit_c3(git: Git, head: str) -> str:
    """The seal-note commit C (A-13 clarification 12, decision D-4): the unique commit of the
    plan's history at ``head`` whose plan blob parses as the campaign-3 note while its parent's
    does not."""
    assert git.parents is not None and git.touching is not None

    def parses(rev: str) -> bool:
        # fail closed (clarification 14, dated correction): only an absent plan or a plan that
        # ``parse_seal_note`` rejects is "does not parse"; any other read or decode failure propagates
        try:
            raw = git.blob(rev, PLAN_REL)
        except MissingPath:
            return False
        try:
            text = raw.decode()
        except UnicodeDecodeError as exc:
            raise RecordsError(f"plan blob at {rev} is not valid UTF-8") from exc
        try:
            parse_seal_note(text, 3)
        except RecordsError:
            return False
        return True

    found = []
    for c in git.touching(head, [PLAN_REL]):
        par = git.parents(c)
        if parses(c) and not (par and parses(par[0])):
            found.append(c)
    if len(found) != 1:
        raise RecordsError(f"expected exactly one seal-note commit for campaign 3, found {len(found)}")
    return found[0]


def verify_seal_c3(seal: dict[str, Any], git: Git, head: str = "HEAD") -> dict[str, Any]:
    """The campaign-3 seal topology (A-13 clarifications 6 (a), 12 (a)(b)); raises ``RecordsError``
    (message with the STOP label ``STOP_C3``) or returns the commits.

    Order: note field formats; U = ``seal_manifest_commit`` is the unique adder of the c3 seal
    manifest in ``head``'s history; the sole parent of U is the manifest ``seal_sha`` (P3); the
    note ``sealing_head_sha`` is the manifest ``bind_sha`` (T); ``evidence_sha`` is S; U is an
    ancestor of ``seal_review_head``; no commit reachable from U touches a c3 bundle or the c3
    frozen manifest; the c3 frozen manifest and every c3 bundle file were added by commits
    descending from the seal-note commit C. The builder does not resolve ``seal_review_id`` or
    ``validation_id`` (no such API here): that is the manual Status-line check of clause 12 (b);
    only their format is checked."""
    if git.parents is None or git.adders is None or git.touching is None:
        raise RecordsError(f"{STOP_C3}: the git lookups parents/adders/touching are required")

    def need(cond: bool, msg: str) -> None:
        if not cond:
            raise RecordsError(f"{STOP_C3}: {msg}")

    for k in ("evidence_sha", "sealing_head_sha", "seal_manifest_commit", "seal_review_head"):
        need(bool(_HEX40.fullmatch(str(seal.get(k)))), f"seal note {k} is not a 40-hex commit id")
    need(bool(_REVIEW_ID.fullmatch(str(seal.get("seal_review_id")))), "seal_review_id format")
    need(bool(_VALIDATION_ID.fullmatch(str(seal.get("validation_id")))), "validation_id format")
    u = git.rev_parse(seal["seal_manifest_commit"])
    need(git.adders(head, C3_SEAL_MANIFEST_REL) == [u], "U is not the unique adder of the c3 seal manifest")
    raw = git.blob(u, C3_SEAL_MANIFEST_REL)
    sm = json.loads(raw)
    for k in ("seal_sha", "bind_sha", "evidence_sha"):
        need(isinstance(sm.get(k), str), f"seal manifest lacks {k}")
    need(git.parents(u) == [sm["seal_sha"]], "the sole parent of U is not the manifest seal_sha (P3)")
    need(seal["sealing_head_sha"] == sm["bind_sha"], "note sealing_head_sha != manifest bind_sha (T)")
    need(seal["evidence_sha"] == sm["evidence_sha"], "note evidence_sha != manifest evidence_sha (S)")
    need(git.is_ancestor(u, seal["seal_review_head"]), "U is not an ancestor of seal_review_head")
    specs = [f"{BUNDLES_REL}/v3009c3-*", FROZEN_C3_REL]
    need(git.touching(u, specs) == [], "a commit reachable from U touches a c3 bundle or manifest")
    note_c = _seal_note_commit_c3(git, head)
    frozen = json.loads(git.blob(head, FROZEN_C3_REL))
    paths = [FROZEN_C3_REL] + [
        f"{BUNDLES_REL}/{b}/{f}" for b in sorted(frozen["bundles"]) for f in ("case.json", "input.txt")
    ]
    for path in paths:
        add = git.adders(head, path)
        need(len(add) >= 1, f"{path} has no adding commit")
        for x in add:
            need(x != note_c and git.is_ancestor(note_c, x), f"{path} added by a commit that does not descend from the seal note")
    return {
        "U": u,
        "T": sm["bind_sha"],
        "P3": sm["seal_sha"],
        "S": sm["evidence_sha"],
        "manifest_sha256": hashlib.sha256(raw).hexdigest(),
        "seal_note_commit": note_c,
    }

# The frozen chronological run order of campaign 3 (cases 25-27 first, then 22-24; parts 0-3 within a case)
RUN_ORDER_C3: tuple[tuple[int, int], ...] = tuple(
    (c, p) for c in (25, 26, 27, 22, 23, 24) for p in (0, 1, 2, 3)
)


def parse_run_head_notes(plan_text: str) -> list[dict[str, Any]]:
    """Every fenced ```json block of the plan whose object has ``kind`` "run-head-note" and
    ``campaign`` 3 (the "run-head note", the prospective designation of the run HEAD); the shape is
    validated strictly and any malformed note raises ``RecordsError``."""
    notes: list[dict[str, Any]] = []
    for chunk in plan_text.split("```json")[1:]:
        try:
            d = json.loads(chunk.split("```", 1)[0])
        except ValueError:
            continue
        if not (isinstance(d, dict) and d.get("kind") == "run-head-note" and d.get("campaign") == 3):
            continue
        if set(d) != {"campaign", "kind", "order", "parent_sha"}:
            raise RecordsError("a run-head note must carry exactly campaign, kind, order, parent_sha")
        if d["order"] != [list(x) for x in RUN_ORDER_C3]:
            raise RecordsError("a run-head note order is not the frozen run order RUN_ORDER_C3")
        if not (isinstance(d["parent_sha"], str) and _HEX40.fullmatch(d["parent_sha"])):
            raise RecordsError("a run-head note parent_sha is not a 40-hex commit id")
        notes.append(d)
    return notes


def _notes_at(git: Git, rev: str, plan_rel: str) -> list[dict[str, Any]]:
    """The run-head notes in the plan at ``rev``. A plan file that does not exist at ``rev`` (a
    foreign branch commit may lack it) counts as no note; every other read failure propagates (a
    corrupt or unreadable blob must not hide a competing note); a malformed note raises."""
    try:
        raw = git.blob(rev, plan_rel)
    except MissingPath:  # the blob lookup reports an absent path with MissingPath only
        return []
    return parse_run_head_notes(raw.decode())


def _history_set(git: Git, head: str, base: str) -> list[str]:
    """Every commit reachable from ``head`` and not from ``base``, all parents followed."""
    if git.rev_list is None:
        raise RecordsError("the git lookup rev_list is required for the run-head note")
    return git.rev_list(head, base)


def adding_commit(git: Git, head: str, plan_rel: str, note: dict[str, Any], base: str) -> str:
    """The unique commit reachable from ``head`` and not from ``base`` whose plan carries ``note``
    while no parent's plan does (so a merge can only be an adding commit if no parent has it)."""
    if git.parents is None:
        raise RecordsError("the git lookup parents is required for the run-head note")
    found = [
        c
        for c in _history_set(git, head, base)
        if note in _notes_at(git, c, plan_rel)
        and not any(note in _notes_at(git, q, plan_rel) for q in git.parents(c))
    ]
    if len(found) != 1:
        raise RecordsError(f"expected exactly one commit adding the run-head note, found {len(found)}")
    return found[0]


def resolve_run_head(
    git: Git, plan_rel: str, note: dict[str, Any], *, head: str = "HEAD", seal_review_head: str
) -> str:
    """The designated run HEAD: the commit adding ``note`` (see ``adding_commit``); its parents must
    be ``[note parent_sha]`` (a merge never qualifies), it must touch only the plan, and descend from
    ``seal_review_head``."""
    c = adding_commit(git, head, plan_rel, note, seal_review_head)
    if git.parents is None or git.changed is None:
        raise RecordsError("the git lookups parents/changed are required for the run-head note")
    if git.parents(c) != [note["parent_sha"]]:
        raise RecordsError(f"the run-head note commit {c} does not have the sole parent {note['parent_sha']}")
    if git.changed(c) != [plan_rel]:
        raise RecordsError(f"the run-head note commit {c} touches more than {plan_rel}")
    if c == seal_review_head or not git.is_ancestor(seal_review_head, c):
        raise RecordsError(f"the run-head note commit {c} does not descend from the seal review head")
    return c


def designated_run_head(git: Git, seal_review_head: str, head: str = "HEAD", plan_rel: str = PLAN_REL) -> str:
    """The prospectively designated run HEAD of the plan at ``head``. The designation is immutable:
    the commits reachable from ``head`` and not from ``seal_review_head`` (every parent, so a merged
    branch cannot hide a note) must hold exactly one distinct run-head note over all their plan blobs
    (malformed notes raise), that note must still be in the plan at ``head``, and its adding commit is
    resolved by ``resolve_run_head``."""
    seen: dict[str, dict[str, Any]] = {}
    for c in _history_set(git, head, seal_review_head):
        for n in _notes_at(git, c, plan_rel):
            seen[json.dumps(n, sort_keys=True)] = n
    if not seen:
        raise RecordsError("the plan history carries no run-head note")
    if len(seen) > 1:
        raise RecordsError("more than one run-head note in history: the designation is immutable")
    (note,) = seen.values()
    if note not in _notes_at(git, head, plan_rel):
        raise RecordsError("the run-head note was removed from the plan")
    return resolve_run_head(git, plan_rel, note, head=head, seal_review_head=seal_review_head)


def check_run_order_c3(events: list[tuple[Any, int, int, str, bool]]) -> list[tuple[int, int, str]]:
    """The executed order: ``events`` are (start, case, part, run_id, failed) of all attempts. Sorted by the
    signed start, the (case, part) sequence must be ``RUN_ORDER_C3`` with every failed attempt immediately
    followed by its retry, and the bound (not failed) runs alone must equal ``RUN_ORDER_C3``."""
    seq = sorted(events, key=lambda e: (e[0], e[3]))
    for i, e in enumerate(seq):
        if e[4] and not (i + 1 < len(seq) and seq[i + 1][1:3] == e[1:3] and not seq[i + 1][4]):
            raise RecordsError(f"run order: the failed attempt {e[3]} is not immediately followed by its retry")
    if [e[1:3] for e in seq if not e[4]] != list(RUN_ORDER_C3):
        raise RecordsError("run order: the bound runs are not in the frozen RUN_ORDER_C3")
    return [(e[1], e[2], e[3]) for e in seq]


def seed_of(part: int, case: int) -> int:
    return 20907000 + 100 * part + case


def bind_run(
    run_dir: Path,
    run_id: str,
    case: int,
    part: int,
    *,
    manifest: dict[str, Any],
    seal: dict[str, Any],
    git: Git,
    trust: dict[str, Any],
    root: Path = ROOT,
    head: str = "HEAD",
    campaign: int = 1,
) -> dict[str, Any]:
    """All bindings of one run (module docstring); returns the verified facts. Campaign 3 binds
    to the c3 bundles, the c3 frozen and seal manifests (A-13 clarifications 6 (b) and 12). Only
    the clarification 6 (b) refusals carry ``STOP_C3``; every other refusal carries ``STOP_REF``
    (clarification 12 (d))."""
    try:
        return _bind_run(
            run_dir, run_id, case, part, manifest=manifest, seal=seal, git=git, trust=trust,
            root=root, head=head, campaign=campaign,
        )  # fmt: skip
    except RecordsError as exc:
        if campaign == 3 and STOP_C3 not in str(exc) and STOP_REF not in str(exc):
            raise RecordsError(f"{STOP_REF}: {exc}") from exc
        raise


def _bind_run(
    run_dir: Path,
    run_id: str,
    case: int,
    part: int,
    *,
    manifest: dict[str, Any],
    seal: dict[str, Any],
    git: Git,
    trust: dict[str, Any],
    root: Path = ROOT,
    head: str = "HEAD",
    campaign: int = 1,
) -> dict[str, Any]:
    """All bindings of one run (module docstring); returns the verified facts."""
    common, rrr, io, _gen = _modules(root)
    run_dir = Path(run_dir)
    name = {2: f"v3009c2-{case}-p{part}", 3: f"v3009c3-{case}-p{part}"}.get(
        campaign, f"v3009-{case}-p{part}"
    )
    frozen_rel = {2: FROZEN_C2_REL, 3: FROZEN_C3_REL}.get(campaign, FROZEN_REL)
    seal_rel = C3_SEAL_MANIFEST_REL if campaign == 3 else SEAL_MANIFEST_REL
    try:
        raw_rec = (run_dir / "record.json").read_bytes()
        raw_req = (run_dir / "request.json").read_bytes()
        rec = json.loads(raw_rec)
        req = json.loads(raw_req)
        transfer = json.loads((run_dir / "transfer-manifest.json").read_text())
    except (OSError, ValueError) as exc:
        raise RecordsError(f"{run_id}: run directory unreadable ({exc})") from exc

    def need(cond: bool, msg: str) -> None:
        if not cond:
            raise RecordsError(f"{run_id} ({name}): {msg}")

    def need6b(cond: bool, msg: str) -> None:  # a clarification 6 (b) check (campaign 3: STOP_C3)
        if not cond:
            raise RecordsError(f"{STOP_C3 + ': ' if campaign == 3 else ''}{run_id} ({name}): {msg}")

    need(rec.get("run_id") == run_id and run_dir.name == run_id, "run id differs from the record")
    status, why = rrr.verify_reference_record(
        rec, run_id, str(rec.get("code_sha")), str(rec.get("configuration_id")), trust
    )
    need(status == "verified", f"record not verified: {status}: {why}")
    need(rec.get("engine") == "topas" and rec.get("task_id") == "v3-009", "engine/task mismatch")
    need(rec.get("succeeded") is True and rec.get("exit_code") == 0, "run did not succeed")
    need(rec.get("timed_out") is False and rec.get("missing_outputs") == [], "timeout/outputs")
    sec = rec.get("seconds")
    need(isinstance(sec, int | float) and 0.0 <= sec < float("inf"), "seconds not finite")
    code_sha = rec["code_sha"]
    if campaign == 3:  # clarification 12 (d): the frozen run settings, in the signed request
        eng = req.get("engine")
        need(
            eng == "topas" or (isinstance(eng, dict) and eng.get("engine") == "topas"),
            "request engine is not topas",
        )
        need("task_id" not in req or req["task_id"] == "v3-009", "request task_id is not v3-009")
        need("gpu" in req and req["gpu"] is C3_GPU, "request gpu must be present and False")
        need(
            "timeout_seconds" in req
            and type(req["timeout_seconds"]) is int
            and req["timeout_seconds"] == C3_TIMEOUT_SECONDS,
            f"request timeout_seconds must be present and {C3_TIMEOUT_SECONDS}",
        )
    need(common.digest(req) == rec["configuration_id"], "request.json is not the configuration")
    need(hashlib.sha256(raw_req).hexdigest() == rec.get("request_sha256"), "request_sha256")
    need(req.get("code_sha") == code_sha and req.get("dirty") is False, "request code_sha/dirty")
    # outputs
    inv = common.inventory(run_dir / "work", allow_internal_links=True)
    need(common.digest(inv) == rec.get("output_files_sha256"), "work/ inventory digest differs")
    need(len(inv) == rec.get("output_count"), "output_count differs from work/")
    for rel, ent in transfer.get("files", {}).items():
        if rel.startswith("work/") and inv.get(rel[5:]) != ent:
            raise RecordsError(f"{run_id}: transfer manifest disagrees with work/{rel[5:]}")
    # bundle
    bdir = root / BUNDLES_REL / name
    try:
        case_json = io.read_bundle(
            bdir,
            manifest,
            {2: io.MANIFEST_SCHEMA_C2, 3: _gen.MANIFEST_SCHEMA_C3}.get(campaign, io.MANIFEST_SCHEMA),
        )
    except ValueError as exc:
        raise RecordsError(f"{run_id} ({name}): {exc}") from exc
    bundle_files = manifest["bundles"][name]
    for f in ("case.json", "input.txt"):
        need((run_dir / "work" / f).is_file(), f"work/{f} missing")
        data = (run_dir / "work" / f).read_bytes()
        need(hashlib.sha256(data).hexdigest() == bundle_files[f], f"work/{f} != frozen manifest")
        need(data == (bdir / f).read_bytes(), f"work/{f} != committed bundle")
        need(data == git.blob(head, f"{BUNDLES_REL}/{name}/{f}"), f"work/{f} != bundle at {head}")
        need6b(
            req.get("input_files", {}).get(f, {}).get("sha256") == bundle_files[f],
            f"request input {f} != frozen manifest",
        )
    need(req.get("case") == case_json, "request case != case.json")
    need(case_json["seeds"] == [seed_of(part, case)], "bundle seed != 20907000 + 100 part + case")
    need(case_json["histories"] > 0, "histories")
    log = log_accounting(run_dir, rec, int(case_json["histories"]))
    # seal
    sc = git.rev_parse(seal["seal_manifest_commit"])
    if campaign == 3:  # A-13 clarification 6 (b): code_sha is the clean worktree HEAD at the request
        need6b(git.is_ancestor(code_sha, head), f"code_sha is not an ancestor of {head}")
        need6b(code_sha != sc, "code_sha is the seal commit U itself")
        need6b(
            git.is_ancestor(seal["seal_review_head"], code_sha),
            "code_sha does not descend from the seal review head",
        )
    need6b(git.is_ancestor(sc, code_sha), "code_sha does not descend from the seal commit")
    need6b(
        git.blob_id(code_sha, seal_rel) == git.blob_id(sc, seal_rel),
        f"{seal_rel} changed between the seal commit and code_sha",
    )
    # the frozen-bundle manifest was first committed after its seal commit (S8a; campaign 2: the
    # c2 manifest after U; campaign 3: after the seal note), so it has no blob there; it stays
    # pinned to HEAD
    need6b(
        git.blob_id(code_sha, frozen_rel) == git.blob_id(head, frozen_rel),
        f"{frozen_rel} changed since code_sha",
    )
    sm = json.loads(git.blob(sc, seal_rel))
    if campaign == 3:  # clarification 12 (a): the note's sealing_head_sha is the manifest bind_sha T
        need6b(sm.get("bind_sha") == seal["sealing_head_sha"], "seal-manifest bind_sha != note")
    else:
        need(sm.get("seal_sha") == seal["sealing_head_sha"], "seal-manifest seal_sha != note")
    return {
        "record": rec,
        "transfer_files": transfer.get("files", {}),
        "bundle": name,
        "log": log,
        "work_sha256": common.digest(inv),
        "bundle_files": bundle_files,
        "inventory": inv,  # the signed work/ inventory: every scorer file is checked against it when read
        "record_sha256": hashlib.sha256(raw_rec).hexdigest(),  # of the verified record.json bytes
        "work_dir": str(run_dir / "work"),
        "case_json": case_json,
        "case": case,
        "part": part,
    }


@contextlib.contextmanager
def _verified_work(b: dict[str, Any], names: list[str] | None = None) -> Iterator[Path]:
    """A private directory holding the scorer files the calling parser reads (``names``, default all of
    ``case_json['expected_outputs']``) of the bound run ``b``, each read once from ``work/`` and equal to
    its signed inventory entry; refused otherwise.  The parsers read only these verified bytes."""
    rid, work = b["record"]["run_id"], Path(b["work_dir"])
    stop = f"{STOP_REF}: " if b["bundle"].startswith("v3009c3-") else ""
    with tempfile.TemporaryDirectory() as tmp:
        for name in b["case_json"]["expected_outputs"] if names is None else names:
            ent = b["inventory"].get(name)
            if ent is None:
                raise RecordsError(f"{stop}{rid}: work/{name} is not in the signed work inventory")
            try:
                data = (work / name).read_bytes()
            except OSError as exc:
                raise RecordsError(f"{stop}{rid}: work/{name} is unreadable ({exc})") from exc
            if hashlib.sha256(data).hexdigest() != ent["sha256"]:
                raise RecordsError(f"{stop}{rid}: work/{name} differs from the signed work inventory")
            dest = Path(tmp) / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(data)
        yield Path(tmp)


_G4EXC = re.compile(r"^\*\*\* G4Exception : (\S+)", re.MULTILINE)
_HISTORIES = re.compile(
    r"^Particle source Beam: Total number of histories: (\d+)\s*$", re.MULTILINE
)


def log_accounting(run_dir: Path, rec: dict[str, Any], histories: int) -> dict[str, Any]:
    """Bind the full logs to the signed record and account for them (fail closed): sha256 of
    stdout.txt / stderr.txt equal the record's, stderr empty, no line mentioning
    "killed" or "stuck" (case-insensitive; the plan's zero killed/stuck-track check), the run
    sequence complete and the reported number of histories equal to the bundle's.  Counts the
    G4Exception warnings by id (e.g. the QMD had012 re-samples)."""
    try:
        out = (run_dir / "stdout.txt").read_bytes()
        err = (run_dir / "stderr.txt").read_bytes()
    except OSError as exc:
        raise RecordsError(f"{run_dir.name}: log files unreadable ({exc})") from exc

    def need(cond: bool, msg: str) -> None:
        if not cond:
            raise RecordsError(f"{run_dir.name}: {msg}")

    need(hashlib.sha256(out).hexdigest() == rec.get("stdout_sha256"), "stdout.txt sha256 differs")
    need(hashlib.sha256(err).hexdigest() == rec.get("stderr_sha256"), "stderr.txt sha256 differs")
    need(len(err) == 0 and rec.get("stderr", {}).get("bytes") == 0, "stderr is not empty")
    text = out.decode("utf-8", errors="replace")
    bad = [ln for ln in text.splitlines() if re.search(r"killed|stuck", ln, re.IGNORECASE)]
    need(not bad, f"{len(bad)} killed/stuck line(s), first: {bad[:1]}")
    need("TOPAS run sequence complete." in text.splitlines(), "run sequence not complete")
    reported = [int(m) for m in _HISTORIES.findall(text)]
    need(reported == [histories], f"histories reported {reported}, expected [{histories}]")
    ids: dict[str, int] = {}
    for m in _G4EXC.findall(text):
        ids[m] = ids.get(m, 0) + 1
    return {
        "g4exception_blocks": text.count("G4Exception-START"),
        "g4exception_by_id": dict(sorted(ids.items())),
        "killed_or_stuck_lines": 0,
        "histories_reported": reported[0],
    }


def log_totals(logs: list[dict[str, Any]]) -> dict[str, Any]:
    ids: dict[str, int] = {}
    for lg in logs:
        for k, v in lg["g4exception_by_id"].items():
            ids[k] = ids.get(k, 0) + v
    return {
        "g4exception_blocks": sum(lg["g4exception_blocks"] for lg in logs),
        "g4exception_by_id": dict(sorted(ids.items())),
        "killed_or_stuck_lines": sum(lg["killed_or_stuck_lines"] for lg in logs),
        "histories_reported": sum(lg["histories_reported"] for lg in logs),
    }


def parse_runs(text: str) -> list[tuple[int, int, str]]:
    out: list[tuple[int, int, str]] = []
    for ln in text.splitlines():
        t = ln.split("#", 1)[0].split()
        if not t:
            continue
        if len(t) < 3 or not t[0].isdigit() or not t[1].isdigit() or not t[2].startswith("REF-"):
            raise RecordsError(f"cannot parse runs line {ln!r}")
        out.append((int(t[0]), int(t[1]), t[2]))
    seen: set[tuple[int, int]] = set()
    for c, p, _ in out:
        if (c, p) in seen:
            raise RecordsError(f"duplicate run for case {c} part {p}")
        seen.add((c, p))
    return out


def _context(
    root: Path, git: Git | None, campaign: int = 1
) -> tuple[Git, dict[str, Any], dict[str, Any], Any]:
    git = git or default_git(root)
    frozen_rel = {2: FROZEN_C2_REL, 3: FROZEN_C3_REL}.get(campaign, FROZEN_REL)
    manifest = json.loads(git.blob("HEAD", frozen_rel))
    seal = parse_seal_note(git.blob("HEAD", PLAN_REL).decode(), campaign)
    return git, manifest, seal, pinned_trust(git)


def build_records(
    runs: list[tuple[int, int, str]],
    cache: Path,
    *,
    root: Path = ROOT,
    git: Git | None = None,
    trust: dict[str, Any] | None = None,
    cases: tuple[int, ...] | None = None,
    campaign: int = 1,
) -> dict[str, str]:
    """``{relative path under the output dir: text}`` of every record; raises before any output.

    The run set must be EXACTLY the evidence set: cases 1-13 (``gen.CASES``), parts 0-3, 52 unique
    run ids (``cases`` narrows the expected set for synthetic tests only; the CLI never passes it)."""
    if campaign == 3:
        raise RecordsError(f"{STOP_REF}: campaign 3 is built by build_records_c3 (attempts, not runs)")
    if campaign == 2:
        return build_records_c2(runs, cache, root=root, git=git, trust=trust, cases=cases)
    git, manifest, seal, trust0 = _context(root, git, campaign)
    trust = trust if trust is not None else trust0
    _common, _rrr, io, gen = _modules(root)
    ids = [rid for _c, _p, rid in runs]
    if len(set(ids)) != len(ids):
        dup = sorted({r for r in ids if ids.count(r) > 1})
        raise RecordsError(f"duplicate run ids: {dup}")
    by_case: dict[int, dict[int, str]] = {}
    for c, p, rid in runs:
        if p in by_case.setdefault(c, {}):
            raise RecordsError(f"duplicate run for case {c} part {p}")
        by_case[c][p] = rid
    expected = tuple(sorted(cases)) if cases is not None else tuple(sorted(gen.CASES))
    if tuple(sorted(by_case)) != expected:
        missing = sorted(set(expected) - set(by_case))
        extra = sorted(set(by_case) - set(expected))
        raise RecordsError(f"cases must be exactly {list(expected)}: missing {missing}, extra {extra}")
    for c, parts in by_case.items():
        if tuple(sorted(parts)) != EVIDENCE_PARTS:
            raise RecordsError(f"case {c}: parts {sorted(parts)} != {list(EVIDENCE_PARTS)} (K = 4)")
    out: dict[str, str] = {}
    index_runs: list[dict[str, Any]] = []
    summary: dict[str, Any] = {}
    for c in sorted(by_case):
        ion, e_u = gen.CASES[c]
        z_p, _a = gen.registry(ion)
        thin = c in THIN_CASES
        curves, ids, logs = [], [], []
        for p in EVIDENCE_PARTS:
            rid = by_case[c][p]
            b = bind_run(
                Path(cache) / rid,
                rid,
                c,
                p,
                manifest=manifest,
                seal=seal,
                git=git,
                trust=trust,
                root=root,
                campaign=campaign,
            )
            if b["case_json"]["histories"] != EVIDENCE_HISTORIES:
                raise RecordsError(f"{rid}: evidence parts have {EVIDENCE_HISTORIES} histories")
            rec = b["record"]
            out[f"runs/{rid}.json"] = io.dumps(
                {
                    k: b[k]
                    for k in ("transfer_files", "work_sha256", "bundle", "bundle_files", "log")
                }
                | {"record": rec}
            )
            index_runs.append(
                {
                    "case": c,
                    "part": p,
                    "run_id": rid,
                    "code_sha": rec["code_sha"],
                    "configuration_id": rec["configuration_id"],
                    "seconds": rec["seconds"],
                    "started_at": rec["started_at"],
                    "finished_at": rec["finished_at"],
                    "log": b["log"],
                }
            )
            logs.append(b["log"])
            with _verified_work(b) as work:
                curves.append(io.part_curves(work, b["case_json"], z_p, thin))
            ids.append(rid)
        res = io.combine_parts(curves, z_p, thin)
        out[f"case-{c}.json"] = io.dumps(
            {
                "schema": CASE_SCHEMA,
                "case": c,
                "ion": ion,
                "z_p": z_p,
                "e_per_u_mev": e_u,
                "thin": thin,
                "run_ids": ids,
                "histories_per_part": EVIDENCE_HISTORIES,
                "n_total": EVIDENCE_HISTORIES * len(ids),
                "cuts": b["case_json"]["cuts"],
                "log_totals": log_totals(logs),
                **res,
            }
        )
        summary[str(c)] = {"point": res["point"], "se_part_to_part": res["se_part_to_part"]}
    out["summary.json"] = io.dumps({"schema": "ionmc-v3009-topas-summary-1", "cases": summary})
    out["index.json"] = io.dumps(
        {
            "schema": INDEX_SCHEMA,
            "runs": index_runs,
            "seal": seal,
            "frozen_bundle_set_digest": manifest["bundle_set_digest"],
        }
    )
    return out


def _pa_smoke_record(
    io: Any,
    b: dict[str, Any],
    rid: str,
    z_p: int,
    *,
    seal: dict[str, Any],
    manifest: dict[str, Any],
) -> dict[str, Any]:
    """Bitwise comparison of every FluPAZ{z} scorer of the PA smoke against the FluZ{z} scorer of the
    same run: the data rows of the two CSV files (the header differs by the scorer name) and the
    parsed per-primary values.  Equality is the expected outcome (A-7(iv) item 6); inequality is a
    STOP, recorded with its provenance (campaign, seal note, case, part, configuration, bundle set)."""
    n = int(b["case_json"]["histories"])
    per: dict[str, Any] = {}
    with _verified_work(b) as work:
        for z in (z for z in (z_p - 1, z_p - 2) if z >= 1):
            def rows(name: str) -> bytes:
                text = (work / name).read_text()
                return "\n".join(
                    ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")
                ).encode()

            pa = io.read_fluence_curve(work / f"flu_pa_z{z}.csv", 10, n, f"FluPAZ{z}")
            fl = io.read_fluence_curve(work / f"flu_z{z}.csv", 10, n, f"FluZ{z}")
            rows_eq = rows(f"flu_pa_z{z}.csv") == rows(f"flu_z{z}.csv")
            vals_eq = bool((pa.values == fl.values).all())
            per[f"z{z}"] = {
                "data_rows_identical": rows_eq,
                "values_identical": vals_eq,
                "bitwise_equal": rows_eq and vals_eq,
                "n_bins_differing": int((pa.values != fl.values).sum()),
            }
    equal = all(v["bitwise_equal"] for v in per.values())
    return {
        "schema": PA_SMOKE_SCHEMA,
        "campaign": 2,
        "seal": seal,
        "case": C2_SMOKE[0],
        "part": C2_SMOKE[1],
        "configuration_id": b["record"]["configuration_id"],
        "frozen_bundle_set_digest": manifest["bundle_set_digest"],
        "run_id": rid,
        "code_sha": b["record"]["code_sha"],
        "work_sha256": b["work_sha256"],
        "bundle": b["bundle"],
        "histories": n,
        "scorers": per,
        "bitwise_equal": equal,
        "verdict": "PASS (FluPAZ == FluZ bitwise)" if equal else "STOP (A-7(iv) item 6): FluPAZ != FluZ",
    }


def smoke_record_c2(
    run_id: str,
    cache: Path,
    *,
    root: Path = ROOT,
    git: Git | None = None,
    trust: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """The PA smoke record of the single smoke run (case 11 part 13, bundle v3009c2-11-p13, 1000
    histories), bound like an evidence run.  Never raises on inequality: the caller writes the record
    in every case and acts on ``bitwise_equal``."""
    git, manifest, seal, trust0 = _context(root, git, 2)
    _c, _r, io, gen = _modules(root)
    b = bind_run(
        Path(cache) / run_id, run_id, *C2_SMOKE, manifest=manifest, seal=seal, git=git,
        trust=trust if trust is not None else trust0, root=root, campaign=2,
    )  # fmt: skip
    if b["case_json"]["histories"] != C2_SMOKE_HISTORIES:
        raise RecordsError(f"{run_id}: expected {C2_SMOKE_HISTORIES} histories")
    z_p, _a = gen.registry(gen.case_ion(C2_SMOKE[0])[0])
    return _pa_smoke_record(io, b, run_id, z_p, seal=seal, manifest=manifest)


def build_records_c2(
    runs: list[tuple[int, int, str]],
    cache: Path,
    *,
    root: Path = ROOT,
    git: Git | None = None,
    trust: dict[str, Any] | None = None,
    cases: tuple[int, ...] | None = None,
    report_only: tuple[int, ...] | None = None,
    smoke: bool = True,
) -> dict[str, str]:
    """Campaign-2 records ``{relative path under topas-c2/: text}``; raises before any output.

    The run set must be EXACTLY cases 16-21 parts 0-3 (5000 histories), cases 11-13 parts 4-7 (5000,
    report-only) and the PA smoke (case 11 part 13, 1000 histories): 37 runs.  ``cases``,
    ``report_only`` and ``smoke`` narrow the expected set for synthetic tests only; the CLI never
    passes them.  Records hold counts, digests and aggregates only; nothing is printed here."""
    git, manifest, seal, trust0 = _context(root, git, 2)
    trust = trust if trust is not None else trust0
    _c, _r, io, gen = _modules(root)
    ids = [rid for _c2, _p, rid in runs]
    if len(set(ids)) != len(ids):
        raise RecordsError(f"duplicate run ids: {sorted({r for r in ids if ids.count(r) > 1})}")
    blind = tuple(sorted(cases)) if cases is not None else C2_BLIND_CASES
    ronly = tuple(sorted(report_only)) if report_only is not None else C2_REPORT_ONLY_CASES
    expected = {(c, p) for c in blind for p in EVIDENCE_PARTS}
    expected |= {(c, p) for c in ronly for p in C2_REPORT_ONLY_PARTS}
    if smoke:
        expected.add(C2_SMOKE)
    pairs = [(c, p) for c, p, _ in runs]
    if len(set(pairs)) != len(pairs):
        raise RecordsError(f"duplicate run for a (case, part): {sorted(set(x for x in pairs if pairs.count(x) > 1))}")
    if set(pairs) != expected:
        raise RecordsError(
            "the campaign-2 run set must be exactly cases "
            f"{list(blind)} parts {list(EVIDENCE_PARTS)}, cases {list(ronly)} parts "
            f"{list(C2_REPORT_ONLY_PARTS)}{' and the PA smoke (11, 13)' if smoke else ''}: "
            f"missing {sorted(expected - set(pairs))}, extra {sorted(set(pairs) - expected)}"
        )
    rid_of = {(c, p): rid for c, p, rid in runs}
    out: dict[str, str] = {}
    index_runs: list[dict[str, Any]] = []

    def bind(c: int, p: int, histories: int) -> dict[str, Any]:
        rid = rid_of[(c, p)]
        b = bind_run(
            Path(cache) / rid, rid, c, p, manifest=manifest, seal=seal, git=git, trust=trust,
            root=root, campaign=2,
        )  # fmt: skip
        if b["case_json"]["histories"] != histories:
            raise RecordsError(f"{rid}: expected {histories} histories")
        rec = b["record"]
        out[f"runs/{rid}.json"] = io.dumps(
            {k: b[k] for k in ("transfer_files", "work_sha256", "bundle", "bundle_files", "log")}
            | {"record": rec}
        )
        index_runs.append(
            {
                "case": c, "part": p, "run_id": rid, "code_sha": rec["code_sha"],
                "configuration_id": rec["configuration_id"], "seconds": rec["seconds"],
                "started_at": rec["started_at"], "finished_at": rec["finished_at"], "log": b["log"],
                "role": "pa-smoke" if (c, p) == C2_SMOKE else "report-only" if c in ronly and p >= 4 else "evidence",
            }
        )  # fmt: skip
        return b

    def group(c: int, parts: tuple[int, ...], report: bool) -> dict[str, Any]:
        ion, e_u = gen.case_ion(c)
        z_p, _a = gen.registry(ion)
        thin = c in C2_BLIND_THIN or c in THIN_CASES
        curves, run_ids, logs = [], [], []
        for p in parts:
            b = bind(c, p, EVIDENCE_HISTORIES)
            logs.append(b["log"])
            run_ids.append(rid_of[(c, p)])
            with _verified_work(b) as work:
                curves.append(io.part_curves(work, b["case_json"], z_p, thin, pa=thin, pv=thin))
        res = io.combine_parts(curves, z_p, thin)
        rec = {
            "schema": CASE_SCHEMA, "campaign": 2, "seal": seal, "case": c, "ion": ion, "z_p": z_p,
            "e_per_u_mev": e_u, "thin": thin, "run_ids": run_ids, "histories_per_part": EVIDENCE_HISTORIES,
            "n_total": EVIDENCE_HISTORIES * len(run_ids), "cuts": b["case_json"]["cuts"],
            "log_totals": log_totals(logs), **res,
        }  # fmt: skip
        if report:
            rec["report_only"] = True
        out[f"report-only/case-{c}.json" if report else f"case-{c}.json"] = io.dumps(rec)
        return {"point": res["point"], "se_part_to_part": res["se_part_to_part"]}

    summary = {str(c): group(c, EVIDENCE_PARTS, False) for c in blind}
    summary_ro = {str(c): group(c, C2_REPORT_ONLY_PARTS, True) for c in ronly}
    if smoke:
        b = bind(*C2_SMOKE, C2_SMOKE_HISTORIES)
        z_p, _a = gen.registry(gen.case_ion(C2_SMOKE[0])[0])
        smoke_rec = _pa_smoke_record(io, b, rid_of[C2_SMOKE], z_p, seal=seal, manifest=manifest)
        if not smoke_rec["bitwise_equal"]:
            raise RecordsError("PA smoke not bitwise equal: STOP (A-7(iv) item 6)")
        out["pa-smoke.json"] = io.dumps(smoke_rec)
    out["summary.json"] = io.dumps(
        {"schema": SUMMARY_SCHEMA_C2, "cases": summary, "report_only": summary_ro}
    )
    out["index.json"] = io.dumps(
        {
            "schema": INDEX_SCHEMA_C2,
            "campaign": 2,
            "runs": index_runs,
            "seal": seal,
            "frozen_bundle_set_digest": manifest["bundle_set_digest"],
        }
    )
    return out


class C3Refusal(RecordsError):
    """A refused campaign-3 build: ``stop`` is ``STOP_C3`` or ``STOP_REF`` (clarification 12 (d)),
    ``attempts`` the attempt log so far (written to ``refusal.json``; nothing else is written)."""

    def __init__(self, stop: str, reason: str, attempts: list[dict[str, Any]]) -> None:
        super().__init__(f"{stop}: {reason}")
        self.stop, self.reason, self.attempts = stop, reason, attempts


def _ref(reason: str) -> RecordsError:
    return RecordsError(f"{STOP_REF}: {reason}")


def _check_attempts_c3(items: list[tuple[int, int, list[str]]]) -> None:
    """24 distinct (case, part) = cases 22-27 x parts 0-3, 1 or 2 distinct RUN ids each (D-6)."""
    pairs = [(c, p) for c, p, _ in items]
    if len(set(pairs)) != len(pairs):
        raise _ref(f"duplicate (case, part): {sorted({x for x in pairs if pairs.count(x) > 1})}")
    expected = {(c, p) for c in C3_CASES for p in C3_PARTS}
    if set(pairs) != expected:
        raise _ref(
            f"the campaign-3 run set must be exactly the {len(expected)} parts of cases "
            f"{list(C3_CASES)} x parts {list(C3_PARTS)}: missing {sorted(expected - set(pairs))}, "
            f"extra {sorted(set(pairs) - expected)}"
        )
    ids = [r for _c, _p, rs in items for r in rs]
    if len(set(ids)) != len(ids):
        raise _ref(f"duplicate run ids: {sorted({r for r in ids if ids.count(r) > 1})}")
    for c, p, rs in items:
        if not 1 <= len(rs) <= 2:
            raise _ref(f"case {c} part {p}: {len(rs)} attempts listed (one run and at most one retry)")


def parse_runs_c3(text: str) -> list[tuple[int, int, list[str]]]:
    """``<case> <part> <REF-id> [<REF-id-retry>]``, one line per part, exactly 24 lines (D-6: only
    attempts with a RUN id are listed; a runner refusal without a RUN id consumes the retry)."""
    out: list[tuple[int, int, list[str]]] = []
    for ln in text.splitlines():
        t = ln.split("#", 1)[0].split()
        if not t:
            continue
        if len(t) < 3 or not t[0].isdigit() or not t[1].isdigit() or any(not x.startswith("REF-") for x in t[2:]):
            raise _ref(f"cannot parse runs line {ln!r}")
        if len(t) > 4:
            raise _ref(f"more than two attempts listed on {ln!r}")
        out.append((int(t[0]), int(t[1]), t[2:]))
    if len(out) != len(C3_CASES) * len(C3_PARTS):
        raise _ref(f"the runs file must list exactly 24 parts, found {len(out)} lines")
    _check_attempts_c3(out)
    return out


_c3_cache: list[Any] = []


def _c3_module() -> Any:
    """The frozen campaign-3 module (import only; its definitions are pinned by the seal)."""
    if not _c3_cache:
        if str(HERE) not in sys.path:
            sys.path.insert(0, str(HERE))
        _c3_cache.append(importlib.import_module("v3009_c3"))
    return _c3_cache[0]


def _read_ledger(root: Path) -> tuple[str, list[dict[str, Any]]]:
    """(sha256, ``topas.entries``) of ``c3/seed-ledger-c3.json``; opened read-only, never written."""
    raw = (Path(root) / C3_LEDGER_REL).read_bytes()
    return hashlib.sha256(raw).hexdigest(), list(json.loads(raw)["topas"]["entries"])


def _default_seal_runner(manifest: dict[str, Any], head: str, *, verify_runs: bool) -> str | None:
    """``seal_problem(manifest, head, verify_runs=True)`` under the clarification 9 memory guard,
    like ``cmd_seal_verify`` (the only heavy job; run it under the logged runner, D-9)."""
    c3 = _c3_module()
    try:
        c3._mem_preflight()
        n_items = len(c3.c3_units()) + c3.N_PARHIST
        with c3.MEM.address_space_limit(c3.SEAL_RLIMIT_AS):
            return c3.seal_problem(  # type: ignore[no-any-return]
                manifest, head, verify_runs=verify_runs,
                monitor=c3.MEM.Monitor("seal-verify", n_items, c3.SEAL_PEAK_BUDGET),
            )  # fmt: skip
    except SystemExit as exc:
        raise _ref(f"memory preflight refused the seal verification ({exc})") from exc
    except (MemoryError, c3.MEM.BudgetExceeded) as exc:
        raise _ref(f"seal verification memory refusal: {type(exc).__name__}: {exc}") from exc


_LOG_DIR = re.compile(r"\d{8}T\d{6}Z-[a-z0-9][a-z0-9-]*")


def _test_logs_root(root: Path) -> Path:
    common = _modules(root)[0]
    return Path(os.path.expanduser(os.environ.get("IONMC_V3_EVENT_DIR", str(common.STATE / "telemetry")))) / "test-logs"


def _utc(rid: str, rec: dict[str, Any], key: str) -> datetime.datetime:
    try:
        t = datetime.datetime.fromisoformat(str(rec[key]))
    except (KeyError, ValueError) as exc:
        raise _ref(f"{rid}: record {key} is not an ISO timestamp ({exc})") from exc
    if t.tzinfo is None:
        raise _ref(f"{rid}: record {key} carries no UTC offset")
    return t


def _attempt(
    cache: Path, rid: str, rrr: Any, trust: dict[str, Any], *, common: Any, frozen: dict[str, Any], name: str
) -> dict[str, Any]:
    """Load one attempt: verified signed record, request; ``failed`` = failed at the runner.

    A failed attempt is bound like a succeeded one before it may authorise the one retry (clarification
    12 (d)): signed record, ``configuration_id`` and ``request_sha256`` against its request.json, the
    frozen run settings and the frozen-manifest input hashes. (Its ``code_sha`` is compared with the
    common run head by the caller, once that head is known.)"""
    d = Path(cache) / rid
    try:
        raw_req = (d / "request.json").read_bytes()
        rec = json.loads((d / "record.json").read_bytes())
        req = json.loads(raw_req)
    except (OSError, ValueError) as exc:
        raise _ref(f"{rid}: attempt unreadable ({exc})") from exc
    if not isinstance(rec, dict) or not isinstance(req, dict):
        raise _ref(f"{rid}: attempt record or request is not an object")
    status, why = rrr.verify_reference_record(
        rec, rid, str(rec.get("code_sha")), str(rec.get("configuration_id")), trust
    )
    if status != "verified" or rec.get("run_id") != rid:
        raise _ref(f"{rid}: record not verified: {status}: {why}")

    def need(cond: bool, msg: str) -> None:
        if not cond:
            raise _ref(f"{rid} ({name}): attempt {msg}")

    need(rec.get("engine") == "topas" and rec.get("task_id") == "v3-009", "engine/task mismatch")
    need(common.digest(req) == rec.get("configuration_id"), "request.json is not the configuration")
    need(hashlib.sha256(raw_req).hexdigest() == rec.get("request_sha256"), "request_sha256 differs")
    eng = req.get("engine")
    need(
        eng == "topas" or (isinstance(eng, dict) and eng.get("engine") == "topas"),
        "request engine is not topas",
    )
    need("task_id" not in req or req["task_id"] == "v3-009", "request task_id is not v3-009")
    need("gpu" in req and req["gpu"] is C3_GPU, "request gpu must be present and False")
    need(
        type(req.get("timeout_seconds")) is int and req["timeout_seconds"] == C3_TIMEOUT_SECONDS,
        f"request timeout_seconds must be present and {C3_TIMEOUT_SECONDS}",
    )
    need(req.get("code_sha") == rec.get("code_sha") and req.get("dirty") is False, "request code_sha/dirty")
    bundle = frozen["bundles"].get(name)
    need(isinstance(bundle, dict), "bundle is not in the frozen manifest")
    for f in ("case.json", "input.txt"):
        got = (req.get("input_files") or {}).get(f)
        need(isinstance(got, dict) and got.get("sha256") == bundle[f], f"request input {f} != frozen manifest")
    start, finish = _utc(rid, rec, "started_at"), _utc(rid, rec, "finished_at")
    if finish < start:
        raise _ref(f"{rid}: finished_at precedes started_at")
    failed = rec.get("succeeded") is False and (rec.get("exit_code") != 0 or rec.get("timed_out") is True)
    reason = f"exit_code {rec.get('exit_code')}, timed_out {rec.get('timed_out')}" if failed else ""
    return {
        "rec": rec, "req": req, "failed": failed, "reason": reason, "start": start, "finish": finish,
        "start_utc": str(rec["started_at"]), "finish_utc": str(rec["finished_at"]),
        "duration_s": (finish - start).total_seconds(),
    }  # fmt: skip


def _check_serial_cap(spans: list[tuple[datetime.datetime, datetime.datetime, str]]) -> float:
    """Clarification 12 (d), from the signed start/finish of ALL attempts: strictly serial (no two
    [start, finish] intervals overlap) and the summed duration at most ``REF_CAP_S`` (the item (15)
    STOP). Returns the total duration in seconds."""
    ordered = sorted(spans)
    for (s0, f0, r0), (s1, _f1, r1) in zip(ordered, ordered[1:], strict=False):
        if s1 < f0:
            raise _ref(f"attempts {r0} and {r1} overlap in time (the REF runs must be strictly serial)")
    total = sum((f - s).total_seconds() for s, f, _r in spans)
    if total > REF_CAP_S:
        raise _ref(f"REF above 10 h: the attempts sum to {total:.0f} s > {REF_CAP_S} s")
    return total


def _scan_cache_c3(cache: Path, listed: set[str], frozen: dict[str, Any]) -> None:
    """D-7: refuse a materialised run whose request names a campaign-3 bundle (input digests of the
    frozen manifest, or a ``v3009c3-`` case path) that is not listed. Covers only what is
    materialised under ``--cache`` (clarification 6 (c): no signed archive inventory)."""
    hashes = {f: {b[f] for b in frozen["bundles"].values()} for f in ("case.json", "input.txt")}
    for d in sorted(Path(cache).iterdir()) if Path(cache).is_dir() else []:
        try:
            req = json.loads((d / "request.json").read_bytes())
        except (OSError, ValueError):
            continue
        files = req.get("input_files", {}) if isinstance(req, dict) else {}
        is_c3 = "v3009c3-" in str(req.get("case_path", "")) or any(
            isinstance(files.get(f), dict) and files[f].get("sha256") in hashes[f] for f in hashes
        )
        if is_c3 and d.name not in listed:
            raise _ref(f"{d.name}: a campaign-3 attempt in the cache is not listed in the runs file")


def build_records_c3(
    attempts: list[tuple[int, int, list[str]]],
    cache: Path,
    *,
    root: Path = ROOT,
    git: Git | None = None,
    trust: dict[str, Any] | None = None,
    seal_runner: Callable[..., str | None] | None = None,
    log_dir_name: str | None = None,
    log_root: Path | None = None,
    verify_seal: bool = True,
    wt_root: Path | None = None,
    runs_path: Path | None = None,
    out_path: Path | None = None,
    runs_sha256: str | None = None,
    live_executable: Path | None = None,
    live_argv: list[str] | None = None,
    command: str = "build",
) -> dict[str, str]:
    """Campaign-3 records ``{relative path under topas-c3/: text}`` (A-13 clarification 12 (a)(d)(e)(f)).

    Binds the one succeeded attempt of each of the 24 parts, runs ``seal_runner(manifest, U,
    verify_runs=True)`` exactly once (``verify_seal=False``: ``check`` mode, no seal outcome in the
    result) and returns every record including the seed binding. Any refusal raises ``C3Refusal``
    (STOP label, reason, attempt log); nothing is written here."""
    log: list[dict[str, Any]] = []
    try:
        return _build_records_c3(
            attempts, cache, log, root=root, git=git, trust=trust, seal_runner=seal_runner,
            log_dir_name=log_dir_name, log_root=log_root, verify_seal=verify_seal, command=command,
            live={"wt": wt_root or root, "runs": runs_path, "out": out_path, "runs_sha256": runs_sha256,
                  "executable": Path(live_executable or sys.executable),
                  "argv": list(sys.argv if live_argv is None else live_argv)},
        )  # fmt: skip
    except C3Refusal:
        raise
    except ValueError as exc:  # RecordsError and the TOPAS reader's TopasIoError
        msg = str(exc)
        stop = STOP_C3 if STOP_C3 in msg else STOP_REF
        reason = msg.split(f"{stop}: ", 1)[1] if f"{stop}: " in msg else msg
        raise C3Refusal(stop, reason, log) from exc


def _build_records_c3(
    attempts: list[tuple[int, int, list[str]]],
    cache: Path,
    log: list[dict[str, Any]],
    *,
    root: Path,
    git: Git | None,
    trust: dict[str, Any] | None,
    seal_runner: Callable[..., str | None] | None,
    log_dir_name: str | None,
    log_root: Path | None,
    verify_seal: bool,
    live: dict[str, Any],
    command: str = "build",
) -> dict[str, str]:
    _check_attempts_c3(attempts)
    git = git or default_git(root)
    manifest = json.loads(git.blob("HEAD", FROZEN_C3_REL))
    try:
        seal = parse_seal_note(git.blob("HEAD", PLAN_REL).decode(), 3)
    except RecordsError as exc:
        raise RecordsError(f"{STOP_C3}: {exc}") from exc
    trust = trust if trust is not None else pinned_trust(git)
    common, rrr, io, gen = _modules(root)
    c3 = _c3_module()
    ledger_sha, ledger_entries = _read_ledger(root)
    if ledger_sha != c3.C3_LEDGER_SHA256:
        raise _ref("c3/seed-ledger-c3.json differs from the frozen C3_LEDGER_SHA256")
    topo = verify_seal_c3(seal, git, "HEAD")
    u = topo["U"]
    listed = {r for _c, _p, rs in attempts for r in rs}
    _scan_cache_c3(cache, listed, manifest)
    if verify_seal:
        if not log_dir_name or not _LOG_DIR.fullmatch(log_dir_name):
            raise _ref(f"--log-dir-name must be <UTC>-<label> (got {log_dir_name!r})")
        logs_dir = (log_root if log_root is not None else _test_logs_root(root)) / log_dir_name
        if not logs_dir.is_dir():
            raise _ref(f"log directory {log_dir_name} does not exist under the test-logs root")
        if live["runs"] is None or live["out"] is None or live["runs_sha256"] is None:
            raise _ref("build needs the live --runs file, its digest and --out to bind the logged command")
        log_bind = _log_binding_c3(
            logs_dir, log_dir_name, git.rev_parse("HEAD"), building=True,
            wt_root=live["wt"], live={**live, "cache": cache}, expected_cmd=command,
        )  # fmt: skip
    # attempts: the succeeded attempt of every part is bound; a failed-at-runner first attempt may
    # be followed by exactly one retry with the identical bundle and seed (clarification 12 (d))
    rid_of: dict[tuple[int, int], str] = {}
    run_attempts: dict[tuple[int, int], list[str]] = {}
    spans: list[tuple[datetime.datetime, datetime.datetime, str]] = []
    failed_attempts: list[tuple[str, dict[str, Any]]] = []
    events: list[tuple[Any, int, int, str, bool]] = []
    for c, p, rids in sorted(attempts):
        infos = []
        for rid in rids:
            info = _attempt(cache, rid, rrr, trust, common=common, frozen=manifest, name=f"v3009c3-{c}-p{p}")
            infos.append(info)
            spans.append((info["start"], info["finish"], rid))
            events.append((info["start"], c, p, rid, bool(info["failed"])))
            if info["failed"]:
                failed_attempts.append((rid, info))
            log.append(
                {"case": c, "part": p, "run_id": rid,
                 "status": "failed-at-runner" if info["failed"] else "accepted",
                 "reason": info["reason"], "start_utc": info["start_utc"],
                 "finish_utc": info["finish_utc"], "duration_s": info["duration_s"]}
            )  # fmt: skip
        for rid, info in zip(rids[:-1], infos[:-1], strict=True):
            if not info["failed"]:
                raise _ref(f"case {c} part {p}: {rid} was accepted by the runner; no retry is allowed")
        if infos[-1]["failed"]:
            raise _ref(f"case {c} part {p}: no succeeded attempt (REF infrastructure failure)")
        if len(rids) == 2:
            a, b = infos[0]["req"], infos[1]["req"]
            if a.get("case") != b.get("case") or a.get("input_files") != b.get("input_files"):
                raise _ref(f"case {c} part {p}: the retry differs from the first attempt (bundle or seed)")
        rid_of[(c, p)] = rids[-1]
        run_attempts[(c, p)] = list(rids)
    ref_wall_time_s = _check_serial_cap(spans)
    bound: dict[tuple[int, int], dict[str, Any]] = {}
    for (c, p), rid in sorted(rid_of.items()):
        bound[(c, p)] = bind_run(
            Path(cache) / rid, rid, c, p, manifest=manifest, seal=seal, git=git, trust=trust,
            root=root, campaign=3,
        )  # fmt: skip
        if bound[(c, p)]["case_json"]["histories"] != EVIDENCE_HISTORIES:
            raise _ref(f"{rid}: expected {EVIDENCE_HISTORIES} histories")
        entry = next(e for e in log if e["run_id"] == rid)
        entry["status"] = "bound"
    code_shas = {b["record"]["code_sha"] for b in bound.values()}
    if len(code_shas) != 1:
        raise _ref(f"the 24 bound runs do not share one code_sha: {sorted(code_shas)}")
    (run_head,) = code_shas
    for rid, info in failed_attempts:  # a failed attempt authorising a retry ran at the common run head
        if info["rec"]["code_sha"] != run_head:
            raise _ref(f"{rid}: failed attempt code_sha differs from the common run head {run_head}")
    designated = designated_run_head(git, seal["seal_review_head"], "HEAD")
    if run_head != designated:
        raise _ref(f"run head differs from the designated run HEAD {designated}")
    executed = check_run_order_c3(events)
    pos = {rid: i for i, (_c, _p, rid) in enumerate(executed)}
    log.sort(key=lambda e: pos[e["run_id"]])  # the attempt log in executed (signed started_at) order
    out: dict[str, str] = {}
    index_runs: list[dict[str, Any]] = []
    summary: dict[str, Any] = {}
    for c in C3_CASES:
        ion, e_u = gen.case_ion(c)
        z_p, _a = gen.registry(ion)
        thin = c in C3_THIN
        curves, run_ids, logs = [], [], []
        for p in C3_PARTS:
            b = bound[(c, p)]
            rid = rid_of[(c, p)]
            rec = b["record"]
            out[f"runs/{rid}.json"] = io.dumps(
                {k: b[k] for k in ("transfer_files", "work_sha256", "bundle", "bundle_files", "log")}
                | {"record": rec}
            )
            index_runs.append(
                {
                    "case": c, "part": p, "run_id": rid, "code_sha": rec["code_sha"],
                    "configuration_id": rec["configuration_id"], "seconds": rec["seconds"],
                    "started_at": rec["started_at"], "finished_at": rec["finished_at"],
                    "log": b["log"], "role": "evidence", "attempts": run_attempts[(c, p)],
                }
            )  # fmt: skip
            logs.append(b["log"])
            run_ids.append(rid)
            with _verified_work(b) as work:
                curves.append(io.part_curves(work, b["case_json"], z_p, thin, pa=thin, pv=thin))
        res = io.combine_parts(curves, z_p, thin)
        out[f"case-{c}.json"] = io.dumps(
            {
                "schema": CASE_SCHEMA, "campaign": 3, "seal": seal, "case": c, "ion": ion,
                "z_p": z_p, "e_per_u_mev": e_u, "thin": thin, "run_ids": run_ids,
                "histories_per_part": EVIDENCE_HISTORIES,
                "n_total": EVIDENCE_HISTORIES * len(run_ids),
                "cuts": bound[(c, 0)]["case_json"]["cuts"], "log_totals": log_totals(logs), **res,
            }
        )  # fmt: skip
        summary[str(c)] = {"point": res["point"], "se_part_to_part": res["se_part_to_part"]}
    # the seed binding (clarification 12 (f)): the 24 seeds, RUN ids and record digests
    entries = [
        {
            "case": c, "part": p, "seed": seed_of(p, c), "bundle": f"v3009c3-{c}-p{p}",
            "run_id": rid_of[(c, p)],
            "record_sha256": bound[(c, p)]["record_sha256"],
            "run_record_sha256": record_object_sha256(bound[(c, p)]["record"]),
        }
        for c in C3_CASES
        for p in C3_PARTS
    ]  # fmt: skip
    want = sorted((e["case"], e["part"], e["seed"], e["bundle"]) for e in entries)
    have = sorted((e["case"], e["part"], e["seed"], e["bundle"]) for e in ledger_entries)
    if want != have:
        raise _ref("the seed binding differs from the c3 seed ledger topas.entries")
    out["seed-binding-topas-c3.json"] = io.dumps(
        {
            "schema": SEED_BINDING_SCHEMA_C3, "rule": "seed = 20907000 + 100 part + case",
            "ledger_sha256": c3.C3_LEDGER_SHA256, "entries": entries, "not_a_clinical_claim": True,
        }
    )  # fmt: skip
    out["summary.json"] = io.dumps(
        {"schema": SUMMARY_SCHEMA_C3, "cases": summary, "not_a_clinical_claim": True}
    )
    out["index.json"] = io.dumps(
        {
            "schema": INDEX_SCHEMA_C3, "campaign": 3, "runs": index_runs, "attempts": list(log),
            "seal": seal, "seal_topology": topo,
            "frozen_bundle_set_digest": manifest["bundle_set_digest"], "run_head": run_head,
            "run_head_note_commit": run_head, "designated_run_head": designated,
            "run_order": [[c, p] for c, p, _rid in executed],
            "ref_wall_time_s": ref_wall_time_s, "ref_cap_s": REF_CAP_S,
            "cache_scan": "only the runs materialised under --cache (clarification 6 (c))",
            "not_a_clinical_claim": True,
        }
    )  # fmt: skip
    if verify_seal:  # clarification 12 (a): ONCE, with U (not HEAD), summaries rebuilt
        sm = json.loads(git.blob(u, C3_SEAL_MANIFEST_REL))
        if sm.get("h1_caveat") != c3.H1_CAVEAT:
            raise _ref("the seal manifest h1_caveat is not the frozen H1_CAVEAT sentence")
        why = (seal_runner or _default_seal_runner)(sm, u, verify_runs=True)
        if why is not None:
            digest_only = str(why).endswith(DIGEST_ONLY_MARK)
            raise _ref(f"seal_problem refused at U{' (digest-only result)' if digest_only else ''}: {why}")
        out["seal-outcome.json"] = io.dumps(  # written last: it digests every other output
            _seal_outcome_c3(topo, log_dir_name, log_bind, outputs_digest_map(out))
        )
    if _read_ledger(root)[0] != c3.C3_LEDGER_SHA256:
        raise _ref("c3/seed-ledger-c3.json changed during the build")
    return out


SEAL_OUTCOME_LINE = "SEAL-OUTCOME OK {manifest_sha256} {log_dir} {outputs_manifest_sha256}"  # last stdout line


def outputs_manifest_sha256(outputs: dict[str, str]) -> str:
    """sha256 of the canonical JSON (sorted keys, compact separators) of the ``outputs_sha256`` map;
    it is carried by the logged completion line, which binds the outputs to the logged execution."""
    return hashlib.sha256(json.dumps(outputs, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def _parse_utc(text: Any) -> datetime.datetime:
    if not isinstance(text, str):
        raise ValueError("not a string")
    try:
        t = datetime.datetime.fromisoformat(text)
    except ValueError:
        t = datetime.datetime.strptime(text, "%Y%m%dT%H%M%SZ")
    return t if t.tzinfo else t.replace(tzinfo=datetime.UTC)


def _build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0], allow_abbrev=False)
    ap.add_argument("cmd", choices=("build", "check", "pfilt", "smoke", "preflight"))
    ap.add_argument("--runs", type=Path)
    ap.add_argument("--run")
    ap.add_argument("--cache", type=Path, default=ROOT / ".ionmc-cache/reference-runs")
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--campaign", type=int, choices=(1, 2, 3), default=1)
    ap.add_argument("--log-dir-name", default=None)
    return ap


def _rel_in_tree(p: Path, wt: Path, what: str) -> str:
    """``p`` relative to the worktree root (refused if it lies outside: keeps the record portable)."""
    try:
        return p.resolve().relative_to(wt.resolve()).as_posix()
    except ValueError as exc:
        raise _ref(f"{what} lies outside the worktree root") from exc


_PYTHON_NAME = re.compile(r"^python(3(\.\d+)?)?$")


def _command_binding_c3(
    cmd: str, log_dir: str, wt: Path, expect: dict[str, Path],
    live: tuple[Path, list[str]] | None = None, expected_cmd: str = "build",
) -> tuple[str, bool]:  # fmt: skip
    """The logged command must be THE campaign-3 records build: exactly one token resolves to this
    script, the tokens after it parse with the builder's own parser (no repeated option) to ``build
    --campaign 3 --log-dir-name <log_dir>`` with ``--runs/--cache/--out`` resolving to ``expect``.
    Exactly one token (a ``python[3[.N]]`` interpreter) precedes the script. ``live`` (build only) =
    ``(sys.executable, sys.argv)``: the interpreter and script tokens must resolve to the running
    process's and the tokens after the script must equal ``argv[1:]``. Returns the interpreter path
    (worktree-relative if inside it, else absolute) and whether it is inside the worktree."""
    try:
        tok = shlex.split(cmd)
    except ValueError as exc:
        raise _ref("logged command does not run the records builder (unparseable)") from exc
    me = Path(__file__).resolve()
    hits = []
    for i, t in enumerate(tok):
        try:
            if (wt / t).resolve() == me:
                hits.append(i)
        except (OSError, ValueError, RuntimeError):
            continue
    if len(hits) != 1:
        raise _ref("logged command does not run the records builder (script token not found exactly once)")
    k = hits[0]
    if any(t.endswith(".py") for t in tok[:k]):
        raise _ref("logged command does not run the records builder (another python script precedes it)")
    if k != 1 or not _PYTHON_NAME.fullmatch(Path(tok[0]).name):
        raise _ref("logged command is not a Python invocation of the records builder")
    rest = tok[k + 1 :]
    names = [t.split("=", 1)[0] for t in rest if t.startswith("--")]
    if len(names) != len(set(names)):
        raise _ref("logged command repeats an option")
    if not {"--runs", "--cache", "--out", "--log-dir-name", "--campaign"} <= set(names):
        raise _ref("logged command is not a complete build invocation (needs --runs --cache --out "
                   "--campaign --log-dir-name)")  # fmt: skip
    err = io.StringIO()
    try:
        with contextlib.redirect_stderr(err):
            a = _build_parser().parse_args(rest)
    except SystemExit as exc:
        raise _ref(f"logged command does not parse with the builder's parser: {err.getvalue().strip()}") from exc
    if a.cmd != expected_cmd or a.campaign != 3 or a.log_dir_name != log_dir:
        raise _ref(f"logged command does not name this {expected_cmd}")
    for key in ("runs", "cache", "out"):
        if (wt / getattr(a, key)).resolve() != expect[key].resolve():
            raise _ref(f"logged command --{key} differs from the effective build ({key})")
    interp = Path(os.path.normpath(wt / tok[0]))
    if live is not None:
        exe, argv = live
        if (wt / tok[0]).resolve() != exe.resolve():
            raise _ref("logged command interpreter is not the running interpreter")
        if (wt / tok[k]).resolve() != Path(argv[0]).resolve() or rest != list(argv[1:]):
            raise _ref("logged command differs from the running process (script or arguments)")
    try:
        return interp.relative_to(wt).as_posix(), True
    except ValueError:
        return interp.as_posix(), False


def _log_binding_c3(
    logs_dir: Path, log_dir: str, head: str, *, building: bool, wt_root: Path,
    live: dict[str, Any] | None = None, recorded: dict[str, Any] | None = None,
    expected_cmd: str = "build",
) -> dict[str, Any]:  # fmt: skip
    """The logged runner's files, bound to this build. ``building``: the run is in progress (no
    ``end_utc``/``exit_code`` in meta.json, ``commit`` == ``head``). Otherwise (check) the run is
    finished: ``exit_code`` 0, ``end_utc`` after ``start_utc``, ``log.txt`` holds the completion line
    (with the recorded manifest digest) and ``commit`` equals the recorded ``log_commit``."""
    try:
        raw = (logs_dir / "command.txt").read_bytes()
    except OSError as exc:
        raise _ref(f"logged command does not name this build: {log_dir}/command.txt unreadable") from exc
    wt = wt_root.resolve()
    if building:
        assert live is not None
        paths = {k: Path(live[k]) for k in ("runs", "cache", "out")}
        rels = {k: _rel_in_tree(paths[k], wt, f"--{k}") for k in paths}
        runs_sha = live["runs_sha256"]
    else:
        rec0 = recorded or {}
        rels = {}
        for k in ("runs", "cache", "out"):
            r = rec0.get(f"log_{k}_rel")
            if not isinstance(r, str) or not r or Path(r).is_absolute() or _rel_in_tree(wt / r, wt, k) != r:
                raise _ref(f"seal-outcome.json: log_{k}_rel is not a canonical path inside the worktree")
            rels[k] = r
        paths = {k: wt / rels[k] for k in rels}
        try:
            runs_sha = hashlib.sha256(paths["runs"].read_bytes()).hexdigest()
        except OSError as exc:
            raise _ref(f"the runs file {rels['runs']} recorded for the build is missing") from exc
    live_pair = None
    if building:
        assert live is not None
        live_pair = (live["executable"], live["argv"])
    interp_rel, interp_in = _command_binding_c3(raw.decode(errors="replace"), log_dir, wt, paths, live_pair, expected_cmd)
    if not building:
        r = recorded or {}
        if r.get("log_interpreter_rel") != interp_rel or r.get("log_interpreter_in_worktree") is not interp_in:
            raise _ref("seal-outcome.json: log_interpreter_rel/in_worktree differ from the logged command")
    try:
        meta = json.loads((logs_dir / "meta.json").read_text())
        if not isinstance(meta, dict):
            raise ValueError("not an object")
        start = _parse_utc(meta.get("start_utc"))
    except (OSError, ValueError) as exc:
        raise _ref(f"{log_dir}/meta.json unreadable or start_utc missing/unparseable: {exc}") from exc
    if meta.get("git_status") != "":
        raise _ref("logged run started from a dirty worktree (meta git_status is not empty)")
    commit = meta.get("commit")
    if building:
        if commit != head:
            raise _ref(f"logged run commit {commit!r} is not the build HEAD {head}")
        if "exit_code" in meta or "end_utc" in meta:
            raise _ref("logged run is not in progress (meta.json has end_utc or exit_code)")
    else:
        rec = recorded or {}
        if not (commit == rec.get("log_commit") == rec.get("build_head")):
            raise _ref("logged run commit differs from the recorded log_commit/build_head")
        if meta.get("exit_code") != 0 or isinstance(meta.get("exit_code"), bool):
            raise _ref("logged run did not exit 0 (meta exit_code missing or nonzero)")
        try:
            end = _parse_utc(meta.get("end_utc"))
        except ValueError as exc:
            raise _ref("logged run has no parseable end_utc") from exc
        if not end > start:
            raise _ref("logged run end_utc is not later than start_utc")
        want = SEAL_OUTCOME_LINE.format(manifest_sha256=rec.get("manifest_sha256"), log_dir=log_dir,
                                        outputs_manifest_sha256=rec.get("outputs_manifest_sha256"))  # fmt: skip
        try:
            lines = (logs_dir / "log.txt").read_text(errors="replace").splitlines()
        except OSError as exc:
            raise _ref("logged run log.txt unreadable") from exc
        if want not in [ln.strip() for ln in lines]:
            raise _ref("logged run log.txt has no completion line for this manifest digest and outputs digest")
    return {
        "log_command_sha256": hashlib.sha256(raw).hexdigest(), "log_start_utc": meta["start_utc"],
        "log_commit": commit, "build_head": commit, "log_runs_sha256": runs_sha,
        "log_runs_rel": rels["runs"], "log_cache_rel": rels["cache"], "log_out_rel": rels["out"],
        "log_interpreter_rel": interp_rel, "log_interpreter_in_worktree": interp_in,
    }  # fmt: skip


def record_object_sha256(record: dict[str, Any]) -> str:
    """Digest of the run ``record`` object as stored in ``runs/<RUN>.json`` (canonical JSON); the
    ``record_sha256`` of the seed binding is over the signed ``record.json`` bytes, which are not stored."""
    return hashlib.sha256(json.dumps(record, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def outputs_digest_map(records: dict[str, str]) -> dict[str, str]:
    """sha256 of every output text except ``seal-outcome.json`` itself (the file written last)."""
    return {k: hashlib.sha256(v.encode()).hexdigest() for k, v in sorted(records.items())
            if k != "seal-outcome.json"}  # fmt: skip


def _seal_outcome_c3(topo: dict[str, Any], log_dir: str | None, bind: dict[str, Any],
                     outputs: dict[str, str]) -> dict[str, Any]:  # fmt: skip
    """The one expected content of ``seal-outcome.json`` (shared by build and check)."""
    return {
        "schema": SEAL_OUTCOME_SCHEMA_C3, "head_arg": topo["U"], "verify_runs": True, "result": "OK",
        "log_dir": log_dir, "manifest_sha256": topo["manifest_sha256"],
        "log_command_sha256": bind["log_command_sha256"], "log_start_utc": bind["log_start_utc"],
        "log_commit": bind["log_commit"], "build_head": bind["build_head"],
        "log_runs_sha256": bind["log_runs_sha256"], "log_runs_rel": bind["log_runs_rel"],
        "log_cache_rel": bind["log_cache_rel"], "log_out_rel": bind["log_out_rel"],
        "log_interpreter_rel": bind["log_interpreter_rel"],
        "log_interpreter_in_worktree": bind["log_interpreter_in_worktree"],
        "outputs_sha256": outputs, "outputs_manifest_sha256": outputs_manifest_sha256(outputs),
        "effective_cache_dir": CACHE_REL, "effective_require_data": "1",  # clarification 14 (b)(2)
        "h1_caveat": _c3_module().H1_CAVEAT, "not_a_clinical_claim": True,
    }  # fmt: skip


def expected_seal_outcome_c3(
    text: str, records: dict[str, str], *, root: Path = ROOT, log_root: Path | None = None,
    wt_root: Path | None = None,
) -> tuple[dict[str, Any] | None, list[str]]:
    """The expectation for the stored outcome, derived from the stored file (only ``log_dir`` and
    the recorded values the log is checked against), the logged-runner files and the sealed manifest
    (``records['index.json']`` seal topology). Returns ``(expectation or None, problems)``."""
    try:
        o = json.loads(text)
        topo = json.loads(records["index.json"])["seal_topology"]
    except (ValueError, KeyError):
        return None, ["seal-outcome.json unreadable"]
    if not isinstance(o, dict):
        return None, ["seal-outcome.json is not an object"]
    ld = o.get("log_dir")
    if not isinstance(ld, str) or not _LOG_DIR.fullmatch(ld):
        return None, ["seal-outcome.json: log_dir is not <UTC>-<label>"]
    logs_dir = (log_root if log_root is not None else _test_logs_root(root)) / ld
    if not logs_dir.is_dir():
        return None, ["seal-outcome.json: log_dir does not exist under the test-logs root"]
    # the completion line must carry the digest recomputed from the files on disk, not the stored one
    recorded = {**o, "manifest_sha256": topo["manifest_sha256"],
                "outputs_manifest_sha256": outputs_manifest_sha256(outputs_digest_map(records))}  # fmt: skip
    try:
        bind = _log_binding_c3(logs_dir, ld, "", building=False, wt_root=wt_root or root, recorded=recorded)
    except ValueError as exc:
        return None, [f"seal-outcome.json: {exc}"]
    return _seal_outcome_c3(topo, ld, bind, outputs_digest_map(records)), []


def check_seal_outcome_c3(
    text: str, records: dict[str, str], *, root: Path = ROOT, log_root: Path | None = None,
    wt_root: Path | None = None,
) -> list[str]:
    """D-11: ``check`` does not re-run ``seal_problem``; it validates the whole committed outcome file
    (exact key set, every value) against the expectation derived from the logged-runner files."""
    want, bad = expected_seal_outcome_c3(text, records, root=root, log_root=log_root, wt_root=wt_root)
    if want is None:
        return bad
    o = json.loads(text)
    if set(o) != set(want):
        bad.append(f"seal-outcome.json: keys differ (missing {sorted(set(want) - set(o))}, "
                   f"unexpected {sorted(set(o) - set(want))})")  # fmt: skip
    for k in sorted(set(o) & set(want)):
        # type-strict comparison (True is not 1)
        if json.dumps(o[k], sort_keys=True) != json.dumps(want[k], sort_keys=True):
            bad.append(f"seal-outcome.json: {k} differs from the expectation")
    return bad


def refusal_record_c3(exc: C3Refusal, head: str = "") -> str:
    """The ``refusal.json`` text (D-8): the only file written on a refusal."""
    return json.dumps(
        {
            "schema": REFUSAL_SCHEMA_C3, "stop": exc.stop, "reason": exc.reason,
            "attempts": exc.attempts, "head": head,
            "created_utc": datetime.datetime.now(datetime.UTC).isoformat(timespec="seconds"),
            "not_a_clinical_claim": True,
        },
        indent=2, sort_keys=True,
    ) + "\n"  # fmt: skip


def write_records(records: dict[str, str], out: Path) -> None:
    for rel, text in records.items():
        p = Path(out) / rel
        p.parent.mkdir(mode=0o755, parents=True, exist_ok=True)
        p.write_text(text)


def check_records(records: dict[str, str], out: Path) -> list[str]:
    """Differences between the regenerated ``records`` and the files under ``out``."""
    out = Path(out)
    bad = []
    for rel, text in records.items():
        p = out / rel
        if not p.is_file():
            bad.append(f"missing: {rel}")
        elif p.read_text() != text:
            bad.append(f"differs: {rel}")
    have = {p.relative_to(out).as_posix() for p in out.rglob("*.json")} if out.is_dir() else set()
    bad += [f"extra: {r}" for r in sorted(have - set(records) - {"filter-consistency.json"})]
    return bad


def pfilt_record(
    run_id: str,
    cache: Path,
    *,
    root: Path = ROOT,
    git: Git | None = None,
    trust: dict[str, Any] | None = None,
) -> str:
    """The P-FILT smoke consistency record (case 4 part 12), bound like an evidence run."""
    git, manifest, seal, trust0 = _context(root, git)
    _c, _r, io, gen = _modules(root)
    c, p = PFILT
    b = bind_run(
        Path(cache) / run_id,
        run_id,
        c,
        p,
        manifest=manifest,
        seal=seal,
        git=git,
        trust=trust if trust is not None else trust0,
        root=root,
    )
    z_p, _a = gen.registry(gen.CASES[c][0])
    # exactly the files io.filter_consistency reads (no IDD or lateral files)
    names = [f"flu_z{z}.csv" for z in range(1, z_p + 1)]
    names += ["flu_charged_all.csv", f"flu_prim_z{z_p}.csv", "flu_ancestor.csv", "eflu_zp.csv"]
    with _verified_work(b, names) as work:
        fc = io.filter_consistency(work, int(b["case_json"]["histories"]), z_p)
    return str(
        io.dumps(
            {
                "schema": "ionmc-v3009-topas-pfilt-1",
                "run_id": run_id,
                "code_sha": b["record"]["code_sha"],
                "work_sha256": b["work_sha256"],
                "bundle": b["bundle"],
                "filter_consistency": fc,
            }
        )
    )


def _dumps_module(_out: Path) -> Any:
    """The TOPAS I/O module (its ``dumps`` writes every record)."""
    return _modules(ROOT)[2]


def _require_passed_smoke(out: Path, runs: list[tuple[int, int, str]]) -> None:
    """Campaign-2 build gate: ``<out>/pa-smoke.json`` written by ``smoke`` BEFORE the blind runs must
    exist, carry ``bitwise_equal`` true and the run id of the smoke run in ``runs``."""
    smoke_ids = [rid for c, p, rid in runs if (c, p) == C2_SMOKE]
    path = Path(out) / "pa-smoke.json"
    try:
        rec = json.loads(path.read_text())
    except (OSError, ValueError) as exc:
        raise RecordsError("PA smoke gate not passed before the blind runs") from exc
    if not (
        isinstance(rec, dict)
        and rec.get("bitwise_equal") is True
        and len(smoke_ids) == 1
        and rec.get("run_id") == smoke_ids[0]
    ):
        raise RecordsError("PA smoke gate not passed before the blind runs")


# frozen by A-13 clarification 14 (b)(3): the preflight refuses unless these are what it finds
ATTEMPTS_SHA256_C3 = "65d23b22219f77e0bef5f5a064deaa97a8f414e5ed865b560a4b1fbc55d579ff"
RUN_HEAD_C3 = "bde514e5095f66ac31e9eadb9ec6011c0813c563"
DEFAULT_TABLE_ID = "d882c587a07ef61e31aa60e1f979604066df15ab12256c363c3203a6b556d095"


def _cache_env_problem(root: Path = ROOT) -> str | None:
    """Clarification 14 (b)(2): the effective IONMC_CACHE_DIR must be the worktree data cache."""
    raw = os.environ.get("IONMC_CACHE_DIR", "")
    if not raw or Path(raw).resolve() != (root / CACHE_REL).resolve():
        return "IONMC_CACHE_DIR does not resolve to the worktree data cache"
    return None


def _euid() -> int:
    return os.geteuid()


def _replaceable_by_others(st: os.stat_result, path: Path, what: str) -> str | None:
    """Clarification 14 (b) correction 10: ``st`` (of ``path``) is the effective user's, not g/o
    writable."""
    if st.st_uid == _euid() and not st.st_mode & 0o022:
        return None
    return (
        f"{what} {path} is replaceable by other users (owner uid {st.st_uid}, mode "
        f"{stat.S_IMODE(st.st_mode):04o}; it must be owned by the effective user without group or "
        "other write permission)"
    )


def _anchor() -> Path:
    """Correction 15 (4): the home directory of the effective user (KeyError without an entry)."""
    return DEST_ANCHOR if DEST_ANCHOR is not None else Path(pwd.getpwuid(_euid()).pw_dir)


def _no_password_entry() -> str:
    return f"no password-database entry for uid {_euid()}"


def _uid_map_text() -> str | None:
    try:
        return Path("/proc/self/uid_map").read_text().strip()
    except OSError:
        return None


def _uid_map_text_is_identity(text: str) -> bool:
    return text.split() == ["0", "0", "4294967295"]


def _uid_map_is_identity() -> bool:
    text = _uid_map_text()
    # no namespace information: treated as identity, so that only the attested uid is accepted
    return True if text is None else _uid_map_text_is_identity(text)


def _overflow_uid() -> int:
    try:
        return int(Path("/proc/sys/kernel/overflowuid").read_text())
    except (OSError, ValueError):
        return 65534


def _anchor_parent_problem(pst: os.stat_result) -> str | None:
    """Correction 17 (2): the anchor's parent must be the attested directory (device and inode),
    owned by the attested host uid or, under a non-identity uid map only, by the overflow uid that
    renders it inside the user namespace."""
    want = ANCHOR_PARENT_ATTESTED
    if (pst.st_dev, pst.st_ino) != (want["dev"], want["ino"]):
        return (
            f"anchor parent identity dev {pst.st_dev} ino {pst.st_ino} differs from the attested "
            f"dev {want['dev']} ino {want['ino']} ({ATTESTATION_REQUEST})"
        )
    identity = _uid_map_is_identity()
    if pst.st_uid == want["uid"] or (not identity and pst.st_uid == _overflow_uid()):
        return None
    expected = (
        f"not the attested host uid {want['uid']} (identity uid map)"
        if identity
        else f"neither the attested host uid {want['uid']} nor the namespace overflow uid"
    )
    return f"anchor parent is owned by uid {pst.st_uid}, {expected} ({ATTESTATION_REQUEST})"


def _walk_chain(
    start_fd: int, start_name: str, through: tuple[int, int] | None = None
) -> tuple[int, str | None, tuple[int, int, int, int] | None]:
    """Correction 15 (2): verify the chain of the open directory ``start_fd`` on descriptors.

    Walks ".." from ``start_fd`` (left open and untouched) until the directory with the device and
    inode of the home anchor. Every directory up to and including it must be the effective user's
    and not group or other writable; the anchor's parent must not be group or other writable and
    must match the operator's attestation (``_anchor_parent_problem``). If ``through`` (device,
    inode) is given, a directory below the anchor on this walk must have that identity (correction
    18 (3)). Returns ``(directories verified, problem, anchor parent)`` with
    ``anchor parent = (uid, mode, dev, ino)`` on success; the count includes the anchor's parent."""
    flags = os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW | os.O_CLOEXEC
    try:
        anchor = _anchor()
    except KeyError:
        return 0, _no_password_entry(), None
    try:
        afd = os.open(anchor, flags)
    except OSError as exc:
        return 0, f"cannot open the home directory {anchor}: {type(exc).__name__}: {exc}", None
    cur, n, seen = -1, 0, through is None
    try:
        ast = os.fstat(afd)
        cur = os.dup(start_fd)
        while True:
            st = os.fstat(cur)
            if st.st_uid != _euid() or st.st_mode & 0o022:
                return n, (
                    f"chain directory #{n} above {start_name} is replaceable by other users (owner "
                    f"uid {st.st_uid}, mode {stat.S_IMODE(st.st_mode):04o}; it must be owned by "
                    "the effective user without group or other write permission)"
                ), None
            n += 1
            if (st.st_dev, st.st_ino) == (ast.st_dev, ast.st_ino):
                break
            seen = seen or (st.st_dev, st.st_ino) == through
            parent = os.open("..", flags, dir_fd=cur)
            os.close(cur)
            cur = parent
            pst = os.fstat(cur)
            if (pst.st_dev, pst.st_ino) == (st.st_dev, st.st_ino):  # the filesystem root
                return n, "destination is not under the home directory by its real chain", None
        if not seen:
            return n, "destination is not under the repository root by its real chain", None
        parent = os.open("..", flags, dir_fd=cur)  # of the anchor
        os.close(cur)
        cur = parent
        pst = os.fstat(cur)
        mode = stat.S_IMODE(pst.st_mode)
        if not stat.S_ISDIR(pst.st_mode):
            return n, "anchor parent is not a directory", None
        if mode & 0o022:
            return n, (
                f"anchor parent is writable by group or other (mode {mode:04o}, attested "
                f"{ANCHOR_PARENT_ATTESTED['mode']:04o}, {ATTESTATION_REQUEST})"
            ), None
        if problem := _anchor_parent_problem(pst):
            return n, problem, None
        return n + 1, None, (pst.st_uid, mode, pst.st_dev, pst.st_ino)
    finally:
        if cur >= 0:
            os.close(cur)
        os.close(afd)


def _chain_problem(out: Path) -> tuple[int, str | None]:
    """Clarification 14 (b): the lexical pre-open gate of --out, ``(entries checked, problem)``.

    --out lies inside ``DEST_ROOT``, which lies inside the home anchor, and no chain entry up to the
    anchor is a symbolic link or a non-directory. Paths are compared without resolving symbolic
    links. A ``..`` component is refused: the lexical chain would not be the one the kernel walks.
    Owners and modes are verified only on descriptors (``_walk_chain``)."""
    ap = Path(os.path.abspath(out))
    anchor = Path(os.path.abspath(_anchor()))
    root = Path(os.path.abspath(DEST_ROOT))
    if ap == root or not ap.is_relative_to(root):
        return 0, f"destination {out} is not inside the repository root {root}"
    if not root.is_relative_to(anchor):
        return 0, f"repository root {root} is not inside the home directory {anchor}"
    if ".." in out.parts:
        return 0, f"destination {out} contains a '..' component"
    with contextlib.suppress(FileNotFoundError, NotADirectoryError):
        if stat.S_ISLNK(os.lstat(ap).st_mode):
            return 0, f"destination {out} is a symbolic link"
    n = 0
    for d in ap.parents:
        st = os.lstat(d)
        if stat.S_ISLNK(st.st_mode):
            return n, f"chain directory {d} is a symbolic link"
        if not stat.S_ISDIR(st.st_mode):
            return n, f"chain entry {d} is not a directory"
        n += 1
        if d == anchor:
            break
    return n, None


def _open_root() -> int:
    """Correction 18 (2): the pinned repository root, resolved top-down.

    The attested anchor parent is opened by its attested pathname and accepted only with the
    attested identity and owner; every component of the root below it is then opened relative to
    the previous descriptor without following a symbolic link, and must be the effective user's
    and not group or other writable."""
    flags = os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW | os.O_CLOEXEC
    top = str(ANCHOR_PARENT_ATTESTED["path"])
    cur = os.open(top, flags)
    try:
        pst = os.fstat(cur)
        mode = stat.S_IMODE(pst.st_mode)
        if not stat.S_ISDIR(pst.st_mode):
            raise OSError("anchor parent is not a directory")
        if mode & 0o022:
            raise OSError(
                f"anchor parent is writable by group or other (mode {mode:04o}, attested "
                f"{ANCHOR_PARENT_ATTESTED['mode']:04o}, {ATTESTATION_REQUEST})"
            )
        if problem := _anchor_parent_problem(pst):
            raise OSError(problem)
        root = Path(os.path.abspath(DEST_ROOT))
        try:
            parts = root.relative_to(Path(top)).parts
        except ValueError:
            parts = ()
        if not parts:
            raise OSError(
                f"repository root {root} is not below the attested anchor parent {top}"
            )
        for part in parts:
            try:
                fd = os.open(part, flags, dir_fd=cur)
            except OSError as exc:
                raise OSError(
                    f"root component {part} cannot be opened: {type(exc).__name__}: {exc}"
                ) from exc
            os.close(cur)
            cur = fd
            st = os.fstat(cur)
            if st.st_uid != _euid() or st.st_mode & 0o022:
                raise OSError(
                    f"root component {part} is replaceable by other users (owner uid "
                    f"{st.st_uid}, mode {stat.S_IMODE(st.st_mode):04o})"
                )
    except BaseException:
        os.close(cur)
        raise
    return cur


def _root_id(rfd: int) -> tuple[int, int]:
    """Device and inode of the pinned root descriptor."""
    st = os.fstat(rfd)
    return st.st_dev, st.st_ino


def _rel_parts(out: Path) -> tuple[str, ...]:
    """The components of --out below the repository root (lexical; ``_chain_problem`` refuses
    '..'). An --out that is not strictly inside the root is an OSError."""
    root = Path(os.path.abspath(DEST_ROOT))
    try:
        parts = Path(os.path.abspath(out)).relative_to(root).parts
    except ValueError:
        parts = ()
    if not parts:
        raise OSError(f"destination {out} is not inside the repository root {root}")
    return parts


def _resolve_rel(rfd: int, rel_parts: tuple[str, ...]) -> tuple[int, int]:
    """Correction 16 (2): resolve ``rel_parts`` from the root descriptor, one component at a time,
    never following a symbolic link and never creating. Returns ``(parent_fd, dest_fd)``;
    ``dest_fd`` is -1 when the last component is absent. ``parent_fd`` is ``rfd`` itself for a
    single component; the caller owns ``rfd`` and closes the other descriptors."""
    flags = os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW | os.O_CLOEXEC
    *dirs, last = rel_parts
    cur = rfd
    try:
        for part in dirs:
            fd = os.open(part, flags, dir_fd=cur)
            if cur != rfd:
                os.close(cur)
            cur = fd
        try:
            return cur, os.open(last, flags, dir_fd=cur)
        except FileNotFoundError:
            return cur, -1
    except BaseException:
        if cur != rfd:
            os.close(cur)
        raise


@dataclass
class _Held:
    """Correction 20 (2): the descriptors of a kept inspection. ``dfd`` is -1 when --out is absent;
    ``parent`` is its parent; ``own_root`` is the root the inspection opened itself (-1 with the
    caller's). All are owned here; ``writable`` is the write-and-search permission read on the
    destination descriptor, or on the parent's when absent."""

    dfd: int
    parent: int
    own_root: int
    writable: bool
    absent: bool

    def same_identity(self, other: _Held) -> bool:
        """Correction 21 (2): both hold the same destination (dev, ino), or the same parent with
        the entry absent."""
        if self.absent != other.absent:
            return False
        try:
            mine = os.fstat(self.parent if self.absent else self.dfd)
            theirs = os.fstat(other.parent if other.absent else other.dfd)
        except OSError:
            return False
        return (mine.st_dev, mine.st_ino) == (theirs.st_dev, theirs.st_ino)

    def close(self) -> None:
        fds = {self.dfd, self.parent, self.own_root} - {-1}
        self.dfd = self.parent = self.own_root = -1
        for fd in fds:
            os.close(fd)


def _destination_state(out: Path, rfd: int | None = None) -> tuple[str, str | None]:
    """Clarification 14 (b) corrections 6 (2), 7 (2): ``(state, problem)`` of --out, both commands."""
    return _inspect_destination(out, rfd)[:2]


def _inspect_destination(
    out: Path, rfd: int | None = None, *, keep: bool = False
) -> tuple[str, str | None, tuple[str | None, str], _Held | None]:
    """``(state, problem, chain, held)``: the chain is inspected once (correction 13 (4)), so the returned
    ``chain = (violation, description)`` is the one the decision rests on. The lexical gate comes
    first, then the read-only resolution of --out from the verified root descriptor; the entry
    state, the pathname correspondence and the chain walk all use that one descriptor, the parent's
    when --out is absent (correction 19 (4)); nothing is created. The pinned root ``rfd`` is the caller's and stays open; without it one is opened and closed.
    With ``keep`` a successful inspection returns its open descriptors as ``held`` (correction 20
    (2)), which the caller closes; every other return closes them and gives ``held`` None."""
    try:
        lexical = _chain_problem(out)[1]
        if lexical:
            return "chain refused", lexical, (lexical, lexical), None
        unwalked = (None, "not walked: the destination entry is refused")
        own = parent = dfd = -1
        try:
            try:
                if rfd is None:
                    rfd = own = _open_root()
                root_id = _root_id(rfd)
                parts = _rel_parts(out)
            except OSError as exc:
                return "chain refused", str(exc), (str(exc), str(exc)), None
            try:
                parent, dfd = _resolve_rel(rfd, parts)
            except NotADirectoryError:
                return "not a directory", f"destination {out} is not a directory", unwalked, None
            except FileNotFoundError:  # only a component above --out can be missing here
                return "absent, parent unwritable", _parent_unwritable(out), unwalked, None
            except PermissionError:
                raise  # classified below as uninspectable
            except OSError as exc:
                why = (
                    "destination component cannot be opened relative to the repository root: "
                    f"{type(exc).__name__}: {exc}"
                )
                return "chain refused", why, (why, why), None
            if dfd >= 0:
                state, problem, writable = _inspect_entry_fd(dfd, out)
                corresponds = _same_directory(dfd, out)
            else:
                state, problem, writable = _inspect_absent(parent, out)
                corresponds = _still_absent(out) and _same_directory(parent, out.parent)
            if not corresponds:
                why = "destination path no longer corresponds to the inspected directory"
                return "moved", why, unwalked, None
            if problem:
                return state, problem, unwalked, None
            fd, name = (dfd, str(out)) if dfd >= 0 else (parent, str(out.parent))
            n, violation, info = _walk_chain(fd, name, through=root_id)
            if violation or info is None:
                return "chain refused", violation, (violation, str(violation)), None
            uid, mode, dev, ino = info
            ast = os.stat(_anchor())  # reported only; the walk verified it on a descriptor
            par, host = ANCHOR_PARENT_ATTESTED, ANCHOR_HOST_ATTESTED
            chain = (
                f"{n} directories verified by descriptor walk from the repository root {DEST_ROOT} via "
                f"{len(parts)} relative component(s) to {_anchor()}; anchor parent uid {uid} mode "
                f"{mode:04o} dev {dev} ino {ino}; attested {ATTESTATION_REQUEST}: anchor parent dev "
                f"{par['dev']} ino {par['ino']} host uid {par['uid']} mode {par['mode']:04o}; anchor "
                f"uid {ast.st_uid} mode {stat.S_IMODE(ast.st_mode):04o} dev {ast.st_dev} ino "
                f"{ast.st_ino}; attested anchor dev {host['dev']} ino {host['ino']} host uid "
                f"{host['uid']} mode {host['mode']:04o}; uid_map {_uid_map_text()!r}; "
                f"pinned root dev {root_id[0]} ino {root_id[1]}"
            )  # fmt: skip
            held = None
            if keep:
                if own < 0 and parent == rfd:
                    parent = os.dup(rfd)  # a single component: never hand over the caller's root
                held = _Held(dfd, parent, own, writable, dfd < 0)
                dfd = parent = own = -1  # ownership passed to the caller
            return state, None, (None, chain), held
        finally:
            close = {dfd, parent, own} - {-1}
            if own < 0 and rfd is not None:
                close.discard(rfd)  # the caller's pinned root stays open
            for fd in close:
                os.close(fd)
    except KeyError:
        why = _no_password_entry()
        return "uninspectable", why, (why, why), None
    except OSError as exc:
        why = f"destination {out} cannot be inspected: {type(exc).__name__}: {exc}"
        return "uninspectable", why, (why, why), None


def _parent_unwritable(out: Path) -> str:
    return f"no write permission on the --out parent {out.parent}"


def _still_absent(out: Path) -> bool:
    try:
        os.lstat(out)
    except FileNotFoundError:
        return True
    return False


def _inspect_absent(parent: int, out: Path) -> tuple[str, str | None, bool]:
    """``(state, problem, writable)`` of an absent --out, from the held descriptor of its parent."""
    if not os.access(".", os.W_OK | os.X_OK, dir_fd=parent):
        return "absent, parent unwritable", _parent_unwritable(out), False
    return "absent", None, True


def _inspect_entry_fd(dfd: int, out: Path) -> tuple[str, str | None, bool]:
    """``(state, problem, writable)`` of the open directory ``dfd`` (correction 19 (4)); ``out`` only names
    it in the messages. ``writable`` is False when not reached."""
    if problem := _replaceable_by_others(os.fstat(dfd), out, "destination"):
        return "replaceable by others", problem, False
    if not os.access(".", os.W_OK | os.X_OK, dir_fd=dfd):
        return "unwritable", f"no write permission on the destination {out}", False
    names = sorted(os.listdir(dfd))
    if not names:
        return "empty", None, True
    if names == ["refusal.json"] and stat.S_ISREG(
        os.stat("refusal.json", dir_fd=dfd, follow_symlinks=False).st_mode
    ):
        return "only refusal.json", None, True
    why = f"stale output directory {out}: not empty and not a previous refusal.json"
    return f"stale {names}", why, True


class _EnvironmentFailure(Exception):
    """An OSError from a named external operation (clarification 14 (c) environment class)."""


T = TypeVar("T")


def _external(op: Callable[[], T]) -> T:
    """Run a named external operation; only its OSError is an environment failure."""
    try:
        return op()
    except OSError as exc:
        raise _EnvironmentFailure(f"{type(exc).__name__}: {exc}") from exc


def _present(path: Path, kind: str) -> bool:
    """True if ``path`` exists as a regular file ("file") or directory ("dir"); a missing entry is
    False, any other OSError propagates."""
    try:
        st = os.stat(path)
    except (FileNotFoundError, NotADirectoryError):
        return False
    return stat.S_ISREG(st.st_mode) if kind == "file" else stat.S_ISDIR(st.st_mode)


def _preflight_footer(stop: str, message: str, prefix: str = "") -> None:
    """The classified line is always the last physical line; a multi-line message is printed before it."""
    lines = message.splitlines()
    if len(lines) > 1:
        for line in lines:
            print(f"diagnostic: {line}")
    print(f"PREFLIGHT REFUSED {stop}: {prefix}{' | '.join(lines)}", flush=True)


def _mem_available_kb() -> int | None:
    try:
        for ln in Path("/proc/meminfo").read_text().splitlines():
            if ln.startswith("MemAvailable:"):
                return int(ln.split()[1])
    except (OSError, ValueError, IndexError):
        pass
    return None


def _worktree_clean(root: Path = ROOT) -> bool:
    r = subprocess.run(["git", "status", "--porcelain"], cwd=root, capture_output=True, text=True, check=False)
    return r.returncode == 0 and not r.stdout.strip()


def _preflight_c3(a: argparse.Namespace) -> int:
    """``preflight --campaign 3`` (clarification 14 (b)(3)): the whole build pipeline in memory, nothing
    written; one report line per item, then ``PREFLIGHT OK`` or ``PREFLIGHT REFUSED <stop>: <reason>``."""
    import resource

    def item(key: str, value: Any) -> None:
        print(f"{key}: {value}", flush=True)

    rfd = -1  # the pinned root (correction 18 (2)), opened once
    held: _Held | None = None  # the inspected descriptors (correction 20 (2))
    try:
        # prerequisite phase: only the _external operations are environment failures
        if (why := _external(_cache_env_problem)) is not None:
            raise _ref(why)
        cache_dir = Path(os.environ["IONMC_CACHE_DIR"])
        item("IONMC_CACHE_DIR", os.environ["IONMC_CACHE_DIR"])
        item("IONMC_REQUIRE_DATA", os.environ.get("IONMC_REQUIRE_DATA"))
        if os.environ.get("IONMC_REQUIRE_DATA") != "1":
            raise _ref("IONMC_REQUIRE_DATA is not 1")
        if not a.runs:
            raise _ref("preflight needs --runs FILE")
        if not a.log_dir_name:
            raise _ref("preflight --campaign 3 needs --log-dir-name <UTC>-<label> (the logged run)")
        logs_root = _test_logs_root(ROOT)
        item("test-logs root", logs_root)
        table = cache_dir / "derived" / f"nuclear-ion-{DEFAULT_TABLE_ID}.npz"
        cached = _external(
            lambda: _present(table, "file") and _present(table.with_suffix(".json"), "file")
        )
        item("default nuclear-ion table", f"{table} exists={cached}")
        if not cached:
            raise _ref(f"nuclear-ion table {DEFAULT_TABLE_ID} is not in {cache_dir}")
        raw_runs = _external(a.runs.read_bytes)
        runs_sha = hashlib.sha256(raw_runs).hexdigest()
        item("attempts file", f"{a.runs} sha256={runs_sha}")
        if runs_sha != ATTEMPTS_SHA256_C3:
            raise _ref(f"the attempts file digest is not the frozen {ATTEMPTS_SHA256_C3}")
        attempts = parse_runs_c3(raw_runs.decode())
        listed = sorted({r for _c, _p, rs in attempts for r in rs})
        incomplete = _external(lambda: [
            r for r in listed
            if not all(_present(a.cache / r / f, "file")
                       for f in ("record.json", "request.json", "stdout.txt", "stderr.txt"))
            or not _present(a.cache / r / "work", "dir")
        ])  # fmt: skip
        item("cache root", a.cache)
        item(f"run directories ({len(listed)})", ",".join(listed))
        if incomplete:
            raise _ref(f"incomplete run directories: {incomplete}")
        try:
            rfd = _open_root()
        except OSError as exc:
            item("destination chain", str(exc))
            raise _ref(str(exc)) from exc
        state, problem, (violation, chain_text), held = _inspect_destination(a.out, rfd, keep=True)
        item("destination", f"{a.out} {state}")
        item("destination chain", chain_text)
        if problem or violation or held is None:
            raise _ref(str(problem or violation))
        head = _external(lambda: default_git().rev_parse("HEAD"))
        clean = _external(_worktree_clean)
        item("HEAD", f"{head} clean={clean}")
        if not re.fullmatch(r"[0-9a-f]{40}", head) or not clean:
            raise _ref("HEAD is not a clean 40-hex commit")
        label = "--out parent" if held.absent else "--out"
        shown = a.out.parent if held.absent else a.out
        item(f"write permission {label}", f"{shown} {held.writable} (held descriptor)")
        if not held.writable:
            raise _ref(f"no write permission on the {label} {shown}")
        ok = os.access(logs_root, os.W_OK)
        item("write permission log root", f"{logs_root} {ok}")
        if not ok:
            raise _ref(f"no write permission on the log root {logs_root}")
        # pipeline phase: every escaping exception, OSError included, is an unexpected failure
        recs = build_records_c3(
            attempts, a.cache, log_dir_name=a.log_dir_name, verify_seal=True, command="preflight",
            runs_path=a.runs, out_path=a.out, runs_sha256=runs_sha,
        )  # fmt: skip
        idx = json.loads(recs["index.json"])
        item("designated run HEAD", idx["designated_run_head"])
        if idx["run_head"] != RUN_HEAD_C3 or idx["designated_run_head"] != RUN_HEAD_C3:
            raise _ref(f"the run head is not the frozen {RUN_HEAD_C3}")
        item("seal manifest sha256", idx["seal_topology"]["manifest_sha256"])
        item("seed ledger sha256", _read_ledger(ROOT)[0])
        item("seal re-verification at U", f"OK ({len(recs)} records assembled in memory)")
        sys.path.insert(0, str(HERE))
        try:
            for m in ("v3009_grade", "v3009_c3"):
                try:
                    importlib.import_module(m)
                except Exception as exc:  # noqa: BLE001 - any import failure is a prerequisite failure
                    item(f"import {m}", f"exception {type(exc).__name__}: {exc}")
                    raise _ref(f"grader module {m} does not import under this environment") from exc
                item(f"import {m}", "ok")
        finally:
            sys.path.remove(str(HERE))
        item("MemAvailable kB", _mem_available_kb())
        item("peak RSS kB", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        # correction 21 (2): the complete inspection again, on the same pinned root
        _state, problem2, (violation2, _), held2 = _inspect_destination(a.out, rfd, keep=True)
        try:
            reason = problem2 or violation2
            if reason is None and held2 is not None and not held.same_identity(held2):
                reason = "the destination or its parent is no longer the inspected directory"
            if reason is None and held2 is None:
                reason = "re-inspection returned no descriptor"
            item("final re-inspection", "unchanged" if reason is None else reason)
            if reason is not None:
                raise _ref(f"destination changed during preflight: {reason}")
        finally:
            if held2 is not None:
                held2.close()
        print("PREFLIGHT OK")  # the last statement: the descriptors close after the verdict
        return 0
    except ValueError as exc:
        if isinstance(exc, C3Refusal):
            stop, reason = exc.stop, exc.reason
        else:
            stop = STOP_C3 if STOP_C3 in str(exc) else STOP_REF
            reason = str(exc).split(f"{stop}: ", 1)[-1]
        _preflight_footer(stop, reason)
        return 2
    except _EnvironmentFailure as exc:
        cause = exc.__cause__
        _preflight_footer(STOP_REF, str(cause), f"environment failure {type(cause).__name__}: ")
        return 2
    except Exception as exc:  # noqa: BLE001 - the final boundary: every failure ends in a classified line
        _preflight_footer(STOP_REF, str(exc), f"unexpected failure {type(exc).__name__}: ")
        return 2
    finally:
        if held is not None:
            held.close()
        if rfd >= 0:
            os.close(rfd)


def _open_destination(out: Path, rfd: int) -> int:
    """Clarification 14 (b) correction 11 (2): a verified descriptor of --out (created if absent),
    resolved from the pinned root descriptor ``rfd`` (corrections 16 (2), 18 (2)).

    Correction 19 (2): an absent --out is created only after the held parent passed the walk
    through the pinned root and the parent pathname is still that directory; the opened destination
    must be the one the pathname names. The build writes only relative to the returned descriptor.
    A directory created here that then fails is left in place (correction 18 (4))."""
    moved = "destination path no longer corresponds to the held directory"
    parts = _rel_parts(out)
    parent = -1
    try:
        parent, dfd = _resolve_rel(rfd, parts)
        root_id = _root_id(rfd)
        created = dfd < 0
        if created:
            if problem := _walk_chain(parent, str(out.parent), through=root_id)[1]:
                raise OSError(problem)
            if not _same_directory(parent, out.parent):
                raise OSError(moved)
            os.mkdir(parts[-1], 0o755, dir_fd=parent)
            flags = os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW | os.O_CLOEXEC
            dfd = os.open(parts[-1], flags, dir_fd=parent)
        try:
            if not _same_directory(dfd, out):
                raise OSError(
                    moved + (" (the created destination directory was left in place)" if created else "")
                )
            try:
                _verify_destination(dfd, out, root_id)
            except OSError as exc:
                if created:
                    raise OSError(f"{exc}: the created destination directory was left in place") from exc
                raise
        except BaseException:
            os.close(dfd)
            raise
        return dfd
    finally:
        if parent >= 0 and parent != rfd:
            os.close(parent)


def _verify_destination(dfd: int, out: Path, root_id: tuple[int, int]) -> None:
    """Owner, mode, listing and descriptor-walked chain of the open destination, which must pass
    through the pinned root ``root_id`` (correction 18 (3)); ``out`` only names it in the message."""
    st = os.fstat(dfd)
    if st.st_uid != _euid() or st.st_mode & 0o022:
        raise OSError(
            f"destination {out} is replaceable by other users (owner uid {st.st_uid}, mode "
            f"{stat.S_IMODE(st.st_mode):04o}; it must be owned by the effective user without "
            "group or other write permission)"
        )
    names = sorted(os.listdir(dfd))
    if names and not (
        names == ["refusal.json"]
        and stat.S_ISREG(os.stat("refusal.json", dir_fd=dfd, follow_symlinks=False).st_mode)
    ):
        raise OSError(f"stale output directory {out}: not empty and not a previous refusal.json")
    # correction 15 (2): at open and before publishing
    if problem := _walk_chain(dfd, str(out), through=root_id)[1]:
        raise OSError(problem)


def _same_directory(dfd: int, out: Path) -> bool:
    """Correction 12 (3): the pathname ``out``, not followed, is still the directory of ``dfd``."""
    try:
        st_path = os.lstat(out)
    except OSError:
        return False
    st_fd = os.fstat(dfd)
    return stat.S_ISDIR(st_path.st_mode) and (st_path.st_dev, st_path.st_ino) == (
        st_fd.st_dev,
        st_fd.st_ino,
    )


def _create_rel(dfd: int, rel: str, text: str) -> None:
    """Exclusively create ``rel`` below the directory descriptor ``dfd`` (mode 0o644 and umask)."""
    parts = rel.split("/")
    for i in range(1, len(parts)):
        with contextlib.suppress(FileExistsError):
            os.mkdir("/".join(parts[:i]), 0o755, dir_fd=dfd)
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW | os.O_CLOEXEC
    fd = os.open(rel, flags, 0o644, dir_fd=dfd)
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        fh.write(text)


def _write_refusal(dfd: int, c: C3Refusal) -> None:
    """Replace ``refusal.json`` in ``dfd`` atomically; no existing entry is ever opened."""
    # unpredictable name, exclusive creation; the kernel applies the process umask to 0o644
    name = f".refusal-{secrets.token_hex(8)}.tmp"
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW | os.O_CLOEXEC
    fd = os.open(name, flags, 0o644, dir_fd=dfd)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(refusal_record_c3(c, _head_or_empty()))
        os.replace(name, "refusal.json", src_dir_fd=dfd, dst_dir_fd=dfd)
    except BaseException:
        with contextlib.suppress(OSError):
            os.unlink(name, dir_fd=dfd)
        raise


def _main_c3(a: argparse.Namespace) -> int:
    """``build|check|preflight --campaign 3`` (a refusal writes only ``refusal.json`` on build; exit 2)."""
    if a.cmd == "preflight":
        return _preflight_c3(a)
    dfd = -1  # build: the destination, opened once before record assembly (correction 13 (3))
    rfd = -1  # build: the pinned root, resolved once (correction 18 (2))
    try:
        if a.cmd == "build":
            try:
                rfd = _open_root()
            except OSError as exc:
                print(f"refused: {STOP_REF}: {exc}: refusal.json not written", file=sys.stderr)
                return 2
        try:
            if a.cmd == "build" and (why := _cache_env_problem()) is not None:
                raise _ref(why)
            if not a.runs:
                raise _ref(f"{a.cmd} needs --runs FILE")
            if a.cmd == "build" and not a.log_dir_name:
                raise _ref("build --campaign 3 needs --log-dir-name <UTC>-<label> (the logged seal run)")
            if a.cmd == "build":  # F2: a clean destination (missing, empty or a previous refusal only)
                if (problem := _destination_state(a.out, rfd)[1]) is not None:
                    raise _ref(problem)
                try:
                    dfd = _open_destination(a.out, rfd)
                except OSError as exc:
                    print(f"refused: {STOP_REF}: {exc}: refusal.json not written", file=sys.stderr)
                    return 2
            raw_runs = a.runs.read_bytes()
            attempts = parse_runs_c3(raw_runs.decode())
            recs = build_records_c3(
                attempts, a.cache, log_dir_name=a.log_dir_name, verify_seal=a.cmd == "build",
                runs_path=a.runs, out_path=a.out, runs_sha256=hashlib.sha256(raw_runs).hexdigest(),
            )  # fmt: skip
        except ValueError as exc:
            c = exc if isinstance(exc, C3Refusal) else C3Refusal(
                STOP_C3 if STOP_C3 in str(exc) else STOP_REF, str(exc), []
            )
            print(f"refused: {c}", file=sys.stderr)
            if a.cmd == "build":
                # before the destination was opened, the path decides; afterwards the descriptor
                if dfd < 0 and (problem := _destination_state(a.out, rfd)[1]) is not None:
                    # never beside old evidence
                    print(f"{a.out}: {problem}: refusal.json not written", file=sys.stderr)
                    return 2
                try:
                    if dfd < 0:
                        dfd = _open_destination(a.out, rfd)
                    else:  # never beside old evidence
                        _verify_destination(dfd, a.out, _root_id(rfd))
                    if not _same_directory(dfd, a.out):  # correction 19 (3): before any write
                        print(
                            f"refused: {STOP_REF}: destination path changed during publication: "
                            f"{a.out}: refusal.json not written",
                            file=sys.stderr,
                        )
                        return 2
                    _write_refusal(dfd, c)
                    if not _same_directory(dfd, a.out):
                        print(
                            f"{a.out}: destination path changed during publication: "
                            "refusal.json may be outside the reported path",
                            file=sys.stderr,
                        )
                except OSError as err:  # the refusal stands; only its record is missing
                    why = f"{type(err).__name__}: {err}"
                    print(f"{a.out}: {why}: refusal.json not written", file=sys.stderr)
            return 2
        if a.cmd == "build":
            try:  # correction 11 (3): the directory may have changed during record assembly
                _verify_destination(dfd, a.out, _root_id(rfd))
            except OSError as exc:
                print(f"refused: {STOP_REF}: {exc}: refusal.json not written", file=sys.stderr)
                return 2
            changed = f"refused: {STOP_REF}: destination path changed during publication: {a.out}"
            try:
                # correction 14 (4): identity before anything is removed or written, and after
                if not _same_directory(dfd, a.out):
                    print(changed, file=sys.stderr)
                    return 2
                with contextlib.suppress(FileNotFoundError):
                    os.unlink("refusal.json", dir_fd=dfd)
                for rel, text in recs.items():
                    _create_rel(dfd, rel, text)
                if not _same_directory(dfd, a.out):  # correction 12 (3): nothing is deleted
                    print(changed, file=sys.stderr)
                    return 2
            except OSError as exc:  # what was written stays; nothing is deleted
                why = f"record write failed after verification: {exc}"
                print(f"refused: {STOP_REF}: {why}", file=sys.stderr)
                return 2
            print(f"wrote {len(recs)} records under {a.out}")
            print(SEAL_OUTCOME_LINE.format(
                manifest_sha256=json.loads(recs["seal-outcome.json"])["manifest_sha256"], log_dir=a.log_dir_name,
                outputs_manifest_sha256=json.loads(recs["seal-outcome.json"])["outputs_manifest_sha256"],
            ))  # fmt: skip
            return 0
    finally:
        if dfd >= 0:
            os.close(dfd)
        if rfd >= 0:
            os.close(rfd)
    path = a.out / "seal-outcome.json"
    stored = path.read_text() if path.is_file() else None  # one read: validated and compared
    bad = check_seal_outcome_c3(stored, recs) if stored is not None else ["missing: seal-outcome.json"]
    if stored is not None:  # the stored file must equal the fully validated expectation, byte for byte
        want, _why = expected_seal_outcome_c3(stored, recs)
        if want is not None:
            recs["seal-outcome.json"] = _modules(ROOT)[2].dumps(want)
            if stored != recs["seal-outcome.json"]:  # the validated text itself, not a later read
                bad.append("differs: seal-outcome.json")
    bad += [b for b in check_records(recs, a.out) if b not in bad]
    for b in bad:
        print(b)
    print("records match a fresh regeneration" if not bad else "RECORDS DIFFER")
    return 1 if bad else 0


def _head_or_empty() -> str:
    try:
        return default_git().rev_parse("HEAD")
    except ValueError:
        return ""


def main(argv: list[str] | None = None) -> int:
    ap = _build_parser()
    a = ap.parse_args(argv)
    if a.out is None:
        a.out = ROOT / {2: OUT_C2_REL, 3: OUT_C3_REL}.get(a.campaign, OUT_REL)
    try:
        if a.cmd == "preflight" and a.campaign != 3:
            raise RecordsError("preflight needs --campaign 3")
        if a.campaign == 3 and a.cmd in ("build", "check", "preflight"):
            return _main_c3(a)
        if a.cmd == "pfilt":
            if not a.run:
                raise RecordsError("pfilt needs --run REF-id")
            text = pfilt_record(a.run, a.cache)
            a.out.mkdir(parents=True, exist_ok=True)
            (a.out / "filter-consistency.json").write_text(text)
            return 0
        if a.cmd == "smoke":
            if a.campaign != 2 or not a.run:
                raise RecordsError("smoke needs --campaign 2 and --run REF-id of the smoke run")
            rec = smoke_record_c2(a.run, a.cache)
            a.out.mkdir(parents=True, exist_ok=True)
            (a.out / "pa-smoke.json").write_text(_dumps_module(a.out).dumps(rec))
            n_eq = sum(1 for v in rec["scorers"].values() if v["bitwise_equal"])
            print(f"PA smoke: {n_eq}/{len(rec['scorers'])} scorers bitwise equal; {rec['verdict']}")
            return 0 if rec["bitwise_equal"] else 2
        if not a.runs:
            raise RecordsError(f"{a.cmd} needs --runs FILE")
        runs = parse_runs(a.runs.read_text())
        if a.cmd == "build" and a.campaign == 2:
            _require_passed_smoke(a.out, runs)
        recs = build_records(runs, a.cache, campaign=a.campaign)
        if a.cmd == "build":
            write_records(recs, a.out)
            print(f"wrote {len(recs)} records under {a.out}")
            return 0
        bad = check_records(recs, a.out)
        for b in bad:
            print(b)
        print("records match a fresh regeneration" if not bad else "RECORDS DIFFER")
        return 1 if bad else 0
    except ValueError as exc:  # RecordsError and the TOPAS reader's TopasIoError
        print(f"refused: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
