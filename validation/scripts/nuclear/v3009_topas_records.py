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
import hashlib
import importlib.util
import json
import re
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path
from typing import Any, NamedTuple

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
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
# the STOP label of A-13 clarification 6 (b); every campaign-3 binding refusal carries it
STOP_C3 = "TOPAS bundle or run before the seal"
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


def default_git(root: Path = ROOT) -> Git:
    def run(*a: str) -> subprocess.CompletedProcess[bytes]:
        return subprocess.run(["git", *a], cwd=root, capture_output=True, check=False)

    def blob(rev: str, path: str) -> bytes:
        r = run("show", f"{rev}:{path}")
        if r.returncode:
            raise RecordsError(f"{path} is not readable at {rev}")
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

    return Git(blob, blob_id, rev_parse, is_ancestor, parents, adders, touching)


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
        try:
            parse_seal_note(git.blob(rev, PLAN_REL).decode(), 3)
        except (RecordsError, UnicodeDecodeError):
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
    to the c3 bundles, the c3 frozen and seal manifests (A-13 clarifications 6 (b) and 12) and
    every refusal carries the STOP label ``STOP_C3``."""
    try:
        return _bind_run(
            run_dir, run_id, case, part, manifest=manifest, seal=seal, git=git, trust=trust,
            root=root, head=head, campaign=campaign,
        )  # fmt: skip
    except RecordsError as exc:
        if campaign == 3 and STOP_C3 not in str(exc):
            raise RecordsError(f"{STOP_C3}: {exc}") from exc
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
        need(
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
        need(git.is_ancestor(code_sha, head), f"code_sha is not an ancestor of {head}")
        need(code_sha != sc, "code_sha is the seal commit U itself")
        need(
            git.is_ancestor(seal["seal_review_head"], code_sha),
            "code_sha does not descend from the seal review head",
        )
    need(git.is_ancestor(sc, code_sha), "code_sha does not descend from the seal commit")
    need(
        git.blob_id(code_sha, seal_rel) == git.blob_id(sc, seal_rel),
        f"{seal_rel} changed between the seal commit and code_sha",
    )
    # the frozen-bundle manifest was first committed after its seal commit (S8a; campaign 2: the
    # c2 manifest after U; campaign 3: after the seal note), so it has no blob there; it stays
    # pinned to HEAD
    need(
        git.blob_id(code_sha, frozen_rel) == git.blob_id(head, frozen_rel),
        f"{frozen_rel} changed since code_sha",
    )
    sm = json.loads(git.blob(sc, seal_rel))
    if campaign == 3:  # clarification 12 (a): the note's sealing_head_sha is the manifest bind_sha T
        need(sm.get("bind_sha") == seal["sealing_head_sha"], "seal-manifest bind_sha != note")
    else:
        need(sm.get("seal_sha") == seal["sealing_head_sha"], "seal-manifest seal_sha != note")
    return {
        "record": rec,
        "transfer_files": transfer.get("files", {}),
        "bundle": name,
        "log": log,
        "work_sha256": common.digest(inv),
        "bundle_files": bundle_files,
        "work_dir": str(run_dir / "work"),
        "case_json": case_json,
        "case": case,
        "part": part,
    }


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
        raise RecordsError(f"{STOP_C3}: the campaign-3 records builder is not implemented here")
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
            curves.append(io.part_curves(Path(b["work_dir"]), b["case_json"], z_p, thin))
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
    work = Path(b["work_dir"])
    n = int(b["case_json"]["histories"])
    per: dict[str, Any] = {}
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
            curves.append(
                io.part_curves(Path(b["work_dir"]), b["case_json"], z_p, thin, pa=thin, pv=thin)
            )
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


def write_records(records: dict[str, str], out: Path) -> None:
    for rel, text in records.items():
        p = Path(out) / rel
        p.parent.mkdir(parents=True, exist_ok=True)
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
    fc = io.filter_consistency(Path(b["work_dir"]), int(b["case_json"]["histories"]), z_p)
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


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=("build", "check", "pfilt", "smoke"))
    ap.add_argument("--runs", type=Path)
    ap.add_argument("--run")
    ap.add_argument("--cache", type=Path, default=ROOT / ".ionmc-cache/reference-runs")
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--campaign", type=int, choices=(1, 2), default=1)
    a = ap.parse_args(argv)
    if a.out is None:
        a.out = ROOT / (OUT_C2_REL if a.campaign == 2 else OUT_REL)
    try:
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
