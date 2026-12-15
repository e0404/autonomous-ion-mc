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
FROZEN_REL = f"{RESULTS_REL}/topas-frozen-bundles.json"
PLAN_REL = "validation/plans/v3-009-acceptance.md"
TRUST_REL = "infrastructure/keys/trusted_attestation_keys.json"
BUNDLES_REL = "validation/reference_cases/topas"
INDEX_SCHEMA = "ionmc-v3009-topas-records-index-1"
CASE_SCHEMA = "ionmc-v3009-topas-case-1"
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

    return Git(blob, blob_id, rev_parse, is_ancestor)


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
    """The fenced ```json seal note of the plan for ``campaign`` (1 or 2).

    Candidates are the blocks that parse to a dict with ``seal_manifest_commit``; a candidate's
    campaign is ``d.get("campaign", 1)``. Campaign 1 carries exactly ``SEAL_KEYS``; campaign 2
    exactly ``SEAL_KEYS`` plus ``campaign``."""
    cands = []
    for chunk in plan_text.split("```json")[1:]:
        body = chunk.split("```", 1)[0]
        try:
            d = json.loads(body)
        except ValueError:
            continue
        if isinstance(d, dict) and "seal_manifest_commit" in d:
            c = d.get("campaign", 1)
            if not isinstance(c, int) or isinstance(c, bool) or c not in (1, 2):
                raise RecordsError(f"the seal note campaign must be 1 or 2, got {c!r}")
            cands.append((c, d))
    found = [d for c, d in cands if c == campaign]
    if len(found) != 1:
        raise RecordsError(
            f"expected exactly one seal note for campaign {campaign}, found {len(found)}"
        )
    note = found[0]
    keys = set(SEAL_KEYS) | ({"campaign"} if campaign == 2 else set())
    if set(note) != keys:
        raise RecordsError(f"the campaign-{campaign} seal note must carry exactly the keys {sorted(keys)}")
    if any(not isinstance(note[k], str) for k in SEAL_KEYS):
        raise RecordsError(f"the seal note must carry the string keys {SEAL_KEYS}")
    out: dict[str, Any] = {k: note[k] for k in SEAL_KEYS}
    if campaign == 2:
        out["campaign"] = 2
    return out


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
    """All bindings of one run (module docstring); returns the verified facts."""
    if campaign == 2:
        raise RecordsError("campaign 2 records are not implemented yet")
    common, rrr, io, _gen = _modules(root)
    run_dir = Path(run_dir)
    name = f"v3009-{case}-p{part}"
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
        case_json = io.read_bundle(bdir, manifest)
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
    need(git.is_ancestor(sc, code_sha), "code_sha does not descend from the seal commit")
    need(
        git.blob_id(code_sha, SEAL_MANIFEST_REL) == git.blob_id(sc, SEAL_MANIFEST_REL),
        f"{SEAL_MANIFEST_REL} changed between the seal commit and code_sha",
    )
    # the frozen-bundle manifest was first committed after the campaign-1 seal commit (S8a), so it
    # has no blob there; it stays pinned to HEAD (seal 2 did not touch it)
    need(
        git.blob_id(code_sha, FROZEN_REL) == git.blob_id(head, FROZEN_REL),
        f"{FROZEN_REL} changed since code_sha",
    )
    sm = json.loads(git.blob(sc, SEAL_MANIFEST_REL))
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
    manifest = json.loads(git.blob("HEAD", FROZEN_REL))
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


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=("build", "check", "pfilt"))
    ap.add_argument("--runs", type=Path)
    ap.add_argument("--run")
    ap.add_argument("--cache", type=Path, default=ROOT / ".ionmc-cache/reference-runs")
    ap.add_argument("--out", type=Path, default=ROOT / OUT_REL)
    ap.add_argument("--campaign", type=int, choices=(1, 2), default=1)
    a = ap.parse_args(argv)
    try:
        if a.cmd == "pfilt":
            if not a.run:
                raise RecordsError("pfilt needs --run REF-id")
            text = pfilt_record(a.run, a.cache)
            a.out.mkdir(parents=True, exist_ok=True)
            (a.out / "filter-consistency.json").write_text(text)
            return 0
        if not a.runs:
            raise RecordsError(f"{a.cmd} needs --runs FILE")
        recs = build_records(parse_runs(a.runs.read_text()), a.cache, campaign=a.campaign)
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
