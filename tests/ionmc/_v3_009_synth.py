"""Shared synthetic signed TOPAS cache of the V3-009 records and grader tests (throwaway key,
synthetic outputs, the real committed bundles read only, injected fake git).  Not a clinical
claim."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import sys
from collections.abc import Callable
from pathlib import Path
from typing import Any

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


REC = _mod("_v3009_records_test", SELF_ROOT / "validation/scripts/nuclear/v3009_topas_records.py")
TIO = _mod("_v3009_topas_io_helpers", ROOT / "tests/ionmc/test_v3_009_topas_io.py")
CODE = "c0de" * 10
SEAL_COMMIT = "5ea1" * 10
SEALING_HEAD = "beef" * 10
KEY = attest.generate_keypair()
TRUST = {"reference-runner": {KEY.key_id: KEY.public_key.hex()}}
PLAN = (
    "intro\n```json\n"
    + json.dumps(
        {k: "x" * 7 for k in REC.SEAL_KEYS}
        | {"seal_manifest_commit": SEAL_COMMIT, "sealing_head_sha": SEALING_HEAD}
    )
    + "\n```\n"
)
SEAL_MANIFEST = json.dumps({"seal_sha": SEALING_HEAD}).encode()
FROZEN = (ROOT / REC.FROZEN_REL).read_bytes()
FROZEN_C2 = (ROOT / REC.FROZEN_C2_REL).read_bytes()
SEAL2_COMMIT = "5eb2" * 10  # U of campaign 2
SEALING_HEAD2 = "5ea2" * 10
NOTE2 = {k: "x" * 7 for k in REC.SEAL_KEYS} | {
    "campaign": 2, "seal_manifest_commit": SEAL2_COMMIT, "sealing_head_sha": SEALING_HEAD2,
}  # fmt: skip
PLAN2 = PLAN + "campaign 2\n```json\n" + json.dumps(NOTE2) + "\n```\n"
SEAL_MANIFEST2 = json.dumps({"seal_sha": SEALING_HEAD2}).encode()
TRUST_FILE = json.dumps(
    {"reference-runner": [{"key_id": KEY.key_id, "public_key": KEY.public_key.hex()}]}
).encode()


class FakeGit:
    """Blobs of the synthetic repository: bundles and the frozen manifest from the worktree."""

    def __init__(self, c2: bool = False) -> None:
        self.over: dict[tuple[str, str], bytes] = {}
        self.descendants = {CODE}
        self.seals = {SEAL_COMMIT, SEAL2_COMMIT} if c2 else {SEAL_COMMIT}
        self.c2 = c2
        if c2:  # the manifest at U is the campaign-2 seal manifest; the c1 one stays at SEAL_COMMIT
            self.over[(SEAL2_COMMIT, REC.SEAL_MANIFEST_REL)] = SEAL_MANIFEST2
            self.over[(CODE, REC.SEAL_MANIFEST_REL)] = SEAL_MANIFEST2

    def blob(self, rev: str, path: str) -> bytes:
        if (rev, path) in self.over:
            return self.over[(rev, path)]
        fixed = {
            REC.PLAN_REL: (PLAN2 if self.c2 else PLAN).encode(),
            REC.FROZEN_C2_REL: FROZEN_C2,
            REC.SEAL_MANIFEST_REL: SEAL_MANIFEST,
            REC.TRUST_REL: TRUST_FILE,
            REC.FROZEN_REL: FROZEN,
        }
        return fixed[path] if path in fixed else (ROOT / path).read_bytes()

    def blob_id(self, rev: str, path: str) -> str:
        return hashlib.sha1(self.blob(rev, path)).hexdigest()

    def rev_parse(self, rev: str) -> str:
        return rev

    def is_ancestor(self, a: str, b: str) -> bool:
        return a in self.seals and b in self.descendants

    def git(self) -> Any:
        return REC.Git(self.blob, self.blob_id, self.rev_parse, self.is_ancestor)


HAD012 = """G4WT0 >
-------- WWWW ------- G4Exception-START -------- WWWW -------
*** G4Exception : had012
      issued by : G4HadronicProcess:CheckResult()
Warning: Bad energy non-conservation detected, will re-sample the interaction

*** This is just a warning message. ***
-------- WWWW -------- G4Exception-END --------- WWWW -------
"""


def stdout_text(histories: int, extra: str = HAD012) -> str:
    return (
        "G4WT0 > Begin processing for Run: 0, History: 0\n"
        + extra
        + "\nTOPAS run sequence complete.\n"
        + f"Particle source Beam: Total number of histories: {histories}\n"
        + "Particle source Demo: Total number of histories: 0\n"
    )


def make_run(
    cache: Path,
    case: int,
    part: int,
    *,
    z_p: int = 2,
    thin: bool = False,
    sign: bool = True,
    code: str = CODE,
    stdout: str | None = None,
    stderr: str = "",
    c2: bool = False,
    pa: float = 1.0,
    pv: float = 0.6,
    prefix: str | None = None,
    req_edit: Callable[[dict[str, Any]], None] | None = None,
    started_at: str = "2026-12-07T10:00:00+00:00",
    finished_at: str = "2026-12-07T10:00:12+00:00",
) -> str:
    bundle = ROOT / REC.BUNDLES_REL / f"{prefix or ('v3009c2' if c2 else 'v3009')}-{case}-p{part}"
    case_json = json.loads((bundle / "case.json").read_text())
    req = {
        "case": case_json,
        "code_sha": code,
        "dirty": False,
        "schema_version": 2,
        # frozen run settings of A-13 clarification 12 (d) (campaign 3 only)
        **(
            {"engine": {"engine": "topas"}, "gpu": False, "timeout_seconds": 1800}
            if prefix == "v3009c3"
            else {}
        ),
        "input_files": {
            f: {
                "sha256": hashlib.sha256((bundle / f).read_bytes()).hexdigest(),
                "bytes": (bundle / f).stat().st_size,
            }
            for f in ("case.json", "input.txt")
        },
    }
    if req_edit is not None:  # additive hook: tamper the request before it is signed over
        req_edit(req)
    cfg = common.digest(req)
    rid = f"REF-{cfg[:20]}-{part:08x}"
    d = cache / rid
    work = d / "work"
    TIO._write_part(work, case_json, z_p, thin, 1.0 + 0.01 * part, 5000)
    if (c2 or prefix == "v3009c3") and thin:
        TIO.write_pa_pv(work, z_p, 1.0 + 0.01 * part, pa=pa, pv=pv)
    for f in ("case.json", "input.txt"):
        (work / f).write_bytes((bundle / f).read_bytes())
    raw = json.dumps(req, sort_keys=True).encode()
    (d / "request.json").write_bytes(raw)
    inv = common.inventory(work, allow_internal_links=True)
    out_b = (stdout if stdout is not None else stdout_text(case_json["histories"])).encode()
    (d / "stdout.txt").write_bytes(out_b)
    (d / "stderr.txt").write_bytes(stderr.encode())
    rec: dict[str, Any] = {
        "schema_version": 3,
        "run_id": rid,
        "code_sha": code,
        "configuration_id": cfg,
        "engine": "topas",
        "task_id": "v3-009",
        "succeeded": True,
        "exit_code": 0,
        "timed_out": False,
        "missing_outputs": [],
        "seconds": 12.5,
        "started_at": started_at,
        "finished_at": finished_at,
        "output_files_sha256": common.digest(inv),
        "output_count": len(inv),
        "request_sha256": hashlib.sha256(raw).hexdigest(),
        "error": None,
        "stdout_sha256": hashlib.sha256(out_b).hexdigest(),
        "stderr_sha256": hashlib.sha256(stderr.encode()).hexdigest(),
        "stderr": {"bytes": len(stderr.encode()), "text": stderr, "truncated": False},
    }
    if sign:
        rec = attest.sign_record(rec, KEY, "reference-runner")
    (d / "record.json").write_text(json.dumps(rec))
    (d / "transfer-manifest.json").write_text(
        json.dumps({"engine": "topas", "files": {f"work/{k}": v for k, v in inv.items()}})
    )
    return rid


def make_case(cache: Path, case: int = 1, parts: tuple[int, ...] = (0, 1, 2, 3), **kw: Any):
    return [(case, p, make_run(cache, case, p, **kw)) for p in parts]


def c2_runs(cache: Path, **kw: Any) -> list[tuple[int, int, str]]:
    """Synthetic campaign-2 run set: blind THIN case 19 parts 0-3, report-only case 11 parts 4-7,
    the PA smoke (11, 13) (He: Z_P = 2, THIN)."""
    runs = [(19, p, make_run(cache, 19, p, thin=True, c2=True, **kw)) for p in (0, 1, 2, 3)]
    runs += [(11, p, make_run(cache, 11, p, thin=True, c2=True, **kw)) for p in (4, 5, 6, 7)]
    runs.append((11, 13, make_run(cache, 11, 13, thin=True, c2=True, **kw)))
    return runs
