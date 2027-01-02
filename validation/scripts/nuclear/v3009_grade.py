"""V3-009 S8b grader: sealed ionmc summaries against the TOPAS records (pre-registered rules).

Campaign 1 reads ONLY the sealed summaries (digest-checked against ``seal-manifest.json``) and the
TOPAS records (``topas/case-<n>.json``, bound to ``topas/index.json``); never runs transport.
Campaign 2 (below) additionally REGENERATES ``topas-c2/`` from the materialized signed reference
runs in the cache (``--cache``), which reads the committed bundles, the pinned trust file and the
git history (seal ancestry, blob pins); without the cache every campaign-2 command fails closed.
Rules (plan B.4/B.5, brief s8b-brief.md, decisions s8b-decisions.md 1-8): tolerance set per
projectile (He, C calibrated; O uncalibrated); every plane is anchored at the TOPAS R80_T; a
multi-point row passes at a case only if EVERY graded point passes; point differences only (SEs
are reported); a FAIL is never overwritten (records are write-once) and ``heldout`` refuses unless
the committed ``main.json`` verifies against the digest it records.  JSON has ``null`` for
undefined values (parser and dumper).

Validity gate (decision 0047 section 6, S8b decision 8): before ANY comparison is computed, every
case unit and control unit a command uses must be within its CONS-5 counter bounds as recorded
(``counters_summary.combined.within_bounds``; nuclear-off units carry none and pass); otherwise the
command refuses ("evidence failed closed").

CONS-5 is RECOMPUTED from the stored counts / fractions against the frozen thresholds (the stored
``within_bounds`` is reported, never trusted; stored bounds that differ from the frozen ones refuse);
a unit without counters is acceptable only for the nuclear-off units (``nuclear`` False, control
``none``).  A gating row never PASSES unless its negative control FAILED (ATT: NOT PROVEN + STOP,
LAT-FRAG: report-only, other rows: NOT PROVEN); ``heldout`` inherits the control outcomes recorded
in ``main.json``.  Every (row, case) carries an ``evidence_class``: TD-FULL-N and ATT at cases 8-10
are "seen-reference" (TOPAS point values were displayed before campaign 2) and never count as blind
evidence.

Subcommands: ``cons5`` (every sealed unit's counters as recorded; no TOPAS file is read),
``thin-he`` (case 11 against the TOPAS case 11 only, control ``thinctl-He`` must fail), ``main`` /
``heldout`` (the full pre-registered rows; refuse unless every involved unit is valid; ``heldout``
also needs the committed ``main.json`` with a matching digest), ``report``.  Not a clinical claim.

Campaign 2 (``--campaign 2``, amendment A-7(iv); the campaign-1 commands and records are unchanged and
refuse once the tree carries the campaign-2 seal): ``cons5`` (-> ``cons5-c2.json``), ``main``
(cases 1-7 + THIN 11-13 -> ``main-c2.json``), ``heldout`` (8-10 -> ``heldout-c2.json``), ``blind``
(16-21 -> ``blind-c2.json``).  Every record stores ``campaign`` 2 and the seal note 2 it is bound
to; the seal manifest must carry the note's ``sealing_head_sha`` (``seal_sha``) and
``evidence_sha``.  A CONS-5-invalid CASE unit makes its rows "not evaluable"; an invalid CONTROL
unit makes its row unable to PASS (no comparison is computed with that control).  Before any
campaign-2 comparison the gate requires the exact 37-entry ``topas-c2/index.json`` map, the verified
per-run records, the passed PA smoke, and byte identity between the committed ``topas-c2/`` tree and
its regeneration from the signed runs (``v3009_topas_records.build_records_c2``: every ``bind_run``
invariant); ``topas_c2_regeneration`` records the file count and digest.  The reused campaign-1
``topas/`` records are authenticated the same way (``c1_regenerate`` from the 52 signed runs of
``topas-evidence-runs.txt``; ``topas_c1_regeneration``).
"""

from __future__ import annotations

import argparse
import ast
import datetime
import hashlib
import importlib.util
import json
import math
import os
import secrets
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RESULTS = ROOT / "validation/results/nuclear/v3-009"
GRADING = RESULTS / "grading"
SCHEMA = "ionmc-v3009-grading-1"
SCHEMA_C2 = "ionmc-v3009-grading-c2-1"
PLAN = ROOT / "validation/plans/v3-009-acceptance.md"
C1_EVIDENCE_SHA = "ecdd6b854b676e7387a37fe163454b32158b0e99"
C1_REFUSAL = ("sealed campaign-1 inputs are in history at de0c2a15; "
              "campaign-1 grading records are frozen")  # fmt: skip
SEAL_KEYS = ("evidence_sha", "sealing_head_sha", "seal_manifest_commit", "seal_review_id",
             "seal_review_head", "validation_id")  # fmt: skip
CASES: dict[int, tuple[str, float]] = {
    1: ("He", 120.0), 2: ("He", 220.0), 3: ("C", 200.0), 4: ("C", 400.0), 5: ("O", 150.0),
    6: ("O", 300.0), 7: ("O", 400.0), 8: ("He", 180.0), 9: ("C", 300.0), 10: ("O", 250.0),
    11: ("He", 220.0), 12: ("C", 400.0), 13: ("O", 400.0),
}  # fmt: skip
MAIN_CASES, HELD_CASES, THIN_CASES = (1, 2, 3, 4, 5, 6, 7), (8, 9, 10), (11, 12, 13)
BLIND_CASES: dict[int, tuple[str, float]] = {
    16: ("He", 150.0), 17: ("C", 250.0), 18: ("O", 200.0),
    19: ("He", 150.0), 20: ("C", 250.0), 21: ("O", 200.0),
}  # fmt: skip
BLIND_MAIN, BLIND_THIN = (16, 17, 18), (19, 20, 21)
ALL_CASES: dict[int, tuple[str, float]] = {**CASES, **BLIND_CASES}  # campaign 2 table
Z_P = {"He": 2, "C": 6, "O": 8}
TOL_SET = {"He": "calibrated", "C": "calibrated", "O": "uncalibrated"}
TOL: dict[str, dict[str, float]] = {
    "calibrated": {"buildz_light": 0.25, "buildz_heavy": 0.40, "dist_rel": 0.20, "dist_abs": 0.01,
                   "thin": 0.35},
    "uncalibrated": {"buildz_light": 0.40, "buildz_heavy": 0.50, "dist_rel": 0.30, "dist_abs": 0.015,
                     "thin": 0.50},
}  # fmt: skip
R80_REL, R80_CAP_MM, R80_FLOOR_MM, WIDTH_REL = 0.0035, 1.0, 0.05, 0.10
ATT_MU_REL, ATT_GATE_SE = 0.06, 0.025
LAT_WIDTH_REL, SR1_FLAG = 0.30, 0.02
PITCH_MM, FRACTIONS = 2.0, (0.25, 0.5, 0.75, 0.95)
# control -> (row, TOPAS case with the control's ion and energy)
CONTROLS: dict[str, tuple[str, int]] = {
    "att-He": ("att", 2), "att-C": ("att", 4), "att-O": ("att", 7),
    "buildz-He": ("build_z", 2), "buildz-C": ("build_z", 4), "buildz-O": ("build_z", 7),
    "dist-C": ("dist", 4), "dist-O": ("dist", 7), "lat-O": ("lat_frag", 7),
    "tdfulln-C": ("td_full_n", 4), "tdfulln-O": ("td_full_n", 7),
    "thinctl-He": ("thin", 11), "thinctl-C": ("thin", 12), "thinctl-O": ("thin", 13),
}  # fmt: skip
# campaign 2: the THIN-PV control = the THIN control unit graded against the report-only THIN-PV
# reference of the same (ion, energy) at 11-13: name -> (control unit, TOPAS case)
PV_CONTROLS: dict[str, tuple[str, int]] = {
    "thinpvctl-He": ("thinctl-He", 11), "thinpvctl-C": ("thinctl-C", 12),
    "thinpvctl-O": ("thinctl-O", 13),
}  # fmt: skip
# campaign 2: the summaries of exactly the 33 sealed units (19 cases, 14 controls)
C2_SEALED_SUMMARIES = frozenset(
    [f"summary-case{c}.json" for c in ALL_CASES] + [f"summary-{n}.json" for n in CONTROLS]
)
# campaign 2: the seal, frozen (A-17, eighth correction); a change needs a dated plan amendment.
# sha256 of the committed results/nuclear/v3-009/seal-manifest.json, and the complete seal note 2
C2_SEAL_MANIFEST_SHA256 = "03c83c596cf1fb3ab7981b3c2f2f65247be5f2efecd490412253f063341ec1bb"
C2_SEAL_NOTE: dict[str, Any] = {
    "campaign": 2,
    "evidence_sha": "7313726ea8cea75e37b55d1eebb72907d7729eaf",
    "sealing_head_sha": "5b07a40f94bfaa3645f6630f7437a3232f144da1",
    "seal_manifest_commit": "59d46ffe5a6b59842d07849765f7dbfdbf12f6c7",
    "seal_review_id": "REVIEW-869174a5e5bc4d1c86324375bf7ee2af",
    "seal_review_head": "e57e92ea0f9e1d7b452e30a80b3b1d8c5c0bb3f2",
    "validation_id": "VAL-20261215-044820-7DB69A",
}
ROWS = ("td_full_n", "att", "build_z", "dist", "lat_frag")
ROW_LABEL = {"td_full_n": "TD-FULL-N", "att": "ATT", "build_z": "BUILD-Z", "dist": "DIST",
             "lat_frag": "LAT-FRAG", "thin": "THIN", "thin_pa": "THIN-PA",
             "thin_pv": "THIN-PV"}  # fmt: skip
NOT_EVALUABLE = "not evaluable - evidence failed closed (CONS-5)"
CONTROL_INVALID = "control CONS-5-invalid"
PV_READING = {
    "A": "THIN-PV passes while THIN fails: the THIN gap is slow target-rapidity Z = 1",
    "B": "THIN-PV fails with TOPAS/ionmc above 1 + tol: fast Z = 1 that ionmc does not emit",
    "C": "intermediate: partial attribution",
}  # fmt: skip
SEEN_CLASS = "seen-reference (orchestrator 2026-12-08: TOPAS point values displayed)"
SEEN_ROWS = frozenset((r, c) for r in ("TD-FULL-N", "ATT") for c in (8, 9, 10))
NOT_PROVEN = "NOT PROVEN \u2014 control not discriminating"
# FROZEN CONS-5 thresholds (src/ionmc/transport/run.py CONS5_BOUNDS / CONS5_EXACT_ZERO; plan row
# CONS-5; decision 0047 sections 5, 6, 9): the grader recomputes every violation from the stored
# counts / fractions against these and refuses if a summary's stored bounds differ.
FROZEN_BOUNDS: dict[str, float] = {
    "generation_cap_overflow": 1e-3, "fragment_above_domain": 1e-4, "fragment_untabulated": 1e-4,
    "partition_failure": 1e-4, "fragment_above_domain_energy_fraction": 1e-4,
}  # fmt: skip
FROZEN_EXACT_ZERO: tuple[str, ...] = ("queue_overflow", "genealogy_overflow")
COUNT_BOUNDS = ("generation_cap_overflow", "fragment_above_domain", "fragment_untabulated",
                "partition_failure")  # fraction = count / n_histories  # fmt: skip
ENERGY_FRACTION = "fragment_above_domain_energy_fraction"  # no count: stored, finite, >= 0
NUCLEAR_OFF_UNITS = frozenset({"tdfulln-C", "tdfulln-O"})  # the only units without counters
C3_NUCLEAR_OFF_UNITS = frozenset({"c3-tdfulln-He", "c3-tdfulln-C", "c3-tdfulln-O"})  # campaign 3
FROZEN_STORED_BOUNDS = {**FROZEN_BOUNDS, "exact_zero": list(FROZEN_EXACT_ZERO)}


class GradeError(ValueError):
    """A digest, structure or ordering check failed (fail closed)."""


def _obs() -> Any:
    spec = importlib.util.spec_from_file_location("_v3009_obs_grade", HERE / "v3009_observables.py")
    assert spec is not None and spec.loader is not None
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


O = _obs()  # noqa: E741  (the plane / tail definitions of the sealed observables)


# ----------------------------------------------------------------------------- io
def loads(text: str) -> Any:
    """JSON with the NaN / Infinity tokens of the sealed summaries read as ``None``."""
    return json.loads(text, parse_constant=lambda _c: None)


def clean(o: Any) -> Any:
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, float) and not math.isfinite(o):
        return None
    return o


def dumps(o: Any) -> str:
    return json.dumps(clean(o), sort_keys=True, indent=1, allow_nan=False) + "\n"


def sha(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def parse_note2(plan_text: str) -> dict[str, Any]:
    """The seal note of campaign 2 (the fenced json block with ``seal_manifest_commit`` and
    ``campaign`` 2; exactly one; exactly ``SEAL_KEYS`` plus ``campaign``)."""
    found = []
    for chunk in plan_text.split("```json")[1:]:
        try:
            d = json.loads(chunk.split("```", 1)[0])
        except ValueError:
            continue
        if isinstance(d, dict) and "seal_manifest_commit" in d and d.get("campaign", 1) == 2:
            found.append(d)
    if len(found) != 1:
        raise GradeError(f"expected exactly one seal note for campaign 2, found {len(found)}")
    note = found[0]
    if set(note) != {*SEAL_KEYS, "campaign"} or any(not isinstance(note[k], str) for k in SEAL_KEYS):
        raise GradeError("the campaign-2 seal note must carry exactly the string keys "
                         f"{list(SEAL_KEYS)} and campaign")  # fmt: skip
    if note["campaign"] != 2 or isinstance(note["campaign"], bool):
        raise GradeError("the seal note campaign must be 2")
    out: dict[str, Any] = dict(note)
    return out


def require_sealed_manifest_c2(raw: bytes, note: dict[str, Any]) -> None:
    """``note`` must be the pinned seal note 2 (``C2_SEAL_NOTE``, compared as ``dumps`` writes it)
    and ``raw`` the pinned ``seal-manifest.json`` (``C2_SEAL_MANIFEST_SHA256``).  No git: neither
    ``--plan`` nor the clone chooses the authority."""
    if dumps(note) != dumps(C2_SEAL_NOTE):
        raise GradeError("the campaign-2 seal note differs from the seal note 2 pinned in the "
                         "grader")  # fmt: skip
    if sha(raw) != C2_SEAL_MANIFEST_SHA256:
        raise GradeError("seal-manifest.json differs from the sealed campaign-2 manifest pinned "
                         "in the grader (sha256)")  # fmt: skip


def verify_seal_c2(results: Path, note: dict[str, Any], raw: bytes | None = None) -> dict[str, Any]:
    """The note and the bytes of ``seal-manifest.json`` must be the pinned ones (checked before
    the bytes are parsed), and the manifest must carry ``seal_sha`` ==
    note2.sealing_head_sha and ``evidence_sha`` == note2.evidence_sha (fail closed).  ``raw``: the
    bytes the caller has already read (no second read); returns the parsed manifest."""
    if raw is None:
        raw = (results / "seal-manifest.json").read_bytes()
    if note.get("campaign") != 2:
        raise GradeError("campaign-2 grading needs seal note 2 (campaign 2)")
    require_sealed_manifest_c2(raw, note)
    man: dict[str, Any] = loads(raw.decode())
    if man.get("seal_sha") != note["sealing_head_sha"]:
        raise GradeError("seal-manifest.json seal_sha differs from the sealing head of seal note 2")
    if man.get("evidence_sha") != note["evidence_sha"]:
        raise GradeError("seal-manifest.json evidence_sha differs from seal note 2")
    return man


def refuse_if_resealed(results: Path) -> None:
    """Campaign-1 commands refuse once the tree carries a seal manifest of another evidence SHA
    (a manifest without ``evidence_sha`` is treated as campaign 1)."""
    f = results / "seal-manifest.json"
    if f.is_file():
        e = loads(f.read_text()).get("evidence_sha")
        if e is not None and e != C1_EVIDENCE_SHA:
            raise GradeError(C1_REFUSAL)


def verify_summaries(results: Path, names: list[str],
                     note: dict[str, Any] | None = None,
                     raw: bytes | None = None) -> dict[str, Any]:  # fmt: skip
    """Digest checks of the sealed summaries against ``seal-manifest.json`` BEFORE any number is
    read; returns ``{"summaries": {file name: parsed}, "digests": {file name: sha256}}``.  With
    ``note`` (campaign 2) the manifest is first bound to seal note 2.  The manifest is read once: the
    checked (``verify_seal_c2``) bytes are the ones the digests are taken from; a caller that already
    holds them passes ``raw``."""
    if note is not None:
        man = verify_seal_c2(results, note, raw)
    else:
        man = loads((results / "seal-manifest.json").read_bytes().decode() if raw is None
                    else raw.decode())  # fmt: skip
    out: dict[str, Any] = {"summaries": {}, "digests": {}}
    for nm in names:
        raw = (results / nm).read_bytes()
        want = man["digests"].get(f"summary/{nm}")
        if want is None or sha(raw) != want:
            raise GradeError(f"{nm}: sha256 differs from seal-manifest.json")
        out["digests"][nm] = want
        out["summaries"][nm] = loads(raw.decode())
    return out


def topas_dir(case: int) -> str:
    return "topas-c2" if case in BLIND_CASES else "topas"


C2_EVIDENCE_PARTS, C2_REPORT_PARTS, C2_SMOKE = (0, 1, 2, 3), (4, 5, 6, 7), (11, 13)
C2_MANIFEST = "topas-frozen-bundles-c2.json"  # the frozen c2 bundle manifest next to the records
TRUST_REL = "infrastructure/keys/trusted_attestation_keys.json"
C2_RUN_FIELDS = ("code_sha", "configuration_id", "seconds", "started_at", "finished_at")
LOG_SUM_KEYS = ("g4exception_blocks", "killed_or_stuck_lines", "histories_reported")


def c2_expected_map() -> dict[tuple[int, int], str]:
    """The exact 37-entry campaign-2 run map ``{(case, part): role}``."""
    m = {(c, p): "evidence" for c in (*BLIND_MAIN, *BLIND_THIN) for p in C2_EVIDENCE_PARTS}
    m |= {(c, p): "report-only" for c in THIN_CASES for p in C2_REPORT_PARTS}
    m[C2_SMOKE] = "pa-smoke"
    return m


def c2_index_ids(index: dict[str, Any], case: int, role: str) -> list[str]:
    """Run ids of the ``topas-c2/index.json`` entries of ``case`` with ``role``, ordered by part."""
    runs = sorted((r for r in index["runs"] if r.get("case") == case and r.get("role") == role),
                  key=lambda r: r["part"])  # fmt: skip
    return [r["run_id"] for r in runs]


def c2_log_totals(logs: list[dict[str, Any]]) -> dict[str, Any]:
    """The sum of per-run logs as ``log_totals`` of the case records (v3009_topas_records)."""
    ids: dict[str, int] = {}
    for lg in logs:
        for k, v in lg["g4exception_by_id"].items():
            ids[k] = ids.get(k, 0) + v
    return {"g4exception_by_id": dict(sorted(ids.items())),
            **{k: sum(lg[k] for lg in logs) for k in LOG_SUM_KEYS}}  # fmt: skip


def c2_trust() -> dict[str, dict[str, str]]:
    """The pinned attestation trust ``{signer: {key_id: public key}}`` of the repository."""
    data = loads((ROOT / TRUST_REL).read_text())
    return {s: {e["key_id"]: e["public_key"] for e in ents} for s, ents in data.items()}


def _verify_reference_record() -> Any:
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    rrr = importlib.import_module("infrastructure.validation.reference_run_records")
    return rrr.verify_reference_record


# Regeneration context of the campaign-2 gate: ``cache`` is the reference-run cache holding the
# materialized signed runs (CLI ``--cache``); ``git`` / ``trust`` None = the records module's defaults
# (git of the repository, trust pinned at HEAD); tests inject a fake git and a throwaway trust.
# ``git_c1`` is the git of the campaign-1 regeneration (None = ``git``; a test whose campaign-2 fake
# git rewrites the seal manifest at the code SHA needs a separate one).
C2_REGEN: dict[str, Any] = {"cache": ROOT / ".ionmc-cache/reference-runs", "git": None,
                            "git_c1": None, "trust": None}  # fmt: skip
C1_RUNS_FILE = "topas-evidence-runs.txt"  # the committed list of the 52 signed campaign-1 runs
C1_EXEMPT = "filter-consistency.json"  # the records module's pfilt record (check_records exempts it)


def _records() -> Any:
    """The records module (loaded as the grader loads its other scripts)."""
    spec = importlib.util.spec_from_file_location("_v3009_records_grade",
                                                  HERE / "v3009_topas_records.py")  # fmt: skip
    assert spec is not None and spec.loader is not None
    m = importlib.util.module_from_spec(spec)
    sys.modules["_v3009_records_grade"] = m
    spec.loader.exec_module(m)
    return m


def _held_bytes(results: Path, name: str, held: dict[str, bytes]) -> bytes:
    """The bytes of ``name`` (relative to ``results``): one read per command, and for a regenerated tree
    the regenerated record (a file that is not part of the regeneration is refused)."""
    if name not in held:
        tree = name.split("/", 1)[0]
        if f"{tree}/" in held:
            raise GradeError(f"{name}: missing from the records regenerated from the signed runs")
        held[name] = (results / name).read_bytes()
    return held[name]


def _hold_regenerated(held: dict[str, bytes], tree: str, regen: dict[str, bytes]) -> None:
    """Adopt the regenerated ``tree`` as the snapshot of the command; every byte string of that tree
    already read must be the regenerated one.  The key ``<tree>/`` marks the tree as regenerated."""
    for name, raw in held.items():
        if name.startswith(f"{tree}/") and name != f"{tree}/" and regen.get(name) != raw:
            raise GradeError(f"{name}: the bytes read differ from the record regenerated from the signed runs")
    held.update(regen)
    held[f"{tree}/"] = b""


def c2_regenerate(results: Path, index: dict[str, Any]) -> dict[str, bytes]:
    """Authenticate ``topas-c2/`` by REGENERATION (review REVIEW-93f42efa): rebuild the whole tree
    (case and report-only records, ``pa-smoke.json``, ``runs/*.json``, ``index.json``,
    ``summary.json``) from the signed runs of the reference-run cache with
    ``v3009_topas_records.build_records_c2`` (every ``bind_run`` invariant: signature against the
    pinned trust, engine/task, configuration reconstructed from ``request.json``, ``work/case.json``
    and ``input.txt`` against the frozen manifest, the committed bundle and the git blob, seed rule,
    code-SHA ancestry of the seal commit, output inventory) and require the committed files to be
    byte-identical, with no missing, differing or extra file.  Returns ``{path: bytes}`` of the
    regenerated records (paths relative to ``results``): the verified snapshot to grade from."""
    rec = _records()
    top = results / "topas-c2"
    try:
        runs = [(e["case"], e["part"], e["run_id"]) for e in index["runs"]]
        records = rec.build_records_c2(runs, Path(C2_REGEN["cache"]), root=ROOT,
                                       git=C2_REGEN["git"], trust=C2_REGEN["trust"])  # fmt: skip
        bad = rec.check_records(records, top)
        have = {p.relative_to(top).as_posix() for p in top.rglob("*") if p.is_file()}
        bad += [f"extra: {r}" for r in sorted(have - set(records))
                if f"extra: {r}" not in bad]  # fmt: skip
    except (ValueError, KeyError, TypeError, OSError) as exc:  # RecordsError, TopasIoError, ...
        raise GradeError(f"topas-c2 does not regenerate from the signed runs: {exc}") from exc
    if bad:
        raise GradeError("topas-c2 does not regenerate from the signed runs: "
                         + "; ".join(bad[:5]))  # fmt: skip
    return {f"topas-c2/{r}": text.encode() for r, text in records.items()}


def _regeneration_info(held: dict[str, bytes], tree: str) -> dict[str, Any]:
    if f"{tree}/" not in held:
        raise GradeError(f"{tree}: no regenerated snapshot")
    skip = (f"{tree}/", f"{tree}/{C1_EXEMPT}")
    pairs = sorted([name[len(tree) + 1:], sha(raw)] for name, raw in held.items()
                   if name.startswith(f"{tree}/") and name not in skip)  # fmt: skip
    return {"regenerated": True, "n_files": len(pairs), "sha256_of_all": _digest(pairs)}


def c2_regeneration_info(held: dict[str, bytes]) -> dict[str, Any]:
    """Provenance entry of the grading records, from the verified snapshot ``held`` (after
    ``c2_regenerate``): number of files and the sha256 of the sorted ``(path, sha256)`` pairs."""
    return _regeneration_info(held, "topas-c2")


def c1_regenerate(results: Path) -> dict[str, bytes]:
    """Authenticate the REUSED campaign-1 ``topas/`` records of a campaign-2 command (review
    REVIEW-17c6137c) by REGENERATION from the 52 signed runs of the committed
    ``topas-evidence-runs.txt`` (``v3009_topas_records.build_records``, campaign 1, every
    ``bind_run`` invariant).  ``topas/index.json`` must list exactly those runs and the committed
    files must be byte-identical to the regenerated ones, with no extra file (the records module's
    ``filter-consistency.json`` is the one exemption).  Returns ``{path: bytes}`` of the regenerated
    records (paths relative to ``results``): the verified snapshot to grade from."""
    rec = _records()
    top = results / "topas"
    try:
        runs = rec.parse_runs((results / C1_RUNS_FILE).read_text())
        index = loads((top / "index.json").read_text())
        listed = sorted((e["case"], e["part"], e["run_id"]) for e in index["runs"])
        if listed != sorted(runs):
            raise GradeError(f"topas/index.json does not list exactly the runs of {C1_RUNS_FILE}")
        git = C2_REGEN.get("git_c1") or C2_REGEN["git"]
        records = rec.build_records(runs, Path(C2_REGEN["cache"]), root=ROOT, git=git,
                                    trust=C2_REGEN["trust"], campaign=1)  # fmt: skip
        bad = rec.check_records(records, top)
        have = {p.relative_to(top).as_posix() for p in top.rglob("*") if p.is_file()}
        bad += [f"extra: {r}" for r in sorted(have - set(records) - {C1_EXEMPT})
                if f"extra: {r}" not in bad]  # fmt: skip
    except GradeError:
        raise
    except (ValueError, KeyError, TypeError, OSError) as exc:  # RecordsError, TopasIoError, ...
        raise GradeError(f"topas (campaign 1) does not regenerate from the signed runs: {exc}") from exc
    if bad:
        raise GradeError("topas (campaign 1) does not regenerate from the signed runs: "
                         + "; ".join(bad[:5]))  # fmt: skip
    return {f"topas/{r}": text.encode() for r, text in records.items()}


def c1_regeneration_info(held: dict[str, bytes]) -> dict[str, Any]:
    """As ``c2_regeneration_info`` for ``topas/`` (after ``c1_regenerate``)."""
    return _regeneration_info(held, "topas")


def c2_expected_outputs(case: int) -> set[str]:
    """The scorer files a campaign-2 bundle of ``case`` must have produced (the file names of
    ``v3009_topas_io.part_curves``): ``flu_z{z}.csv`` for z = 1..Z_P and, for THIN bundles, the
    PA and PV fluences of z = Z_P - 1, Z_P - 2 (>= 1)."""
    z_p = Z_P[ALL_CASES[case][0]]
    names = {f"flu_z{z}.csv" for z in range(1, z_p + 1)}
    if case in THIN_CASES or case in BLIND_THIN:
        for z in (z for z in (z_p - 1, z_p - 2) if z >= 1):
            names.add(f"flu_pa_z{z}.csv")
            if z == 1:
                names |= {f"flu_pv_z1{t}.csv" for t in "pdt"}
            else:
                names |= {f"flu_pv_z{z}a{a}.csv" for a in PV_ISOTOPES[z]}
    return names


# THIN-PV isotope lists per Z (the frozen bundles' FluPV scorers; v3009_topas_io.PV_ISOTOPES)
PV_ISOTOPES = {4: (7, 8, 9, 10, 11, 12), 5: (8, 9, 10, 11, 12, 13, 14),
               6: (9, 10, 11, 12, 13, 14, 15, 16), 7: (12, 13, 14, 15, 16, 17, 18)}  # fmt: skip


def _digest(v: Any) -> str:
    """Canonical-JSON sha256 (``infrastructure.experiment_v3.common.digest``)."""
    return hashlib.sha256(json.dumps(v, sort_keys=True, separators=(",", ":"),
                                     allow_nan=False).encode()).hexdigest()  # fmt: skip


def c2_bind_runs(results: Path, index: dict[str, Any], note: dict[str, Any],
                 held: dict[str, bytes] | None = None) -> dict[str, str]:  # fmt: skip
    """Bind ``topas-c2/index.json`` to the 37 signed per-run records (review REVIEW-ff83b9a4).

    The index must carry seal note 2, the frozen c2 manifest's ``bundle_set_digest`` and EXACTLY the
    37 entries ``c2_expected_map`` (unique run ids); every entry must match its
    ``topas-c2/runs/<run_id>.json`` (identity fields, log, bundle name and file digests of the
    frozen manifest, scorer outputs named in the signed output inventory, a successful run, and a
    ``verified`` attestation of the pinned trust).  Returns ``{path: sha256}`` of the runs files."""
    idx = "topas-c2/index.json"
    man = loads((results / C2_MANIFEST).read_text())
    if index.get("frozen_bundle_set_digest") != man.get("bundle_set_digest"):
        raise GradeError(f"{idx}: frozen_bundle_set_digest differs from {C2_MANIFEST}")
    runs = index.get("runs")
    if not isinstance(runs, list) or not all(isinstance(r, dict) for r in runs):
        raise GradeError(f"{idx}: runs is not a list of entries")
    got = [(r.get("case"), r.get("part"), r.get("role")) for r in runs]
    want = c2_expected_map()
    if (len(runs) != len(want) or {(c, p) for c, p, _r in got} != set(want)
            or any(want.get((c, p)) != role for c, p, role in got)):  # fmt: skip
        raise GradeError(f"{idx}: runs is not the exact 37-entry (case, part, role) map")
    ids = [r.get("run_id") for r in runs]
    if len(set(ids)) != len(ids) or not all(isinstance(i, str) and i for i in ids):
        raise GradeError(f"{idx}: run_id values are not unique non-empty strings")
    held = {} if held is None else held
    verify = _verify_reference_record()
    trust = c2_trust()
    dig: dict[str, str] = {}
    for e in runs:
        rid, c, p = e["run_id"], e["case"], e["part"]
        name = f"topas-c2/runs/{rid}.json"
        if name not in held and not (results / name).is_file():
            raise GradeError(f"{name}: missing (index entry case {c} part {p})")
        raw = _held_bytes(results, name, held)
        run = loads(raw.decode())
        rec = run.get("record")
        if not isinstance(rec, dict):
            raise GradeError(f"{name}: field record is missing")

        def bad(field: str, name: str = name) -> GradeError:
            return GradeError(f"{name}: field {field} differs from {idx} or is not acceptable")

        if rec.get("run_id") != rid:
            raise bad("record.run_id")
        for k in C2_RUN_FIELDS:
            if rec.get(k) != e.get(k) or rec.get(k) is None:
                raise bad(f"record.{k}")
        if run.get("log") != e.get("log"):
            raise bad("log")
        if (rec.get("succeeded") is not True or rec.get("exit_code") != 0
                or rec.get("timed_out") is not False
                or rec.get("missing_outputs") != []):  # fmt: skip
            raise bad("record.succeeded/exit_code/timed_out/missing_outputs")
        bundle = f"v3009c2-{c}-p{p}"
        if run.get("bundle") != bundle:
            raise bad("bundle")
        if run.get("bundle_files") != man["bundles"].get(bundle) or not run.get("bundle_files"):
            raise bad("bundle_files")
        status, why = verify(rec, rid, str(rec.get("code_sha")), str(rec.get("configuration_id")),
                             trust)  # fmt: skip
        if status != "verified":
            raise GradeError(f"{name}: field record.attestation not verified: {status}: {why}")
        # the signed output inventory: digest == work_sha256, with the scorer files present
        outs = rec.get("output_files_sha256")
        tf = run.get("transfer_files")
        if not isinstance(tf, dict):
            raise bad("transfer_files")
        work = {k[5:]: v for k, v in tf.items() if k.startswith("work/")}
        if isinstance(outs, dict):
            names = set(outs)
        elif outs == run.get("work_sha256") and _digest(work) == outs:
            names = set(work)
        else:
            raise bad("record.output_files_sha256/work_sha256/transfer_files")
        if not c2_expected_outputs(c) <= names:
            raise bad("record.output_files_sha256 (scorer outputs missing)")
        dig[name] = sha(raw)
    return dig


def c2_check_smoke(results: Path, index: dict[str, Any], note: dict[str, Any],
                   dig: dict[str, str], held: dict[str, bytes] | None = None) -> bytes:  # fmt: skip
    """The PA smoke record, authenticated against the per-run record of the index ``pa-smoke``
    entry and the frozen manifest (A-7(iv) item 6)."""
    msg = "PA smoke gate not passed (A-7(iv) item 6)"
    held = {} if held is None else held
    name = "topas-c2/pa-smoke.json"
    if name not in held and not (results / name).is_file():
        raise GradeError(f"{msg}: topas-c2/pa-smoke.json is missing")
    raw = _held_bytes(results, name, held)
    smoke = loads(raw.decode())
    want = [r for r in index["runs"] if r.get("role") == "pa-smoke"]
    if (smoke.get("campaign") != 2 or smoke.get("seal") != note
            or smoke.get("bitwise_equal") is not True
            or len(want) != 1 or smoke.get("run_id") != want[0]["run_id"]):  # fmt: skip
        raise GradeError(f"{msg}: topas-c2/pa-smoke.json is not bound, bitwise equal and "
                         "named by the index pa-smoke run")  # fmt: skip
    run = loads(_held_bytes(results, f"topas-c2/runs/{want[0]['run_id']}.json", held).decode())
    scorers = smoke.get("scorers")
    for k, v in (("code_sha", run["record"]["code_sha"]),
                 ("configuration_id", run["record"]["configuration_id"]),
                 ("work_sha256", run["work_sha256"]), ("bundle", run["bundle"]),
                 ("frozen_bundle_set_digest", index["frozen_bundle_set_digest"]),
                 ("case", C2_SMOKE[0]), ("part", C2_SMOKE[1]), ("histories", 1000)):  # fmt: skip
        if smoke.get(k) != v:
            raise GradeError(f"{msg}: topas-c2/pa-smoke.json field {k} differs from the signed "
                             "run record")  # fmt: skip
    if (not isinstance(scorers, dict) or not scorers
            or not all(isinstance(v, dict) and v.get("bitwise_equal") is True
                       for v in scorers.values())):  # fmt: skip
        raise GradeError(f"{msg}: topas-c2/pa-smoke.json field scorers is empty or not bitwise "
                         "equal")  # fmt: skip
    return raw


def c2_gate(results: Path, note: dict[str, Any] | None,
            held: dict[str, bytes] | None = None) -> tuple[dict[str, Any], dict[str, str]]:  # fmt: skip
    """``topas-c2/index.json`` bound to seal note 2, to the 37 signed per-run records
    (``c2_bind_runs``) and to the PA smoke record (A-7(iv) item 6); returns
    ``(index, {path: sha256})``."""
    held = {} if held is None else held
    raw = _held_bytes(results, "topas-c2/index.json", held)
    index = loads(raw.decode())
    if note is None or index.get("campaign") != 2 or index.get("seal") != note:
        raise GradeError("topas-c2/index.json is not bound to seal note 2")
    dig = c2_bind_runs(results, index, note, held)
    sraw = c2_check_smoke(results, index, note, dig, held)
    _hold_regenerated(held, "topas-c2", c2_regenerate(results, index))
    return index, {"topas-c2/index.json": sha(raw), "topas-c2/pa-smoke.json": sha(sraw), **dig}


def c2_check_group(rec: dict[str, Any], index: dict[str, Any], case: int, role: str,
                   name: str) -> None:  # fmt: skip
    """A case / report-only record against the per-part runs of the index: run ids, 5000-history
    parts summing to ``n_total`` and ``log_totals`` == the sum of the per-run logs."""
    runs = sorted((r for r in index["runs"] if r["case"] == case and r["role"] == role),
                  key=lambda r: r["part"])  # fmt: skip
    if rec.get("run_ids") != [r["run_id"] for r in runs] or len(runs) != 4:
        raise GradeError(f"{name}: run ids differ from topas-c2/index.json")
    h = rec.get("histories_per_part")
    if (not isinstance(h, int) or isinstance(h, bool) or h <= 0
            or rec.get("n_total") != h * len(runs)):  # fmt: skip
        raise GradeError(f"{name}: field n_total differs from histories_per_part x 4")
    if rec.get("log_totals") != c2_log_totals([r["log"] for r in runs]):
        raise GradeError(f"{name}: field log_totals differs from the sum of the per-run logs")


def verify_topas(results: Path, cases: list[int], note: dict[str, Any] | None = None,
                 held: dict[str, bytes] | None = None) -> dict[str, Any]:  # fmt: skip
    """The TOPAS case records, bound to ``topas/index.json`` (run ids of the four parts); the
    blind cases 16-21 come from ``topas-c2/``: the index (``campaign`` 2, ``seal`` == seal note 2,
    ``note`` required) and the PA smoke gate, and each record must carry ``campaign`` 2,
    ``seal`` == note and the run ids of the index ``evidence`` entries (parts 0..3)."""
    held = {} if held is None else held  # one read per file; regenerated trees come from their snapshot
    out: dict[str, Any] = {"topas": {}, "digests": {}}
    indexes: dict[str, Any] = {}
    for sub in sorted({topas_dir(c) for c in cases}):
        if sub == "topas-c2":
            indexes[sub], dg = c2_gate(results, note, held)
            out["digests"].update(dg)
        else:
            iraw = _held_bytes(results, f"{sub}/index.json", held)
            indexes[sub] = loads(iraw.decode())
            out["digests"][f"{sub}/index.json"] = sha(iraw)
    for c in cases:
        sub = topas_dir(c)
        raw = _held_bytes(results, f"{sub}/case-{c}.json", held)
        rec = loads(raw.decode())
        if sub == "topas-c2":
            ids = c2_index_ids(indexes[sub], c, "evidence")
            if rec.get("campaign") != 2 or rec.get("seal") != note:
                raise GradeError(f"{sub}/case-{c}.json: not bound to seal note 2")
            if rec.get("case") == c:
                c2_check_group(rec, indexes[sub], c, "evidence", f"{sub}/case-{c}.json")
        else:
            runs = sorted(indexes[sub]["runs"], key=lambda r: r["part"])
            ids = [r["run_id"] for r in runs if r["case"] == c]
        if rec.get("case") != c or rec.get("run_ids") != ids or len(ids) != 4:
            raise GradeError(f"{sub}/case-{c}.json: run ids differ from {sub}/index.json")
        out["topas"][c] = rec
        out["digests"][f"{sub}/case-{c}.json"] = sha(raw)
    return out


def load_report_only(results: Path, cases: tuple[int, ...], note: dict[str, Any],
                     index: dict[str, Any], held: dict[str, bytes] | None = None,
                     ) -> tuple[dict[int, Any], dict[str, str]]:  # fmt: skip
    """The report-only THIN-PA / THIN-PV references ``topas-c2/report-only/case-<n>.json`` (11-13).
    Each record must carry ``campaign`` 2, ``seal`` == seal note 2, ``report_only`` true, its
    ``case`` and the run ids of the index ``report-only`` entries of that case (parts 4..7).  A
    case with neither a record nor index entries is not available; one without the other is an
    error.  Returns ``({case: record}, {path: sha256})``."""
    held = {} if held is None else held
    recs: dict[int, Any] = {}
    dig: dict[str, str] = {}
    for c in cases:
        name = f"topas-c2/report-only/case-{c}.json"
        ids = c2_index_ids(index, c, "report-only")
        present = name in held or ("topas-c2/" not in held and (results / name).is_file())
        if not present:
            if ids:
                raise GradeError(f"{name}: missing although topas-c2/index.json lists its runs")
            continue
        raw = _held_bytes(results, name, held)
        rec = loads(raw.decode())
        if rec.get("case") != c or not isinstance(rec.get("point"), dict):
            raise GradeError(f"{name}: not a record of case {c}")
        if (rec.get("campaign") != 2 or rec.get("seal") != note
                or rec.get("report_only") is not True):  # fmt: skip
            raise GradeError(f"{name}: not bound to seal note 2 as a report-only record")
        if len(ids) != 4 or rec.get("run_ids") != ids:
            raise GradeError(f"{name}: run ids differ from topas-c2/index.json")
        c2_check_group(rec, index, c, "report-only", name)
        recs[c] = rec
        dig[name] = sha(raw)
    return recs, dig


def _count(c: dict[str, Any], k: str, what: str) -> int | None:
    v: Any = c.get("counts", {}).get(k)
    if v is None:
        return None
    if isinstance(v, bool) or not isinstance(v, int) or v < 0:
        raise GradeError(f"{what}: count {k} = {v!r} is not a non-negative integer")
    return int(v)


def recompute_violations(c: dict[str, Any], what: str) -> list[str]:
    """Violated counters of one stored CONS-5 block, RECOMPUTED against the FROZEN thresholds:
    every count-based fraction is ``counts[k] / n_histories`` and the stored fraction must agree
    (relative 1e-12) or the block is refused; the exact-zero counters are checked on the counts;
    the energy fraction (no count) is taken from the stored value (finite, >= 0).  The stored
    bounds must equal the frozen ones (else refuse)."""
    if c.get("bounds") != FROZEN_STORED_BOUNDS:
        raise GradeError(f"{what}: stored CONS-5 bounds differ from the frozen bounds")
    n = c.get("n_histories")
    if isinstance(n, bool) or not isinstance(n, int) or n <= 0:
        raise GradeError(f"{what}: n_histories {n!r} is not a positive integer")
    viol = []
    for k in COUNT_BOUNDS:
        cnt = _count(c, k, what)
        if cnt is None:
            viol.append(f"{k}:missing")
            continue
        frac = cnt / n
        stored = c.get("fractions", {}).get(k)
        if (not isinstance(stored, (int, float)) or isinstance(stored, bool)
                or not math.isclose(stored, frac, rel_tol=1e-12, abs_tol=0.0)):  # fmt: skip
            raise GradeError(f"{what}: stored fraction {k} = {stored!r} differs from "
                             f"count / n_histories = {frac!r}")  # fmt: skip
        if frac > FROZEN_BOUNDS[k]:
            viol.append(k)
    e = c.get("fractions", {}).get(ENERGY_FRACTION)
    if e is None:
        viol.append(f"{ENERGY_FRACTION}:missing")
    elif isinstance(e, bool) or not isinstance(e, (int, float)) or not math.isfinite(e) or e < 0.0:
        raise GradeError(f"{what}: {ENERGY_FRACTION} = {e!r} is not a finite non-negative value")
    elif e > FROZEN_BOUNDS[ENERGY_FRACTION]:
        viol.append(ENERGY_FRACTION)
    for k in FROZEN_EXACT_ZERO:
        cnt = _count(c, k, what)
        if cnt is None:
            viol.append(f"{k}:missing")
        elif cnt != 0:
            viol.append(k)
    return sorted(viol)


def unit_status(s: dict[str, Any], what: str = "unit") -> dict[str, Any]:
    """CONS-5 status of one sealed unit, RECOMPUTED against the frozen thresholds (the stored
    ``within_bounds`` is reported, not trusted).  Counters may be absent ONLY for a nuclear-off unit
    in its own campaign's sealed representation: campaign 2 ``NUCLEAR_OFF_UNITS`` with ``nuclear``
    False and control ``none``; campaign 3 ``C3_NUCLEAR_OFF_UNITS`` with control ``nuclear-off``,
    effective_control ``none`` and ``nuclear`` False (A-13 clarification 15 (c)).  Any other unit
    without counters is out."""
    c = (s.get("counters_summary") or {}).get("combined")
    if c is None:
        unit, off = s.get("unit"), s.get("nuclear") is False
        c2 = unit in NUCLEAR_OFF_UNITS and off and s.get("control") == "none"
        c3 = (unit in C3_NUCLEAR_OFF_UNITS and off and s.get("control") == "nuclear-off"
              and s.get("effective_control") == "none")  # fmt: skip
        if c2 or c3:
            return {"has_counters": False, "within_bounds": None, "violations": [],
                    "nuclear_off": True}  # fmt: skip
        return {"has_counters": False, "within_bounds": False, "violations": ["no_counters"],
                "nuclear_off": False}  # fmt: skip
    n_sum = s.get("n")
    if isinstance(n_sum, bool) or not isinstance(n_sum, int) or c.get("n_histories") != n_sum:
        raise GradeError(f"{what}: combined n_histories {c.get('n_histories')!r} differs from the "
                         f"summary's history count n = {n_sum!r}")  # fmt: skip
    shards = (s.get("counters_summary") or {}).get("per_shard") or []
    if shards:
        if sum(sh.get("n_histories", -1) for sh in shards) != n_sum:
            raise GradeError(f"{what}: per-shard n_histories do not sum to n = {n_sum}")
        for k in (*COUNT_BOUNDS, *FROZEN_EXACT_ZERO):
            tot = sum(sh.get("counts", {}).get(k, 0) for sh in shards)
            if tot != c.get("counts", {}).get(k, 0):
                raise GradeError(f"{what}: per-shard counts of {k} do not sum to the combined count")
    viol = recompute_violations(c, what)
    return {"has_counters": True, "within_bounds": not viol, "violations": viol,
            "stored_within_bounds": c.get("within_bounds"), "stored_violations": c.get("violations")}  # fmt: skip


def gate_units(units: dict[str, dict[str, Any]]) -> None:
    """Refuse (no comparison is computed) if any unit is out of the frozen CONS-5 bounds."""
    st = {u: unit_status(s, u) for u, s in sorted(units.items())}
    bad = {u: v["violations"] for u, v in st.items() if v["within_bounds"] is False}
    if bad:
        names = ", ".join(f"{u} ({len(v)} violation(s))" for u, v in bad.items())
        raise GradeError("evidence failed closed (CONS-5, decision 0047 section 6): units out of "
                         f"bounds: {names}; no comparison is computed")  # fmt: skip


# ----------------------------------------------------------------------------- helpers
def rel(a: float | None, b: float | None) -> float | None:
    """|a / b - 1|; ``None`` if undefined."""
    if a is None or b is None or b == 0.0:
        return None
    return abs(a / b - 1.0)


def _pt(**kw: Any) -> dict[str, Any]:
    return kw


def _plane(r80: float, f: float, n: int) -> int:
    return int(O.plane_index(r80, f, PITCH_MM, n))


# ----------------------------------------------------------------------------- metrics (pure)
def td_full_n(s: dict[str, Any], t: dict[str, Any]) -> dict[str, Any]:
    r80t = t["point"]["r80_t_mm"]
    tol_a = max(min(R80_REL * r80t, R80_CAP_MM), R80_FLOOR_MM)
    da = abs(s["r80_mm"] - r80t)
    rb = rel(s["r20_minus_r80_mm"], t["point"]["r20_minus_r80_mm"])
    a = _pt(ionmc=s["r80_mm"], topas=r80t, diff_mm=da, tol_mm=tol_a, **{"pass": da <= tol_a})
    b = _pt(ionmc=s["r20_minus_r80_mm"], topas=t["point"]["r20_minus_r80_mm"], rel=rb,
            tol=WIDTH_REL, **{"pass": rb is not None and rb <= WIDTH_REL})  # fmt: skip
    return {"a": a, "b": b, "pass": a["pass"] and b["pass"],
            "ionmc_r80_batch_se_mm": s.get("r80_batch_se_mm"),
            "topas_r80_se_mm": t["se_part_to_part"].get("r80_t_mm")}  # fmt: skip


def att_se_rel(s_val: float, n: int) -> float:
    """Relative SE of mu = -ln S / x* at N histories (plan B.5): sqrt((1 - S) / (N S)) / ln(1/S)."""
    return math.sqrt((1.0 - s_val) / (n * s_val)) / math.log(1.0 / s_val)


def att(s: dict[str, Any], t: dict[str, Any], n_ionmc: int, n_topas: int) -> dict[str, Any]:
    r80t = t["point"]["r80_t_mm"]
    x_star = 0.9 * r80t
    surv = s["survival_primary_zp"]
    k = _plane(0.9 * r80t, 1.0, len(surv))
    s_i, s_t = surv[k], t["point"]["s_xstar_all_gen"]
    if not (s_i and s_t and 0.0 < s_i < 1.0 and 0.0 < s_t < 1.0):
        return {"k_star": k, "s_ionmc": s_i, "s_topas": s_t, "pass": False, "gating": False,
                "reason": "S outside (0, 1)"}  # fmt: skip
    mu_i, mu_t = -math.log(s_i) / x_star, -math.log(s_t) / x_star
    r = rel(mu_i, mu_t)
    se_i, se_t = att_se_rel(s_t, n_ionmc), att_se_rel(s_t, n_topas)
    se = math.hypot(se_i, se_t)
    return {"k_star": k, "x_star_mm": x_star, "s_ionmc": s_i, "s_topas": s_t, "mu_ionmc": mu_i,
            "mu_topas": mu_t, "rel": r, "tol": ATT_MU_REL, "pass": r is not None and r <= ATT_MU_REL,
            "se_rel_ionmc": se_i, "se_rel_topas": se_t, "se_rel_combined": se,
            "gating": se <= ATT_GATE_SE, "topas_s_primary_only": t["point"].get("s_xstar_primary_only")}  # fmt: skip


def build_z(
    s: dict[str, Any], t: dict[str, Any], z_p: int, tols: dict[str, float]
) -> dict[str, Any]:
    r80t = t["point"]["r80_t_mm"]
    pts = []
    for z in range(1, z_p):
        curve = s["fluence_per_z_2mm"][str(z)]
        tol = tols["buildz_light"] if z <= 2 else tols["buildz_heavy"]
        for fi, f in enumerate(FRACTIONS):
            k = _plane(r80t, f, len(curve))
            v_i, v_t = curve[k], t["point"]["plane_values"][f"z{z}"][fi]
            r = rel(v_i, v_t)
            ok = (v_i == 0.0) if (v_t == 0.0 and v_i is not None) else (r is not None and r <= tol)
            pts.append(
                _pt(z=z, f=f, k=k, ionmc=v_i, topas=v_t, rel=r, tol=tol, **{"pass": bool(ok)})
            )
    return {"points": pts, "pass": all(p["pass"] for p in pts)}


def dist(s: dict[str, Any], t: dict[str, Any], tols: dict[str, float]) -> dict[str, Any]:
    r80t = t["point"]["r80_t_mm"]
    grid = s["idd_mev_per_primary_1mm"]
    import numpy as np  # noqa: PLC0415

    y = np.asarray([0.0 if v is None else v for v in grid], dtype=np.float64)
    z_mm = O.centres(y.size, 1.0)
    tails_i = O.tail_fractions(z_mm, y, r80t)  # the same function as the TOPAS record, R80_T anchor
    tot = float(y.sum())
    peak_i = float(y.max()) / tot if tot > 0.0 else None
    tails_t = t["point"]["tail_fractions"]
    peak_t = t["point"].get("idd_peak_fraction")
    if peak_t is None:
        raise GradeError("TOPAS record lacks idd_peak_fraction (records extension required)")
    pts = []
    for k, (a, b) in enumerate(zip(tails_i, tails_t, strict=True), start=1):
        a = None if (a is None or (isinstance(a, float) and math.isnan(a))) else float(a)
        d = None if (a is None or b is None) else abs(a - b)
        r = rel(a, b)
        ok_rel = (r is not None and r <= tols["dist_rel"]) or (b == 0.0 and a == 0.0)
        ok_abs = d is not None and d <= tols["dist_abs"] * peak_t
        pts.append(_pt(bin=k, ionmc=a, topas=b, abs_diff=d, rel=r, rel_tol=tols["dist_rel"],
                       abs_tol=tols["dist_abs"] * peak_t, pass_rel=bool(ok_rel),
                       pass_abs=bool(ok_abs), **{"pass": bool(ok_rel or ok_abs)}))  # fmt: skip
    return {"points": pts, "pass": all(p["pass"] for p in pts), "peak_fraction_topas": peak_t,
            "peak_fraction_ionmc": peak_i,
            "ionmc_tails_own_r80_anchor_report": s.get("tail_fractions_r80_plus_1_to_10cm")}  # fmt: skip


def lat_frag(s: dict[str, Any], t: dict[str, Any]) -> dict[str, Any]:
    r80_i, r80t = s["r80_mm"], t["point"]["r80_t_mm"]
    n = len(s["survival_primary_zp"])
    pts = []
    for z in (1, 2):
        for fi, f in enumerate((0.5, 0.95)):
            m_i = s["lateral_second_moment_mm2_z1_z2_at_0p5_0p95_r80"][str(z)][fi]
            m_t = t["point"]["lateral_second_moment_mm2"][f"z{z}"][fi]
            k_i, k_t = _plane(r80_i, f, n), _plane(r80t, f, n)
            graded = abs(k_i - k_t) <= 1
            w_i = math.sqrt(m_i) if m_i is not None and m_i >= 0.0 else None
            w_t = math.sqrt(m_t) if m_t is not None and m_t >= 0.0 else None
            r = rel(w_i, w_t)
            pts.append(_pt(z=z, f=f, k_ionmc=k_i, k_topas=k_t, dk=k_i - k_t, graded=graded,
                           reason=None if graded else f"plane mismatch dk = {k_i - k_t}",
                           width_ionmc=w_i, width_topas=w_t, rel=r, tol=LAT_WIDTH_REL,
                           **{"pass": bool(r is not None and r <= LAT_WIDTH_REL)}))  # fmt: skip
    g = [p for p in pts if p["graded"]]
    return {"points": pts, "pass": (all(p["pass"] for p in g) if g else None)}


def thin(s: dict[str, Any], t: dict[str, Any], z_p: int, tols: dict[str, float],
         key: str = "thin_partial") -> dict[str, Any]:  # fmt: skip
    fl = s["fluence_per_z_2mm"]
    ent = sum(fl[str(z_p)][:3]) / 3.0
    pts = []
    for z in (z_p - 1, z_p - 2):
        if z < 1:  # He: Z_P - 2 = 0 is not scored
            continue
        v_i = fl[str(z)][-1] / ent if ent > 0.0 else None
        v_t = t["point"][key].get(f"z{z}")
        r = rel(v_i, v_t)
        pts.append(_pt(z=z, ionmc=v_i, topas=v_t, rel=r, tol=tols["thin"],
                       **{"pass": r is not None and r <= tols["thin"]}))  # fmt: skip
    return {"points": pts, "pass": all(p["pass"] for p in pts)}


def thin_pa(s: dict[str, Any], t: dict[str, Any], z_p: int, tols: dict[str, float]) -> dict[str, Any]:
    """THIN-PA: the ionmc side as THIN, the TOPAS side ``thin_partial_pa``; THIN tolerances, strict
    rule.  ``pa_equals_thin_max_rel`` = max |PA / THIN - 1| over the TOPAS partials (diagnostic:
    the ancestor filter is expected to equal THIN)."""
    res = thin(s, t, z_p, tols, "thin_partial_pa")
    th, pa = t["point"].get("thin_partial") or {}, t["point"]["thin_partial_pa"]
    diffs = [rel(pa.get(k), th.get(k)) for k in sorted(pa)]
    known = [d for d in diffs if d is not None]
    res["pa_equals_thin_max_rel"] = max(known) if known else None
    return res


def thin_pv(s: dict[str, Any], t: dict[str, Any], z_p: int, tols: dict[str, float]) -> dict[str, Any]:
    """THIN-PV: the ionmc side as THIN, the TOPAS side ``thin_partial_pv`` (projectile-velocity
    particles only); THIN tolerances, strict multi-point rule.  Reports per point TOPAS / ionmc and
    the TOPAS fraction removed from THIN, ``pv_removed_fraction`` = (THIN - THIN-PV) / THIN."""
    res = thin(s, t, z_p, tols, "thin_partial_pv")
    th = t["point"].get("thin_partial") or {}
    removed: dict[str, Any] = {}
    for p in res["points"]:
        p["topas_over_ionmc"] = (p["topas"] / p["ionmc"]
                                 if p["topas"] is not None and p["ionmc"] not in (None, 0.0)
                                 else None)  # fmt: skip
        v, u = th.get(f"z{p['z']}"), p["topas"]
        removed[f"z{p['z']}"] = (v - u) / v if v and u is not None else None
    res["pv_removed_fraction"] = removed
    return res


def pv_reading(thin_res: dict[str, Any], pv_res: dict[str, Any], tol: float) -> str:
    """Pre-registered reading (A-7 item 7): A if THIN-PV passes and THIN fails; B if THIN-PV fails
    with TOPAS / ionmc above 1 + tol; C otherwise."""
    if pv_res["pass"] and not thin_res["pass"]:
        return "A"
    if not pv_res["pass"] and any(
        (not p["pass"]) and p["topas_over_ionmc"] is not None and p["topas_over_ionmc"] > 1.0 + tol
        for p in pv_res["points"]
    ):
        return "B"
    return "C"


def sr1(s: dict[str, Any]) -> dict[str, Any]:
    """M_estimate = (m_num_p + m_num_d + m_num_t) / initial_mev (results.py), a FRACTION of E0."""
    m = s["sr1"]["M_estimate"]
    if m is None or not 0.0 <= m <= 1.0:
        raise GradeError(f"sr1.M_estimate {m!r} is not a fraction of E0")
    return {"M_estimate": m, "threshold": SR1_FLAG, "approximation_dominant": m > SR1_FLAG}


def cons5(units: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """The CONS-5 bounds row of the graded units, recomputed against the frozen thresholds."""
    per = {name: unit_status(s, name) for name, s in sorted(units.items())}
    return {"units": per, "frozen_bounds": FROZEN_STORED_BOUNDS,
            "verdict": "PASS" if all(v["within_bounds"] is not False for v in per.values()) else "FAIL"}  # fmt: skip


# ----------------------------------------------------------------------------- composition
def evidence_class(row: str, case: int) -> str:
    """"blind", or the seen-reference class (TD-FULL-N and ATT at the held-out cases 8-10, whose
    TOPAS point values were displayed before campaign 2); the verdict is kept either way."""
    return SEEN_CLASS if (ROW_LABEL[row], case) in SEEN_ROWS else "blind"


def report_only_row(s: dict[str, Any], ro: dict[str, Any] | None, z_p: int,
                    tols: dict[str, float], key: str) -> dict[str, Any]:  # fmt: skip
    """THIN-PA / THIN-PV at the campaign-1 THIN cases 11-13: report-only, never a verdict."""
    if ro is None or key not in ro["point"]:
        return {"available": False, "note": "not available"}
    fn = thin_pa if key == "thin_partial_pa" else thin_pv
    return {"available": True, "report_only": True, **fn(s, ro, z_p, tols)}


def grade_case(c: int, s: dict[str, Any], t: dict[str, Any], *, c2: bool = False,
               ro: dict[str, Any] | None = None) -> dict[str, Any]:  # fmt: skip
    ion, e = ALL_CASES[c]
    tols = TOL[TOL_SET[ion]]
    out: dict[str, Any] = {"case": c, "ion": ion, "e_per_u": e, "tolerance_set": TOL_SET[ion],
                           "r80_t_mm": t["point"].get("r80_t_mm"), "sr1": sr1(s)}  # fmt: skip
    if c in BLIND_THIN:
        out["thin"] = thin(s, t, Z_P[ion], tols)
        out["thin_pa"] = thin_pa(s, t, Z_P[ion], tols)
        out["thin_pv"] = thin_pv(s, t, Z_P[ion], tols)
        out["thin_pv"]["reading"] = pv_reading(out["thin"], out["thin_pv"], tols["thin"])
        out["thin_pv"]["reading_text"] = PV_READING[out["thin_pv"]["reading"]]
        out["evidence_class"] = {r: evidence_class(r, c) for r in ("thin", "thin_pa", "thin_pv")}
        return out
    if c in THIN_CASES:
        out["thin"] = thin(s, t, Z_P[ion], tols)
        out["evidence_class"] = {"thin": evidence_class("thin", c)}
        if c2:
            out["thin_pa_report"] = report_only_row(s, ro, Z_P[ion], tols, "thin_partial_pa")
            out["thin_pv_report"] = report_only_row(s, ro, Z_P[ion], tols, "thin_partial_pv")
        return out
    out["evidence_class"] = {r: evidence_class(r, c) for r in ROWS}
    flag = out["sr1"]["approximation_dominant"]
    out["td_full_n"] = td_full_n(s, t)
    out["att"] = att(s, t, int(s["n"]), int(t["n_total"]))
    out["build_z"] = {**build_z(s, t, Z_P[ion], tols), "flag_approximation_dominant": flag}
    out["dist"] = {**dist(s, t, tols), "flag_approximation_dominant": flag}
    out["lat_frag"] = lat_frag(s, t)
    return out


def grade_control(name: str, s: dict[str, Any], t: dict[str, Any]) -> dict[str, Any]:
    """A control must FAIL its row; ``failed`` False is a flag (ATT: STOP, LAT: row becomes report)."""
    row, c = CONTROLS[name]
    ion = ALL_CASES[c][0]
    tols = TOL[TOL_SET[ion]]
    if row == "td_full_n":
        td, d = td_full_n(s, t), dist(s, t, tols)
        res: dict[str, Any] = {"td_full_n_a": td["a"], "dist_pass": d["pass"]}
        failed = (not td["a"]["pass"]) or (not d["pass"])
    elif row == "att":
        res = att(s, t, int(s["n"]), int(t["n_total"]))
        failed = not res["pass"]
    elif row == "build_z":
        res = build_z(s, t, Z_P[ion], tols)
        failed = not res["pass"]
    elif row == "dist":
        res = dist(s, t, tols)
        failed = not res["pass"]
    elif row == "lat_frag":
        res = lat_frag(s, t)
        failed = res["pass"] is not True
    else:
        res = thin(s, t, Z_P[ion], tols)
        failed = not res["pass"]
    return {"control": name, "row": row, "topas_case": c, "failed": bool(failed), "result": res}


def grade_control_pv(name: str, s: dict[str, Any], ro: dict[str, Any]) -> dict[str, Any]:
    """The THIN-PV control: the ``thinctl-*`` unit against the report-only THIN-PV reference of the
    same (ion, energy); must FAIL at the THIN tolerance."""
    _unit, c = PV_CONTROLS[name]
    ion = CASES[c][0]
    res = thin(s, ro, Z_P[ion], TOL[TOL_SET[ion]], "thin_partial_pv")
    return {"control": name, "row": "thin_pv", "topas_case": c, "failed": not res["pass"],
            "result": res}  # fmt: skip


def row_control_ok(controls: dict[str, dict[str, Any]]) -> dict[str, bool]:
    """Per row: True iff EVERY negative control of the row failed (the row is discriminating)."""
    ok: dict[str, bool] = {}
    for v in controls.values():
        ok[v["row"]] = ok.get(v["row"], True) and bool(v["failed"])
    return ok


def aggregate(cases: dict[int, dict[str, Any]], ctl_ok: dict[str, bool], nonfail: list[str],
              *, c2: bool = False, invalid_controls: list[str] | None = None) -> dict[str, Any]:  # fmt: skip
    """Row verdicts per ion over the graded cases.  A gating row never PASSES unless its negative
    control FAILED: ATT -> NOT PROVEN + STOP flag, LAT-FRAG -> report-only, every other row ->
    NOT PROVEN (a FAIL stays FAIL; point differences stay recorded)."""
    stops = ["att: control not discriminating (STOP: dated amendment required)"
             for _ in [0] if ctl_ok.get("att") is False]  # fmt: skip
    lat_report = ctl_ok.get("lat_frag") is False
    rows: dict[str, Any] = {}
    for row in (*ROWS, "thin", *(("thin_pa", "thin_pv") if c2 else ())):
        if row not in ctl_ok and any(row in g or row in g.get("rows_affected", ())
                                     for g in cases.values()):  # fmt: skip
            raise GradeError(f"no negative-control outcome for row {ROW_LABEL[row]}")
        for ion in ("He", "C", "O"):
            res = {c: g[row]["pass"] for c, g in sorted(cases.items())
                   if g["ion"] == ion and row in g}  # fmt: skip
            if row == "att":
                res = {c: v for c, v in res.items() if cases[c]["att"]["gating"]}
            res = {c: v for c, v in res.items() if v is not None}
            ne = [c for c, g in sorted(cases.items())
                  if g["ion"] == ion and row in g.get("rows_affected", ())]  # fmt: skip
            if not res and not ne:
                continue
            v = "PASS" if all(res.values()) else "FAIL"
            if v == "PASS" and ne:
                v = NOT_EVALUABLE
            elif v == "PASS" and not ctl_ok[row]:
                v = "report" if row == "lat_frag" else NOT_PROVEN
            klass = {c: cases[c]["evidence_class"][row] for c in res}
            entry = {"cases": res, "verdict": v, "evidence_class": klass,
                     "counts_as_blind_evidence": all(k == "blind" for k in klass.values()) and not ne}  # fmt: skip
            if ne:
                entry["not_evaluable_cases"] = ne
            rows.setdefault(row, {})[ion] = entry
    ledger = sorted({(g["ion"], g["e_per_u"]) for g in cases.values()
                     if "sr1" in g and g["sr1"]["approximation_dominant"]})  # fmt: skip
    agg = {"rows": rows, "stop_flags": stops, "controls_not_failing": nonfail,
           "row_control_ok": ctl_ok, "lat_frag_becomes_report": lat_report,
           "ledger_downgrade_theory_only_distal_fragment_field": [list(x) for x in ledger]}  # fmt: skip
    if invalid_controls is not None:
        agg["controls_cons5_invalid"] = invalid_controls
    return agg


def with_digest(rec: dict[str, Any]) -> dict[str, Any]:
    body = {k: v for k, v in rec.items() if k != "digest"}
    return {**body, "digest": sha(dumps(body).encode())}


def grade(results: Path, which: str, main_rec: dict[str, Any] | None = None) -> dict[str, Any]:
    main = which == "main"
    cases = [*MAIN_CASES, *THIN_CASES] if main else list(HELD_CASES)
    controls = sorted(CONTROLS) if main else []
    names = [f"summary-case{c}.json" for c in cases] + [f"summary-{c}.json" for c in controls]
    sv = verify_summaries(results, names)
    gate_units({nm[8:-5]: s for nm, s in sv["summaries"].items()})  # BEFORE any comparison
    tv = verify_topas(results, sorted({*cases, *(CONTROLS[n][1] for n in controls)}))
    sm = {c: sv["summaries"][f"summary-case{c}.json"] for c in cases}
    graded = {c: grade_case(c, sm[c], tv["topas"][c]) for c in cases}
    ctl = {n: grade_control(n, sv["summaries"][f"summary-{n}.json"], tv["topas"][CONTROLS[n][1]])
           for n in controls}  # fmt: skip
    units = {**{f"case{c}": s for c, s in sm.items()},
             **{n: sv["summaries"][f"summary-{n}.json"] for n in controls}}  # fmt: skip
    if main:
        ctl_ok, nonfail = row_control_ok(ctl), sorted(k for k, v in ctl.items() if not v["failed"])
    else:  # held-out rows inherit the control outcomes of main.json, RECOMPUTED and bound
        fresh = bound_main_controls(results, main_rec)
        ctl_ok, nonfail = row_control_ok(fresh), sorted(k for k, v in fresh.items() if not v["failed"])
    rec: dict[str, Any] = {"schema": SCHEMA, "set": which,
                           "input_digests": {**sv["digests"], **tv["digests"]},
                           "cases": {str(c): g for c, g in graded.items()}, "controls": ctl,
                           **aggregate(graded, ctl_ok, nonfail), "cons5": cons5(units)}  # fmt: skip
    out: dict[str, Any] = loads(dumps(rec))  # the JSON form (string keys, null for undefined)
    return out


def _need_note(note: dict[str, Any] | None) -> dict[str, Any]:
    if note is None or note.get("campaign") != 2:
        raise GradeError("campaign-2 grading needs seal note 2 (campaign 2)")
    return note


def not_evaluable_case(c: int, st: dict[str, Any]) -> dict[str, Any]:
    """A case whose unit is out of the CONS-5 bounds: every row at it is not evaluable and no
    comparison is computed (rule (8) of 2026-12-08)."""
    ion, e = ALL_CASES[c]
    rows = (("thin", "thin_pa", "thin_pv") if c in BLIND_THIN else
            ("thin",) if c in THIN_CASES else ROWS)  # fmt: skip
    return {"case": c, "ion": ion, "e_per_u": e, "tolerance_set": TOL_SET[ion],
            "not_evaluable": NOT_EVALUABLE, "violations": st["violations"],
            "rows_affected": list(rows),
            "evidence_class": {r: evidence_class(r, c) for r in rows}}  # fmt: skip


def invalid_control(name: str, row: str, case: int) -> dict[str, Any]:
    """A CONS-5-invalid control unit: no comparison; the row it controls cannot PASS."""
    return {"control": name, "row": row, "topas_case": case, "failed": False,
            "invalid": CONTROL_INVALID, "result": None}  # fmt: skip


def controls_c2(results: Path, note: dict[str, Any], held: dict[str, bytes] | None = None,
                ) -> tuple[dict[str, Any], dict[str, str], dict[str, Any]]:  # fmt: skip
    """The campaign-2 control outcomes (the 14 controls and the 3 THIN-PV controls) recomputed from
    the tree: ``(controls, input digests, control unit summaries)``.  A CONS-5-invalid control
    unit gives ``invalid`` and no comparison; a missing report-only THIN-PV reference is recorded
    as not available (the control then cannot discriminate)."""
    sv = verify_summaries(results, [f"summary-{n}.json" for n in sorted(CONTROLS)], note)
    held = {} if held is None else held
    _hold_regenerated(held, "topas", c1_regenerate(results))  # the controls read topas/
    units = {n: sv["summaries"][f"summary-{n}.json"] for n in sorted(CONTROLS)}
    valid = {n: unit_status(s, n)["within_bounds"] is not False for n, s in units.items()}
    tv = verify_topas(results, sorted({c for _r, c in CONTROLS.values()}), note, held)
    index, gate = c2_gate(results, note, held)
    ro, rod = load_report_only(results, THIN_CASES, note, index, held)
    ctl: dict[str, Any] = {}
    for n in sorted(CONTROLS):
        row, c = CONTROLS[n]
        ctl[n] = (grade_control(n, units[n], tv["topas"][c]) if valid[n]
                  else invalid_control(n, row, c))  # fmt: skip
    for n, (unit, c) in sorted(PV_CONTROLS.items()):
        if not valid[unit]:
            ctl[n] = invalid_control(n, "thin_pv", c)
        elif c not in ro or "thin_partial_pv" not in ro[c]["point"]:
            ctl[n] = {"control": n, "row": "thin_pv", "topas_case": c, "failed": False,
                      "available": False, "result": None}  # fmt: skip
        else:
            ctl[n] = grade_control_pv(n, units[unit], ro[c])
    return ctl, {**sv["digests"], **tv["digests"], **gate, **rod}, units


def bound_main_controls_c2(results: Path, main_rec: dict[str, Any] | None, main_name: str,
                           note: dict[str, Any],
                           held: dict[str, bytes] | None = None) -> dict[str, Any]:  # fmt: skip
    """As ``bound_main_controls`` for campaign 2: the committed ``main-c2.json`` must be bound to
    seal note 2 and record every control with the input digests of the current tree; the outcomes
    are RECOMPUTED (never copied) and must equal the recorded ones."""
    recorded = (main_rec or {}).get("controls")
    want = sorted([*CONTROLS, *PV_CONTROLS])
    if not isinstance(recorded, dict) or sorted(recorded) != want:
        raise GradeError(f"grading needs the control outcomes recorded in {main_name}")
    assert main_rec is not None
    if main_rec.get("campaign") != 2 or main_rec.get("seal") != note:
        raise GradeError(f"{main_name} is not bound to seal note 2")
    fresh, digs, _units = controls_c2(results, note, held)
    dig = main_rec.get("input_digests", {})
    for k, v in digs.items():
        if dig.get(k) != v:
            raise GradeError(f"{main_name} is stale: recorded digest of {k} differs from the tree")
    for k in dig:
        if k.startswith("topas-c2/report-only/") and k not in digs:
            raise GradeError(f"{main_name} is stale: recorded {k} is missing from the tree")
    if loads(dumps(fresh)) != recorded:
        raise GradeError(f"recomputed control outcomes differ from those recorded in {main_name}")
    out: dict[str, Any] = loads(dumps(fresh))
    return out


C2_SETS = {"main": (*MAIN_CASES, *THIN_CASES), "heldout": HELD_CASES,
           "blind": (*BLIND_MAIN, *BLIND_THIN)}  # fmt: skip


def grade_c2(results: Path, which: str, note: dict[str, Any],
             main_rec: dict[str, Any] | None = None) -> dict[str, Any]:  # fmt: skip
    """Campaign-2 grading of ``main`` / ``heldout`` / ``blind`` (see the module docstring)."""
    note = _need_note(note)
    cases = list(C2_SETS[which])
    sv = verify_summaries(results, [f"summary-case{c}.json" for c in cases], note)
    sm = {c: sv["summaries"][f"summary-case{c}.json"] for c in cases}
    st = {c: unit_status(s, f"case{c}") for c, s in sm.items()}  # BEFORE any comparison
    held: dict[str, bytes] = {}  # the one verified snapshot of the TOPAS records of this command
    _hold_regenerated(held, "topas", c1_regenerate(results))  # cases / controls read campaign 1
    tv = verify_topas(results, cases, note, held)
    index, gate = c2_gate(results, note, held)
    ro, rod = (load_report_only(results, THIN_CASES, note, index, held)
               if which == "main" else ({}, {}))  # fmt: skip
    graded = {c: (not_evaluable_case(c, st[c]) if st[c]["within_bounds"] is False else
                  grade_case(c, sm[c], tv["topas"][c], c2=True, ro=ro.get(c)))
              for c in cases}  # fmt: skip
    units = {f"case{c}": s for c, s in sm.items()}
    digests = {**sv["digests"], **tv["digests"], **gate, **rod}
    regen = c2_regeneration_info(held)
    regen1 = c1_regeneration_info(held)
    if which == "main":
        ctl, cdig, cunits = controls_c2(results, note, held)
        digests.update(cdig)
        units.update(cunits)
    else:
        ctl = bound_main_controls_c2(results, main_rec, "main-c2.json", note, held)
    ctl_ok = row_control_ok(ctl)
    ctl_ok["thin_pa"] = ctl_ok["thin"]  # THIN-PA inherits the THIN control
    nonfail = sorted(k for k, v in ctl.items() if not v["failed"])
    invalid = sorted(k for k, v in ctl.items() if v.get("invalid"))
    rec: dict[str, Any] = {"schema": SCHEMA_C2, "campaign": 2, "seal": note, "set": which,
                           "input_digests": digests, "topas_c2_regeneration": regen,
                           "topas_c1_regeneration": regen1,
                           "cases": {str(c): g for c, g in graded.items()},
                           "controls": ctl, **aggregate(graded, ctl_ok, nonfail, c2=True,
                                                        invalid_controls=invalid),
                           "cons5": cons5(units)}  # fmt: skip
    out: dict[str, Any] = loads(dumps(rec))
    return out


def stage_record(path: Path, data: bytes, token: str | None = None) -> Path:
    """Write ``data`` to a new fsynced staging file beside ``path`` and return the staging file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f".{path.name}.{token or secrets.token_hex(8)}.staged"
    # mode 0o666 minus the umask, as open(path, "w") would give; O_EXCL: the file is ours
    fd = os.open(tmp, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o666)
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(data)
            fh.flush()
            os.fsync(fh.fileno())
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    return tmp


def _fsync_dir(path: Path) -> None:
    """Make the entries of directory ``path`` durable."""
    fd = os.open(path, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def publish_staged(staged: Path, path: Path, data: bytes) -> None:
    """Publish a staged record without ever replacing ``path``; the staging file is removed once
    ``path`` holds ``data`` durably and is left in place on any failure."""
    try:
        os.link(staged, path)  # atomic publish that never replaces an existing record
    except FileExistsError:
        if path.read_bytes() != data:
            raise GradeError(
                f"{path.name} exists with different content; records are write-once"
            ) from None
    _fsync_dir(path.parent)  # the new entry is durable before the staging file goes
    staged.unlink(missing_ok=True)


def write_once(path: Path, text: str) -> None:
    """A committed record is never overwritten with different content (a FAIL stays FAIL)."""
    data = text.encode("utf-8")
    if path.exists():
        if path.read_bytes() != data:
            raise GradeError(f"{path.name} exists with different content; records are write-once")
        return
    staged = stage_record(path, data)
    try:
        publish_staged(staged, path, data)
    finally:
        staged.unlink(missing_ok=True)


def load_record(path: Path) -> dict[str, Any]:
    rec = loads(path.read_text())
    if with_digest(rec)["digest"] != rec.get("digest"):
        raise GradeError(f"{path.name}: digest does not match its content")
    return rec  # type: ignore[no-any-return]


def bound_main_controls(results: Path, main_rec: dict[str, Any] | None) -> dict[str, Any]:
    """The held-out control outcomes: main.json must record all controls and the digests of the
    control summaries and TOPAS inputs it used, every one equal to the current tree (summaries bound
    to ``seal-manifest.json``, TOPAS cases to ``topas/index.json``); the control outcomes are then
    RECOMPUTED from the tree and must equal the recorded ones.  The recorded booleans are never
    copied."""
    recorded = (main_rec or {}).get("controls")
    if not isinstance(recorded, dict) or sorted(recorded) != sorted(CONTROLS):
        raise GradeError("held-out grading needs the control outcomes recorded in main.json")
    dig = main_rec.get("input_digests", {}) if main_rec else {}
    man = loads((results / "seal-manifest.json").read_text())
    cases = sorted({CONTROLS[n][1] for n in CONTROLS})
    need = [f"summary-{n}.json" for n in CONTROLS] + [f"topas/case-{c}.json" for c in cases]
    need.append("topas/index.json")
    for k in need:
        f = results / k
        cur = sha(f.read_bytes()) if f.is_file() else None
        if cur is None or dig.get(k) != cur:
            raise GradeError(f"main.json is stale: recorded digest of {k} differs from the tree")
        if k.startswith("summary-") and man["digests"].get(f"summary/{k}") != cur:
            raise GradeError(f"{k}: sha256 differs from seal-manifest.json")
    sv = verify_summaries(results, [f"summary-{n}.json" for n in CONTROLS])
    gate_units({k[8:-5]: v for k, v in sv["summaries"].items()})
    tv = verify_topas(results, cases)
    fresh = {n: grade_control(n, sv["summaries"][f"summary-{n}.json"], tv["topas"][CONTROLS[n][1]])
             for n in sorted(CONTROLS)}  # fmt: skip
    if loads(dumps(fresh)) != recorded:
        raise GradeError("recomputed control outcomes differ from those recorded in main.json")
    out: dict[str, Any] = loads(dumps(fresh))
    return out


def run_main(results: Path = RESULTS, out: Path = GRADING, campaign: int = 1,
             note: dict[str, Any] | None = None) -> dict[str, Any]:  # fmt: skip
    if campaign == 2:
        rec = with_digest(grade_c2(results, "main", _need_note(note)))
        write_once(out / "main-c2.json", dumps(rec))
        return rec
    refuse_if_resealed(results)
    rec = with_digest(grade(results, "main"))
    write_once(out / "main.json", dumps(rec))
    return rec


def run_c2_dependent(results: Path, out: Path, which: str,
                     note: dict[str, Any] | None) -> dict[str, Any]:  # fmt: skip
    """``heldout`` / ``blind`` of campaign 2: need the committed, digest-verified ``main-c2.json``
    (bound to seal note 2; its control outcomes are recomputed from the tree)."""
    note = _need_note(note)
    if not (out / "main-c2.json").is_file():
        raise GradeError(f"{which} grading needs the committed main-c2.json first")
    main = load_record(out / "main-c2.json")
    rec = grade_c2(results, which, note, main)
    rec["controls"] = {"see": "main-c2.json", "main_digest": main["digest"]}
    rec["main_digest"] = main["digest"]
    rec = with_digest(rec)
    write_once(out / f"{which}-c2.json", dumps(rec))
    return rec


def run_heldout(results: Path = RESULTS, out: Path = GRADING, campaign: int = 1,
                note: dict[str, Any] | None = None) -> dict[str, Any]:  # fmt: skip
    if campaign == 2:
        return run_c2_dependent(results, out, "heldout", note)
    refuse_if_resealed(results)
    if not (out / "main.json").is_file():
        raise GradeError("held-out grading needs the committed main.json first")
    main = load_record(out / "main.json")
    rec = grade(results, "heldout", main)
    rec["controls"] = {"see": "main.json", "main_digest": main["digest"]}
    rec["main_digest"] = main["digest"]
    rec = with_digest(rec)
    write_once(out / "heldout.json", dumps(rec))
    return rec


def run_blind(results: Path = RESULTS, out: Path = GRADING,
              note: dict[str, Any] | None = None) -> dict[str, Any]:  # fmt: skip
    """Campaign-2 blind cases 16-21 (needs main-c2.json and ``topas-c2/`` bound to seal note 2)."""
    return run_c2_dependent(results, out, "blind", note)


def run_cons5(results: Path = RESULTS, out: Path = GRADING, campaign: int = 1,
              note: dict[str, Any] | None = None) -> dict[str, Any]:  # fmt: skip
    """CONS-5 of every sealed unit as recorded against its own bounds (reads no TOPAS file)."""
    if campaign == 1:
        refuse_if_resealed(results)
    else:
        note = _need_note(note)
    raw = (results / "seal-manifest.json").read_bytes()  # read once: names, note and digests
    man = verify_seal_c2(results, _need_note(note), raw) if campaign == 2 else loads(raw.decode())
    names = sorted(k[len("summary/"):] for k in man["digests"] if k.startswith("summary/summary-"))
    if campaign == 2 and set(names) != C2_SEALED_SUMMARIES:
        raise GradeError("seal-manifest.json does not list exactly the 33 sealed units: missing "
                         f"{sorted(C2_SEALED_SUMMARIES - set(names))}, additional "
                         f"{sorted(set(names) - C2_SEALED_SUMMARIES)}")  # fmt: skip
    sv = verify_summaries(results, names, note if campaign == 2 else None, raw=raw)
    units: dict[str, Any] = {}
    nocounters: list[str] = []
    maxima: dict[str, Any] = {}
    for nm, s in sorted(sv["summaries"].items()):
        u = nm[len("summary-"):-len(".json")]
        st = unit_status(s, u)  # recomputed against the frozen thresholds; bounds must equal them
        c = (s.get("counters_summary") or {}).get("combined")
        if c is None:
            if st["nuclear_off"]:
                nocounters.append(u)  # accepted: nuclear off (control none), no counters exist
            else:
                units[u] = {"within_bounds": False, "violations": ["no_counters"]}
            continue
        per_shard = [{"n_histories": sh["n_histories"], "fractions": sh["fractions"],
                      "within_bounds": not recompute_violations(sh, f"{u} shard"),
                      "violations": recompute_violations(sh, f"{u} shard")}
                     for sh in s["counters_summary"].get("per_shard", [])]  # fmt: skip
        units[u] = {"within_bounds": st["within_bounds"], "violations": st["violations"],
                    "stored_within_bounds": st["stored_within_bounds"],
                    "stored_violations": st["stored_violations"], "counts": c["counts"],
                    "fractions": c["fractions"], "n_histories": c["n_histories"],
                    "per_shard": per_shard}  # fmt: skip
        for k, v in c["fractions"].items():
            if v is not None and (k not in maxima or v > maxima[k]["value"]):
                maxima[k] = {"value": v, "unit": u, "bound": FROZEN_BOUNDS.get(k)}
    bad = sorted(u for u, v in units.items() if v["within_bounds"] is False)
    body: dict[str, Any] = {
        "schema": SCHEMA, "set": "cons5", "input_digests": sv["digests"],
        "frozen_bounds": FROZEN_STORED_BOUNDS, "units": units,
        "units_without_counters_nuclear_off": nocounters,
        "n_units": len(units) + len(nocounters), "n_units_violating": len(bad),
        "units_violating": bad, "max_fraction_by_counter": maxima,
        "verdict": "FAIL" if bad else "PASS"}  # fmt: skip
    if campaign == 2:
        body = {**body, "schema": SCHEMA_C2, "campaign": 2, "seal": note}
    rec = with_digest(body)
    final: dict[str, Any] = loads(dumps(rec))
    write_once(out / ("cons5-c2.json" if campaign == 2 else "cons5.json"), dumps(final))
    return final


def run_thin_he(results: Path = RESULTS, out: Path = GRADING) -> dict[str, Any]:
    """THIN-He: case 11 against TOPAS case 11 (z1 only, calibrated 35 %); ``thinctl-He`` must fail."""
    refuse_if_resealed(results)
    sv = verify_summaries(results, ["summary-case11.json", "summary-thinctl-He.json"])
    s, ctl = sv["summaries"]["summary-case11.json"], sv["summaries"]["summary-thinctl-He.json"]
    gate_units({"case11": s, "thinctl-He": ctl})  # BEFORE any comparison
    tv = verify_topas(results, [11])
    t = tv["topas"][11]
    tols = TOL[TOL_SET["He"]]
    res = thin(s, t, Z_P["He"], tols)
    cres = thin(ctl, t, Z_P["He"], tols)
    verdict = "PASS" if res["pass"] and not cres["pass"] else (
        "FAIL" if not res["pass"] else "not proven (the control does not fail)")  # fmt: skip
    rec = with_digest({
        "schema": SCHEMA, "set": "thin-he", "input_digests": {**sv["digests"], **tv["digests"]},
        "case": 11, "tolerance_set": TOL_SET["He"], "tol": tols["thin"], "sr1": sr1(s),
        "result": res, "control": {"unit": "thinctl-He", "failed": not cres["pass"], "result": cres},
        "verdict": verdict, "cons5_status": {"case11": unit_status(s), "thinctl-He": unit_status(ctl)},
        "not_evaluable": "every other TOPAS-graded row: evidence failed closed (CONS-5)",
    })  # fmt: skip
    final: dict[str, Any] = loads(dumps(rec))
    write_once(out / "thin-he.json", dumps(final))
    return final


def _fmt(v: Any) -> str:
    return "n/a" if v is None else (f"{v:.4g}" if isinstance(v, float) else str(v))


def report(out: Path = GRADING) -> str:
    lines = ["# V3-009 grading report (generated; not a clinical claim)", ""]
    if (out / "cons5.json").is_file():
        c5 = load_record(out / "cons5.json")
        lines += [f"## CONS-5 (digest {c5['digest'][:12]}): {c5['verdict']}", "",
                  f"{c5['n_units_violating']} of {len(c5['units'])} units with counters violate the "
                  f"bounds; without counters: {c5['units_without_counters_nuclear_off']}", "",
                  "| counter | max fraction | unit | bound |", "|---|---|---|---|"]  # fmt: skip
        for k, v in sorted(c5["max_fraction_by_counter"].items()):
            lines.append(f"| {k} | {_fmt(v['value'])} | {v['unit']} | {_fmt(v['bound'])} |")
        lines.append("")
    if (out / "thin-he.json").is_file():
        th = load_record(out / "thin-he.json")
        lines += [f"## THIN-He (digest {th['digest'][:12]}): {th['verdict']}", "",
                  "| point | ionmc | TOPAS | rel | tol | verdict |", "|---|---|---|---|---|---|"]  # fmt: skip
        for p in th["result"]["points"]:
            lines.append(f"| Z = {p['z']} | {_fmt(p['ionmc'])} | {_fmt(p['topas'])} | "
                         f"{_fmt(p['rel'])} | {_fmt(p['tol'])} | {p['pass']} |")  # fmt: skip
        ctl = th["control"]
        lines += ["", f"Control {ctl['unit']}: {'fails (as required)' if ctl['failed'] else 'PASSES'}",
                  f"{th['not_evaluable']}", ""]  # fmt: skip
    for nm in ("main", "heldout"):
        if not (out / f"{nm}.json").is_file():
            continue
        rec = load_record(out / f"{nm}.json")
        lines += [f"## {nm} (digest {rec['digest'][:12]})", "", "| row | ion | verdict | cases | evidence class |",
                  "|---|---|---|---|---|"]  # fmt: skip
        for row, ions in rec["rows"].items():
            for ion, v in ions.items():
                klass = "blind" if v["counts_as_blind_evidence"] else "SEEN-REFERENCE (not blind evidence)"
                lines.append(f"| {row} | {ion} | {v['verdict']} | {v['cases']} | {klass} |")
        lines += ["", f"CONS-5: {rec['cons5']['verdict']}; stop flags: {rec['stop_flags']}", ""]
        for c, g in rec["cases"].items():
            lines += [f"### case {c} ({g['ion']} {g['e_per_u']:g} MeV/u), "
                      f"M = {_fmt(g['sr1']['M_estimate'])}", ""]  # fmt: skip
            lines += [f"- {ROW_LABEL[r]}: pass = {g[r].get('pass')}; {g['evidence_class'][r]}"
                      for r in (*ROWS, "thin") if r in g]  # fmt: skip
            lines += ["", "| row | class | point | ionmc | TOPAS | diff | tol | verdict |",
                      "|---|---|---|---|---|---|---|---|"]  # fmt: skip
            for row in (*ROWS, "thin"):
                for p in g.get(row, {}).get("points", []):
                    key = {k: p[k] for k in ("z", "f", "bin") if k in p}
                    klass = g["evidence_class"].get(row, "blind")
                    ion_v = _fmt(p.get("ionmc", p.get("width_ionmc")))
                    top_v = _fmt(p.get("topas", p.get("width_topas")))
                    lines.append(f"| {row} | {klass} | {key} | {ion_v} | {top_v} | "
                                 f"{_fmt(p.get('rel', p.get('abs_diff')))} | "
                                 f"{_fmt(p.get('tol', p.get('rel_tol')))} | {p['pass']} |")  # fmt: skip
            lines.append("")
    lines += _report_c2(out)
    return "\n".join(lines) + "\n"


def _report_c2(out: Path) -> list[str]:
    """Campaign-2 records: counts and verdicts only (no TOPAS point value is ever printed)."""
    lines: list[str] = []
    if (out / "cons5-c2.json").is_file():
        c5 = load_record(out / "cons5-c2.json")
        lines += [f"## CONS-5 campaign 2 (digest {c5['digest'][:12]}): {c5['verdict']}", "",
                  f"{c5['n_units_violating']} of {len(c5['units'])} units with counters violate the "
                  f"bounds; without counters: {c5['units_without_counters_nuclear_off']}", ""]  # fmt: skip
    for nm in ("main-c2", "heldout-c2", "blind-c2"):
        if not (out / f"{nm}.json").is_file():
            continue
        rec = load_record(out / f"{nm}.json")
        ctl = rec["controls"]
        ctl_txt = (f"controls inherited from {ctl['see']} (digest-bound)" if "see" in ctl
                   else f"{len(ctl)} controls")
        lines += [f"## {nm} (digest {rec['digest'][:12]}): {len(rec['cases'])} cases, {ctl_txt}", "",
                  "| row | ion | verdict | cases | evidence class |", "|---|---|---|---|---|"]  # fmt: skip
        for row, ions in rec["rows"].items():
            for ion, v in ions.items():
                klass = "blind" if v["counts_as_blind_evidence"] else "SEEN-REFERENCE (not blind evidence)"
                lines.append(f"| {row} | {ion} | {v['verdict']} | {v['cases']} | {klass} |")
        lines += ["", f"CONS-5: {rec['cons5']['verdict']}; stop flags: {rec['stop_flags']}; "
                  f"invalid controls: {rec.get('controls_cons5_invalid')}", ""]  # fmt: skip
        for c, g in rec["cases"].items():
            if "thin_pv" in g:
                lines.append(f"- case {c} THIN-PV reading {g['thin_pv']['reading']}")
            if "not_evaluable" in g:
                lines.append(f"- case {c}: {g['not_evaluable']}")
        lines.append("")
    return lines


# ----------------------------------------------------------------------------- campaign 3
# A-13 item (9), clarifications 1 (b)(c), 6 (c), 12 (a)(g), A-15 (4)(c)/(5), decisions D-12..D-16.
# The grader reads the sealed c3 summaries, ``c3/predicates.json``, ``c3/seal-manifest.json`` and the
# campaign-3 TOPAS records; it recomputes nothing from partials and never calls ``seal_problem``.
SCHEMA_C3 = "ionmc-v3009-grading-c3-1"
# campaign 3 was graded once at f3e3341f and its records committed at 4cab812c
C3_GRADING_RECORDED = "4cab812c"
C3_SEAL_VERIFY_LOG = "20261224T203933Z-c3-seal-verify-u"  # the logged ``seal --verify`` run at U
C3_ION_CASES: dict[str, tuple[int, int]] = {"He": (22, 25), "C": (23, 26), "O": (24, 27)}
C3_CASE_ION = {c: ion for ion, cs in C3_ION_CASES.items() for c in cs}
C3_K_CASES = (23, 24, 26, 27)  # the K arm exists at C and O only (He 200 has none)
C3_DEPTH_CASES, C3_THIN_CASES = (22, 23, 24), (25, 26, 27)
# control unit prefix -> row; every control is one per (row, ion); the THIN control unit is graded
# against THIN, THIN-PA and THIN-PV of its fresh THIN case
C3_CONTROL_ROW = {"att": "att", "buildz": "build_z", "dist": "dist", "lat": "lat_frag",
                  "tdfulln": "td_full_n", "thin": "thin"}  # fmt: skip
C3_PRED_ROW = {"ATT": "att", "BUILD-Z": "build_z", "DIST": "dist", "LAT-FRAG": "lat_frag",
               "TD-FULL-N": "td_full_n", "THIN": "thin", "THIN-PA": "thin_pa",
               "THIN-PV": "thin_pv"}  # fmt: skip
C3_STOP_STEP = "section F STOP of item (15) takes effect for everything after step (xi)"
K_SUPPORTED = "K supported vs TOPAS"
K_CONTRADICTED = "K contradicted vs TOPAS"
NON_DISC = "non-discriminating"
NON_DISC_UNRESOLVED = "non-discriminating (unresolved two-arm difference)"
NON_DISC_O = "non-discriminating (cannot support K: clarification 1 (b))"
NON_DISC_A15 = "non-discriminating (cannot support K: A-15 (5))"
NON_DISC_PRE = "non-discriminating (pre-label, item (6))"
NON_DISC_NO_K = "non-discriminating (no K arm: no K evidence)"
NON_DISC_NOT_GRADED = "non-discriminating (not graded)"
NON_DISC_NOPRED = "non-discriminating for K (no a-priori predictor)"
RULE_O = "clarification 1 (b) (oxygen)"
RULE_C_NOPRED = "item (6)/A-15 (carbon no-predictor row)"
RULE_GENERAL = "item (9)"
RULE_NO_K = "item (2) (helium: no K arm)"
RES_NOT_APPLICABLE = "resolution not applicable (component not DISCRIMINATING)"
RES_ATT_TEXT = "resolution on the scored survival estimator; sign mapped through S = exp(-mu*L)"
RES_BUILDZ_TEXT = ("resolution on the scored plane fluence anchored at each unit's own R80 "
                   "(SB_ANCHOR), not at the TOPAS plane; at C case 23 the B, K and CSDA planes "
                   "coincide (4a report)")  # fmt: skip
C3_SEAL_OUTCOME_SCHEMA = "ionmc-v3009-topas-c3-seal-outcome-1"


def _c3() -> Any:
    """The frozen campaign-3 definitions module (imported only for its constants)."""
    if str(HERE) not in sys.path:
        sys.path.insert(0, str(HERE))
    return importlib.import_module("v3009_c3")


def c3_units() -> list[str]:
    """The 28 sealed unit names: 10 case units and 18 controls."""
    cases = [f"c3-case{c}-{a}" for c in (*C3_DEPTH_CASES, *C3_THIN_CASES)
             for a in (("B", "K") if c in C3_K_CASES else ("B",))]  # fmt: skip
    ctl = [f"c3-{p}-{ion}" for p in C3_CONTROL_ROW for ion in C3_ION_CASES]
    return [*cases, *ctl]


def c3_plan_sentences(plan_text: str) -> dict[str, str]:
    """The clarification 6 (c) limit sentence and the addendum 3 (e) disclosure sentence, quoted
    verbatim from the plan (decision D-14); refuses unless each is found exactly once."""
    c6 = [ln for ln in plan_text.splitlines() if "A-13 clarification 6 (orchestrator" in ln]
    a3 = [ln for ln in plan_text.splitlines() if "A-13 clarification 5, addendum 3 (orchestrator" in ln]
    if len(c6) != 1 or len(a3) != 1:
        raise GradeError("the plan lacks exactly one clarification 6 and one addendum 3 paragraph")
    i, j = c6[0].find("Limit: this proves each bound run"), c6[0].find(" (d) Synthetic tests")
    k = a3[0].find('is replaced by: "')
    m = a3[0].find('" (f) No seed', k)
    if min(i, j, k, m) < 0 or j < i:
        raise GradeError("the clarification 6 (c) / addendum 3 (e) sentences are not in the plan")
    return {"clarification_6c": c6[0][i:j], "addendum_3e": a3[0][k + len('is replaced by: "'):m]}


C3_PARTS = (0, 1, 2, 3)
C3_SEED_BASE = 20907000  # seed = 20907000 + 100 part + case (clarification 12 (f))


def verify_topas_c3_outputs(top: Path, index: dict[str, Any], u: str, rec: Any, *, git: Any = None,
                            seal_review_head: str = "") -> dict[str, bytes]:  # fmt: skip
    """F1: ``topas-c3/`` is exactly the records builder's output for the 24 bound runs.  Returns the
    bytes of every output file except ``seal-outcome.json`` (keyed by path relative to ``topas-c3``)."""
    cases = (*C3_DEPTH_CASES, *C3_THIN_CASES)
    runs = index.get("runs")
    if not isinstance(runs, list) or len(runs) != len(cases) * len(C3_PARTS):
        raise GradeError("topas-c3/index.json does not list exactly 24 runs")
    rid: dict[tuple[int, int], str] = {}
    for r in runs:
        rid[(r.get("case"), r.get("part"))] = r.get("run_id")
    if set(rid) != {(c, p) for c in cases for p in C3_PARTS} or len(rid) != len(runs):
        raise GradeError("topas-c3/index.json runs are not the (case, part) set 22-27 x 0-3 once each")
    ids = list(rid.values())
    if (any(not isinstance(i, str) or not i for i in ids) or len(set(ids)) != len(ids)):
        raise GradeError("topas-c3/index.json run ids are missing or not unique")
    head = index.get("run_head")
    if not isinstance(head, str) or not head or any(r.get("code_sha") != head for r in runs):
        raise GradeError("topas-c3/index.json run_head is absent or differs from a run code_sha")
    bound = [a.get("run_id") for a in index.get("attempts") or [] if a.get("status") == "bound"]
    if sorted(bound) != sorted(ids):
        raise GradeError("topas-c3/index.json bound attempts are not exactly the 24 listed runs")
    # the designated run HEAD and the frozen chronological order (run-head note, RUN_ORDER_C3)
    try:
        designated = rec.designated_run_head(git, seal_review_head, "HEAD")
    except rec.RecordsError as exc:
        raise GradeError(f"run-head note: {exc}") from exc
    if not (head == index.get("designated_run_head") == index.get("run_head_note_commit") == designated):
        raise GradeError("topas-c3/index.json run_head / designated_run_head differ from the designated run HEAD")
    att = index.get("attempts")
    seq = [(a.get("case"), a.get("part"), a.get("status"), a.get("run_id")) for a in att or []]
    if index.get("run_order") != [[c, p] for c, p, _s, _r in seq]:
        raise GradeError("topas-c3/index.json run_order differs from its attempts")
    for i, (c, p, st, r) in enumerate(seq):
        if st == "failed-at-runner":
            if not (i + 1 < len(seq) and seq[i + 1][:3] == (c, p, "bound")):
                raise GradeError("topas-c3/index.json: a failed attempt is not immediately followed by its retry")
        elif st != "bound" or rid.get((c, p)) != r:
            raise GradeError("topas-c3/index.json attempts hold an unexpected status or run id")
    if [(c, p) for c, p, st, _r in seq if st == "bound"] != list(rec.RUN_ORDER_C3):
        raise GradeError("topas-c3/index.json bound runs are not in the frozen run order RUN_ORDER_C3")
    if (index.get("seal_topology") or {}).get("U") != u:
        raise GradeError("topas-c3/index.json seal_topology.U differs from the manifest's U")
    want = {f"case-{c}.json" for c in cases} | {"summary.json", "index.json",
                                                "seed-binding-topas-c3.json"} | {f"runs/{i}.json" for i in ids}  # fmt: skip
    files = {p.relative_to(top).as_posix(): p.read_bytes() for p in sorted(top.rglob("*")) if p.is_file()}
    outcome = files.pop("seal-outcome.json", None)
    if outcome is None or set(files) != want:
        extra, miss = sorted(set(files) - want), sorted(want - set(files))
        raise GradeError(f"topas-c3 files are not the builder's output (missing {miss}, extra {extra})")
    sb = loads(files["seed-binding-topas-c3.json"].decode())
    ents = sb.get("entries")
    if not isinstance(ents, list) or len(ents) != len(ids):
        raise GradeError("seed-binding-topas-c3.json does not hold exactly 24 entries")
    seen = set()
    for e in ents:
        k = (e.get("case"), e.get("part"))
        if k not in rid or k in seen:
            raise GradeError("seed-binding-topas-c3.json entries are not the 24 (case, part) pairs")
        seen.add(k)
        if e.get("seed") != C3_SEED_BASE + 100 * k[1] + k[0]:
            raise GradeError(f"seed-binding-topas-c3.json: wrong seed for case {k[0]} part {k[1]}")
        if e.get("run_id") != rid[k]:
            raise GradeError("seed-binding-topas-c3.json run_id differs from topas-c3/index.json")
        if not isinstance(e.get("record_sha256"), str) or len(e["record_sha256"]) != 64:
            raise GradeError("seed-binding-topas-c3.json record digest is malformed")
        run = loads(files[f"runs/{rid[k]}.json"].decode())
        if (not isinstance(run.get("record"), dict)
                or e.get("run_record_sha256") != rec.record_object_sha256(run["record"])):  # fmt: skip
            raise GradeError(f"seed-binding-topas-c3.json run_record_sha256 differs from runs/{rid[k]}.json")
    if len({e["record_sha256"] for e in ents}) != len(ents):
        raise GradeError("seed-binding-topas-c3.json record digests are not distinct")
    for c in cases:
        r = loads(files[f"case-{c}.json"].decode())
        if r.get("run_ids") != [rid[(c, p)] for p in C3_PARTS]:
            raise GradeError(f"topas-c3/case-{c}.json run_ids differ from topas-c3/index.json")
        per = rec.EVIDENCE_HISTORIES
        if r.get("histories_per_part") != per or r.get("n_total") != per * len(C3_PARTS):
            raise GradeError(f"topas-c3/case-{c}.json n_total is not {len(C3_PARTS)} x {per}")
        if "digest" in r and with_digest(r)["digest"] != r["digest"]:  # the builder writes none
            raise GradeError(f"topas-c3/case-{c}.json digest does not verify")
    smap = loads(outcome.decode()).get("outputs_sha256")
    if not isinstance(smap, dict) or set(smap) != want:
        raise GradeError("seal-outcome.json outputs_sha256 does not list exactly the builder outputs")
    for name, raw in sorted(files.items()):
        if smap[name] != sha(raw):
            raise GradeError(f"topas-c3/{name}: sha256 differs from seal-outcome.json outputs_sha256")
    if loads(outcome.decode()).get("outputs_manifest_sha256") != rec.outputs_manifest_sha256(
            {n: sha(raw) for n, raw in files.items()}):  # fmt: skip
        raise GradeError("seal-outcome.json outputs_manifest_sha256 differs from the recomputed outputs map")
    return files


def verify_seal_c3_light(results: Path, *, plan: Path | None = None, git: Any = None,
                         log_root: Path | None = None, wt_root: Path | None = None) -> dict[str, Any]:  # fmt: skip
    """Clarification 12 (a): ONLY the commit topology (U the unique adder of the c3 manifest,
    ``parents(U) == [seal_sha]``), the digest of the manifest at HEAD against U's, every
    ``files_sha256`` entry against HEAD (and the tree), ``topas-c3/index.json`` ``seal`` against seal
    note 3 at HEAD, and the builder's ``topas-c3/seal-outcome.json`` (refused if absent or not OK).
    It never imports or calls ``seal_problem`` and never rebuilds a summary."""
    rec = _records()
    g = git if git is not None else rec.default_git(ROOT)
    c3 = results / "c3"
    top = results / "topas-c3"
    if (top / "refusal.json").exists():
        raise GradeError("topas-c3/refusal.json exists: the records builder refused (STOP)")
    try:
        note = rec.parse_seal_note(g.blob("HEAD", rec.PLAN_REL).decode(), 3)
        u = g.rev_parse(note["seal_manifest_commit"])
        man_rel = rec.C3_SEAL_MANIFEST_REL
        if g.adders("HEAD", man_rel) != [u]:
            raise GradeError("U is not the unique adder of the c3 seal manifest")
        raw_u, raw_h = g.blob(u, man_rel), g.blob("HEAD", man_rel)
        sm = json.loads(raw_u)
        if g.parents(u) != [sm["seal_sha"]]:
            raise GradeError("the sole parent of U is not the manifest seal_sha")
        if raw_u != raw_h or (c3 / "seal-manifest.json").read_bytes() != raw_h:
            raise GradeError("the c3 seal manifest at HEAD or in the tree differs from U's")
        for name, want in sorted(sm["files_sha256"].items()):
            if sha(g.blob("HEAD", f"{rec.C3_REL}/{name}")) != want:
                raise GradeError(f"sha256 of {name} at HEAD differs from the seal manifest")
            if sha((c3 / name).read_bytes()) != want:
                raise GradeError(f"sha256 of {name} in the tree differs from the seal manifest")
    except (rec.RecordsError, KeyError) as exc:
        raise GradeError(f"seal topology: {exc}") from exc
    index = loads((top / "index.json").read_text())
    if index.get("seal") != note:
        raise GradeError("topas-c3/index.json seal differs from seal note 3 at HEAD")
    msha = sha(raw_u)
    topo = index.get("seal_topology") or {}
    if topo.get("U") != u or topo.get("manifest_sha256") != msha:
        raise GradeError("topas-c3/index.json seal_topology differs from the recomputed topology")
    f = top / "seal-outcome.json"
    if not f.is_file():
        raise GradeError("topas-c3/seal-outcome.json is absent (clarification 12 (a))")
    out = loads(f.read_text())
    if (out.get("schema") != C3_SEAL_OUTCOME_SCHEMA or out.get("result") != "OK"
            or out.get("head_arg") != u or out.get("manifest_sha256") != msha
            or out.get("verify_runs") is not True):  # fmt: skip
        raise GradeError("topas-c3/seal-outcome.json is not an OK outcome at U for this manifest")
    if out.get("h1_caveat") != _c3().H1_CAVEAT:
        raise GradeError("seal-outcome.json h1_caveat differs from the frozen H1_CAVEAT")
    files = verify_topas_c3_outputs(top, index, u, rec, git=g,
                                    seal_review_head=note["seal_review_head"])  # F1: 24 bound runs, bytes bound
    texts = {k: v.decode() for k, v in files.items()}
    problems = rec.check_seal_outcome_c3(f.read_text(), texts, root=ROOT, log_root=log_root,
                                         wt_root=wt_root or ROOT)  # fmt: skip
    if problems:
        raise GradeError(f"seal-outcome.json fails the records builder's validation: {problems}")
    return {"U": u, "manifest": sm, "manifest_sha256": msha, "seal_note": note, "index": index,
            "seal_outcome": out}  # fmt: skip


def load_topas_c3(results: Path, index: dict[str, Any]) -> dict[int, dict[str, Any]]:
    """The six campaign-3 TOPAS case records, bound to ``index.json`` and ``summary.json``."""
    top = results / "topas-c3"
    summ = loads((top / "summary.json").read_text())
    if summ.get("schema") != "ionmc-v3009-topas-summary-c3-1":
        raise GradeError("topas-c3/summary.json has an unexpected schema")
    recs: dict[int, dict[str, Any]] = {}
    for c in (*C3_DEPTH_CASES, *C3_THIN_CASES):
        r = loads((top / f"case-{c}.json").read_text())
        if (r.get("campaign") != 3 or r.get("case") != c or r.get("seal") != index.get("seal")
                or r.get("schema") != "ionmc-v3009-topas-case-1"):  # fmt: skip
            raise GradeError(f"topas-c3/case-{c}.json is not bound to campaign 3 / the seal note")
        if (summ.get("cases") or {}).get(str(c), {}).get("point") != r.get("point"):
            raise GradeError(f"topas-c3/case-{c}.json point differs from topas-c3/summary.json")
        recs[c] = r
    return recs


def load_summaries_c3(results: Path, manifest: dict[str, Any]) -> dict[str, dict[str, Any]]:
    """The 28 sealed summaries, each digest-checked against the manifest BEFORE any number is read."""
    want = c3_units()
    if sorted(manifest.get("units", {})) != sorted(want):
        raise GradeError("the c3 seal manifest does not list exactly the 28 expected units")
    out: dict[str, dict[str, Any]] = {}
    for u in want:
        raw = (results / "c3" / f"summary-{u}.json").read_bytes()
        if sha(raw) != manifest["units"][u]["summary_sha256"]:
            raise GradeError(f"summary-{u}.json: sha256 differs from the seal manifest")
        s = loads(raw.decode())
        if s.get("unit") != u:
            raise GradeError(f"summary-{u}.json names unit {s.get('unit')!r}")
        out[u] = s
    return out


# ---- per-arm and control row results (the campaign-2 row functions, TOL of the projectile)
def grade_depth_c3(c: int, s: dict[str, Any], t: dict[str, Any]) -> dict[str, Any]:
    ion = C3_CASE_ION[c]
    tols = TOL[TOL_SET[ion]]
    return {"case": c, "ion": ion, "sr1": sr1(s), "td_full_n": td_full_n(s, t),
            "att": att(s, t, int(s["n"]), int(t["n_total"])),
            "build_z": build_z(s, t, Z_P[ion], tols), "dist": dist(s, t, tols),
            "lat_frag": lat_frag(s, t)}  # fmt: skip


def grade_thin_c3(c: int, s: dict[str, Any], t: dict[str, Any]) -> dict[str, Any]:
    ion = C3_CASE_ION[c]
    tols = TOL[TOL_SET[ion]]
    return {"case": c, "ion": ion, "thin": thin(s, t, Z_P[ion], tols),
            "thin_pa": thin_pa(s, t, Z_P[ion], tols), "thin_pv": thin_pv(s, t, Z_P[ion], tols)}  # fmt: skip


def grade_controls_c3(sums: dict[str, dict[str, Any]], topas: dict[int, dict[str, Any]],
                      status: dict[str, dict[str, Any]],
                      rows: dict[str, str] = C3_CONTROL_ROW) -> dict[str, dict[str, Any]]:  # fmt: skip
    """One entry per (row, ion): ``failed`` True is the required outcome; ``valid`` False if the
    control unit is CONS-5-invalid (no comparison is computed, the row cannot PASS)."""
    out: dict[str, dict[str, Any]] = {}
    for prefix, row in rows.items():
        for ion, (dc, tc) in C3_ION_CASES.items():
            unit = f"c3-{prefix}-{ion}"
            s = sums[unit]
            case = tc if row == "thin" else dc
            if s.get("case") != case:
                raise GradeError(f"{unit}: control case {s.get('case')!r}, expected {case}")
            names = [(unit, row)] if row != "thin" else [
                (unit, "thin"), (f"c3-thinpa-{ion}", "thin_pa"), (f"c3-thinpv-{ion}", "thin_pv")]  # fmt: skip
            for nm, r in names:
                ent: dict[str, Any] = {"control": nm, "unit": unit, "row": r, "ion": ion,
                                       "topas_case": case, "valid": status[unit]["within_bounds"] is not False}  # fmt: skip
                if not ent["valid"]:
                    ent.update(failed=None, result=None)
                    out[nm] = ent
                    continue
                t, tols = topas[case], TOL[TOL_SET[ion]]
                if r == "td_full_n":
                    td, d = td_full_n(s, t), dist(s, t, tols)
                    res: dict[str, Any] = {"td_full_n_a": td["a"], "dist_pass": d["pass"]}
                    failed = (not td["a"]["pass"]) or (not d["pass"])
                elif r == "att":
                    res = att(s, t, int(s["n"]), int(t["n_total"]))
                    failed = not res["pass"]
                elif r == "build_z":
                    res = build_z(s, t, Z_P[ion], tols)
                    failed = not res["pass"]
                elif r == "dist":
                    res = dist(s, t, tols)
                    failed = not res["pass"]
                elif r == "lat_frag":
                    res = lat_frag(s, t)
                    failed = res["pass"] is not True
                else:
                    fn: Any = {"thin": thin, "thin_pa": thin_pa, "thin_pv": thin_pv}[r]
                    res = fn(s, t, Z_P[ion], tols)
                    failed = not res["pass"]
                ent.update(failed=bool(failed), result=res)
                out[nm] = ent
    return out


# ---- clarification 1 (c): the two-arm resolution on the scored estimators (D-12 addendum)
def _est(s: dict[str, Any] | None, name: str | None) -> dict[str, Any] | None:
    for e in ((s or {}).get("super_batches") or {}).get("estimators") or []:
        if name is not None and e.get("name") == name:
            return e  # type: ignore[no-any-return]
    return None


def _sign(x: float) -> int:
    return (x > 0) - (x < 0)


def estimator_key(comp: dict[str, Any]) -> str | None:
    if comp["row"] == "ATT":
        return "survival_primary_zp_at_0p9_r80"
    if comp["row"] == "BUILD-Z":
        return f"plane_fluence_z{comp['z']}_at_{str(comp['plane_frac']).replace('.', 'p')}_r80"
    return None


def c3_resolution(comp: dict[str, Any], s_b: dict[str, Any] | None,
                  s_k: dict[str, Any] | None) -> dict[str, Any]:  # fmt: skip
    """est / SE are READ from ``super_batches.estimators`` (``mean`` and ``se`` of the B = 10
    super-batches); the test is applied only to DISCRIMINATING components with a K arm."""
    key = estimator_key(comp)
    eb, ek = _est(s_b, key), _est(s_k, key)
    out: dict[str, Any] = {
        "estimator": key, "est_B": eb and eb.get("mean"), "est_K": ek and ek.get("mean"),
        "se_B": eb and eb.get("se"), "se_K": ek and ek.get("se"), "applicable": False,
        "resolved": False, "sign_ok": False, "text": RES_NOT_APPLICABLE}  # fmt: skip
    if comp.get("label") != "DISCRIMINATING":
        return out
    if key is None:
        raise GradeError(f"no scored estimator mapping for {comp['id']}")
    if s_k is None:
        out["text"] = "resolution not applicable (no K arm)"
        return out
    out["applicable"] = True
    out["text"] = RES_ATT_TEXT if comp["row"] == "ATT" else RES_BUILDZ_TEXT
    if comp["row"] == "ATT":
        expect = _sign(comp["S_K"] - comp["S_B"])
        if expect != -_sign(comp["predicted_sign"]):
            raise GradeError(f"{comp['id']}: predicate inconsistent (sign of S_K - S_B vs mu)")
    else:
        expect = _sign(comp["predicted_sign"])
    if (eb is None or ek is None or eb.get("n_valid") != 10 or ek.get("n_valid") != 10
            or any(v is None for v in (eb.get("mean"), ek.get("mean"), eb.get("se"), ek.get("se")))):  # fmt: skip
        out["text"] += "; unresolved (batches missing)"
        return out
    diff = ek["mean"] - eb["mean"]
    den = math.hypot(ek["se"], eb["se"])
    out["diff"], out["threshold_3se"], out["expected_sign"] = diff, 3.0 * den, expect
    out["sign_ok"] = _sign(diff) == expect and expect != 0
    out["resolved"] = bool(den > 0.0 and abs(diff) >= 3.0 * den and out["sign_ok"])
    return out


def contradiction_rule(comp: dict[str, Any]) -> str:
    """Which rule governs contradiction eligibility.  Every oxygen component is eligible (clarification
    1 (b)), whatever the predicates flag; helium has no K arm (item (2)); the carbon LAT-FRAG /
    TD-FULL-N rows have no a-priori
    predictor and are never K evidence for or against (item (6), A-15); all others follow item (9)."""
    if comp["proj"] == "O":
        return RULE_O
    if comp["proj"] == "He":  # no K arm (item (2)): no K evidence either way
        return RULE_NO_K
    if comp["proj"] == "C" and comp["row"] in ("LAT-FRAG", "TD-FULL-N"):
        return RULE_C_NOPRED
    return RULE_GENERAL


def classify(comp: dict[str, Any], b: str, k: str, ctl: str,
             resolution: dict[str, Any]) -> str:  # fmt: skip
    """Class of one component.  ``b`` / ``k``: "pass", "fail", "not_evaluable", "not_graded" or
    (K only) "none" (no K arm); ``ctl``: "fail" (required), "pass", "invalid"."""
    if ctl in ("pass", "invalid"):
        return NOT_PROVEN
    if "not_evaluable" in (b, k):
        return NOT_EVALUABLE
    if k == "none":
        return NON_DISC_NO_K
    if contradiction_rule(comp) == RULE_C_NOPRED:  # information only: graded, never for or against K
        return NON_DISC_NOPRED
    if "not_graded" in (b, k):
        return NON_DISC_NOT_GRADED
    if b == k:
        return NON_DISC
    if k == "fail":  # K FAIL, B PASS, control FAIL: no resolution test, every ion with a K arm
        return K_CONTRADICTED
    if comp["proj"] == "O":
        return NON_DISC_O
    if (comp["row"], comp["proj"], comp.get("z")) in _c3().A15_SWITCH_SUPPORT_EXCLUDED:
        return NON_DISC_A15
    if comp.get("label") != "DISCRIMINATING":
        return NON_DISC_PRE
    return K_SUPPORTED if resolution.get("resolved") else NON_DISC_UNRESOLVED


def _comp_verdict(comp: dict[str, Any], res: dict[str, Any] | None) -> tuple[str, Any]:
    """The pass/fail verdict of one predicate component in a row result (None = no arm)."""
    if res is None:
        return "none", None
    row = res[C3_PRED_ROW[comp["row"]]]
    if comp["row"] in ("BUILD-Z", "THIN", "THIN-PA", "THIN-PV"):
        z, f = comp["z"], comp.get("plane_frac")
        pts = [p for p in row["points"] if p["z"] == z and (comp["row"] != "BUILD-Z" or p["f"] == f)]
        if len(pts) != 1:
            raise GradeError(f"{comp['id']}: no unique graded point in the row result")
        return ("pass" if pts[0]["pass"] else "fail"), pts[0]
    if comp["row"] == "ATT":
        return ("pass" if row["pass"] else "fail"), row
    if row["pass"] is None:
        return "not_graded", row
    return ("pass" if row["pass"] else "fail"), row


def grade_components(preds: dict[str, Any], arms: dict[tuple[int, str], dict[str, Any] | None],
                     arm_sums: dict[tuple[int, str], dict[str, Any]], ctl: dict[str, dict[str, Any]],
                     bad_units: set[str]) -> list[dict[str, Any]]:  # fmt: skip
    """Every predicate component graded for B, K and the control of its row and ion."""
    disc = set(preds["summary"]["discriminating"])
    comps = preds["components"]
    if {c["id"] for c in comps if c.get("label") == "DISCRIMINATING"} != disc:
        raise GradeError("predicates.json: DISCRIMINATING labels differ from summary.discriminating")
    out: list[dict[str, Any]] = []
    for comp in comps:
        c, ion, r = comp["case"], comp["proj"], C3_PRED_ROW[comp["row"]]
        if C3_CASE_ION.get(c) != ion:
            raise GradeError(f"{comp['id']}: case {c} does not belong to {ion}")
        cname = {"att": "att", "build_z": "buildz", "dist": "dist", "lat_frag": "lat",
                 "td_full_n": "tdfulln"}.get(r)
        ce = ctl[f"c3-{cname}-{ion}" if cname else {"thin": f"c3-thin-{ion}", "thin_pa": f"c3-thinpa-{ion}",
                                                    "thin_pv": f"c3-thinpv-{ion}"}[r]]  # fmt: skip
        cv = "invalid" if not ce["valid"] else ("fail" if ce["failed"] else "pass")
        unit_b, unit_k = f"c3-case{c}-B", f"c3-case{c}-K"
        has_k = c in C3_K_CASES
        bres, kres = arms[(c, "B")], (arms[(c, "K")] if has_k else None)
        bv, bpt = ("not_evaluable", None) if unit_b in bad_units else _comp_verdict(comp, bres)
        kv, kpt = (("none", None) if not has_k else
                   ("not_evaluable", None) if unit_k in bad_units else _comp_verdict(comp, kres))  # fmt: skip
        resn = c3_resolution(comp, arm_sums.get((c, "B")), arm_sums.get((c, "K")) if has_k else None)
        klass = classify(comp, bv, kv, cv, resn)
        # A-13 clarification 1 (b): every O component is contradiction-eligible whatever the flag; item (6)
        # / A-15: the carbon no-predictor rows (LAT-FRAG-C, TD-FULL-N-C) never count for or against K
        rule = contradiction_rule(comp)
        # section B.5 ATT gate: combined relative SE > ATT_GATE_SE in an arm -> report-only
        att_gated = r == "att" and any(
            isinstance(p, dict) and p.get("gating") is False for p in (bpt, kpt)
        )
        if att_gated and klass not in (NOT_PROVEN, NOT_EVALUABLE):
            klass = "non-discriminating (ATT report-only: combined relative SE above the section B.5 gate)"
        a15 = (comp["row"], ion, comp.get("z")) in _c3().A15_SWITCH_SUPPORT_EXCLUDED
        out.append({
            "id": comp["id"], "row": comp["row"], "case": c, "ion": ion, "z": comp.get("z"),
            "plane_frac": comp.get("plane_frac"), "label": comp.get("label"),
            "predicted_sign": comp.get("predicted_sign"), "can_contradict_K": comp.get("can_contradict_K"),
            "B": bv, "K": None if kv == "none" else kv, "control": cv,
            "est_B": resn["est_B"], "est_K": resn["est_K"], "se_B": resn["se_B"], "se_K": resn["se_K"],
            "resolved": resn["resolved"], "sign_ok": resn["sign_ok"], "resolution": resn,
            "class": klass, "a15_excluded": a15, "contradiction_rule": rule,
            "report_only": att_gated,
            "counts_for_11ab": klass == K_SUPPORTED and not a15,
            "counts_for_11c": has_k and not att_gated and rule != RULE_C_NOPRED
            and klass not in (NOT_PROVEN, NOT_EVALUABLE),
            "blocks_default_switch": klass == K_CONTRADICTED and not att_gated,
            "point_B": bpt, "point_K": kpt,
        })  # fmt: skip
    return out


def c3_report(kind: str, rec: dict[str, Any], sentences: dict[str, str]) -> str:
    """The grade report text carried inside the record and printed (decision D-14)."""
    so = rec["seal_outcome"]
    lines = [f"V3-009 campaign 3 grade report ({kind}); not a clinical claim.",
             f"seal outcome: {so['result']} at U {so['head_arg']}, manifest sha256 "
             f"{so['manifest_sha256']}, builder log {so['log_dir']}; seal --verify log at U: "
             f"{C3_SEAL_VERIFY_LOG}.",
             f"labels: {', '.join(rec['labels'])}; reading: {rec['item10_reading']}.",
             f"seen-adjacent references: {dumps(rec['seen_adjacent']).strip()}",
             f"domain disclosure: {rec['domain_disclosure']}",
             f"H1 caveat (A-15 (4)(c)): {rec['h1_caveat']}",
             f"Limit (clarification 6 (c)): {sentences['clarification_6c']}",
             f"Addendum 3 (e): {sentences['addendum_3e']}",
             f"CONS-5: {rec['cons5']['verdict']}"]  # fmt: skip
    for cp in rec["components"]:
        lines.append(f"{cp['id']}: B={cp['B']} K={cp['K']} control={cp['control']} -> {cp['class']}")
    lines.append(f"(11) counts: {rec['counts_11']}")
    if rec["stop"]:
        lines.append(f"STOP: {rec['stop']['reason']}")
    return "\n".join(lines) + "\n"


def _publish_c3(out: Path, main_rec: dict[str, Any], thin_rec: dict[str, Any]) -> None:
    """Stage both campaign-3 records under one token (sha256 of the main bytes), sync the
    directory, then publish main before thin.  An interruption leaves what it wrote in place; the
    next run refuses."""
    main_data, thin_data = dumps(main_rec).encode("utf-8"), dumps(thin_rec).encode("utf-8")
    token = sha(main_data)
    s_main = stage_record(out / "main-c3.json", main_data, token)
    s_thin = stage_record(out / "thin-c3.json", thin_data, token)
    _fsync_dir(out)  # both staging entries are durable before either final name exists
    publish_staged(s_main, out / "main-c3.json", main_data)
    publish_staged(s_thin, out / "thin-c3.json", thin_data)


def _entry_kind(path: Path) -> str | None:
    """What kind of directory entry is at ``path`` (symbolic links are not followed); None if
    there is none."""
    if path.is_symlink():
        return "symbolic link" if path.exists() else "dangling symbolic link"
    if not os.path.lexists(path):
        return None
    return "directory" if path.is_dir() else "file"


def run_c3(results: Path = RESULTS, *, plan: Path | None = None, git: Any = None,
           seal_check: Any = None, log_root: Path | None = None,
           wt_root: Path | None = None) -> dict[str, Any]:  # fmt: skip
    """Grade campaign 3 once and write ``c3/main-c3.json`` (22-24, controls, CONS-5, components)
    and ``c3/thin-c3.json`` (25-27).  Every verdict is final (write-once).  A passing control is
    recorded as NOT PROVEN for its (row, ion) and sets the section F STOP flag; the exit stays 0.
    The repository results tree refuses outright, as do two local records and a record committed
    at HEAD or ever added in its history.  A single local record or any staged file (an
    interrupted or foreign publication) refuses too: it is left for a dated disposition and
    grading is not repeated."""
    if results.resolve() == RESULTS.resolve():
        raise GradeError(
            f"campaign 3 is graded and recorded ({C3_GRADING_RECORDED}); the repository results "
            "tree is write-once"
        )
    out = results / "c3"
    found = {p: k for n in ("main-c3.json", "thin-c3.json") if (k := _entry_kind(p := out / n))}
    done = list(found)
    if len(done) == 2:
        raise GradeError("c3 grading already recorded (write-once): "
                         f"{', '.join(f'{p} ({k})' for p, k in found.items())}")  # fmt: skip
    rec_mod = _records()
    g = git if git is not None else rec_mod.default_git(ROOT)
    if g.adders is None:
        raise GradeError("the git adders lookup is required for campaign-3 grading")
    for name in ("main-c3.json", "thin-c3.json"):
        rel = f"{rec_mod.C3_REL}/{name}"
        try:
            g.blob("HEAD", rel)
        except rec_mod.MissingPath:  # every other read failure propagates
            if not g.adders("HEAD", rel):
                continue
            where = "recorded in the history of HEAD"
        else:
            where = "committed at HEAD"
        raise GradeError(
            f"c3 grading already {where} (write-once): {rel}; nothing is read and nothing is graded"
        )
    staged = sorted(f.name for f in out.glob(".*.staged"))  # names only, nothing is read
    if done or staged:
        raise GradeError(
            "c3/ holds an interrupted or foreign publication state "
            f"({', '.join([f'{p.name} ({k})' for p, k in found.items()] + staged)}); it is left for a dated disposition; "
            "grading is not repeated"
        )
    plan_blob = g.blob("HEAD", rec_mod.PLAN_REL)  # every plan-derived text comes from the HEAD blob
    if plan is not None and plan.read_bytes() != plan_blob:
        raise GradeError("--plan is not byte-identical to the plan blob at HEAD")
    kw = {"log_root": log_root, "wt_root": wt_root} if seal_check is None else {}
    sv = (seal_check or verify_seal_c3_light)(results, plan=plan, git=g, **kw)
    man = sv["manifest"]
    c3mod = _c3()
    sentences = c3_plan_sentences(plan_blob.decode())
    sums = load_summaries_c3(results, man)
    topas = load_topas_c3(results, sv["index"])
    preds = loads((results / "c3" / "predicates.json").read_text())
    if man.get("item10_reading") != c3mod.ITEM10_READING or man.get("h1_caveat") != c3mod.H1_CAVEAT:
        raise GradeError("seal manifest item10_reading / h1_caveat differ from the frozen constants")
    status = {u: unit_status(s, u) for u, s in sums.items()}  # (i) CONS-5 for every unit
    bad = {u for u, v in status.items() if v["within_bounds"] is False}
    ctl = grade_controls_c3(sums, topas, status)  # (ii)
    arms: dict[tuple[int, str], dict[str, Any] | None] = {}
    arm_sums: dict[tuple[int, str], dict[str, Any]] = {}
    for c in (*C3_DEPTH_CASES, *C3_THIN_CASES):  # (iii)
        for a in (("B", "K") if c in C3_K_CASES else ("B",)):
            u = f"c3-case{c}-{a}"
            s = sums[u]
            if s.get("case") != c or s.get("arm") != a:
                raise GradeError(f"{u}: case/arm fields differ from the unit name")
            arm_sums[(c, a)] = s
            if u in bad:
                arms[(c, a)] = None
            else:
                fn = grade_depth_c3 if c in C3_DEPTH_CASES else grade_thin_c3
                arms[(c, a)] = fn(c, s, topas[c])
    comps = grade_components(preds, arms, arm_sums, ctl, bad)
    passing = sorted(f"{v['row']}/{v['ion']}" for v in ctl.values() if v["failed"] is False)
    lat_report = sorted(v["ion"] for v in ctl.values() if v["row"] == "lat_frag" and v["failed"] is False)
    for cp in comps:
        cp["report_only"] = cp["report_only"] or (cp["row"] == "LAT-FRAG" and cp["ion"] in lat_report)
    stop = ({"section_F_stop": True, "control_pass": passing, "step": C3_STOP_STEP,
             "reason": f"control(s) passed: {', '.join(passing)} ({C3_STOP_STEP})"} if passing else None)  # fmt: skip
    flags = {"control_pass": passing, "section_F_stop": bool(passing),
             "lat_frag_report_only_ions": lat_report}  # fmt: skip

    def part(kind: str, cases: tuple[int, ...], unit_filter: Any,
             extra: dict[str, Any] | None = None) -> dict[str, Any]:  # fmt: skip
        cs = [cp for cp in comps if cp["case"] in cases]
        units = {u: s for u, s in sums.items() if unit_filter(u)}
        rec: dict[str, Any] = {
            "schema": SCHEMA_C3, "campaign": 3, "kind": kind, "seal_outcome": sv["seal_outcome"],
            "seal_verify_log_at_U": C3_SEAL_VERIFY_LOG, "seal": sv["seal_note"], "U": sv["U"],
            "manifest_sha256": sv["manifest_sha256"], "labels": man["labels"],
            "seen_adjacent": man["seen_adjacent"], "item10_reading": c3mod.ITEM10_READING,
            "domain_disclosure": preds.get("domain_disclosure"), "h1_caveat": c3mod.H1_CAVEAT,
            "a15_switch_support_excluded": [list(x) for x in c3mod.A15_SWITCH_SUPPORT_EXCLUDED],
            "plan_sentences": sentences, "stop_flags": flags, "stop": stop,
            "cons5": cons5(units),
            "cases": {str(c): {a: arms[(c, a)] for a in ("B", "K") if (c, a) in arms} for c in cases},
            "controls": {k: v for k, v in sorted(ctl.items()) if v["topas_case"] in cases},
            "components": cs,
            "counts_11": {"a_b_supported": sum(cp["counts_for_11ab"] for cp in cs),
                          "c_examined": sum(cp["counts_for_11c"] for cp in cs),
                          "c_blocking": sum(cp["blocks_default_switch"] for cp in cs)},  # fmt: skip
            "not_a_clinical_claim": True}  # fmt: skip
        rec["report"] = c3_report(kind, rec, sentences)
        return with_digest({**rec, **(extra or {})})

    thin_set = {f"c3-case{c}-{a}" for c in C3_THIN_CASES for a in ("B", "K")}
    thin_set |= {f"c3-thin-{i}" for i in C3_ION_CASES}
    thin_rec = part("thin-c3", C3_THIN_CASES, lambda u: u in thin_set)
    # main commits to the exact thin bytes; CONS-5 of all 28 units
    main_rec = part("main-c3", C3_DEPTH_CASES, lambda u: True,
                    extra={"thin_sha256": sha(dumps(thin_rec).encode("utf-8"))})  # fmt: skip
    _publish_c3(out, main_rec, thin_rec)
    return {"main": main_rec, "thin": thin_rec}


# ---- amendment A-16 (as corrected): post-hoc, non-binding evaluation of the three TD-FULL-N
# nuclear-off controls; the original records are read, never written
SCHEMA_C3_POSTHOC = "ionmc-v3009-grading-c3-controls-posthoc-1"
C3_POSTHOC_KIND = "controls-posthoc-c3"
C3_POSTHOC_RECORD = "controls-posthoc-c3.json"
C3_POSTHOC_ATTEMPT = "controls-posthoc-c3.attempt.json"
C3_GRADING_SHA = "f3e3341f"
C3_UNIT_STATUS_SHA = "08c5697b"  # unit_status as corrected by FX20
C3_ORIGINAL_SHA256 = {
    "main-c3.json": "dd635d36703345d37cd27803e9f3d22edf6cad4a2c1686c4146c3d2a6ca31fc3",
    "thin-c3.json": "8f0329150682665313bd33b6b463f6d67be1f487394b2da8d183352aad03f79e",
}
C3_A16_HEADING = "**[2026-12-31, A-16 (orchestrator;"
C3_SCRIPTS_REL = "validation/scripts/nuclear"
C3_POSTHOC_SCRIPTS = ("v3009_grade.py", "v3009_observables.py", "v3009_topas_records.py",
                      "v3009_c3.py")  # fmt: skip
C3_CONTROL_TEST_NAMES = (
    "TOL_SET", "TOL", "R80_REL", "C3_ION_CASES", "C3_CONTROL_ROW", "C3_NUCLEAR_OFF_UNITS",
    "loads", "rel", "_pt", "td_full_n", "dist", "load_summaries_c3", "load_topas_c3",
    "verify_seal_c3_light", "verify_topas_c3_outputs")  # fmt: skip
C3_DIGESTS = {
    "control_test": "e586c16f9626a1b67fc39eaa996bad93bf388880439113eb335c7607d773faf9",
    "observables_file": "d64999c333d62c477464ae3339c06cc5f0f0d61854fde1d34a3db7b9ff8dbb20",
    "unit_status_segment": "8ced28fcfdf552839bd46d6b7b091bebac9b9549b36d6e37e3c97c8e1c65c4f4",
    "grade_controls_c3_at_grading":
        "e137c4a30c7b823fe2109150152da0728cd623e55d4f88bb084a9c1ef8c15071",
    "grade_controls_c3_evaluation":
        "fccd254182449b6e398284b3b1e2a861d6a98e4e6f4fe56987d82a6af2e69a7d",
}  # fmt: skip
C3_ROWS_SUBSTITUTIONS = (
    ("status: dict[str, dict[str, Any]]) -> dict[str, dict[str, Any]]:  # fmt: skip",
     "status: dict[str, dict[str, Any]],\n" + " " * 22
     + "rows: dict[str, str] = C3_CONTROL_ROW) -> dict[str, dict[str, Any]]:  # fmt: skip"),
    ("for prefix, row in C3_CONTROL_ROW.items():", "for prefix, row in rows.items():"),
)  # fmt: skip
C3_POSTHOC_STATEMENT = (
    "Post-hoc and non-binding (amendment A-16): no class, control state, verdict or count of "
    "main-c3 / thin-c3 changes; a conditional reading is quoted only together with the recorded "
    "disposition and the word post-hoc and is never counted as a row PASS. Not a clinical claim.")  # fmt: skip
C3_POSTHOC_DISCLOSURES = (
    "Post-hoc: defined after every campaign-3 verdict was seen, including the TOPAS R80, "
    "R20 - R80 and depth-dose tail values printed in main-c3 for cases 22-24; the three "
    "summaries have been in the repository since 8e52a05c (2026-12-24). Not blind evidence.",
    "Test, constants, inputs, readings and consequences were fixed in A-16, by reference to code "
    "frozen before grading, before any comparison was run.",
    "Cause: the grader DEFECT of clarification 15 (a) (exemption keyed to control 'none' while "
    "the sealed units carry 'nuclear-off'), not a property of any simulation, summary, seal or "
    "TOPAS record.",
    "The campaign-2 controls of this row at C 400 and O 400 failed as required; He has no "
    "earlier control.",
    "TD-FULL-N was never evidence in support of K. The item (11) result 'no switch' stands, the "
    "default table stays d882c587 and K stays unadopted. TOPAS agreement is not data validation "
    "(item (10)). This evaluation changes no verdict.",
)


def _top_segment(source: str, name: str) -> str:
    """Source segment of the one module-level statement of ``source`` that defines ``name``."""
    found = []
    for node in ast.parse(source).body:
        if isinstance(node, ast.FunctionDef):
            names = [node.name]
        elif isinstance(node, (ast.Assign, ast.AnnAssign)):
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            names = [n.id for t in targets for n in ast.walk(t) if isinstance(n, ast.Name)]
        else:
            continue
        if name in names:
            found.append(ast.get_source_segment(source, node))
    if len(found) != 1 or found[0] is None:
        raise GradeError(f"expected exactly one module-level definition of {name}")
    return found[0]


def c3_control_test_digest(source: str) -> str:
    return sha("\n".join(_top_segment(source, n) for n in C3_CONTROL_TEST_NAMES).encode("utf-8"))


def c3_posthoc_digests(git: Any) -> dict[str, str]:
    """A-16 (2)(c)-(d): recomputed from the running files and from the git blobs; all must agree
    with the frozen values."""

    def run(name: str) -> bytes:
        return (HERE / name).read_bytes()

    def blob(rev: str, name: str) -> bytes:
        return bytes(git.blob(rev, f"{C3_SCRIPTS_REL}/{name}"))

    def need(what: str, got: str, key: str) -> None:
        if got != C3_DIGESTS[key]:
            raise GradeError(f"A-16 (2): digest of {what} differs from the frozen value")

    now = run("v3009_grade.py").decode("utf-8")
    old = blob(C3_GRADING_SHA, "v3009_grade.py").decode("utf-8")
    fx20 = blob(C3_UNIT_STATUS_SHA, "v3009_grade.py").decode("utf-8")
    for what, src in (("the running control test", now), ("the control test at f3e3341f", old)):
        need(what, c3_control_test_digest(src), "control_test")
    need("the running v3009_observables.py", sha(run("v3009_observables.py")), "observables_file")
    need("v3009_observables.py at f3e3341f",
         sha(blob(C3_GRADING_SHA, "v3009_observables.py")), "observables_file")  # fmt: skip
    for what, src in (("the running unit_status", now), ("unit_status at 08c5697b", fx20)):
        need(what, sha(_top_segment(src, "unit_status").encode()), "unit_status_segment")
    seg = _top_segment(old, "grade_controls_c3")
    need("grade_controls_c3 at f3e3341f", sha(seg.encode()), "grade_controls_c3_at_grading")
    for a, b in C3_ROWS_SUBSTITUTIONS:
        if seg.count(a) != 1:
            raise GradeError("A-16 (2)(d): a substitution string does not occur exactly once")
        seg = seg.replace(a, b)
    if seg != _top_segment(now, "grade_controls_c3"):
        raise GradeError("A-16 (2)(d): the running grade_controls_c3 differs from the substituted one")
    need("the running grade_controls_c3", sha(seg.encode()), "grade_controls_c3_evaluation")
    for name in ("v3009_topas_records.py", "v3009_c3.py"):
        if run(name) != blob(C3_GRADING_SHA, name):
            raise GradeError(f"A-16 (2)(c): {name} differs from its f3e3341f blob")
    return dict(C3_DIGESTS)


def _originals_c3(out: Path, git: Any, rel_dir: str) -> dict[str, bytes]:
    """The two original records, in the tree and at HEAD, with the pinned sha256."""
    data: dict[str, bytes] = {}
    for name, want in C3_ORIGINAL_SHA256.items():
        data[name] = (out / name).read_bytes()
        if sha(data[name]) != want or sha(git.blob("HEAD", f"{rel_dir}/{name}")) != want:
            raise GradeError(f"{name}: sha256 in the tree or at HEAD differs from the pinned value")
    return data


def _recorded_state_c3(main_rec: dict[str, Any]) -> dict[str, dict[str, Any]]:
    """main-c3 must hold the recorded defect state of the three controls and TD-FULL-N rows."""
    out: dict[str, dict[str, Any]] = {}
    for ion in C3_ION_CASES:
        ctl = (main_rec.get("controls") or {}).get(f"c3-tdfulln-{ion}") or {}
        if not (ctl.get("valid") is False and ctl.get("failed", 0) is None
                and ctl.get("result", 0) is None):  # fmt: skip
            raise GradeError(f"main-c3 control c3-tdfulln-{ion} is not in the recorded state")
        rows = [c for c in main_rec.get("components") or []
                if c.get("row") == "TD-FULL-N" and c.get("ion") == ion]  # fmt: skip
        if (len(rows) != 1 or rows[0].get("class") != NOT_PROVEN or rows[0].get("control") != "invalid"
                or rows[0].get("B") not in ("pass", "fail")
                or rows[0].get("K") not in (("pass", "fail") if ion != "He" else (None,))):  # fmt: skip
            raise GradeError(f"main-c3 row TD-FULL-N-{ion} is not in the recorded state")
        out[ion] = {k: rows[0][k] for k in ("id", "class", "control", "B", "K")}
    return out


def _need_numbers(v: Any, what: str, n: int | None = None) -> None:
    """``v`` is a finite number (``n`` None), a list of ``n`` finite numbers, or (``n`` 0) a
    non-empty list of finite numbers; no value is printed."""
    vals = [v] if n is None else v
    if (not isinstance(vals, list) or not vals or (n and len(vals) != n)
            or any(isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x)
                   for x in vals)):  # fmt: skip
        raise GradeError(f"{what} is absent, not finite or of an unexpected length")


def _check_fields_c3(unit: str, s: dict[str, Any], case: int, t: dict[str, Any]) -> None:
    """Every field read by ``td_full_n`` and ``dist``."""
    if s.get("case") != case:
        raise GradeError(f"{unit}: control case {s.get('case')!r}, expected {case}")
    point, se = t.get("point") or {}, t.get("se_part_to_part") or {}
    for k in ("r80_mm", "r20_minus_r80_mm", "r80_batch_se_mm"):
        _need_numbers(s.get(k), f"{unit}: {k}")
    _need_numbers(s.get("idd_mev_per_primary_1mm"), f"{unit}: idd_mev_per_primary_1mm", 0)
    k = "tail_fractions_r80_plus_1_to_10cm"
    _need_numbers(s.get(k), f"{unit}: {k}", 10)
    for k in ("r80_t_mm", "r20_minus_r80_mm", "idd_peak_fraction"):
        _need_numbers(point.get(k), f"case-{case}: point.{k}")
    _need_numbers(point.get("tail_fractions"), f"case-{case}: point.tail_fractions", 10)
    _need_numbers(se.get("r80_t_mm"), f"case-{case}: se_part_to_part.r80_t_mm")


def _prepare_c3_posthoc(results: Path, *, plan: Path | None, git: Any, log_root: Path | None,
                        wt_root: Path | None) -> dict[str, Any]:  # fmt: skip
    """A-16 (7)(b)-(h): every check and all comparison-independent content; writes nothing."""
    out = results / "c3"
    for name in (C3_POSTHOC_RECORD, C3_POSTHOC_ATTEMPT):  # (b)
        if kind := _entry_kind(out / name):
            raise GradeError(f"{name} already exists ({kind}); the evaluation is run once")
    staged = sorted(f.name for f in out.glob(".*.staged"))
    if staged:
        raise GradeError(f"c3/ holds staged files ({', '.join(staged)}); left for a dated disposition")
    rec_mod = _records()
    g = git if git is not None else rec_mod.default_git(ROOT)
    if g.adders is None:
        raise GradeError("the git adders lookup is required for the post-hoc evaluation")
    for name in (C3_POSTHOC_RECORD, C3_POSTHOC_ATTEMPT):  # (c)
        rel = f"{rec_mod.C3_REL}/{name}"
        try:
            g.blob("HEAD", rel)
        except rec_mod.MissingPath:
            if not g.adders("HEAD", rel):
                continue
            raise GradeError(f"{rel} is recorded in the history of HEAD; run once") from None
        raise GradeError(f"{rel} is committed at HEAD; the evaluation is run once")
    plan_blob = g.blob("HEAD", rec_mod.PLAN_REL)  # (d)
    if plan is not None and plan.read_bytes() != plan_blob:
        raise GradeError("--plan is not byte-identical to the plan blob at HEAD")
    heads = [ln for ln in plan_blob.decode().split("\n") if ln.startswith(C3_A16_HEADING)]
    if len(heads) != 1:
        raise GradeError("the plan at HEAD does not hold exactly one A-16 line")
    originals = _originals_c3(out, g, rec_mod.C3_REL)  # (e)
    main_rec = loads(originals["main-c3.json"].decode())
    recorded = _recorded_state_c3(main_rec)
    for name in C3_POSTHOC_SCRIPTS:  # (f)
        if (HERE / name).read_bytes() != g.blob("HEAD", f"{C3_SCRIPTS_REL}/{name}"):
            raise GradeError(f"{name} in the tree differs from its HEAD blob")
    digests = c3_posthoc_digests(g)
    sv = verify_seal_c3_light(results, plan=plan, git=g, log_root=log_root, wt_root=wt_root)  # (g)
    man = sv["manifest"]
    sums = load_summaries_c3(results, man)
    top = results / "topas-c3"
    files = verify_topas_c3_outputs(top, sv["index"], sv["U"], rec_mod, git=g,
                                    seal_review_head=sv["seal_note"]["seal_review_head"])  # fmt: skip
    # the builder outcome is that of the hash-verified main-c3 bytes, not of the tree file
    bound = main_rec["seal_outcome"]["outputs_sha256"]
    if set(files) != set(bound):
        raise GradeError("topas-c3 outputs differ from main-c3 seal_outcome.outputs_sha256")
    for name, raw in sorted(files.items()):
        if sha(raw) != bound[name]:
            raise GradeError(f"topas-c3/{name}: sha256 differs from main-c3 seal_outcome.outputs_sha256")
    summ = loads(files["summary.json"].decode())
    if summ.get("schema") != "ionmc-v3009-topas-summary-c3-1":
        raise GradeError("topas-c3/summary.json has an unexpected schema")
    topas: dict[int, dict[str, Any]] = {}
    status: dict[str, dict[str, Any]] = {}
    inputs: dict[str, str] = {}
    exempt: dict[str, Any] = {"has_counters": False, "within_bounds": None, "violations": [],
                              "nuclear_off": True}  # fmt: skip
    for ion, (c, _tc) in C3_ION_CASES.items():  # (h)
        unit, name = f"c3-tdfulln-{ion}", f"case-{c}.json"
        t = loads(files[name].decode())
        if (t.get("campaign") != 3 or t.get("case") != c or t.get("seal") != sv["index"].get("seal")
                or t.get("schema") != "ionmc-v3009-topas-case-1"):  # fmt: skip
            raise GradeError(f"topas-c3/{name} is not bound to campaign 3 / the seal note")
        if (summ.get("cases") or {}).get(str(c), {}).get("point") != t.get("point"):
            raise GradeError(f"topas-c3/{name} point differs from topas-c3/summary.json")
        topas[c] = t
        status[unit] = unit_status(sums[unit], unit)
        if status[unit] != exempt:
            raise GradeError(f"{unit}: unit_status is not that of a valid nuclear-off unit")
        _check_fields_c3(unit, sums[unit], c, t)
        inputs[f"c3/summary-{unit}.json"] = man["units"][unit]["summary_sha256"]
        inputs[f"topas-c3/{name}"] = sha(files[name])
    c3mod = _c3()
    if man.get("item10_reading") != c3mod.ITEM10_READING or man.get("h1_caveat") != c3mod.H1_CAVEAT:
        raise GradeError("seal manifest item10_reading / h1_caveat differ from the frozen constants")
    head = g.rev_parse("HEAD")
    body: dict[str, Any] = {
        "schema": SCHEMA_C3_POSTHOC, "kind": C3_POSTHOC_KIND, "campaign": 3,
        "statement": C3_POSTHOC_STATEMENT, "amendment": "A-16 with its first dated correction",
        "original_records": {n: {"path": f"{rec_mod.C3_REL}/{n}", "sha256": h}
                             for n, h in C3_ORIGINAL_SHA256.items()},
        "original_commit": C3_GRADING_RECORDED, "grading_sha": C3_GRADING_SHA,
        "evaluation_sha": head, "digests": digests,
        "seal_verification": {
            "U": sv["U"], "manifest_sha256": sv["manifest_sha256"], "seal_note_3": sv["seal_note"],
            "builder_outcome": main_rec["seal_outcome"],
            "seal_verify_log_at_U": C3_SEAL_VERIFY_LOG},
        "inputs_sha256": inputs, "unit_status": status,
        "recorded_cons5_verdict": (main_rec.get("cons5") or {}).get("verdict"),
        "disclosures": list(C3_POSTHOC_DISCLOSURES), "labels": man["labels"],
        "seen_adjacent": man["seen_adjacent"], "item10_reading": man["item10_reading"],
        "h1_caveat": man["h1_caveat"], "not_a_clinical_claim": True}  # fmt: skip
    return {"git": g, "rel": rec_mod.C3_REL, "out": out, "sums": sums, "topas": topas,
            "status": status, "recorded": recorded, "body": body}  # fmt: skip


def _create_attempt_c3(out: Path, body: dict[str, Any]) -> None:
    """The exclusive, durable attempt record (single-comparison boundary); it is never deleted."""
    data = dumps({
        "kind": "controls-posthoc-c3-attempt", "evaluation_sha": body["evaluation_sha"],
        "started_utc": datetime.datetime.now(datetime.UTC).isoformat(), "pid": os.getpid(),
        "digests": body["digests"], "inputs_sha256": body["inputs_sha256"],
        "not_a_clinical_claim": True}).encode("utf-8")  # fmt: skip
    try:
        fd = os.open(out / C3_POSTHOC_ATTEMPT, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o666)
    except FileExistsError:
        raise GradeError(f"{C3_POSTHOC_ATTEMPT} exists (a competing or earlier attempt); "
                         "nothing is compared") from None  # fmt: skip
    with os.fdopen(fd, "wb") as fh:
        fh.write(data)
        fh.flush()
        os.fsync(fh.fileno())
    _fsync_dir(out)


def run_c3_controls_posthoc(results: Path = RESULTS, *, plan: Path | None = None, git: Any = None,
                            log_root: Path | None = None,
                            wt_root: Path | None = None) -> dict[str, Any]:  # fmt: skip
    """Amendment A-16: evaluate the three campaign-3 TD-FULL-N nuclear-off controls once and write
    ``c3/controls-posthoc-c3.json`` (post-hoc, non-binding).  Every refusal is a GradeError; up to
    the attempt record nothing is written."""
    try:
        p = _prepare_c3_posthoc(results, plan=plan, git=git, log_root=log_root, wt_root=wt_root)
    except GradeError:
        raise
    except Exception as exc:  # any failed read or check before the comparison is a refusal
        raise GradeError(f"post-hoc evaluation refused: {type(exc).__name__}: {exc}") from exc
    out, body, recorded = p["out"], p["body"], p["recorded"]
    _create_attempt_c3(out, body)
    print("comparison starts", flush=True)  # (i): from here on there is no second run
    rows = {k: v for k, v in C3_CONTROL_ROW.items() if k == "tdfulln"}
    ctl = grade_controls_c3(p["sums"], p["topas"], p["status"], rows=rows)
    readings: dict[str, Any] = {}
    for ion, state in recorded.items():
        failed = ctl[f"c3-tdfulln-{ion}"]["failed"]
        arms = ", ".join(f"{a} {state[a].upper()}" for a in ("B", "K") if state[a])
        if failed:
            text = f"had the control been valid at grading: {arms}"
        else:
            text = f"{NOT_PROVEN}, on a computed comparison; recorded arm verdicts: {arms}"
        readings[f"TD-FULL-N-{ion}"] = {
            "recorded_state": state, "control_fails_as_required": failed,
            "conditional_reading": f"post-hoc, non-binding: {text} (recorded disposition: NOT "
                                   f"PROVEN, control invalid, CONS-5 {body['recorded_cons5_verdict']})"}  # fmt: skip
    passing = sorted(u for u, v in ctl.items() if v["failed"] is False)
    if passing:
        verdict = (f"STOP: section F STOP of item (15): control(s) passed: {', '.join(passing)}; "
                   "A-17 is not written, PR #97 stays unmerged, an operator request is raised")  # fmt: skip
    else:
        verdict = ("NO STOP: all three nuclear-off controls fail as required (post-hoc, "
                   "non-binding); section F stays unmet")  # fmt: skip
    record = with_digest({**body, "controls": ctl, "rows": readings,
                          "stop": {"section_F_stop": bool(passing), "control_pass": passing,
                                   "determination": verdict}})  # fmt: skip
    data = dumps(record).encode("utf-8")
    _originals_c3(out, p["git"], p["rel"])  # (j)
    path = out / C3_POSTHOC_RECORD
    staged = stage_record(path, data, sha(data))
    _fsync_dir(out)
    publish_staged(staged, path, data)
    _originals_c3(out, p["git"], p["rel"])
    print(verdict, flush=True)
    return record


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=("cons5", "thin-he", "main", "heldout", "blind", "report", "c3",
                                    "c3-controls-posthoc"))  # fmt: skip
    ap.add_argument("--results", type=Path, default=RESULTS)
    ap.add_argument("--out", type=Path, default=GRADING)
    ap.add_argument("--campaign", type=int, choices=(1, 2), default=None, help="default 1")
    ap.add_argument("--plan", type=Path, default=PLAN, help="plan with the campaign-2 seal note")
    ap.add_argument("--cache", type=Path, default=C2_REGEN["cache"],
                    help="reference-run cache holding the signed campaign-2 TOPAS runs")  # fmt: skip
    a = ap.parse_args(argv)
    campaign_given, a.campaign = a.campaign is not None, a.campaign or 1
    try:
        if a.cmd == "c3-controls-posthoc":
            if campaign_given:
                raise GradeError("the post-hoc control evaluation has no campaign flag")
            if a.results.resolve() != RESULTS.resolve() or a.plan != PLAN:
                raise GradeError("the post-hoc control evaluation reads only the repository tree")
            run_c3_controls_posthoc(a.results)
            return 0
        c2 = a.campaign == 2 and a.cmd != "report"
        if a.cmd == "c3":
            if a.campaign != 1:
                raise GradeError("c3 grading has no campaign flag")
            res = run_c3(a.results, plan=a.plan if a.plan != PLAN else None)
            print(res["main"]["report"], end="")
            print(res["thin"]["report"], end="")
            stop = res["main"]["stop"]
            if stop:
                print(f"STOP: {stop['reason']}")
            return 0
        if a.cmd == "blind" and a.campaign != 2:
            raise GradeError("blind grading exists only for --campaign 2")
        if a.cmd == "thin-he" and a.campaign == 2:
            raise GradeError("thin-he is a campaign-1 command")
        note = parse_note2(a.plan.read_text()) if c2 else None
        C2_REGEN["cache"] = a.cache
        if a.cmd == "cons5":
            run_cons5(a.results, a.out, a.campaign, note)
        elif a.cmd == "thin-he":
            run_thin_he(a.results, a.out)
        elif a.cmd == "main":
            run_main(a.results, a.out, a.campaign, note)
        elif a.cmd == "heldout":
            run_heldout(a.results, a.out, a.campaign, note)
        elif a.cmd == "blind":
            run_blind(a.results, a.out, note)
        else:
            write_text = report(a.out)
            (a.out / "report.md").write_text(write_text)
    except (GradeError, KeyError, OSError, ValueError) as exc:
        print(f"refused: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
