# ruff: noqa: E501
"""A-10 (5): the pure target-derivation rule ``propose`` of the performance calibration-1.

``propose(records)`` turns ``ionmc-perf-calib-1`` records into a PROPOSAL of numeric targets (never a
release plan, never a verdict). Only measured values feed a target: no projection, no extrapolation.
The module imports nothing from ``ionmc``, numpy or ``validation/`` at import time; ``anchor_reasons`` loads
``perf_calibration`` by path for its pinned binding verifier (no ionmc / numpy either).

CLI: ``propose --records DIR --out proposed-targets.json --markdown performance-targets-proposal-v1.md``. The CLI
anchors the records first (A-10 clarification 2 (4), ``anchor_reasons``): the ``summary.json`` of ``perf_calibration
summarize`` is required, each bound record is re-verified by ``perf_calibration.verify_bound``, and every
declared input digest is checked against the artifact bytes (``git show <code_sha>:<path>``, or the tracked J0
record). ``render_markdown`` refuses an unanchored proposal.

Not a clinical claim.
"""

from __future__ import annotations

import argparse
import dataclasses
import hashlib
import importlib.util
import json
import re
import statistics
import subprocess
import sys
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

REPO = Path(__file__).resolve().parents[2]
HOST_RECORDS_REL = ".ionmc-cache/host-run-records"
RESULTS_REL = "benchmarks/results/perf-calibration-1"
SUMMARY_SCHEMA = "ionmc-perf-calib-summary-1"
# clarification 2 (1): successive job commits may differ only by evidence commits touching these paths
EVIDENCE_PATHS = (RESULTS_REL + "/", "validation/plans/v3-009-acceptance.md")
SCHEMA = "ionmc-perf-proposal-1"
RECORD_SCHEMA = "ionmc-perf-calib-1"
FAILED_RECORD_SCHEMA = "ionmc-perf-calib-failed-1"  # a bound FAILED attempt (perf_calibration.bind_failed)
STATUS = "PROPOSED — unratified; not a release plan"
FOOTER = "Not a clinical claim."
CF_FLOOR_HIST_S = 20.0  # campaign-3 need (PERF justification); never lowered
CAP_HOST_PEAK_MIB = 16384.0
NOISY_CV = 0.10
GPU_REASON = "no target proposed: no runnable GPU path for this workload (GPU nuclear deferred, operator disposition B)"
GPU_EVIDENCE = "validation/results/results-format/v3-007/hr/perf-r9k*.json (V3-007 PERF-1/PERF-2, warp-cuda, EM-only)"
INCOMPLETE_REASON = "3 workloads x 8 metrics not all measurable (GPU nuclear deferred; proton nuclear on Warp pending V3-005B)"
LABEL_CFD = "dose-only subset; not the performance.json carbon-fragments scorer set"
LABEL_INF = "EM-only; influence output only"
LABEL_INF_PY = "J = 1 full physics; influence output only"
LABEL_P3_WARP = "EM-only; proton nuclear on Warp pending V3-005B"
METRICS = (
    "histories_per_second",
    "wall_seconds",
    "cold_start_seconds",
    "compilation_seconds",
    "host_seconds",
    "host_peak_mib",
    "gpu_kernel_seconds",
    "gpu_peak_mib",
)
DIRECTION = {m: ("min" if m == "histories_per_second" else "max") for m in METRICS}

# (workload, backend, label, jobs, candidate point indices, cf_warp_floor, pick largest N)
CELLS: tuple[dict[str, Any], ...] = (
    {"workload": "CF-DL", "backend": "warp-cpu", "label": "N_max cell", "cands": (("J2", 2),), "cf_warp": True},
    {"workload": "CF-D", "backend": "warp-cpu", "label": LABEL_CFD, "cands": (("J6", 0), ("J6", 1), ("J6", 2), ("J9", 0)), "cf_warp": True},
    {"workload": "CF-DL", "backend": "python", "label": "N = 1000", "cands": (("J3", 0),), "cf_warp": False},
    {"workload": "P3", "backend": "warp-cpu", "label": LABEL_P3_WARP, "cands": (("J4", 0), ("J4", 1), ("J4", 2)), "cf_warp": False},
    {"workload": "P3", "backend": "python", "label": "full physics, N = 1e4", "cands": (("J5", 1),), "cf_warp": False},
    {"workload": "INF", "backend": "warp-cpu", "label": LABEL_INF, "cands": (("J7", 2),), "cf_warp": False, "gpu_cited": True},
    {"workload": "INF", "backend": "python", "label": LABEL_INF_PY, "cands": (("J8", 0),), "cf_warp": False},
)


# -- rounding (decimal; 2 significant figures) -----------------------------------------------------
def _round2(x: float, mode: str) -> float:
    if not x > 0:
        raise ValueError(f"2-significant-figure rounding needs x > 0, got {x}")
    d = Decimal(repr(float(x)))
    q = Decimal(1).scaleb(d.adjusted() - 1)
    return float((d / q).to_integral_value(rounding=mode) * q)


def floor2(x: float) -> float:
    """Floor to 2 significant figures (``Decimal``): 17.6 -> 17, 0.959 -> 0.95."""
    return _round2(x, ROUND_FLOOR)


def ceil2(x: float) -> float:
    """Ceil to 2 significant figures (``Decimal``): 130.0 -> 130 (not 140), 91.5 -> 92."""
    return _round2(x, ROUND_CEILING)


def _scaled(factor: str, x: float) -> float:
    return float(Decimal(factor) * Decimal(repr(float(x))))


def cv_of(values: list[float]) -> float | None:
    if len(values) < 2 or statistics.mean(values) == 0:
        return None
    return statistics.stdev(values) / statistics.mean(values)


# -- one metric --------------------------------------------------------------------------------------
def _null_entry(metric: str, reason: str) -> dict[str, Any]:
    return {"direction": DIRECTION[metric], "value": None, "rule_value": None, "rule": None, "flags": [],
            "cv": None, "n_values": 0, "reason": reason}  # fmt: skip


def _target(metric: str, values: list[float], *, cf_warp: bool = False, n: int | None = None,
            rel_se: float | None = None) -> dict[str, Any]:  # fmt: skip
    """The A-10 (5) rule for one metric from its measured values."""
    if not values:
        return _null_entry(metric, "no target proposed: no measured value")
    k = len(values)
    flags: list[str] = []
    if DIRECTION[metric] == "min":
        factor, base = ("0.80", min(values)) if k >= 3 else ("0.70", min(values))
        if base <= 0:
            return _null_entry(metric, "no target proposed: measured value is not positive")
        rule_value = floor2(_scaled(factor, base))
        value = rule_value
        rule = f"floor2({factor} x {'min over ' + str(k) + ' timed repeats' if k >= 3 else 'value of a single-run cell'})"
        if cf_warp:
            if rule_value < CF_FLOOR_HIST_S:
                flags.append("below campaign-3 need")
            value = max(rule_value, CF_FLOOR_HIST_S)
            rule += f"; max(rule, {CF_FLOOR_HIST_S:g})"
    else:
        factor, base = ("1.25", max(values)) if k >= 3 else ("1.5", max(values))
        if base <= 0:
            return _null_entry(metric, "no target proposed: measured value is zero")
        rule_value = ceil2(_scaled(factor, base))
        value = rule_value
        rule = f"ceil2({factor} x {'max over ' + str(k) + ' repeats' if k >= 3 else 'value of a single-run cell'})"
        if metric == "host_peak_mib" and rule_value > CAP_HOST_PEAK_MIB:
            value = CAP_HOST_PEAK_MIB
            flags.append("cap binding")
    cv = cv_of(values)
    if cv is not None and cv > NOISY_CV:
        flags.append("noisy")
    out: dict[str, Any] = {"direction": DIRECTION[metric], "value": value, "rule_value": rule_value, "rule": rule,
                           "flags": flags, "cv": cv, "n_values": k, "n": n}  # fmt: skip
    if metric == "histories_per_second":
        out["max_voxel_rel_se"] = rel_se
    return out


# -- selecting the defining cell ----------------------------------------------------------------------
def _runs_ok(pt: dict[str, Any], kinds: tuple[str, ...]) -> list[dict[str, Any]]:
    return [r for r in pt.get("runs") or [] if r.get("kind") in kinds and r.get("exit_code", 0) == 0 and r.get("wall_seconds") is not None]


def _index(records: list[dict[str, Any]]) -> dict[tuple[str, int], list[tuple[dict[str, Any], dict[str, Any]]]]:
    idx: dict[tuple[str, int], list[tuple[dict[str, Any], dict[str, Any]]]] = {}
    for rec in sorted(records, key=lambda r: (str(r.get("job")), int(r.get("attempt", 1)))):
        for pt in rec.get("points", []):
            idx.setdefault((str(rec["job"]), int(pt["p"])), []).append((rec, pt))
    return idx


def _pick(cands: list[tuple[dict[str, Any], dict[str, Any]]]) -> tuple[dict[str, Any], dict[str, Any]]:
    rec_ok = [c for c in cands if c[1].get("status") == "RECORDED"]
    return rec_ok[0] if rec_ok else cands[-1]


def _refusal_reason(pt: dict[str, Any]) -> str:
    ref = pt.get("refusal")
    if ref:
        return f"no target proposed: {ref.get('class')}: {ref.get('message')}"
    return f"no target proposed: {pt.get('status')}"


def _n_of(pt: dict[str, Any]) -> int | None:
    n = (pt.get("run") or {}).get("n")
    return int(n) if isinstance(n, int | float) else None


def _cold_and_host(records_of_job: list[dict[str, Any]], pt: dict[str, Any]) -> dict[str, Any]:
    """Cold run and instrumented run of the defining workload in the same job (each carries its own n)."""
    out: dict[str, Any] = {"cold": None, "instrumented": None}
    for rec in records_of_job:
        for q in rec.get("points", []):
            if q.get("status") != "RECORDED" or q.get("workload") != pt.get("workload") or q.get("backend") != pt.get("backend"):
                continue
            cold = _runs_ok(q, ("cold",))
            inst = _runs_ok(q, ("instrumented",))
            if cold and out["cold"] is None:
                out["cold"] = (cold[0], _n_of(q))
            if inst and out["instrumented"] is None:
                out["instrumented"] = (inst[0], _n_of(q))
    return out


def _cell(spec: dict[str, Any], records: list[dict[str, Any]], idx: dict[tuple[str, int], list[tuple[dict[str, Any], dict[str, Any]]]]) -> dict[str, Any]:
    cell: dict[str, Any] = {"workload": spec["workload"], "backend": spec["backend"], "variant": "", "label": spec["label"],
                            "job": None, "p": None, "n": None, "record_id": None, "code_sha": None, "targets": {},
                            "null_reasons": {}}  # fmt: skip
    if spec.get("gpu_cited"):
        cell["gpu_evidence_cited"] = GPU_EVIDENCE
    chosen: list[tuple[dict[str, Any], dict[str, Any]]] = []
    for jp in spec["cands"]:
        chosen += [_pick(idx[jp])] if jp in idx else []
    recorded = [c for c in chosen if c[1].get("status") == "RECORDED" and _runs_ok(c[1], ("timed", "single", "warm", "cold"))]
    if recorded:
        rec, pt = max(recorded, key=lambda c: _n_of(c[1]) or 0)
        reason = ""
    elif chosen:
        rec, pt = chosen[-1] if len(chosen) == 1 else max(chosen, key=lambda c: _n_of(c[1]) or 0)
        reason = _refusal_reason(pt)
    else:
        rec, pt, reason = {}, {}, "no target proposed: not measured"
    cell["variant"] = str(pt.get("variant", ""))
    if rec:
        cell.update(job=rec.get("job"), p=pt.get("p"), n=_n_of(pt), record_id=f"{rec.get('job')}-attempt-{rec.get('attempt', 1)}",
                    code_sha=rec.get("code_sha"))  # fmt: skip
    for m in METRICS:
        if m in ("gpu_kernel_seconds", "gpu_peak_mib"):
            cell["targets"][m] = _null_entry(m, GPU_REASON)
            cell["null_reasons"][m] = GPU_REASON
        elif not recorded:
            cell["targets"][m] = _null_entry(m, reason)
            cell["null_reasons"][m] = reason
    if not recorded:
        return cell
    n = _n_of(pt)
    kinds = ("timed",) if _runs_ok(pt, ("timed",)) else ("single", "warm")
    runs = _runs_ok(pt, kinds)
    flags_cell: list[str] = []
    if not runs:
        runs = _runs_ok(pt, ("cold",))
        flags_cell.append("cold run is the only run of this cell")
    rel_se = (pt.get("accuracy") or {}).get("max_voxel_rel_se")
    cf_warp = bool(spec["cf_warp"])
    cell["targets"]["histories_per_second"] = _target("histories_per_second", [r["histories_per_second"] for r in runs if r.get("histories_per_second")], cf_warp=cf_warp, n=n, rel_se=rel_se)
    cell["targets"]["wall_seconds"] = _target("wall_seconds", [r["wall_seconds"] for r in runs], n=n)
    peaks = [r["host_peak_mib"] for r in _runs_ok(pt, ("timed", "single", "warm", "cold", "instrumented")) if r.get("host_peak_mib") is not None]
    cell["targets"]["host_peak_mib"] = _target("host_peak_mib", peaks, n=n)
    same_job = [r for r in records if r.get("job") == rec.get("job") and r.get("attempt", 1) == rec.get("attempt", 1)]
    aux = _cold_and_host(same_job, pt)
    if aux["cold"] is not None:
        crun, cn = aux["cold"]
        cell["targets"]["cold_start_seconds"] = _target("cold_start_seconds", [crun["process_wall_seconds"]] if crun.get("process_wall_seconds") is not None else [], n=cn)
        comp = crun.get("compilation_seconds")
        cell["targets"]["compilation_seconds"] = _target("compilation_seconds", [comp] if comp is not None else [], n=cn)
        if not comp:
            cell["targets"]["compilation_seconds"]["reason"] = "no target proposed: cold compilation_seconds is zero or absent"
    else:
        for m in ("cold_start_seconds", "compilation_seconds"):
            cell["targets"][m] = _null_entry(m, "no target proposed: no cold run of this workload in the job")
    if spec["backend"] == "python":
        cell["targets"]["host_seconds"] = _target("host_seconds", [r["wall_seconds"] for r in runs], n=n)
        cell["targets"]["host_seconds"]["note"] = "Python reference backend: all time is host time"
    elif aux["instrumented"] is not None:
        irun, inn = aux["instrumented"]
        kern = (irun.get("kernel") or {}).get("cpu_kernel_seconds")
        cell["targets"]["host_seconds"] = _target("host_seconds", [irun["wall_seconds"] - kern] if kern is not None else [], n=inn)
        if kern is None:
            cell["targets"]["host_seconds"]["reason"] = "no target proposed: host/kernel split not separable (no launch observed)"
    else:
        cell["targets"]["host_seconds"] = _null_entry("host_seconds", "no target proposed: no instrumented repeat of this workload in the job")
    for m, t in cell["targets"].items():
        if t.get("value") is None and "reason" in t:
            cell["null_reasons"][m] = t["reason"]
    if flags_cell:
        cell["flags"] = flags_cell
    return cell


@dataclasses.dataclass
class LineageCheck:
    """Result of the fail-closed evidence-lineage check of A-10 clarification 1 (5)."""

    ok: bool
    reasons: list[str]
    active: list[dict[str, Any]]  # the records a proposal may read (superseded FAILED attempts removed)
    measurement_sha: str | None
    src_ionmc_tree: str | None
    record_hashes: dict[str, str]


ACCEPTED_STATUS = ("RECORDED", "NOT_RUNNABLE")
_HEX40 = re.compile(r"[0-9a-f]{40}")
_HEX64 = re.compile(r"[0-9a-f]{64}")
_RECORD_FILE = re.compile(r"J\d-attempt-[12]\.json")
_FAILED_FILE = re.compile(r"J\d-attempt-[12]\.failed\.json")
_JOB = re.compile(r"J\d")
_J0_INPUT = re.compile(re.escape(RESULTS_REL) + r"/J0-attempt-[12]\.json")


def _rid(rec: dict[str, Any]) -> str:
    return f"{rec.get('job')}-attempt-{rec.get('attempt')}"


def record_hash(rec: dict[str, Any]) -> str:
    """sha256 of the canonical (sorted-key) JSON of one in-memory record. Used only for synthetic records that have
    no file; records read from disk are identified by the sha256 of their file bytes (``load_record_files``)."""
    return hashlib.sha256(json.dumps(rec, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def validate_records(records: list[dict[str, Any]], file_sha256: dict[str, str] | None = None,
                     declared_sha256: dict[str, str] | None = None,
                     extra_reasons: list[str] | None = None) -> LineageCheck:  # fmt: skip
    """Fail closed: every reason a set of records may not feed a proposal (empty ``reasons`` = accepted).

    ``file_sha256`` maps record id (``J3-attempt-1``) to the sha256 of the on-disk bytes; ``declared_sha256`` maps it to
    the digest ``perf_calibration`` wrote for that file (summary.json ``record_sha256`` = sha256 of the file bytes). A
    declared digest that differs from (or has no) file digest refuses.
    """
    why: list[str] = list(extra_reasons or [])
    for rid, dig in (declared_sha256 or {}).items():
        if (file_sha256 or {}).get(rid) != dig:
            why.append(f"{rid}: declared record_sha256 does not match the sha256 of the file bytes")
    if not records:
        why.append("no records")
    keyed: dict[tuple[str, int], dict[str, Any]] = {}
    for rec in records:
        rid = _rid(rec)
        if rec.get("schema") == FAILED_RECORD_SCHEMA:  # supersession only; never a target input
            if rec.get("status") != "FAILED":
                why.append(f"{rid}: a {FAILED_RECORD_SCHEMA} record with status {rec.get('status')!r}, not FAILED")
        elif rec.get("schema") != RECORD_SCHEMA:
            why.append(f"{rid}: schema is {rec.get('schema')!r}, not {RECORD_SCHEMA}")
        att = rec.get("attempt")
        if not isinstance(att, int) or isinstance(att, bool) or att not in (1, 2) or not isinstance(rec.get("job"), str):
            why.append(f"{rid}: job/attempt missing or invalid (attempt must be 1 or 2)")
            continue
        if rec.get("smoke"):
            why.append(f"{rid}: smoke record (smoke: true)")
        key = (str(rec["job"]), att)
        if key in keyed:
            why.append(f"{rid}: more than one record for (job, attempt)")
        keyed[key] = rec
    for rec in keyed.values():
        rid = _rid(rec)
        st = rec.get("status")
        if str(st).startswith("FAILED-SMOKE"):
            why.append(f"{rid}: smoke record (status {st})")
        if rec.get("dirty") is not False:
            why.append(f"{rid}: dirty is {rec.get('dirty')!r}, not false")
        if not (isinstance(rec.get("code_sha"), str) and _HEX40.fullmatch(rec["code_sha"])):
            why.append(f"{rid}: code_sha missing or not 40-hex")
        if not (isinstance(rec.get("src_ionmc_tree"), str) and rec["src_ionmc_tree"]):
            why.append(f"{rid}: src_ionmc_tree missing")
        if not (isinstance(rec.get("scripts_tree_sha256"), str) and _HEX64.fullmatch(rec["scripts_tree_sha256"])):
            why.append(f"{rid}: scripts_tree_sha256 missing or not 64-hex")
    # attempts: a later attempt supersedes only a FAILED earlier attempt that is present
    active: list[dict[str, Any]] = []
    for (job, att), rec in sorted(keyed.items()):
        rid = _rid(rec)
        first = keyed.get((job, 1))
        if att == 2:
            if first is None:
                why.append(f"{rid}: attempt 2 without a present attempt 1")
            elif first.get("status") != "FAILED":
                why.append(f"{rid}: attempt 2 does not supersede attempt 1 (status {first.get('status')!r}, not FAILED)")
        if rec.get("status") == "FAILED":
            if (job, 2) in keyed and att == 1:
                continue  # superseded; only its SHA/tree/dirty fields are checked
            why.append(f"{rid}: status FAILED with no superseding attempt")
            continue
        if rec.get("status") not in ACCEPTED_STATUS:
            why.append(f"{rid}: status {rec.get('status')!r} not in {ACCEPTED_STATUS}")
            continue
        if not rec.get("validate_only"):  # a J0 validate-only record is lineage-checked but yields no target cell
            active.append(rec)
        inputs = rec.get("inputs")
        if not (isinstance(inputs, list) and inputs and all(isinstance(i, dict) and isinstance(i.get("sha256"), str) and _HEX64.fullmatch(i["sha256"]) for i in inputs)):
            why.append(f"{rid}: input hashes (inputs[].sha256) missing or null")
        if rec.get("status") == "RECORDED":
            for pt in rec.get("points") or []:
                if pt.get("status") != "RECORDED":
                    continue
                runs = pt.get("runs") or []
                if not runs:
                    why.append(f"{rid} p{pt.get('p')}: RECORDED point carries no runs")
                for r in runs:
                    code = r.get("exit_code")
                    if code != 0 or isinstance(code, bool):
                        why.append(f"{rid} p{pt.get('p')} run {r.get('r')}: child exit code {code!r}, not recorded 0")
    # A-10 clarification 2 (1): "one clean SHA" = one measurement tree (src/ionmc tree + scripts digest); the job
    # commits may differ only by evidence commits (checked against git by ``anchor_reasons``)
    shas = sorted({str(r.get("code_sha")) for r in keyed.values()})
    # A-10 clarification 5 (3): a superseded FAILED attempt at a tree no job record (RECORDED / NOT_RUNNABLE) has is
    # a pre-measurement failure and does not enter the single-tree check
    def _tree(r: dict[str, Any]) -> tuple[Any, Any]:
        return (r.get("src_ionmc_tree"), r.get("scripts_tree_sha256"))

    job_trees = {_tree(r) for r in keyed.values() if r.get("status") != "FAILED"}
    measured = [r for (job, att), r in keyed.items()
                if not (r.get("status") == "FAILED" and att == 1 and (job, 2) in keyed and _tree(r) not in job_trees)]  # fmt: skip
    trees = sorted({str(r.get("src_ionmc_tree")) for r in measured})
    scripts = sorted({str(r.get("scripts_tree_sha256")) for r in measured})
    if len(trees) > 1:
        why.append(f"more than one src/ionmc tree across records: {trees}")
    if len(scripts) > 1:
        why.append(f"more than one scripts tree across records: {scripts}")
    ok = not why
    return LineageCheck(ok, why, active if ok else [], shas[0] if ok and len(shas) == 1 else None, trees[0] if ok else None,
                        {_rid(r): (file_sha256 or {}).get(_rid(r)) or record_hash(r) for r in active} if ok else {})  # fmt: skip


def propose(records: list[dict[str, Any]], file_sha256: dict[str, str] | None = None,
            declared_sha256: dict[str, str] | None = None,
            anchor: list[str] | None = None) -> dict[str, Any]:  # fmt: skip
    """A-10 (5): proposed targets per workload-defining cell from measured records only; fails closed on lineage.

    ``anchor`` is the reason list of ``anchor_reasons`` (empty = anchored); None = not anchored (a pure-rule
    evaluation that ``render_markdown`` refuses to publish)."""
    lc = validate_records(records, file_sha256, declared_sha256, anchor)
    if not lc.ok:
        return {"proposal": None, "refused": lc.reasons, "status": "REFUSED"}
    recs = lc.active
    idx = _index(recs)
    cells = [_cell(spec, recs, idx) for spec in CELLS]
    used = sorted({str(c["record_id"]) for c in cells if c["record_id"]})
    shas = sorted({str(c["code_sha"]) for c in cells if c["code_sha"]})
    return {"schema": SCHEMA, "status": STATUS, "complete": False, "incomplete_reason": INCOMPLETE_REASON,
            "rule": "A-10 (5) of validation/plans/v3-009-acceptance.md", "record_ids": used,
            "measurement_sha": lc.measurement_sha, "src_ionmc_tree": lc.src_ionmc_tree,
            "record_hashes": lc.record_hashes,
            "record_file_sha256": {k: v for k, v in (file_sha256 or {}).items() if k in lc.record_hashes},
            "code_shas": shas, "record_code_shas": sorted({str(r.get("code_sha")) for r in recs}),
            "anchored": anchor is not None, "cells": cells, "footer": FOOTER}  # fmt: skip


# -- markdown ------------------------------------------------------------------------------------------
def _fmt(x: Any) -> str:
    if x is None:
        return "null"
    return f"{x:.6g}" if isinstance(x, float) else str(x)


def render_markdown(proposal: dict[str, Any]) -> str:
    """The text of ``validation/plans/performance-targets-proposal-v1.md`` (anchored proposals only)."""
    if proposal.get("anchored") is not True:
        raise SystemExit("refused: the proposal is not anchored to summary.json and signed host records")
    L = ["# Performance targets proposal v1", "", f"Status: {proposal['status']}", "",
         "Derived by the pure rule A-10 (5) of `validation/plans/v3-009-acceptance.md` (`benchmarks/transport/perf_propose.py`): "
         "throughput = floor to 2 significant figures of 0.80 x the minimum over >= 3 timed repeats (0.70 x the value for single-run cells); "
         "max-metrics = ceil to 2 significant figures of 1.25 x the maximum over repeats (1.5 x for single-run cells); host_peak_mib capped at 16 384; "
         "every CF warp-cpu throughput target is at least 20 hist/s. Measured values only: no projection, no extrapolation. "
         "Report-only measurements; these are proposals, not release-plan values.", "",
         f"Records: {', '.join(proposal['record_ids']) or 'none'}", f"Measurement SHA: {proposal.get('measurement_sha') or ', '.join(proposal.get('code_shas') or []) or 'none'}", ""]  # fmt: skip
    for c in proposal["cells"]:
        head = f"{c['workload']} {c['backend']}" + (f" {c['variant']}" if c["variant"] else "")
        L += [f"## {head}", "", f"Cell label: {c['label']}. Defining point: {c['job']} p{c['p']}, N = {_fmt(c['n'])}.", ""]
        if c.get("gpu_evidence_cited"):
            L += [f"GPU evidence cited (no GPU job in this step): {c['gpu_evidence_cited']}", ""]
        L += ["| metric | direction | value | rule value | rule | flags | CV | n values | max-voxel rel. SE | null reason |",
              "|---|---|---|---|---|---|---|---|---|---|"]  # fmt: skip
        for m in METRICS:
            t = c["targets"][m]
            L.append(f"| {m} (N = {_fmt(t.get('n'))}) | {t['direction']} | {_fmt(t['value'])} | {_fmt(t['rule_value'])} | {t.get('rule') or ''} | "
                     f"{'; '.join(t['flags'])} | {_fmt(t['cv'])} | {t['n_values']} | {_fmt(t.get('max_voxel_rel_se'))} | {c['null_reasons'].get(m, '')} |")  # fmt: skip
        L.append("")
    L += [f"Incomplete: {proposal['incomplete_reason']}.", "", proposal["footer"], ""]
    return "\n".join(L)


# -- CLI -----------------------------------------------------------------------------------------------
def load_record_files(directory: Path) -> tuple[list[dict[str, Any]], dict[str, str], dict[str, str]]:
    """Records, sha256 of each file's bytes (keyed ``J3-attempt-1``) and the digests declared by summary.json."""
    out: list[dict[str, Any]] = []
    digests: dict[str, str] = {}
    for f in sorted(directory.glob("J*.json")):
        if f.name.endswith((".partial.json", ".validate-only.json")):
            continue
        raw = f.read_bytes()
        doc = json.loads(raw)
        if isinstance(doc, dict):  # a wrong-schema document is kept so that validate_records refuses it
            out.append(doc)
            digests[_rid(doc)] = hashlib.sha256(raw).hexdigest()
    declared: dict[str, str] = {}
    sj = directory / "summary.json"
    if sj.exists():
        summ = json.loads(sj.read_text())
        for j in [*summ.get("jobs", []), *summ.get("failed_attempts", [])]:
            if isinstance(j, dict) and j.get("record_sha256"):  # duplicates are refused by ``anchor_reasons``
                declared[f"{j.get('job')}-attempt-{j.get('attempt')}"] = j["record_sha256"]
    return out, digests, declared


def summary_entries(summ: dict[str, Any], directory: Path) -> tuple[dict[str, dict[str, Any]], list[str]]:
    """REVIEW-b9828aea F3: validate every RAW summary entry (``jobs`` and ``failed_attempts``) before building the
    map ``{record file name: entry}``: a dict with ``job`` ``J<d>``, ``attempt`` 1 or 2 and a 64-hex
    ``record_sha256``; no duplicate (job, attempt) across both lists; each entry's file present with exactly that
    digest; the set of entries equal to the set of record files. Returns (map, reasons); the map is empty unless
    every raw entry is valid and unique."""
    raw = []
    for key, suffix in (("jobs", ".json"), ("failed_attempts", ".failed.json")):
        lst = summ.get(key, [])
        if not isinstance(lst, list):
            return {}, [f"summary.json {key} is not a list"]
        raw += [(e, suffix) for e in lst]
    why = []
    for i, (e, _) in enumerate(raw):
        ok = (isinstance(e, dict) and isinstance(e.get("job"), str) and _JOB.fullmatch(e["job"])
              and type(e.get("attempt")) is int and e["attempt"] in (1, 2)
              and isinstance(e.get("record_sha256"), str) and _HEX64.fullmatch(e["record_sha256"]))  # fmt: skip
        if not ok:
            why.append(f"summary.json entry {i} is invalid (job J<d>, attempt 1|2, 64-hex record_sha256): {e!r}")
    if why:
        return {}, why
    keys = [(e["job"], e["attempt"]) for e, _ in raw]
    dups = sorted({k for k in keys if keys.count(k) > 1})
    if dups:
        return {}, [f"summary.json lists (job, attempt) more than once: {dups}"]
    entries = {f"{e['job']}-attempt-{e['attempt']}{sfx}": e for e, sfx in raw}
    files = sorted(f.name for f in directory.glob("J*.json") if _RECORD_FILE.fullmatch(f.name) or _FAILED_FILE.fullmatch(f.name))
    if sorted(entries) != files:
        why.append(f"summary.json entries {sorted(entries)} differ from the record files {files}")
    for nm, e in sorted(entries.items()):
        f = directory / nm
        if not f.is_file():
            why.append(f"{nm}: listed in summary.json but absent")
        elif hashlib.sha256(f.read_bytes()).hexdigest() != e["record_sha256"]:
            why.append(f"{nm}: file digest differs from summary.json record_sha256")
    return entries, why


def _git_blob_sha256(repo: Path, sha: str, path: str) -> str | None:
    """sha256 of ``git show <sha>:<path>`` (read-only), or None when git cannot produce it."""
    r = subprocess.run(["git", "-C", str(repo), "show", f"{sha}:{path}"], capture_output=True, check=False)
    return hashlib.sha256(r.stdout).hexdigest() if r.returncode == 0 else None


def _changed_paths(repo: Path, a: str, b: str) -> list[str] | None:
    r = subprocess.run(["git", "-C", str(repo), "diff", "--name-only", a, b], capture_output=True, text=True, check=False)
    return r.stdout.splitlines() if r.returncode == 0 else None


PERFCAL = REPO / "benchmarks" / "transport" / "perf_calibration.py"


def _perfcal() -> Any:
    """``perf_calibration`` by path (as ``bench_ion_nuclear`` loads it): the ONE pinned attestation verifier of the
    bind step (``verify_bound`` / ``check_host_record`` / ``pinned_trust``). Its module import touches no ionmc or
    numpy; the verifier modules it loads are pinned to their HEAD blobs by ``pinned_trust``."""
    name = "perf_calibration"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, PERFCAL)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def anchor_reasons(directory: Path, records: list[dict[str, Any]], host_records: Path, repo: Path = REPO,
                   trust: dict[str, Any] | None = None, samples_root: Path | None = None) -> list[str]:  # fmt: skip
    """A-10 clarification 2 (4): every reason the records in ``directory`` are not anchored (empty = anchored).

    Requires ``summary.json`` listing exactly the record files, each with a 64-hex ``record_sha256``; re-verifies
    each record's binding through the SAME verifier as the bind step (``perf_calibration.verify_bound`` with the
    pinned committed trust unless ``trust`` is injected: attestation bound to task id, SHA, run id and output
    manifest; exact canonical argv; exit 0, succeeded, not timed out, clean, committed state unchanged; the signed
    duration; the ``published_sha256`` / output-manifest seal of the record body), with ``run_id`` and
    ``host_record_sha256`` equal to the summary's; checks every declared ``inputs[].sha256`` (64-hex) against the artifact bytes:
    the tracked J0 record for ``RESULTS_REL/J0-attempt-<n>.json``, else ``git show <code_sha>:<path>``; and requires
    successive job commits to differ only by evidence commits (``EVIDENCE_PATHS``). Clarification 4 (3): from the
    bound records and the materialized cache ``host_records`` (every record verified, ``host_inventory``), each
    bound run's signed host record carries an ``archive_inventory`` listing every earlier bound run, the stored
    ``archive_inventory`` copies equal the signed blocks, and the last one covers every other bound run
    (``perf_calibration.archive_coverage``); its result must equal the summary's ``inventory_final``. An
    incomplete archived run reported by ANY of those host records (``archive_incomplete_state``) refuses, and so does
    a summary whose ``archive_incomplete`` fields disagree with that recomputation (REVIEW-f86fa411)."""
    sj = directory / "summary.json"
    if not sj.is_file():
        return [f"summary.json missing in {directory}: run `perf_calibration.py summarize` on the bound records first"]
    why: list[str] = []
    summ = json.loads(sj.read_text())
    if summ.get("schema") != SUMMARY_SCHEMA:
        why.append(f"summary.json schema is {summ.get('schema')!r}, not {SUMMARY_SCHEMA}")
    entries, entry_why = summary_entries(summ if isinstance(summ, dict) else {}, directory)
    why += entry_why
    pc = _perfcal()
    try:
        tr = trust if trust is not None else pc.pinned_trust()
    except SystemExit as exc:
        return [*why, f"pinned trust unavailable: {exc}"]
    sd: dict[str, Any] = summ if isinstance(summ, dict) else {}
    n_mat: int | None = None
    try:  # REVIEW-467ac7ec F1, clarification 4 (3): the host-runner archive membership covers every bound run
        mat = pc.host_inventory(host_records, tr)
        n_mat = len(mat)
        bound: dict[str, dict[str, Any]] = {}
        stored: dict[str, Any] = {}
        for rec in records:
            rid = rec.get("run_id")
            if not (isinstance(rid, str) and rid in mat):
                raise SystemExit(f"the signed host record of bound run {rid!r} is not materialized")
            if pc.sha256_file(host_records / f"{rid}.json") != rec.get("host_record_sha256"):
                raise SystemExit(f"{rid}.json does not match host_record_sha256 of its binding")
            bound[rid], stored[rid] = mat[rid], rec.get("archive_inventory")
        cover = pc.archive_coverage(bound, stored)
        if cover != sd.get("inventory_final"):
            raise SystemExit(f"summary.json inventory_final {sd.get('inventory_final')!r} differs from the "
                             f"re-verified final archive inventory {cover!r}")  # fmt: skip
        st = pc.archive_incomplete_state(bound)  # REVIEW-f86fa411: recomputed from the verified host records
        want = (st is not None, st["ids"] if st else [], st["reported_by"] if st else None)
        stated = (sd.get("archive_incomplete"), sd.get("archive_incomplete_run_ids"),
               sd.get("archive_incomplete_reported_by"))  # fmt: skip
        if stated != want:
            raise SystemExit(f"summary.json archive_incomplete {stated!r} differs from the signed host records {want!r}")
        if st is not None:
            raise SystemExit(f"{pc.ARCHIVE_INCOMPLETE}: {', '.join(st['ids'])} (reported by {st['reported_by']}); "
                             "no later statement clears it (clarification 4 (2)): no proposal")  # fmt: skip
    except SystemExit as exc:
        why.append(f"archive inventory coverage does not re-verify: {exc}")
    final = summ.get("host_runs_total_final") if isinstance(summ, dict) else None
    if n_mat is not None and (not isinstance(final, int) or isinstance(final, bool) or final != n_mat):
        why.append(f"summary.json host_runs_total_final {final!r} differs from the {n_mat} materialized V3-009 "
                   "host-run records (materialize the whole archive, then re-summarize)")  # fmt: skip
    if not entries:
        return why or ["summary.json lists no records"]
    for rec in records:
        rid = _rid(rec)
        is_failed = rec.get("schema") == FAILED_RECORD_SCHEMA
        e = entries.get(f"{rid}.failed.json" if is_failed else f"{rid}.json")
        run_id, hsha = rec.get("run_id"), rec.get("host_record_sha256")
        if e is None:
            why.append(f"{rid}: not listed in summary.json")
        elif not (isinstance(run_id, str) and re.fullmatch(r"RUN-[A-Za-z0-9][A-Za-z0-9._-]{0,127}", run_id)
                  and isinstance(hsha, str) and _HEX64.fullmatch(hsha)):  # fmt: skip
            why.append(f"{rid}: no host binding (run_id / host_record_sha256)")
        elif e.get("run_id") != run_id or e.get("host_record_sha256") != hsha:
            why.append(f"{rid}: host binding differs from summary.json")
        else:
            try:
                if is_failed:  # a FAILED attempt: supersession and signed time only, never a target input
                    pc.verify_failed_bound(rec, host_records, tr)
                else:
                    pc.verify_bound(rec, host_records, tr, samples_root)
            except SystemExit as exc:
                why.append(f"{rid}: binding does not re-verify: {exc}")
        if is_failed:
            continue
        for inp in rec.get("inputs") or []:
            path, dig = (inp.get("path"), inp.get("sha256")) if isinstance(inp, dict) else (None, None)
            if not (isinstance(path, str) and isinstance(dig, str) and _HEX64.fullmatch(dig)):
                why.append(f"{rid}: input {path!r} has no 64-hex sha256; no target from this record")
                continue
            if _J0_INPUT.fullmatch(path):
                f = directory / Path(path).name
                got = hashlib.sha256(f.read_bytes()).hexdigest() if f.is_file() else None
            elif _HEX40.fullmatch(str(rec.get("code_sha"))):
                got = _git_blob_sha256(repo, str(rec["code_sha"]), path)
            else:
                got = None
            if got != dig:
                why.append(f"{rid}: input {path} is unverifiable or differs from the artifact bytes "
                           f"({'missing' if got is None else got[:12]} vs declared {dig[:12]}); no target from this record")  # fmt: skip
    shas = sorted({str(r.get("code_sha")) for r in records if _HEX40.fullmatch(str(r.get("code_sha")))})
    for other in shas[1:]:
        ch = _changed_paths(repo, shas[0], other)
        bad = None if ch is None else [c for c in ch if not c.startswith(EVIDENCE_PATHS)]
        if ch is None or bad:
            why.append(f"code SHAs {shas[0][:12]} and {other[:12]} differ by more than evidence commits: {bad}")
    return why


def load_records(directory: Path) -> list[dict[str, Any]]:
    return load_record_files(directory)[0]


def _write_once(path: Path, text: str) -> None:
    if path.exists():
        raise SystemExit(f"refused: {path} exists (write-once)")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0] if __doc__ else "")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("propose")
    p.add_argument("--records", type=Path, required=True)
    p.add_argument("--out", type=Path, default=None)
    p.add_argument("--markdown", "--md", type=Path, required=True, dest="markdown")
    p.add_argument("--host-records", type=Path, default=REPO / HOST_RECORDS_REL,
                   help="materialized signed host-run records (<run_id>.json)")
    a = ap.parse_args(argv)
    recs, digests, declared = load_record_files(a.records)
    proposal = propose(recs, digests, declared, anchor_reasons(a.records, recs, a.host_records))
    text = json.dumps(proposal, indent=1, sort_keys=True, allow_nan=False) + "\n"
    if proposal.get("status") == "REFUSED":
        if a.out is not None:
            _write_once(a.out, text)
        print("REFUSED (no markdown written):\n  " + "\n  ".join(proposal["refused"]), file=sys.stderr)
        return 2
    if a.out is not None:
        _write_once(a.out, text)
    _write_once(a.markdown, render_markdown(proposal))
    print(f"wrote {a.out} and {a.markdown}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
