# ruff: noqa: E501
"""A-10 (5): the pure target-derivation rule ``propose`` of the performance calibration-1.

``propose(records)`` turns ``ionmc-perf-calib-1`` records into a PROPOSAL of numeric targets (never a
release plan, never a verdict). Only measured values feed a target: no projection, no extrapolation.
The module imports nothing from ``ionmc``, numpy or ``validation/``.

CLI: ``propose --records DIR --out proposed-targets.json --markdown performance-targets-proposal-v1.md``.

Not a clinical claim.
"""

from __future__ import annotations

import argparse
import dataclasses
import hashlib
import json
import re
import statistics
import sys
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

SCHEMA = "ionmc-perf-proposal-1"
RECORD_SCHEMA = "ionmc-perf-calib-1"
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


def _rid(rec: dict[str, Any]) -> str:
    return f"{rec.get('job')}-attempt-{rec.get('attempt')}"


def record_hash(rec: dict[str, Any]) -> str:
    """sha256 of the canonical (sorted-key) JSON of one in-memory record. Used only for synthetic records that have
    no file; records read from disk are identified by the sha256 of their file bytes (``load_record_files``)."""
    return hashlib.sha256(json.dumps(rec, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def validate_records(records: list[dict[str, Any]], file_sha256: dict[str, str] | None = None,
                     declared_sha256: dict[str, str] | None = None) -> LineageCheck:  # fmt: skip
    """Fail closed: every reason a set of records may not feed a proposal (empty ``reasons`` = accepted).

    ``file_sha256`` maps record id (``J3-attempt-1``) to the sha256 of the on-disk bytes; ``declared_sha256`` maps it to
    the digest ``perf_calibration`` wrote for that file (summary.json ``record_sha256`` = sha256 of the file bytes). A
    declared digest that differs from (or has no) file digest refuses.
    """
    why: list[str] = []
    for rid, dig in (declared_sha256 or {}).items():
        if (file_sha256 or {}).get(rid) != dig:
            why.append(f"{rid}: declared record_sha256 does not match the sha256 of the file bytes")
    if not records:
        why.append("no records")
    keyed: dict[tuple[str, int], dict[str, Any]] = {}
    for rec in records:
        rid = _rid(rec)
        if rec.get("schema") != RECORD_SCHEMA:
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
        if not (isinstance(inputs, list) and inputs and all(isinstance(i, dict) and isinstance(i.get("sha256"), str) and i["sha256"] for i in inputs)):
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
    shas = sorted({str(r.get("code_sha")) for r in keyed.values()})
    trees = sorted({str(r.get("src_ionmc_tree")) for r in keyed.values()})
    if len(shas) > 1:
        why.append(f"more than one code SHA across records: {shas}")
    if len(trees) > 1:
        why.append(f"more than one src/ionmc tree across records: {trees}")
    ok = not why
    return LineageCheck(ok, why, active if ok else [], shas[0] if ok else None, trees[0] if ok else None,
                        {_rid(r): (file_sha256 or {}).get(_rid(r)) or record_hash(r) for r in active} if ok else {})  # fmt: skip


def propose(records: list[dict[str, Any]], file_sha256: dict[str, str] | None = None,
            declared_sha256: dict[str, str] | None = None) -> dict[str, Any]:  # fmt: skip
    """A-10 (5): proposed targets per workload-defining cell from measured records only; fails closed on lineage."""
    lc = validate_records(records, file_sha256, declared_sha256)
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
            "code_shas": shas, "cells": cells, "footer": FOOTER}  # fmt: skip


# -- markdown ------------------------------------------------------------------------------------------
def _fmt(x: Any) -> str:
    if x is None:
        return "null"
    return f"{x:.6g}" if isinstance(x, float) else str(x)


def render_markdown(proposal: dict[str, Any]) -> str:
    """The text of ``validation/plans/performance-targets-proposal-v1.md``."""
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
        for j in json.loads(sj.read_text()).get("jobs", []):
            if j.get("record_sha256"):
                declared[f"{j.get('job')}-attempt-{j.get('attempt')}"] = j["record_sha256"]
    return out, digests, declared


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
    a = ap.parse_args(argv)
    recs, digests, declared = load_record_files(a.records)
    proposal = propose(recs, digests, declared)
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
