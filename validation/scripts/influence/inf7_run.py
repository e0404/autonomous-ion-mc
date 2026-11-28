"""The ``inf7`` driver of plan v3-007 (step S8): LV/HR evidence runs and their checks.

Not a clinical claim; synthetic runs. Subcommands: ``run`` (config, ``ionmc run``, clean-process
``verify`` and ``report --check``, summary), ``compare`` (CLI-5, PAR-1, PAR-2, PAR-3),
``coverage`` (UNC-2 and the entry-wise coverage of PAR-2), ``scaling`` (UNC-3), ``reproduce``
(PER-6), ``clean-process`` (PER-2) and ``host`` (the controlled host-runner entry: CLI-4, UNC-2,
MEM-1, CAP-1, REG-1, the A-9 control, PERF-1, PERF-2). Every check prints one line
``RESULT <row> <PASS|FAIL> <json path>`` and writes JSON records only (no bundle under
``validation/results``; the bundles stay in the ``--out`` directory, ignored by Git; row REG-4).

The pattern, the child-process helpers and the pointer diff are those of V3-006
(``validation/scripts/results/out6_run.py``). Every tolerance that re-derives a closure comes from
the library (``ionmc._result_schema_1_1.rtol_inf7``), never from a number typed here; the numbers
of this file are the constants of the plan rows (z <= 4, the UNC-2 margin, the UNC-3 interval).
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np

#: process start of a driver child (taken before the heavy imports below): PERF ``wall_seconds``
T_START = time.perf_counter()
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "results"))
import inf7_cases as cases  # noqa: E402
import out6_run as o6  # noqa: E402

#: plan constants: PAR-1/PAR-2 |z| bound, UNC-2 margin, UNC-3 interval, UNC-2 pilot criterion
Z_MAX = 4.0
LEVEL_MARGIN = 0.03
SCALING_INTERVAL = (0.45, 0.55)
PILOT_REL_MAX = 0.05
POWER_SCALE = 0.8
PERF_LABEL = (
    "not the performance.json influence workload (nuclear unavailable on Warp until V3-005B)"
)
#: CLI-5 case identity: r -> (backend, precision)
CLI5_CASES = {
    0: ("python", "float64"),
    1: ("warp-cpu", "float64"),
    2: ("warp-cpu", "float32"),
    3: ("warp-cuda", "float32"),
}
#: A9-HR: the high-crossing control parametrised on the backend; the HR target selects the CUDA id
HIGH_CROSSING = ["tests/ionmc/test_v3_007_persist.py", "-k", "high_crossing and cuda", "-s"]
CONTRACT = "tests/ionmc/test_v3_007_contract.py"

# the canonical dump of a loaded bundle (the same text runs in the parent and in the clean child)
CANON_SRC = """
import hashlib, json
import numpy as np
from ionmc import results
def canon(path):
    ld = results.load(path)
    h = hashlib.sha256()
    h.update(json.dumps(ld.doc, sort_keys=True, separators=(",", ":")).encode())
    for name in sorted(ld.arrays):
        a = np.ascontiguousarray(ld.arrays[name])
        h.update(name.encode()); h.update(str(a.dtype).encode())
        h.update(repr(a.shape).encode()); h.update(a.tobytes())
    return h.hexdigest()
"""
CLEAN_CANON = (
    "import sys; sys.path.insert(0, sys.argv[1])\n" + CANON_SRC
    + "\nprint('CANON', canon(sys.argv[2]))\n"
)  # fmt: skip


# ---------------------------------------------------------------------------------------------
# bundle-derived facts


def influence_facts(loaded: Any) -> dict[str, Any]:
    """Influence-specific facts of a verified bundle: n_p, the tolerance of the library, the
    recomputed per-beamlet closure residual, the per-beamlet in-grid energy and its standard
    error from the persisted batch values (the identity of tier 1 is ``ionmc verify``)."""
    from ionmc._result_schema_1_1 import rtol_inf7
    from ionmc.influence import InfluenceMatrix

    doc = loaded.doc
    if doc.get("kind") != "influence":
        return {"kind": doc.get("kind")}
    m = InfluenceMatrix.from_loaded(loaded)
    n_p = doc["effective"]["scoring_pieces"]
    prec = doc["run"]["precision"]
    cs = np.concatenate([[0.0], np.cumsum(m.energy_mev)])
    kept = cs[m.indptr[1:]] - cs[m.indptr[:-1]]
    ing = np.asarray(m.in_grid_energy_mev, dtype=np.float64)
    pos = ing > 0
    resid = np.abs(kept + m.discarded_energy_mev - ing)[pos] / ing[pos]
    se: list[float] | None = None
    if m.batch_energy_mev is not None:
        b = np.asarray(m.batch_energy_mev, dtype=np.float64)  # [B, nnz]
        cb = np.concatenate([np.zeros((b.shape[0], 1)), np.cumsum(b, axis=1)], axis=1)
        sums = cb[:, m.indptr[1:]] - cb[:, m.indptr[:-1]]  # [B, J]
        se = [float(x) for x in np.std(sums, axis=0, ddof=1) / math.sqrt(b.shape[0])]
    return {
        "kind": "influence",
        "n_beamlets": int(m.n_beamlets),
        "nnz": int(m.nnz),
        "scoring_pieces": n_p,
        "closure_rtol": rtol_inf7(prec, n_p),
        "closure_precision": prec,
        "kept_plus_discarded_vs_in_grid_max_rel": float(resid.max()) if resid.size else 0.0,
        "beamlet_in_grid": {"energy_mev": [float(x) for x in ing], "se_mev": se},
        "n_batches": int(m.n_batches),
    }


def build_summary(
    bundle: Path, r: int, k: int, tag: str, codes: Mapping[str, int], durations: Mapping[str, float]
) -> dict[str, Any]:
    from ionmc import results

    base: dict[str, Any] = {
        "schema": "ionmc.inf7-summary/1",
        "r_index": r,
        "k": k,
        "tag": tag,
        "exit_codes": dict(codes),
        "durations_s": {n: round(v, 3) for n, v in durations.items()},
    }
    try:
        loaded = results.load(bundle)  # tier 1: every digest recomputed
        return {**base, **o6.bundle_facts(loaded), "influence_facts": influence_facts(loaded)}
    except Exception as exc:  # noqa: BLE001 - a missing or broken bundle is a recorded failure
        return {**base, "bundle_error": type(exc).__name__}


def run_case(
    r: int,
    k: int,
    out: Path,
    cache_dir: Path,
    *,
    backend: str | None = None,
    precision: str | None = None,
    tag: str = "",
    nj: int | None = None,
    nb: int | None = None,
    group: int | None = None,
    verify: bool = True,
    timeout: float = 3600.0,
) -> Path:
    """One case: config, ``ionmc run``, clean-process ``verify`` and ``report --check``, summary."""
    out.mkdir(parents=True, exist_ok=True)
    name = f"r{r}k{k}{tag}"
    if (out / name).exists() or (out / f"{name}.summary.json").exists():
        raise SystemExit(f"{name} exists under --out: every run writes to a fresh path")
    cases.write_config(r, k, out / "cfg", cache_dir, name=name, backend=backend,
                       precision=precision, nj=nj, nb=nb, group=group)  # fmt: skip
    py = sys.executable
    codes: dict[str, int] = {}
    dur: dict[str, float] = {}
    codes["run"], dur["run"] = o6._child(
        [py, "-c", o6.MAIN, "run", f"cfg/{name}.toml", "--out", name], out, out, cache_dir, timeout
    )
    if verify:
        clean = [py, "-I", "-c", o6.CLEAN_MAIN, o6._package_parent()]
        codes["verify"], dur["verify"] = o6._child(
            [*clean, "verify", name], out, out, cache_dir, timeout
        )
        codes["report_check"], dur["report_check"] = o6._child(
            [*clean, "report", name, "--check"], out, out, cache_dir, timeout
        )
    summary = build_summary(out / name, r, k, tag, codes, dur)
    text = json.dumps(summary, indent=1, sort_keys=True) + "\n"
    o6.check_summary_text(text, _p_values(out, cache_dir))
    path = out / f"{name}.summary.json"
    path.write_text(text, encoding="utf-8")
    ok = all(c == 0 for c in codes.values()) and "bundle_error" not in summary
    o6._result(f"RUN-{name}", ok, path)
    return path


def _p_values(out: Path, cache_dir: Path) -> list[str]:
    return [str(out), str(cache_dir), str(Path.home()), o6._package_parent(), sys.prefix]


def summary_binding_failures(sm: Mapping[str, Any], bundle: Path) -> list[str]:
    """Conditions under which a summary does not describe the verified bundle next to it."""
    from ionmc import results

    if "bundle_error" in sm:
        return [f"the summary records a bundle error: {sm['bundle_error']}"]
    bad = o6.summary_binding_failures(sm, bundle)
    if sm.get("seed") != cases.seed_of(int(sm["r_index"]), int(sm["k"])):
        bad.append("seed is not the inf7 value of (r, k)")
    try:
        loaded = results.load(bundle)
        if sm.get("influence_facts") != influence_facts(loaded):
            bad.append("summary influence_facts differ from the bundle's")
    except Exception as exc:  # noqa: BLE001
        bad.append(f"the bundle does not load: {type(exc).__name__}")
    return bad


# ---------------------------------------------------------------------------------------------
# compare (CLI-5, PAR-1, PAR-2, PAR-3)

_ALLOWED = (
    *o6._ALLOWED,
    *(
        re.compile(p)
        for p in (
            r"^/influence/(arrays|digests|closure|balances?)(/.*)?$",
            r"^/(beamlets|influence)/.*(sha256|digest).*$",
            r"^/beamlets/(balances|accounting|per_beamlet)(/.*)?$",
        )
    ),
)


def sparse_pointers(docs: Sequence[Mapping[str, Any]]) -> list[str]:
    """The pointers allowed to differ because the sparsity pattern is array content (CLI-5).

    ``/influence/nnz`` and ``/arrays/<i>/shape/<axis>`` of every ``influence__*`` array of any of
    the documents whose axis length equals that document's nnz (the index set is derived from the
    array names; no other shape is allowed). The deposited voxel set differs by backend arithmetic.
    """
    out = {"/influence/nnz"}
    for doc in docs:
        nnz = doc.get("influence", {}).get("nnz")
        for i, a in enumerate(doc.get("arrays", [])):
            if str(a.get("name", "")).startswith("influence__"):
                out |= {f"/arrays/{i}/shape/{ax}" for ax, n in enumerate(a["shape"]) if n == nnz}
    return sorted(out)


def compare_docs(docs: Sequence[dict[str, Any]]) -> dict[str, Any]:
    """Pointers differing between ``docs[0]`` and each later document; which are not allowed."""
    sparse = set(sparse_pointers(docs))
    pairs, bad_total = [], 0
    for i, doc in enumerate(docs[1:], start=1):
        diff = o6.differing_pointers(o6._by_row(docs[0]), o6._by_row(doc))
        bad = [p for p in diff if p not in sparse and not any(a.match(p) for a in _ALLOWED)]
        bad_total += len(bad)
        pairs.append({"pair": [0, i], "differing_pointers": diff, "not_allowed": bad,
                      "allowed_sparse": [p for p in diff if p in sparse]})  # fmt: skip
    return {"verdict": "FAIL" if bad_total else "PASS", "pairs": pairs,
            "allowed_sparse_pointers": sorted(sparse)}  # fmt: skip


def compare_identity_failures(sms: Sequence[Mapping[str, Any]], tier: str) -> list[str]:
    if tier not in ("hr", "lv"):
        return [f"unknown tier {tier!r}"]
    want = [0, 1, 2, 3] if tier == "hr" else [0, 1, 2]
    got = sorted(int(s["r_index"]) for s in sms)
    bad: list[str] = []
    if got != want:
        bad.append(f"r set {got} is not exactly {want} for tier {tier}")
    if {s["k"] for s in sms} != {0}:
        bad.append("the CLI-5 summaries are not all k = 0")
    if len({s["result_json_sha256"] for s in sms if "result_json_sha256" in s}) != len(sms):
        bad.append("result.json digests are not pairwise different")
    for s in sms:
        exp = CLI5_CASES.get(int(s["r_index"]))
        if exp is not None and (s.get("backend"), s.get("precision")) != exp:
            bad.append(f"r{s['r_index']}: {(s.get('backend'), s.get('precision'))} is not {exp}")
    return bad


def par_energy(a: Mapping[str, Any], b: Mapping[str, Any]) -> dict[str, Any]:
    """Per-beamlet in-grid energy z = (E1 - E2) / sqrt(s1^2 + s2^2) (rows PAR-1, PAR-2)."""
    ga = a["influence_facts"]["beamlet_in_grid"]
    gb = b["influence_facts"]["beamlet_in_grid"]
    if ga["se_mev"] is None or gb["se_mev"] is None:
        return {"verdict": "FAIL", "reason": "batch values are not persisted"}
    ea, eb = np.array(ga["energy_mev"]), np.array(gb["energy_mev"])
    den = np.sqrt(np.array(ga["se_mev"]) ** 2 + np.array(gb["se_mev"]) ** 2)
    if ea.shape != eb.shape or not np.all(den > 0):
        return {"verdict": "FAIL", "reason": "shape mismatch or a zero standard error"}
    z = (ea - eb) / den
    return {
        "z": [float(x) for x in z],
        "max_abs_z": float(np.abs(z).max()),
        "z_max": Z_MAX,
        "verdict": "PASS" if float(np.abs(z).max()) <= Z_MAX else "FAIL",
    }


def persisted_quanta(m: Any, j: int) -> tuple[Any, Any]:
    """Beamlet ``j``: (sorted voxels, int64[B, nnz_j] per-batch quanta) of the persisted cells.

    ``quanta[b, k] = rint(batch_energy_mev[b, k] * n_{j,b} / QUANTUM_MEV)`` with ``n_{j,b} =
    n_j / B`` the histories of beamlet j in each batch (the writer requires ``n_j mod B == 0``).
    """
    from ionmc.transport.tally import QUANTUM_MEV

    s = m.column(j)
    hpb = int(m.histories_per_beamlet[j]) // int(m.n_batches)
    q = np.rint(m.batch_energy_mev[:, s] * hpb / QUANTUM_MEV).astype(np.int64)
    order = np.argsort(m.voxel[s], kind="stable")
    return m.voxel[s][order], q[:, order]


def par3_quanta_compare(ma: Any, mb: Any) -> dict[str, Any]:
    """Cell-by-cell comparison of the persisted int64 quanta on the sparse union of two bundles
    (a cell absent from one bundle is zero quanta there). Report-only (row PAR-3)."""
    if ma.batch_energy_mev is None or mb.batch_energy_mev is None:
        return {"verdict": "not computable", "reason": "per-batch values are not persisted"}
    if ma.n_beamlets != mb.n_beamlets or ma.n_batches != mb.n_batches:
        return {"verdict": "not computable", "reason": "beamlet or batch counts differ"}
    rows, cells, equal, max_d = [], 0, 0, 0
    for j in range(ma.n_beamlets):
        va, qa = persisted_quanta(ma, j)
        vb, qb = persisted_quanta(mb, j)
        u = np.union1d(va, vb)
        fa = np.zeros((qa.shape[0], u.size), dtype=np.int64)
        fb = np.zeros_like(fa)
        fa[:, np.searchsorted(u, va)] = qa
        fb[:, np.searchsorted(u, vb)] = qb
        d = np.abs(fa - fb)
        rows.append({"union": int(u.size), "only_a": int(np.setdiff1d(va, vb).size),
                     "only_b": int(np.setdiff1d(vb, va).size),
                     "equal_cells": int(np.sum(d == 0)),
                     "max_abs_delta_quanta": int(d.max()) if d.size else 0})  # fmt: skip
        cells += int(d.size)
        equal += int(np.sum(d == 0))
        max_d = max(max_d, rows[-1]["max_abs_delta_quanta"])
    return {"cells": cells, "equal_int64_cells": equal,
            "fraction_equal": (equal / cells) if cells else None,
            "max_abs_delta_quanta": max_d, "beamlets": rows}  # fmt: skip


def par3_report(a: Mapping[str, Any], b: Mapping[str, Any], pa: Path, pb: Path) -> dict[str, Any]:
    """Report-only PAR-3: the same-seed persisted integer quanta of two backends, cell by cell."""
    from ionmc import results
    from ionmc.influence import InfluenceMatrix

    ma, mb = (InfluenceMatrix.from_loaded(results.load(p)) for p in (pa, pb))
    return {"report_only": True, "gating": False, "same_seed": a["seed"] == b["seed"],
            "quanta": par3_quanta_compare(ma, mb)}  # fmt: skip


def cmd_compare(summaries: Sequence[Path], tier: str, out: Path | None = None) -> Path:
    sms = [json.loads(s.read_text(encoding="utf-8")) for s in summaries]
    main = [(s, sm) for s, sm in zip(summaries, sms, strict=True) if not sm.get("tag")]
    twins = [(s, sm) for s, sm in zip(summaries, sms, strict=True) if sm.get("tag")]
    ident = compare_identity_failures([sm for _, sm in main], tier)
    docs: list[dict[str, Any]] = []
    for s, sm in main:
        bound = summary_binding_failures(sm, o6._bundle_of(s))
        ident += [f"{s.name}: {f}" for f in bound]
        docs.append({} if bound else o6._load_doc(o6._bundle_of(s)))
    ordered = sorted(zip(main, docs, strict=True), key=lambda t: int(t[0][1]["r_index"]))
    verdict: dict[str, Any] = {"tier": tier}
    if ident:
        verdict.update({"verdict": "FAIL", "identity_failures": ident})
    else:
        verdict.update(compare_docs([d for _, d in ordered]))
    by_r = {int(sm["r_index"]): sm for _, sm in main if not ident}
    par: dict[str, Any] = {}
    if 0 in by_r and 2 in by_r:
        par["PAR-1"] = par_energy(by_r[0], by_r[2])
    if tier == "hr" and 2 in by_r and 3 in by_r:
        par["PAR-2"] = par_energy(by_r[2], by_r[3])
        for s, sm in twins:
            if sm["r_index"] == 3:
                p3 = next(p for p, m in main if m["r_index"] == 3)
                par["PAR-3"] = par3_report(by_r[3], sm, o6._bundle_of(p3), o6._bundle_of(s))
    verdict["par"] = par
    path = out or summaries[0].with_name(f"compare-{tier}.json")
    o6._dump(path, verdict)
    o6._result("CLI-5-LV" if tier == "lv" else "CLI-5-HR", verdict["verdict"] == "PASS", path)
    for row, rec in par.items():
        ok = rec.get("verdict", "PASS") == "PASS"
        o6._result(row + ("-LV" if tier == "lv" else "-HR"), ok, path)
    return path


# ---------------------------------------------------------------------------------------------
# coverage (UNC-2) and scaling (UNC-3)


def student_central_probability(level: float, nu: int) -> float:
    """P(|T_nu| <= level) by trapezoid quadrature of the Student-t density (numpy only)."""
    t = np.linspace(-level, level, 400001)
    logc = math.lgamma((nu + 1) / 2) - math.lgamma(nu / 2) - 0.5 * math.log(nu * math.pi)
    pdf = np.exp(logc - (nu + 1) / 2 * np.log1p(t * t / nu))
    return float(np.trapezoid(pdf, t))


def _column(m: Any, j: int) -> tuple[Any, ...]:
    sl = m.column(j)
    return m.voxel[sl], m.energy_mev[sl], m.energy_std_mev[sl]


def entry_sets(pilot: Any, n_batches: int) -> list[Any]:
    """Per beamlet the voxels of the pilot entries: defined, n_nonzero = B, relative std <= 0.05."""
    out = []
    for j in range(pilot.n_beamlets):
        sl = pilot.column(j)
        e, s = pilot.energy_mev[sl], pilot.energy_std_mev[sl]
        ok = pilot.defined[sl] & (pilot.n_nonzero_batches[sl] == n_batches) & (e > 0)
        ok &= s <= PILOT_REL_MAX * e
        out.append(pilot.voxel[sl][ok])
    return out


def lookup(m: Any, j: int, voxels: Any) -> tuple[Any, Any]:
    """Energy and standard error of beamlet ``j`` at ``voxels`` (absent entries are 0 and 0)."""
    vox, e, s = _column(m, j)
    if vox.size == 0:
        return np.zeros(len(voxels)), np.zeros(len(voxels))
    pos = np.minimum(np.searchsorted(vox, voxels), vox.size - 1)
    hit = vox[pos] == voxels
    return np.where(hit, e[pos], 0.0), np.where(hit, s[pos], 0.0)


def _criterion(
    cs: Mapping[int, np.ndarray], p: Mapping[int, float], margin: float
) -> dict[str, Any]:
    levels = {}
    for lv, c in cs.items():
        n = c.size
        sd = float(np.std(c, ddof=1)) if n > 1 else float("inf")
        thr = max(3.0 * sd / math.sqrt(n), margin) if n > 1 else float("inf")
        dev = abs(float(c.mean()) - p[lv]) if n else float("inf")
        levels[str(lv)] = {
            "mean_c": float(c.mean()) if n else None,
            "p": p[lv],
            "sd_c": sd,
            "deviation": dev,
            "threshold": thr,
            "pass": bool(n > 1 and dev <= thr),
        }
    return {"levels": levels, "pass": all(v["pass"] for v in levels.values())}


def coverage_stats(pilot: Any, a: Any, b: Any, margin: float = LEVEL_MARGIN) -> dict[str, Any]:
    """UNC-2 exactly as the plan row, with the power control (s scaled by 0.8 must fail)."""
    n_batches = int(pilot.n_batches)
    if not (a.n_batches == b.n_batches == n_batches) or not (
        pilot.n_beamlets == a.n_beamlets == b.n_beamlets
    ):
        return {"verdict": "FAIL", "reason": "pilot and replicas differ in B or J"}
    nu = 2 * (n_batches - 1)
    p = {1: student_central_probability(1.0, nu), 2: student_central_probability(2.0, nu)}
    sets = entry_sets(pilot, n_batches)
    z_by_beamlet: list[np.ndarray] = []
    excluded: list[int] = []
    for j, vox in enumerate(sets):
        ea, sa = lookup(a, j, vox)
        eb, sb = lookup(b, j, vox)
        den = np.sqrt(sa**2 + sb**2)
        ok = den > 0
        if vox.size == 0 or not ok.any():
            excluded.append(j)
            continue
        z_by_beamlet.append((ea[ok] - eb[ok]) / den[ok])

    def cov(scale: float) -> dict[int, np.ndarray]:
        return {
            lv: np.array([np.mean(np.abs(z / scale) <= lv) for z in z_by_beamlet]) for lv in (1, 2)
        }

    main = _criterion(cov(1.0), p, margin)
    control = _criterion(cov(POWER_SCALE), p, margin)  # s * 0.8 means z / 0.8
    if not z_by_beamlet:
        verdict = "FAIL"
    elif not main["pass"]:
        verdict = "FAIL"
    elif control["pass"]:
        verdict = "INCONCLUSIVE"  # the test has no power: a gating failure
    else:
        verdict = "PASS"
    return {
        "verdict": verdict, "nu": nu, "level_margin": margin, "J_used": len(z_by_beamlet),
        "excluded_beamlets": excluded, "entries_per_beamlet": [int(z.size) for z in z_by_beamlet],
        "criterion": main, "power_control": {"scale": POWER_SCALE, **control},
    }  # fmt: skip


def scaling_stats(pilot: Any, a: Any, b: Any) -> dict[str, Any]:
    """UNC-3: the median over the pilot entry set of s(b) / s(a) lies in [0.45, 0.55]."""
    sets = entry_sets(pilot, int(pilot.n_batches))
    ratios, excluded, per = [], [], []
    for j, vox in enumerate(sets):
        _, sa = lookup(a, j, vox)
        _, sb = lookup(b, j, vox)
        ok = (sa > 0) & (sb > 0)
        if not ok.any():
            excluded.append(j)
            continue
        r = sb[ok] / sa[ok]
        ratios.append(r)
        per.append(float(np.median(r)))
    if not ratios:
        return {"verdict": "FAIL", "reason": "no entries", "excluded_beamlets": excluded}
    med = float(np.median(np.concatenate(ratios)))
    lo, hi = SCALING_INTERVAL
    return {"verdict": "PASS" if lo <= med <= hi else "FAIL", "median_ratio": med,
            "interval": [lo, hi], "per_beamlet_median": per, "excluded_beamlets": excluded,
            "n_entries": int(sum(r.size for r in ratios))}  # fmt: skip


def _matrix(path: Path) -> Any:
    from ionmc import results
    from ionmc.influence import InfluenceMatrix

    bundle = o6._bundle_of(path) if path.name.endswith(".summary.json") else path
    return InfluenceMatrix.from_loaded(results.load(bundle))


def cmd_coverage(pilot: Path, a: Path, b: Path, margin: float, row: str, out: Path) -> Path:
    rec = coverage_stats(_matrix(pilot), _matrix(a), _matrix(b), margin)
    path = out or a.parent / f"coverage-{row}.json"
    o6._dump(path, rec)
    o6._result(row, rec["verdict"] == "PASS", path)
    return path


def cmd_scaling(pilot: Path, a: Path, b: Path, out: Path | None = None) -> Path:
    rec = scaling_stats(_matrix(pilot), _matrix(a), _matrix(b))
    path = out or a.parent / "scaling-UNC-3.json"
    o6._dump(path, rec)
    o6._result("UNC-3", rec["verdict"] == "PASS", path)
    return path


# ---------------------------------------------------------------------------------------------
# reproduce (PER-6) and clean-process (PER-2)


def _reproduce_child(bundle: Path, out: Path) -> int:
    from ionmc import configio, results
    from ionmc.simulation import Simulation

    doc = o6._load_doc(bundle)
    cfg = configio.from_dict(doc["requested"])
    persisted = doc["influence"]["batches"]["status"] == "persisted"
    results.save(Simulation(cfg).run(), out, persist_batches=persisted)
    return 0


def cmd_reproduce(bundle: Path, out: Path, cache_dir: Path, timeout: float = 3600.0) -> Path:
    from ionmc import results

    out.mkdir(parents=True, exist_ok=True)
    bundle = bundle.resolve()  # the child runs in ``out``: the original must be absolute
    name = f"{bundle.name}-repro"
    if (out / name).exists():
        raise SystemExit(f"{name} exists under --out: every run writes to a fresh path")
    code, dur = o6._child(
        [sys.executable, str(Path(__file__).resolve()), "_reproduce-child", "--bundle",
         str(bundle), "--out", name, "--cache-dir", str(cache_dir)],
        out, out, cache_dir, timeout,
    )  # fmt: skip
    verdict: dict[str, Any] = {"child_exit_code": code, "method": "configio.from_dict + API"}
    ok = False
    if code == 0:
        v = o6.reproduction_verdict(results.load(bundle).doc, results.load(out / name).doc)
        ok = bool(v.pop("ok"))
        verdict.update(v)
    verdict.update({"verdict": "PASS" if ok else "FAIL", "duration_s": round(dur, 3)})
    path = out / f"reproduce-{bundle.name}.json"
    o6._dump(path, verdict)
    o6._result("PER-6", ok, path)
    return path


def canonical_digest(bundle: Path) -> str:
    ns: dict[str, Any] = {}
    exec(CANON_SRC, ns)  # noqa: S102 - the one text also run by the clean child
    return str(ns["canon"](str(bundle)))


def cmd_clean_process(bundle: Path, out: Path | None = None, timeout: float = 1800.0) -> Path:
    bundle = bundle.resolve()
    log_dir = out or bundle.parent
    log = f"clean-{bundle.name}.log"
    (log_dir / "logs").mkdir(parents=True, exist_ok=True)
    (log_dir / "logs" / log).unlink(missing_ok=True)
    code, dur = o6._child(
        [sys.executable, "-I", "-c", CLEAN_CANON, o6._package_parent(), str(bundle)],
        bundle.parent, log_dir, bundle.parent, timeout, log,
    )  # fmt: skip
    text = (log_dir / "logs" / log).read_text(encoding="utf-8", errors="replace")
    lines = [ln.split()[1] for ln in text.splitlines() if ln.startswith("CANON ")]
    here = canonical_digest(bundle)
    ok = code == 0 and lines[-1:] == [here]
    path = bundle.parent / f"clean-process-{bundle.name}.json"
    o6._dump(path, {"child_exit_code": code, "canonical_sha256": here, "child_sha256": lines[-1:],
                    "verdict": "PASS" if ok else "FAIL", "duration_s": round(dur, 3)})  # fmt: skip
    o6._result("PER-2", ok, path)
    return path


# ---------------------------------------------------------------------------------------------
# MEM-1 on a device (HR) and PERF


def mem1_child_argv(out: Path, cache_dir: Path, backend: str) -> tuple[Path, list[str]]:
    """The MEM-1 child command. The child runs with ``out`` as its working directory, so every
    path it receives is ABSOLUTE (the V3-006 cwd lesson; the first HR part-2 attempt at dc6c8809,
    RUN-20261128T215257Z-ddd3488c, crashed writing a relative record path from that cwd)."""
    mem = (out / f"mem1-{backend}.json").resolve()
    argv = [sys.executable, str(Path(__file__).resolve()), "_mem1-child", "--backend", backend,
            "--out", str(mem), "--cache-dir", str(cache_dir.resolve())]  # fmt: skip
    return mem, argv


def _mem1_child(backend: str, out: Path, cache_dir: Path) -> int:
    """The allocation audit of row MEM-1 on ``backend`` (tiny R-INF, G in {1, 2, J})."""
    from ionmc import configio
    from ionmc.config import allocation_estimate, validate
    from ionmc.transport.alloc import record_allocations
    from ionmc.transport.run import run_transport

    with tempfile.TemporaryDirectory() as tmp:
        cfg_path = cases.write_config(3, 99, tmp, cache_dir, backend=backend, nj=60)
        cfg, _ = configio.load_toml(cfg_path)
    rows = []
    for g in (1, 2, len(cfg.source.beamlets)):
        c = dataclasses.replace(cfg, influence=dataclasses.replace(cfg.influence, group_size=g))
        eff = validate(c)
        with record_allocations() as rec:
            run_transport(eff)
        req = eff.requested
        n_vox = int(np.prod(req.scoring[0].shape))
        est = allocation_estimate(
            backend, req.run.n_batches, n_vox, 1, eff, eff.n_histories, req.run.chunk_histories,
            n_vox, g, [int(x) for x in req.source.offsets()],
        )  # fmt: skip
        rec.assert_freed()
        rows.append({"g": g, "peak_bytes": int(rec.peak_bytes), "estimate_bytes": int(est),
                     "ok": bool(rec.peak_bytes <= est <= 1.5 * rec.peak_bytes)})  # fmt: skip
    ok = all(r["ok"] for r in rows)
    out.parent.mkdir(parents=True, exist_ok=True)  # the record path is absolute (mem1_child_argv)
    o6._dump(out, {"backend": backend, "groups": rows, "verdict": "PASS" if ok else "FAIL"})
    return 0 if ok else 1


def _dir_bytes(p: Path) -> int:
    return sum(f.stat().st_size for f in p.rglob("*") if f.is_file())


def _gpu_name() -> str | None:
    try:
        res = subprocess.run(["nvidia-smi", "--query-gpu=name,driver_version",
                              "--format=csv,noheader"], capture_output=True, text=True,
                             timeout=30, check=False)  # fmt: skip
        return res.stdout.strip() or None
    except (OSError, subprocess.SubprocessError):
        return None


def _gpu_used_mib() -> int | None:
    """Device memory in use (nvidia-smi ``memory.used``), or None without a readable GPU."""
    try:
        res = subprocess.run(["nvidia-smi", "--query-gpu=memory.used",
                              "--format=csv,noheader,nounits"], capture_output=True, text=True,
                             timeout=10, check=False)  # fmt: skip
        return int(res.stdout.split()[0])
    except (OSError, subprocess.SubprocessError, ValueError, IndexError):
        return None


def _measured_child(argv: Sequence[str], cwd: Path, log: Path, cache_dir: Path, timeout: float,
                    extra_env: Mapping[str, str] | None = None) -> dict[str, Any]:  # fmt: skip
    """Run one child; its wall time, its own peak resident set (``wait4`` ``ru_maxrss``, KiB on
    Linux) and the peak of the sampled device memory in use (``nvidia-smi``, 0.25 s, minus the
    idle baseline; None without a GPU)."""
    env = {**o6._env(cache_dir), **(extra_env or {})}
    base = _gpu_used_mib()
    peak: list[int] = []
    stop = threading.Event()

    def sample() -> None:
        while not stop.wait(0.25):
            v = _gpu_used_mib()
            if v is not None:
                peak.append(v)

    t0 = time.perf_counter()
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "ab") as fh:
        proc = subprocess.Popen(list(argv), cwd=cwd, env=env, stdout=fh,  # noqa: S603
                                stderr=subprocess.STDOUT)  # fmt: skip
        timer = threading.Timer(timeout, proc.kill)
        timer.start()
        thread = threading.Thread(target=sample, daemon=True)
        thread.start()
        _, status, ru = os.wait4(proc.pid, 0)
        timer.cancel()
        stop.set()
        thread.join()
        proc.returncode = os.waitstatus_to_exitcode(status)
    return {"code": proc.returncode, "wall_s": time.perf_counter() - t0,
            "host_peak_mib": ru.ru_maxrss / 1024.0,
            "gpu_peak_mib": (max(max(peak) - base, 0) if peak and base is not None else None),
            "gpu_baseline_mib": base}  # fmt: skip


#: metrics that must be non-null in a PASSING PERF record (never a guess; a null is a FAIL)
REQUIRED_METRICS = (
    "wall_seconds", "histories_per_second", "cold_start_seconds", "compilation_seconds",
    "host_seconds", "gpu_kernel_seconds", "gpu_peak_mib", "host_peak_mib", "save_seconds",
    "bundle_bytes",
)  # fmt: skip
PERF_DEFINITIONS = {
    "wall_seconds": "externally measured process wall of the measured child (parent "
    "time.perf_counter() around Popen/wait4, interpreter start-up included)",
    "transport_seconds": "Simulation.run timings['transport'] (setup to end of the chunk loop)",
    "assembly_seconds": "Simulation.run timings['reduce'] (result assembly after transport)",
    "save_seconds": "the results.save call alone",
    "histories_per_second": "histories / wall_seconds (end-to-end wall throughput)",
    "transport_histories_per_second": "histories / transport_seconds (diagnostic)",
    "cold_start_seconds": "process wall of the cold child (fresh empty WARP_CACHE_PATH)",
    "compilation_seconds": "timings['compile'] of the COLD child (warp compile of a fresh cache); "
    "compilation_seconds_warm is the measured (warm) run's",
    "gpu_kernel_seconds": "CONTEXT_STATS['kernel_seconds']: sum of the CUDA-event (wp.Event, "
    "enable_timing) elapsed seconds of every transport launch (IONMC_WARP_KERNEL_TIMING=1)",
    "kernel_timing_method": "CONTEXT_STATS['kernel_timing_method']; a PERF row requires "
    "'cuda-events' ('cpu-synchronized-wall' is the cpu-device fallback)",
    "host_seconds": "external wall_seconds - gpu_kernel_seconds",
    "host_peak_mib": "wait4 ru_maxrss of the measured child",
    "gpu_peak_mib": "nvidia-smi memory.used sampled every 0.25 s minus the idle baseline",
}  # fmt: skip


def _perf_child(cfg: Path, out: Path, result_json: Path) -> int:
    """A PERF child: the configuration of ``ionmc run`` built and run through the API with explicit
    timers; writes ``result_json`` (the child's metrics) after the saved bundle loads cleanly."""
    from ionmc import configio, results
    from ionmc.simulation import Simulation
    from ionmc.transport import warp_driver

    loaded = configio.load_toml_full(cfg)
    configio.verify_datasets(loaded.config)
    sim = Simulation(loaded.config)
    result = sim.run()
    t0 = time.perf_counter()
    results.save(result, out, manifest=loaded.manifest,
                 persist_batches=loaded.output.persist_batches)  # fmt: skip
    save_s = time.perf_counter() - t0
    results.load(out)  # verified before the metrics are accepted (outside the timers)
    t = result.timings
    wall = time.perf_counter() - T_START
    kernel = warp_driver.CONTEXT_STATS.get("kernel_seconds")
    doc = {"wall_seconds": wall, "transport_seconds": t["transport"], "save_seconds": save_s,
           "assembly_seconds": t["reduce"], "compile_seconds": t["compile"],
           "gpu_kernel_seconds": kernel, "bundle_verified": True,
           "kernel_timing_method": warp_driver.CONTEXT_STATS.get("kernel_timing_method"),
           "timings": dict(t)}  # fmt: skip
    result_json.write_text(json.dumps(doc, sort_keys=True) + "\n", encoding="utf-8")
    return 0


def perf_metrics(
    child: Mapping[str, Any], meas: Mapping[str, Any], cold: Mapping[str, Any] | None,
    n_hist: int, bundle_bytes: int | None,
) -> dict[str, Any]:  # fmt: skip
    """The metrics of experiment/v3/performance.json of one measured run: ``child`` is the warm
    child's JSON, ``meas`` its ``_measured_child`` record, ``cold`` the cold child's record
    (``{"wall_s", "child"}``) or None when it failed. Unmeasurable values stay None with a reason
    in ``null_reasons`` (never a guess); definitions in ``definitions``."""
    transport = float(child["transport_seconds"])
    kernel = child.get("gpu_kernel_seconds")
    wall = float(meas["wall_s"])  # the external process wall (the child's own is diagnostic)
    m: dict[str, Any] = {
        "wall_seconds": round(wall, 3),
        "child_internal_wall_seconds": float(child["wall_seconds"]),
        "histories_per_second": n_hist / wall if wall > 0 else None,
        "transport_histories_per_second": n_hist / transport if transport > 0 else None,
        "kernel_timing_method": child.get("kernel_timing_method"),
        "cold_start_seconds": round(float(cold["wall_s"]), 3) if cold else None,
        "compilation_seconds": float(cold["child"]["compile_seconds"]) if cold else None,
        "compilation_seconds_warm": float(child["compile_seconds"]),
        "host_seconds": wall - float(kernel) if kernel is not None else None,
        "gpu_kernel_seconds": float(kernel) if kernel is not None else None,
        "gpu_peak_mib": meas.get("gpu_peak_mib"),
        "host_peak_mib": meas.get("host_peak_mib"),
        "transport_seconds": transport,
        "assembly_seconds": float(child["assembly_seconds"]),
        "save_seconds": float(child["save_seconds"]),
        "bundle_bytes": bundle_bytes,
    }
    reasons = {
        "cold_start_seconds": "the cold-start child failed",
        "compilation_seconds": "the cold-start child failed",
        "gpu_kernel_seconds": "no synchronised kernel timing was recorded",
        "host_seconds": "no synchronised kernel timing was recorded",
        "gpu_peak_mib": "no readable GPU (nvidia-smi) for this run",
        "host_peak_mib": "no wait4 resident-set measurement",
        "histories_per_second": "the external wall is not positive",
        "transport_histories_per_second": "transport_seconds is not positive",
        "kernel_timing_method": "no kernel timing method was recorded",
        "bundle_bytes": "no bundle was written",
    }  # fmt: skip
    m["null_reasons"] = {k: r for k, r in reasons.items() if m.get(k) is None}
    m["definitions"] = PERF_DEFINITIONS
    return m


def perf_missing(rec: Mapping[str, Any]) -> list[str]:
    """Why a PERF record cannot PASS (empty iff it can): failed children, an unverified bundle
    or any null required metric."""
    bad: list[str] = []
    if rec.get("exit_code") != 0:
        bad.append("measured child failed")
    if rec.get("cold_exit_code") != 0:
        bad.append("cold child failed")
    if not rec.get("bundle_verified"):
        bad.append("bundle not verified")
    m = rec.get("metrics") or {}
    bad += [f"null metric {k}" for k in REQUIRED_METRICS if m.get(k) is None]
    if m.get("kernel_timing_method") != "cuda-events":
        bad.append(f"kernel timing method {m.get('kernel_timing_method')!r} is not 'cuda-events'")
    return bad


def _entry_count(path: Path) -> int:
    """Number of entries (files and directories, recursively) under ``path``."""
    return sum(1 for _ in Path(path).rglob("*"))


def perf_case(k: int, out: Path, cache_dir: Path, timeout: float = 5400.0,
              partial: bool = False) -> Path:  # fmt: skip
    """One r = 9 PERF run: a recorded measurement (rows PERF-1, PERF-2). A cold-start child (fresh
    process, empty Warp kernel cache) precedes the measured run; both are driver-internal Python
    children (``_perf-child``) so every metric is measured, see ``PERF_DEFINITIONS``."""
    repeat, mode = cases.perf_decode(k)
    j, nb, g = cases.PERF_MODES[mode]
    path = Path(out) / f"perf-r9k{k}.json"
    name = f"r9k{k}"
    cases.write_config(9, k, out / "cfg", cache_dir, name=name)

    def child_argv(tag: str) -> list[str]:
        return [sys.executable, str(Path(__file__).resolve()), "_perf-child", "--cfg",
                f"cfg/{name}.toml", "--out", tag, "--result", f"{tag}.perf.json"]  # fmt: skip

    kt = {"IONMC_WARP_KERNEL_TIMING": "1"}
    cold_dir = Path(tempfile.mkdtemp(prefix=f"warp-cold-{name}-", dir=out))
    cold_before = _entry_count(cold_dir)
    if cold_before != 0:  # a non-empty directory is never a cold cache: do not launch
        cold = {"code": 1, "wall_s": 0.0}
        cold_after = cold_before
    else:
        cold = _measured_child(child_argv(f"{name}-cold"), out, out / "logs" / f"{name}-cold.log",
                               cache_dir, timeout, {**kt, "WARP_CACHE_PATH": str(cold_dir)})  # fmt: skip # noqa: E501
        cold_after = _entry_count(cold_dir)
        if cold["code"] == 0 and cold_after == 0:  # nothing compiled there: not a cold run
            cold = {**cold, "code": 1}
    cold_info = {"path": cold_dir.name, "entries_before": cold_before, "entries_after": cold_after}
    shutil.rmtree(cold_dir, ignore_errors=True)
    shutil.rmtree(out / f"{name}-cold", ignore_errors=True)
    cold_file = out / f"{name}-cold.perf.json"
    cold_child = (json.loads(cold_file.read_text(encoding="utf-8"))
                  if cold["code"] == 0 and cold_file.is_file() else None)  # fmt: skip
    meas = _measured_child(child_argv(name), out, out / "logs" / f"{name}.log", cache_dir,
                           timeout, kt)  # fmt: skip
    code, wall = meas["code"], meas["wall_s"]
    rec: dict[str, Any] = {
        "label": PERF_LABEL + (" (partial: fewer than the evidence repeats)" if partial else ""),
        "partial": partial,
        "r": 9,
        "k": k,
        "repeat": repeat,
        "mode": mode,
        "n_beamlets": j,
        "n_batches": nb,
        "group_size": g or "auto",
        "histories_per_beamlet": 10000,
        "exit_code": code,
        "cold_exit_code": cold["code"] if cold_child else (cold["code"] or 1),
        "cold_cache": cold_info,
        "wall_s": round(wall, 3),
        "gpu": _gpu_name(),
        "gating": False,
        "host_peak_mib": round(meas["host_peak_mib"], 1),
        "gpu_peak_mib": meas["gpu_peak_mib"],
        "gpu_peak_source": "nvidia-smi memory.used sampled every 0.25 s minus the idle baseline "
        f"({meas['gpu_baseline_mib']} MiB); host peak: wait4 ru_maxrss of the child",
    }
    bundle = out / name
    child_file = out / f"{name}.perf.json"
    if code == 0 and (bundle / "result.json").is_file() and child_file.is_file():
        child = json.loads(child_file.read_text(encoding="utf-8"))
        doc = o6._load_doc(bundle)
        rec["bundle_verified"] = bool(child.get("bundle_verified"))
        rec["timings_s"] = doc["run"].get("timings")
        cold_rec = {"wall_s": cold["wall_s"], "child": cold_child} if cold_child else None
        rec["metrics"] = perf_metrics(child, meas, cold_rec, j * 10000, _dir_bytes(bundle))
        rec["bundle_bytes"] = _dir_bytes(bundle)
        rec["scoring_pieces"] = doc["effective"].get("scoring_pieces")
        rec["influence_nnz"] = doc.get("influence", {}).get("nnz")
        rec["code"] = build_summary(bundle, 9, k, "", {"run": code}, {"run": wall}).get("code")
        if repeat == 0:  # one tier-1 verify per mode; later repeats are timing-only
            vc, vd = o6._child(
                [sys.executable, "-I", "-c", o6.CLEAN_MAIN, o6._package_parent(), "verify", name],
                out, out, cache_dir, timeout)  # fmt: skip
            rec["verify_exit_code"], rec["verify_s"] = vc, round(vd, 3)
        else:  # keep result.json and the code block (provenance); drop only the arrays
            for f in bundle.rglob("*.npz"):
                f.unlink()
    rec["missing"] = perf_missing(rec)
    text = json.dumps(rec, indent=1, sort_keys=True) + "\n"
    o6.check_summary_text(text, _p_values(out, cache_dir))
    path.write_text(text, encoding="utf-8")
    o6._result(f"PERF-r9k{k}", not rec["missing"], path)
    return path


# ---------------------------------------------------------------------------------------------
# host

HOST_PART1 = (
    (3, 0, "", {}), (0, 0, "", {}), (1, 0, "", {}), (2, 0, "", {}),
    (3, 0, "-cpu", {"backend": "warp-cpu"}),  # same seed on warp-cpu (PAR-3)
    (10, 0, "", {}), (4, 0, "", {}), (5, 0, "", {}), (5, 1, "", {}), (5, 2, "", {}),
)  # fmt: skip

#: the fixed expected rows of each host part (a missing row is a failure)
EXPECTED_PART1 = (
    *(f"RUN-r{r}k{k}{tag}" for r, k, tag, _ in HOST_PART1),
    "CLI-5-HR", "PAR-1-HR", "PAR-2-HR", "PAR-3-HR", "UNC-2-HR", "PAR-2-COV", "PROV-7",
    "CLEAN-r0k0", "CLEAN-r1k0", "CLEAN-r3k0", "CLI-4-HR",
)  # fmt: skip
EXPECTED_PART2 = ("CAP-1-HR", "REG-1-HR", "A9-HR", "MEM-1-HR")


def expected_part3(repeats: int) -> tuple[str, ...]:
    return tuple(f"PERF-r9k{repeat * 10 + mode}" for repeat in range(repeats)
                 for mode in cases.PERF_MODES)  # fmt: skip


def _row(rows: dict[str, dict[str, Any]], name: str, fn: Any) -> None:
    """Run ``fn() -> (ok, detail)``; any failure, exception or SystemExit is a FAIL row."""
    try:
        ok, detail = fn()
    except (Exception, SystemExit) as exc:  # noqa: BLE001 - recorded, never swallowed silently
        ok, detail = False, {"error": f"{type(exc).__name__}: {exc}"[:300]}
    rows[name] = {"outcome": "PASS" if ok else "FAIL", **detail}


def _verdict_of(path: Path, key: str | None = None) -> tuple[bool, dict[str, Any]]:
    rec = json.loads(path.read_text(encoding="utf-8"))
    if key is not None:
        rec = rec["par"][key]
    v = rec.get("verdict", "PASS")  # PAR-3 is report-only: no verdict key means recorded
    return v == "PASS", {"verdict": v, "file": path.name}


def _run_ok(path: Path) -> tuple[bool, dict[str, Any]]:
    sm = json.loads(path.read_text(encoding="utf-8"))
    ok = all(c == 0 for c in sm["exit_codes"].values()) and "bundle_error" not in sm
    return ok, {"exit_codes": sm["exit_codes"], "file": path.name}


def _pytest_row(row: str, targets: list[str], out: Path, cache_dir: Path) -> bool:
    code, ok, counts = o6._pytest(targets, row, out, cache_dir, 3000)
    rec = out / f"pytest-{row}.json"
    o6._dump(rec, {"targets": targets, "exit_code": code, "counts": counts, "zero_skip_ok": ok})
    o6._result(row, ok, rec)
    return ok


def a9_persisted(out: Path) -> dict[str, str] | None:
    """The persisted backend and device the A9-HR test printed (read from the loaded bundle)."""
    try:
        text = (out / "logs" / "pytest-A9_HR.log").read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    hits = re.findall(r"A9-PERSISTED (\w+) backend=(\S+) device='([^']*)'", text)
    if not hits:
        return None
    return {"backend": hits[-1][1], "device": hits[-1][2], "bundles": str(len(hits))}


def host_part1(out: Path, cache_dir: Path, sha: str, tree_oid: str,
               rows: dict[str, dict[str, Any]]) -> dict[str, Any]:  # fmt: skip
    paths: dict[str, Path] = {}
    for r, k, tag, kw in HOST_PART1:
        key = f"r{r}k{k}{tag}"

        def one(r: int = r, k: int = k, tag: str = tag, kw: dict[str, Any] = kw,
                key: str = key) -> tuple[bool, dict[str, Any]]:  # fmt: skip
            paths[key] = run_case(r, k, out, cache_dir, tag=tag, **kw)
            return _run_ok(paths[key])

        _row(rows, f"RUN-{key}", one)
    have = lambda *ks: all(x in paths for x in ks)  # noqa: E731
    cmp_path: list[Path] = []

    def compare() -> tuple[bool, dict[str, Any]]:
        main = [paths[f"r{r}k0"] for r in (0, 1, 2, 3)]
        cmp_path.append(cmd_compare([*main, paths["r3k0-cpu"]], "hr", out / "compare-hr.json"))
        return _verdict_of(cmp_path[0])

    if have("r0k0", "r1k0", "r2k0", "r3k0", "r3k0-cpu"):
        _row(rows, "CLI-5-HR", compare)
    for row in ("PAR-1-HR", "PAR-2-HR", "PAR-3-HR"):
        if cmp_path:
            _row(rows, row, lambda row=row: _verdict_of(cmp_path[0], row[:5]))
    if have("r5k0", "r5k1", "r5k2"):
        _row(rows, "UNC-2-HR", lambda: _verdict_of(cmd_coverage(
            paths["r5k2"], paths["r5k0"], paths["r5k1"], LEVEL_MARGIN, "UNC-2-HR",
            out / "coverage-UNC-2-HR.json")))  # fmt: skip
    if have("r4k0", "r5k0", "r5k2"):
        _row(rows, "PAR-2-COV", lambda: _verdict_of(cmd_coverage(
            paths["r5k2"], paths["r4k0"], paths["r5k0"], LEVEL_MARGIN, "PAR-2-COV",
            out / "coverage-PAR-2.json")))  # fmt: skip
    if have("r3k0"):
        _row(rows, "PROV-7", lambda: _verdict_of(o6.cmd_prov7(
            paths["r3k0"], sha, tree_oid, out / "prov7.json")))  # fmt: skip
    for key in ("r0k0", "r1k0", "r3k0"):
        if key in paths:
            _row(rows, f"CLEAN-{key}", lambda key=key: _verdict_of(
                cmd_clean_process(o6._bundle_of(paths[key]), out)))  # fmt: skip
    if have("r10k0"):

        def cli4() -> tuple[bool, dict[str, Any]]:
            c = json.loads(paths["r10k0"].read_text(encoding="utf-8"))
            ok = bool(c["exit_codes"]) and all(v == 0 for v in c["exit_codes"].values())
            o6._result("CLI-4-HR", ok, paths["r10k0"])
            return ok, {"exit_codes": c["exit_codes"]}

        _row(rows, "CLI-4-HR", cli4)
    return {"cases": {n: p.name for n, p in paths.items()}}


def host_part2(out: Path, cache_dir: Path, rows: dict[str, dict[str, Any]]) -> dict[str, Any]:
    def py(row: str, targets: list[str]) -> tuple[bool, dict[str, Any]]:
        return _pytest_row(row, targets, out, cache_dir), {"zero_skip_rule": True}

    _row(rows, "CAP-1-HR", lambda: py("CAP-1-HR", [CONTRACT]))
    _row(rows, "REG-1-HR", lambda: py("REG-1-HR", [o6.TRACE_TEST, *o6.REG1_TESTS]))

    def a9() -> tuple[bool, dict[str, Any]]:
        ok, d = py("A9-HR", list(HIGH_CROSSING))  # the warp-cuda control
        persisted = a9_persisted(out)
        d["persisted"] = persisted  # read from the LOADED bundle by the test
        return ok and persisted is not None and persisted["backend"] == "warp-cuda", d

    _row(rows, "A9-HR", a9)

    def mem1() -> tuple[bool, dict[str, Any]]:
        mem, argv = mem1_child_argv(out, cache_dir, "warp-cuda")
        code, _ = o6._child(argv, out, out, cache_dir, 1800, "mem1-cuda.log")
        o6._result("MEM-1-HR", code == 0, mem)
        return code == 0, {"exit_code": code, "record": mem.name}  # name only (no path, P)

    _row(rows, "MEM-1-HR", mem1)
    return {}


def host_part3(out: Path, cache_dir: Path, repeats: int, rows: dict[str, dict[str, Any]],
               partial: bool = False) -> dict[str, Any]:  # fmt: skip
    done = []
    for rep in range(repeats):
        for mode in cases.PERF_MODES:
            k = cases.perf_k(rep, mode)

            def one(k: int = k) -> tuple[bool, dict[str, Any]]:
                p = perf_case(k, out, cache_dir, partial=partial)
                rec = json.loads(p.read_text(encoding="utf-8"))
                done.append(p.name)
                return not rec["missing"], {"file": p.name, "missing": rec["missing"]}

            _row(rows, f"PERF-r9k{k}", one)
    return {"perf_records": done, "label": PERF_LABEL + (" (partial)" if partial else "")}


def host_outcome(rows: Mapping[str, Mapping[str, Any]], expected: Sequence[str]) -> list[str]:
    """Every failed or missing expected row (empty iff the host part passed)."""
    return [f"{n}: {rows[n]['outcome'] if n in rows else 'MISSING'}" for n in expected
            if n not in rows or rows[n]["outcome"] != "PASS"]  # fmt: skip


def cmd_host(out: Path, cache_dir: Path, sha: str, tree_oid: str | None, part: str,
             repeats: int, allow_partial: bool = False) -> Path:  # fmt: skip
    if not tree_oid:
        raise SystemExit("host needs a non-empty --tree-oid")
    if repeats < 1:
        raise SystemExit("--repeats must be at least 1")
    partial = repeats != cases.PERF_REPEATS
    if partial and not allow_partial and part in ("3", "all"):
        raise SystemExit(f"the evidence setting is exactly --repeats {cases.PERF_REPEATS}; "
                         "fewer needs --allow-partial (the record is then labelled partial)")  # noqa: E501 # fmt: skip
    o6._EXTRA_ENV.update({"IONMC_REQUIRE_DATA": "1", "IONMC_LV_TIER": "1"})
    out.mkdir(parents=True, exist_ok=True)
    rows: dict[str, dict[str, Any]] = {}
    expected: list[str] = []
    rec: dict[str, Any] = {"schema": "ionmc.inf7-host-summary/1", "sha": sha, "part": part,
                           "tree_oid": tree_oid, "gpu": _gpu_name(),
                           "partial": partial and part in ("3", "all")}  # fmt: skip
    if part in ("1", "all"):
        rec["part1"] = host_part1(out, cache_dir, sha, tree_oid, rows)
        expected += EXPECTED_PART1
    if part in ("2", "all"):
        rec["part2"] = host_part2(out, cache_dir, rows)
        expected += EXPECTED_PART2
    if part in ("3", "all"):
        rec["part3"] = host_part3(out, cache_dir, repeats, rows, partial)
        expected += expected_part3(repeats)
    failures = host_outcome(rows, expected)
    verdict = (
        "FAIL" if failures else ("PARTIAL" if rec["partial"] else "PASS")
    )  # never PASS if partial
    rec.update({"expected_rows": expected, "rows": rows, "failures": failures,
                "verdict": verdict})  # fmt: skip
    path = out / ("host-summary.json" if part == "all" else f"host-summary-part{part}.json")
    text = json.dumps(rec, indent=1, sort_keys=True) + "\n"
    o6.check_summary_text(text, _p_values(out, cache_dir))
    path.write_text(text, encoding="utf-8")
    if verdict == "PARTIAL":  # recorded rows only: never a PASS (exit code 3)
        print(f"RESULT HOST-{part.upper()} PARTIAL {path}", flush=True)
        raise SystemExit(3)
    o6._result("HOST-" + part.upper(), not failures, path)
    if failures:
        raise SystemExit(1)
    return path


# ---------------------------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="inf7_run", description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    r = sub.add_parser("run")
    r.add_argument("--r", type=int, required=True)
    r.add_argument("--k", type=int, default=0)
    r.add_argument("--out", required=True)
    r.add_argument("--cache-dir", required=True)
    r.add_argument("--backend-override")
    r.add_argument("--precision-override")
    r.add_argument("--tag", default="")
    c = sub.add_parser("compare")
    c.add_argument("--summaries", nargs="+", required=True)
    c.add_argument("--tier", choices=["hr", "lv"], default="lv")
    cv = sub.add_parser("coverage")
    for n in ("--pilot", "--a", "--b"):
        cv.add_argument(n, required=True)
    cv.add_argument("--level-margin", type=float, default=LEVEL_MARGIN)
    cv.add_argument("--row", default="UNC-2")
    cv.add_argument("--out")
    sc = sub.add_parser("scaling")
    for n in ("--pilot", "--a", "--b"):
        sc.add_argument(n, required=True)
    q = sub.add_parser("reproduce")
    q.add_argument("--bundle", required=True)
    q.add_argument("--out", required=True)
    q.add_argument("--cache-dir", required=True)
    cp = sub.add_parser("clean-process")
    cp.add_argument("--bundle", required=True)
    h = sub.add_parser("host")
    h.add_argument("--out", required=True)
    h.add_argument("--cache-dir", required=True)
    h.add_argument("--sha", required=True)
    h.add_argument("--tree-oid", required=True)
    h.add_argument("--part", choices=["1", "2", "3", "all"], default="all")
    h.add_argument("--repeats", type=int, default=cases.PERF_REPEATS)
    h.add_argument("--allow-partial", action="store_true")
    rc = sub.add_parser("_reproduce-child")
    rc.add_argument("--bundle", required=True)
    rc.add_argument("--out", required=True)
    rc.add_argument("--cache-dir", required=True)
    pc = sub.add_parser("_perf-child")
    pc.add_argument("--cfg", required=True)
    pc.add_argument("--out", required=True)
    pc.add_argument("--result", required=True)
    mc = sub.add_parser("_mem1-child")
    mc.add_argument("--backend", required=True)
    mc.add_argument("--out", required=True)
    mc.add_argument("--cache-dir", required=True)
    return p


def main(argv: Sequence[str] | None = None) -> int:
    a = build_parser().parse_args(argv)
    if a.command == "run":
        run_case(a.r, a.k, Path(a.out), Path(a.cache_dir), backend=a.backend_override,
                 precision=a.precision_override, tag=a.tag)  # fmt: skip
    elif a.command == "compare":
        cmd_compare([Path(s) for s in a.summaries], a.tier)
    elif a.command == "coverage":
        cmd_coverage(
            Path(a.pilot),
            Path(a.a),
            Path(a.b),
            a.level_margin,
            a.row,
            Path(a.out) if a.out else Path(a.a).parent / f"coverage-{a.row}.json",
        )
    elif a.command == "scaling":
        cmd_scaling(Path(a.pilot), Path(a.a), Path(a.b))
    elif a.command == "reproduce":
        cmd_reproduce(Path(a.bundle), Path(a.out), Path(a.cache_dir))
    elif a.command == "clean-process":
        cmd_clean_process(Path(a.bundle))
    elif a.command == "host":
        cmd_host(
            Path(a.out), Path(a.cache_dir), a.sha, a.tree_oid, a.part, a.repeats, a.allow_partial
        )
    elif a.command == "_reproduce-child":
        return _reproduce_child(Path(a.bundle), Path(a.out))
    elif a.command == "_perf-child":
        return _perf_child(Path(a.cfg), Path(a.out), Path(a.result))
    else:
        return _mem1_child(a.backend, Path(a.out), Path(a.cache_dir))
    return 0


if __name__ == "__main__":
    sys.exit(main())
