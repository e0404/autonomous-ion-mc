"""V3-009 Phase-B2 diagnostics D1-D4 and the trigger summary (plan amendment A-11, items (3), (5), (6)).

Subcommands (each ``--out validation/results/nuclear/v3-009/b2``; schema ``ionmc-v3009-b2-diag-1``):

- ``d1``: H1 (event generator and table): exact table expectation, sum rules (DEFECT STOP),
  continuity, MC check (20 000 events at 9 nodes), the report-only alpha/p values of 12C (S1, not
  like-for-like: no T_mid cut is possible on the energy-integrated data) and the report-only S4
  Table XI candidate categories of 16O.  D1 is NOT_EVALUABLE for every projectile (A-11 (3)).
- ``d2``: H2 (local booking; fast Z = 1 and theta_rms,win), report-only for 12C; NOT_EVALUABLE for
  every projectile (A-11 (3), review correction 2).
- ``d3b`` / ``d3c`` / ``d3``: H3 model sigma(Z_F) against S3 (large acceptance) and S4 Table VII;
  the D3(c) calibration self-check (DEFECT STOP).  All write ``d3.json`` (sections merged).
- ``d4``: H4 sigma_R / sigma_eff / sigma_mc / sigma_cc interval / Delta Z = 0 share against S3 and
  S4 Table III sigma_cc; ordering check sigma_R >= sigma_mc >= sigma_cc at every table node.
- ``triggers``: per (hypothesis, projectile) outcome and the hypothesis status of item (6)
  (NOT_EVALUABLE for every projectile -> UNDETERMINED, never "not fired").

- ``d3a``: ingests the blind D3(a) audit and the QUAL-6 reproduction result into ``d3a.json``
  (A-11 clarification 2 (2)); ``triggers`` folds it into H3.
- ``seeds``: the b2diag seed ledger with the SEED-1-style collision guard.

The table is loaded by ``NuclearIonTable.load`` with the campaign-2 id of ``v3009_driver.py``
(imported read-only).  No ``src/ionmc`` change.  Every subcommand refuses a tree that is dirty outside
the B2 record set (exit 2), so that all records of one evaluation are generated at one committed
code_sha in the order seeds -> d1 -> d2 -> d3 -> d4 -> d3a -> triggers (A-11 clarification 2 (1)).
Not a clinical claim.
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import importlib.util
import json
import math
import os
import re
import subprocess
import sys
import types
from collections.abc import Callable, Collection, Iterable, Mapping, Sequence
from pathlib import Path
from typing import Any

if __name__ == "__main__":  # the data cache lives under the worktree, as for the driver
    _root = Path(__file__).resolve().parents[3]
    os.environ["IONMC_CACHE_DIR"] = str(_root / ".ionmc-cache" / "ionmc-data")
    os.environ["IONMC_REQUIRE_DATA"] = "1"

import numpy as np  # noqa: E402

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SELF_REL = "validation/scripts/nuclear/v3009_b2.py"
DRIVER_REL = "validation/scripts/nuclear/v3009_driver.py"
PLAN_REL = "validation/plans/v3-009-acceptance.md"
B2_REL = "validation/results/nuclear/v3-009/b2"
DATA_REL = B2_REL + "/data"
SCHEMA = "ionmc-v3009-b2-diag-1"
FOOTER = "Not a clinical claim."
RULE_HEADER = "**[2026-12-19, A-11:"
RULE_LAST_ITEM = "(9) **"


def load_driver() -> Any:
    """``v3009_driver.py`` imported READ-ONLY by path (never edited, never copied)."""
    if "v3009_driver" in sys.modules:
        return sys.modules["v3009_driver"]
    spec = importlib.util.spec_from_file_location("v3009_driver", HERE / "v3009_driver.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_driver"] = mod
    spec.loader.exec_module(mod)
    return mod


D = load_driver()
TABLE_ID: str = D.EVIDENCE_TABLE_ID

# --- frozen A-11 numbers ------------------------------------------------------------------------
SEED_FAMILY = "b2diag"
SEED_BASE = 30092000
N_EVENTS = 20_000  # D1(d) / D2(ii) events per node
MC_K_SE = 4.0
SELF_CHECK_TOL = 1e-9
ORDER_TOL = 1e-9  # relative tolerance of the ordering check (rounding only)
M_U_MEV = 931.494  # the constant of the A-7(iv) T_mid formula (gen_v3009_topas_bundles.py)
PROJ: dict[str, tuple[int, int]] = {"He": (2, 4), "C": (6, 12), "O": (8, 16)}
PROJ_NAME = {"4He": "He", "12C": "C", "16O": "O"}
TARGETS = ("H", "C", "O")  # water constituents; only these nodes count
CALIBRATED = {"He": True, "C": True, "O": False}  # frozen P-DATA projectile switch
# section B.4 numbers (verbatim, plan lines 46-53): (calibrated, uncalibrated)
BUILD_Z_12 = (0.25, 0.40)
BUILD_Z_3UP = (0.40, 0.50)
THIN = (0.35, 0.50)
LAT_FRAG = 0.30
ATT = 0.06
D1_ENERGIES = (150.0, 250.0, 400.0)
# S1 Table II/IV: tabulated window and per-isotope thresholds [MeV, as printed]
S1_WINDOW_DEG = (4.0, 39.0)
S1_THRESH_MEV = {"p": 4.0, "d": 5.2, "t": 6.1, "3He": 14.2, "4He": 16.0}
SPECIES_ZA = {"n": (0, 1), "p": (1, 1), "d": (1, 2), "t": (1, 3), "3He": (2, 3), "4He": (2, 4)}
COUNT_ORDER = ("n", "p", "d", "t", "3He", "4He")  # part_counts last axis (n, p, d, t, 3He, alpha)
# S3 large-acceptance (7.3 deg) category -> leading fragment Z_F (12C; Z_F >= Z_P / 2 = 3)
S3_LARGE_DEG = 7.3
S3_CATEGORY_ZF = {"5": 5, "Leading Be (sum)": 4, "Li (estimated)": 3}
# S4 Table XI category -> the information-only model candidate category (D1-16O, report-only)
S4_XI_NEAREST = {
    "one_he_no_z_ge3": "2",
    "two_he_no_z_ge3": "3 or 2 He coin.",
    "three_plus_he": "3 He coin.",
    "leading_z3_no_z_ge4": "3 or 2 He coin.",
    "leading_z4": "4",
    "no_z_ge2": "1",
}
# S4 16O H-target rows are RESERVED (A-11 R4 split): no model value at 16O + H at an S4 energy
S4_ENERGIES = (290.0, 400.0, 600.0, 1000.0, 375.0, 578.0, 980.0)
# acquisitions (A-11 item (2) F0 table): S-id -> (acquisition id, sha256 prefix as frozen)
ACQUISITIONS = {
    "S1": ("8d231400cb694a10b4f28c92d8069310", "a35073d4"),
    "S2": ("721257626467499a8b126edde58de0aa", "53fb966f"),
    "S3": ("3ef298d77caf421cb66e919249c76053", "043f598f"),
    "S4": ("3edcf4504c4146c994e4b772d2faff13", "ec18b11e"),
}
HYPOTHESES = ("H1", "H2", "H3", "H4", "H5")
NOT_LFL = "not like-for-like"


class DefectStop(RuntimeError):
    """A-11 item (6) DEFECT STOP (sum rules, D3(c)): an implementation finding, never a trigger."""


# --- strict JSON, hashes, git gate -------------------------------------------------------------
def _finite_or_none(x: Any) -> Any:
    if isinstance(x, Mapping):
        return {str(k): _finite_or_none(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_finite_or_none(v) for v in x]
    if isinstance(x, np.ndarray):
        return _finite_or_none(x.tolist())
    if isinstance(x, np.generic):
        return _finite_or_none(x.item())
    if isinstance(x, float) and not math.isfinite(x):
        return None
    return x


def dumps(obj: Any) -> str:
    """Strict JSON: indent 2, sorted keys, NaN / inf -> null, one trailing newline."""
    return json.dumps(_finite_or_none(obj), indent=2, sort_keys=True, allow_nan=False) + "\n"


def write_json(path: Path, obj: Any) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(dumps(obj), encoding="utf-8")
    return path


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def rule_text(plan_text: str) -> str:
    """The A-11 text from its header line to the end of item (9) (the first line ending with
    ``Not a clinical claim.`` at or after the item (9) line), joined by newlines plus one final
    newline."""
    lines = plan_text.splitlines()
    starts = [i for i, ln in enumerate(lines) if ln.startswith(RULE_HEADER)]
    if len(starts) != 1:
        raise SystemExit(f"refused: the A-11 header occurs {len(starts)} times in the plan")
    a = starts[0]
    nine = next((i for i in range(a, len(lines)) if lines[i].startswith(RULE_LAST_ITEM)), None)
    if nine is None:
        raise SystemExit("refused: A-11 item (9) not found")
    end = next((i for i in range(nine, len(lines)) if lines[i].rstrip().endswith(FOOTER)), None)
    if end is None:
        raise SystemExit("refused: the end of A-11 item (9) not found")
    return "\n".join(lines[a : end + 1]) + "\n"


def rule_text_sha256(plan_path: Path | None = None) -> str:
    p = plan_path or ROOT / PLAN_REL
    return sha256_bytes(rule_text(p.read_text(encoding="utf-8")).encode("utf-8"))


def scripts_tree_sha256() -> str:
    """sha256 over the bytes of this script and the driver, concatenated in sorted path order."""
    h = hashlib.sha256()
    for rel in sorted((SELF_REL, DRIVER_REL)):
        h.update((ROOT / rel).read_bytes())
    return h.hexdigest()


RECORD_NAMES = ("seed-ledger.json", "d1.json", "d2.json", "d3.json", "d3a.json", "d4.json",
                "a12.json", "a12-replication.json", "d5a.json", "d5a-2.json", "d5.json", "d5-collect-run.json", "triggers.json")  # fmt: skip
"""A-11 clarification 2 (1): the B2 record set, the only paths a D subcommand tolerates dirty."""


def _git(*args: str) -> str:
    """git in ``ROOT`` (the module's worktree; the driver helpers are bound to the driver's own
    root, which a temporary test repository cannot replace)."""
    r = subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=False)
    if r.returncode != 0:
        raise SystemExit(f"refused: git {' '.join(args)} failed: {r.stderr.strip()}")
    return r.stdout


def parse_porcelain_z(out: str) -> list[tuple[str, tuple[str, ...]]]:
    """``git status --porcelain=v1 -z`` entries as (XY, paths).  Entries are NUL-delimited; for a
    rename / copy (R or C in X or Y) the NEXT field is the original path.  `` -> `` is plain path
    text."""
    fields = out.split("\0")
    res: list[tuple[str, tuple[str, ...]]] = []
    i = 0
    while i < len(fields):
        f = fields[i]
        i += 1
        if not f:
            continue
        xy, path = f[:2], f[3:]
        if "R" in xy or "C" in xy:
            if i >= len(fields) or not fields[i]:
                raise SystemExit("refused: malformed git status -z rename entry")
            res.append((xy, (path, fields[i])))
            i += 1
        else:
            res.append((xy, (path,)))
    return res


def git_status_entries() -> list[tuple[str, tuple[str, ...]]]:
    return parse_porcelain_z(_git("status", "--porcelain=v1", "-z", "--untracked-files=all"))


def require_clean_tree() -> None:
    """Exit 2 unless the tree is clean EXCEPT for the B2 record set (A-11 clarification 2 (1)):
    ``RECORD_NAMES`` under the b2 results directory, untracked or modified; every path of an entry
    (both sides of a rename / copy) must be a record path."""
    allowed = {f"{B2_REL}/{n}" for n in RECORD_NAMES}
    bad = [f"{xy} {' <- '.join(ps)}" for xy, ps in git_status_entries()
           if any(p not in allowed for p in ps)]  # fmt: skip
    if bad:
        print("refused: the working tree is dirty outside the B2 record set:",
              *bad[:20], sep="\n  ", file=sys.stderr)  # fmt: skip
        raise SystemExit(2)


def code_identity() -> dict[str, str]:
    sha = _git("rev-parse", "HEAD").strip()
    return {"code_sha": sha, "src_ionmc_tree": _git("rev-parse", f"{sha}:src/ionmc").strip()}


# --- transcriptions ----------------------------------------------------------------------------
def load_transcription(sid: str, data_dir: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    """The reader-A record of ``sid`` and its ``data_acquisitions`` entry (role evaluation)."""
    path = data_dir / f"{sid}.json"
    raw = path.read_bytes()
    doc = json.loads(raw)
    acq_id, prefix = ACQUISITIONS[sid]
    sha = str(doc.get("acquisition_sha256", ""))
    if not sha.startswith(prefix):
        raise SystemExit(f"refused: {sid} acquisition_sha256 {sha[:12]} != frozen {prefix}")
    try:
        rel = str(path.resolve().relative_to(ROOT))
    except ValueError:
        rel = str(path)
    acq = {"acquisition_id": acq_id, "sha256": sha, "role": "evaluation", "data_origin": sid,
           "file": rel, "transcription_sha256": sha256_bytes(raw)}  # fmt: skip
    return doc, acq


def rows_of(doc: Mapping[str, Any], table: str) -> list[dict[str, Any]]:
    (t,) = [t for t in doc["tables"] if t["table"] == table]
    return [dict(r) for r in t["rows"]]


def u_rel(row: Mapping[str, Any]) -> float:
    """Quoted total 1 sigma relative uncertainty (stat and syst in quadrature if separate)."""
    x = float(row["value"])
    if "unc_stat" in row and "unc_syst" in row:
        return math.hypot(float(row["unc_stat"]), float(row["unc_syst"])) / abs(x)
    return float(row["unc"]) / abs(x)


def energy_candidates(row: Mapping[str, Any]) -> list[tuple[str, float]]:
    """A-11 energy rule: the target-centre E/A where the paper gives it; otherwise extraction and
    (if the paper states an upstream loss) extraction minus that loss."""
    tc = row.get("energy_target_centre_mev_u")
    if tc is not None:
        return [("target_centre", float(tc))]
    e = float(row["energy_mev_u"])
    out = [("extraction", e)]
    loss = row.get("upstream_loss_mev_u")
    if loss is not None:
        out.append(("extraction_minus_upstream_loss", e - float(loss)))
    return out


# --- deviation rule, outcomes ------------------------------------------------------------------
def allowance(kind: str, proj: str) -> float:
    """Section B.4 allowance; the calibrated set for 4He and 12C, the uncalibrated for 16O."""
    j = 0 if CALIBRATED[proj] else 1
    if kind == "build_z_12":
        return BUILD_Z_12[j]
    if kind == "build_z_3up":
        return BUILD_Z_3UP[j]
    if kind == "thin":
        return THIN[j]
    if kind == "lat_frag":
        return LAT_FRAG
    if kind == "att":
        return ATT
    raise ValueError(kind)


def deviation(m: float | tuple[float, float], x: float, u: float, a: float,
              one_sided_below: bool = False) -> dict[str, Any]:  # fmt: skip
    """d = |m/x - 1| against u_rel + a (linear sum).  An interval model ``(lo, hi)`` uses the
    distance of the data value from the interval (d = 0 inside).  ``one_sided_below``: only a
    model below the data can deviate."""
    if isinstance(m, tuple):
        lo, hi = m
        nearest = min(max(x, lo), hi)
        d = abs(nearest / x - 1.0)
        below = hi < x
        mval: Any = [lo, hi]
    else:
        d = abs(m / x - 1.0)
        below = m < x
        mval = m
    thr = u + a
    dev = d > thr and (below or not one_sided_below)
    return {"m": mval, "x": x, "u_rel": u, "a": a, "d": d, "threshold": thr, "deviates": dev,
            "one_sided_below": one_sided_below}  # fmt: skip


def min_deviation(cands: Sequence[tuple[str, float, Any]], x: float, u: float, a: float,
                  one_sided_below: bool = False) -> dict[str, Any]:  # fmt: skip
    """Energy rule: the candidate (label, E/A, model) with the smallest |deviation| triggers;
    all candidates are recorded."""
    devs = [dict(deviation(m, x, u, a, one_sided_below), energy_label=lab, energy_mev_u=e)
            for lab, e, m in cands]  # fmt: skip
    best = min(range(len(devs)), key=lambda i: devs[i]["d"])
    return {"chosen": devs[best], "candidates": devs, "deviates": devs[best]["deviates"]}


def outcome(nodes: Iterable[Mapping[str, Any]]) -> dict[str, Any]:
    """FIRED if >= 2 evaluable nodes deviate; NOT_FIRED if >= 2 evaluable and < 2 deviate;
    NOT_EVALUABLE if < 2 nodes are evaluable."""
    ev = [n for n in nodes if n.get("evaluable")]
    ndev = sum(1 for n in ev if n.get("deviates"))
    res = "NOT_EVALUABLE" if len(ev) < 2 else ("FIRED" if ndev >= 2 else "NOT_FIRED")
    return {"outcome": res, "n_evaluable": len(ev), "n_deviating": ndev,
            "deviations": [{k: n.get(k) for k in ("node", "d", "threshold", "deviates")}
                           for n in ev]}  # fmt: skip


def t_mid_mev_per_u(e0: float) -> float:
    """A-7(iv): ``T_mid = m_u (sqrt((1 + gamma0) / 2) - 1)``, gamma0 = 1 + E0 / m_u."""
    g0 = 1.0 + e0 / M_U_MEV
    return M_U_MEV * (math.sqrt((1.0 + g0) / 2.0) - 1.0)


def seed(d: int, j: int) -> int:
    if not (1 <= d <= 5 and 0 <= j <= 99):
        raise ValueError("b2diag seed: d in 1..5, j in 0..99")
    return SEED_BASE + 100 * d + j


# --- table access ------------------------------------------------------------------------------
def load_table(table_id: str) -> Any:
    from ionmc.nuclear.ion_tables import NuclearIonTable

    return NuclearIonTable.load(table_id)


def _pt(table: Any, proj: str, el: str) -> tuple[int, int]:
    zp, ap = PROJ[proj]
    return int(table.projectiles.index((zp, ap))), int(table.elements.index(el))


def node_coefs(table: Any, e: float) -> list[tuple[int, float]]:
    """Bracketing grid nodes and their linear-in-ln(E/A) coefficients (the table's own rule)."""
    i, w = table._node(float(e))
    return [(g, c) for g, c in ((i, 1.0 - w), (i + 1, w)) if c > 0.0]


def lerp(table: Any, name: str, proj: str, el: str, e: float) -> float:
    p, t = _pt(table, proj, el)
    a = table.arrays[name][p, t]
    return float(sum(c * a[g] for g, c in node_coefs(table, e)))


def chan_sigma(table: Any, proj: str, el: str, e: float) -> np.ndarray:
    """Effective channel sigma [mb] at E/A: (1 - w) sigma_c,k + w sigma_c,k+1 (= sigma_rate times
    the rate-weighted two-node mixture probability of ``sample_event_channel``)."""
    p, t = _pt(table, proj, el)
    a = table.arrays["chan_sigma_mb"][p, t]
    return np.asarray(sum(c * a[g] for g, c in node_coefs(table, e)), dtype=np.float64)


def _reserved(proj: str, el: str, e: float) -> bool:
    return proj == "O" and el == "H" and any(abs(e - x) < 1e-9 for x in S4_ENERGIES)


# --- D1 ----------------------------------------------------------------------------------------
def candidate_iter(table: Any, proj: str, el: str, e: float
                   ) -> Iterable[tuple[float, tuple[int, int], tuple[int, ...]]]:  # fmt: skip
    """(sigma [mb], (Z_F, A_F), counts) per weighted candidate (c, j) at E/A (two-node mixture)."""
    p, t = _pt(table, proj, el)
    za = table.arrays["chan_za"][p]
    for g, cg in node_coefs(table, e):
        sig = table.arrays["chan_sigma_mb"][p, t, g]
        w = table.arrays["part_w"][p, t, g]
        cnt = table.arrays["part_counts"][p, t, g]
        for c in np.nonzero(sig > 0.0)[0]:
            for j in np.nonzero(w[c] > 0.0)[0]:
                yield (cg * float(sig[c]) * float(w[c, j]), (int(za[c, 0]), int(za[c, 1])),
                       tuple(int(x) for x in cnt[c, j]))  # fmt: skip


def sum_rules(table: Any, proj: str, el: str, e: float) -> dict[str, Any]:
    """D1(b) on every candidate with weight > 0 of the bracketing nodes: Z and A conservation
    (``check_conservation``), counts >= 0, partition weights of a live channel summing to 1."""
    from ionmc.nuclear.ion_partition import check_conservation

    zp, ap = PROJ[proj]
    p, t = _pt(table, proj, el)
    za = table.arrays["chan_za"][p]
    n = 0
    for g, _ in node_coefs(table, e):
        sig = table.arrays["chan_sigma_mb"][p, t, g]
        w = table.arrays["part_w"][p, t, g]
        cnt = table.arrays["part_counts"][p, t, g]
        for c in np.nonzero(sig > 0.0)[0]:
            if abs(float(w[c].sum()) - 1.0) > 1e-12:
                raise DefectStop(f"D1(b) {proj}+{el} node {g} channel {c}: weights sum "
                                 f"{float(w[c].sum())!r} != 1")  # fmt: skip
            for j in np.nonzero(w[c] > 0.0)[0]:
                cc = tuple(int(x) for x in cnt[c, j])
                if min(cc) < 0:
                    raise DefectStop(f"D1(b) {proj}+{el} node {g} channel {c}: negative count")
                try:
                    check_conservation(zp, ap, int(za[c, 0]), int(za[c, 1]), cc)  # type: ignore[arg-type]
                except AssertionError as exc:
                    raise DefectStop(f"D1(b) {proj}+{el} node {g}: {exc}") from None
                n += 1
    return {"candidates_checked": n, "violations": 0}


def _species_of(za: tuple[int, int]) -> str | None:
    for s, v in SPECIES_ZA.items():
        if v == za:
            return s
    return None


def exact_expectation(table: Any, proj: str, el: str, e: float) -> dict[str, Any]:
    """D1(a): P_c over the retained channels (two-node mixture off grid) and the multiplicities
    m_s = sum_c P_c [sum_j w_cj counts_cjs + 1{(Z_F, A_F) is s}], plus the branch shares."""
    rate = lerp(table, "sigma_eff_mb", proj, el, e)
    mult = dict.fromkeys(COUNT_ORDER, 0.0)
    s00 = 0.0
    if rate <= 0.0:
        raise DefectStop(f"D1(a) {proj}+{el}@{e:g}: zero interaction rate at a D1 node")
    for s, za, cc in candidate_iter(table, proj, el, e):
        pr = s / rate
        for k, sp in enumerate(COUNT_ORDER):
            mult[sp] += pr * cc[k]
        fs = _species_of(za)
        if fs is not None:
            mult[fs] += pr
        if za == (0, 0):
            s00 += s
    return {"sigma_rate_mb": rate, "sigma_r_mb": lerp(table, "sigma_r_mb", proj, el, e),
            "multiplicity": mult, "alpha_over_p": mult["4He"] / mult["p"] if mult["p"] else None,
            "branch_shares": {"(0,0)": s00 / rate, "fragment channels": 1.0 - s00 / rate}}  # fmt: skip


def branch_split(table: Any, proj: str, el: str, e: float, ame: Any | None) -> dict[str, Any]:
    """D1(a) report-only: sigma-weighted mean abraded / ablated / decay nucleons of the fragment
    channels.  Decay pieces from ``decay_to_bound`` of the pre-decay fragment (``chan_origin``),
    n_abr recovered as the unique ``partition`` argument reproducing the remaining counts (eq.(23)
    branch candidates); needs the AME (None: not computed)."""
    if ame is None:
        return {"computed": False, "reason": "no AME mapping supplied (synthetic run)"}
    from ionmc.nuclear.ion_partition import decay_to_bound, light_isotope_order, partition

    zp, ap = PROJ[proj]
    p, _ = _pt(table, proj, el)
    order = light_isotope_order(ame)
    origin = table.arrays["chan_origin"][p]
    za_all = table.arrays["chan_za"][p]
    lookup = {(int(za_all[c, 0]), int(za_all[c, 1])): c for c in range(za_all.shape[0])}
    tot = abr = abl = dec = unresolved = 0.0
    for s, za, cc in candidate_iter(table, proj, el, e):
        if za == (0, 0):
            continue
        c = lookup[za]
        zo, ao = int(origin[c, 0]), int(origin[c, 1])
        extra = (0,) * 6
        if (zo, ao) != za:
            zf, af, extra = decay_to_bound(zo, ao, ame)
        base = tuple(x - y for x, y in zip(cc, extra, strict=True))
        hits = [k for k in range(ap - ao + 1) if min(base) >= 0
                and tuple(partition(zp, ap, zo, ao, k, order)) == base]  # fmt: skip
        tot += s
        if len(hits) != 1:
            unresolved += s
            continue
        abr += s * hits[0]
        abl += s * (ap - ao - hits[0])
        dec += s * (ao - za[1])
    if tot <= 0.0:
        return {"computed": True, "fragment_sigma_mb": 0.0}
    res = tot - unresolved
    return {"computed": True, "fragment_sigma_mb": tot, "unresolved_share": unresolved / tot,
            "mean_abraded_nucleons": abr / res if res else None,
            "mean_ablated_nucleons": abl / res if res else None,
            "mean_decay_nucleons": dec / res if res else None, "report_only": True}  # fmt: skip


def continuity(table: Any, proj: str, e: float) -> dict[str, Any]:
    """D1(c) report-only: multiplicities across the table targets ordered by r_T and the jump at
    the r_P = r_T crossing."""
    from ionmc.nuclear.ion_partition import hard_radius_fm

    zp, ap = PROJ[proj]
    r_p = hard_radius_fm(zp, ap, is_target=False)
    rows = []
    for el_rec in table.info["elements"]:
        el = str(el_rec["symbol"])
        if _reserved(proj, el, e):
            continue
        r_t = hard_radius_fm(int(el_rec["z"]), int(el_rec["a"]), is_target=True)
        rows.append({"target": el, "r_t_fm": r_t,
                     "multiplicity": exact_expectation(table, proj, el, e)["multiplicity"]})  # fmt: skip
    rows.sort(key=lambda r: r["r_t_fm"])
    jump = None
    for a, b in zip(rows, rows[1:], strict=False):
        if (a["r_t_fm"] - r_p) * (b["r_t_fm"] - r_p) <= 0.0:
            jump = {"between": [a["target"], b["target"]],
                    "delta": {s: b["multiplicity"][s] - a["multiplicity"][s] for s in COUNT_ORDER}}
            break
    return {"r_p_fm": r_p, "targets": rows, "jump_at_rp_eq_rt": jump, "report_only": True}


def candidate_categories(table: Any, proj: str, el: str, e: float) -> dict[str, float]:
    """D1-16O report-only: sigma [mb] of predicates on the full charged product multiset of each
    candidate (c, j), before weighting."""
    out = dict.fromkeys(S4_XI_NEAREST, 0.0)
    for s, za, cc in candidate_iter(table, proj, el, e):
        zs = ([za[0]] if za != (0, 0) and za[0] > 0 else []) + [1] * (cc[1] + cc[2] + cc[3]) \
            + [2] * (cc[4] + cc[5])  # fmt: skip
        n2 = zs.count(2)
        zmax = max(zs, default=0)
        if n2 == 1 and zmax < 3:
            out["one_he_no_z_ge3"] += s
        if n2 == 2 and zmax < 3:
            out["two_he_no_z_ge3"] += s
        if n2 >= 3:
            out["three_plus_he"] += s
        if zmax == 3:
            out["leading_z3_no_z_ge4"] += s
        if zmax == 4:
            out["leading_z4"] += s
        if zmax < 2:
            out["no_z_ge2"] += s
    return out


def sample_events(table: Any, target: Any, kin: Any, proj: str, el: str, e: float, n: int,
                  sd: int) -> list[Any]:  # fmt: skip
    """``sample_ion_event`` n times along +z with a Philox stream of seed ``sd``."""
    from ionmc.nuclear.ion_events import sample_ion_event

    zp, ap = PROJ[proj]
    rng = np.random.Generator(np.random.Philox(sd))

    def uni(_a: int, _s: int) -> float:
        return 1.0 - float(rng.random())

    return [sample_ion_event(table, zp, ap, el, target, e * ap, (0.0, 0.0, 1.0), uni, kin)
            for _ in range(n)]  # fmt: skip


def _theta_deg(prod: Any) -> float:
    return math.degrees(math.acos(max(-1.0, min(1.0, float(prod.direction[2])))))


def mc_check(events: Sequence[Any], exact: Mapping[str, Any]) -> dict[str, Any]:
    """D1(d): per-species sampled multiplicity against the exact expectation within 4 SE."""
    n = len(events)
    res: dict[str, Any] = {"n_events": n,
                           "partition_failures": sum(1 for ev in events if ev.status != "ok")}  # fmt: skip
    ok = True
    for sp in COUNT_ORDER:
        za = SPECIES_ZA[sp]
        x = np.array([sum(1 for q in ev.products if (q.z, q.a) == za) for ev in events], float)
        mean = float(x.mean()) if n else float("nan")
        se = float(x.std(ddof=1) / math.sqrt(n)) if n > 1 else float("nan")
        diff = mean - float(exact["multiplicity"][sp])
        good = abs(diff) <= (MC_K_SE * se if se > 0.0 else 1e-12)
        ok &= bool(good)
        res[sp] = {"mean": mean, "se": se, "exact": exact["multiplicity"][sp], "pass": bool(good)}
    res["pass"] = ok
    return res


def windowed_sigma(events: Sequence[Any], rate: float, species: Sequence[str],
                   t_mid: float | None, window: tuple[float, float] = S1_WINDOW_DEG
                   ) -> dict[str, Any]:  # fmt: skip
    """Model sigma [mb] of the named species inside the angular window, above the per-isotope
    detector thresholds (total KE, MeV) and, if ``t_mid`` is given, with KE/u > T_mid."""
    n = len(events)
    cnt = 0
    for ev in events:
        for q in ev.products:
            sp = _species_of((q.z, q.a))
            if sp is None or sp not in species:
                continue
            if not window[0] <= _theta_deg(q) <= window[1]:
                continue
            if q.t_lab_mev < S1_THRESH_MEV[sp]:
                continue
            if t_mid is not None and q.t_lab_mev / q.a <= t_mid:
                continue
            cnt += 1
    return {"sigma_mb": rate * cnt / n if n else None, "count": cnt,
            "se_mb": rate * math.sqrt(cnt) / n if n else None}  # fmt: skip


def data_window_sigma(rows: Sequence[Mapping[str, Any]], window: tuple[float, float] = S1_WINDOW_DEG
                      ) -> dict[str, Any]:  # fmt: skip
    """S1 dsigma/dOmega [b/sr] integrated over the window: trapezoid of 2 pi sin(theta) dsigma/dOmega
    over the tabulated angles [rad]; uncertainty as the linear (fully correlated) sum, in mb."""
    pts = sorted((float(r["angle_deg"]), float(r["value"]), float(r["unc"])) for r in rows
                 if r.get("value") is not None and window[0] <= float(r["angle_deg"]) <= window[1])  # fmt: skip
    if len(pts) < 2:
        return {"evaluable": False, "n_angles": len(pts)}
    th = np.radians([p[0] for p in pts])
    f = 2.0 * math.pi * np.sin(th)
    wts = np.zeros(len(pts))
    dth = np.diff(th)
    wts[:-1] += 0.5 * dth
    wts[1:] += 0.5 * dth
    val = float(np.sum(wts * f * np.array([p[1] for p in pts]))) * 1000.0
    unc = float(np.sum(wts * f * np.array([p[2] for p in pts]))) * 1000.0
    return {"evaluable": True, "sigma_mb": val, "unc_mb": unc, "n_angles": len(pts),
            "angles_deg": [p[0] for p in pts]}  # fmt: skip


def theta_rms_data(angles_deg: Sequence[float], dsdo: Sequence[float] | np.ndarray) -> float:
    """theta_rms,win [deg] = sqrt(int theta^2 dsigma/dtheta / int dsigma/dtheta), dsigma/dtheta =
    2 pi sin(theta) dsigma/dOmega, trapezoid over the tabulated angles."""
    th = np.radians(np.asarray(angles_deg, float))
    f = 2.0 * math.pi * np.sin(th) * np.asarray(dsdo, float)
    num = float(np.trapezoid(th * th * f, th))
    den = float(np.trapezoid(f, th))
    return math.degrees(math.sqrt(num / den))


def theta_rms_data_rows(rows: Sequence[Mapping[str, Any]],
                        window: tuple[float, float] = S1_WINDOW_DEG) -> dict[str, Any]:
    """Z = 1 (p + d + t, summed at the angles common to all three) theta_rms,win from S1; >= 4
    angles in the window, else NOT_EVALUABLE.  u_rel by first-order propagation of the per-angle
    uncertainties (uncorrelated)."""
    per: dict[str, dict[float, tuple[float, float]]] = {"p": {}, "d": {}, "t": {}}
    for r in rows:
        if r.get("species") in per and r.get("value") is not None:
            th = float(r["angle_deg"])
            if window[0] <= th <= window[1]:
                per[str(r["species"])][th] = (float(r["value"]), float(r["unc"]))
    common = sorted(set(per["p"]) & set(per["d"]) & set(per["t"]))
    if len(common) < 4:
        return {"evaluable": False, "n_angles": len(common)}
    y = np.array([sum(per[s][a][0] for s in per) for a in common])
    uy = np.array([math.sqrt(sum(per[s][a][1] ** 2 for s in per)) for a in common])
    v = theta_rms_data(common, y)
    var = 0.0
    for k in range(len(common)):
        h = 1e-6 * max(y[k], 1e-12)
        yk = y.copy()
        yk[k] += h
        var += ((theta_rms_data(common, yk) - v) / h * uy[k]) ** 2
    return {"evaluable": True, "theta_rms_deg": v, "u_rel": math.sqrt(var) / v,
            "angles_deg": common, "n_angles": len(common)}  # fmt: skip


def theta_rms_model(events: Sequence[Any], t_mid: float | None,
                    window: tuple[float, float] = S1_WINDOW_DEG) -> dict[str, Any]:
    """RMS lab polar angle [deg] of the sampled Z = 1 products in the window (above the S1
    thresholds; with ``t_mid``: KE/u > T_mid)."""
    th = []
    for ev in events:
        for q in ev.products:
            sp = _species_of((q.z, q.a))
            if q.z != 1 or sp is None:
                continue
            t = _theta_deg(q)
            if not window[0] <= t <= window[1] or q.t_lab_mev < S1_THRESH_MEV[sp]:
                continue
            if t_mid is not None and q.t_lab_mev / q.a <= t_mid:
                continue
            th.append(t)
    if not th:
        return {"theta_rms_deg": None, "n": 0}
    return {"theta_rms_deg": math.sqrt(float(np.mean(np.square(th)))), "n": len(th)}


def _per_projectile(nodes_by_proj: Mapping[str, list[dict[str, Any]]]) -> dict[str, Any]:
    return {proj: outcome(nodes_by_proj.get(proj, [])) for proj in PROJ}


def mc_nodes(s1_energy: float) -> list[tuple[str, str, float]]:
    """The 9 D1(d) nodes (j = index): (4He, 12C, 16O) x (H, C, O); 12C at the S1 data energy (it
    yields the windowed values), 4He at 150 and 16O at 250 MeV/u (first D1 energies that are not
    reserved)."""
    e = {"He": 150.0, "C": s1_energy, "O": 250.0}
    return [(p, el, e[p]) for p in PROJ for el in TARGETS]


def run_d1(table: Any, docs: Mapping[str, Mapping[str, Any]], *, targets: Any = None,
           kin: Any = None, ame: Any = None, n_events: int = N_EVENTS,
           sampler: Callable[..., list[Any]] = sample_events) -> dict[str, Any]:  # fmt: skip
    s1, s4 = docs["S1"], docs["S4"]
    s1_e = float(rows_of(s1, "V")[0]["energy_mev_u"])
    data_e: dict[str, set[float]] = {"He": set(), "C": {s1_e}, "O": set()}
    if "S2" in docs:
        data_e["C"].add(float(rows_of(docs["S2"], "V")[0]["energy_mev_u"]))
    xi = [r for r in rows_of(s4, "XI") if r["target"] == "C" and float(r["energy_mev_u"]) in (290.0, 400.0)]
    for r in xi:
        data_e["O"].add(energy_candidates(r)[0][1])
    exact: list[dict[str, Any]] = []
    excluded: list[dict[str, Any]] = []
    for proj in PROJ:
        for e in sorted(set(D1_ENERGIES) | data_e[proj]):
            for el in TARGETS:
                if _reserved(proj, el, e):
                    excluded.append({"projectile": proj, "target": el, "energy_mev_u": e,
                                     "reason": "16O H-target node reserved (A-11 R4 split)"})
                    continue
                rec = {"node": f"{proj}+{el}@{e:g}", "projectile": proj, "target": el,
                       "energy_mev_u": e, "sum_rules": sum_rules(table, proj, el, e),
                       **exact_expectation(table, proj, el, e),
                       "branch_split": branch_split(table, proj, el, e, ame)}  # fmt: skip
                if proj == "C":
                    rec["a4_ramp"] = _ramp(table, e)
                exact.append(rec)
    cont = [continuity(table, proj, e) | {"projectile": proj, "energy_mev_u": e}
            for proj in PROJ for e in D1_ENERGIES]  # fmt: skip
    # D1(d) MC check and the windowed 12C report-only values
    seeds = []
    mc = []
    report_c: list[dict[str, Any]] = []
    for j, (proj, el, e) in enumerate(mc_nodes(s1_e)):
        sd = seed(1, j)
        seeds.append(sd)
        ev = sampler(table, targets[el] if targets else None, kin, proj, el, e, n_events, sd)
        ex = exact_expectation(table, proj, el, e)
        mc.append({"node": f"{proj}+{el}@{e:g}", "j": j, "seed": sd, **mc_check(ev, ex)})
        if proj == "C":
            report_c.append(_d1_c_report(s1, el, e, ev, ex["sigma_rate_mb"]))
    report_o = []
    for r in xi:
        e = energy_candidates(r)[0][1]
        cats = candidate_categories(table, "O", "C", e)
        for cat, label in S4_XI_NEAREST.items():
            if str(r.get("category_text")) != label:
                continue
            m = cats[cat]
            report_o.append({"node": f"O+C@{float(r['energy_mev_u']):g}:{cat}", "category": cat,
                             "data_row": label, "energy_mev_u": e, "m_mb": m,
                             "x_mb": r["value"], "ratio_m_over_x": m / float(r["value"]),
                             "abs_ratio_minus_1": abs(m / float(r["value"]) - 1.0),
                             "label": NOT_LFL, "evaluable": False})  # fmt: skip
    nodes = {"He": [], "C": [dict(n, evaluable=False) for n in report_c],
             "O": [dict(n, evaluable=False) for n in report_o]}  # fmt: skip
    return {"hypothesis": "H1", "exact": exact, "excluded_nodes": excluded, "continuity": cont,
            "mc_check": mc, "mc_check_pass": all(m["pass"] for m in mc), "seeds": seeds,
            "report_only_12C": report_c, "report_only_16O": report_o,
            "S2": "report-only (0-degree cone); no model value computed",
            "outcomes": {"H1": _per_projectile(nodes)},
            "evaluability": {"He": "NOT_EVALUABLE: no thin-target held-out data acquired",
                             "C": "NOT_EVALUABLE: T_mid cut not applicable to the energy-integrated "
                                  "S1 tables (A-11 review correction 2)",
                             "O": "NOT_EVALUABLE: S4 Table XI Z_eff categories report-only "
                                  "(A-11 review correction 5)"}}  # fmt: skip


def _ramp(table: Any, e: float) -> float | None:
    from ionmc.nuclear.ion_calibration import ramp

    cal = table.info.get("calibration", {}).get("6-12", {})
    e_lo = float(cal.get("e_lo_mev_u", 0.0) or 0.0)
    return ramp(e, e_lo) if e_lo > 0.0 else None


def _d1_c_report(s1: Mapping[str, Any], el: str, e: float, ev: Sequence[Any], rate: float
                 ) -> dict[str, Any]:  # fmt: skip
    tbl = {"H": "VI", "C": "VII", "O": "VIII"}[el]
    rows = rows_of(s1, tbl)
    da = data_window_sigma([r for r in rows if r["species"] == "4He"])
    dp = data_window_sigma([r for r in rows if r["species"] == "p"])
    tm = t_mid_mev_per_u(e)
    out: dict[str, Any] = {"node": f"C+{el}@{e:g}", "target": el, "energy_mev_u": e,
                           "t_mid_mev_u": tm, "label": NOT_LFL, "data_alpha": da, "data_p": dp}  # fmt: skip
    for key, cut in (("all_products", None), ("above_t_mid", tm)):
        ma = windowed_sigma(ev, rate, ("4He",), cut)
        mp = windowed_sigma(ev, rate, ("p",), cut)
        r_m = ma["sigma_mb"] / mp["sigma_mb"] if mp["sigma_mb"] else None
        out[key] = {"model_alpha": ma, "model_p": mp, "model_R": r_m}
    if da["evaluable"] and dp["evaluable"]:
        x = da["sigma_mb"] / dp["sigma_mb"]
        u = math.hypot(da["unc_mb"] / da["sigma_mb"], dp["unc_mb"] / dp["sigma_mb"])
        out["data_R"] = x
        out["data_R_u_rel"] = u
        for key in ("all_products", "above_t_mid"):
            if out[key]["model_R"] is not None:
                out[key]["info_deviation"] = deviation(out[key]["model_R"], x, u,
                                                       allowance("build_z_12", "C"))  # fmt: skip
    return out


# --- D2 ----------------------------------------------------------------------------------------
def run_d2(table: Any, docs: Mapping[str, Mapping[str, Any]], *, targets: Any = None,
           kin: Any = None, n_events: int = N_EVENTS,
           sampler: Callable[..., list[Any]] = sample_events) -> dict[str, Any]:  # fmt: skip
    s1 = docs["S1"]
    e = float(rows_of(s1, "V")[0]["energy_mev_u"])
    tm = t_mid_mev_per_u(e)
    seeds, nodes, local = [], [], []
    for j, el in enumerate(TARGETS):
        sd = seed(2, j)
        seeds.append(sd)
        ev = sampler(table, targets[el] if targets else None, kin, "C", el, e, n_events, sd)
        n = len(ev)
        rate = lerp(table, "sigma_eff_mb", "C", el, e)
        loc = {"node": f"C+{el}@{e:g}", "n_events": n,
               "mean_t_res_mev": float(np.mean([x.t_res_mev for x in ev])) if n else None,
               "mean_e_star_mev": float(np.mean([x.e_star_mev for x in ev])) if n else None,
               "mean_q_mev": float(np.mean([x.q_mev for x in ev])) if n else None,
               "target_side_abraded_nucleons": 0,
               "target_side_note": "0 by construction (0047 sec. 4: the target stays the target nuclide)"}  # fmt: skip
        if el == "H":
            loc["fraction_recoil_proton_ke_above_t_mid"] = (
                sum(1 for x in ev if x.t_res_mev > tm) / n if n else None)  # fmt: skip
        local.append(loc)
        z1_win = windowed_sigma(ev, rate, ("p", "d", "t"), tm)
        z1_all = sum(1 for x in ev for q in x.products if q.z == 1 and q.t_lab_mev / q.a > tm)
        rows = rows_of(s1, {"H": "VI", "C": "VII", "O": "VIII"}[el])
        th_d = theta_rms_data_rows(rows)
        th_m_all = theta_rms_model(ev, None)
        th_m_cut = theta_rms_model(ev, tm)
        node: dict[str, Any] = {
            "node": f"C+{el}@{e:g}", "t_mid_mev_u": tm, "label": NOT_LFL, "evaluable": False,
            "fast_z1_per_reaction_window": (z1_win["sigma_mb"] / rate) if rate else None,
            "fast_z1_per_reaction_all_angles": z1_all / n if n else None,
            "fast_z1_data": "NOT_EVALUABLE: no energy-resolved data; S1 quotes no sigma_cc "
                            "(per-reaction normalisation NOT_EVALUABLE)",
            "theta_rms_data": th_d, "theta_rms_model_all": th_m_all,
            "theta_rms_model_above_t_mid": th_m_cut}  # fmt: skip
        if th_d["evaluable"] and th_m_all["theta_rms_deg"] is not None:
            node["info_deviation_theta_rms"] = deviation(
                th_m_all["theta_rms_deg"], th_d["theta_rms_deg"], th_d["u_rel"],
                allowance("lat_frag", "C"), one_sided_below=True)  # fmt: skip
        nodes.append(node)
    return {"hypothesis": "H2", "seeds": seeds, "local_booking": local, "report_only_12C": nodes,
            "S2": "report-only (0-degree data)",
            "outcomes": {"H2": _per_projectile({"C": nodes})},
            "evaluability": "NOT_EVALUABLE for every projectile: both observables need the T_mid "
                            "cut on the data side (A-11 review correction 2)"}  # fmt: skip


# --- D3 ----------------------------------------------------------------------------------------
def sigma_zf(table: Any, proj: str, el: str, e: float, zf: int) -> float:
    """Model sigma(Z_F) [mb]: retained channels with heavy (leading) fragment charge Z_F."""
    p, _ = _pt(table, proj, el)
    za = table.arrays["chan_za"][p]
    s = chan_sigma(table, proj, el, e)
    return float(s[(za[:, 0] == zf) & (za[:, 1] > 0)].sum())


def _d3_allow(proj: str, zf: int) -> tuple[str, float]:
    dz = PROJ[proj][0] - zf
    kind = "thin" if dz in (1, 2) else "build_z_3up"
    return kind, allowance(kind, proj)


def _d3_node(table: Any, proj: str, r: Mapping[str, Any], zf: int, trig: bool, tag: str
             ) -> dict[str, Any]:  # fmt: skip
    el = str(r["target"])
    kind, a = _d3_allow(proj, zf)
    cands = [(lab, e, sigma_zf(table, proj, el, e, zf)) for lab, e in energy_candidates(r)]
    dv = min_deviation(cands, float(r["value"]), u_rel(r), a)
    return {"node": f"{proj}+{el}@{float(r['energy_mev_u']):g}:Z{zf}{tag}", "projectile": proj,
            "target": el, "z_f": zf, "delta_z": PROJ[proj][0] - zf, "allowance_kind": kind,
            "evaluable": trig, "deviates": dv["deviates"], "d": dv["chosen"]["d"],
            "threshold": dv["chosen"]["threshold"], "deviation": dv,
            "data_flags": r.get("flags", [])}  # fmt: skip


def run_d3b(table: Any, docs: Mapping[str, Mapping[str, Any]]) -> dict[str, Any]:
    s3, s4 = docs["S3"], docs["S4"]
    trig: dict[str, list[dict[str, Any]]] = {"He": [], "C": [], "O": []}
    report: list[dict[str, Any]] = []
    unmapped: set[str] = set()
    for t in s3["tables"]:
        for r in t["rows"]:
            if r.get("quantity") != "sigma_frag" or r.get("target") not in TARGETS:
                continue
            cat = str(r.get("category_text"))
            if cat not in S3_CATEGORY_ZF or r.get("value") is None:
                unmapped.add(cat)
                continue
            acc = float(r["acceptance_half_angle_deg"])
            large = abs(acc - S3_LARGE_DEG) < 1e-9
            n = _d3_node(table, "C", r, S3_CATEGORY_ZF[cat], False, f"@acc{acc:g}")
            m, x = n["deviation"]["chosen"]["m"], float(r["value"])
            n.update(data_category=cat, label=NOT_LFL, ratio_m_over_x=m / x,
                     abs_ratio_minus_1=abs(m / x - 1.0),
                     one_sided_info_m_below_lower_bound=m / x < 1.0 - n["threshold"],
                     report_only="S3 uncorrected Z_eff categories (A-11 clarification 2 (3))"
                     + ("" if large else "; small / intermediate acceptance"))  # fmt: skip
            report.append(n)
    for r in rows_of(s4, "VII"):
        zf = r.get("z_frag")
        if zf is None or r.get("target") != "C" or int(zf) < PROJ["O"][0] / 2:
            continue
        in_trig = float(r["energy_mev_u"]) in (290.0, 400.0)
        n = _d3_node(table, "O", r, int(zf), in_trig, "")
        if not in_trig:
            n["report_only"] = "600/1000 MeV/u"
        (trig["O"] if in_trig else report).append(n)
    return {"nodes": trig, "report_only": report, "unmapped_s3_categories": sorted(unmapped),
            "category_map_s3": S3_CATEGORY_ZF, "outcomes": {"H3": _per_projectile(trig)},
            "trigger_basis": "S4 Table VII only (16O, C, 290/400, Z_F = 7, 6, 5)"}


def ame_node_fn() -> Callable[..., Any]:
    """The builder's node function at an exact energy (``ion_calibration.channel_node``, AME2020)."""
    from ionmc.nuclear import ion_calibration as ic

    ame = _ame()

    def fn(zp: int, ap: int, zt: int, at: int, e: float) -> Any:
        return ic.channel_node(zp, ap, zt, at, e, ame)

    return fn


def run_d3c(table: Any, node_fn: Callable[..., Any]) -> dict[str, Any]:
    """D3(c) self-check: the calibrated 12C sigma(Delta Z group) on water (2 H + O), recomputed with
    the builder's node function at each sidecar point energy times the sidecar group factor, must
    equal ``sigma_calibrated_mb`` of every 12C sidecar calibration point to 1e-9 (relative)."""
    from ionmc.nuclear import ion_calibration as ic

    cal = table.info["calibration"]["6-12"]
    nuc = {sym: (z, a) for sym, z, a in ic.ELEMENTS}
    fam_of = ic.FAMILIES[(6, 12)]
    factor = {(g["family"], int(g["group"])): float(g["factor"]) for g in cal["groups"]}
    dzs = ic.GROUPS[(6, 12)]
    checks = []
    for pt in cal["points"]:
        fam, grp, e = str(pt["family"]), int(pt["group"]), float(pt["e_per_u"])
        _, mult = fam_of[fam]
        w = sum(m * float(ic.group_sums(node_fn(6, 12, *nuc[s], e), 6)[list(dzs[grp])].sum())
                for s, m in mult.items())  # fmt: skip
        val = factor[(fam, grp)] * w
        want = float(pt["sigma_calibrated_mb"])
        rel = abs(val / want - 1.0)
        checks.append({"family": fam, "group": grp, "e_per_u": e, "recomputed_mb": val,
                       "sidecar_mb": want, "rel_diff": rel, "pass": rel <= SELF_CHECK_TOL})  # fmt: skip
    bad = [c for c in checks if not c["pass"]]
    if not checks or bad:
        raise DefectStop(f"D3(c) self-check failed: {len(bad)} of {len(checks)} points differ "
                         f"by more than {SELF_CHECK_TOL}")  # fmt: skip
    return {"points": checks, "pass": True, "tolerance_rel": SELF_CHECK_TOL}


# --- D4 ----------------------------------------------------------------------------------------
ChannelListFn = Callable[[str, str, int], "list[tuple[int, int, int]] | None"]


def d4_grid_node(table: Any, proj: str, el: str, g: int,
                 channel_list: ChannelListFn | None) -> dict[str, Any]:
    """Per grid node: sigma_R, sigma_eff, the retained mass-changing / charge-changing sums, the
    dropped decomposition assertion and whether every builder channel has A_F < A_P."""
    zp, ap = PROJ[proj]
    p, t = _pt(table, proj, el)
    arr = table.arrays
    sr, se = float(arr["sigma_r_mb"][p, t, g]), float(arr["sigma_eff_mb"][p, t, g])
    drp = float(arr["dropped_sigma_mb"][p, t, g])
    unr = float(arr["unregistered_dropped_mb"][p, t, g])
    exc = float(arr["partition_excluded_mb"][p, t, g]) if "partition_excluded_mb" in arr else 0.0
    s2c = sr - se - unr - exc
    tol = 1e-9 * max(sr, 1.0)
    decomp_ok = abs(drp - (unr + exc + s2c)) <= tol and abs(drp - (sr - se)) <= tol \
        and min(unr, exc, s2c) >= -tol  # fmt: skip
    za = arr["chan_za"][p]
    sig = arr["chan_sigma_mb"][p, t, g]
    ret_mc = float(sig[za[:, 1] < ap].sum())
    ret_cc = float(sig[za[:, 0] < zp].sum())
    ret_dz0 = float(sig[za[:, 0] == zp].sum())
    lst = channel_list(proj, el, g) if channel_list is not None else None
    da_ok = lst is not None and all(af < ap and da >= 1 for _, af, da in lst)
    return {"g": g, "e_per_u": float(arr["grid_e_per_u"][g]), "sigma_r_mb": sr, "sigma_eff_mb": se,
            "dropped_mb": drp, "unregistered_mb": unr, "excluded_mb": exc, "s2c_share_mb": s2c,
            "decomposition_ok": bool(decomp_ok), "all_dropped_mass_changing": bool(da_ok),
            "retained_mc_mb": ret_mc, "retained_cc_mb": ret_cc, "retained_dz0_mb": ret_dz0}  # fmt: skip


def d4_model(table: Any, proj: str, el: str, e: float,
             channel_list: ChannelListFn | None) -> dict[str, Any]:
    """Model at E/A (linear in ln E/A between the bracketing nodes).  sigma_mc = retained A_F < A_P
    PLUS dropped when the decomposition holds and ΔA >= 1 is established at both nodes; else the
    interval [retained, retained + dropped].  sigma_cc is always the interval."""
    gn = [(d4_grid_node(table, proj, el, g, channel_list), c) for g, c in node_coefs(table, e)]

    def mix(key: str) -> float:
        return float(sum(c * n[key] for n, c in gn))

    exact = all(n["decomposition_ok"] and n["all_dropped_mass_changing"] for n, _ in gn)
    drp, ret_mc, ret_cc = mix("dropped_mb"), mix("retained_mc_mb"), mix("retained_cc_mb")
    mc: float | tuple[float, float] = ret_mc + drp if exact else (ret_mc, ret_mc + drp)
    return {"sigma_r_mb": mix("sigma_r_mb"), "sigma_eff_mb": mix("sigma_eff_mb"),
            "sigma_mc_mb": mc, "sigma_mc_branch": "exact" if exact else "interval",
            "sigma_cc_interval_mb": (ret_cc, ret_cc + drp),
            "dz0_share_of_sigma_eff": mix("retained_dz0_mb") / mix("sigma_eff_mb")
            if mix("sigma_eff_mb") > 0 else None, "grid_nodes": [n for n, _ in gn]}  # fmt: skip


def ordering_check(table: Any, channel_list: ChannelListFn | None) -> dict[str, Any]:
    """sigma_R >= sigma_mc >= sigma_cc at every table node for 4He, 12C, 16O on H, C, O (interval
    endpoints compared pairwise); 16O + H nodes at a reserved S4 energy are skipped."""
    viol: dict[str, list[dict[str, Any]]] = {p: [] for p in PROJ}
    skipped = []
    n = 0
    grid = table.arrays["grid_e_per_u"]
    for proj in PROJ:
        for el in TARGETS:
            for g in range(grid.size):
                if _reserved(proj, el, float(grid[g])):
                    skipped.append(f"{proj}+{el}@{float(grid[g]):g}")
                    continue
                gn = d4_grid_node(table, proj, el, g, channel_list)
                exact = gn["decomposition_ok"] and gn["all_dropped_mass_changing"]
                mc_lo = gn["retained_mc_mb"] + (gn["dropped_mb"] if exact else 0.0)
                mc_hi = gn["retained_mc_mb"] + gn["dropped_mb"]
                cc_lo, cc_hi = gn["retained_cc_mb"], gn["retained_cc_mb"] + gn["dropped_mb"]
                tol = ORDER_TOL * max(gn["sigma_r_mb"], 1.0)
                ok = gn["sigma_r_mb"] >= mc_hi - tol and mc_hi >= cc_hi - tol and mc_lo >= cc_lo - tol
                n += 1
                if not ok:
                    viol[proj].append({"target": el, "g": g, **gn})
    return {"nodes_checked": n, "skipped_reserved": skipped,
            "violations": {p: v for p, v in viol.items()},
            "fired_by_ordering": {p: bool(v) for p, v in viol.items()}}  # fmt: skip


def builder_channel_list(ame: Any, grid: Any) -> ChannelListFn:
    """Reconstruct the builder's channel list at a grid node (``nucfrg2_channels``): (Z_F, A_F,
    ΔA) of every channel (retained, excluded or unregistered) plus the dropped ΔA bins (Z_F
    recorded as -1)."""
    from ionmc.nuclear.ion_calibration import ELEMENTS
    from ionmc.nuclear.ion_partition import nucfrg2_channels

    nuc = {s: (z, a) for s, z, a in ELEMENTS}
    memo: dict[tuple[str, str, int], list[tuple[int, int, int]]] = {}

    def fn(proj: str, el: str, g: int) -> list[tuple[int, int, int]]:
        key = (proj, el, g)
        if key not in memo:
            zp, ap = PROJ[proj]
            ch = nucfrg2_channels(zp, ap, *nuc[el], float(grid[g]), ame=ame)
            lst = [(int(z), int(a), int(da)) for (z, a), da in zip(ch.za, ch.delta_a, strict=True)]
            lst += [(-1, ap - int(da), int(da)) for da in ch.dropped_by_da_mb]
            memo[key] = lst
        return memo[key]

    return fn


def run_d4(table: Any, docs: Mapping[str, Mapping[str, Any]],
           channel_list: ChannelListFn | None) -> dict[str, Any]:
    s3, s4 = docs["S3"], docs["S4"]
    nodes: dict[str, list[dict[str, Any]]] = {"He": [], "C": [], "O": []}
    report: list[dict[str, Any]] = []
    rows = [("C", r, True) for r in rows_of(s3, "III") if r["target"] in TARGETS]
    rows += [("O", r, float(r["energy_mev_u"]) in (290.0, 400.0)) for r in rows_of(s4, "III")
             if r["target"] == "C"]  # fmt: skip
    a = ATT
    for proj, r, trig in rows:
        el = str(r["target"])
        cands = []
        models = []
        for lab, e in energy_candidates(r):
            m = d4_model(table, proj, el, e, channel_list)
            models.append(dict(m, energy_label=lab, energy_mev_u=e))
            cands.append((lab, e, tuple(m["sigma_cc_interval_mb"])))
        dv = min_deviation(cands, float(r["value"]), u_rel(r), a)
        n = {"node": f"{proj}+{el}@{float(r['energy_mev_u']):g}", "projectile": proj, "target": el,
             "evaluable": trig, "deviates": dv["deviates"], "d": dv["chosen"]["d"],
             "threshold": dv["chosen"]["threshold"], "deviation": dv, "model": models,
             "data_flags": r.get("flags", [])}  # fmt: skip
        if proj == "C" and el == "H":
            n["note"] = "calibrated row, independent data"
        if not trig:
            n["report_only"] = "600/1000 MeV/u"
        (nodes[proj] if trig else report).append(n)
    order = ordering_check(table, channel_list)
    outs = _per_projectile(nodes)
    for proj, fired in order["fired_by_ordering"].items():
        if fired:
            outs[proj] = dict(outs[proj], outcome="FIRED", fired_by="ordering check (internal)")
    return {"nodes": nodes, "report_only": report, "ordering": order, "allowance_att": a,
            "He_data": "NOT_EVALUABLE: no independent 4He sigma_cc / sigma_mc data (S5 is not "
                       "held-out)", "outcomes": {"H4": outs}}  # fmt: skip


# --- triggers ----------------------------------------------------------------------------------
def hypothesis_status(per_proj: Mapping[str, Mapping[str, Any]]) -> str:
    """Item (6): FIRED if FIRED for any projectile; UNDETERMINED if NOT_EVALUABLE for every
    projectile (never "not fired"); otherwise NOT_FIRED."""
    res = [str(v["outcome"]) for v in per_proj.values()]
    if "FIRED" in res:
        return "FIRED"
    if all(r == "NOT_EVALUABLE" for r in res):
        return "UNDETERMINED"
    return "NOT_FIRED"


def h3_combined(d3b: Mapping[str, Mapping[str, Any]], d3a: Mapping[str, Any]) -> dict[str, Any]:
    """A-11 clarification 2 (3): 16O FIRED if a confirmed D3(a) discrepancy affects it or D3(b)-16O
    FIRED; NOT_FIRED only if D3(a) AGREE and D3(b)-16O NOT_FIRED; otherwise NOT_EVALUABLE.  12C
    (and 4He, same form): FIRED if a confirmed discrepancy affects it, otherwise NOT_EVALUABLE
    (UNDETERMINED at hypothesis level)."""
    affected = set(d3a["affected_projectiles"])
    out: dict[str, Any] = {}
    for proj in PROJ:
        if proj in affected:
            out[proj] = {"outcome": "FIRED", "sub_class": "transcription"}
        elif proj == "O":
            b = str(d3b[proj]["outcome"])
            if b == "FIRED":
                out[proj] = {"outcome": "FIRED", "sub_class": "D3(b)"}
            elif b == "NOT_FIRED" and d3a["result"] == "AGREE":
                out[proj] = {"outcome": "NOT_FIRED"}
            else:
                out[proj] = {"outcome": "NOT_EVALUABLE", "d3b": b, "d3a": d3a["result"]}
        else:
            out[proj] = {"outcome": "NOT_EVALUABLE", "reason": "D3(b) report-only / no data"}
    return out


def run_triggers(records: Mapping[str, Mapping[str, Any]],
                 chain: Mapping[str, Any] | None = None,
                 plan_path: Path | None = None,
                 out: Path | None = None, d5a_sha256: str | None = None) -> dict[str, Any]:  # fmt: skip
    """``d5.json`` (and a ``d5a.json`` PASS) are generated at the D5 code SHA, later than the
    d1-d4/d3a records: they may carry a different ``code_sha`` only if their ``src_ionmc_tree`` is
    reached from the records' SHA through the A-7 chain (clarification 3 (8)); the path is
    recorded.  Every other gate (table_id, rule_text_sha256, the common code_sha of the other
    records) is unchanged."""
    later = {k: v for k, v in records.items() if k in ("d5", "d5a")}
    d5a_fail = records.get("d5a_fail")  # the pinned attempt-1 FAIL record (amendment D5a-1)
    records = {k: v for k, v in records.items() if k not in later and k != "d5a_fail"}
    if "d5" in later and "d5a" not in later:
        raise SystemExit("refused: d5.json is consumed only with a PASS d5a-2.json (missing)")
    if "d5a" in later and later["d5a"].get("status") != "PASS":
        raise SystemExit("refused: d5a-2.json is not PASS (D5a failure is a DEFECT STOP)")
    if "d5a" in later and d5a_sha256 != D5A_ATTEMPT2_SHA256:
        raise SystemExit("refused: d5a-2.json is not the pinned attempt-2 record (sha256)")
    if "d5a" in later and later["d5a"].get("run_id") != D5A_ATTEMPT2_RUN_ID:
        raise SystemExit("refused: d5a-2.json run_id is not the pinned attempt-2 run_id")
    if "d5a" in later:
        why = d5a_frozen_problem(later["d5a"])
        if why is not None:
            raise SystemExit(f"refused: d5a-2.json is not the frozen D5a evidence: {why}")
        f1 = d5a_fail or {}
        if (not f1 or f1.get("run_id") != D5A_ATTEMPT1_RUN_ID or f1.get("status") != "FAIL"
                or f1.get("evidence") is not True or list(f1.get("seeds", [])) != d5a_seeds(1)):  # fmt: skip
            raise SystemExit("refused: D5a evidence needs the pinned attempt-1 FAIL record "
                             "d5a.json (missing or not the attempt-1 record)")  # fmt: skip
    if "d5a" in later:  # the frozen D5a rule text is the current plan's, with or without d5
        h5a_rec = later["d5a"].get("d5_rule_text_sha256")
        if not isinstance(h5a_rec, str) or h5a_rec != d5_rule_text_sha256(plan_path):
            raise SystemExit("refused: d5_rule_text_sha256 differs from the current plan text")
    ledger_bind: dict[str, Any] = {}
    closure_bind: dict[str, Any] = {}
    entries: dict[int, Any] = {}
    ledger_raw = b""  # the one read of the ledger: parsed, digested and closure-checked
    if "d5a" in later:  # D5a seed binding whenever D5a evidence is present (with or without d5)
        if out is None or out.resolve() != canonical_b2_dir():
            raise SystemExit("refused: d5.json is consumed only from the canonical B2 record "
                             f"directory {B2_REL} (ledger authority)")  # fmt: skip
        led_p = canonical_b2_dir() / LEDGER_NAME
        if not led_p.is_file():
            raise SystemExit(f"refused: the canonical ledger {B2_REL}/{LEDGER_NAME} is missing")
        ledger_raw = led_p.read_bytes()
        ledger = json.loads(ledger_raw.decode("utf-8"))
        why = ledger_validate(ledger)
        if why is not None:
            raise SystemExit(f"refused: the canonical ledger is invalid: {why}")
        try:
            rel = str(led_p.resolve().relative_to(ROOT.resolve()))
        except ValueError:
            rel = str(led_p)
        ledger_bind = {"ledger_path": rel, "ledger_sha256": sha256_bytes(ledger_raw)}
        entries = {int(e["seed"]): e for e in ledger["entries"]}
        for attempt, rid in ((1, D5A_ATTEMPT1_RUN_ID), (2, later["d5a"].get("run_id"))):
            for sd in d5a_seeds(attempt):
                e = entries.get(sd)
                if (e is None or e.get("status") != "consumed" or e.get("purpose") != "D5a"
                        or not rid or e.get("run_id") != rid):  # fmt: skip
                    raise SystemExit("refused: D5a ledger state not consumed/mismatched "
                                     f"(attempt {attempt}, seed {sd})")  # fmt: skip
    if "d5" in later:
        d5 = later["d5"]
        d5_rid = d5.get("run_id")
        present, missing = d5.get("cases_present"), d5.get("cases_missing")
        d5_consumed = d5.get("ledger_consumed")
        if (not isinstance(present, list) or not isinstance(missing, list)
                or not isinstance(d5_consumed, list)
                or sorted([*present, *missing]) != sorted(D5B_ROWS)):  # fmt: skip
            raise SystemExit("refused: d5.json cases_present / cases_missing / ledger_consumed "
                             "do not partition the D5b cases")  # fmt: skip
        att = d5.get("attempts")
        if not isinstance(att, list) or not att or not all(isinstance(t, dict) for t in att):
            raise SystemExit("refused: d5.json carries no (well-formed) attempts manifest")
        plan = d5_stop_plan(att)  # the collector's reconstruction (refuses what it refuses)
        cum_rec = d5.get("cumulative_wall_s")
        if isinstance(cum_rec, bool) or not isinstance(cum_rec, (int, float)) \
                or abs(plan["cumulative_wall_s"] - float(cum_rec)) > 1.0e-6:  # fmt: skip
            raise SystemExit("refused: d5.json cumulative_wall_s differs from its attempts")
        for fld in ("budget_cutoff_index", "timed_out", "cases_present", "cases_missing"):
            if jcanon(d5.get(fld)) != jcanon(plan[fld]):
                raise SystemExit(f"refused: d5.json {fld} differs from the reconstruction from "
                                 "its attempts")  # fmt: skip
        if d5.get("status") != "INVALID":
            for _k, (_c, nm, _e) in D5B_ROWS.items():
                o = ((d5.get("outcomes") or {}).get("H5") or {}).get(nm, {})
                want = plan["per_ion_not_evaluable"].get(nm)
                if (want is None) != (o.get("outcome") != "NOT_EVALUABLE") or (
                        want is not None and o.get("reason") != want):  # fmt: skip
                    raise SystemExit(f"refused: d5.json H5 outcome of {nm} differs from the "
                                     "reconstruction from its attempts")  # fmt: skip
        closure_bind = {"d5_archive_closure": d5b_check_campaign(d5, ledger_raw)}  # records, chain,
        # witness, identity, rebuilt result, the ledger bytes, and the current archive closure
        for key, (c, name, _en) in D5B_ROWS.items():
            sd = seed(5, 10 * c)
            e = entries.get(sd)
            outcome_d = ((d5.get("outcomes") or {}).get("H5") or {}).get(name, {})
            reason = str(outcome_d.get("reason") or "")
            if key in present:
                ok = (e is not None and e.get("status") == "consumed"
                      and e.get("purpose") == "D5b" and bool(d5_rid)
                      and e.get("run_id") == d5_rid and sd in d5_consumed)  # fmt: skip
            else:
                ok = (e is not None and e.get("status") == "planned" and e.get("run_id") is None
                      and sd not in d5_consumed and outcome_d.get("outcome") == "NOT_EVALUABLE"
                      and reason.startswith("budget exceeded"))  # fmt: skip
            if not ok:
                raise SystemExit("refused: D5b ledger state not consumed/mismatched "
                                 f"(seed {sd}, case {key})")  # fmt: skip
        h5a, h5 = later["d5a"].get("d5_rule_text_sha256"), later["d5"].get("d5_rule_text_sha256")
        if not h5a or h5a != h5:
            raise SystemExit("refused: d5a.json and d5.json differ in d5_rule_text_sha256")
        if h5 != d5_rule_text_sha256(plan_path):
            raise SystemExit("refused: d5_rule_text_sha256 differs from the current plan text")
    if "d5" in later and later["d5"].get("status") == "INVALID":
        print(D5_INVALID_REFUSAL, file=sys.stderr)  # A-11 (6): D5 INVALID is a DEFECT STOP
        raise SystemExit(2)
    keys = ("code_sha", "table_id", "rule_text_sha256")
    for k in keys:
        vals = {json.dumps(r.get(k)) for r in records.values()}
        if len(vals) != 1:
            raise SystemExit(f"refused: the D-records differ in {k}")
    chain_used: dict[str, Any] = {}
    base = next(iter(records.values()))
    for name, r in later.items():
        for k in ("table_id", "rule_text_sha256"):
            if r.get(k) != base.get(k):
                raise SystemExit(f"refused: {name}.json differs from the D-records in {k}")
        if r.get("code_sha") == base.get("code_sha"):
            chain_used[name] = {"same_code_sha": True}
            continue
        path = None if chain is None else chain_path(
            chain, str(base.get("code_sha")), str(base.get("src_ionmc_tree")),
            str(r.get("src_ionmc_tree")))  # fmt: skip
        if path is None:
            raise SystemExit(f"refused: {name}.json src_ionmc_tree is not reached from the "
                             "records' SHA through the A-7 chain (clarification 3 (8))")  # fmt: skip
        chain_used[name] = {"same_code_sha": False, "records_code_sha": base.get("code_sha"),
                            "later_code_sha": r.get("code_sha"), "chain_path": path}  # fmt: skip
    if "d5" in later:
        records = {**records, "d5": later["d5"]}
    for name, r in records.items():
        if r.get("status") == "DEFECT_STOP":
            raise SystemExit(f"refused: {name} is a DEFECT STOP (an implementation finding)")
    if "d3" in records and not records["d3"].get("d3c", {}).get("pass"):
        raise SystemExit("refused: d3.json lacks a passing D3(c) self-check")
    if "d3a" not in records:
        raise SystemExit("refused: d3a.json missing (A-11 clarification 2 (2))")
    per: dict[str, Any] = {}
    for h, rec in (("H1", "d1"), ("H2", "d2"), ("H3", "d3"), ("H4", "d4")):
        if rec not in records:
            raise SystemExit(f"refused: {rec}.json missing")
        per[h] = records[rec]["outcomes"][h]
    per["H3"] = h3_combined(per["H3"], records["d3a"]["d3a"])
    status = {h: hypothesis_status(v) for h, v in per.items()}
    if "d5" in records:
        per["H5"] = records["d5"]["outcomes"]["H5"]
        status["H5"] = hypothesis_status(per["H5"])
    else:
        status["H5"] = "PENDING_D5"
    fired = [h for h, s in status.items() if s == "FIRED"]
    und = [h for h, s in status.items() if s == "UNDETERMINED"]
    if "PENDING_D5" in status.values():
        summary = "incomplete: D5 pending"
    elif fired:
        summary = "trigger fired: draft A-12 for " + ", ".join(fired)
    elif und:
        summary = "no trigger fired among the evaluable hypotheses; " + ", ".join(und) \
            + " undetermined"  # fmt: skip
    else:
        summary = "B2 diagnostics: no trigger fired"
    return {"per_hypothesis_projectile": {h: {p: v["outcome"] for p, v in d.items()}
                                          for h, d in per.items()},
            "hypothesis_status": status, "summary": summary,
            "d3a": {k: records["d3a"]["d3a"][k] for k in ("result", "affected_projectiles")},
            "H3_detail": per["H3"], "d5_chain": chain_used, "H5_detail": per.get("H5"), **ledger_bind,
            **closure_bind,
            **({"d5a_run_id": later["d5a"].get("run_id"),
                "d5a_sha256": d5a_sha256,
                "d5a_attempt1_run_id": D5A_ATTEMPT1_RUN_ID} if "d5a" in later else {}),
            "records": {k: {"rule_text_sha256": v.get("rule_text_sha256")}
                        for k, v in records.items()}}  # fmt: skip


# --- D3(a) record (A-11 clarification 2 (2)) ---------------------------------------------------
NUCFRG2_EQ_REL = "validation/results/nuclear/v3-009/nucfrg2-equations.md"
ION_PARTITION_REL = "src/ionmc/nuclear/ion_partition.py"
TP3533_PREFIX = "9872a9c3"
TP3533_ACQUISITION_ID = "9872a9c34ea54e14a7c45616260e46c3"
TP3533_PDF_SHA256 = "b92c992112ee72f9ad41ca3a2a89b6527bd9fc55d00ab6ad92ba61af95d99e49"
AUDIT_SCHEMA = "ionmc-v3009-b2-d3a-audit-1"
AUDIT_REL = DATA_REL + "/d3a-audit.json"
AUDIT_SHA256 = "81f78cae61f8727b40ec19d655c8d8842953f5abc46635747f56fcb953afac9f"
"""sha256 of the committed canonical blind audit (HEAD 7804eeb1; REVIEW-776574e1)."""
REPRO_SCHEMA = "ionmc-v3009-b2-qual6-reproduction-1"
QUAL6_REFERENCE_REL = "validation/results/nuclear/v3-009/qual6-attempt-3.json"
AUDIT_FIELDS = ("page", "equation", "nucfrg2_equations_line", "ion_partition_line", "description",
                "confirmed", "affected_projectiles")  # fmt: skip
QUAL6_TOL = 1e-9
EQUATION_IDS: tuple[str, ...] = (*(str(i) for i in range(1, 40)), "59", "60",
                                 *(f"A{i}" for i in range(1, 14)))  # fmt: skip
"""The frozen D3(a) equation set: TP-3533 eqs (1)-(39), (59)-(60), (A1)-(A13) (54 ids)."""
QUAL6_REPRO_REL = "validation/scripts/nuclear/v3009_qual6_reproduce.py"
REPRO_COMPARED = ("max_abs_deviation", "max_abs_deviation_field", "reproduced", "reference_sha256",
                  "module_sha256_working_tree", "module_sha256_recorded", "verdict_recorded",
                  "code_sha", "schema")  # fmt: skip


def _refuse(msg: str) -> None:
    print(f"refused: {msg}", file=sys.stderr)
    raise SystemExit(2)


def _proj_key(x: Any) -> str:
    k = PROJ_NAME.get(str(x), str(x))
    if k not in PROJ:
        _refuse(f"unknown projectile {x!r} in the audit file")
    return k


def _git_bytes(*args: str) -> bytes | None:
    r = subprocess.run(["git", *args], cwd=ROOT, capture_output=True, check=False)
    return r.stdout if r.returncode == 0 else None


def _resolve_commit(sha: str) -> str:
    """The commit ``sha`` must exist in the repository (``git cat-file -e <sha>^{commit}``);
    returns the commit used for the blob lookups."""
    if _git_bytes("cat-file", "-e", f"{sha}^{{commit}}") is None:
        _refuse(f"audited_head {sha} is not a commit of this repository")
    return sha


def _audit_bytes() -> tuple[bytes, dict[str, str]]:
    """The canonical audit: working-tree bytes must hash to ``AUDIT_SHA256`` and equal the
    committed blob at HEAD."""
    raw = (ROOT / AUDIT_REL).read_bytes()
    wt = sha256_bytes(raw)
    blob = _git_bytes("show", f"HEAD:{AUDIT_REL}")
    head_sha = sha256_bytes(blob) if blob is not None else None
    if wt != AUDIT_SHA256:
        _refuse(f"audit {AUDIT_REL} sha256 {wt} != canonical {AUDIT_SHA256}")
    if head_sha != wt:
        _refuse(f"audit {AUDIT_REL} working tree differs from the committed blob at HEAD")
    return raw, {"audit_file": AUDIT_REL, "audit_sha256_constant": AUDIT_SHA256,
                 "audit_sha256_working_tree": wt, "audit_sha256_head_blob": head_sha or ""}


def _check_audit(audit: Mapping[str, Any]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Fail-closed audit provenance (REVIEW-3081adb1): schema, TP-3533 acquisition id and PDF
    sha256 (whole strings), item fields, confirmed items with int line numbers and non-empty
    affected projectiles, and n_agree + n_confirmed == len(equations_checked) (unconfirmed notes
    count as agree)."""
    if audit.get("schema") != AUDIT_SCHEMA:
        _refuse(f"audit schema {audit.get('schema')!r} != {AUDIT_SCHEMA!r}")
    if audit.get("acquisition_id") != TP3533_ACQUISITION_ID:
        _refuse(f"audit acquisition_id {audit.get('acquisition_id')!r} is not TP-3533 "
                f"{TP3533_ACQUISITION_ID}")  # fmt: skip
    if audit.get("pdf_sha256") != TP3533_PDF_SHA256:
        _refuse(f"audit pdf_sha256 {audit.get('pdf_sha256')!r} != {TP3533_PDF_SHA256}")
    disc, eqs, n_agree = audit.get("discrepancies"), audit.get("equations_checked"), \
        audit.get("n_agree")  # fmt: skip
    if not isinstance(disc, list) or not isinstance(eqs, list) or not isinstance(n_agree, int) \
            or isinstance(n_agree, bool):  # fmt: skip
        _refuse("the audit file needs lists discrepancies / equations_checked and an int n_agree")
    assert isinstance(disc, list) and isinstance(eqs, list) and isinstance(n_agree, int)
    if len(eqs) != len(EQUATION_IDS) or set(map(str, eqs)) != set(EQUATION_IDS) or \
            len(set(map(str, eqs))) != len(eqs):  # fmt: skip
        _refuse("equations_checked is not exactly the frozen set (1)-(39), (59)-(60), (A1)-(A13)")
    head = audit.get("audited_head")
    if not (isinstance(head, str) and len(head) == 40
            and all(c in "0123456789abcdef" for c in head)):  # fmt: skip
        _refuse(f"audited_head {head!r} is not a 40-hex commit")
    assert isinstance(head, str)
    commit = _resolve_commit(head)
    for key, rel in (("nucfrg2_equations_sha256", NUCFRG2_EQ_REL),
                     ("ion_partition_sha256", ION_PARTITION_REL)):  # fmt: skip
        cur = sha256_bytes((ROOT / rel).read_bytes())
        if audit.get(key) != cur:
            _refuse(f"audit {key} {audit.get(key)!r} != sha256 of the current {rel} ({cur})")
        blob = _git_bytes("show", f"{commit}:{rel}")
        if blob is None or sha256_bytes(blob) != audit.get(key):
            _refuse(f"audit {key} != sha256 of {rel} at audited_head {head}")
    seen: set[str] = set()
    for d in disc:
        q = str(d.get("equation"))
        if q not in EQUATION_IDS:
            _refuse(f"discrepancy equation {q!r} is not in the frozen set")
        if q in seen:
            _refuse(f"duplicate discrepancy equation {q!r}")
        seen.add(q)
    items = []
    for d in disc:
        miss = [f for f in AUDIT_FIELDS if f not in d]
        if miss or not isinstance(d["confirmed"], bool) or \
                not isinstance(d["affected_projectiles"], list):  # fmt: skip
            _refuse(f"malformed audit item (missing {miss})")
        if d["confirmed"]:
            if not d["affected_projectiles"]:
                _refuse(f"confirmed discrepancy at eq. {d['equation']} names no projectile")
            for f in ("nucfrg2_equations_line", "ion_partition_line"):
                if not isinstance(d[f], int) or isinstance(d[f], bool):
                    _refuse(f"confirmed discrepancy at eq. {d['equation']}: {f} is not an int")
        items.append({f: d[f] for f in AUDIT_FIELDS}
                     | {"affected_projectiles": [_proj_key(p) for p in d["affected_projectiles"]]})
    n_conf = sum(1 for d in items if d["confirmed"])
    if n_agree + n_conf != len(eqs):
        _refuse(f"n_agree {n_agree} + confirmed {n_conf} != equations_checked {len(eqs)}")
    return items, {"schema": AUDIT_SCHEMA, "acquisition_id": TP3533_ACQUISITION_ID,
                   "pdf_sha256": TP3533_PDF_SHA256, "n_equations_checked": len(eqs),
                   "n_agree": n_agree, "n_confirmed": n_conf,
                   "n_unconfirmed_notes": len(items) - n_conf, "audited_head": head,
                   "audited_head_is_commit": True, "audited_head_blobs_match": True,
                   "nucfrg2_equations_sha256": audit["nucfrg2_equations_sha256"],
                   "ion_partition_sha256": audit["ion_partition_sha256"],
                   "equations_checked": list(EQUATION_IDS)}  # fmt: skip


def load_qual6_reproducer() -> Any:
    """``v3009_qual6_reproduce.py`` loaded by path (read-only)."""
    name = "v3009_qual6_reproduce"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, HERE / "v3009_qual6_reproduce.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def qual6_ame_table() -> Any:
    """The AME table exactly as ``v3009_qual6_reproduce.main`` loads it."""
    from ionmc.data import ame, cache

    path = cache.verify("ame2020-mass", cache.resolve_cache_dir())
    return ame.load_ame2020(Path(path).read_text())


def _check_repro(repro: Mapping[str, Any]) -> dict[str, Any]:
    """Fail-closed QUAL-6 reproduction: the file is not trusted; the reproduction is re-run with
    ``v3009_qual6_reproduce.build`` and the file must equal the fresh values (REVIEW-b6d4f995)."""
    fresh = load_qual6_reproducer().build(qual6_ame_table())
    head = code_identity()["code_sha"]
    if fresh.get("code_sha") != head:
        _refuse(f"QUAL-6 rerun code_sha {fresh.get('code_sha')!r} != HEAD {head}")
    for k in REPRO_COMPARED:
        if k not in fresh or repro.get(k) != fresh[k]:
            _refuse(f"QUAL-6 reproduction {k} {repro.get(k)!r} != rerun {fresh.get(k)!r}")
    if repro.get("not_a_clinical_claim") is not True:
        _refuse("QUAL-6 reproduction lacks not_a_clinical_claim: true")
    want = {
        "schema": REPRO_SCHEMA,
        "code_sha": code_identity()["code_sha"],
        "reference_file": QUAL6_REFERENCE_REL,
        "reference_sha256": sha256_bytes((ROOT / QUAL6_REFERENCE_REL).read_bytes()),
        "module_sha256_working_tree": sha256_bytes((ROOT / ION_PARTITION_REL).read_bytes()),
    }
    for k, v in want.items():
        if repro.get(k) != v:
            _refuse(f"QUAL-6 reproduction {k} {repro.get(k)!r} != {v!r}")
    tol, rep, dev = repro.get("tolerance"), repro.get("reproduced"), repro.get("max_abs_deviation")
    if not isinstance(tol, (int, float)) or float(tol) != QUAL6_TOL:
        _refuse(f"QUAL-6 reproduction tolerance {tol!r} != 1e-9")
    if not isinstance(rep, bool) or not isinstance(dev, (int, float)) or isinstance(dev, bool):
        _refuse("QUAL-6 reproduction needs a bool reproduced and a number max_abs_deviation")
    assert isinstance(dev, (int, float))
    if rep != (float(dev) <= QUAL6_TOL):
        _refuse("QUAL-6 reproduction: reproduced is inconsistent with max_abs_deviation")
    return want | {"tolerance": QUAL6_TOL, "reproduced": rep, "max_abs_deviation": float(dev),
                   "rerun": {k: fresh[k] for k in REPRO_COMPARED}}


def run_d3a(repro_path: Path) -> dict[str, Any]:
    """Ingest the canonical blind audit (``AUDIT_REL``, bound by ``AUDIT_SHA256`` and the HEAD
    blob) and the QUAL-6 reproduction result; every provenance mismatch exits 2 before anything
    is written."""
    a_raw, audit_binding = _audit_bytes()
    r_raw = repro_path.read_bytes()
    audit, repro = json.loads(a_raw), json.loads(r_raw)
    items, audit_checked = _check_audit(audit)
    repro_checked = _check_repro(repro)
    affected = sorted({p for d in items if d["confirmed"] for p in d["affected_projectiles"]})
    return {"d3a": {
        "acquisition_id": TP3533_ACQUISITION_ID, "acquisition_id_prefix": TP3533_PREFIX,
        "audit_checked": audit_checked, "qual6_reproduction_checked": repro_checked,
        "nucfrg2_equations_sha256": sha256_bytes((ROOT / NUCFRG2_EQ_REL).read_bytes()),
        "ion_partition_sha256": sha256_bytes((ROOT / ION_PARTITION_REL).read_bytes()),
        "audit_binding": audit_binding, "audit_file_sha256": sha256_bytes(a_raw),
        "qual6_reproduction_file": repro_path.name,
        "qual6_reproduction_file_sha256": sha256_bytes(r_raw),
        "qual6_reproduction": {f: repro_checked[f] for f in ("reference_file",
                               "max_abs_deviation", "tolerance", "reproduced")},
        "discrepancies": items, "result": "DISCREPANCY" if affected else "AGREE",
        "affected_projectiles": affected,
        "note": "reproducibility only; QUAL-6 is not re-graded"}, "hypothesis": "H3"}  # fmt: skip


# --- seed ledger (A-11: registered before any run; SEED-1-style collision guard) --------------
LEDGER_NAME = "seed-ledger.json"
FRAG9_LEDGER = ROOT / "validation/results/nuclear/v3-009/seed-ledger.json"
PERFCAL_LEDGER = ROOT / "benchmarks/results/perf-calibration-1/seed-ledger.json"
TOPAS_RANGE = (20907000, 20909999)  # TOPAS bases 20907000 + 100 part + case
N_D1_NODES, N_D2_NODES = 9, 3
D5B_CASES = {1: "He 220", 2: "C 400", 3: "O 400"}
D5A_ENERGIES = (100.0, 200.0, 300.0)  # proton energies [MeV] of D5a, j = 0, 1, 2 (seed(5, j))
D5A_ATTEMPT1_RUN_ID = "d5a-94dd21e7-20261220T094312Z"
D5A_ATTEMPT1_SHA256 = "c0af2d0bac8f79ec28faf801ae8ed91faae32e7f2704b3abc824147869c7a4b8"
D5A_ATTEMPT1_CODE = "94dd21e7"
D5A_ATTEMPT2_RUN_ID = "d5a-bf6bae35-20261220T113637Z"
D5A_ATTEMPT2_SHA256 = "7c44c02cca2429ab6ec1c203af4ae74dcb675082c874dfb78c91c30d23540d65"
D5A_ATTEMPT2_CODE = "bf6bae35"
D5A_RECORD = {1: "d5a.json", 2: "d5a-2.json"}
D5A_GUARD_RULE = "A-11 DEFECT STOP amendment D5a-1"
"""Attempt 1 (seeds 30092500-502) is the recorded FAIL ``b2/d5a.json`` (never re-graded, pinned by
its sha256); attempt 2 (seeds 30092503-505) writes ``b2/d5a-2.json`` (amendment D5a-1)."""


def d5a_seeds(attempt: int) -> list[int]:
    """The three D5a seeds (100 / 200 / 300 MeV) of ``attempt`` (1 or 2): seed(5, 3 (attempt - 1) + j)."""
    return [seed(5, 3 * (attempt - 1) + j) for j in range(len(D5A_ENERGIES))]


def planned_entries() -> list[dict[str, Any]]:
    """Every b2diag seed the d1 / d2 subcommands draw plus the D5b host seeds 30092500 + 10 case
    (= seed(5, 10 case)), the D5a attempt-1 seeds 30092500 + j (clarification 3 (7)) and, appended
    last, the D5a attempt-2 seeds 30092503 + j (amendment D5a-1; only these carry ``attempt``)."""
    out = [{"seed": seed(1, j), "d": 1, "j": j, "purpose": f"D1(d) MC check node j={j}"}
           for j in range(N_D1_NODES)]  # fmt: skip
    out += [{"seed": seed(2, j), "d": 2, "j": j, "purpose": f"D2(ii) samples node j={j}"}
            for j in range(N_D2_NODES)]  # fmt: skip
    out += [{"seed": seed(5, 10 * c), "d": 5, "j": 10 * c, "purpose": "D5b", "case": c,
             "case_label": D5B_CASES[c]} for c in D5B_CASES]  # fmt: skip
    out += [{"seed": seed(5, j), "d": 5, "j": j, "purpose": "D5a", "case": j,
             "case_label": f"p {int(en)} MeV"} for j, en in enumerate(D5A_ENERGIES)]  # fmt: skip
    out += [{"seed": seed(5, 3 + j), "d": 5, "j": 3 + j, "purpose": "D5a", "case": j,
             "case_label": f"p {int(en)} MeV", "attempt": 2}
            for j, en in enumerate(D5A_ENERGIES)]  # fmt: skip
    for e in out:
        e.update(status="planned", run_id=None)
    return out


def ledger_doc() -> dict[str, Any]:
    return {"schema": 1, "family": SEED_FAMILY, "base": SEED_BASE, "entries": planned_entries(),
            "rule": "seed = 30092000 + 100 d + j (A-11 item (3)); D5b 30092500 + 10 case",
            "footer": FOOTER}  # fmt: skip


def _ledger_seeds(path: Path) -> set[int]:
    if not path.is_file():
        raise SystemExit(f"refused: collision guard cannot read {path}")
    doc = json.loads(path.read_text(encoding="utf-8"))
    return {int(e["seed"]) for e in doc.get("entries", []) if e.get("seed") is not None}


def collision_guard(seeds: Iterable[int]) -> None:
    """Exit 2 if a b2diag seed is in the frag9 ledger (all entries), the perfcal1 ledger, or the
    TOPAS base range; called before any table load."""
    frag9, perf = _ledger_seeds(FRAG9_LEDGER), _ledger_seeds(PERFCAL_LEDGER)
    bad = []
    for sd in seeds:
        if sd in frag9:
            bad.append(f"{sd} in frag9 ledger")
        if sd in perf:
            bad.append(f"{sd} in perfcal1 ledger")
        if TOPAS_RANGE[0] <= sd <= TOPAS_RANGE[1]:
            bad.append(f"{sd} in the TOPAS base range")
    if bad:
        print("refused: b2diag seed collision (renumber by clarification):", *bad,
              sep="\n  ", file=sys.stderr)  # fmt: skip
        raise SystemExit(2)


def _strip(entries: Sequence[Mapping[str, Any]]) -> list[dict[str, Any]]:
    return [{k: v for k, v in e.items() if k not in ("status", "run_id")} for e in entries]


def d5a_attempt1_problem(raw: bytes) -> str | None:
    """None if ``raw`` (the bytes of ``b2/d5a.json``) is the pinned attempt-1 FAIL record (amendment
    D5a-1): sha256 pin, run_id, status FAIL, evidence true, ledger_consumed false, seeds, code."""
    if sha256_bytes(raw) != D5A_ATTEMPT1_SHA256:
        return "d5a.json is not the pinned attempt-1 FAIL record (sha256 differs)"
    try:
        rec = json.loads(raw)
    except ValueError:
        return "d5a.json is not JSON"
    if not isinstance(rec, dict):
        return "d5a.json is not an object"
    if rec.get("run_id") != D5A_ATTEMPT1_RUN_ID:
        return "d5a.json run_id differs from the attempt-1 run_id"
    if rec.get("status") != "FAIL" or rec.get("evidence") is not True:
        return "d5a.json is not an evidence record with status FAIL"
    if rec.get("ledger_consumed") is not False:
        return "d5a.json ledger_consumed is not false"
    if list(rec.get("seeds", [])) != d5a_seeds(1):
        return "d5a.json seeds are not the attempt-1 seeds"
    if not str(rec.get("code_sha", "")).startswith(D5A_ATTEMPT1_CODE):
        return "d5a.json code_sha is not the attempt-1 code"
    return None


def d5a_attempt2_problem(raw: bytes) -> str | None:
    """None if ``raw`` (the bytes of ``b2/d5a-2.json``) is the pinned attempt-2 PASS record
    (amendment D5a-1): sha256 pin, run_id, status PASS, evidence true, ledger_consumed true,
    attempt 2, seeds, code."""
    if sha256_bytes(raw) != D5A_ATTEMPT2_SHA256:
        return "d5a-2.json is not the pinned attempt-2 record (sha256 differs)"
    try:
        rec = json.loads(raw)
    except ValueError:
        return "d5a-2.json is not JSON"
    if not isinstance(rec, dict):
        return "d5a-2.json is not an object"
    if rec.get("run_id") != D5A_ATTEMPT2_RUN_ID:
        return "d5a-2.json run_id differs from the attempt-2 run_id"
    if rec.get("status") != "PASS" or rec.get("evidence") is not True:
        return "d5a-2.json is not an evidence record with status PASS"
    if rec.get("ledger_consumed") is not True:
        return "d5a-2.json ledger_consumed is not true"
    if rec.get("attempt") != 2:
        return "d5a-2.json attempt is not 2"
    if list(rec.get("seeds", [])) != d5a_seeds(2):
        return "d5a-2.json seeds are not the attempt-2 seeds"
    if not str(rec.get("code_sha", "")).startswith(D5A_ATTEMPT2_CODE):
        return "d5a-2.json code_sha is not the attempt-2 code"
    return None


def cmd_consume_failed_d5a(out: Path) -> int:
    """``seeds --consume-failed-d5a`` (amendment D5a-1 (4)): bind the attempt-1 seeds to the
    attempt-1 run_id in the ledger.  Refused unless ``out/d5a.json`` is the pinned FAIL record, the
    ledger is valid (complete planned set), the three entries are still planned with run_id None
    and no seed is already consumed."""
    p = out / D5A_RECORD[1]
    if not p.is_file():
        print(f"refused: {p} missing", file=sys.stderr)
        raise SystemExit(2)
    why = d5a_attempt1_problem(p.read_bytes())
    if why is not None:
        print(f"refused: {why}", file=sys.stderr)
        raise SystemExit(2)
    sds = d5a_seeds(1)
    doc = ledger_require(out, sds)
    ledger_refuse_consumed(doc, sds)
    ledger_consume(out, doc, sds, D5A_ATTEMPT1_RUN_ID)
    return 0


def cmd_seeds(out: Path, consume_failed_d5a: bool = False) -> int:
    require_clean_tree()
    if consume_failed_d5a:
        return cmd_consume_failed_d5a(out)
    doc = ledger_doc()
    collision_guard(e["seed"] for e in doc["entries"])
    path = out / LEDGER_NAME
    if path.is_file():
        old = json.loads(path.read_text(encoding="utf-8"))
        old_e, new_e = old.get("entries", []), doc["entries"]
        if _strip(old_e) != _strip(new_e)[:len(old_e)] or \
                {k: old.get(k) for k in ("schema", "family", "base")} != \
                {k: doc[k] for k in ("schema", "family", "base")}:  # fmt: skip
            print(f"refused: {path} exists with different entries", file=sys.stderr)
            raise SystemExit(2)
        if len(old_e) < len(new_e):  # a planned tail the committed ledger lacks (D5a): appended,
            old["entries"] = [*old_e, *new_e[len(old_e):]]  # every existing entry byte-identical
            write_json(path, old)
        return 0  # otherwise kept as is (statuses preserved)
    write_json(path, doc)
    return 0


def canonical_b2_dir() -> Path:
    return (ROOT / B2_REL).resolve()


def ledger_validate(doc: Mapping[str, Any]) -> str | None:
    """None if ``doc`` is a well-formed b2 ledger, else the reason: the schema / family / base
    header, the COMPLETE planned entry set (same order, identical apart from status and run_id),
    every status planned or consumed, a consumed entry with a non-empty string run_id and a planned
    entry with run_id None."""
    if doc.get("schema") != 1 or doc.get("family") != SEED_FAMILY or doc.get("base") != SEED_BASE:
        return "ledger header (schema / family / base) differs from the b2diag ledger"
    entries = doc.get("entries")
    if not isinstance(entries, list) or not all(isinstance(e, Mapping) for e in entries):
        return "ledger entries missing or malformed"
    if _strip(entries) != _strip(planned_entries()):
        return "ledger entries differ from the complete planned set"
    for e in entries:
        st, rid = e.get("status"), e.get("run_id")
        if st == "consumed":
            if not isinstance(rid, str) or not rid:
                return f"consumed entry (seed {e.get('seed')}) lacks a run_id"
        elif st == "planned":
            if rid is not None:
                return f"planned entry (seed {e.get('seed')}) carries a run_id"
        else:
            return f"entry (seed {e.get('seed')}) has status {st!r}"
    return None


def ledger_require(out: Path, seeds: Sequence[int]) -> dict[str, Any]:
    """The b2 ledger must exist, be valid (``ledger_validate``) and list every seed as planned or
    consumed (exit 2 otherwise)."""
    path = out / LEDGER_NAME
    if not path.is_file():
        print(f"refused: {path} missing (run the seeds subcommand and commit it)", file=sys.stderr)
        raise SystemExit(2)
    doc: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    why = ledger_validate(doc)
    if why is not None:
        print(f"refused: the b2 ledger {path} is invalid: {why}", file=sys.stderr)
        raise SystemExit(2)
    have = {int(e["seed"]): e for e in doc.get("entries", [])}
    for sd in seeds:
        if sd not in have or have[sd].get("status") not in ("planned", "consumed"):
            print(f"refused: seed {sd} is not planned / consumed in {path}", file=sys.stderr)
            raise SystemExit(2)
    return doc


def ledger_refuse_consumed(doc: Mapping[str, Any], seeds: Sequence[int]) -> None:
    """Exit 2 if any of ``seeds`` is already consumed: a consumed seed is never re-consumed and its
    run_id never rebound (A-11 R1 / R4; a second D5a or d5b-collect pass is refused)."""
    want = set(seeds)
    used = [e for e in doc.get("entries", [])
            if int(e["seed"]) in want and e.get("status") == "consumed"]  # fmt: skip
    if used:
        print("refused: already consumed (never re-consumed / rebound):",
              *[f"seed {e['seed']} run_id {e.get('run_id')}" for e in used],
              sep="\n  ", file=sys.stderr)  # fmt: skip
        raise SystemExit(2)


def ledger_consume(out: Path, doc: dict[str, Any], seeds: Sequence[int], run_id: str) -> None:
    want = set(seeds)
    for e in doc["entries"]:
        if int(e["seed"]) in want:
            e["status"], e["run_id"] = "consumed", run_id
    write_json(out / LEDGER_NAME, doc)


# --- A-12 discriminator D-A (subcommand a12) ---------------------------------------------------
A12_CANDIDATE_ID = "d89fb4213fd1bfdb78f5b6d662fa7b2a5877002ce60c2b75fca3202d95587f8a"
A12_DEFAULT_PREFIX = "d882c587"  # the default table (arm B) is TABLE_ID; its prefix is checked too
A12_RECORD_SHA256 = {
    "S11": "acfd617cb892fd491680db9d77ffd4d835f4617f33133aeacd042730557c1736",
    "S12": "efa3a5cbefe41cd4faf7029b1f99d29383de85ff9f5ceda943cdb599d0de0ce2",
    "S13": "f828393ccd22f064043e62be7cccbac38a8d88d36d4d02339bc29324bb6b68c4",
    "S14": "d33105f1b6e4600e6b807deb04262363eac37794925df08b9a2ddb3f4ea2fb8b",
}  # fmt: skip
A12_PARA_MARKERS = ("(4) Fresh held-out discriminator D-A", "(c) Node N4 (water family")
A12_ALLOWANCE = ATT
A12_ARMS = ("B", "K", "N")
A12_S14_PARTIALS = {5: 1, 4: 2, 3: 3}  # S14 fragment Z -> model Delta Z = 6 - Z
A12_COMPONENTS = {"H": (("H", 1),), "C": (("C", 1),), "water": (("H", 2), ("O", 1))}
A12_BRANCH_DZ = {"K2": (4, 6), "K1": (1, 6)}  # Delta Z span a branch changes (arm N scaling)
A12_BRANCH_DOMAIN = {"K2": ("water", "rem"), "K1": ("C", "tot")}  # (family, group) in the sidecar


def a12_rule_text(plan_text: str) -> str:
    """The A-12 (4) paragraph and the clarification 1 (c) paragraph, each a single plan line found
    by its leading marker (exactly once), joined by newlines plus one final newline."""
    lines = plan_text.splitlines()
    paras = []
    for mk in A12_PARA_MARKERS:
        hits = [ln for ln in lines if ln.startswith(mk)]
        if len(hits) != 1:
            raise SystemExit(f"refused: the plan marker {mk!r} occurs {len(hits)} times")
        paras.append(hits[0])
    return "\n".join(paras) + "\n"


def a12_rule_text_sha256(plan_path: Path | None = None) -> str:
    p = plan_path or ROOT / PLAN_REL
    return sha256_bytes(a12_rule_text(p.read_text(encoding="utf-8")).encode("utf-8"))


def a12_load_records(data_dir: Path) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """S11-S14 transcription records; refused unless each file's sha256 is the committed one."""
    docs: dict[str, Any] = {}
    acqs = []
    for sid, want in A12_RECORD_SHA256.items():
        path = data_dir / f"{sid}.json"
        raw = path.read_bytes()
        got = sha256_bytes(raw)
        if got != want:
            raise SystemExit(f"refused: {path.name} sha256 {got} != committed {want}")
        doc = json.loads(raw)
        docs[sid] = doc
        try:
            rel = str(path.resolve().relative_to(ROOT))
        except ValueError:
            rel = str(path)
        acqs.append({"acquisition_id": doc.get("acquisition_id"), "role": "evaluation",
                     "data_origin": sid, "file": rel, "transcription_sha256": got,
                     "pdf_sha256": doc.get("pdf_sha256")})  # fmt: skip
    return docs, acqs


def a12_nodes(docs: Mapping[str, Any]) -> list[dict[str, Any]]:
    """N1-N4 from the committed records (A-12 (4), clarification 1 (c)); S11 is report-only."""
    s13 = next(r for r in docs["S13"]["tables"]["Table 1"]["rows"] if r["beam"] == "12C")
    s12 = next(r for r in docs["S12"]["tables"]["Table 1"]["rows"] if r["isotope"] == "12C")
    s14 = next(r for r in docs["S14"]["rows"] if r["quantity"] == "TCRCS")
    code_hi = 0.025  # S13 error code A: the upper end of the printed range 2.5 %
    if s13["sigma_err_code"] != "A":
        raise SystemExit("refused: S13 12C error code is not A")
    return [
        {"node": "N1", "target": "H", "energy_mev_u": float(s13["E_MeV_per_nucleon"]),
         "x_mb": float(s13["sigma_mb"]), "u_rel": code_hi, "branch": "K2",
         "record": "S13 Table 1 (liquid hydrogen column)"},
        {"node": "N2", "target": "H", "energy_mev_u": float(s12["E_per_A_MeV"]),
         "x_mb": float(s12["sigma_cc_H_mb"]),
         "u_rel": float(s12["sigma_cc_H_err_mb"]) / float(s12["sigma_cc_H_mb"]),
         "branch": "K2", "record": "S12 Table 1", "same_experiment_as": "N3"},
        {"node": "N3", "target": "C", "energy_mev_u": float(s12["E_per_A_MeV"]),
         "x_mb": float(s12["sigma_cc_C_mb"]),
         "u_rel": float(s12["sigma_cc_C_err_mb"]) / float(s12["sigma_cc_C_mb"]),
         "branch": "K1", "record": "S12 Table 1", "same_experiment_as": "N2"},
        {"node": "N4", "target": "water", "energy_mev_u": 168.0,
         "x_mb": float(s14["sigma_mb"]), "u_rel": float(s14["err_mb"]) / float(s14["sigma_mb"]),
         "branch": "K2", "record": "S14 (statistical only)"},
    ]  # fmt: skip


def _dz_sum(table: Any, el: str, e: float, lo: int, hi: int) -> float:
    """12C + el sum of the channel sigma [mb] with Delta Z = Z_P - Z_F in [lo, hi] at E/A: the
    table's own linear-in-ln(E/A) interpolation of the grid-node channel sums (``node_coefs``)."""
    p, t = _pt(table, "C", el)
    zp = PROJ["C"][0]
    dz = zp - table.arrays["chan_za"][p][:, 0]
    sel = (dz >= lo) & (dz <= hi)
    a = table.arrays["chan_sigma_mb"][p, t]
    return float(sum(c * float(a[g][sel].sum()) for g, c in node_coefs(table, e)))


def a12_sigma_cc(table: Any, target: str, e: float) -> tuple[float, float]:
    """Model sigma_cc interval [retained_cc, retained_cc + dropped] of 12C + target (water = 2 H
    + O, end by end) at E/A: the D4 definition (``d4_model``) in which the H4 trigger fired."""
    lo = hi = 0.0
    for el, n in A12_COMPONENTS[target]:
        a, b = d4_model(table, "C", el, e, None)["sigma_cc_interval_mb"]
        lo, hi = lo + n * a, hi + n * b
    return lo, hi


def a12_dz0_share(table: Any, el: str, e: float) -> float | None:
    """Delta Z = 0 retained share of sigma_eff of the 12C + el row at E/A (the D4 definition)."""
    se = lerp(table, "sigma_eff_mb", "C", el, e)
    return _dz_sum(table, el, e, 0, 0) / se if se > 0 else None


def a12_scaled_view(table: Any, rows: Sequence[str], lo: int, hi: int, s: float) -> Any:
    """In-memory copy (never persisted) of ``table`` with the Delta Z lo-hi channels of the 12C
    rows ``rows`` scaled by ``s``; every other channel untouched."""
    arrays = dict(table.arrays)
    sig = np.array(arrays["chan_sigma_mb"], copy=True)
    zp = PROJ["C"][0]
    for el in rows:
        p, t = _pt(table, "C", el)
        dz = zp - arrays["chan_za"][p][:, 0]
        sig[p, t][..., (dz >= lo) & (dz <= hi)] *= s
    arrays["chan_sigma_mb"] = sig
    return types.SimpleNamespace(arrays=arrays, projectiles=table.projectiles,
                                 elements=table.elements, _node=table._node)  # fmt: skip


def a12_arm_n(tab_b: Any, tab_k: Any, node: Mapping[str, Any]) -> dict[str, Any]:
    """Arm N at one node: the retained sum is over-applied, ret_N = ret_K + (ret_K - ret_B), by
    scaling the branch's Delta Z channels of the node's 12C rows in K (K2: Delta Z 4-6; K1:
    Delta Z 1-6); the dropped share of K is unchanged, so both interval ends shift by
    ret_K - ret_B.  The scale factor and the retained sums are recorded."""
    e, tgt = float(node["energy_mev_u"]), str(node["target"])
    lo, hi = A12_BRANCH_DZ[str(node["branch"])]
    int_b, int_k = a12_sigma_cc(tab_b, tgt, e), a12_sigma_cc(tab_k, tgt, e)
    r_b, r_k = int_b[0], int_k[0]
    rows = [el for el, _ in A12_COMPONENTS[tgt]]
    s_k = sum(n * _dz_sum(tab_k, el, e, lo, hi) for el, n in A12_COMPONENTS[tgt])
    base: dict[str, Any] = {"retained_mb": {"B": r_b, "K": r_k}, "interval_mb": {"B": list(int_b),
            "K": list(int_k)}, "scaled_rows": rows, "dz_span": [lo, hi],
            "scaled_sum_k_mb": s_k}  # fmt: skip
    if s_k <= 0.0:
        return base | {"m": int_k, "scale": None, "retained_mb": base["retained_mb"] | {"N": r_k},
                       "interval_mb": base["interval_mb"] | {"N": list(int_k)},
                       "degenerate": "scaled channel sum is zero"}  # fmt: skip
    sc = 1.0 + (r_k - r_b) / s_k
    int_n = a12_sigma_cc(a12_scaled_view(tab_k, rows, lo, hi, sc), tgt, e)
    tol = SELF_CHECK_TOL * max(abs(r_k), 1.0)
    if abs((int_n[0] - r_k) - (r_k - r_b)) > tol:
        raise SystemExit(f"refused: arm N construction at {node['node']} violates ret_N - ret_K "
                         f"= ret_K - ret_B ({int_n[0] - r_k!r} vs {r_k - r_b!r})")  # fmt: skip
    return base | {"m": int_n, "scale": sc, "retained_mb": base["retained_mb"] | {"N": int_n[0]},
                   "interval_mb": base["interval_mb"] | {"N": list(int_n)},
                   "degenerate": None}  # fmt: skip


def a12_domain_flags(table: Any, e: float) -> dict[str, bool]:
    """Per branch: E/A inside the span of the calibration points of the group the branch changes
    (candidate sidecar ``calibration.domains``): K2 = water rem, K1 = C tot."""
    doms = table.info["calibration"]["6-12"]["domains"]
    out = {}
    for br, (fam, grp) in A12_BRANCH_DOMAIN.items():
        (d,) = [d for d in doms if d["family"] == fam and d["group"] == grp]
        out[br] = bool(float(d["e_min_mev_u"]) <= e <= float(d["e_max_mev_u"]))
    return out


def a12_decision_k2(b_dev: bool, k_dev: bool, n_dev: bool) -> str:
    """A-12 (4) as corrected by review 3, applied at the single in-domain node N4."""
    if k_dev:
        return "REJECTED"
    if not n_dev or not b_dev:
        return "NON_DISCRIMINATING"
    return "ACCEPTED_SINGLE_NODE"


def _a12_arm(m: tuple[float, float], x: float, u: float) -> dict[str, Any]:
    r = deviation(m, x, u, A12_ALLOWANCE)
    return {k: r[k] for k in ("m", "x", "u_rel", "a", "d", "deviates")}


def _a12_node_arms(tab_b: Any, tab_k: Any, node: Mapping[str, Any]) -> dict[str, Any]:
    e, tgt = float(node["energy_mev_u"]), str(node["target"])
    n = a12_arm_n(tab_b, tab_k, node)
    ms = {"B": a12_sigma_cc(tab_b, tgt, e), "K": a12_sigma_cc(tab_k, tgt, e), "N": tuple(n["m"])}
    arms = {a: _a12_arm(m, float(node["x_mb"]), float(node["u_rel"])) for a, m in ms.items()}
    return {"arms": arms, "arm_n": {k: v for k, v in n.items() if k != "m"}}


def a12_energy_mean(table: Any, e_in: float, e_out: float) -> tuple[float, float]:
    """Mean of the model sigma_cc,water interval (each end) over e_out -> e_in, UNIFORM IN ENERGY:
    trapezoid over the piecewise points {e_out, table grid nodes strictly inside, e_in}.  This is NOT
    the path-length-weighted thick-target observable of S14 (which weights by 1/S(E), the inverse
    water stopping power); it is recorded as information only (review REVIEW-f6da36c1)."""
    grid = [float(g) for g in table.arrays["grid_e_per_u"] if e_out < float(g) < e_in]
    es = [e_out, *grid, e_in]
    ms = [a12_sigma_cc(table, "water", e) for e in es]

    def mean(k: int) -> float:
        area = sum(0.5 * (ms[i][k] + ms[i + 1][k]) * (es[i + 1] - es[i])
                   for i in range(len(es) - 1))  # fmt: skip
        return area / (e_in - e_out)

    return mean(0), mean(1)


def run_a12(tab_b: Any, tab_k: Any, docs: Mapping[str, Any]) -> dict[str, Any]:
    nodes_out: list[dict[str, Any]] = []
    for node in a12_nodes(docs):
        e = float(node["energy_mev_u"])
        rec = dict(node) | _a12_node_arms(tab_b, tab_k, node)
        rec["model_function"] = "a12_sigma_cc: D4 sigma_cc interval [retained, retained + dropped]"
        rec["in_domain"] = a12_domain_flags(tab_k, e)
        rec["dz0_share_of_sigma_eff"] = {
            tag: {el: a12_dz0_share(t, el, e) for el in ("H", "C", "O")}
            for tag, t in (("B", tab_b), ("K", tab_k))}  # fmt: skip
        nodes_out.append(rec)
    by = {n["node"]: n for n in nodes_out}
    n4 = by["N4"]
    arms4 = {a: bool(n4["arms"][a]["deviates"]) for a in A12_ARMS}
    k2_in = [n["node"] for n in nodes_out if n["branch"] == "K2" and n["in_domain"]["K2"]]
    k1_in = [n["node"] for n in nodes_out if n["branch"] == "K1" and n["in_domain"]["K1"]]
    if k1_in:
        raise SystemExit(f"refused: K1 in-domain node(s) {k1_in}: no decision rule in the plan")
    if k2_in == ["N4"]:
        k2: dict[str, Any] = {"decision": a12_decision_k2(arms4["B"], arms4["K"], arms4["N"]),
                              "node": "N4", "arm_deviates": arms4}  # fmt: skip
        if k2["decision"] == "ACCEPTED_SINGLE_NODE":
            k2["labels"] = ["single-node", "same-technique"]
    else:
        k2 = {"decision": "UNVALIDATED", "in_domain_nodes": k2_in, "arm_deviates": arms4}
    decisions = {
        "K2": k2,
        "K1": {"decision": "UNVALIDATED", "reason": "no in-domain node", "in_domain_nodes": k1_in,
               "N3_information": {a: by["N3"]["arms"][a] for a in A12_ARMS}},  # fmt: skip
        "b_outcomes": "information at every node (not a re-grade)",
    }
    s11 = next(iter(docs["S11"]["tables"]["Table I"]["rows"]))
    s11n = {"node": "S11", "target": "C", "energy_mev_u": float(s11["E_per_A_MeV"]),
            "x_mb": float(s11["sigma_cc_mb"]),
            "u_rel": float(s11["sigma_cc_err_mb"]) / float(s11["sigma_cc_mb"]),
            "branch": "K1", "note": "same group and facility as S12, not an independent node"}
    s14 = next(r for r in docs["S14"]["rows"] if r["quantity"] == "TCRCS")
    e_in, e_out = float(s14["E_in_MeV_per_u"]), float(s14["E_out_MeV_per_u"])
    x14, u14 = float(s14["sigma_mb"]), float(s14["err_mb"]) / float(s14["sigma_mb"])
    partials = []
    for r in (r for r in docs["S14"]["rows"] if r["quantity"] == "partial"):
        dzp = A12_S14_PARTIALS[int(r["fragment_Z"])]
        mod = {tag: sum(n * _dz_sum(t, el, 168.0, dzp, dzp) for el, n in A12_COMPONENTS["water"])
               for tag, t in (("B", tab_b), ("K", tab_k))}  # fmt: skip
        partials.append({"fragment_Z": int(r["fragment_Z"]), "delta_z": dzp,
                         "x_mb": float(r["sigma_mb"]), "err_mb": float(r["err_mb"]),
                         "model_mb": mod, "note": "information (statistical only)"})  # fmt: skip
    report = {
        "N2_N3_same_experiment": True,
        "S11": dict(s11n) | _a12_node_arms(tab_b, tab_k, s11n)
               | {"in_domain": a12_domain_flags(tab_k, float(s11["E_per_A_MeV"]))},  # fmt: skip
        "energy_mean_water": {
            "label": "uniform-in-energy mean over the table grid; NOT the path-length-weighted "
                     "thick-target observable (which weights by 1/S(E)); information only",
            "e_in_mev_u": e_in, "e_out_mev_u": e_out,
            "model_interval_mb": {tag: list(a12_energy_mean(t, e_in, e_out))
                                  for tag, t in (("B", tab_b), ("K", tab_k))}},  # fmt: skip
        "s14_partials": partials,
    }
    return {"decisions": decisions, "nodes": nodes_out, "report_only": report,
            "allowance": A12_ALLOWANCE}  # fmt: skip


def cmd_a12(out: Path, data_dir: Path, plan_path: Path | None = None) -> int:
    """Table-only D-A: arms B (default table), K (A-12 candidate, loader opt-in), N (in memory)."""
    require_clean_tree()
    from ionmc.nuclear.ion_a12_candidate import load_candidate_a12

    tab_b = load_table(TABLE_ID)
    tab_k = load_candidate_a12(None, A12_CANDIDATE_ID, allow_a12_candidate=True)
    if tab_b.table_id != TABLE_ID or not tab_b.table_id.startswith(A12_DEFAULT_PREFIX):
        raise SystemExit(f"refused: default table id {tab_b.table_id} != {TABLE_ID}")
    if tab_k.table_id != A12_CANDIDATE_ID or tab_k.info.get("a12_candidate") is not True:
        raise SystemExit(f"refused: candidate table id {tab_k.table_id} != {A12_CANDIDATE_ID}")
    docs, acqs = a12_load_records(data_dir)
    plan = plan_path or ROOT / PLAN_REL
    body = run_a12(tab_b, tab_k, docs)
    rec = common("a12", TABLE_ID, acqs, [], plan) | body | {
        "status": "OK", "head_sha": code_identity()["code_sha"],
        "plan_sha256": sha256_bytes(plan.read_bytes()),
        "rule_text_sha256": a12_rule_text_sha256(plan),
        "a11_rule_text_sha256": rule_text_sha256(plan),
        "table_ids": {"default": tab_b.table_id, "candidate": tab_k.table_id}}  # fmt: skip
    write_json(out / "a12.json", rec)
    return 0


# --- A-12 (2) 16O replication nodes (information only; plan A-12 (2) and addendum 1 (5)) -------
A12R_RECORD_SHA256 = {
    "S10": "0c7d8c2bb36b3344c02494474e3f3d47e11d29843e483c3d2fe2f94e3d617b42",
    "S12": A12_RECORD_SHA256["S12"],
    "S13": A12_RECORD_SHA256["S13"],
}  # fmt: skip
A12R_PARA_MARKERS = ("(2) H3-16O: NO admissible correction.",
                     "(5) A-12 (2) replication nodes (information).")  # fmt: skip
A12R_S13_U_REL = 0.025  # upper end of the S13 error code A (+-1.5 % - 2.5 %), A-12 clarification 5 (c)
A12R_S10_ENERGY_TEXT = "393 MeV/nucleon"
A12R_S10_REASON = ("not acceptance-matched: the model sigma(Z_F) is the full angular integral, the "
                   "data are theta <= 5.7 deg, and the table has no deterministic fragment angular "
                   "acceptance (A-12 addendum 1 (5))")  # fmt: skip
A12R_GRID_REASON = "energy outside the table grid; no extrapolation"
A12R_LABELS = ["replication", "information only", "changes no B2 outcome",
               "baseline table only, no correction tested"]  # fmt: skip


def a12r_rule_text(plan_text: str) -> str:
    """The A-12 (2) paragraph and the addendum 1 item (5) paragraph, each a single plan line found
    by its leading marker (exactly once), joined by newlines plus one final newline."""
    lines = plan_text.splitlines()
    paras = []
    for mk in A12R_PARA_MARKERS:
        hits = [ln for ln in lines if ln.startswith(mk)]
        if len(hits) != 1:
            raise SystemExit(f"refused: the plan marker {mk!r} occurs {len(hits)} times")
        paras.append(hits[0])
    return "\n".join(paras) + "\n"


def a12r_rule_text_sha256(plan_path: Path | None = None) -> str:
    p = plan_path or ROOT / PLAN_REL
    return sha256_bytes(a12r_rule_text(p.read_text(encoding="utf-8")).encode("utf-8"))


def a12r_load_records(data_dir: Path) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """S10, S12 and S13 records; refused unless each file exists with the committed sha256."""
    docs: dict[str, Any] = {}
    acqs = []
    for sid, want in A12R_RECORD_SHA256.items():
        path = data_dir / f"{sid}.json"
        if not path.is_file():
            raise SystemExit(f"refused: {path.name} is missing")
        raw = path.read_bytes()
        got = sha256_bytes(raw)
        if got != want:
            raise SystemExit(f"refused: {path.name} sha256 {got} != committed {want}")
        doc = json.loads(raw)
        docs[sid] = doc
        try:
            rel = str(path.resolve().relative_to(ROOT))
        except ValueError:
            rel = str(path)
        acqs.append({"acquisition_id": doc.get("acquisition_id"), "role": "evaluation",
                     "data_origin": sid, "file": rel, "transcription_sha256": got,
                     "pdf_sha256": doc.get("pdf_sha256")})  # fmt: skip
    return docs, acqs


def _a12r_one(rows: Sequence[Mapping[str, Any]], key: str, val: str, what: str) -> Mapping[str, Any]:
    hits = [r for r in rows if r.get(key) == val]
    if len(hits) != 1:
        raise SystemExit(f"refused: {what} has {len(hits)} rows with {key} == {val!r}")
    return hits[0]


def a12r_inputs(docs: Mapping[str, Any]) -> list[dict[str, Any]]:
    """The five replication nodes' data (A-12 (2)): S10 Table I rows N and C (target C, target-
    centre 393 MeV/u), S12 Table 1 16O (C and H, 920 MeV/u), S13 Table 1 16O (H, 387 MeV/u)."""
    t10 = docs["S10"]["tables"]["Table I"]
    verb = t10.get("verbatim", {})
    if A12R_S10_ENERGY_TEXT not in str(verb.get("effective_energy_sentence", "")):
        raise SystemExit(f"refused: S10 energy sentence lacks {A12R_S10_ENERGY_TEXT!r}")
    beam = 400.0 if "400" in str(verb.get("beam_and_target_sentence", "")) else None
    out: list[dict[str, Any]] = []
    for zf, el in ((7, "N"), (6, "C")):
        r = _a12r_one(t10["rows"], "element", el, "S10 Table I")
        x = float(r["sigma_mb"])
        out.append({"node": f"R3-S10-Z{zf}", "hypothesis": "H3", "target": "C", "energy": 393.0,
                    "energy_label": "target_centre", "data_origin": "S10",
                    "record": f"S10 Table I row {el}", "z_f": zf, "x": x,
                    "u_rel": math.hypot(float(r["stat_mb"]), float(r["sys_mb"])) / x,
                    "acceptance_quote": verb.get("acceptance_sentence"),
                    "energy_extraction_mev_u": beam})  # fmt: skip
    rows12 = docs["S12"]["tables"]["Table 1"]["rows"]
    r12 = _a12r_one(rows12, "isotope", "16O", "S12 Table 1")
    for tg in ("C", "H"):
        x = float(r12[f"sigma_cc_{tg}_mb"])
        out.append({"node": f"R4-S12-{tg}", "hypothesis": "H4", "target": tg,
                    "energy": float(r12["E_per_A_MeV"]), "energy_label": "mid_target",
                    "data_origin": "S12", "record": "S12 Table 1 16O row", "x": x,
                    "u_rel": float(r12[f"sigma_cc_{tg}_err_mb"]) / x,
                    "same_experiment_as": f"R4-S12-{'H' if tg == 'C' else 'C'}"})  # fmt: skip
    r13 = _a12r_one(docs["S13"]["tables"]["Table 1"]["rows"], "beam", "16O", "S13 Table 1")
    if r13.get("sigma_err_code") != "A":
        raise SystemExit(f"refused: S13 16O error code {r13.get('sigma_err_code')!r} != 'A'")
    out.append({"node": "R4-S13-H", "hypothesis": "H4", "target": "H",
                "energy": float(r13["E_MeV_per_nucleon"]), "energy_label": "mid_target",
                "data_origin": "S13", "record": "S13 Table 1 16O row",
                "x": float(r13["sigma_mb"]), "u_rel": A12R_S13_U_REL})  # fmt: skip
    return out


def run_a12_replication(tab: Any, docs: Mapping[str, Any]) -> dict[str, Any]:
    """Information only (A-12 (2)): the baseline table against the five 16O replication nodes in
    the A-11 form.  Table-only and deterministic; changes no B2 outcome."""
    grid = tab.arrays["grid_e_per_u"]
    nodes: list[dict[str, Any]] = []
    report: dict[str, Any] = {}
    for inp in a12r_inputs(docs):
        e, tg, h3 = float(inp["energy"]), str(inp["target"]), inp["hypothesis"] == "H3"
        if _reserved("O", tg, e):
            raise SystemExit(f"refused: replication node {inp['node']} hits a reserved S4 row")
        kind, a = _d3_allow("O", int(inp["z_f"])) if h3 else ("att", ATT)
        in_grid = bool(grid[0] <= e <= grid[-1])
        node = {k: v for k, v in inp.items() if k not in ("energy", "x")}
        node |= {"projectile": "O", "energy_mev_u": e, "allowance_kind": kind, "a": a,
                 "x_mb": inp["x"], "evaluable": in_grid, "reason": None,
                 "labels": [], "model_function":
                 "sigma_zf: retained channels with leading fragment Z_F" if h3 else
                 "d4_model: sigma_cc interval [retained, retained + dropped]"}  # fmt: skip
        if in_grid:
            if h3:
                m: Any = sigma_zf(tab, "O", tg, e, int(inp["z_f"]))
            else:
                d4 = d4_model(tab, "O", tg, e, None)
                m = tuple(d4["sigma_cc_interval_mb"])
                report[inp["node"]] = {"dz0_share_of_sigma_eff": d4["dz0_share_of_sigma_eff"],
                                       "sigma_r_mb": d4["sigma_r_mb"]}  # fmt: skip
            dv = deviation(m, inp["x"], inp["u_rel"], a)
            node |= {k: dv[k] for k in ("m", "d", "threshold", "deviates")}
        else:
            node |= {"m": None, "d": None, "threshold": inp["u_rel"] + a, "deviates": None,
                     "reason": A12R_GRID_REASON}  # fmt: skip
        if inp["data_origin"] == "S10":
            node |= {"acceptance_matched": False, "evaluable": False,
                     "labels": ["not acceptance-matched", "information only"]}
            if in_grid:
                node["reason"] = A12R_S10_REASON
        nodes.append(node)
    outs = {h: {"O": outcome([n for n in nodes if n["hypothesis"] == h]) | {"label": "replication"}}
            for h in ("H3", "H4")}  # fmt: skip
    return {"replication": True, "labels": list(A12R_LABELS), "nodes": nodes,
            "replication_outcomes": outs, "report_only": report}


def cmd_a12_replication(out: Path, data_dir: Path, plan_path: Path | None = None) -> int:
    """Table-only A-12 (2) replication on the default table (information only; computed and
    graded ONCE, A-12 addendum 1 (5): an existing record is never overwritten)."""
    target = out / "a12-replication.json"
    if target.exists():
        raise SystemExit(f"refused: {target} already exists (the A-12 (2) replication is computed "
                         "and graded once, A-12 addendum 1 (5); it is never overwritten)")  # fmt: skip
    require_clean_tree()
    tab = load_table(TABLE_ID)
    if tab.table_id != TABLE_ID or not tab.table_id.startswith(A12_DEFAULT_PREFIX):
        raise SystemExit(f"refused: default table id {tab.table_id} != {TABLE_ID}")
    docs, acqs = a12r_load_records(data_dir)
    plan = plan_path or ROOT / PLAN_REL
    rule = a12r_rule_text_sha256(plan)
    body = run_a12_replication(tab, docs)
    rec = common("a12-replication", TABLE_ID, acqs, [], plan) | body | {
        "status": "OK", "head_sha": code_identity()["code_sha"],
        "plan_sha256": sha256_bytes(plan.read_bytes()),
        "a12_replication_rule_text_sha256": rule,
        "a11_rule_text_sha256": rule_text_sha256(plan),
        "table_ids": {"default": tab.table_id}}  # fmt: skip
    write_json(target, rec)
    return 0


# --- D5 (A-11 (4), clarification 3 (7)-(9)): D5a unit check and D5b host jobs ------------------
D5_SCHEMA_JOB = "ionmc-v3009-b2-d5b-job-1"
D5A_FRACTIONS = (0.2, 0.4, 0.6, 0.8, 0.95)
D5A_K, D5A_K_SMOKE = 3.0, 4.0
D5A_N = 20_000
D5A_DEPTH_MM, D5_PITCH_MM = 600, 2.0
D5A_E_PER_U = 250.0  # the 12C carrier beam of D5a (its single event is forced at the entrance)
D5A_COUNTERS = ("nuclear_conservation", "majorant_violation", "nuclear_rejection_limit")
D5A_Z250_MARGIN = 0.90  # guard planes: depth < 0.90 z250 (range straggling sigma ~ 1 % of the path
# plus multiple-scattering path lengthening make 0.95 too tight for 60 000 histories; 0.90 z250
# is ~ 13.6 mm, ~ 9 sigma at 300 MeV)
D5A_BIRTH_MM = 2.0  # the forced proton must be born within the first 2 mm
D5_GUARD_MEV = 250.0
D5B_ROWS = {"he": (1, "He", 220.0), "c": (2, "C", 400.0), "o": (3, "O", 400.0)}
D5B_ARMS = {"tau": "secondary_proton_tau", "nuclear": "secondary_proton_nuclear"}
D5B_N, D5B_BATCHES, D5_K = 500, 10, 3.0
INVALID_REASON = "D5 INVALID (implementation finding; DEFECT STOP handled by amendment)"
D5_INVALID_REFUSAL = ("DEFECT STOP: D5 INVALID (observable (A) disagreement); an amendment is "
                      "required before H5 can be recorded")  # fmt: skip
D5B_BUDGET_S = 3600.0  # (4) host time: exceeding 1 h cumulative stops further D5b jobs
D5B_ORDER = [(c, a) for c in ("he", "c", "o") for a in ("tau", "nuclear")]
D5_RULE_MARKERS = ("(4) **D5 host protocol (F2).**", "(5) **Records and scripts.**",
                   "**[2026-12-20, A-11 clarification 3",
                   "**[2026-12-20, A-11 clarification 4",
                   "**[2026-12-20, A-11 DEFECT STOP amendment D5a-1")  # fmt: skip
CHAIN_REL = "validation/results/nuclear/v3-009/cap-probe-rebinding.json"


def _obs() -> Any:
    if "v3009_observables" in sys.modules:
        return sys.modules["v3009_observables"]
    spec = importlib.util.spec_from_file_location("v3009_observables",
                                                  HERE / "v3009_observables.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_observables"] = mod
    spec.loader.exec_module(mod)
    return mod


def d5_rule_text(plan_text: str) -> str:
    """The A-11 (4) D5 host protocol (from its header line to the line before item (5)) followed
    by the A-11 clarification 3 and clarification 4 paragraphs and the A-11 DEFECT STOP amendment
    D5a-1 paragraph (their lines; the Status entry of the amendment starts with ``- **[`` and does
    not match)."""
    lines = plan_text.splitlines()
    a = [i for i, ln in enumerate(lines) if ln.startswith(D5_RULE_MARKERS[0])]
    b = [i for i, ln in enumerate(lines) if ln.startswith(D5_RULE_MARKERS[1])]
    c = [i for i, ln in enumerate(lines) if ln.startswith(D5_RULE_MARKERS[2])]
    d = [i for i, ln in enumerate(lines) if ln.startswith(D5_RULE_MARKERS[3])]
    e = [i for i, ln in enumerate(lines) if ln.startswith(D5_RULE_MARKERS[4])]
    if len(a) != 1 or len(b) != 1 or len(c) != 1 or len(d) != 1 or len(e) != 1 or not a[0] < b[0]:
        raise SystemExit("refused: the D5 rule text (A-11 (4) / clarifications 3, 4 / amendment "
                         "D5a-1) is not unique")  # fmt: skip
    return "\n".join([*lines[a[0]:b[0]], lines[c[0]], lines[d[0]], lines[e[0]]]) + "\n"


def d5_rule_text_sha256(plan_path: Path | None = None) -> str:
    p = plan_path or ROOT / PLAN_REL
    return sha256_bytes(d5_rule_text(p.read_text(encoding="utf-8")).encode("utf-8"))


def _d5_config(carrier: Mapping[str, Any], control: str, n: int, n_batches: int, sd: int,
               depth_mm: int, table_id: str) -> Any:  # fmt: skip
    """Pencil beam at z = -5 mm into a 100 x 100 x ``depth_mm`` water box; grids and tallies as the
    driver's ``build_config``: it is called for the standard campaign box and its box and grids are
    replaced when ``depth_mm`` differs (D5a)."""
    import dataclasses

    from ionmc.geometry import BoxPhantom
    from ionmc.materials import WATER
    from ionmc.scoring import ScoringGrid

    p = {"ion": carrier["ion"], "e_per_u": carrier["e_per_u"], "thin": False, "nuclear": True,
         "control": control}  # fmt: skip
    c = D.build_config(p, n, n_batches, sd, table_id, None)
    if depth_mm == 400:
        return c
    grids = (ScoringGrid((-50.0, -50.0, 0.0), (100.0, 100.0, 1.0), (1, 1, depth_mm), "idd"),
             ScoringGrid((-50.0, -50.0, 0.0), (100.0, 100.0, D5_PITCH_MM),
                         (1, 1, depth_mm // 2), "flu"))  # fmt: skip
    tallies = tuple(t for t in c.tallies if t.grid == "idd" and t.name in ("dose",))
    return dataclasses.replace(
        c, geometry=BoxPhantom((-50.0, -50.0, 0.0), (100.0, 100.0, float(depth_mm)), WATER),
        scoring=grids, tallies=tallies)  # fmt: skip


def _d5_meta(part: Any) -> dict[str, Any]:
    d = part.meta.get("secondary_proton_d5")
    if d is None:
        raise SystemExit("refused: the run exposes no secondary_proton_d5 (control not D5?)")
    return dict(d)


def d5a_counters(counters: Mapping[str, Any] | None) -> dict[str, int]:
    """The explicit integer counters ``D5A_COUNTERS`` of the run's counter block
    (``Result.counters.as_dict()``; ``cons5`` / ``counts`` of the accounting does not carry them);
    a missing block or key is REFUSED, never read as 0."""
    out: dict[str, int] = {}
    for name in D5A_COUNTERS:
        v = counters.get(name) if isinstance(counters, Mapping) else None
        if isinstance(v, bool) or not isinstance(v, (int, np.integer)):
            raise SystemExit(f"refused: missing counter {name} in the run's counter block")
        out[name] = int(v)
    return out


def d5a_candidate_spy(real: Callable[..., Any], stats: list[int]) -> Callable[..., Any]:
    """Wrapper of ``_Reference._candidate`` (the single entry of every 0041 candidate, the primary's
    and the fragment protons'; there is no separate ``_sp_candidate``).  For a fragment proton
    (``_sp_ctx``, generation >= 1) it counts the candidate (``stats[0]``) and, if either the
    candidate's energy argument (post-step E1) or the pre-step energy of the step that led to it
    (``_d5_last_e_pre``, stored by the ``_sp_step`` spy) exceeds 250 MeV, a violation
    (``stats[1]``): above 250 MeV no candidate may exist."""

    def spy(self: Any, h: int, batch: int, gid: int, nc: int, rows: Any, s_hat: float,
            energy: float, *a: Any, **k: Any) -> Any:  # fmt: skip
        if getattr(self, "_sp_ctx", False) and int(self.generation) >= 1:
            stats[0] += 1
            e_pre = float(getattr(self, "_d5_last_e_pre", 0.0))
            stats[1] += int(float(energy) > D5_GUARD_MEV or e_pre > D5_GUARD_MEV)
        return real(self, h, batch, gid, nc, rows, s_hat, energy, *a, **k)

    return spy


def d5a_run(energy_mev: float, n: int, seed_value: int, arm: str, n_batches: int = 10
            ) -> dict[str, Any]:  # fmt: skip
    """One D5a arm: a 12C ion run (python, float64, water box 100 x 100 x 600 mm, 2 mm "flu" pitch,
    idd 1 mm, one worker) whose FIRST ion event of every primary is forced at the box entrance
    and emits exactly ONE proton of kinetic energy ``energy_mev`` along +z (script-level seam,
    no src change):

    - ``_Reference._nuc_u`` is patched for gid 0 only: block 0 -> u = 1 - 1e-12 (birth optical
      depth -ln u ~ 1e-12, so the candidate sits at the first step) and block 1 -> zeros (the
      candidate is accepted); every other (gid, block) calls the original;
    - ``ionmc.nuclear.ion_events.sample_ion_event`` returns, for a 12C projectile, a hand-built
      ``IonEvent``: one proton product (species_id 0) of ``energy_mev`` along +z, no residual, no
      excitation, Q = T1 - T_p so that the event energy bookkeeping closes exactly
      (``nuclear_binding`` carries the 12C energy: an artefact of the forcing, not physics).  The
      12C is consumed by the event, so it is the only event of the history.
    The run is REFUSED (SystemExit) unless every history has exactly one forced event, born within
    the first 2 mm of the box, and the fragment-proton tally saw exactly one gen-1 proton each."""
    import time
    import unittest.mock as um

    from ionmc.config import validate
    from ionmc.nuclear import ion_events as IE
    from ionmc.transport import reference as ref
    from ionmc.transport.run import run_range

    if arm not in D5B_ARMS:
        raise ValueError(f"d5a arm {arm!r} is not one of {sorted(D5B_ARMS)}")
    if n % n_batches:
        raise ValueError("d5a: n must be a multiple of n_batches")
    O = _obs()  # noqa: N806
    real_u = ref._Reference._nuc_u
    real_outcome = ref.ion_event_outcome
    calls: list[tuple[int, int]] = []  # (history, generation) of the forced events
    born_z: list[float] = []
    real_event = ref._Reference._event
    real_step = ref._Reference._sp_step
    cand_stats = [0, 0]  # [fragment-proton candidates, those above 250 MeV]
    steps_chk = [0, 0]  # [fragment-proton steps with pre-step E > 250 MeV, those that changed tau]
    eff = validate(_d5_config({"ion": "C", "e_per_u": D5A_E_PER_U}, D5B_ARMS[arm], n, n_batches,
                              seed_value, D5A_DEPTH_MM, TABLE_ID))  # fmt: skip
    assert eff.ion_nuclear is not None
    tab = eff.ion_nuclear.tables[0]  # the run's own PROTON transport tables (water = material 0)
    z250 = (float(tab.range_g_cm2(0, float(energy_mev))) - float(tab.range_g_cm2(0, D5_GUARD_MEV))
            ) / float(tab.nominal_density_g_cm3[0]) * 10.0  # fmt: skip
    # guarded planes of check (b) (amendment D5a-1): planes k with depth k * pitch < 0.90 z250
    g_planes = (sum(1 for kk in range(int(D5A_DEPTH_MM / D5_PITCH_MM) + 1)
                    if kk * D5_PITCH_MM < D5A_Z250_MARGIN * z250)
                if energy_mev > D5_GUARD_MEV else 0)  # fmt: skip
    # (b'2) per-crossing primary guard: [crossings of not-yet-interacted fragment protons on
    # guarded planes, of those steps with tau != 0 before or after, with unint != total, spy
    # arguments missing, crossings of interacted fragment protons, their sum of tau]
    pg = {"prim": 0, "prim_tau": 0, "prim_mis": 0, "bad": 0, "prod": 0, "prod_tau": 0.0}

    def sp_step(self: Any, batch: int, m: int, rho: float, s_act: float, e_pre: float,
                *a: Any, **k: Any) -> Any:  # fmt: skip
        tau0 = self._sp_tau
        self._d5_last_e_pre = float(e_pre)
        d5 = self._sp_d5
        watch = False
        if g_planes > 0:  # (deposit, z0, z1) are positional (reference.py _sp_step call site)
            if len(a) == 3 and not k:
                pitch = ref.SP_PITCH_MM
                lo, hi = (float(a[1]) - d5["z_lo"]) / pitch, (float(a[2]) - d5["z_lo"]) / pitch
                # depth filter, then a conservative plane-crossing prefilter (a superset of the
                # steps that tally a crossing; a missed crossing would break the reconciliation)
                watch = bool(min(lo, hi) < g_planes and (math.floor(lo) != math.floor(hi)
                                                         or lo == math.floor(lo)
                                                         or hi == math.floor(hi)))  # fmt: skip
            else:
                pg["bad"] += 1
        if watch:
            sl = (batch, slice(0, g_planes))
            t_b, u_b = int(d5["sp_cross_total"][sl].sum()), int(d5["sp_cross_unint"][sl].sum())
            s_b = float(d5["sp_tau_sum"][sl].sum())
            interacted = bool(self._sp_interacted)
        res = real_step(self, batch, m, rho, s_act, e_pre, *a, **k)
        if e_pre > D5_GUARD_MEV:
            steps_chk[0] += 1
            steps_chk[1] += int(self._sp_tau != tau0)
        if watch:
            dt = int(d5["sp_cross_total"][sl].sum()) - t_b
            du = int(d5["sp_cross_unint"][sl].sum()) - u_b
            if dt > 0 and not interacted:
                pg["prim"] += dt
                pg["prim_tau"] += int(tau0 != 0.0 or self._sp_tau != 0.0)
                pg["prim_mis"] += int(du != dt)
            elif dt > 0:
                pg["prod"] += dt
                pg["prod_tau"] += float(d5["sp_tau_sum"][sl].sum()) - s_b
        return res
    ev_t1: list[tuple[int, float, float]] = []  # (generation, pre-event energy, depth) of events
    ev_bad = [0]  # events whose position argument is missing

    def event(self: Any, h: int, batch: int, gid: int, nc: int, rows: Any, u_target: float,
              t1: float, *a: Any, **k: Any) -> Any:  # fmt: skip
        z_lo = float((getattr(self, "_sp_d5", None) or {}).get("z_lo", 0.0))
        try:  # ``pos`` is positional (reference.py _event call sites)
            depth = float(a[0][2]) - z_lo
        except (IndexError, TypeError, KeyError):
            ev_bad[0] += 1
            depth = float("nan")
        ev_t1.append((int(self.generation), float(t1), depth))
        return real_event(self, h, batch, gid, nc, rows, u_target, t1, *a, **k)

    def nuc_u(self: Any, h: int, gid: int, block: int) -> list[float]:
        if gid == 0 and block == 0:
            return [1.0 - 1.0e-12, 0.0, 0.0, 0.0]
        if gid == 0 and block == 1:
            return [0.0, 0.0, 0.0, 0.0]
        return real_u(self, h, gid, block)

    def sample(table: Any, zp: int, ap: int, element: str, target: Any, t_lab: float,
               direction: Any, uni: Any, kin: Any, *a: Any, **k: Any) -> Any:  # fmt: skip
        if (zp, ap) != (6, 12):
            raise SystemExit(f"refused: D5a forced an ion event of ({zp}, {ap}), not 12C")
        d = np.array([0.0, 0.0, 1.0])
        mass = float(IE.registry_mass_mev(1, 1))
        pr = IE.IonProduct(0, 1, 1, mass, float(energy_mev),
                           np.array([0.0, 0.0, math.sqrt((energy_mev + mass) ** 2 - mass ** 2)]),
                           d)  # fmt: skip
        return IE.IonEvent("ok", (0, 0), (0, 1, 0, 0, 0, 0), (pr,), np.zeros(4), np.zeros(4),
                           0.0, 0.0, 0.0, float(t_lab) - float(energy_mev), 0, -1, 0.0, 0.0, 0.0,
                           0.0, 0.0, 0.0, 11, (0.0, 0.0, 0.0))  # fmt: skip

    def outcome(ctx: Any, req: Any, rows: Any, block: Any) -> Any:
        calls.append((int(req.history), int(req.generation)))
        born_z.append(float(req.pos[2]))
        return real_outcome(ctx, req, rows, block)

    with um.patch.object(ref._Reference, "_nuc_u", nuc_u), \
            um.patch.object(IE, "sample_ion_event", sample), \
            um.patch.object(ref, "ion_event_outcome", outcome), \
            um.patch.object(ref._Reference, "_event", event), \
            um.patch.object(ref._Reference, "_sp_step", sp_step), \
            um.patch.object(ref._Reference, "_candidate",
                            d5a_candidate_spy(ref._Reference._candidate, cand_stats)):  # fmt: skip
        t0 = time.perf_counter()
        part = run_range(eff, 0, n)
        wall = time.perf_counter() - t0
    res = D._finish(eff, [part])
    meta = _d5_meta(part)
    z_lo = 0.0  # the box entrance (the water box starts at z = 0)
    ok = (len(calls) == n and sorted(h for h, _ in calls) == list(range(n))
          and all(g == 0 for _, g in calls) and max(born_z) - z_lo < D5A_BIRTH_MM
          and min(born_z) >= z_lo - 1e-9)  # fmt: skip
    if not ok:
        raise SystemExit(
            f"refused: D5a injection invariant violated (events {len(calls)} for {n} histories, "
            f"birth depth max {max(born_z) if born_z else None} mm): not exactly one forced "
            "12C event per history within the first 2 mm")  # fmt: skip
    a = D.arrays_of(res)
    z = O.centres(a["idd__energy"].shape[-1], 1.0)
    curve = O.idd(a["idd__energy"])
    r80, r20, _ = O.r80_r20(z, curve)
    if float(meta["pitch_mm"]) != D5_PITCH_MM or int(meta["n_planes"]) < g_planes:
        raise SystemExit("refused: D5a tally pitch / planes differ from the frozen 2 mm grid")
    evd = [d for g_, _, d in ev_t1 if g_ == 1]
    counters = d5a_counters(res.counters.as_dict())
    return {
        "energy_mev": float(energy_mev), "arm": arm,
        "counters": counters,
        "steps_above_250_checked": steps_chk[0], "tau_increments_above_250": steps_chk[1],
        "candidates_checked": cand_stats[0], "candidates_above_250": cand_stats[1],
        "d5_proton_table_id": str(meta["table_id"]),
        "event_energies_checked": len(ev_t1),
        "event_energy_max_mev": max((t for _, t, _ in ev_t1), default=None),
        "event_generations": sorted({g for g, _, _ in ev_t1}),
        "guard_planes": g_planes, "guard_primary_crossings": pg["prim"],
        "guard_primary_tau_nonzero_steps": pg["prim_tau"],
        "guard_primary_unint_mismatch": pg["prim_mis"], "guard_spy_malformed": pg["bad"] + ev_bad[0],
        "guard_product_crossings": pg["prod"], "guard_product_tau_sum": pg["prod_tau"],
        "events_gen1": len(evd),
        "event_depth_min_mm": min((d for _, _, d in ev_t1), default=None),
        "event_depth_min_gen1_mm": min(evd, default=None), "z_lo_mm": z_lo,
        "z250_mm": z250 if energy_mev > D5_GUARD_MEV else None, "control": D5B_ARMS[arm], "n": n,
        "n_batches": n_batches, "seed": seed_value, "wall_s": wall, "hist_per_s": n / wall,
        "unint": np.asarray(meta["sp_cross_unint"], dtype=np.float64),
        "exptau": np.asarray(meta["sp_cross_exptau"], dtype=np.float64),
        "total": np.asarray(meta["sp_cross_total"], dtype=np.float64),
        "tau_sum": np.asarray(meta["sp_tau_sum"], dtype=np.float64),
        "sp_interactions": int(np.sum(meta["sp_interactions"])),
        "sp_track_above_250_mm": float(np.sum(meta["sp_track_above_250_mm"])),
        "pitch_mm": float(meta["pitch_mm"]), "n_planes": int(meta["n_planes"]),
        "r80_mm": r80, "r20_mm": r20, "idd_mev_per_primary_1mm": curve,
        "forced_events": len(calls), "birth_depth_max_mm": max(born_z),
        "table_id": str(meta["table_id"]), "valid": bool(res.valid),
    }  # fmt: skip


def d5a_plane(r80_mm: float, frac: float, pitch_mm: float, n_planes: int) -> int:
    """Plane of depth ``frac * r80`` ROUNDED DOWN to the bin (D5 plane k lies at depth k * pitch;
    clarification 3 (7))."""
    return int(min(max(math.floor(frac * r80_mm / pitch_mm), 0), n_planes - 1))


SPY_INT_KEYS = ("guard_planes", "guard_primary_crossings", "guard_primary_tau_nonzero_steps",
                "guard_primary_unint_mismatch", "guard_spy_malformed", "guard_product_crossings",
                "events_gen1")  # fmt: skip
"""The integer fields the per-arm result of ``d5a_run`` carries for the (b'2) / (b'4) spies."""


def _ival(r: Mapping[str, Any], key: str) -> int:
    v = r.get(key)
    return -1 if isinstance(v, bool) or not isinstance(v, int) else v


def _d5a_guard(tau_res: Mapping[str, Any], nuc_res: Mapping[str, Any]) -> dict[str, Any]:
    """The 250 MeV guard over the WHOLE guarded segment (clarification 3 (7), reviewed reading; the
    nuclear-arm depth proxy as amended by A-11 DEFECT STOP amendment D5a-1).
    z250 = R_csda(E0) - R_csda(250 MeV) from the run's own proton tables.  Tau arm: tau_sum == 0
    and (unint == total, exptau == total) on every plane with depth < ``D5A_Z250_MARGIN`` z250
    (0.90: range straggling ~ 1 % of the path plus multiple-scattering path lengthening make 0.95
    too tight for 60 000 histories; 0.90 z250 ~ 13.6 mm ~ 9 sigma at 300 MeV), and the track
    above 250 MeV per history within [0.9, 1.1] z250 (both arms).  Nuclear arm, instead of the
    literal tau_sum == 0 / unint == total (those two stay as information keys: the frozen tally
    books the crossings of backward-moving products of a deeper 0041 event in total / exptau /
    tau_sum, and only the non-interacted ones in unint): (b'1) unint equals the tau arm's total
    in every guarded cell; (b'2) the step spy saw zero tau != 0 steps and zero unint != total
    mismatches among the guarded crossings of not-yet-interacted fragment protons, their count
    equal to the guarded sum of unint (> 0), none at all in the tau arm for interacted
    fragments; (b'3) the interacted crossings equal the guarded sum of total - unint and
    unint <= exptau <= total (1e-9); (b'4) every generation-1 event lies at depth >= 0.90 z250
    (``event_depth_min_gen1_mm``; the minimum over all generations is information only).  Any
    missing spy field fails closed.  Nuclear arm: every proton interaction event
    (spied at ``_Reference._event``, which only the 0041 proton model reaches) has a pre-event
    energy <= 250 MeV, and their number equals ``sp_interactions``.  Candidate-spy liveness: the tau
    arm never reaches ``_Reference._candidate`` for a fragment proton (``candidates_checked`` == 0),
    the nuclear arm does at every interaction (``candidates_checked`` > 0 and >=
    ``sp_interactions``).  Fail-closed when z250 or the event energies are absent."""
    z250 = tau_res.get("z250_mm")
    g: dict[str, Any] = {"z250_mm": z250, "pass": False}
    if z250 is None or nuc_res.get("z250_mm") is None:
        g["reason"] = "z250 unavailable"
        return g
    pitch = float(tau_res["pitch_mm"])
    npl = int(tau_res["n_planes"])
    sel = np.array([k * pitch < D5A_Z250_MARGIN * float(z250) for k in range(npl)])
    g["plane_margin_of_z250"] = D5A_Z250_MARGIN
    g["planes_checked"] = int(sel.sum())
    tot_t, tot_n = np.asarray(tau_res["total"]), np.asarray(nuc_res["total"])
    g["crossings_checked"] = float(tot_t[:, sel].sum() + tot_n[:, sel].sum())
    g["tau_arm_tau_sum_max"] = float(np.asarray(tau_res["tau_sum"])[:, sel].max())
    g["nuclear_arm_tau_sum_max"] = float(np.asarray(nuc_res["tau_sum"])[:, sel].max())  # info
    g["tau_arm_exptau_equals_total"] = bool(
        np.array_equal(np.asarray(tau_res["exptau"])[:, sel], tot_t[:, sel])
        and np.array_equal(np.asarray(tau_res["unint"])[:, sel], tot_t[:, sel])
    )  # fmt: skip
    g["nuclear_arm_unint_equals_total"] = bool(  # information only (amendment D5a-1)
        np.array_equal(np.asarray(nuc_res["unint"])[:, sel], tot_n[:, sel])
        and np.array_equal(np.asarray(nuc_res["exptau"])[:, sel], tot_n[:, sel])
    )  # fmt: skip
    unint_n = np.asarray(nuc_res["unint"])[:, sel]
    exptau_n = np.asarray(nuc_res["exptau"])[:, sel]
    nsel = int(sel.sum())
    g["nuclear_unint_equals_tau_total"] = bool(  # (b'1)
        np.array_equal(unint_n, tot_t[:, sel]))  # fmt: skip
    for arm, r in (("tau", tau_res), ("nuclear", nuc_res)):  # (b'2) spy fields (fail closed)
        for key in SPY_INT_KEYS:
            g[f"{key}_{arm}"] = _ival(r, key)
    g["guard_primary_crossings_equal_unint_tau"] = bool(
        g["guard_primary_crossings_tau"] == int(np.asarray(tau_res["unint"])[:, sel].sum()) > 0)
    g["guard_primary_crossings_equal_unint_nuclear"] = bool(
        g["guard_primary_crossings_nuclear"] == int(unint_n.sum()) > 0)  # fmt: skip
    g["guard_spy_clean"] = bool(
        all(g[f"guard_planes_{a}"] == nsel and g[f"guard_spy_malformed_{a}"] == 0
            and g[f"guard_primary_tau_nonzero_steps_{a}"] == 0
            and g[f"guard_primary_unint_mismatch_{a}"] == 0 for a in ("tau", "nuclear"))
        and g["guard_product_crossings_tau"] == 0 and g["events_gen1_tau"] == 0
        and all(g[f"{key}_{a}"] >= 0 for key in SPY_INT_KEYS for a in ("tau", "nuclear"))
        and g["guard_primary_crossings_equal_unint_tau"]
        and g["guard_primary_crossings_equal_unint_nuclear"]
    )  # fmt: skip
    g["guard_product_crossings"] = g["guard_product_crossings_nuclear"]  # (b'3)
    g["guard_product_crossings_equal_tally"] = bool(
        g["guard_product_crossings"] == int((tot_n[:, sel] - unint_n).sum()))  # fmt: skip
    g["guard_product_tau_sum"] = nuc_res.get("guard_product_tau_sum")  # information
    g["tally_bracket"] = bool(
        np.all(unint_n - 1.0e-9 <= exptau_n) and np.all(exptau_n <= tot_n[:, sel] + 1.0e-9)
        and np.all(np.asarray(tau_res["unint"])[:, sel] - 1.0e-9 <= np.asarray(
            tau_res["exptau"])[:, sel])
        and np.all(np.asarray(tau_res["exptau"])[:, sel] <= tot_t[:, sel] + 1.0e-9)
    )  # fmt: skip
    d_gen1 = nuc_res.get("event_depth_min_gen1_mm")  # (b'4)
    g["event_depth_min_gen1_mm"] = d_gen1
    g["event_depth_min_mm"] = nuc_res.get("event_depth_min_mm")  # information only
    g["event_depth_gen1_ok"] = bool(
        g["events_gen1_nuclear"] > 0 and isinstance(d_gen1, (int, float))
        and not isinstance(d_gen1, bool) and float(d_gen1) >= D5A_Z250_MARGIN * float(z250))  # fmt: skip
    for arm, r in (("tau", tau_res), ("nuclear", nuc_res)):
        g[f"track_above_250_per_history_{arm}_mm"] = float(r["sp_track_above_250_mm"]) / float(r["n"])
    g["track_ratio_to_z250"] = {
        a: g[f"track_above_250_per_history_{a}_mm"] / float(z250) for a in ("tau", "nuclear")
    }  # fmt: skip
    ev_max = nuc_res.get("event_energy_max_mev")
    g["events_checked"] = int(nuc_res.get("event_energies_checked", -1))
    g["event_energy_max_mev"] = ev_max
    g["events_equal_sp_interactions"] = g["events_checked"] == int(nuc_res["sp_interactions"])
    for arm, r in (("tau", tau_res), ("nuclear", nuc_res)):  # whole-trajectory tau guard
        g[f"steps_above_250_checked_{arm}"] = int(r.get("steps_above_250_checked", -1))
        g[f"tau_increments_above_250_{arm}"] = int(r.get("tau_increments_above_250", -1))
    for arm, r in (("tau", tau_res), ("nuclear", nuc_res)):  # no candidate above 250 MeV
        g[f"candidates_checked_{arm}"] = int(r.get("candidates_checked", -1))
        g[f"candidates_above_250_{arm}"] = int(r.get("candidates_above_250", -1))
    g["candidates_checked"] = g["candidates_checked_tau"] + g["candidates_checked_nuclear"]
    g["tau_arm_candidates_zero"] = g["candidates_checked_tau"] == 0
    g["nuclear_candidates_cover_events"] = bool(
        g["candidates_checked_nuclear"] > 0
        and g["candidates_checked_nuclear"] >= int(nuc_res["sp_interactions"])
    )  # fmt: skip
    g["candidate_spy_live"] = bool(
        g["tau_arm_candidates_zero"] and g["nuclear_candidates_cover_events"]
    )  # fmt: skip
    g["candidates_above_250"] = g["candidates_above_250_tau"] + g["candidates_above_250_nuclear"]
    g["steps_above_250_checked"] = (g["steps_above_250_checked_tau"]
                                    + g["steps_above_250_checked_nuclear"])  # fmt: skip
    g["tau_increments_above_250"] = (g["tau_increments_above_250_tau"]
                                     + g["tau_increments_above_250_nuclear"])  # fmt: skip
    g["pass"] = bool(
        g["planes_checked"] > 0 and g["crossings_checked"] > 0
        and g["tau_arm_tau_sum_max"] == 0.0 and g["tau_arm_exptau_equals_total"]
        and g["nuclear_unint_equals_tau_total"] and g["guard_spy_clean"]
        and g["guard_product_crossings_equal_tally"] and g["tally_bracket"]
        and g["event_depth_gen1_ok"]
        and all(0.9 <= v <= 1.1 for v in g["track_ratio_to_z250"].values())
        and g["events_equal_sp_interactions"]
        and g["steps_above_250_checked_tau"] > 0 and g["steps_above_250_checked_nuclear"] > 0
        and g["tau_increments_above_250_tau"] == 0 and g["tau_increments_above_250_nuclear"] == 0
        and g["candidate_spy_live"]
        and g["candidates_above_250_tau"] == 0 and g["candidates_above_250_nuclear"] == 0
        and (ev_max is None or float(ev_max) <= D5_GUARD_MEV + 1.0e-9)
    )  # fmt: skip
    return g


def d5a_check(tau_res: Mapping[str, Any], nuc_res: Mapping[str, Any],
              fractions: Sequence[float] = D5A_FRACTIONS, k: float = D5A_K) -> dict[str, Any]:  # fmt: skip
    """The D5a statistic: at the depths ``fractions`` x R80 (the tau arm's own idd R80, rounded down
    to the 2 mm bin) F_k (non-interacted crossings per history, nuclear arm) must agree with E_k
    (exp(-tau)-weighted crossings per history, tau arm): ``|F - E| <= k sqrt(SE_F^2 + SE_E^2)``,
    batch SE over the B batches.  For E > 250 MeV additionally (clarification 3 (7), reading
    documented here): ``sp_track_above_250_mm`` > 0 in both arms, and on the first plane any
    proton crosses (born within 2 mm, still above 250 MeV) the tally has tau = 0: exptau == total
    in the tau arm, unint == total with zero interactions in the nuclear arm."""
    O = _obs()  # noqa: N806
    nb = int(nuc_res["n_batches"])
    nbh = float(nuc_res["n"]) / nb
    if int(tau_res["n_batches"]) != nb or float(tau_res["n"]) != float(nuc_res["n"]):
        raise ValueError("d5a_check: the arms differ in n or n_batches")
    pitch, npl = float(tau_res["pitch_mm"]), int(tau_res["n_planes"])
    r80 = float(tau_res["r80_mm"])
    f_rows = np.asarray(nuc_res["unint"], dtype=np.float64) / nbh
    e_rows = np.asarray(tau_res["exptau"], dtype=np.float64) / nbh
    pts = []
    for f in fractions:
        i = d5a_plane(r80, f, pitch, npl)
        fm, em = float(f_rows[:, i].mean()), float(e_rows[:, i].mean())
        sef, see = float(O.batch_se(f_rows[:, i])), float(O.batch_se(e_rows[:, i]))
        comb = math.sqrt(sef * sef + see * see)
        diff = fm - em
        ok = bool(abs(diff) <= k * comb) if math.isfinite(comb) else False
        pts.append({"fraction": float(f), "plane": i, "depth_mm": i * pitch, "F": fm, "E": em,
                    "SE_F": sef, "SE_E": see, "diff": diff, "d": abs(diff) / comb if comb > 0
                    else (0.0 if diff == 0.0 else float("inf")), "pass": ok})  # fmt: skip
    out: dict[str, Any] = {"energy_mev": float(tau_res["energy_mev"]), "k": float(k),
                           "r80_tau_mm": r80, "points": pts,
                           "points_pass": all(p["pass"] for p in pts)}  # fmt: skip
    guard = True
    if float(tau_res["energy_mev"]) > D5_GUARD_MEV:
        g = _d5a_guard(tau_res, nuc_res)
        guard = bool(g["pass"])
        out["guard"] = g
    out["guard_pass"] = bool(guard)
    out["pass"] = bool(out["points_pass"] and guard)
    return out


def d5a_all(n: int = D5A_N, energies: Sequence[float] = D5A_ENERGIES, k: float = D5A_K,
            n_batches: int = 10, runner: Callable[..., dict[str, Any]] | None = None,
            attempt: int = 2) -> dict[str, Any]:  # fmt: skip
    """Both arms of every energy (seed ``d5a_seeds(attempt)[j]``, j = index in ``D5A_ENERGIES``;
    attempt 2 = 30092503 + j, amendment D5a-1)."""
    run = runner or d5a_run
    seeds_ = d5a_seeds(attempt)
    per: list[dict[str, Any]] = []
    for e in energies:
        j = D5A_ENERGIES.index(e) if e in D5A_ENERGIES else len(per)
        sd = seeds_[j]
        tau = run(e, n, sd, "tau", n_batches)
        nuc = run(e, n, sd, "nuclear", n_batches)
        chk = d5a_check(tau, nuc, k=k)
        per.append({"energy_mev": float(e), "j": j, "seed": sd, "check": chk,
                    "arms": {"tau": tau, "nuclear": nuc}})  # fmt: skip
    bad: list[str] = []
    for p in per:
        for a, r in p["arms"].items():
            if r.get("valid") is not True:
                bad.append(f"{p['energy_mev']:g} MeV {a}: transport result invalid")
            cnt = r.get("counters")
            for c in D5A_COUNTERS:
                v = cnt.get(c) if isinstance(cnt, Mapping) else None
                if isinstance(v, bool) or not isinstance(v, int):
                    bad.append(f"{p['energy_mev']:g} MeV {a}: missing counter {c}")
                elif v != 0:
                    bad.append(f"{p['energy_mev']:g} MeV {a}: counter {c} = {v}")
    ok = all(p["check"]["pass"] for p in per) and not bad
    return {"energies": per, "status": "PASS" if ok else "FAIL", "invalid_reasons": bad}


def d5a_require_attempt1_consumed(ledger_dir: Path, ledger: Mapping[str, Any]) -> None:
    """Attempt 2 starts only when ``ledger_dir/d5a.json`` is the pinned attempt-1 FAIL record and
    its three seeds are consumed in the ledger under the attempt-1 run_id (amendment D5a-1 (4))."""
    p = ledger_dir / D5A_RECORD[1]
    if not p.is_file():
        print(f"refused: the attempt-1 record {p} is missing", file=sys.stderr)
        raise SystemExit(2)
    why = d5a_attempt1_problem(p.read_bytes())
    if why is not None:
        print(f"refused: {why}", file=sys.stderr)
        raise SystemExit(2)
    entries = {int(e["seed"]): e for e in ledger.get("entries", [])}
    for sd in d5a_seeds(1):
        e = entries.get(sd) or {}
        if e.get("status") != "consumed" or e.get("run_id") != D5A_ATTEMPT1_RUN_ID:
            print(f"refused: attempt-1 seed {sd} is not consumed under {D5A_ATTEMPT1_RUN_ID} "
                  "(run seeds --consume-failed-d5a first)", file=sys.stderr)  # fmt: skip
            raise SystemExit(2)


def cmd_d5a(out: Path, ledger_dir: Path, n: int, energies: Sequence[float], k: float,
            attempt: int | None = None) -> int:  # fmt: skip
    require_clean_tree()
    if attempt not in (None, 2):
        print("refused: attempt 1 is the recorded FAIL (never re-run); only --attempt 2 exists",
              file=sys.stderr)  # fmt: skip
        raise SystemExit(2)
    full = n == D5A_N and tuple(energies) == D5A_ENERGIES and k == D5A_K
    if full and attempt != 2:
        print("refused: a full D5a run needs --attempt 2", file=sys.stderr)
        raise SystemExit(2)
    if full and (out.name != D5A_RECORD[2] or out.exists()):
        print(f"refused: the attempt-2 record is {D5A_RECORD[2]} and an existing record is never "
              "overwritten", file=sys.stderr)  # fmt: skip
        raise SystemExit(2)
    seeds = [d5a_seeds(2)[D5A_ENERGIES.index(e)] for e in energies]
    collision_guard(seeds)
    ledger = ledger_require(ledger_dir, seeds)
    if full:  # the frozen evidence run is made once: consumed seeds are never re-consumed
        d5a_require_attempt1_consumed(ledger_dir, ledger)
        ledger_refuse_consumed(ledger, seeds)
    consume = bool(full and (ledger_dir / LEDGER_NAME).is_file())  # whatever the status
    ident = code_identity()
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_id = f"d5a-{ident['code_sha'][:8]}-{stamp}"
    if consume:  # the ledger is the authority: reserved BEFORE the first history is transported,
        # so an aborted or crashed full run can never be repeated with the same seeds
        ledger_consume(ledger_dir, ledger, seeds, run_id)
    body = d5a_all(n, energies, k, attempt=2)
    rec = common("d5a", TABLE_ID, [], seeds) | {
        "run_id": run_id, "attempt": 2, "supersedes_fail_run_id": D5A_ATTEMPT1_RUN_ID,
        "guard_rule": D5A_GUARD_RULE,
        "section": "d5a", "d5_rule_text_sha256": d5_rule_text_sha256(), "k": k, "n": n,
        "n_batches": 10, "evidence": full, "ledger_consumed": consume,
        "energies_mev": [float(e) for e in energies], "table_id_loaded": body["energies"][0][
            "arms"]["tau"]["table_id"], "d5_proton_table_id": _d5_proton_table_id(),
        "carrier": {"ion": "C", "e_per_u": D5A_E_PER_U, "box_mm": [100, 100, D5A_DEPTH_MM],
                    "pitch_mm": D5_PITCH_MM},
        "injection": "script-level: _Reference._nuc_u (gid 0 blocks 0/1) + ion_events.sample_ion_event "
                     "(one proton of the case energy along +z); no src seam",
        "wall_s": {str(p["energy_mev"]): {a: p["arms"][a]["wall_s"] for a in ("tau", "nuclear")}
                   for p in body["energies"]},
        "hist_per_s": {str(p["energy_mev"]): {a: p["arms"][a]["hist_per_s"]
                                              for a in ("tau", "nuclear")}
                       for p in body["energies"]},
        "invalid_reasons": body["invalid_reasons"],
        "status": body["status"]} | {"d5a": body["energies"]}  # fmt: skip
    write_json(out, rec)
    if body["status"] != "PASS":
        print("D5a FAIL: DEFECT STOP (implementation finding; never re-graded)", file=sys.stderr)
        return 3
    return 0


def d5a_frozen_problem(rec: Mapping[str, Any]) -> str | None:
    """None if the d5a record is the full frozen evidence configuration (n = 20 000 per energy and
    arm, B = 10, energies 100/200/300, k = 3, ATTEMPT 2 (amendment D5a-1) with seeds 30092503-505
    mapped to the energies, both arms present and valid, ledger consumed, PASS, guard recomputed
    under the amended rule; observable (A) RECOMPUTED for every energy from the stored arm tallies
    and required to equal the stored ``check`` and to pass), else the reason.  The attempt-1 FAIL record (status FAIL, seeds
    30092500-502, no attempt key) is refused."""
    if rec.get("status") != "PASS":
        return "status is not PASS"
    if rec.get("attempt") != 2:
        return "attempt is not 2 (the attempt-1 record is never D5a evidence)"
    if rec.get("supersedes_fail_run_id") != D5A_ATTEMPT1_RUN_ID:
        return "supersedes_fail_run_id differs from the attempt-1 run_id"
    if rec.get("guard_rule") != D5A_GUARD_RULE:
        return "guard_rule is not the amendment D5a-1 guard"
    if not rec.get("run_id"):
        return "run_id missing"
    if rec.get("evidence") is not True or rec.get("ledger_consumed") is not True:
        return "not an evidence record (smoke / subset run: evidence or ledger_consumed false)"
    if rec.get("n") != D5A_N or rec.get("n_batches") != 10:
        return "n / n_batches differ from the frozen 20000 / 10"
    if rec.get("k") != D5A_K:
        return f"k differs from the frozen {D5A_K}"
    if [float(e) for e in rec.get("energies_mev", [])] != [float(e) for e in D5A_ENERGIES]:
        return "energies differ from the frozen 100, 200, 300 MeV"
    if list(rec.get("seeds", [])) != d5a_seeds(2):
        return "seeds differ from the frozen attempt-2 seeds 30092503, 30092504, 30092505"
    per = rec.get("d5a")
    if not isinstance(per, list) or len(per) != len(D5A_ENERGIES):
        return "per-energy results missing"
    for j, (e, p) in enumerate(zip(D5A_ENERGIES, per, strict=True)):
        if float(p.get("energy_mev", -1)) != e or p.get("seed") != d5a_seeds(2)[j]:
            return f"energy / seed mapping differs at {e:g} MeV"
        arms = p.get("arms") or {}
        for a in ("tau", "nuclear"):
            r = arms.get(a)
            if r is None:
                return f"arm {a} missing at {e:g} MeV"
            if r.get("valid") is not True or r.get("n") != D5A_N or r.get("n_batches") != 10:
                return f"arm {a} at {e:g} MeV is invalid or not 20000 / 10"
            if float(r.get("energy_mev", -1)) != e or r.get("seed") != d5a_seeds(2)[j]:
                return f"arm {a} at {e:g} MeV has a different energy / seed"
            if r.get("control") != D5B_ARMS[a]:
                return f"arm {a} at {e:g} MeV has control {r.get('control')!r}"
            if r.get("arm") != a:
                return f"arm label {r.get('arm')!r} differs from {a!r} at {e:g} MeV"
            ints = ("candidates_checked", "candidates_above_250", "steps_above_250_checked",
                    "tau_increments_above_250", "sp_interactions", *SPY_INT_KEYS)  # fmt: skip
            if any(isinstance(r.get(f), bool) or not isinstance(r.get(f), int) for f in ints):
                return f"arm {a} at {e:g} MeV: a candidate / step diagnostic is missing"
            if r["sp_interactions"] < 0:
                return f"arm {a} at {e:g} MeV: sp_interactions is negative"
            if r["guard_spy_malformed"] != 0 or min(r[f] for f in SPY_INT_KEYS) < 0:
                return f"arm {a} at {e:g} MeV: a guard spy field is missing or malformed"
            if a == "tau" and (r["candidates_checked"] != 0 or r["sp_interactions"] != 0):
                return (f"arm tau at {e:g} MeV: candidate spy not dead in the tau arm "
                        "(candidates_checked / sp_interactions must be 0)")  # fmt: skip
            if a == "nuclear" and (r["candidates_checked"] <= 0 or r["sp_interactions"] <= 0):
                return (f"arm nuclear at {e:g} MeV: candidate spy not live "
                        "(candidates_checked and sp_interactions must be > 0)")  # fmt: skip
            if a == "nuclear" and r["candidates_checked"] < r["sp_interactions"]:
                return (f"arm nuclear at {e:g} MeV: candidates_checked < sp_interactions")
            if r["candidates_checked"] < 0 or r["candidates_above_250"] != 0 \
                    or r["tau_increments_above_250"] != 0 or r["steps_above_250_checked"] < 0:  # fmt: skip
                return f"arm {a} at {e:g} MeV: a candidate or tau increment above 250 MeV"
            em = r.get("event_energy_max_mev")
            if em is not None and float(em) > D5_GUARD_MEV + 1.0e-9:
                return f"arm {a} at {e:g} MeV: an event above 250 MeV"
            if e > D5_GUARD_MEV and r["steps_above_250_checked"] <= 0:
                return f"arm {a} at {e:g} MeV: no step above 250 MeV was checked"
            cnt = r.get("counters")
            if not isinstance(cnt, Mapping) or any(
                isinstance(cnt.get(c), bool) or cnt.get(c) != 0 for c in D5A_COUNTERS
            ):
                return f"arm {a} at {e:g} MeV: a counter is missing or not 0"
            if not rec.get("d5_proton_table_id") or not (
                r.get("table_id") == r.get("d5_proton_table_id") == rec.get("d5_proton_table_id")
                == rec.get("table_id_loaded")
            ):
                return f"arm {a} at {e:g} MeV: proton table id differs from the record's"
        if not (p.get("check") or {}).get("pass"):
            return f"check at {e:g} MeV is not PASS"
        if e > D5_GUARD_MEV:
            g = (p.get("check") or {}).get("guard")
            if not isinstance(g, Mapping) or g.get("pass") is not True \
                    or g.get("plane_margin_of_z250") != D5A_Z250_MARGIN:  # fmt: skip
                return f"guard block at {e:g} MeV missing, not pass, or a different margin"
            try:
                again = _d5a_guard(arms["tau"], arms["nuclear"])
            except (KeyError, TypeError, ValueError, IndexError) as exc:
                return f"guard at {e:g} MeV cannot be recomputed from the stored arms ({exc!r})"
            if again.get("pass") is not True:
                return f"guard at {e:g} MeV recomputed from the stored arms is not pass"
        stored = p.get("check")
        pts = stored.get("points") if isinstance(stored, Mapping) else None
        if not isinstance(pts, list) or len(pts) != len(D5A_FRACTIONS):
            return f"check at {e:g} MeV has no / wrong point results"
        try:
            again_all = d5a_check(arms["tau"], arms["nuclear"], k=D5A_K)
        except (KeyError, TypeError, ValueError, IndexError, AttributeError) as exc:
            return f"check at {e:g} MeV cannot be recomputed from the stored arms ({exc!r})"
        if again_all.get("pass") is not True:
            return f"check at {e:g} MeV recomputed from the stored arms is not pass"
        if jcanon(again_all) != jcanon(stored):
            return f"check at {e:g} MeV differs from the recomputation"
    return None


def _d5_proton_table_id() -> str:
    from ionmc import nuclear_controls as nc

    return str(nc.D5_PROTON_TABLE_ID)


def expected_argv_d5b(case: str, arm: str, out: str) -> list[str]:
    """The canonical host invocation of a D5b job (stored in the job record)."""
    return [D.HOST_PYTHON, SELF_REL, "d5b-run", "--case", case, "--arm", arm, "--out", out]


D5B_OUT_REL = "validation/generated/v3009/evidence"


def d5b_out_rel(case: str, arm: str) -> str:
    """The frozen output path of a D5b host job (the runner publishes it under
    ``validation/generated/<run id>/v3009/evidence/``)."""
    return f"{D5B_OUT_REL}/d5b-{case}-{arm}.json"


def d5b_generated_dir() -> Path:
    return D.generated_dir()  # type: ignore[no-any-return]


def d5b_host_records_dir() -> Path:
    return D.host_records_dir()  # type: ignore[no-any-return]


def manifest_digest(entries: Mapping[str, str]) -> str:
    """The host runner's output-manifest digest of ``entries`` ({``<root>/<path relative to the
    published run directory>``: file sha256}): sha256 over the sorted lines
    ``f"{rel}\\0{sha256}\\n"`` (``r2_io.published_manifest``)."""
    lines = "".join(f"{rel}\0{entries[rel]}\n" for rel in sorted(entries))
    return hashlib.sha256(lines.encode("utf-8")).hexdigest()


D5B_INPUT_SNAPSHOT_REL = ".ionmc-cache/v3009-d5b-generated"


def d5b_published_root() -> Path:
    """The root holding ``validation/generated/<run id>`` (and ``benchmarks/generated/<run id>``)
    of the attempts' published outputs.  A host job (``D5B_INVENTORY_ENV`` set) gets fresh, empty
    generated directories, so it reads the byte-for-byte copy captured with ``.ionmc-cache`` in
    its signed input snapshot (``D5B_INPUT_SNAPSHOT_REL``); the sandbox reads the real published
    directories.  Either way every file set is verified against the signed
    ``output_manifest_sha256`` of its run record, so the evidence binding is unchanged."""
    if os.environ.get(D5B_INVENTORY_ENV):
        return D.ROOT / D5B_INPUT_SNAPSHOT_REL  # type: ignore[no-any-return]
    return D.ROOT  # type: ignore[no-any-return]


def _d5b_published(rid: str) -> tuple[str | None, dict[str, str]]:
    """(manifest digest, {path: sha256}) of the published outputs of ``rid`` (under
    ``d5b_published_root()``); (None, {}) when the published directory does not exist or is
    unreadable."""
    _attest, _hrr, r2_io = D._host_modules()
    try:
        d, files = r2_io.published_manifest(d5b_published_root(), rid)
    except Exception:  # noqa: BLE001  (RecordError of the reproducer)
        return None, {}
    return str(d), dict(files)


def _d5b_derive(run_ids: Sequence[str], sha: str | None = None
                ) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:  # fmt: skip
    """Derive the attempts (and the published job inputs of the completed ones) from the signed
    host-run records of ``run_ids`` (execution order); every failure is a refusal."""
    if not run_ids or any(not isinstance(r, str) or not r for r in run_ids):
        raise SystemExit("refused: --host-run-ids must list the host run ids in execution order")
    trust = D.pinned_trust()  # also pins the verifier modules to HEAD
    _attest, hrr, _r2 = D._host_modules()
    planned = {tuple(expected_argv_d5b(c, a, d5b_out_rel(c, a))): (c, a) for c, a in D5B_ORDER}
    attempts: list[dict[str, Any]] = []
    jobs: list[dict[str, Any]] = []
    recs: list[dict[str, Any]] = []
    for rid in run_ids:
        f = d5b_host_records_dir() / f"{rid}.json"
        if not f.is_file():
            raise SystemExit(f"refused: no host-run record for {rid}")
        raw = f.read_bytes()
        rec = json.loads(raw)
        if not isinstance(rec, dict):
            raise SystemExit(f"refused: host-run record {rid} is not an object")
        recs.append(rec)
        sha = sha or str(rec.get("sha"))
        if rec.get("sha") != sha or rec.get("sha_after") != sha:
            raise SystemExit(f"refused: host run {rid} is not on the campaign SHA {sha[:12]}")
        digest, files = _d5b_published(rid)
        if digest is None and rec.get("timed_out") is not True:
            raise SystemExit(f"refused: published outputs of {rid} are missing")
        status, why = hrr.verify_run_record(rec, "V3-009", sha, rid, trust,
                                            expected_output_manifest_sha256=digest)  # fmt: skip
        if status != "verified":
            raise SystemExit(f"refused: host-run record {rid} is {status}: {why}")
        argv = rec.get("argv")
        key = planned.get(tuple(argv)) if isinstance(argv, list) else None
        if key is None:
            raise SystemExit(f"refused: host run {rid} did not execute a planned D5b command")
        dur = rec.get("duration_seconds")
        if isinstance(dur, bool) or not isinstance(dur, (int, float)) or not dur > 0:
            raise SystemExit(f"refused: host run {rid} has no positive signed duration")
        clean = (rec.get("succeeded") is True and rec.get("exit_code") == 0
                 and rec.get("dirty_before") is False and rec.get("dirty_after") is False
                 and rec.get("committed_state_unchanged") is True)  # fmt: skip
        in_sha: str | None = None
        if rec.get("timed_out") is True:
            outcome = "timed_out"
        elif clean and rec.get("timed_out") is False:
            outcome = "completed"
            rel = d5b_out_rel(*key)
            jp = d5b_published_root() / "validation" / "generated" / rid / rel.removeprefix(
                "validation/generated/")  # fmt: skip
            if not jp.is_file():
                raise SystemExit(f"refused: the published job file of {rid} is missing")
            in_sha = sha256_bytes(jp.read_bytes())
            if files.get(rel) != in_sha:
                raise SystemExit(f"refused: the job file of {rid} differs from its manifest")
            job = json.loads(jp.read_bytes())
            if (job.get("case"), job.get("arm")) != key or job.get("argv") != argv \
                    or job.get("code_sha") != sha:  # fmt: skip
                raise SystemExit(f"refused: the job file of {rid} differs from its host run")
            if float(job["wall_s"]) > float(dur) + 1.0:
                raise SystemExit(f"refused: the job file of {rid} wall_s exceeds the host time")
            jobs.append(job)
        else:
            raise SystemExit(f"refused: host run {rid} failed: not a frozen outcome")
        attempts.append({"case": key[0], "arm": key[1], "host_run_id": rid, "outcome": outcome,
                         "wall_s": float(dur), "record_sha256": sha256_bytes(raw),
                         "input_sha256": in_sha, "sha": sha,
                         "started_at": rec.get("started_at"),
                         "finished_at": rec.get("finished_at")})  # fmt: skip
    _d5_attempt_checks(attempts)
    _d5b_chain(attempts, recs)
    return attempts, jobs


def _iso(ts: Any, what: str) -> datetime.datetime:
    try:
        return datetime.datetime.fromisoformat(str(ts).replace("Z", "+00:00"))
    except ValueError:
        raise SystemExit(f"refused: {what} has no parseable timestamp ({ts!r})") from None


def _rid_stamp(rid: str) -> str:
    m = re.fullmatch(r"RUN-(\d{8}T\d{6}Z)-[0-9a-f]{8}", rid)
    if m is None:
        raise SystemExit(f"refused: {rid} is not a host-runner run id")
    return m.group(1)


def _inv_entries(rec: Mapping[str, Any], rid: str) -> dict[str, str | None]:
    _attest, hrr, _r2 = D._host_modules()
    try:
        return hrr.inventory_entries(dict(rec))  # type: ignore[no-any-return]
    except Exception as exc:  # noqa: BLE001  (ArchiveInventoryError)
        raise SystemExit(f"refused: host run {rid} has no valid archive inventory: {exc}") from exc


def _d5b_chain(attempts: list[dict[str, Any]], recs: Sequence[Mapping[str, Any]]) -> None:
    """Order chain: attempt i's signed archive inventory lists every earlier attempt with its
    record digest and no attempt j >= i; run-id stamps strictly increase; a run starts after the
    previous one finished."""
    ids = [t["host_run_id"] for t in attempts]
    for i, (t, rec) in enumerate(zip(attempts, recs, strict=True)):
        inv = _inv_entries(rec, t["host_run_id"])
        for j in range(len(attempts)):
            if j < i and inv.get(ids[j]) != attempts[j]["record_sha256"]:
                raise SystemExit(f"refused: host run {ids[i]} does not list the earlier attempt "
                                 f"{ids[j]} in its archive inventory (order chain)")  # fmt: skip
            if j >= i and ids[j] in inv:
                raise SystemExit(f"refused: host run {ids[i]} lists the later attempt {ids[j]} "
                                 "in its archive inventory (order chain)")  # fmt: skip
        if i:
            if _rid_stamp(ids[i]) <= _rid_stamp(ids[i - 1]):
                raise SystemExit(f"refused: run ids {ids[i - 1]}, {ids[i]} are not increasing")
            if _iso(rec.get("started_at"), ids[i]) <= _iso(recs[i - 1].get("finished_at"),
                                                           ids[i - 1]):  # fmt: skip
                raise SystemExit(f"refused: {ids[i]} did not start after {ids[i - 1]} finished")
        t["inventory_chain_ok"] = True


def d5b_check_witness(witness_rid: str, attempts: Sequence[Mapping[str, Any]], sha: str
                      ) -> dict[str, Any]:  # fmt: skip
    """The completeness witness: a signed, clean ``d5b-witness`` host run after the last attempt
    whose archive inventory lists every attempt (digest-checked), no incomplete run and not
    itself; every run in the inventory is materialized and digest-checked, and no D5b command
    outside ``attempts`` (a retry, a post-cutoff run, another witness) exists."""
    trust = D.pinned_trust()
    _attest, hrr, _r2 = D._host_modules()
    recdir = d5b_host_records_dir()
    f = recdir / f"{witness_rid}.json"
    if not f.is_file():
        raise SystemExit(f"refused: no host-run record for the witness {witness_rid}")
    raw = f.read_bytes()
    rec = json.loads(raw)
    digest, _files = _d5b_published(witness_rid)
    status, why = hrr.verify_run_record(rec, "V3-009", sha, witness_rid, trust,
                                        expected_output_manifest_sha256=digest)  # fmt: skip
    if status != "verified":
        raise SystemExit(f"refused: witness record {witness_rid} is {status}: {why}")
    if rec.get("argv") != [D.HOST_PYTHON, SELF_REL, "d5b-witness"]:
        raise SystemExit(f"refused: host run {witness_rid} is not the d5b-witness command")
    if not (rec.get("sha") == sha and rec.get("sha_after") == sha and rec.get("succeeded") is True
            and rec.get("exit_code") == 0 and rec.get("timed_out") is False
            and rec.get("dirty_before") is False and rec.get("dirty_after") is False
            and rec.get("committed_state_unchanged") is True):  # fmt: skip
        raise SystemExit(f"refused: the witness {witness_rid} did not succeed cleanly on {sha[:12]}")
    last = attempts[-1]
    if _rid_stamp(witness_rid) <= _rid_stamp(str(last["host_run_id"])) or _iso(
            rec.get("started_at"), witness_rid) <= _iso(
            last.get("finished_at"), str(last["host_run_id"])):  # fmt: skip
        raise SystemExit("refused: the witness did not run after the last attempt")
    inv = _inv_entries(rec, witness_rid)
    if witness_rid in inv:
        raise SystemExit("refused: the witness lists itself in its archive inventory")
    if any(d is None for d in inv.values()):
        raise SystemExit("refused: the witness inventory has an incomplete run: "
                         + ", ".join(sorted(r for r, d in inv.items() if d is None)))  # fmt: skip
    for t in attempts:
        if inv.get(str(t["host_run_id"])) != t["record_sha256"]:
            raise SystemExit(f"refused: the witness inventory lacks attempt {t['host_run_id']}")
    built: dict[str, str | None] = {}
    ids = {str(t["host_run_id"]) for t in attempts}
    for rid, want in inv.items():
        rf = recdir / f"{rid}.json"
        if not rf.is_file() or sha256_bytes(rf.read_bytes()) != want:
            raise SystemExit(f"refused: the materialized record of {rid} is missing or differs "
                             "from the witness inventory")  # fmt: skip
        built[rid] = want
        other = json.loads(rf.read_bytes())
        argv = other.get("argv")
        head = argv[:3] if isinstance(argv, list) else []
        if head == [D.HOST_PYTHON, SELF_REL, "d5b-run"] and rid not in ids:
            raise SystemExit(f"refused: omitted D5b attempt {rid}")
        if head == [D.HOST_PYTHON, SELF_REL, "d5b-witness"]:
            raise SystemExit(f"refused: a second d5b-witness run {rid}: one witness only")
    ok, why = hrr.check_archive_inventory(rec, built)
    if not ok:
        raise SystemExit(f"refused: the witness inventory does not match the archive: {why}")
    blk = rec["archive_inventory"]
    return {"host_run_id": witness_rid, "record_sha256": sha256_bytes(raw), "sha": sha,
            "started_at": rec.get("started_at"), "inventory_total_runs": blk["total_runs"],
            "inventory_digest": blk["digest"]}  # fmt: skip


def d5b_attempts_from_records(run_ids: Sequence[str], sha: str | None = None
                              ) -> list[dict[str, Any]]:  # fmt: skip
    """The attempt manifest derived from verified signed host-run records (never declared)."""
    return _d5b_derive(run_ids, sha)[0]


def d5b_verify_attempts(attempts: Sequence[Mapping[str, Any]]
                        ) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:  # fmt: skip
    """``triggers``: the recorded attempts must equal those re-derived from the host records;
    returns (attempts, the jobs loaded from the verified published files)."""
    if not attempts or not isinstance(attempts[0], Mapping):
        raise SystemExit("refused: d5.json attempts are malformed")
    derived, jobs = _d5b_derive([str(t.get("host_run_id")) for t in attempts],
                                sha=str(attempts[0].get("sha")))  # fmt: skip
    if jcanon(derived) != jcanon([dict(t) for t in attempts]):
        raise SystemExit("refused: d5.json attempts differ from the verified host-run records")
    return derived, jobs


def src_tree_of(sha: str) -> str:
    """``git rev-parse <sha>:src/ionmc`` (refuses when the commit is unavailable)."""
    return _git("rev-parse", f"{sha}:src/ionmc").strip()


def jcanon(obj: Any) -> Any:
    """The canonical form of a value as ``write_json`` stores it (NaN / inf -> null, numpy values
    converted, keys as strings): compare stored records with recomputed values through this."""
    return json.loads(dumps(obj))


D5_RECON_KEYS = ("status", "invalid_ions", "invalid_reason", "outcomes", "per_ion",
                 "cumulative_wall_s", "budget_cutoff_index", "timed_out", "cases_present",
                 "cases_missing", "complete", "seeds", "code_sha_jobs", "src_ionmc_tree_jobs",
                 "host_jobs")  # fmt: skip


D5B_INVENTORY_ENV = "IONMC_HOST_ARCHIVE_INVENTORY"  # host_runner.INVENTORY_ENV
D5_COLLECT_RUN_NAME = "d5-collect-run.json"
D5_COLLECT_EVIDENCE_REL = f"{D5B_OUT_REL}/d5.json"
D5_LEDGER_EVIDENCE_REL = f"{D5B_OUT_REL}/seed-ledger.json"
D5_SEALED_KEYS = (*D5_RECON_KEYS, "run_id", "ledger_consumed", "ledger_complete", "cases_present",
                  "cases_missing", "attempts", "witness", "collection", "code_sha",
                  "src_ionmc_tree", "collect_code_sha", "void_collections",
                  "published_input_root")  # fmt: skip


def expected_argv_d5b_collect(run_ids: Sequence[str], witness_run_id: str) -> list[str]:
    """The frozen host command of the collection job (it publishes d5.json and the consumed
    ledger under ``validation/generated/<run id>/v3009/evidence/``)."""
    return [D.HOST_PYTHON, SELF_REL, "d5b-collect", "--host-run-ids", ",".join(run_ids),
            "--witness-run-id", witness_run_id, "--out", D5_COLLECT_EVIDENCE_REL]  # fmt: skip


def is_ancestor(a: str, b: str) -> bool:
    """``git merge-base --is-ancestor a b`` at the repository root (False on any error)."""
    try:
        subprocess.run(["git", "merge-base", "--is-ancestor", a, b], cwd=D.ROOT, check=True,
                       capture_output=True)  # fmt: skip
    except (subprocess.SubprocessError, OSError):
        return False
    return True


def d5b_check_collect_sha(sha: str, csha: str) -> None:
    """The collection SHA C is the campaign SHA S or a descendant with the same ``src/ionmc``
    tree (A-11 clarification 5 (4))."""
    if csha == sha:
        return
    if not is_ancestor(sha, csha):
        raise SystemExit(f"refused: the campaign SHA {sha[:12]} is not an ancestor of the "
                         f"collection SHA {csha[:12]}")  # fmt: skip
    if src_tree_of(csha) != src_tree_of(sha):
        raise SystemExit(f"refused: the collection SHA {csha[:12]} changes src/ionmc against the "
                         f"campaign SHA {sha[:12]}")  # fmt: skip


def d5b_void_problem(rid: str, rec: Mapping[str, Any], allowed_shas: Collection[str],
                     wid: str) -> str | None:  # fmt: skip
    """None when ``rid`` is a void collection attempt: a signed ``d5b-collect`` host run refused
    before it wrote anything (non-zero exit, no output manifest, no published file, clean tree,
    SHA in ``allowed_shas``, started after the witness ``wid``); else the reason it is not."""
    argv = rec.get("argv")
    if not (isinstance(argv, list) and argv[:3] == [D.HOST_PYTHON, SELF_REL, "d5b-collect"]):
        return "not a d5b-collect command"
    code = rec.get("exit_code")
    if not isinstance(code, int) or isinstance(code, bool) or code == 0:
        return "exit code is not a non-zero integer"
    if rec.get("succeeded") is not False or rec.get("timed_out") is not False:
        return "the run succeeded or timed out"
    if rec.get("output_manifest_sha256") is not None:
        return "the run has an output manifest"
    if _d5b_published(rid)[0] is not None:
        return "a published output exists"
    if (rec.get("dirty_before") is not False or rec.get("dirty_after") is not False
            or rec.get("committed_state_unchanged") is not True):  # fmt: skip
        return "the tree was dirty or the committed state changed"
    sha = rec.get("sha")
    if not isinstance(sha, str) or sha != rec.get("sha_after") or sha not in allowed_shas:
        return "the SHA is not the campaign or collection SHA"
    if _rid_stamp(rid) <= _rid_stamp(wid):
        return "the run is not after the witness"
    _attest, hrr, _r2 = D._host_modules()
    status, why = hrr.verify_run_record(dict(rec), "V3-009", sha, rid, D.pinned_trust(),
                                        expected_output_manifest_sha256=None)  # fmt: skip
    return None if status == "verified" else f"the signed record is {status}: {why}"


def d5b_collect_voids(rids: Iterable[str], wid: str, allowed_shas: Collection[str],
                      exclude: str | None = None) -> list[dict[str, Any]]:  # fmt: skip
    """The void collection attempts among the materialized records of ``rids`` (summaries sorted
    by run id stamp); any other ``d5b-collect`` run except ``exclude`` is a refusal."""
    out: list[dict[str, Any]] = []
    for rid in rids:
        f = d5b_host_records_dir() / f"{rid}.json"
        if rid == exclude or not f.is_file():
            continue
        try:
            raw = f.read_bytes()
            rec = json.loads(raw)
        except (OSError, ValueError):
            continue
        argv = rec.get("argv") if isinstance(rec, dict) else None
        if not (isinstance(argv, list) and argv[:3] == [D.HOST_PYTHON, SELF_REL, "d5b-collect"]):
            continue
        why = d5b_void_problem(rid, rec, allowed_shas, wid)
        if why is not None:
            raise SystemExit(f"refused: a previous collection run exists: {rid} (one collection "
                             f"only; not a void collection: {why})")  # fmt: skip
        out.append({"host_run_id": rid, "record_sha256": sha256_bytes(raw), "sha": rec["sha"],
                    "exit_code": rec["exit_code"], "stderr_sha256": rec.get("stderr_sha256"),
                    "started_at": rec.get("started_at")})  # fmt: skip
    return sorted(out, key=lambda v: _rid_stamp(v["host_run_id"]))


def _head_check(rid: str, rec: Mapping[str, Any], ids: set[str], wid: str, cid: str | None,
                voids: Collection[str] = ()) -> None:  # fmt: skip
    """No D5b command outside the collected campaign: d5b-run must be an attempt, d5b-witness the
    witness, d5b-collect the one collection run ``cid`` (None: none may exist yet) or a void
    collection attempt of ``voids``."""
    argv = rec.get("argv")
    head = argv[:3] if isinstance(argv, list) else []
    if head == [D.HOST_PYTHON, SELF_REL, "d5b-run"] and rid not in ids:
        raise SystemExit(f"refused: omitted D5b attempt {rid}")
    if head == [D.HOST_PYTHON, SELF_REL, "d5b-witness"] and rid != wid:
        raise SystemExit(f"refused: a second d5b-witness run {rid}: one witness only")
    if head == [D.HOST_PYTHON, SELF_REL, "d5b-collect"] and rid != cid and rid not in voids:
        raise SystemExit(f"refused: a previous collection run exists: {rid} (one collection only)")


def d5b_check_snapshot(entries: Mapping[str, str | None], attempts: Sequence[Mapping[str, Any]],
                       witness: Mapping[str, Any], exact: bool,
                       voids: Collection[str] = ()) -> None:  # fmt: skip
    """The signed pre-launch archive snapshot of the collection run: no incomplete run, every
    attempt, the witness and every void collection attempt listed with their record digests, every
    listed record materialized with its digest (and, ``exact``, nothing else materialized), the
    witness the newest listed run that is not a void collection, and no D5b command outside the
    campaign (no earlier collection other than a void one)."""
    recdir = d5b_host_records_dir()
    for r, d in entries.items():
        if d is None:
            raise SystemExit(f"refused: archive snapshot: incomplete run {r} (finality unproven)")
    for t in attempts:
        if entries.get(str(t["host_run_id"])) != t["record_sha256"]:
            raise SystemExit(f"refused: the archive snapshot lacks attempt {t['host_run_id']}")
    wid = str(witness.get("host_run_id"))
    if entries.get(wid) != witness.get("record_sha256"):
        raise SystemExit("refused: the archive snapshot lacks the witness")
    for v in voids:
        if v not in entries:
            raise SystemExit(f"refused: the archive snapshot lacks the void collection {v}")
    ids = {str(t["host_run_id"]) for t in attempts}
    for rid, want in entries.items():
        _rid_stamp(rid)
        f = recdir / f"{rid}.json"
        if not f.is_file() or sha256_bytes(f.read_bytes()) != want:
            raise SystemExit(f"refused: the listed record of {rid} is not materialized or "
                             "differs from the snapshot")  # fmt: skip
        _head_check(rid, json.loads(f.read_bytes()), ids, wid, None, voids)
    if exact:
        extra = sorted({f.stem for f in recdir.glob("RUN-*.json")} - set(entries))
        if extra:
            raise SystemExit(f"refused: materialized record {extra[0]} is not in the snapshot")
    order = sorted((r for r in entries if r not in voids), key=_rid_stamp)
    if order[-1] != wid or (len(order) > 1 and _rid_stamp(order[-1]) == _rid_stamp(order[-2])):
        raise SystemExit(f"refused: the witness {wid} is not the newest run of the snapshot")


def d5b_read_mounted_inventory() -> tuple[dict[str, Any], bytes]:
    """The host runner's signed pre-launch archive inventory mounted in this job."""
    path = os.environ.get(D5B_INVENTORY_ENV)
    if not path:
        raise SystemExit("refused: collect must run as a host job "
                         f"({D5B_INVENTORY_ENV} is not set)")  # fmt: skip
    try:
        raw = Path(path).read_bytes()
        doc = json.loads(raw)
    except (OSError, ValueError):
        raise SystemExit(f"refused: collect must run as a host job ({path} unreadable)") from None
    attest, _hrr, _r2 = D._host_modules()
    status, why = attest.classify_record(doc, D.pinned_trust(), "host-runner")
    if status != "verified":
        raise SystemExit(f"refused: the mounted archive inventory is {status}: {why}")
    if not isinstance(doc, dict) or doc.get("task_id") != "V3-009":
        raise SystemExit("refused: the mounted archive inventory is not a V3-009 inventory")
    return doc, raw


def d5b_collection_snapshot(doc: Mapping[str, Any], raw: bytes,
                            voids: Collection[str] = ()) -> dict[str, Any]:  # fmt: skip
    """The collection summary stored in ``d5.json`` (from the signed inventory file);
    ``newest_run_id`` is the newest listed run that is not a void collection."""
    listed = dict(doc.get("records") or [])
    return {"collect_run_id": doc.get("run_id"), "inventory_sha256": sha256_bytes(raw),
            "inventory_total_runs": doc.get("total_runs"), "inventory_digest": doc.get("digest"),
            "newest_run_id": max((r for r in listed if r not in voids), key=_rid_stamp),
            "newest_listed_run_id": max(listed, key=_rid_stamp)}  # fmt: skip


def d5b_current_closure(attempts: Sequence[Mapping[str, Any]], witness: Mapping[str, Any],
                        collect_run_id: str, voids: Collection[str] = ()) -> dict[str, Any]:
    """The CURRENT materialized archive: proved complete by the newest record's signed
    inventory (which must list the witness, every attempt, every void collection attempt and the
    collection run), no D5b command outside the campaign, exactly one collection run."""
    trust = D.pinned_trust()
    _attest, hrr, _r2 = D._host_modules()
    recdir = d5b_host_records_dir()
    recs: dict[str, dict[str, Any]] = {}
    raws: dict[str, bytes] = {}
    for f in sorted(recdir.glob("RUN-*.json")):
        rid = f.stem
        _rid_stamp(rid)  # malformed names are refused
        raw = f.read_bytes()
        try:
            rec = json.loads(raw)
        except ValueError:
            raise SystemExit(f"refused: the materialized record {f.name} is unreadable") from None
        if not isinstance(rec, dict) or rec.get("run_id") != rid:
            raise SystemExit(f"refused: the materialized record {f.name} has another run_id")
        recs[rid], raws[rid] = rec, raw
    if collect_run_id not in recs:
        raise SystemExit(f"refused: the collection run {collect_run_id} is not materialized")
    order = sorted(recs, key=_rid_stamp)
    if len(order) > 1 and _rid_stamp(order[-1]) == _rid_stamp(order[-2]):
        raise SystemExit(f"refused: the newest host runs {order[-2]}, {order[-1]} tie")
    newest = order[-1]
    n_rec = recs[newest]
    digest, _files = _d5b_published(newest)
    status, why = hrr.verify_run_record(n_rec, "V3-009", n_rec.get("sha"), newest, trust,
                                        expected_output_manifest_sha256=digest)  # fmt: skip
    if status != "verified":
        raise SystemExit(f"refused: newest host-run record {newest} is {status}: {why}")
    inv_n = _inv_entries(n_rec, newest)
    for r, d in inv_n.items():
        if d is None:
            raise SystemExit(f"refused: archive closure: incomplete run {r} in the newest "
                             "inventory (finality unproven)")  # fmt: skip
    wid = str(witness.get("host_run_id"))
    chain = {wid: witness.get("record_sha256"),
             **{str(t["host_run_id"]): t["record_sha256"] for t in attempts}}
    if newest != collect_run_id:
        chain[collect_run_id] = sha256_bytes(raws[collect_run_id])
    for v in voids:
        if v not in raws:
            raise SystemExit(f"refused: the void collection {v} is not materialized")
        if v != newest:
            chain[v] = sha256_bytes(raws[v])
    for r, d in chain.items():
        if inv_n.get(r) != d:
            raise SystemExit(f"refused: the current newest record does not list {r}")
    entries: dict[str, str | None] = {r: sha256_bytes(raws[r]) for r in recs if r != newest}
    ok, why = hrr.check_archive_inventory(n_rec, entries)
    if not ok:
        raise SystemExit(f"refused: the materialized archive does not match the signed "
                         f"inventory of {newest}: {why}")  # fmt: skip
    ids = {str(t["host_run_id"]) for t in attempts}
    for rid, rec in recs.items():
        _head_check(rid, rec, ids, wid, collect_run_id, voids)
    allv = {r: sha256_bytes(raws[r]) for r in recs}
    return {"newest_run_id": newest, "newest_record_sha256": allv[newest],
            "total_runs": len(recs), "digest": hrr.archive_digest(allv)}  # fmt: skip


def _collect_record_checks(d5: Mapping[str, Any], attempts: Sequence[Mapping[str, Any]],
                           witness: Mapping[str, Any], cid: str, rec_sha: str | None = None
                           ) -> tuple[dict[str, Any], bytes]:  # fmt: skip
    """The signed collection-run record: identity, command, clean success on the collection SHA
    (the campaign SHA or a descendant with the same ``src/ionmc`` tree) and the
    archive-inventory block against ``d5['collection']``; returns (record, record bytes)."""
    trust = D.pinned_trust()
    _attest, hrr, _r2 = D._host_modules()
    f = d5b_host_records_dir() / f"{cid}.json"
    if not f.is_file():
        raise SystemExit(f"refused: no host-run record for the collection run {cid}")
    raw = f.read_bytes()
    if rec_sha is not None and sha256_bytes(raw) != rec_sha:
        raise SystemExit("refused: the collection record differs from its recorded digest")
    rec = json.loads(raw)
    digest, _files = _d5b_published(cid)
    status, why = hrr.verify_run_record(rec, "V3-009", rec.get("sha"), cid, trust,
                                        expected_output_manifest_sha256=digest)  # fmt: skip
    if status != "verified":
        raise SystemExit(f"refused: collection record {cid} is {status}: {why}")
    ids = [str(t["host_run_id"]) for t in attempts]
    wid = str(witness["host_run_id"])
    if rec.get("argv") != expected_argv_d5b_collect(ids, wid):
        raise SystemExit(f"refused: host run {cid} did not execute the planned collection command")
    sha = attempts[0]["sha"]
    csha = d5.get("collect_code_sha")
    if not isinstance(csha, str) or not csha:
        raise SystemExit("refused: d5.json carries no collect_code_sha")
    d5b_check_collect_sha(sha, csha)
    if not (rec.get("sha") == csha and rec.get("sha_after") == csha
            and rec.get("succeeded") is True
            and rec.get("exit_code") == 0 and rec.get("timed_out") is False
            and rec.get("dirty_before") is False and rec.get("dirty_after") is False
            and rec.get("committed_state_unchanged") is True):  # fmt: skip
        raise SystemExit(f"refused: the collection run {cid} did not succeed cleanly on {csha[:12]}")
    blk = rec.get("archive_inventory")
    col = d5.get("collection")
    if not isinstance(blk, Mapping) or not isinstance(col, Mapping) or (
            blk.get("file_sha256") != col.get("inventory_sha256")
            or blk.get("total_runs") != col.get("inventory_total_runs")
            or blk.get("digest") != col.get("inventory_digest")
            or col.get("collect_run_id") != cid):  # fmt: skip
        raise SystemExit("refused: the collection record's inventory block differs from "
                         "d5.json collection")  # fmt: skip
    return rec, raw


def d5b_check_voids(d5: Mapping[str, Any], wid: str, cid: str) -> list[str]:
    """Re-derive the void collection attempts from the materialized archive (every ``d5b-collect``
    record other than ``cid``) and require them, with their summaries, to equal
    ``d5['void_collections']`` exactly; returns their run ids."""
    sha = str(d5.get("code_sha"))
    csha = str(d5.get("collect_code_sha"))
    rids = sorted(f.stem for f in d5b_host_records_dir().glob("RUN-*.json"))
    want = d5b_collect_voids(rids, wid, {sha, csha}, exclude=cid)
    if jcanon(want) != jcanon(d5.get("void_collections")):
        raise SystemExit("refused: d5.json void_collections differ from the void collection "
                         "attempts of the materialized archive")  # fmt: skip
    return [v["host_run_id"] for v in want]


def d5b_check_campaign(d5: Mapping[str, Any], ledger_raw: bytes) -> dict[str, Any]:
    """``triggers``: re-verify the signed records, the order chain, the witness, the collection
    run (and its signed archive snapshot), bind the record identity to the campaign SHA, rebuild
    the complete D5 result from the verified published jobs, and check the sealed record bytes;
    any difference with ``d5`` is refused.  ``ledger_raw`` are the ledger bytes the caller parsed
    and digests; these bytes are verified here (the ledger is not read a second time)."""
    att = d5["attempts"]
    attempts, jobs = d5b_verify_attempts(att)
    sha = attempts[0]["sha"]
    w = d5.get("witness")
    if not isinstance(w, Mapping) or not w.get("host_run_id"):
        raise SystemExit("refused: d5.json carries no completeness witness")
    if jcanon(d5b_check_witness(str(w["host_run_id"]), attempts, sha)) != jcanon(dict(w)):
        raise SystemExit("refused: d5.json witness differs from the verified witness run")
    if any(t["sha"] != d5.get("code_sha") for t in attempts):
        raise SystemExit("refused: d5.json code_sha differs from the signed attempt SHA")
    if src_tree_of(sha) != d5.get("src_ionmc_tree"):
        raise SystemExit("refused: d5.json src_ionmc_tree differs from the campaign commit's")
    want = run_d5(jobs, attempts)
    strip = lambda hj: [{k: v for k, v in h.items() if k != "log_dir"} for h in hj]  # noqa: E731
    diff = []
    for k in D5_RECON_KEYS:
        a, b = want.get(k), d5.get(k)
        if k == "host_jobs":
            a, b = strip(a), strip(b or [])
        if jcanon(a) != jcanon(b):
            diff.append(k)
    if diff:
        raise SystemExit("refused: d5.json differs from the result reconstructed from the "
                         "verified host jobs: " + ", ".join(diff))
    b2 = canonical_b2_dir()
    cr_path = b2 / D5_COLLECT_RUN_NAME
    if not cr_path.is_file():
        raise SystemExit(f"refused: {D5_COLLECT_RUN_NAME} is missing (run d5b-seal)")
    try:
        cr = json.loads(cr_path.read_text(encoding="utf-8"))
    except ValueError:
        raise SystemExit(f"refused: {D5_COLLECT_RUN_NAME} is not JSON") from None
    cid = str(cr.get("collect_run_id"))
    rec, raw = _collect_record_checks(d5, attempts, w, cid, cr.get("record_sha256"))
    col = d5["collection"]
    voids = d5b_check_voids(d5, str(w["host_run_id"]), cid)
    if (cr.get("collect_sha") != d5.get("collect_code_sha")
            or cr.get("input_manifest_sha256") != rec.get("input_manifest_sha256")
            or d5.get("published_input_root") != D5B_INPUT_SNAPSHOT_REL):  # fmt: skip
        raise SystemExit(f"refused: {D5_COLLECT_RUN_NAME} / d5.json differ from the collection "
                         "record (collect_sha, input_manifest_sha256, published_input_root)")  # fmt: skip
    blk_entries = _inv_entries(rec, cid)
    # the signed collection snapshot
    d5b_check_snapshot(blk_entries, attempts, w, exact=False, voids=voids)
    if col.get("newest_run_id") != str(w["host_run_id"]):
        raise SystemExit("refused: d5.json collection newest_run_id is not the witness")
    d5_path = b2 / "d5.json"
    d5_raw = d5_path.read_bytes() if d5_path.is_file() else b""
    sealed = {"d5_sha256": sha256_bytes(d5_raw), "ledger_sha256": sha256_bytes(ledger_raw)}
    if {k: cr.get(k) for k in sealed} != sealed or not d5_raw or not ledger_raw:
        raise SystemExit(f"refused: the record directory files differ from {D5_COLLECT_RUN_NAME}")
    # The manifest of the two canonical files is ALWAYS recomputed and compared with the SIGNED
    # output manifest of the collect run (it covers every byte of d5.json and of the ledger, so no
    # separate per-key check of the stored file is needed); the ledger must not change after the
    # seal.  A published directory that still exists must give the same digest.
    mdig = manifest_digest({D5_COLLECT_EVIDENCE_REL: sealed["d5_sha256"],
                            D5_LEDGER_EVIDENCE_REL: sealed["ledger_sha256"]})  # fmt: skip
    pdigest, _pfiles = _d5b_published(cid)
    if (mdig != rec.get("output_manifest_sha256") or mdig != cr.get("published_manifest_sha256")
            or (pdigest is not None and pdigest != mdig)):  # fmt: skip
        raise SystemExit("refused: record-directory d5.json / ledger are not the collect run's "
                         "published outputs")  # fmt: skip
    # d5 (the record handed to triggers) must be the sealed file: this guards a caller-edited dict
    # (in the CLI it is that file, in tests it may be edited)
    file_doc = json.loads(d5_raw)
    for k in D5_SEALED_KEYS:
        if jcanon(file_doc.get(k)) != jcanon(d5.get(k)):
            raise SystemExit(f"refused: d5.json {k} differs from the sealed record file")
    return d5b_current_closure(attempts, w, cid, voids)  # the CURRENT archive must still be closed


def d5b_seed(case: str) -> int:
    return seed(5, 10 * D5B_ROWS[case][0])


def d5b_job(case: str, arm: str, out: str, n: int = D5B_N, n_batches: int = D5B_BATCHES
            ) -> dict[str, Any]:  # fmt: skip
    """Run one D5b job (python, campaign configuration of the driver, control = the arm's)."""
    import time

    from ionmc.config import validate
    from ionmc.transport.run import run_range

    cid, ion, e_per_u = D5B_ROWS[case]
    O = _obs()  # noqa: N806
    sd = d5b_seed(case)
    p = {"ion": ion, "e_per_u": e_per_u, "thin": False, "nuclear": True,
         "control": D5B_ARMS[arm]}  # fmt: skip
    eff = validate(D.build_config(p, n, n_batches, sd, TABLE_ID, D.EVIDENCE_PHYSICS_EXTRA))
    print(f"d5b-run {case} {arm}: n={n} B={n_batches} seed={sd}", flush=True)
    t0 = time.perf_counter()
    part = run_range(eff, 0, n)
    wall = time.perf_counter() - t0
    print(f"d5b-run {case} {arm}: {wall:.1f} s ({n / wall:.3f} hist/s)", flush=True)
    res = D._finish(eff, [part])
    a = D.arrays_of(res)
    meta = _d5_meta(part)
    z = O.centres(a["idd__energy"].shape[-1], 1.0)
    be = a["idd__batch_energy"]
    rows = be.reshape(be.shape[0], -1, be.shape[-1]).sum(axis=1)
    r80, r20, _ = O.r80_r20(z, O.idd(a["idd__energy"]))
    acc = D._accounting(res) or {}
    diag = meta.get("nuclear_diagnostics") or {}
    return {
        "schema": D5_SCHEMA_JOB, "subcommand": "d5b-run", **code_identity(),
        "argv": expected_argv_d5b(case, arm, out), "case": case, "arm": arm,
        "control": D5B_ARMS[arm], "seed": sd, "n": n, "n_batches": n_batches,
        "table_id": TABLE_ID, "d5_proton_table_id": str(meta["table_id"]),
        "wall_s": wall, "hist_per_s": n / wall, "valid": bool(res.valid),
        "d5": {k: np.asarray(meta[k]).tolist() for k in (
            "sp_cross_total", "sp_cross_unint", "sp_cross_exptau", "sp_tau_sum",
            "sp_interactions", "sp_track_above_250_mm")},
        "d5_pitch_mm": float(meta["pitch_mm"]), "d5_n_planes": int(meta["n_planes"]),
        "d5_mode": str(meta["mode"]),
        "sp_interaction_events": int(sum(v["events"] for v in diag.values())),
        "idd_batch_energy_mev": rows.tolist(),
        "flu_fz1_mean": np.asarray(a["flu__q__fz1__mean"]).ravel().tolist(),
        "flu_fz1_std": np.asarray(a["flu__q__fz1__std"]).ravel().tolist(),
        "r80_mm": r80, "r20_mm": r20,
        "sr1": {k: acc.get(k) for k in ("kappa_z1", "M_p_estimate", "M_d_estimate",
                                        "M_t_estimate", "M_estimate")},
        "not_a_clinical_claim": True,
    }  # fmt: skip


def cmd_d5b_run(case: str, arm: str, out: Path, n: int = D5B_N) -> int:
    rec = d5b_job(case, arm, str(out), n=n)
    write_json(out, rec)
    return 0


def _se_rows(x: np.ndarray) -> np.ndarray:
    return np.asarray(_obs().batch_se(x))


def d5_case(jobs: Mapping[str, Mapping[str, Any]], k: float = D5_K) -> dict[str, Any]:
    """Per-case D5 evaluation from the tau (off, expectation) and nuclear (on) jobs:
    (A) per BUILD-Z plane (plane_index of the tau arm's own R80 at 0.25/0.5/0.75/0.95): on-arm
    non-interacted crossings per history F vs off-arm exp(-tau)-weighted crossings E, agreement
    ``|F - E| <= k sqrt(SE_F^2 + SE_E^2)`` (batch SE); (B) the on/off total Z = 1 plane fluence
    ratio (tally ``fz1``: p + d + t, all generations; ratio of the stored ``flu__q__fz1__mean``
    at the plane; the stored std is ``sqrt(variance_of_mean)``, i.e. already the standard error
    of the mean over the batches, so SE = std and the ratio SE is the delta method; report-only),
    with the fragment-proton crossing ratio (``sp_cross_total``) as the information row
    ``b_fragment_proton_crossings``; (C) distal dose ratio on/off over
    R80 + 0..10 cm of the tau arm's R80 (the ten 1 cm tail bins of ``tail_fractions``), the batch
    means of the idd energies with delta-method SE; r_k = 1 - <exp(-tau)>_k (off arm; per-batch
    exptau / total, NaN where nothing crosses) with batch SE; H5 FIRED iff r_k > 3 SE at >= 2
    planes AND (A) agrees at every plane; (A) failing at a plane -> INVALID (H5 NOT_EVALUABLE)."""
    O = _obs()  # noqa: N806
    tau, nuc = jobs["tau"], jobs["nuclear"]
    nb = int(tau["n_batches"])
    nbh = float(tau["n"]) / nb
    pitch, npl = float(tau["d5_pitch_mm"]), int(tau["d5_n_planes"])
    r80 = float(tau["r80_mm"])
    tt = {kk: np.asarray(tau["d5"][kk], dtype=np.float64) for kk in ("sp_cross_total",
          "sp_cross_unint", "sp_cross_exptau")}  # fmt: skip
    nn = {kk: np.asarray(nuc["d5"][kk], dtype=np.float64) for kk in ("sp_cross_total",
          "sp_cross_unint", "sp_cross_exptau")}  # fmt: skip
    planes: list[dict[str, Any]] = []
    for f in O.PLANE_FRACTIONS:
        i = O.plane_index(r80, f, pitch, npl)
        fr, er = nn["sp_cross_unint"][:, i] / nbh, tt["sp_cross_exptau"][:, i] / nbh
        sef, see = float(O.batch_se(fr)), float(O.batch_se(er))
        comb = math.sqrt(sef * sef + see * see)
        diff = float(fr.mean() - er.mean())
        agree = bool(abs(diff) <= k * comb) if math.isfinite(comb) else False
        with np.errstate(invalid="ignore", divide="ignore"):
            ratio = np.where(tt["sp_cross_total"][:, i] > 0,
                             tt["sp_cross_exptau"][:, i] / tt["sp_cross_total"][:, i], np.nan)
        surv = float(np.nanmean(ratio)) if np.isfinite(ratio).any() else float("nan")
        se_r = float(O.batch_se(ratio))
        rk = 1.0 - surv
        fl_on = float(nn["sp_cross_total"][:, i].sum())
        fl_off = float(tt["sp_cross_total"][:, i].sum())
        b_on, b_off = float(nuc["flu_fz1_mean"][i]), float(tau["flu_fz1_mean"][i])
        s_on, s_off = float(nuc["flu_fz1_std"][i]), float(tau["flu_fz1_std"][i])
        b_ratio = b_on / b_off if b_off > 0 else None
        b_se = (math.sqrt((s_on / b_off) ** 2 + (b_on * s_off / b_off**2) ** 2)
                if b_ratio is not None else None)  # fmt: skip
        planes.append({
            "fraction": float(f), "plane": i, "depth_mm": i * pitch,
            "A_F_on_unint": float(fr.mean()), "A_E_off_exptau": float(er.mean()),
            "A_SE_F": sef, "A_SE_E": see, "A_diff": diff, "A_agree": agree,
            "B_fz1_on": b_on, "B_fz1_off": b_off, "B_fz1_ratio_on_over_off": b_ratio,
            "B_fz1_ratio_se": b_se,
            "b_fragment_proton_crossings": fl_on / fl_off if fl_off > 0 else None,
            "r_k": rk, "r_k_se": se_r,
            "r_k_resolved": bool(math.isfinite(se_r) and se_r > 0 and rk > 3.0 * se_r),
        })  # fmt: skip
    z = O.centres(len(tau["idd_batch_energy_mev"][0]), 1.0)
    sel = (z >= r80) & (z < r80 + 100.0)
    on = np.asarray(nuc["idd_batch_energy_mev"], dtype=np.float64)[:, sel].sum(axis=1)
    off = np.asarray(tau["idd_batch_energy_mev"], dtype=np.float64)[:, sel].sum(axis=1)
    mo, mf = float(on.mean()), float(off.mean())
    c_ratio = mo / mf if mf > 0 else None
    c_se = None
    if c_ratio is not None and nb > 1:
        c_se = float(math.sqrt((float(O.batch_se(on)) / mf) ** 2
                               + (mo * float(O.batch_se(off)) / mf ** 2) ** 2))  # fmt: skip
    agree_all = all(p["A_agree"] for p in planes)
    n_res = sum(1 for p in planes if p["r_k_resolved"])
    if not agree_all:
        outcome_s, why = "NOT_EVALUABLE", "D5 INVALID: observable (A) disagrees at >= 1 plane"
    elif n_res >= 2:
        outcome_s, why = "FIRED", f"r_k resolved (> 3 SE) at {n_res} planes, (A) agrees everywhere"
    else:
        outcome_s, why = "NOT_FIRED", f"r_k resolved at {n_res} < 2 planes, (A) agrees everywhere"
    return {"outcome": outcome_s, "reason": why, "invalid": not agree_all, "k": k,
            "n_planes_resolved": n_res, "r80_tau_mm": r80, "planes": planes,
            "C_distal_dose_ratio_on_over_off": c_ratio, "C_se": c_se,
            "C_window_mm": [r80, r80 + 100.0],
            "wall_s": {a: float(jobs[a]["wall_s"]) for a in jobs},
            "hist_per_s": {a: float(jobs[a]["hist_per_s"]) for a in jobs},
            "sr1_information": {a: jobs[a].get("sr1") for a in jobs}}  # fmt: skip


def _d5_job_checks(jobs: Sequence[Mapping[str, Any]]) -> dict[tuple[str, str], Mapping[str, Any]]:
    by: dict[tuple[str, str], Mapping[str, Any]] = {}
    for j in jobs:
        if j.get("schema") != D5_SCHEMA_JOB:
            raise SystemExit("refused: an input is not a d5b job record")
        key = (str(j["case"]), str(j["arm"]))
        if key not in D5B_ORDER or key in by:
            raise SystemExit(f"refused: unknown or duplicate D5b job {key}")
        if j["seed"] != d5b_seed(key[0]) or j["control"] != D5B_ARMS[key[1]] \
                or j["n"] != D5B_N or j["n_batches"] != D5B_BATCHES \
                or list(j["argv"][:7]) != expected_argv_d5b(key[0], key[1], "")[:7]:  # fmt: skip
            raise SystemExit(f"refused: D5b job {key} differs from the frozen seed / control / "
                             "N / B / argv")  # fmt: skip
        if j["table_id"] != TABLE_ID or not j.get("valid", False):
            raise SystemExit(f"refused: D5b job {key} table id or validity differs")
        by[key] = j
    for field in ("code_sha", "src_ionmc_tree"):
        if len({j[field] for j in by.values()}) > 1:
            raise SystemExit(f"refused: the D5b jobs differ in {field}")
    return by


def _d5_attempt_checks(attempts: Sequence[Mapping[str, Any]]
                       ) -> dict[tuple[str, str], Mapping[str, Any]]:  # fmt: skip
    """The attempt manifest: every host attempt in execution order.  Refused unless it is a prefix
    of ``D5B_ORDER`` (one attempt per (case, arm), canonical order), each with a non-empty unique
    ``host_run_id``, an outcome completed / timed_out and a finite non-negative ``wall_s``."""
    if not isinstance(attempts, (list, tuple)):
        raise SystemExit("refused: the D5b attempts manifest is not a list")
    keys = [(str(t.get("case")), str(t.get("arm"))) for t in attempts]
    if keys != D5B_ORDER[:len(keys)]:
        raise SystemExit("refused: the D5b attempts are not a prefix of the frozen order "
                         "(one attempt per case / arm, He tau, He nuclear, C tau, ...)")  # fmt: skip
    ids = [t.get("host_run_id") for t in attempts]
    if any(not isinstance(i, str) or not i for i in ids) or len(set(ids)) != len(ids):
        raise SystemExit("refused: an attempt lacks a host_run_id or host_run_ids are duplicated")
    for t in attempts:
        w = t.get("wall_s")
        if t.get("outcome") not in ("completed", "timed_out") or isinstance(w, bool) \
                or not isinstance(w, (int, float)) or not math.isfinite(float(w)) or w < 0:  # fmt: skip
            raise SystemExit(f"refused: attempt {t.get('case')}/{t.get('arm')} has a bad outcome "
                             "or wall_s")  # fmt: skip
    return dict(zip(keys, attempts, strict=True))


def d5_stop_plan(attempts: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    """The canonical reconstruction of the D5b stop logic from the attempt records alone (also
    applied by ``triggers``).  Host time is accounted over the attempts in the frozen order (a
    timed-out attempt is charged its ``wall_s``); once the cumulative time exceeds
    ``D5B_BUDGET_S`` no further attempt is permitted.  A missing job is a legitimate stop only
    after that cutoff or as a timed-out attempt; anything else is refused (SystemExit).
    Returns ``cumulative_wall_s``, ``budget_cutoff_index``, ``timed_out``, ``cases_present`` (any
    attempt: the host drew the seed), ``cases_missing``, ``per_arm`` ({(case, arm): completed /
    timed_out / budget}) and ``per_ion_not_evaluable`` ({ion: reason}) for ions without both
    arms completed."""
    att = _d5_attempt_checks(attempts)
    cum = 0.0
    cutoff: int | None = None
    per_arm: dict[tuple[str, str], str] = {}
    for i, key in enumerate(D5B_ORDER):
        hit = cum > D5B_BUDGET_S
        if hit and cutoff is None:
            cutoff = i
        t = att.get(key)
        if t is None:
            if not hit:
                raise SystemExit(f"refused: D5b job {key} missing without a timed-out attempt or "
                                 "budget stop: not a legitimate stop")  # fmt: skip
            per_arm[key] = "budget"
            continue
        if hit:
            raise SystemExit(f"refused: D5b attempt {key} is a job after the budget cutoff")
        per_arm[key] = "completed" if t["outcome"] == "completed" else "timed_out"
        cum += float(t["wall_s"])
    if cum > D5B_BUDGET_S and cutoff is None:
        cutoff = len(D5B_ORDER)
    nev: dict[str, str] = {}
    for case in ("he", "c", "o"):
        why = []
        for a in ("tau", "nuclear"):
            if per_arm[(case, a)] == "completed":
                continue
            t = att.get((case, a))
            why.append(f"timed out: host_run_id {t['host_run_id']} ({a})" if t is not None
                       else f"budget exceeded: no further D5b jobs ({a} not run)")
        if why:
            why.sort(key=lambda w: not w.startswith("timed out"))
            nev[D5B_ROWS[case][1]] = "; ".join(why)
    return {"cumulative_wall_s": cum, "budget_cutoff_index": cutoff,
            "timed_out": [[c, a, t["host_run_id"]] for (c, a), t in att.items()
                          if t["outcome"] == "timed_out"],
            "cases_present": sorted({c for c, _a in att}),
            "cases_missing": sorted(set(D5B_ROWS) - {c for c, _a in att}),
            "per_arm": per_arm, "per_ion_not_evaluable": nev}  # fmt: skip


def run_d5(jobs: Sequence[Mapping[str, Any]], attempts: Sequence[Mapping[str, Any]],
           log_dirs: Sequence[str] = ()) -> dict[str, Any]:  # fmt: skip
    """The ``d5`` section: per ion (He, C, O) the H5 outcome, from the completed jobs and the
    attempt records (``d5_stop_plan``)."""
    by = _d5_job_checks(jobs)
    att = _d5_attempt_checks(attempts)
    done = {k for k, t in att.items() if t["outcome"] == "completed"}
    if done != set(by):
        raise SystemExit("refused: the present job inputs and the completed attempts differ")
    plan = d5_stop_plan(attempts)
    for key, j in by.items():
        if float(j["wall_s"]) > float(att[key]["wall_s"]) + 1.0:
            raise SystemExit(f"refused: D5b job {key} wall_s exceeds its attempt's host time")
    cum, cutoff = plan["cumulative_wall_s"], plan["budget_cutoff_index"]
    budget_hit = cum > D5B_BUDGET_S
    per: dict[str, Any] = {}
    for case in ("he", "c", "o"):
        name = D5B_ROWS[case][1]
        have = {a: by[(case, a)] for a in ("tau", "nuclear") if (case, a) in by}
        if name in plan["per_ion_not_evaluable"]:
            per[name] = {"outcome": "NOT_EVALUABLE", "invalid": False,
                         "reason": plan["per_ion_not_evaluable"][name]}  # fmt: skip
            continue
        per[name] = d5_case(have)
    invalid = [n for n, v in per.items() if v.get("invalid")]
    if invalid:  # A-11 (4)/(6): (A) fails anywhere -> D5 INVALID, H5 NOT_EVALUABLE for every ion
        for n, v in per.items():
            v["outcome"] = "NOT_EVALUABLE"
            v["reason"] = INVALID_REASON
    first = next(iter(by.values()), None)
    return {
        "section": "d5", "outcomes": {"H5": {n: {"outcome": v["outcome"], "reason": v.get("reason")}
                            for n, v in per.items()}},
        "per_ion": per, "cumulative_wall_s": cum, "budget_s": D5B_BUDGET_S,
        "attempts": [dict(t) for t in attempts], "budget_cutoff_index": cutoff,
        "timed_out": plan["timed_out"],
        "budget_exceeded": budget_hit, "invalid_ions": invalid,
        "host_jobs": [{"case": c, "arm": a, "argv": by[(c, a)]["argv"],
                       "wall_s": by[(c, a)]["wall_s"],
                       "host_run_id": att[(c, a)]["host_run_id"],
                       "log_dir": list(log_dirs)[D5B_ORDER.index((c, a))]
                       if D5B_ORDER.index((c, a)) < len(list(log_dirs)) else None}
                      for c, a in (k for k in D5B_ORDER if k in by)],
        "code_sha_jobs": first["code_sha"] if first else None,
        "src_ionmc_tree_jobs": first["src_ionmc_tree"] if first else None,
        "seeds": sorted({d5b_seed(c) for c in D5B_ROWS}),
        "complete": all(k in by for k in D5B_ORDER),
        "cases_present": plan["cases_present"], "cases_missing": plan["cases_missing"],
        "status": "INVALID" if invalid else "OK",
        **({"invalid_reason": "observable (A) disagrees at >= 1 plane of: " + ", ".join(invalid)}
           if invalid else {}),
        "information_rows": "sr1 (kappa_z1, M_estimate) of each job next to the 0041 tau "
                            "(clarification 3 (9)); H5 uses the 0041 tau",
    }  # fmt: skip


def cmd_d5b_collect(run_ids: Sequence[str], out: Path, log_dirs: Sequence[str],
                    witness_run_id: str) -> int:  # fmt: skip
    """The collection, run as a HOST job: the host runner's signed pre-launch archive inventory
    mounted in the job is the authoritative collection-time snapshot.  The consumed ledger copy
    is written beside ``out`` first (the job cannot write the record directory), then d5.json."""
    require_clean_tree()
    inv_doc, inv_raw = d5b_read_mounted_inventory()
    ledger_dir = canonical_b2_dir()  # the committed ledger (read-only in the job)
    d5b_seeds = [seed(5, 10 * c) for c in D5B_CASES]
    ledger = ledger_require(ledger_dir, d5b_seeds)
    attempts, jobs = _d5b_derive(run_ids)
    sha = str(attempts[0]["sha"])
    witness = d5b_check_witness(witness_run_id, attempts, sha)
    _attest, hrr, _r2 = D._host_modules()
    try:
        entries = hrr.inventory_entries({"archive_inventory": inv_doc})
    except Exception as exc:  # noqa: BLE001  (ArchiveInventoryError)
        raise SystemExit(f"refused: the mounted archive inventory is malformed: {exc}") from exc
    ident = code_identity()
    d5b_check_collect_sha(sha, ident["code_sha"])
    void_list = d5b_collect_voids(entries, witness_run_id, {sha, ident["code_sha"]})
    voids = [v["host_run_id"] for v in void_list]
    d5b_check_snapshot(entries, attempts, witness, exact=True, voids=voids)
    collection = d5b_collection_snapshot(inv_doc, inv_raw, voids)
    body = run_d5(jobs, attempts, log_dirs)
    tree = src_tree_of(sha)
    if body["src_ionmc_tree_jobs"] and body["src_ionmc_tree_jobs"] != tree:
        raise SystemExit("refused: a job's src_ionmc_tree differs from the campaign commit's")
    consume_seeds = [d5b_seed(c) for c in body["cases_present"]]  # any job ran: seed used
    ledger_refuse_consumed(ledger, consume_seeds)  # a second collect never rebinds a run_id
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_id = f"d5-{ident['code_sha'][:8]}-{stamp}"
    if consume_seeds:  # the consumed ledger copy FIRST, the record after
        ledger_consume(out.parent, ledger, consume_seeds, run_id)
    else:
        write_json(out.parent / LEDGER_NAME, ledger)
    rec = common("d5b-collect", TABLE_ID, [], body["seeds"])
    rec |= {"run_id": run_id, "ledger_consumed": consume_seeds,
            "ledger_complete": len(consume_seeds) == len(D5B_ROWS),
            "cases_present": body["cases_present"], "cases_missing": body["cases_missing"],
            "collect_code_sha": rec["code_sha"], "void_collections": void_list,
            "published_input_root": D5B_INPUT_SNAPSHOT_REL, "d5_rule_text_sha256": d5_rule_text_sha256(),
            "input_sha256": {f"d5b-{t['case']}-{t['arm']}.json": t["input_sha256"]
                             for t in attempts if t["input_sha256"]}}  # fmt: skip
    rec["code_sha"], rec["src_ionmc_tree"] = sha, tree  # the common signed attempt SHA
    rec["witness"], rec["collection"] = witness, collection
    write_json(out, rec | body)
    if body["status"] != "OK":
        print(f"D5 INVALID: {body['invalid_reason']} (H5 NOT_EVALUABLE; an implementation "
              "finding)", file=sys.stderr)  # fmt: skip
        return 3
    return 0


def cmd_d5b_seal(collect_run_id: str, out: Path) -> int:
    """Sandbox: verify the signed collection run and copy its published d5.json and consumed
    ledger into the record directory ``out``, bound by ``d5-collect-run.json``."""
    trust = D.pinned_trust()
    _attest, hrr, _r2 = D._host_modules()
    gen = d5b_generated_dir() / collect_run_id / "v3009" / "evidence"
    pd5, pled = gen / "d5.json", gen / "seed-ledger.json"
    if not pd5.is_file() or not pled.is_file():
        raise SystemExit(f"refused: the published d5.json / ledger of {collect_run_id} are missing")
    d5_raw, led_raw = pd5.read_bytes(), pled.read_bytes()
    d5 = json.loads(d5_raw)
    f = d5b_host_records_dir() / f"{collect_run_id}.json"
    if not f.is_file():
        raise SystemExit(f"refused: no host-run record for {collect_run_id}")
    raw = f.read_bytes()
    rec = json.loads(raw)
    pdigest, pfiles = _d5b_published(collect_run_id)
    if pdigest is None:
        raise SystemExit(f"refused: the published outputs of {collect_run_id} are unreadable")
    status, why = hrr.verify_run_record(rec, "V3-009", rec.get("sha"), collect_run_id, trust,
                                        expected_output_manifest_sha256=pdigest)  # fmt: skip
    if status != "verified":
        raise SystemExit(f"refused: collection record {collect_run_id} is {status}: {why}")
    atts, w = d5.get("attempts"), d5.get("witness")
    if not isinstance(atts, list) or not atts or not isinstance(w, Mapping):
        raise SystemExit("refused: the published d5.json lacks attempts / witness")
    _rec2, _raw2 = _collect_record_checks(d5, atts, w, collect_run_id)  # argv, success, block
    if atts[0].get("sha") != d5.get("code_sha"):
        raise SystemExit("refused: d5.json code_sha differs from the attempt SHA")
    if rec.get("sha") != d5.get("collect_code_sha"):
        raise SystemExit("refused: the collection run SHA differs from d5.json collect_code_sha")
    d5b_check_voids(d5, str(w.get("host_run_id")), collect_run_id)
    if pfiles.get(D5_COLLECT_EVIDENCE_REL) != sha256_bytes(d5_raw) or pfiles.get(
            D5_LEDGER_EVIDENCE_REL) != sha256_bytes(led_raw):  # fmt: skip
        raise SystemExit("refused: the published d5.json / ledger differ from the signed manifest")
    if manifest_digest({D5_COLLECT_EVIDENCE_REL: sha256_bytes(d5_raw),
                        D5_LEDGER_EVIDENCE_REL: sha256_bytes(led_raw)}) != rec.get(
            "output_manifest_sha256"):  # fmt: skip
        raise SystemExit("refused: the published outputs are not exactly d5.json and the ledger")
    committed = json.loads((out / LEDGER_NAME).read_text(encoding="utf-8"))
    seeds = [d5b_seed(c) for c in d5["cases_present"]]
    ledger_refuse_consumed(committed, seeds)
    expect = json.loads(json.dumps(committed))
    for e in expect["entries"]:
        if int(e["seed"]) in seeds:
            e["status"], e["run_id"] = "consumed", d5.get("run_id")
    if jcanon(expect) != jcanon(json.loads(led_raw)):
        raise SystemExit("refused: the published ledger is not the committed ledger with exactly "
                         "the D5b entries of the present cases consumed")  # fmt: skip
    if (out / "d5.json").exists():
        raise SystemExit("refused: d5.json already exists in the record directory")
    out.mkdir(parents=True, exist_ok=True)
    (out / LEDGER_NAME).write_bytes(led_raw)  # ledger first
    (out / "d5.json").write_bytes(d5_raw)
    write_json(out / D5_COLLECT_RUN_NAME, {
        "collect_run_id": collect_run_id, "record_sha256": sha256_bytes(raw),
        "published_manifest_sha256": pdigest, "d5_sha256": sha256_bytes(d5_raw),
        "ledger_sha256": sha256_bytes(led_raw),
        "inventory_sha256": rec["archive_inventory"]["file_sha256"],
        "collect_sha": rec["sha"], "input_manifest_sha256": rec.get("input_manifest_sha256")})  # fmt: skip
    return 0


def chain_path(chain: Mapping[str, Any], from_sha: str, from_tree: str, to_tree: str
               ) -> list[dict[str, str]] | None:  # fmt: skip
    """The A-7 chain links leading from the records' SHA (prefix match, or a link whose
    ``from_src_ionmc_tree`` equals ``from_tree``) to a link with ``to_src_ionmc_tree == to_tree``
    (breadth-first over ``to_sha`` -> ``from_sha`` prefix matches); None if unreachable."""
    links = list(chain.get("chain", []))

    def same(a: str, b: str) -> bool:
        return bool(a) and bool(b) and (a.startswith(b) or b.startswith(a))

    queue: list[list[int]] = [[i] for i, lk in enumerate(links)
                              if same(str(lk.get("from_sha", "")), from_sha)
                              or (from_tree and lk.get("from_src_ionmc_tree") == from_tree)]  # fmt: skip
    seen: set[int] = set()
    while queue:
        path = queue.pop(0)
        last = links[path[-1]]
        if last.get("to_src_ionmc_tree") == to_tree:
            return [{"from_sha": str(links[i]["from_sha"]), "to_sha": str(links[i]["to_sha"])}
                    for i in path]  # fmt: skip
        if path[-1] in seen:
            continue
        seen.add(path[-1])
        queue += [[*path, j] for j, lk in enumerate(links) if j not in path
                  and same(str(lk.get("from_sha", "")), str(last["to_sha"]))]  # fmt: skip
    return None


# --- records and CLI ---------------------------------------------------------------------------
def common(cmd: str, table_id: str, acqs: Sequence[Mapping[str, Any]], seeds: Sequence[int],
           plan_path: Path | None = None) -> dict[str, Any]:  # fmt: skip
    return {"schema": SCHEMA, "subcommand": cmd, **code_identity(),
            "scripts_tree_sha256": scripts_tree_sha256(), "table_id": table_id,
            "data_acquisitions": list(acqs), "seed_family": SEED_FAMILY, "seeds": list(seeds),
            "rule_text_sha256": rule_text_sha256(plan_path), "not_a_clinical_claim": True}  # fmt: skip


def _docs(sids: Sequence[str], data_dir: Path) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    docs, acqs = {}, []
    for s in sids:
        d, a = load_transcription(s, data_dir)
        docs[s] = d
        acqs.append(a)
    return docs, acqs


def _ame() -> Any:
    from ionmc.data import cache
    from ionmc.data.ame import load_ame2020

    return dict(load_ame2020(cache.verify("ame2020-mass", cache.resolve_cache_dir(None))
                             .read_text(encoding="ascii")))  # fmt: skip


def _event_setup(table: Any) -> tuple[Any, Any]:
    """Target nuclides and kinematics of the loaded table (hook for synthetic tests)."""
    from ionmc.config import _ion_targets
    from ionmc.nuclear.ion_events import IonKinematics

    return _ion_targets(table), IonKinematics.from_sidecar(table.info)


def _sampler() -> Callable[..., list[Any]]:
    return sample_events


def cmd_run(cmd: str, out: Path, data_dir: Path, table_id: str = TABLE_ID,
            repro: Path | None = None, consume_failed_d5a: bool = False) -> int:  # fmt: skip
    if cmd == "seeds":
        return cmd_seeds(out, consume_failed_d5a)
    if cmd == "a12":
        return cmd_a12(out, data_dir)
    if cmd == "a12-replication":
        return cmd_a12_replication(out, data_dir)
    require_clean_tree()
    if cmd == "d3a":
        if repro is None:
            raise SystemExit("refused: d3a needs --qual6-reproduction")
        write_json(out / "d3a.json", common(cmd, table_id, [], []) | run_d3a(repro)
                   | {"status": "OK"})  # fmt: skip
        return 0
    run_seeds = {"d1": [seed(1, j) for j in range(N_D1_NODES)],
                 "d2": [seed(2, j) for j in range(N_D2_NODES)]}.get(cmd, [])  # fmt: skip
    ledger: dict[str, Any] | None = None
    if run_seeds:
        collision_guard(run_seeds)
        ledger = ledger_require(out, run_seeds)
    if cmd == "triggers":
        recs = {}
        for name in ("d1", "d2", "d3", "d3a", "d4", "d5"):
            p = out / f"{name}.json"
            if p.is_file():
                recs[name] = json.loads(p.read_text(encoding="utf-8"))
        p = out / D5A_RECORD[2]  # the D5a evidence record is attempt 2 (amendment D5a-1)
        d5a_sha: str | None = None
        if p.is_file():
            raw2 = p.read_bytes()
            why = d5a_attempt2_problem(raw2)
            if why is not None:
                raise SystemExit(f"refused: {why}")
            d5a_sha = sha256_bytes(raw2)
            recs["d5a"] = json.loads(raw2)
        p = out / D5A_RECORD[1]  # the attempt-1 FAIL record must be the pinned one when present
        if p.is_file():
            why = d5a_attempt1_problem(p.read_bytes())
            if why is not None:
                raise SystemExit(f"refused: {why}")
            recs["d5a_fail"] = json.loads(p.read_text(encoding="utf-8"))
        chain_p = ROOT / CHAIN_REL
        chain = json.loads(chain_p.read_text(encoding="utf-8")) if chain_p.is_file() else None
        body = run_triggers(recs, chain, out=out, d5a_sha256=d5a_sha)  # plan = the committed plan of this tree
        acqs = [a for r in recs.values() for a in r.get("data_acquisitions", [])]
        uniq = {json.dumps(a, sort_keys=True): a for a in acqs}
        write_json(out / "triggers.json", common(cmd, table_id, list(uniq.values()), []) | body)
        return 0
    table = load_table(table_id)
    sids = {"d1": ("S1", "S2", "S4"), "d2": ("S1", "S2"), "d3b": ("S3", "S4"), "d3c": (),
            "d3": ("S3", "S4"), "d4": ("S3", "S4")}[cmd]  # fmt: skip
    docs, acqs = _docs(sids, data_dir)
    status = "OK"
    try:
        if cmd in ("d1", "d2"):
            tg, kin = _event_setup(table)
            smp = _sampler()
            if cmd == "d1":
                body = run_d1(table, docs, targets=tg, kin=kin, ame=_ame(), n_events=N_EVENTS,
                              sampler=smp)  # fmt: skip
            else:
                body = run_d2(table, docs, targets=tg, kin=kin, n_events=N_EVENTS, sampler=smp)
            name = cmd
        elif cmd == "d4":
            chl = builder_channel_list(_ame(), table.arrays["grid_e_per_u"])
            body, name = run_d4(table, docs, chl), "d4"
        else:
            name = "d3"
            prev_p = out / "d3.json"
            body = {}
            if prev_p.is_file() and cmd != "d3":
                prev = json.loads(prev_p.read_text(encoding="utf-8"))
                same = all(prev.get(k) == v for k, v in code_identity().items())
                body = {k: prev[k] for k in ("d3b", "d3c", "outcomes") if same and k in prev}
            if cmd in ("d3", "d3c"):
                body["d3c"] = run_d3c(table, ame_node_fn())
            if cmd in ("d3", "d3b"):
                b = run_d3b(table, docs)
                body["d3b"] = b
                body["outcomes"] = b["outcomes"]
            body["hypothesis"] = "H3"
            body["d3a"] = "separate record d3a.json (A-11 clarification 2 (2))"
    except DefectStop as exc:
        status, name = "DEFECT_STOP", ("d3" if cmd.startswith("d3") else cmd)
        body = {"defect_stop": str(exc)}
    seeds = list(body.get("seeds", []))
    rec = common(cmd, table_id, acqs, seeds) | body | {"status": status}
    write_json(out / f"{name}.json", rec)
    if status != "OK":
        print(f"DEFECT STOP: {body['defect_stop']}", file=sys.stderr)
        return 3
    if ledger is not None:
        if sorted(seeds) != sorted(run_seeds):
            raise SystemExit(f"refused: {cmd} drew seeds {seeds} != ledger {run_seeds}")
        ledger_consume(out, ledger, run_seeds, f"{name}.json")
    if cmd == "d1" and not body.get("mc_check_pass", True):
        print("D1(d) MC check failed (implementation check); recorded", file=sys.stderr)
        return 3
    return 0


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="v3009_b2.py", description="V3-009 B2 diagnostics D1-D4")
    sub = ap.add_subparsers(dest="cmd", required=True)
    for c in ("seeds", "d1", "d2", "d3", "d3b", "d3c", "d4", "d3a", "a12", "a12-replication", "triggers",
              "d5a", "d5b-run", "d5b-collect"):
        p = sub.add_parser(c)
        if c in ("d5a", "d5b-run", "d5b-collect"):
            p.add_argument("--out", type=Path, required=True)
        else:
            p.add_argument("--out", type=Path, default=ROOT / B2_REL)
        p.add_argument("--data-dir", type=Path, default=ROOT / DATA_REL)
        if c == "d3a":
            p.add_argument("--qual6-reproduction", type=Path, required=True)
        if c == "seeds":
            p.add_argument("--consume-failed-d5a", action="store_true",
                           help="bind the attempt-1 D5a seeds to the pinned FAIL record's run_id")
        if c == "d5a":
            p.add_argument("--attempt", type=int, default=None,
                           help="2 (attempt 1 is the recorded FAIL); required for a full run")
            p.add_argument("--n", type=int, default=D5A_N)
            p.add_argument("--energies", default=",".join(str(int(e)) for e in D5A_ENERGIES))
            p.add_argument("--k", type=float, default=D5A_K)
            p.add_argument("--ledger-dir", type=Path, default=ROOT / B2_REL)
        if c == "d5b-run":
            p.add_argument("--case", choices=sorted(D5B_ROWS), required=True)
            p.add_argument("--arm", choices=sorted(D5B_ARMS), required=True)
            p.add_argument("--n", type=int, default=D5B_N, help=argparse.SUPPRESS)
        if c == "d5b-collect":
            p.add_argument("--host-run-ids", required=True,
                           help="host run ids in execution order, comma separated")
            p.add_argument("--log-dirs", default="")
            p.add_argument("--witness-run-id", required=True)
    sub.add_parser("d5b-witness")  # no --out: the completeness witness host run
    sp = sub.add_parser("d5b-seal")  # sandbox: bind the collection run's outputs into the b2 dir
    sp.add_argument("--collect-run-id", required=True)
    sp.add_argument("--out", type=Path, default=ROOT / B2_REL)
    return ap


def main(argv: list[str]) -> int:
    src = str(ROOT / "src")
    if src in sys.path:
        sys.path.remove(src)
    sys.path.insert(0, src)
    a = build_parser().parse_args(argv)
    if a.cmd == "d5b-seal":
        return cmd_d5b_seal(a.collect_run_id, a.out)
    if a.cmd == "d5b-witness":
        print("d5b-witness")
        return 0
    if a.cmd == "d5a":
        es = tuple(float(x) for x in a.energies.split(","))
        if any(e not in D5A_ENERGIES for e in es):
            raise SystemExit("refused: D5a energies must be a subset of 100,200,300")
        return cmd_d5a(a.out, a.ledger_dir, a.n, es, a.k, a.attempt)
    if a.cmd == "d5b-run":
        return cmd_d5b_run(a.case, a.arm, a.out, a.n)
    if a.cmd == "d5b-collect":
        return cmd_d5b_collect([x for x in a.host_run_ids.split(",") if x], a.out,
                               [x for x in a.log_dirs.split(",") if x], a.witness_run_id)  # fmt: skip
    return cmd_run(a.cmd, a.out, a.data_dir, repro=getattr(a, "qual6_reproduction", None),
                   consume_failed_d5a=bool(getattr(a, "consume_failed_d5a", False)))


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
