"""V3-009 campaign 3 (plan amendment A-13, clarification 2): ``seeds`` and ``predicates``.

- ``seeds``: reserves ONCE the campaign-3 seeds in ``c3/seed-ledger-c3.json``: frag9 rows 35-44
  (``seed = 20900000 + 100 r + k``, ``k = 10 (i - 1) + shard``, shards 0-based), the rehearsal base
  20906000 with its 56 derived seeds, and the TOPAS seeds ``20907000 + 100 part + case`` (cases
  22-27, parts 0-3), under the SEED-1 collision guard extended to every committed ledger and to the
  campaign-1/2 TOPAS seeds rebuilt from the frozen bundle names.
- ``predicates``: the table-only a-priori predicate of A-13 item (6) in ``c3/predicates.json``: for
  every component the unperturbed CSDA primary path (nominal E0, stated R80 proxy), the exact
  first-collision expectation of the baseline table B and of the K candidate table, the relative
  difference Delta, the predicted sign, the single-arm statistics (clarification 2 (c)) and the
  DISCRIMINATING label.  No transport, no sampling, no seed.

Both subcommands refuse a tree that is dirty outside ``C3_RECORD_NAMES`` (exit 2) and an existing
output (written once, never overwritten).  The helpers of ``v3009_b2.py`` are imported READ-ONLY
by path; ``v3009_driver.py``, ``v3009_b1.py``, ``v3009_b2.py`` and ``v3009_grade.py`` are not edited.
Not a clinical claim.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import os
import re
import subprocess
import sys
from collections.abc import Callable, Iterable, Mapping, Sequence
from pathlib import Path
from typing import Any

if __name__ == "__main__":  # the data cache lives under the worktree, as for the b2 script
    _root = Path(__file__).resolve().parents[3]
    os.environ["IONMC_CACHE_DIR"] = str(_root / ".ionmc-cache" / "ionmc-data")
    os.environ["IONMC_REQUIRE_DATA"] = "1"

import numpy as np  # noqa: E402

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SELF_REL = "validation/scripts/nuclear/v3009_c3.py"
PLAN_REL = "validation/plans/v3-009-acceptance.md"
C3_REL = "validation/results/nuclear/v3-009/c3"
C3_RECORD_NAMES = ("seed-ledger-c3.json", "predicates.json")
LEDGER_NAME, PRED_NAME = C3_RECORD_NAMES
FOOTER = "Not a clinical claim."


def _load_by_path(name: str, path: Path) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


B = _load_by_path("v3009_b2", HERE / "v3009_b2.py")  # READ-ONLY helpers (OPEN-1: imported)
D = B.D  # the driver, imported read-only by b2
GRADE = _load_by_path("v3009_grade", HERE / "v3009_grade.py")  # tolerances and the ATT formula

# --- frozen A-13 literals ---------------------------------------------------------------------
SCHEMA_LEDGER = 1
FAMILY = "frag9"
BASE = 20900000
SCHEMA_PRED = "ionmc-v3009-c3-predicates-1"
RULE_HEADER = "**[2026-12-20, A-13: campaign 3."
RULE_END = "(c) Statistical resolution of the two-arm comparison"
DEFAULT_TABLE_ID = "d882c587a07ef61e31aa60e1f979604066df15ab12256c363c3203a6b556d095"
CANDIDATE_TABLE_ID = "d89fb4213fd1bfdb78f5b6d662fa7b2a5877002ce60c2b75fca3202d95587f8a"
STOPPING_ID = "bethe-ionmc-v3"
M_U_MEV = 931.494
PROJ: dict[str, tuple[int, int]] = {"He": (2, 4), "C": (6, 12), "O": (8, 16)}
SPECIES = {"He": "alpha", "C": "carbon12", "O": "oxygen16"}
CASES_DEPTH: dict[int, tuple[str, float, int]] = {22: ("He", 200.0, 1), 23: ("C", 350.0, 2),
                                                  24: ("O", 350.0, 3)}  # fmt: skip
CASES_THIN: dict[int, tuple[str, float, int]] = {25: ("He", 200.0, 1), 26: ("C", 350.0, 2),
                                                 27: ("O", 350.0, 3)}  # fmt: skip
K_ARM_CASES = (23, 24, 26, 27)
ROWS = {35: "depth-B", 36: "depth-K", 37: "thin-B", 38: "thin-K", 39: "att-ctl",
        40: "buildz-ctl", 41: "dist-ctl", 42: "lat-ctl", 43: "tdfulln-ctl", 44: "thin-ctl"}  # fmt: skip
RESERVED_ROWS = (45, 46, 47, 48, 49)
TOPAS_BASE = 20907000
TOPAS_PARTS = (0, 1, 2, 3)
TOPAS_CASES = (22, 23, 24, 25, 26, 27)
N_TOPAS_PART = 5000
TOPAS_RANGE = (20907000, 20909999)
REHEARSAL3_BASE = 20906000
REHEARSAL_WINDOW = (20905000, 20906999)
B2DIAG_RANGE = (30092000, 30092599)
THIN_SLAB_MM = 20.0
X_STAR_FRAC = 0.9
PLANES = (0.25, 0.5, 0.75, 0.95)
N_FROZEN = {"depth": 20000, "thin": 20000}
T_MID = {200.0: 48.73, 350.0: 83.74}
N_GRID = {"depth": 20000, "thin": 4000}  # trapezoid intervals per component integral
CONV_TOL = 1e-6
SQRT2 = math.sqrt(2.0)
MB_MM2 = 1e-25  # 1 mb = 1e-27 cm2 = 1e-25 mm2
WATER_ELEMENTS = ("H", "O")
ATT_CONTROLS = ("sigma_r_x1p10", "partial_zpm1_x1p5", "fragments_local", "zero_widths", "nuclear-off")
# (frag9 ledger, cap-probe, b1, b2diag, perfcal1): relative to ROOT; read at call time
LEDGER_SOURCES = (
    "validation/results/nuclear/v3-009/seed-ledger.json",
    "validation/results/nuclear/v3-009/cap-probe-ledger.json",
    "validation/results/nuclear/v3-009/b1/seed-ledger-b1.json",
    "validation/results/nuclear/v3-009/b2/seed-ledger.json",
    "benchmarks/results/perf-calibration-1/seed-ledger.json",
)
TOPAS_MANIFESTS = (
    ("validation/results/nuclear/v3-009/topas-frozen-bundles.json", "v3009"),
    ("validation/results/nuclear/v3-009/topas-frozen-bundles-c2.json", "v3009c2"),
)
QUOTED_TOL: dict[str, dict[str, float]] = {  # A-13 item (6), verbatim
    "calibrated": {"buildz_light": 0.25, "buildz_heavy": 0.40, "dist_rel": 0.20, "thin": 0.35},
    "uncalibrated": {"buildz_light": 0.40, "buildz_heavy": 0.50, "dist_rel": 0.30, "thin": 0.50},
}
QUOTED_ATT = 0.06
QUOTED_TOL_SET = {"He": "calibrated", "C": "calibrated", "O": "uncalibrated"}
LABEL_DISC = "DISCRIMINATING"
LABEL_BELOW = "non-discriminating (below threshold)"
LABEL_HE = "non-discriminating for K (He: M_K = M_B, item (2))"
LABEL_O = "cannot support K (O: first collision bitwise; second-generation 12C not predicted)"
LABEL_NOPRED = "non-discriminating for K (no a-priori predictor)"
DOMAIN_DISCLOSURE = (
    "K2 evidenced at 113-241 MeV/u only; the C 350 MeV/u entrance path is a K extrapolation "
    "(A-13 (6))"
)


def refuse(msg: str) -> SystemExit:
    print(f"refused: {msg}", file=sys.stderr)
    return SystemExit(2)


# --- plan text hash ----------------------------------------------------------------------------
def a13_rule_text(plan_text: str) -> str:
    """The A-13 text from its header line through the clarification 1 (c) line (markers, each
    exactly once; clarification 2 is excluded), joined by newlines plus one final newline."""
    lines = plan_text.splitlines()
    starts = [i for i, ln in enumerate(lines) if ln.startswith(RULE_HEADER)]
    ends = [i for i, ln in enumerate(lines) if ln.startswith(RULE_END)]
    if len(starts) != 1:
        raise refuse(f"the A-13 header occurs {len(starts)} times in the plan")
    if len(ends) != 1 or ends[0] < starts[0]:
        raise refuse(f"the clarification 1 (c) line occurs {len(ends)} times (or before A-13)")
    return "\n".join(lines[starts[0] : ends[0] + 1]) + "\n"


def a13_rule_text_sha256(plan_path: Path | None = None) -> str:
    p = plan_path or ROOT / PLAN_REL
    return str(B.sha256_bytes(a13_rule_text(p.read_text(encoding="utf-8")).encode("utf-8")))


# --- tree / identity ---------------------------------------------------------------------------
def _git(*args: str) -> str:
    r = subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=False)
    if r.returncode != 0:
        raise refuse(f"git {' '.join(args)} failed: {r.stderr.strip()}")
    return r.stdout


def git_status_entries() -> list[tuple[str, tuple[str, ...]]]:
    return list(B.parse_porcelain_z(_git("status", "--porcelain=v1", "-z", "--untracked-files=all")))


def require_clean_tree() -> None:
    """Exit 2 unless the tree is clean EXCEPT ``C3_RECORD_NAMES`` under ``C3_REL`` (both paths of
    a rename / copy must be allowed)."""
    allowed = {f"{C3_REL}/{n}" for n in C3_RECORD_NAMES}
    bad = [f"{xy} {' <- '.join(ps)}" for xy, ps in git_status_entries()
           if any(p not in allowed for p in ps)]  # fmt: skip
    if bad:
        print("refused: the working tree is dirty outside the C3 record set:",
              *bad[:20], sep="\n  ", file=sys.stderr)  # fmt: skip
        raise SystemExit(2)


def code_identity() -> dict[str, str]:
    sha = _git("rev-parse", "HEAD").strip()
    if not re.fullmatch(r"[0-9a-f]{40}", sha):
        raise refuse(f"HEAD {sha!r} is not a 40-hex commit")
    return {"code_sha": sha, "src_ionmc_tree": _git("rev-parse", f"{sha}:src/ionmc").strip()}


def canonical_c3_dir() -> Path:
    return (ROOT / C3_REL).resolve()


def _refuse_existing(path: Path) -> None:
    if path.exists():
        raise refuse(f"{path} already exists (a C3 record is written once, never overwritten)")


# --- A-13 tolerances (imported, never retyped) -------------------------------------------------
def check_tolerances(grade: Any = None) -> dict[str, Any]:
    """Refuse (exit 2) unless the grader's TOL / TOL_SET / ATT_MU_REL and its section B.5 formula
    equal the numbers quoted in A-13 item (6); return the imported numbers."""
    g = grade or GRADE
    for name in ("TOL", "TOL_SET", "ATT_MU_REL", "att_se_rel"):
        if not hasattr(g, name):
            raise refuse(f"v3009_grade.py does not provide {name}")
    for tset, want in QUOTED_TOL.items():
        have = g.TOL.get(tset, {})
        for key, val in want.items():
            if have.get(key) != val:
                raise refuse(f"grader TOL[{tset!r}][{key!r}] = {have.get(key)!r} != A-13 {val}")
    if dict(g.TOL_SET) != QUOTED_TOL_SET:
        raise refuse(f"grader TOL_SET {dict(g.TOL_SET)} != A-13 {QUOTED_TOL_SET}")
    if g.ATT_MU_REL != QUOTED_ATT:
        raise refuse(f"grader ATT_MU_REL {g.ATT_MU_REL!r} != A-13 {QUOTED_ATT}")
    s, n = 0.5, 10000  # section B.5: sqrt((1 - S) / (N S)) / ln(1 / S)
    want_se = math.sqrt((1.0 - s) / (n * s)) / math.log(1.0 / s)
    if not math.isclose(g.att_se_rel(s, n), want_se, rel_tol=1e-12):
        raise refuse("grader att_se_rel does not equal the section B.5 formula")
    return {"TOL": {k: {kk: float(vv) for kk, vv in v.items() if kk in QUOTED_TOL[k]}
                    for k, v in g.TOL.items()},
            "TOL_SET": dict(g.TOL_SET), "ATT_MU_REL": float(g.ATT_MU_REL)}  # fmt: skip


# =============================================================================================
# (A) seeds
# =============================================================================================
def c3_units() -> list[dict[str, Any]]:
    """The 28 campaign-3 units in frozen order (rows 35-44), each with its two shards (A-13 item
    (7): arms and ATT control 2 x 10 000, other controls 2 x 5000).  Model rule of item (5): M_K at
    C and O, M_B at He (He K arm does not exist)."""
    units: list[dict[str, Any]] = []

    def add(row: int, case: int, case_tab: dict[int, tuple[str, float, int]], arm: str | None,
            control: str, n: int) -> None:  # fmt: skip
        proj, e, i = case_tab[case]
        model = "M_K" if (arm == "K" or (arm is None and proj != "He")) else "M_B"
        name = f"c3-case{case}-{arm}" if arm else f"c3-{ROWS[row].split('-')[0]}-{proj}"
        units.append({"row": row, "row_name": ROWS[row], "case": case, "proj": proj, "e_per_u": e,
                      "i": i, "arm": arm, "model": model, "control": control, "n": n,
                      "unit": name, "thin": case in CASES_THIN})  # fmt: skip

    for row, tab, arm, cases in ((35, CASES_DEPTH, "B", (22, 23, 24)), (36, CASES_DEPTH, "K", (23, 24)),
                                 (37, CASES_THIN, "B", (25, 26, 27)), (38, CASES_THIN, "K", (26, 27))):  # fmt: skip
        for case in cases:
            add(row, case, tab, arm, "none", 10000)
    for row, control, n in zip((39, 40, 41, 42, 43), ATT_CONTROLS,
                               (10000, 5000, 5000, 5000, 5000), strict=True):  # fmt: skip
        for case in (22, 23, 24):
            add(row, case, CASES_DEPTH, None, control, n)
    for case in (25, 26, 27):
        add(44, case, CASES_THIN, None, "partial_zpm1_x1p5", 5000)
    return units


def evidence_entries() -> list[dict[str, Any]]:
    out = []
    for u in c3_units():
        for shard in range(2):
            k = 10 * (u["i"] - 1) + shard
            out.append({"seed": D.evidence_seed(u["row"], k), "r": u["row"], "k": k, "i": u["i"],
                        "case": u["case"], "unit": u["unit"], "shard": shard, "n": u["n"],
                        "arm": u["arm"], "model": u["model"],
                        "table_id": DEFAULT_TABLE_ID if u["model"] == "M_B" else CANDIDATE_TABLE_ID,
                        "control": u["control"], "row_name": u["row_name"],
                        "purpose": "A-13 campaign-3 evidence" if u["arm"]
                        else "A-13 campaign-3 negative control",
                        "status": "planned", "run_id": None, "record_sha256": None})  # fmt: skip
    return out


def rehearsal_entries() -> list[dict[str, Any]]:
    """One seed per (unit, shard), consecutive from ``REHEARSAL3_BASE`` in unit order."""
    out = []
    for j, (u, shard) in enumerate((u, s) for u in c3_units() for s in range(2)):
        out.append({"seed": REHEARSAL3_BASE + j, "r": None, "k": None, "i": u["i"],
                    "case": u["case"], "unit": u["unit"], "shard": shard, "n": None,
                    "arm": u["arm"], "model": u["model"], "control": u["control"],
                    "row_name": u["row_name"], "purpose": "rehearsal", "status": "planned",
                    "run_id": None, "record_sha256": None})  # fmt: skip
    return out


def topas_block() -> dict[str, Any]:
    entries = []
    for case in TOPAS_CASES:
        proj, e, _ = (CASES_DEPTH | CASES_THIN)[case]
        for part in TOPAS_PARTS:
            entries.append({"case": case, "part": part, "seed": TOPAS_BASE + 100 * part + case,
                            "bundle": f"v3009c3-{case}-p{part}",
                            "kind": "depth" if case in CASES_DEPTH else "thin", "proj": proj,
                            "e_per_u": e, "status": "planned"})  # fmt: skip
    return {"rule": "seed = 20907000 + 100 part + case", "n_per_part": N_TOPAS_PART,
            "entries": entries}  # fmt: skip


def _ledger_entries(path: Path) -> list[Mapping[str, Any]]:
    if not path.is_file():
        raise refuse(f"collision guard cannot read {path}")
    return list(json.loads(path.read_text(encoding="utf-8")).get("entries", []))


def topas_bundle_seed(name: str) -> int:
    m = re.fullmatch(r"v3009(?:c2)?-(\d+)-p(\d+)", name)
    if m is None:
        raise refuse(f"unrecognised TOPAS bundle name {name!r}")
    case, part = int(m.group(1)), int(m.group(2))
    if not (0 <= part <= 19 and 1 <= case <= 40):
        raise refuse(f"TOPAS bundle {name!r} outside the seed_of domain")
    return TOPAS_BASE + 100 * part + case


def collision_guard(evidence: Sequence[Mapping[str, Any]], rehearsal: Sequence[Mapping[str, Any]],
                    topas: Sequence[Mapping[str, Any]], root: Path | None = None) -> dict[str, Any]:  # fmt: skip
    """SEED-1: exit 2 listing every hit.  Returns the ``guard`` record block."""
    root = root or ROOT
    hits: list[str] = []
    sources: list[dict[str, Any]] = []
    committed: dict[int, str] = {}
    for rel in LEDGER_SOURCES:
        path = root / rel
        ents = _ledger_entries(path)
        sources.append({"path": rel, "sha256": B.sha256_bytes(path.read_bytes()),
                        "n_seeds": sum(1 for e in ents if e.get("seed") is not None)})  # fmt: skip
        for e in ents:
            if e.get("seed") is not None:
                committed.setdefault(int(e["seed"]), rel)
            if isinstance(e.get("r"), int) and 35 <= e["r"] <= 49:
                hits.append(f"row {e['r']} (seed {e.get('seed')}) already in {rel}")
    for sd, why in list(D.SMOKE_CONSUMED.items()):
        committed.setdefault(int(sd), f"driver SMOKE_CONSUMED ({why[:30]})")
    for rec in (*D.CANONICAL_SEEDS_EVIDENCE, *D.CANONICAL_SEEDS_REHEARSAL):
        committed.setdefault(int(rec[-1]), "driver CANONICAL_SEEDS")
    manifests = []
    topas_old: dict[int, str] = {}
    for rel, _prefix in TOPAS_MANIFESTS:
        path = root / rel
        if not path.is_file():
            raise refuse(f"collision guard cannot read {path}")
        bundles = json.loads(path.read_text(encoding="utf-8")).get("bundles", {})
        manifests.append({"path": rel, "sha256": B.sha256_bytes(path.read_bytes()),
                          "n_bundles": len(bundles)})  # fmt: skip
        for name in bundles:
            topas_old.setdefault(topas_bundle_seed(name), name)
    seen: dict[int, str] = {}
    groups: tuple[tuple[str, Sequence[Mapping[str, Any]]], ...] = (
        ("frag9", evidence), ("rehearsal", rehearsal), ("topas", topas))  # fmt: skip
    for kind, grp in groups:
        for e in grp:
            sd = int(e["seed"])
            tag = f"{kind} seed {sd}"
            if sd in seen:
                hits.append(f"{tag} duplicates {seen[sd]}")
            seen[sd] = tag
            if sd in committed:
                hits.append(f"{tag} already in {committed[sd]}")
            if B2DIAG_RANGE[0] <= sd <= B2DIAG_RANGE[1]:
                hits.append(f"{tag} in the b2diag range")
            in_topas = TOPAS_RANGE[0] <= sd <= TOPAS_RANGE[1]
            if kind == "topas":
                if not in_topas:
                    hits.append(f"{tag} outside the TOPAS range")
                if sd in topas_old:
                    hits.append(f"{tag} equals the campaign-1/2 TOPAS seed of {topas_old[sd]}")
            elif in_topas:
                hits.append(f"{tag} inside the TOPAS range")
            if kind == "frag9" and not (isinstance(e.get("r"), int) and 35 <= e["r"] <= 44
                                        and 0 <= e["k"] <= 99):  # fmt: skip
                hits.append(f"{tag} has row/k outside 35..44 / 0..99")
            if kind == "rehearsal" and not (REHEARSAL3_BASE <= sd <= REHEARSAL_WINDOW[1]):
                hits.append(f"{tag} outside the rehearsal window above {REHEARSAL3_BASE}")
    c2_rehearsal_max = max((s for s in committed if REHEARSAL_WINDOW[0] <= s < REHEARSAL3_BASE),
                           default=REHEARSAL_WINDOW[0])  # fmt: skip
    if REHEARSAL3_BASE <= c2_rehearsal_max:
        hits.append("campaign-2 rehearsal seeds reach the campaign-3 rehearsal base")
    if any(REHEARSAL3_BASE <= s <= REHEARSAL_WINDOW[1] for s in committed):
        hits.append("a committed seed lies in the campaign-3 rehearsal window")
    if hits:
        print("refused: campaign-3 seed collision (renumber by clarification):", *hits,
              sep="\n  ", file=sys.stderr)  # fmt: skip
        raise SystemExit(2)
    return {"sources": sources, "topas_manifests": manifests,
            "campaign2_rehearsal_max": c2_rehearsal_max, "checked": True}  # fmt: skip


def ledger_doc(guard: Mapping[str, Any], ident: Mapping[str, str], plan_path: Path) -> dict[str, Any]:
    return {"schema": SCHEMA_LEDGER, "family": FAMILY, "base": BASE, "rows": list(ROWS),
            "reserved_rows": list(RESERVED_ROWS),
            "rule": "seed = 20900000 + 100 r + k; k = 10 (i - 1) + shard, shards 0-based "
                    "(A-13 item (8), clarification 2 (b))",
            "rehearsal_base": REHEARSAL3_BASE, "rehearsal_window": list(REHEARSAL_WINDOW),
            **ident, "plan_rel": PLAN_REL, "plan_sha256": B.sha256_bytes(plan_path.read_bytes()),
            "a13_rule_text_sha256": a13_rule_text_sha256(plan_path), "guard": dict(guard),
            "entries": [*evidence_entries(), *rehearsal_entries()], "topas": topas_block(),
            "not_a_clinical_claim": True, "footer": FOOTER}  # fmt: skip


def _strip(entries: Iterable[Mapping[str, Any]]) -> list[dict[str, Any]]:
    return [{k: v for k, v in e.items() if k not in ("status", "run_id", "record_sha256")}
            for e in entries]  # fmt: skip


def ledger_validate_c3(doc: Mapping[str, Any]) -> str | None:
    """None if ``doc`` is a well-formed campaign-3 ledger, else the reason (same rules as
    ``v3009_b2.ledger_validate``)."""
    if doc.get("schema") != SCHEMA_LEDGER or doc.get("family") != FAMILY or doc.get("base") != BASE:
        return "ledger header (schema / family / base) differs from the c3 ledger"
    entries = doc.get("entries")
    if not isinstance(entries, list) or not all(isinstance(e, Mapping) for e in entries):
        return "ledger entries missing or malformed"
    if _strip(entries) != _strip([*evidence_entries(), *rehearsal_entries()]):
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


def cmd_seeds(out: Path, plan_path: Path | None = None) -> int:
    require_clean_tree()
    path = out / LEDGER_NAME
    _refuse_existing(path)
    plan = plan_path or ROOT / PLAN_REL
    ident = code_identity()
    ev, rh, tp = evidence_entries(), rehearsal_entries(), topas_block()["entries"]
    guard = collision_guard(ev, rh, tp)
    B.write_json(path, ledger_doc(guard, ident, plan))
    return 0


# =============================================================================================
# (B) predicates
# =============================================================================================
def t_mid_mev_u(e0: float) -> float:
    gamma0 = 1.0 + e0 / M_U_MEV
    return M_U_MEV * (math.sqrt((1.0 + gamma0) / 2.0) - 1.0)


def load_tables() -> tuple[Any, Any]:
    """B (default table) and K (A-12 candidate, loader opt-in) by the frozen loaders."""
    from ionmc.nuclear.ion_a12_candidate import load_candidate_a12  # noqa: PLC0415
    from ionmc.nuclear.ion_tables import NuclearIonTable  # noqa: PLC0415

    tab_b = NuclearIonTable.load(DEFAULT_TABLE_ID)
    tab_k = load_candidate_a12(None, CANDIDATE_TABLE_ID, allow_a12_candidate=True)
    return tab_b, tab_k


def load_stopping() -> tuple[dict[str, Any], Any, dict[str, Any]]:
    """The ``bethe-ionmc-v3`` water tables of the three projectiles (the Python reference's
    registered source), the water Material and the stopping identity (spec sha256)."""
    from ionmc.materials import WATER  # noqa: PLC0415
    from ionmc.physics import stopping_models as sm  # noqa: PLC0415
    from ionmc.species import species_by_name  # noqa: PLC0415

    src = sm.resolve(STOPPING_ID)
    tabs = {p: src.table(WATER, species_by_name(SPECIES[p]).projectile) for p in PROJ}  # type: ignore[arg-type]
    return tabs, WATER, {"model": STOPPING_ID,
                         "spec_sha256": sm.spec_sha256(sm.STOPPING_MODELS[STOPPING_ID])}  # fmt: skip


def check_table(tab: Any, want_id: str, candidate: bool) -> dict[str, Any]:
    if tab.table_id != want_id:
        raise refuse(f"table id {tab.table_id} != {want_id}")
    flag = tab.info.get("a12_candidate")
    if candidate and flag is not True:
        raise refuse("the K table lacks a12_candidate: true")
    if not candidate and flag is True:
        raise refuse("the B table carries a12_candidate: true")
    rec = {"table_id": tab.table_id, "npz_sha256": tab.info.get("npz_sha256"),
           "npz_file_sha256": B.sha256_bytes(Path(tab.npz_path).read_bytes())
           if getattr(tab, "npz_path", None) else None}  # fmt: skip
    if rec["npz_file_sha256"] is not None and rec["npz_file_sha256"] != rec["npz_sha256"]:
        raise refuse(f"table {want_id}: npz file sha256 differs from the sidecar npz_sha256")
    if candidate:
        rec |= {"a12_candidate": True, "labels": ["single-node", "same-technique"],
                "k1_status": "UNVALIDATED"}  # fmt: skip
    return rec


def _node_arrays(grid: np.ndarray, e: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Bracketing node and the linear-in-ln(E/A) weight (the table's own rule, vectorised);
    off-grid is refused, never clipped (rounding of the path inversion is tolerated at 1e-9)."""
    if e.min() < grid[0] * (1.0 - 1e-9) or e.max() > grid[-1] * (1.0 + 1e-9):
        raise refuse(f"E/A {e.min()}..{e.max()} outside the table grid {grid[0]}..{grid[-1]}")
    e = np.clip(e, grid[0], grid[-1])
    i = np.clip(np.searchsorted(grid, e, side="right") - 1, 0, grid.size - 2)
    return i, np.log(e / grid[i]) / np.log(grid[i + 1] / grid[i])


class Quant:
    """Per (table, projectile) node quantities of the water targets H, O (axis T = (H, O))."""

    def __init__(self, tab: Any, proj: str, n_t: np.ndarray) -> None:
        z_p, a_p = PROJ[proj]
        self.proj, self.z_p = proj, z_p
        p = tab.projectiles.index((z_p, a_p))
        self.t_ix = [tab.elements.index(el) for el in WATER_ELEMENTS]
        a = tab.arrays
        self.grid = np.asarray(a["grid_e_per_u"], dtype=np.float64)
        self.n_t = n_t * MB_MM2  # [1/mm3] x [mb -> mm2]
        self.sig = np.asarray(a["chan_sigma_mb"][p][self.t_ix], dtype=np.float64)  # [T,G,C]
        self.w = np.asarray(a["part_w"][p][self.t_ix], dtype=np.float64)  # [T,G,C,J]
        self.cnt = np.asarray(a["part_counts"][p][self.t_ix], dtype=np.float64)  # [T,G,C,J,6]
        za = np.asarray(a["chan_za"][p])
        self.zf, self.af = za[:, 0], za[:, 1]
        cdf = np.asarray(a["chan_cdf"][p][self.t_ix], dtype=np.float64)
        tot = self.sig.sum(-1)
        ok = tot > 0.0  # OPEN-12: chan_cdf is the normalised cumulative of chan_sigma_mb
        ref = np.cumsum(self.sig, -1) / np.where(ok, tot, 1.0)[..., None]
        if not np.allclose(cdf[ok], ref[ok], rtol=0.0, atol=1e-12):
            raise refuse(f"chan_cdf of {proj} is not the normalised cumulative of chan_sigma_mb")
        self.sigcc = (self.sig * (self.zf < z_p)).sum(-1)  # [T,G] retained Delta Z >= 1

    def nu(self, z: int) -> np.ndarray:
        """nu_Z(ch) [T,G,C]: Z_F = Z residual plus the light fragments (p + d + t for Z = 1,
        3He + alpha for Z = 2) weighted by part_w."""
        c = self.cnt
        extra = (c[..., 1] + c[..., 2] + c[..., 3]) if z == 1 else (
            c[..., 4] + c[..., 5] if z == 2 else 0.0)  # fmt: skip
        return np.asarray((self.w * ((self.zf == z)[None, None, :, None] + extra)).sum(-1))

    def nucleons(self) -> np.ndarray:
        """Charged-fragment nucleon weight sum_{Z<Z_P} A_Z nu_Z(ch) [T,G,C] (OPEN-13 reading:
        the residual counts with A_F when Z_F < Z_P; neutrons excluded)."""
        c = self.cnt
        light = c[..., 1] + 2.0 * c[..., 2] + 3.0 * c[..., 3] + 3.0 * c[..., 4] + 4.0 * c[..., 5]
        res = (self.af * (self.zf < self.z_p))[None, None, :, None]
        return (self.w * (res + light)).sum(-1)

    def moments(self, kind: str, z: int | None) -> tuple[np.ndarray, np.ndarray]:
        """(sum_ch sigma w, sum_ch sigma w^2) [T,G]: BUILD-Z / THIN use w = nu_Z (the count of the
        channel's own fragments, first moment = second moment weight 1 per clarification 2 (c));
        DIST uses the nucleon weight."""
        if kind == "count":
            assert z is not None
            f = (self.sig * self.nu(z)).sum(-1)
            return f, f
        wt = self.nucleons()
        return (self.sig * wt).sum(-1), (self.sig * wt * wt).sum(-1)


class PrimaryPath:
    """Unperturbed CSDA primary path at the nominal E0 (E(x) from the stopping table)."""

    def __init__(self, stop: Any, rho: float, e0: float, e_min_grid: float) -> None:
        self.stop, self.rho, self.e0 = stop, rho, e0
        self.r0 = float(np.asarray(stop.range_at(e0)))  # g/cm2
        self.r_floor = float(np.asarray(stop.range_at(e_min_grid)))
        self.r80_mm = self.r0 * 10.0 / rho
        self.x_grid_mm = (self.r0 - self.r_floor) * 10.0 / rho
        self.e_min_grid = e_min_grid

    def energy(self, x_mm: np.ndarray) -> np.ndarray:
        r = np.maximum(self.r0 - x_mm * self.rho / 10.0, self.r_floor)
        return np.maximum(np.asarray(self.stop.energy_from_range(r), dtype=np.float64),
                          self.e_min_grid)  # fmt: skip


def integrate(q: Quant, path: PrimaryPath, upper_mm: float, n: int,
              comp: tuple[np.ndarray, np.ndarray] | None) -> dict[str, float]:  # fmt: skip
    """Trapezoid on ``n`` uniform intervals over [0, upper]: S(upper), and for a count component
    m = int sum_t n_t F1_t(E) S dx and M2 (same with F2)."""
    x = np.linspace(0.0, upper_mm, n + 1)
    h = upper_mm / n
    i, w = _node_arrays(q.grid, path.energy(x))

    def lerp(a: np.ndarray) -> np.ndarray:  # a [T,G] -> sum_t n_t lerp [npts]
        return np.asarray(sum(q.n_t[t] * ((1.0 - w) * a[t][i] + w * a[t][i + 1])
                              for t in range(a.shape[0])))  # fmt: skip

    sc = lerp(q.sigcc)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * h * (sc[1:] + sc[:-1]))])
    surv = np.exp(-cum)
    out = {"S": float(surv[-1]), "h_mm": h}
    if comp is not None:
        for key, a in (("m", comp[0]), ("M2", comp[1])):
            f = lerp(a) * surv
            out[key] = float(h * (f.sum() - 0.5 * (f[0] + f[-1])))
    return out


def converged(q: Quant, path: PrimaryPath, upper_mm: float, n: int,
              comp: tuple[np.ndarray, np.ndarray] | None) -> tuple[dict[str, float], float]:  # fmt: skip
    """The result at ``n`` intervals and the maximum relative change versus 2 n intervals; a change
    above ``CONV_TOL`` is refused."""
    a = integrate(q, path, upper_mm, n, comp)
    b = integrate(q, path, upper_mm, 2 * n, comp)
    rel = max(abs(a[k] - b[k]) / abs(b[k]) if b[k] != 0.0 else abs(a[k]) for k in a if k != "h_mm")
    if rel > CONV_TOL:
        raise refuse(f"depth integral not converged: relative change {rel:.3e} > {CONV_TOL}")
    return a, rel


def tolerance(tols: Mapping[str, Any], family: str, proj: str, z: int | None) -> float:
    t = tols["TOL"][tols["TOL_SET"][proj]]
    if family == "ATT":
        return float(tols["ATT_MU_REL"])
    if family == "DIST":
        return float(t["dist_rel"])
    if family.startswith("THIN"):
        return float(t["thin"])
    assert z is not None
    return float(t["buildz_light" if z <= 2 else "buildz_heavy"])


def sign_of(ratio: float) -> int:
    return 0 if ratio == 1.0 else (1 if ratio > 1.0 else -1)


def judge(proj: str, family: str, delta: float, se_pred: float | None, tol: float) -> tuple[str, float | None]:  # fmt: skip
    """(label, threshold) of item (6) as corrected by clarification 1 (c)."""
    if proj == "He":
        return LABEL_HE, None
    if proj == "O":
        return LABEL_O, None
    thr = max(tol / 2.0, 3.0 * se_pred) if se_pred is not None else tol / 2.0
    return (LABEL_DISC if delta >= thr else LABEL_BELOW), thr


def compute_predicates(tab_b: Any, tab_k: Any, stops: Mapping[str, Any], water: Any,
                       tols: Mapping[str, Any]) -> dict[str, Any]:  # fmt: skip
    """Components, cases and summary of the predicate.  Pure table + stopping arithmetic."""
    from ionmc.materials import ELEMENTS, N_A  # noqa: PLC0415

    rho = float(water.density_g_cm3)
    n_t = np.array([N_A * rho * water.mass_fractions[el] / ELEMENTS[el].A_g_mol * 1e-3
                    for el in WATER_ELEMENTS])  # [1/mm3]; sigma [mb] -> mm2 in Quant  # fmt: skip
    e_floor = max(float(tab_b.arrays["grid_e_per_u"][0]), float(tab_k.arrays["grid_e_per_u"][0]))
    comps: list[dict[str, Any]] = []
    cases: dict[str, Any] = {}
    max_rel = 0.0
    h_rec: dict[str, float] = {}
    for case, (proj, e0, _i) in sorted((CASES_DEPTH | CASES_THIN).items()):
        thin = case in CASES_THIN
        z_p = PROJ[proj][0]
        grid_max = float(min(tab_b.arrays["grid_e_per_u"][-1], tab_k.arrays["grid_e_per_u"][-1]))
        if not (e_floor <= e0 <= grid_max):
            raise refuse(f"nominal E0 {e0} of case {case} outside the table grid")
        path = PrimaryPath(stops[proj], rho, e0, e_floor)
        qb, qk = Quant(tab_b, proj, n_t), Quant(tab_k, proj, n_t)
        n_int = N_GRID["thin" if thin else "depth"]
        n_frozen = N_FROZEN["thin" if thin else "depth"]
        cinfo: dict[str, Any] = {"proj": proj, "e_per_u": e0, "e0_mev_u": e0,
                                 "r80_csda_mm": path.r80_mm, "x_grid_mm": path.x_grid_mm,
                                 "e_min_grid_mev_u": e_floor, "kind": "thin" if thin else "depth",
                                 "stopping_range_e0_g_cm2": path.r0}  # fmt: skip
        if thin:
            tm = t_mid_mev_u(e0)
            if abs(tm - T_MID[e0]) > 0.01:
                raise refuse(f"T_mid({e0}) = {tm:.4f} differs from the frozen {T_MID[e0]}")
            cinfo |= {"t_mid_mev_u": tm, "planes_mm": [THIN_SLAB_MM]}
        else:
            cinfo |= {"x_star_mm": X_STAR_FRAC * path.r80_mm,
                      "planes_mm": [f * path.r80_mm for f in PLANES]}  # fmt: skip
        cases[str(case)] = cinfo

        def comp_rec(family: str, z: int | None, limit: float, plane: dict[str, Any],
                     kind: str | None, _case: int = case, _proj: str = proj, _qb: Quant = qb,
                     _qk: Quant = qk, _path: PrimaryPath = path, _n: int = n_int, _nf: int = n_frozen,
                     _thin: bool = thin) -> None:  # fmt: skip
            nonlocal max_rel
            u = min(limit, _path.x_grid_mm)
            mm: dict[str, float] = {}
            res: dict[str, dict[str, float]] = {}
            for arm, q in (("B", _qb), ("K", _qk)):
                comp = q.moments(kind, z) if kind else None
                r, rel = converged(q, _path, u, _n, comp)
                max_rel = max(max_rel, rel)
                res[arm] = r
                h_rec[f"case{_case}"] = r["h_mm"]
                if family == "ATT":
                    mm[arm] = -math.log(r["S"]) / u
                else:
                    mm[arm] = r["m"]
            ident = [family, _proj] if family in ("ATT", "DIST") else [family, _proj, f"z{z}"]
            if family == "BUILD-Z":
                ident.append(f"p{plane['plane_frac']}")
            rec: dict[str, Any] = {"id": "-".join(ident), "row": family, "case": _case,
                                   "proj": _proj, "z": z, **plane, "x_max_mm": u,
                                   "truncated": bool(limit > u), "e_min_grid_mev_u": e_floor,
                                   "n": _nf}  # fmt: skip
            if mm["B"] == 0.0:  # no production predicted by B: Delta is defined only if K agrees
                if mm["K"] != 0.0:
                    raise refuse(f"{rec['id']}: m_B = 0 but m_K = {mm['K']!r} (ratio undefined)")
                ratio = 1.0
            else:
                ratio = mm["K"] / mm["B"]
            delta = abs(ratio - 1.0)
            if _proj in ("He", "O") and mm["K"] != mm["B"]:  # item (15): an implementation finding
                raise refuse(f"DEFECT: {rec['id']} m_K != m_B bitwise at {_proj} (Delta {delta:.3e})")
            if family == "ATT":
                se1_b = float(GRADE.att_se_rel(res["B"]["S"], _nf))
                se1_k = float(GRADE.att_se_rel(res["K"]["S"], _nf))
                se_pred = math.hypot(se1_b, se1_k)  # section B.5 per arm, in quadrature
                rec |= {"S_B": res["B"]["S"], "S_K": res["K"]["S"]}
            else:
                m1, m2 = res["B"]["m"], res["B"]["M2"]
                se1_b = math.sqrt(m2) / m1 / math.sqrt(_nf) if m1 > 0.0 else float("nan")
                k1, k2 = res["K"]["m"], res["K"]["M2"]
                se1_k = math.sqrt(k2) / k1 / math.sqrt(_nf) if k1 > 0.0 else float("nan")
                se_pred = SQRT2 * se1_b
            tol = tolerance(tols, family, _proj, z)
            label, thr = judge(_proj, family, delta, se_pred if math.isfinite(se_pred) else None, tol)
            rec |= {"m_B": mm["B"], "m_K": mm["K"], "ratio": ratio, "delta": delta,
                    "predicted_sign": sign_of(ratio), "se_pred": se_pred,
                    "se_pred_single_B": se1_b, "se_pred_single_K": se1_k, "tol": tol,
                    "threshold": thr, "label": label,
                    "k_evidence_eligible": bool(_proj == "C" and label == LABEL_DISC),
                    "can_contradict_K": _proj in ("C", "O"),
                    "tolerance_set": tols["TOL_SET"][_proj]}  # fmt: skip
            comps.append(rec)

        if thin:
            for z in (z_p - 1, z_p - 2):
                if z < 1:
                    continue
                for fam in ("THIN", "THIN-PA", "THIN-PV"):
                    comp_rec(fam, z, THIN_SLAB_MM, {"plane_mm": THIN_SLAB_MM}, "count")
            continue
        comp_rec("ATT", z_p, X_STAR_FRAC * path.r80_mm,
                 {"plane_mm": X_STAR_FRAC * path.r80_mm, "plane_frac": X_STAR_FRAC}, None)
        for z in range(1, z_p):
            for f in PLANES:
                comp_rec("BUILD-Z", z, f * path.r80_mm,
                         {"plane_mm": f * path.r80_mm, "plane_frac": f}, "count")
        comp_rec("DIST", None, path.r80_mm, {"plane_mm": path.r80_mm, "plane_frac": 1.0}, "dist")
        for fam in ("LAT-FRAG", "TD-FULL-N"):
            comps.append({"id": f"{fam}-{proj}", "row": fam, "case": case, "proj": proj, "z": None,
                          "m_B": None, "m_K": None, "ratio": None, "delta": None,
                          "predicted_sign": None, "se_pred": None, "threshold": None,
                          "label": LABEL_NOPRED, "k_evidence_eligible": False,
                          "can_contradict_K": False})  # fmt: skip
        if proj == "C":
            qb, qk = Quant(tab_b, "C", n_t), Quant(tab_k, "C", n_t)
            ratio_g = (qk.sigcc * qk.n_t[:, None]).sum(0) / (qb.sigcc * qb.n_t[:, None]).sum(0)
            cases[str(case)]["sigma_cc_water_ratio_K_over_B_grid"] = {
                "min": float(ratio_g.min()), "max": float(ratio_g.max())}  # fmt: skip
    att_c = next(c for c in comps if c["id"] == "ATT-C")
    if att_c["predicted_sign"] != -1:  # A-13 (6): K2 lowers sigma_cc,water -> S^K > S^B, mu^K < mu^B
        raise refuse("DEFECT: the predicted ATT-C sign is not -1 (K2 should lower sigma_cc,water)")
    disc = [c["id"] for c in comps if c["label"] == LABEL_DISC]
    return {"components": comps, "cases": cases,
            "grid": {"h_mm": h_rec, "n_intervals": N_GRID, "convergence_max_rel": max_rel,
                     "convergence_tol": CONV_TOL},  # fmt: skip
            "summary": {"discriminating": disc, "c_discriminating_count": len(disc)}}


def _walk_no_source(obj: Any) -> None:
    if isinstance(obj, Mapping):
        if "source" in obj:
            raise refuse("a record key named 'source' is forbidden")
        for v in obj.values():
            _walk_no_source(v)
    elif isinstance(obj, list):
        for v in obj:
            _walk_no_source(v)


def cmd_predicates(out: Path, plan_path: Path | None = None) -> int:
    require_clean_tree()
    path = out / PRED_NAME
    _refuse_existing(path)
    plan = plan_path or ROOT / PLAN_REL
    tols = check_tolerances()
    ident = code_identity()
    tab_b, tab_k = load_tables()
    tabs = {"B": check_table(tab_b, DEFAULT_TABLE_ID, False),
            "K": check_table(tab_k, CANDIDATE_TABLE_ID, True)}  # fmt: skip
    stops, water, stop_id = load_stopping()
    body = compute_predicates(tab_b, tab_k, stops, water, tols)
    from ionmc.materials import ELEMENTS, N_A  # noqa: PLC0415

    rho = float(water.density_g_cm3)
    doc = {"schema": SCHEMA_PRED, **ident, "dirty": False, "plan_rel": PLAN_REL,
           "plan_sha256": B.sha256_bytes(plan.read_bytes()),
           "a13_rule_text_sha256": a13_rule_text_sha256(plan), "tables": tabs,
           "stopping": stop_id,
           "water": {"density_g_cm3": rho,
                     **{f"n_{el}_per_mm3": N_A * rho * water.mass_fractions[el]
                        / ELEMENTS[el].A_g_mol * 1e-3 for el in WATER_ELEMENTS}},  # fmt: skip
           "n_frozen": N_FROZEN,
           "tolerances": {**tols, "grader_sha256": B.sha256_bytes(
               (HERE / "v3009_grade.py").read_bytes())},  # fmt: skip
           "rule": "DISCRIMINATING iff delta >= max(tol/2, 3 SE_pred); SE_pred = sqrt(2) x "
                   "single-arm compound-Poisson relative SE (ATT: section B.5 per arm in "
                   "quadrature) (A-13 (6), clarification 1 (c), clarification 2 (c)); "
                   "R80_CSDA = CSDA range at the nominal E0 (stated proxy, clarification 2 (a))",
           **body, "domain_disclosure": DOMAIN_DISCLOSURE, "labels": ["single-node", "same-technique"],
           "not_a_clinical_claim": True, "footer": FOOTER}  # fmt: skip
    _walk_no_source(doc)
    B.write_json(path, doc)
    return 0


# --- CLI ---------------------------------------------------------------------------------------
def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=("seeds", "predicates"))
    ap.add_argument("--out", type=Path, default=ROOT / C3_REL)
    a = ap.parse_args(argv)
    if a.out.resolve() != canonical_c3_dir():
        raise refuse(f"--out must be the canonical {C3_REL} (a test-only option otherwise)")
    fn: Callable[[Path], int] = cmd_seeds if a.cmd == "seeds" else cmd_predicates
    return fn(a.out)


if __name__ == "__main__":
    sys.exit(main())
