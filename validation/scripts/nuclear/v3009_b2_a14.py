"""V3-009 amendment A-14 (energy-resolved evaluation of D1/D2 on EXFOR O2170), step (5)(iii).

Data side of the frozen discriminators D1 (H1: R = sigma_4He / sigma_p) and D2 (H2: theta_rms,win of
Z = 1) for 12C from the E1 transcription (EXFOR O2170 DA/DE and web DA subentries), against the
committed model values of ``b2/d1.json`` and ``b2/d2.json`` (read, never recomputed; sha256 pins of
C7).  Rules C1-C12 of A-14 and A-14 clarification 1 (a)-(f); the plan text is the contract.
Subcommands: ``e1-check``, ``evaluate``, ``disposition``.  Fail closed: exit 2 with a one-line
reason.  (12C only; 4He and 16O NOT_EVALUABLE.)  Not a clinical claim.

Import allow-list (A-14 C12; a test asserts it): from ``v3009_b2`` only ``t_mid_mev_per_u``,
``data_window_sigma``, ``theta_rms_data_rows``, ``deviation``, ``allowance``, ``outcome``,
``hypothesis_status``, ``S1_WINDOW_DEG``, ``sha256_bytes``, ``rule_text_sha256`` and (A-14
clarification 3 (a), the (6) hash precondition only) ``d5_rule_text_sha256``, ``a12_rule_text_sha256``,
``a12r_rule_text_sha256``; from ``v3009_c3`` only ``plan_section_bytes``, ``hold_disposition_load``, the
hold constants and (same precondition) ``a13_rule_text_sha256``, ``A13_HASH_EXPECTED``.  No ``ionmc``
transport, sampler or table-loader module is imported.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import re
import subprocess
import sys
from collections.abc import Mapping, Sequence
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SELF_REL = "validation/scripts/nuclear/v3009_b2_a14.py"
B2_SELF_REL = "validation/scripts/nuclear/v3009_b2.py"
PLAN_REL = "validation/plans/v3-009-acceptance.md"
A14_REL = "validation/results/nuclear/v3-009/b2-a14"
OUT_DEFAULT = ROOT / A14_REL
E1_DEFAULT = ROOT / A14_REL / "data" / "E1.json"
READER_A_DEFAULT = ROOT / A14_REL / "data/second-read/e1/reader-A/E1.json"
READER_B_DEFAULT = ROOT / A14_REL / "data/second-read/e1/reader-B/E1.json"
D1_DEFAULT = ROOT / "validation/results/nuclear/v3-009/b2/d1.json"
D2_DEFAULT = ROOT / "validation/results/nuclear/v3-009/b2/d2.json"
TRIGGERS_B2_DEFAULT = ROOT / "validation/results/nuclear/v3-009/b2/triggers.json"


def _load_by_path(name: str, path: Path) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


B = _load_by_path("v3009_b2", HERE / "v3009_b2.py")
C3 = _load_by_path("v3009_c3", HERE / "v3009_c3.py")

t_mid_mev_per_u = B.t_mid_mev_per_u
data_window_sigma = B.data_window_sigma
theta_rms_data_rows = B.theta_rms_data_rows
deviation = B.deviation
allowance = B.allowance
outcome = B.outcome
hypothesis_status = B.hypothesis_status
S1_WINDOW_DEG = B.S1_WINDOW_DEG
sha256_bytes = B.sha256_bytes
rule_text_sha256 = B.rule_text_sha256
d5_rule_text_sha256 = B.d5_rule_text_sha256
a12_rule_text_sha256 = B.a12_rule_text_sha256
a12r_rule_text_sha256 = B.a12r_rule_text_sha256
a13_rule_text_sha256 = C3.a13_rule_text_sha256
plan_section_bytes = C3.plan_section_bytes
hold_disposition_load = C3.hold_disposition_load

SCHEMA = "ionmc-v3009-b2-diag-1"  # A-14 (5)(iii): schema of the A-11 diagnostics, section "a14"
SECTION = "a14"
E1_SCHEMA = "ionmc-v3009-b2-exfor-transcription-1"
FOOTER = "Not a clinical claim."
SCOPE = "(12C only; 4He and 16O NOT_EVALUABLE)"
A14_HEADING = ("### Amendment A-14 — energy-resolved evaluation of D1/D2 on EXFOR O2170 "
               "(operator Option C, 2026-12-21)")  # fmt: skip
ATTRIBUTION = (
    "Contains data from the IAEA EXFOR library, entry O2170 (revision 20170201), subentries as listed "
    "in this record, IAEA Nuclear Data Section and the NRDC network, "
    "https://github.com/IAEA-NDS/exfor_master, licensed CC BY 4.0 "
    "(https://creativecommons.org/licenses/by/4.0/); related publication J. Dudouet et al., Phys. Rev. C "
    "88, 024606 (2013); modification: selected subentries parsed to JSON, values and units unchanged."
)  # fmt: skip

# --- pins (A-14 (2), C7) -----------------------------------------------------------------------
D1_SHA = "f2a8398e3a3e6e041ba26676ca1f229f1d982edf613a8631f827964ad10651e9"
D2_SHA = "2ed26ace40099423635fdc11fee3ec801ad7a52430ec0b6720329820b5650b6d"
E1_ACQ_ID = "baefd4e715874a499a964fb124dc1d53"
E1_ACQ_SHA = "2d4f9e2060e1ec086f05cb71ea73b4876b4dc3cbbfadec799cdf3598e96b1256"
O2218_ACQ_ID = "18b290ae03c74ac78623e7f84974f18f"
O2218_ACQ_SHA = "5a171971969993f87393d857265fcb9c09fde15178ea2be239ee35f88c5c5b47"
# A-14 clarification 3 (a): the five hashed texts (full values) and the pinned b2/triggers.json
HASH_PINS = {
    "a11": "9cafc6253498818653128e2db87727e8abc4e1e608685f8a002dd43941305cac",
    "d5": "ef58740347a79c6d9a4049280aafe07c83bb7bcb13f368f9813c98e6cd6de230",
    "a12": "ab70fcbaf97d4657aabbb37b99dd087770f402d48e7f6df5d6d25b845de0e464",
    "a12r": "5459a0ecbc89172bc36d03b5c61b0ecf35a8166d27c40ecce323e0e4b4cd5a61",
    "a13": "12640639e116a4117afdf3b31129ff8751b940895786e8fc12385bc32e2d672d",
}
TRIGGERS_B2_SHA = "8893bcdf579da4f356bc58726d1ce54e68a37838768aededab96e35d32a4d247"
TABLE_ID_PREFIX = "d882c587"
T_MID_C5 = 23.357160
CITATION = ATTRIBUTION + " Renormalization: J. Dudouet et al., Phys. Rev. C 89, 064615 (2014)."
OUTPUT_NAMES = ("d1-a14.json", "d2-a14.json", "triggers-a14.json")
HOLD_FILE_DEFAULT = ROOT / C3.HOLD_DISPOSITION_REL
EXIT_DEFECT = 3

E0 = 94.6  # C5
if abs(t_mid_mev_per_u(E0) - T_MID_C5) > 1e-6:  # (6) precondition, clarification 3 (a)
    raise SystemExit("refused: t_mid_mev_per_u(94.6) differs from the C5 constant 23.357160")
E0_HEADER = 95.0  # C5 report-only sensitivity
NODES = {"C+H@94.6": "H", "C+C@94.6": "C", "C+O@94.6": "O"}
NODE_OF = {v: k for k, v in NODES.items()}
TARGETS = ("H", "C", "O")
TARGET_E1 = {"H": "H", "C": "12C", "O": "O"}  # the E1 ``target`` string per node target
D1_SPECIES = ("p", "4He")
D2_SPECIES = ("p", "d", "t")
ALL_SPECIES = ("p", "d", "t", "4He")
QA1_BAND = (0.70, 1.10)
QA2_TOL = 0.10
QA2_ANGLES = (4.0, 7.0, 9.0, 11.0)
BIN_MEV = 5.0
TAIL_CUT = 250.0  # C6 report-only
MODEL_T_TOL = 1e-12
REVIEW_ID_RE = re.compile(r"REVIEW-[0-9a-f]{32}")

# consumed ids (A-14 (8)(a)) with the declared DATA row counts of clarification 1 (c)
_DA_IDS = {"C": (92, 93, 94, 96), "H": (109, 110, 111, 113), "O": (143, 144, 145, 147)}
_DE_IDS = {"C": (177, 178, 179, 181), "H": (194, 195, 196, 198), "O": (228, 229, 230, 232)}
_DE_ROWS = {177: 1418, 178: 889, 179: 629, 181: 657, 194: 1233, 195: 654, 196: 412, 198: 387,
            228: 1408, 229: 874, 230: 614, 232: 639}  # fmt: skip
_TARGET_CODE = {"12C": "6-C-12", "H": "1-H-1", "O": "8-O-0"}
_SPECIES_CODE = {"p": "1-H-1", "d": "1-H-2", "t": "1-H-3", "4He": "2-HE-4"}
UNITS_DA = {"ANG": "ADEG", "DATA": "B/SR", "DATA-ERR": "B/SR"}
UNITS_DE = {"ANG": "ADEG", "DATA": "B/SR/MEVA", "DATA-ERR": "B/SR/MEVA", "E": "MEV/A", "E-ERR": "MEV/A"}
E1_TOP_KEYS = frozenset({
    "acquisition_id", "acquisition_sha256", "attribution", "citation", "energy_definition", "entry",
    "entry_dates", "header_quotes", "licence", "not_a_clinical_claim", "parser_file", "parser_sha256",
    "reader", "role", "schema", "second_read", "status", "tables", "worker_attestation"})  # fmt: skip
ROW_KEYS = frozenset({"angle_deg", "angle_text", "angle_unc_deg", "e_mev_u", "e_text", "e_err_mev_u",
                      "e_err_text", "value", "unc", "value_text", "unc_text"})  # fmt: skip
TABLE_KEYS = frozenset({"subentry", "projectile", "quantity", "target", "species", "reaction", "units",
                        "declared_rows", "rows"})  # fmt: skip
META_KEYS = ("reaction", "units", "quantity", "projectile", "target", "species", "declared_rows")
FLOAT_FIELDS = ("value", "unc", "e_err_mev_u", "angle_unc_deg")
TEXT_FIELDS = ("angle_text", "e_text", "e_err_text", "value_text", "unc_text")


def _expected_tables() -> dict[str, dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}
    for tgt, ids in _DA_IDS.items():
        for n, sp in zip(ids, ("p", "d", "t", "4He"), strict=True):
            out[f"O2170{n:03d}"] = {"target": TARGET_E1[tgt], "species": sp, "kind": "DA", "rows": 20}
    for tgt, ids in _DE_IDS.items():
        for n, sp in zip(ids, ("p", "d", "t", "4He"), strict=True):
            out[f"O2170{n:03d}"] = {"target": TARGET_E1[tgt], "species": sp, "kind": "DA/DE",
                                    "rows": _DE_ROWS[n]}  # fmt: skip
    return out


EXPECTED = _expected_tables()


class DefectStop(Exception):
    """A-11 (6) / A-14 (6) DEFECT STOP: the frozen procedure cannot be executed as written."""


def refuse(msg: str) -> SystemExit:
    print(f"refused: {msg}", file=sys.stderr)
    return SystemExit(2)


# --- strict JSON, git, time --------------------------------------------------------------------
def _finite_or_none(x: Any) -> Any:
    if isinstance(x, dict):
        return {str(k): _finite_or_none(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_finite_or_none(v) for v in x]
    if isinstance(x, float) and not math.isfinite(x):
        return None
    return x


def dumps(obj: Any) -> str:
    return json.dumps(_finite_or_none(obj), indent=2, sort_keys=True, allow_nan=False) + "\n"


def utc_now() -> str:
    return datetime.now(UTC).isoformat(timespec="seconds").replace("+00:00", "Z")


def _git(*args: str) -> str:
    r = subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=False)
    if r.returncode != 0:
        raise refuse(f"git {' '.join(args)} failed: {r.stderr.strip()}")
    return r.stdout


def _allowed_dirty(path: str) -> bool:
    """Clarification 3 (c): exactly the three outputs of (5)(iii) and the hold-disposition record; a
    dirty ``b2-a14/data/**`` input is a refusal."""
    return path in {f"{A14_REL}/{n}" for n in OUTPUT_NAMES} or path == C3.HOLD_DISPOSITION_REL


def tree_state() -> dict[str, Any]:
    """code_sha, src/ionmc tree id and the dirty paths outside the A-14 record set (patched in tests)."""
    fields = _git("status", "--porcelain=v1", "-z", "--untracked-files=all").split("\0")
    dirty: list[str] = []
    i = 0
    while i < len(fields):
        f = fields[i]
        i += 1
        if len(f) < 4:
            continue
        xy, path = f[:2], f[3:]
        if "R" in xy or "C" in xy:
            i += 1
        if not _allowed_dirty(path):
            dirty.append(path)
    return {"code_sha": _git("rev-parse", "HEAD").strip(),
            "src_ionmc_tree": _git("rev-parse", "HEAD:src/ionmc").strip(), "dirty": dirty}  # fmt: skip


def require_clean() -> dict[str, Any]:
    st = tree_state()
    if st["dirty"]:
        raise refuse(f"working tree not clean outside the A-14 record set: {sorted(st['dirty'])[:5]}")
    return st


def _read_json(path: Path, what: str) -> Any:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as e:
        raise refuse(f"cannot read {what} {path}: {e}") from None


# --- model values (C7, clarification 1 (f) and its correction) ---------------------------------
def _node_map(doc: Any, name: str, with_target: bool) -> dict[str, dict[str, Any]]:
    if not isinstance(doc, dict) or not isinstance(doc.get("report_only_12C"), list):
        raise refuse(f"{name}: report_only_12C is not a list")
    out: dict[str, dict[str, Any]] = {}
    for e in doc["report_only_12C"]:
        node = e.get("node") if isinstance(e, dict) else None
        if node not in NODES:
            raise refuse(f"{name}: unexpected node {node!r}")
        if node in out:
            raise refuse(f"{name}: duplicate node {node}")
        out[node] = e
    if set(out) != set(NODES):
        raise refuse(f"{name}: node set {sorted(out)} != {sorted(NODES)}")
    if with_target:
        for node, e in out.items():
            if e.get("target") != NODES[node] or e.get("energy_mev_u") != E0:
                raise refuse(f"{name}: node {node} target/energy_mev_u inconsistent")
    return out


def _opt_float(v: Any, what: str) -> float | None:
    if v is None:
        return None
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(float(v)):
        raise refuse(f"model value {what} is not a finite number or null")
    return float(v)


def load_model_values(d1: Path, d2: Path) -> dict[str, dict[str, Any]]:
    """Model values per target (H, C, O): ``R`` (D1) and ``theta_rms_deg``, ``n_theta`` (D2); None means
    NOT_EVALUABLE for that node.  Refuses on a pin mismatch, a node-set problem, a t_mid mismatch or an
    absent model field.  Never recomputes anything."""
    raw1, raw2 = d1.read_bytes(), d2.read_bytes()
    if sha256_bytes(raw1) != D1_SHA:
        raise refuse("d1.json sha256 differs from the C7 pin")
    if sha256_bytes(raw2) != D2_SHA:
        raise refuse("d2.json sha256 differs from the C7 pin")
    n1 = _node_map(json.loads(raw1), "d1.json", True)
    n2 = _node_map(json.loads(raw2), "d2.json", False)
    t_mid = t_mid_mev_per_u(E0)
    out: dict[str, dict[str, Any]] = {}
    for node, tgt in NODES.items():
        e1, e2 = n1[node], n2[node]
        tm = e2.get("t_mid_mev_u")
        if not isinstance(tm, (int, float)) or abs(float(tm) - t_mid) > MODEL_T_TOL:
            raise refuse(f"d2.json: t_mid_mev_u of {node} differs from t_mid_mev_per_u({E0})")
        a1, a2 = e1.get("above_t_mid"), e2.get("theta_rms_model_above_t_mid")
        if not isinstance(a1, dict) or "model_R" not in a1:
            raise refuse(f"d1.json: above_t_mid.model_R absent at {node}")
        if not isinstance(a2, dict) or "theta_rms_deg" not in a2 or "n" not in a2:
            raise refuse(f"d2.json: theta_rms_model_above_t_mid.theta_rms_deg / n absent at {node}")
        out[tgt] = {"node": node, "R": _opt_float(a1["model_R"], f"{node} model_R"),
                    "theta_rms_deg": _opt_float(a2["theta_rms_deg"], f"{node} theta_rms_deg"),
                    "n_theta": a2["n"], "model_alpha": a1.get("model_alpha"),
                    "model_p": a1.get("model_p"), "t_mid_mev_u": float(tm)}  # fmt: skip
    return out


# --- energy integral (C3, C8) ------------------------------------------------------------------
def _points(rows: Sequence[Mapping[str, Any]]) -> list[tuple[float, float, float]]:
    pts = sorted((float(r["e_mev_u"]), float(r["value"]), abs(float(r["unc"]))) for r in rows)
    for e, f, u in pts:
        if not (math.isfinite(e) and math.isfinite(f) and math.isfinite(u)):
            raise DefectStop("non-finite spectrum value")
    for a, b in zip(pts, pts[1:], strict=False):
        if a[0] == b[0]:
            raise DefectStop(f"duplicated energy centre {a[0]}")
    return pts


def _lerp(x: float, x0: float, y0: float, x1: float, y1: float) -> float:
    return y0 + (y1 - y0) * (x - x0) / (x1 - x0)


def _knots(rows: Sequence[Mapping[str, Any]], t_mid: float) -> tuple[list[tuple[float, float, float]], list[str]]:
    """C3: knots (E, f, e) from T_mid (f, e linearly interpolated between the nearest centres
    E_a < T_mid <= E_b) to the last centre; no extrapolation."""
    pts = _points(rows)
    above = [p for p in pts if p[0] >= t_mid]
    below = [p for p in pts if p[0] < t_mid]
    if not above:
        return [], ["no_point_above_t_mid"]
    flags: list[str] = []
    if not below:
        return above, ["no_point_below_t_mid"]
    a, b = below[-1], above[0]
    if not a[0] < t_mid <= b[0]:
        raise DefectStop("C3 bracket inconsistent with the tabulated grid")
    if b[0] == t_mid:
        return above, flags
    return [(t_mid, _lerp(t_mid, a[0], a[1], b[0], b[1]), _lerp(t_mid, a[0], a[2], b[0], b[2]))] + above, flags


def _trap(knots: Sequence[tuple[float, float, float]]) -> tuple[float, float]:
    i = u = 0.0
    for (e0, f0, s0), (e1, f1, s1) in zip(knots, knots[1:], strict=False):
        h = 0.5 * (e1 - e0)
        i += h * (f0 + f1)
        u += h * (s0 + s1)
    return i, u


def energy_integral(rows: Sequence[Mapping[str, Any]], t_mid: float) -> dict[str, Any]:
    """C3 trapezoid above T_mid (b/sr per angle) and C8 u = sum w_k e_k (fully correlated in energy)."""
    knots, flags = _knots(rows, t_mid)
    if not knots:
        return {"I": 0.0, "u": 0.0, "flags": flags}
    i, u = _trap(knots)
    return {"I": i, "u": u, "flags": flags}


def energy_integral_above(rows: Sequence[Mapping[str, Any]], t_mid: float, e_cut: float) -> float:
    """Report-only (C6): the part of the C3 trapezoid above ``e_cut`` (linear interpolation at the cut)."""
    knots, _ = _knots(rows, t_mid)
    kept = [k for k in knots if k[0] > e_cut]
    if not kept:
        return 0.0
    before = [k for k in knots if k[0] <= e_cut]
    if before:
        a, b = before[-1], kept[0]
        kept = [(e_cut, _lerp(e_cut, a[0], a[1], b[0], b[1]), _lerp(e_cut, a[0], a[2], b[0], b[2]))] + kept
    return _trap(kept)[0]


def energy_integral_hist(rows: Sequence[Mapping[str, Any]], t_mid: float) -> dict[str, Any]:
    """C3 sensitivity (never gating): bins [5k + 5, 5k + 10) MeV/u, missing bins 0, the bin containing
    T_mid weighted (hi - T_mid)/5; bins entirely below T_mid are dropped."""
    seen: dict[int, tuple[float, float]] = {}
    for e, f, u in _points(rows):
        k = math.floor((e - 5.0) / BIN_MEV)
        if k in seen:
            raise DefectStop(f"two centres in histogram bin {k}")
        seen[k] = (f, u)
    i = u_tot = 0.0
    for k, (f, u) in seen.items():
        lo, hi = BIN_MEV * k + 5.0, BIN_MEV * k + 10.0
        if hi <= t_mid:
            continue
        w = (hi - t_mid) / BIN_MEV if lo < t_mid else 1.0
        i += BIN_MEV * w * f
        u_tot += BIN_MEV * w * u
    return {"I": i, "u": u_tot, "flags": []}


# --- C4, C10 -----------------------------------------------------------------------------------
Key = tuple[str, str]  # (target, species) with the node target H / C / O
RowMap = Mapping[Key, Sequence[Mapping[str, Any]]]


def _by_angle(rows: Sequence[Mapping[str, Any]]) -> dict[float, list[Mapping[str, Any]]]:
    out: dict[float, list[Mapping[str, Any]]] = {}
    for r in rows:
        out.setdefault(float(r["angle_deg"]), []).append(r)
    return out


def _da_map(rows: Sequence[Mapping[str, Any]]) -> dict[float, Mapping[str, Any]]:
    out: dict[float, Mapping[str, Any]] = {}
    for r in rows:
        a = float(r["angle_deg"])
        if a in out:
            raise DefectStop(f"duplicated DA angle {a}")
        out[a] = r
    return out


def in_window(angle: float) -> bool:
    return bool(S1_WINDOW_DEG[0] <= angle <= S1_WINDOW_DEG[1])


def c4_angles(ddx_rows: RowMap, da_rows: RowMap) -> tuple[set[tuple[str, str, float]], list[dict[str, Any]]]:
    """C4: (target, species, angle) with a web DA value < 0 OR any DDX DATA-ERR < 0 at that angle, over
    every tabulated angle; plus the report-only list of angles where exactly one condition holds."""
    c4: set[tuple[str, str, float]] = set()
    single: list[dict[str, Any]] = []
    for key in sorted(set(ddx_rows) | set(da_rows)):
        da = _da_map(da_rows.get(key, []))
        ddx = _by_angle(ddx_rows.get(key, []))
        for a in sorted(set(da) | set(ddx)):
            c_da = a in da and float(da[a]["value"]) < 0.0
            c_err = any(float(r["unc"]) < 0.0 for r in ddx.get(a, []))
            if c_da or c_err:
                c4.add((key[0], key[1], a))
            if c_da != c_err:
                single.append({"target": key[0], "species": key[1], "angle_deg": a,
                               "da_negative": c_da, "ddx_error_negative": c_err})  # fmt: skip
    return c4, single


def c4_substitution(da_row: Mapping[str, Any]) -> dict[str, Any]:
    """C4: I = 0 and u = max(DA, 0) + |DATA-ERR| of the web DA row (b/sr)."""
    return {"I": 0.0, "u": max(float(da_row["value"]), 0.0) + abs(float(da_row["unc"])), "flags": ["c4"]}


def _q(sum_f: float, da: float) -> float | None:
    return BIN_MEV * sum_f / da if da != 0.0 else None  # signed (report-only at C4 angles)


def qa(ddx_rows: RowMap, da_rows: RowMap, c4: set[tuple[str, str, float]]) -> dict[str, dict[str, Any]]:
    """C10 per target: q_s(theta) = 5 sum_k f_k / DA_s(theta) over every tabulated angle (report-only
    outside the gate), QA-1 (0.70-1.10 at every non-C4 window angle) and QA-2 (|q - 1| <= 0.10 at 4, 7,
    9, 11 deg for p and 4He, and for q_Z1 of p + d + t); failures make the discriminator NOT_EVALUABLE."""
    out: dict[str, dict[str, Any]] = {}
    for tgt in sorted({k[0] for k in set(ddx_rows) | set(da_rows)}):
        sums: dict[str, dict[float, float]] = {}
        das: dict[str, dict[float, float]] = {}
        for s in ALL_SPECIES:
            sums[s] = {a: sum(float(r["value"]) for r in rs)
                       for a, rs in _by_angle(ddx_rows.get((tgt, s), [])).items()}  # fmt: skip
            das[s] = {a: float(r["value"]) for a, r in _da_map(da_rows.get((tgt, s), [])).items()}
        q: dict[str, dict[float, float | None]] = {}
        for s in ALL_SPECIES:
            q[s] = {a: _q(sums[s].get(a, 0.0), das[s][a]) if a in das[s] else None
                    for a in sorted(set(sums[s]) | set(das[s]))}  # fmt: skip
        z1_angles = sorted(set.intersection(*(set(q[s]) for s in D2_SPECIES)))
        q_z1 = {a: _q(sum(sums[s].get(a, 0.0) for s in D2_SPECIES), sum(das[s].get(a, 0.0) for s in D2_SPECIES))
                if all(a in das[s] for s in D2_SPECIES) else None for a in z1_angles}  # fmt: skip
        qa1: dict[str, dict[str, Any]] = {}
        for s in ALL_SPECIES:
            fails = []
            for a, v in q[s].items():
                if in_window(a) and (tgt, s, a) not in c4 and (v is None or not QA1_BAND[0] <= v <= QA1_BAND[1]):
                    fails.append({"angle_deg": a, "q": v})
            if not q[s]:
                fails.append({"angle_deg": None, "q": None})
            qa1[s] = {"pass": not fails, "failures": fails}
        qa2: dict[str, dict[str, Any]] = {}
        for s, series in (("p", q["p"]), ("4He", q["4He"]), ("Z1", q_z1)):
            fails = []
            for a in QA2_ANGLES:
                v = series.get(a)
                c4_here = (tgt, s, a) in c4 if s != "Z1" else any((tgt, z, a) in c4 for z in D2_SPECIES)
                # clarification 3 (e): a C4 angle among 4, 7, 9, 11 deg is a QA-2 failure (q undefined)
                if c4_here or v is None or abs(v - 1.0) > QA2_TOL:
                    fails.append({"angle_deg": a, "q": v, "c4": c4_here})
            qa2[s] = {"pass": not fails, "failures": fails}
        d1_ok = all(qa1[s]["pass"] for s in D1_SPECIES) and qa2["p"]["pass"] and qa2["4He"]["pass"]
        d2_ok = all(qa1[s]["pass"] for s in D2_SPECIES) and qa2["Z1"]["pass"]
        out[tgt] = {"q": {s: {f"{a:g}": v for a, v in q[s].items()} for s in ALL_SPECIES},
                    "q_z1": {f"{a:g}": v for a, v in q_z1.items()}, "qa1": qa1, "qa2": qa2,
                    "d1_ok": d1_ok, "d2_ok": d2_ok}  # fmt: skip
    return out


# --- per-angle integrals, D1, D2 ---------------------------------------------------------------
def angle_integrals(tgt: str, sp: str, ddx_rows: RowMap, da_rows: RowMap,
                    c4: set[tuple[str, str, float]], t_mid: float, rule: str = "trapezoid"
                    ) -> dict[float, dict[str, Any]] | None:  # fmt: skip
    """I(theta), u(theta) [b/sr] at every window angle of the species (C2); C4 angles carry the C4
    substitution.  None if a C4 angle has no web DA row (node NOT_EVALUABLE for that species)."""
    ddx = _by_angle(ddx_rows.get((tgt, sp), []))
    da = _da_map(da_rows.get((tgt, sp), []))
    angles = sorted({a for a in ddx if in_window(a)} | {a for (t, s, a) in c4 if t == tgt and s == sp and in_window(a)})
    out: dict[float, dict[str, Any]] = {}
    for a in angles:
        if (tgt, sp, a) in c4:
            if a not in da:
                return None
            out[a] = c4_substitution(da[a])
            continue
        res = energy_integral(ddx[a], t_mid) if rule == "trapezoid" else energy_integral_hist(ddx[a], t_mid)
        if not (math.isfinite(res["I"]) and math.isfinite(res["u"])):
            raise DefectStop("non-finite energy integral")
        if res["I"] < 0.0:
            raise DefectStop(f"negative energy integral outside C4 at {tgt} {sp} {a}")
        out[a] = res
    return out


def _win_rows(per: Mapping[float, Mapping[str, Any]]) -> list[dict[str, float]]:
    return [{"angle_deg": a, "value": v["I"], "unc": v["u"]} for a, v in sorted(per.items())]


def _per_angle_list(per: Mapping[float, Mapping[str, Any]]) -> list[dict[str, Any]]:
    """Clarification 3 (j): {angle, I, u, flags, c4} per angle for the record."""
    return [{"angle_deg": a, "I": v["I"], "u": v["u"], "flags": list(v["flags"]), "c4": "c4" in v["flags"]}
            for a, v in sorted(per.items())]  # fmt: skip


def _flag_union(*pers: Mapping[float, Mapping[str, Any]]) -> list[str]:
    return sorted({f for per in pers for v in per.values() for f in v["flags"]})


def _nodata(reason: str, **kw: Any) -> dict[str, Any]:
    return {"evaluable": False, "reason": reason, **kw}


def _ro(fn: Any, *args: Any) -> Any:
    """Clarification 3 (d): a report-only computation never gates; a failure is ``not_computable``."""
    try:
        return fn(*args)
    except (DefectStop, ArithmeticError, ValueError, KeyError, TypeError) as e:
        return {"evaluable": False, "not_computable": f"{type(e).__name__}: {e}"}


def _d1_stat(tgt: str, ddx: RowMap, da: RowMap, c4: set[tuple[str, str, float]], t_mid: float,
             rule: str) -> dict[str, Any]:  # fmt: skip
    sig: dict[str, dict[str, Any]] = {}
    pers: dict[str, dict[float, dict[str, Any]]] = {}
    for s in D1_SPECIES:
        per = angle_integrals(tgt, s, ddx, da, c4, t_mid, rule)
        if per is None:
            return _nodata("c4_angle_without_web_da", species=s)
        w = data_window_sigma(_win_rows(per))
        if not w["evaluable"]:
            return _nodata("fewer_than_2_angles", species=s, n_angles=w["n_angles"])
        sig[s], pers[s] = w, per
    sp_, sa = sig["p"]["sigma_mb"], sig["4He"]["sigma_mb"]
    if not (math.isfinite(sp_) and math.isfinite(sa)) or sp_ <= 0.0 or sa <= 0.0:
        return _nodata("x_nonpositive_or_nonfinite", sigma_p_mb=sp_, sigma_4he_mb=sa)
    x = sa / sp_
    ra, rp = sig["4He"]["unc_mb"] / sa, sig["p"]["unc_mb"] / sp_
    u_rel = math.hypot(ra, rp)
    if not (math.isfinite(x) and math.isfinite(u_rel)):
        return _nodata("x_nonpositive_or_nonfinite")
    return {"evaluable": True, "x": x, "u_rel": u_rel, "u_rel_linear_species": ra + rp,
            "sigma_p_mb": sp_, "sigma_4he_mb": sa, "u_p_mb": sig["p"]["unc_mb"],
            "u_4he_mb": sig["4He"]["unc_mb"], "n_angles_p": sig["p"]["n_angles"],
            "n_angles_4he": sig["4He"]["n_angles"], "flags": _flag_union(*pers.values()),
            "per_angle": {s: _per_angle_list(pers[s]) for s in D1_SPECIES}}  # fmt: skip


def _d2_stat(tgt: str, ddx: RowMap, da: RowMap, c4: set[tuple[str, str, float]], t_mid: float,
             rule: str) -> dict[str, Any]:  # fmt: skip
    per: dict[str, dict[float, dict[str, Any]]] = {}
    for s in D2_SPECIES:
        p = angle_integrals(tgt, s, ddx, da, c4, t_mid, rule)
        if p is None:
            return _nodata("c4_angle_without_web_da", species=s)
        per[s] = p
    common = sorted(set(per["p"]) & set(per["d"]) & set(per["t"]))
    if len(common) < 4:
        return _nodata("fewer_than_4_common_angles", n_angles=len(common))
    rows = [{"species": s, "angle_deg": a, "value": per[s][a]["I"], "unc": per[s][a]["u"]}
            for s in D2_SPECIES for a in common]  # fmt: skip
    if not any(sum(per[s][a]["I"] for s in D2_SPECIES) > 0.0 for a in common):
        return _nodata("x_nonpositive_or_nonfinite")
    r = theta_rms_data_rows(rows)
    if not r["evaluable"] or not math.isfinite(r["theta_rms_deg"]) or r["theta_rms_deg"] <= 0.0 \
            or not math.isfinite(r["u_rel"]):  # fmt: skip
        return _nodata("x_nonpositive_or_nonfinite")
    # C8 report-only: linear sum of the species uncertainties at each angle (the frozen helper with one
    # row per species at zero value and zero uncertainty for d and t, p carrying u_p + u_d + u_t)
    lin_rows = [{"species": "p", "angle_deg": a, "value": per["p"][a]["I"],
                 "unc": sum(per[s][a]["u"] for s in D2_SPECIES)} for a in common]  # fmt: skip
    for s in ("d", "t"):
        lin_rows += [{"species": s, "angle_deg": a, "value": per[s][a]["I"], "unc": 0.0} for a in common]
    lin = _ro(theta_rms_data_rows, lin_rows)
    y_zero = [a for a in common if sum(per[s][a]["I"] for s in D2_SPECIES) == 0.0]  # m11: FD step floor
    return {"evaluable": True, "x": r["theta_rms_deg"], "u_rel": r["u_rel"],
            "u_rel_linear_species": lin.get("u_rel") if lin.get("evaluable") else None,
            "angles_deg": r["angles_deg"], "n_angles": r["n_angles"], "y_zero_angles": y_zero,
            "flags": _flag_union(*per.values()),
            "per_angle": {s: _per_angle_list(per[s]) for s in D2_SPECIES}}  # fmt: skip


def _grade(stat: Mapping[str, Any], m: float, a: float, one_sided_below: bool) -> dict[str, Any]:
    dv = deviation(m, float(stat["x"]), float(stat["u_rel"]), a, one_sided_below=one_sided_below)
    return {k: dv[k] for k in ("m", "x", "u_rel", "a", "d", "threshold", "deviates", "one_sided_below")}


def _node_common(tgt: str, kind: str, model: float | None, qa_ok: bool, qa_res: Mapping[str, Any]
                 ) -> dict[str, Any]:  # fmt: skip
    return {"node": NODE_OF[tgt], "target": tgt, "kind": kind, "model_value": model,
            "evaluable": False, "deviates": False, "qa": qa_res, "qa_ok": qa_ok}  # fmt: skip


def _tail_fraction(tgt: str, sp: str, ddx: RowMap, da: RowMap, c4: set[tuple[str, str, float]],
                   t_mid: float) -> float | None:  # fmt: skip
    """C6 (report-only): window-sigma ratio of the above-250 MeV/u integral to the total."""
    per = angle_integrals(tgt, sp, ddx, da, c4, t_mid)
    if per is None:
        return None
    rows250 = []
    by = _by_angle(ddx.get((tgt, sp), []))
    for a, v in sorted(per.items()):
        i250 = 0.0 if "c4" in v["flags"] else energy_integral_above(by[a], t_mid, TAIL_CUT)
        rows250.append({"angle_deg": a, "value": i250, "unc": 0.0})
    tot, hi = data_window_sigma(_win_rows(per)), data_window_sigma(rows250)
    if not tot["evaluable"] or not hi["evaluable"] or tot["sigma_mb"] <= 0.0:
        return None
    return float(hi["sigma_mb"] / tot["sigma_mb"])


def _report_only_block(node: dict[str, Any], stat_fn: Any, tgt: str, ddx: RowMap, da: RowMap,
                       c4: set[tuple[str, str, float]], model_value: float, a: float, one_sided: bool,
                       species: Sequence[str]) -> None:  # fmt: skip
    """Histogram rule, E0 = 95 MeV/u sensitivity, tail fraction (clarification 3 (d): never gating)."""
    t_mid = t_mid_mev_per_u(E0)
    hist = _ro(stat_fn, tgt, ddx, da, c4, t_mid, "histogram")
    if hist.get("evaluable"):
        hist = dict(hist, **_grade(hist, model_value, a, one_sided))
        node["rule_sensitive"] = bool(hist["deviates"] != node["deviates"])
    else:
        node["rule_sensitive"] = None  # not evaluable under the histogram rule
    node["histogram"] = hist
    t95 = t_mid_mev_per_u(E0_HEADER)
    s95 = _ro(stat_fn, tgt, ddx, da, c4, t95, "trapezoid")
    if s95.get("evaluable"):
        s95 = dict(s95, **_grade(s95, model_value, a, one_sided))
    node["sensitivity_e0_95"] = dict(s95, t_mid_mev_u=t95)
    node["tail_fraction_above_250"] = {
        s: (lambda r: r if isinstance(r, float | type(None)) else {"not_computable": r["not_computable"]})(
            _ro(_tail_fraction, tgt, s, ddx, da, c4, t_mid)) for s in species}  # fmt: skip


def d1_node(tgt: str, ddx: RowMap, da: RowMap, c4: set[tuple[str, str, float]],
            qa_res: Mapping[str, Any], model: Mapping[str, Any]) -> dict[str, Any]:  # fmt: skip
    """D1 at one node: x = sigma_4He/sigma_p above T_mid (C3/C8), against m = model_R with
    a = allowance('build_z_12', 'C'); histogram-rule sensitivity and ``rule_sensitive``."""
    t_mid = t_mid_mev_per_u(E0)
    node = _node_common(tgt, "D1", model["R"], bool(qa_res["d1_ok"]), qa_res)
    node["model_info"] = {"model_alpha": model["model_alpha"], "model_p": model["model_p"]}
    if model["R"] is None:
        node["reason"] = "model_value_null"
        return node
    if not qa_res["d1_ok"]:
        node["reason"] = "qa_failure"
        return node
    stat = _d1_stat(tgt, ddx, da, c4, t_mid, "trapezoid")
    node.update({k: v for k, v in stat.items() if k not in ("evaluable",)})
    if not stat["evaluable"]:
        return node
    a = allowance("build_z_12", "C")
    node.update(_grade(stat, model["R"], a, False))
    node["evaluable"] = True
    _report_only_block(node, _d1_stat, tgt, ddx, da, c4, model["R"], a, False, D1_SPECIES)
    return node


def d2_node(tgt: str, ddx: RowMap, da: RowMap, c4: set[tuple[str, str, float]],
            qa_res: Mapping[str, Any], model: Mapping[str, Any]) -> dict[str, Any]:  # fmt: skip
    """D2 at one node: x = theta_rms,win of Z = 1 above T_mid, against m = theta_rms_model_above_t_mid
    with a = allowance('lat_frag', 'C'), one-sided below; histogram sensitivity."""
    t_mid = t_mid_mev_per_u(E0)
    node = _node_common(tgt, "D2", model["theta_rms_deg"], bool(qa_res["d2_ok"]), qa_res)
    node["model_info"] = {"n": model["n_theta"]}
    if model["theta_rms_deg"] is None:
        node["reason"] = "model_value_null"
        return node
    if not qa_res["d2_ok"]:
        node["reason"] = "qa_failure"
        return node
    stat = _d2_stat(tgt, ddx, da, c4, t_mid, "trapezoid")
    node.update({k: v for k, v in stat.items() if k not in ("evaluable",)})
    if not stat["evaluable"]:
        return node
    a = allowance("lat_frag", "C")
    node.update(_grade(stat, model["theta_rms_deg"], a, True))
    node["evaluable"] = True
    _report_only_block(node, _d2_stat, tgt, ddx, da, c4, model["theta_rms_deg"], a, True, D2_SPECIES)
    return node


# --- outcomes ----------------------------------------------------------------------------------
H5_READING = {"NOT_FIRED": "H5 alone is admissible", "FIRED": "both FIRED: corrected together",
              "NOT_EVALUABLE": "deferred"}  # fmt: skip


def outcomes(d1_nodes: Sequence[Mapping[str, Any]], d2_nodes: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    """Per (hypothesis, projectile) outcomes, hypothesis status via ``hypothesis_status`` (12C only;
    4He and 16O NOT_EVALUABLE) and the C11 per-projectile H5 reading."""
    ne = {"outcome": "NOT_EVALUABLE", "reason": "no 95 MeV/u-class data (A-14 (1))"}
    per = {"H1": {"C": outcome(d1_nodes), "He": dict(ne), "O": dict(ne)},
           "H2": {"C": outcome(d2_nodes), "He": dict(ne), "O": dict(ne)}}  # fmt: skip
    status = {h: hypothesis_status(per[h]) for h in per}
    h2c = per["H2"]["C"]["outcome"]
    h5 = {"C": H5_READING[h2c], "He": "DEFERRED", "O": "DEFERRED"}
    return {"per_hypothesis_projectile": per, "hypothesis_status": status, "scope": SCOPE,
            "h5_reading_c11": h5}  # fmt: skip


# --- E1 -----------------------------------------------------------------------------------------
def _has_key(obj: Any, name: str) -> bool:
    if isinstance(obj, dict):
        return name in obj or any(_has_key(v, name) for v in obj.values())
    if isinstance(obj, list):
        return any(_has_key(v, name) for v in obj)
    return False


def validate_e1(doc: Any, main: bool = False) -> list[str]:
    """Schema, consumed-id set (exactly), unit literals, reaction strings, declared row counts, field
    types; ``main`` (the committed E1.json, not the reader files) also requires the A-14 (2) attribution
    and citation (clarification 3 (k))."""
    if not isinstance(doc, dict):
        return ["E1 is not a JSON object"]
    p: list[str] = []
    if set(doc) != E1_TOP_KEYS:
        p.append(f"E1 top-level keys differ: {sorted(set(doc) ^ E1_TOP_KEYS)}")
    if doc.get("schema") != E1_SCHEMA:
        p.append("schema")
    if doc.get("entry") != "O2170" or doc.get("role") != "evaluation" or doc.get("licence") != "CC-BY-4.0":
        p.append("entry/role/licence")
    if doc.get("acquisition_id") != E1_ACQ_ID or doc.get("acquisition_sha256") != E1_ACQ_SHA:
        p.append("acquisition id/sha256 differ from A-14 (2)")
    if doc.get("not_a_clinical_claim") is not True:
        p.append("not_a_clinical_claim")
    if _has_key(doc, "source"):
        p.append("a key named source")
    wa = doc.get("worker_attestation")
    if not (isinstance(wa, dict) and set(wa) == {"model", "paths_read", "statement", "utc"}
            and isinstance(wa["paths_read"], list) and wa["paths_read"]
            and isinstance(wa["statement"], str) and wa["statement"]):  # fmt: skip
        p.append("worker attestation missing or malformed")
    if main and (doc.get("attribution") != ATTRIBUTION or doc.get("citation") != CITATION):
        p.append("attribution/citation differ from the A-14 (2) text (clarification 3 (k))")
    tables = doc.get("tables")
    if not isinstance(tables, list):
        return [*p, "tables is not a list"]
    ids = [t.get("subentry") if isinstance(t, dict) else None for t in tables]
    if len(ids) != len(set(ids)) or set(ids) != set(EXPECTED):
        p.append(f"consumed-id set differs from A-14 (8)(a): {sorted(map(str, set(ids) ^ set(EXPECTED)))}")
        return p
    for t in tables:
        sid, ex = t["subentry"], EXPECTED[t["subentry"]]
        if set(t) != TABLE_KEYS:
            p.append(f"{sid}: table keys")
            continue
        de = ex["kind"] == "DA/DE"
        want = {"projectile": "12C", "target": ex["target"], "species": ex["species"],
                "quantity": "d2sigma_dOmega_dE" if de else "dsigma_dOmega",
                "units": UNITS_DE if de else UNITS_DA, "declared_rows": ex["rows"],
                "reaction": f"(6-C-12(6-C-12,X){_SPECIES_CODE[ex['species']]},,{ex['kind']})"
                if ex["target"] == "12C" else
                f"({_TARGET_CODE[ex['target']]}(6-C-12,X){_SPECIES_CODE[ex['species']]},,{ex['kind']})"}  # fmt: skip
        for k, v in want.items():
            if t[k] != v:
                p.append(f"{sid}: {k} is {t[k]!r}, expected {v!r}")
        if not isinstance(t["rows"], list) or len(t["rows"]) != ex["rows"]:
            p.append(f"{sid}: row count")
            continue
        for r in t["rows"]:
            if not isinstance(r, dict) or set(r) != ROW_KEYS:
                p.append(f"{sid}: row keys")
                break
            if de != (r["e_mev_u"] is not None) or (not de and r["e_mev_u"] is not None):
                p.append(f"{sid}: e_mev_u presence")
                break
            if r["angle_unc_deg"] is not None and not de:
                p.append(f"{sid}: DA angle_unc_deg must be null")
                break
            nums = ("value", "unc", "angle_deg") + (("e_mev_u",) if de else ())
            if not all(isinstance(r[k], int | float) and not isinstance(r[k], bool) for k in nums) or not all(
                isinstance(r[k], str) for k in ("angle_text", "value_text", "unc_text")
            ):
                p.append(f"{sid}: row field types")
                break
    return p


def _row_identity(doc: Mapping[str, Any]) -> dict[tuple[Any, ...], Mapping[str, Any]]:
    out: dict[tuple[Any, ...], Mapping[str, Any]] = {}
    for t in doc["tables"]:
        for r in t["rows"]:
            key = (t["subentry"], t["target"], t["species"], t["quantity"], r["angle_deg"], r["e_mev_u"])
            if key in out:
                raise DefectStop(f"duplicate row identity {key}")
            out[key] = r
    return out


def identity_compare(a: Mapping[str, Any], b: Mapping[str, Any]) -> dict[str, Any]:
    """C9 full-row identity of reader A against reader B (the logic of compare_e1.py, re-run)."""
    problems: list[str] = []
    for d, name in ((a, "A"), (b, "B")):
        problems += [f"reader {name}: {x}" for x in validate_e1(d)]
        if d.get("reader") != name:
            problems.append(f"reader {name}: reader field is {d.get('reader')!r}")
    if problems:
        return {"verdict": "DISAGREE", "problems": problems, "n_only_in_a": None, "n_only_in_b": None,
                "n_mismatches": None, "metadata_mismatches": [], "rows": None}  # fmt: skip
    ta = {t["subentry"]: t for t in a["tables"]}
    tb = {t["subentry"]: t for t in b["tables"]}
    meta = [(s, k) for s in sorted(ta) for k in META_KEYS if ta[s].get(k) != tb[s].get(k)]
    ra, rb = _row_identity(a), _row_identity(b)
    only_a, only_b = set(ra) - set(rb), set(rb) - set(ra)
    mism = [(k, f) for k in sorted(set(ra) & set(rb), key=repr) for f in FLOAT_FIELDS + TEXT_FIELDS
            if ra[k].get(f) != rb[k].get(f)]  # fmt: skip
    if a.get("acquisition_sha256") != b.get("acquisition_sha256"):
        problems.append("acquisition sha256 differs")
    ok = not (problems or meta or only_a or only_b or mism)
    return {"verdict": "AGREE" if ok else "DISAGREE", "problems": problems, "metadata_mismatches": meta,
            "n_only_in_a": len(only_a), "n_only_in_b": len(only_b), "n_mismatches": len(mism),
            "rows": [len(ra), len(rb)]}  # fmt: skip


TOP_NOT_COMPARED = ("second_read", "status", "attribution", "citation")


def e1_problems(e1_path: Path, reader_a: Path, reader_b: Path) -> tuple[list[str], dict[str, Any]]:
    doc = _read_json(e1_path, "E1.json")
    problems = validate_e1(doc, main=True)
    ra = _read_json(reader_a, "reader A")
    try:
        ident = identity_compare(ra, _read_json(reader_b, "reader B"))
    except (DefectStop, KeyError, TypeError) as e:
        return [*problems, f"reader identity could not be computed: {e}"], {"verdict": "DISAGREE", "rows": None}
    if ident["verdict"] != "AGREE":
        problems.append(f"reader A/B identity is {ident['verdict']}: {ident['problems'][:3]}")
    if isinstance(doc, dict):
        sr = doc.get("second_read")
        if not isinstance(sr, dict) or sr.get("result") != "AGREE":
            problems.append("E1.second_read.result is not AGREE")
        if isinstance(ra, dict):
            if ra.get("tables") != doc.get("tables"):
                problems.append("E1.tables differ from reader A tables")
            top = {k for k in set(doc) | set(ra) if k not in TOP_NOT_COMPARED and k != "tables"}
            diff = sorted(k for k in top if doc.get(k) != ra.get(k))
            if diff:
                problems.append(f"E1 top-level fields differ from reader A: {diff}")
    return problems, ident


def scan_nonfinite(doc: Mapping[str, Any]) -> None:
    """Clarification 3 (h): a non-finite number in E1 is a transcription defect (DEFECT_STOP)."""
    for t in doc["tables"]:
        for r in t["rows"]:
            for k in ("value", "unc", "angle_deg", "e_mev_u"):
                v = r.get(k)
                if v is not None and not math.isfinite(float(v)):
                    raise DefectStop(f"non-finite {k} in {t['subentry']}")


def table_flags(doc: Mapping[str, Any]) -> dict[str, dict[str, Any]]:
    """Report-only, value-blind flags per table (clarification 3 (d), (g)): ``row_order_monotone``
    (abscissae only: DA angles strictly increasing; DA/DE angles non-decreasing and energies strictly
    increasing within an angle block) and ``hist_grid_consistent`` (every centre at 5k + 7.5 MeV/u within
    1e-6 and every E-ERR equal to 2.5; DA/DE only)."""
    out: dict[str, dict[str, Any]] = {}
    for t in doc["tables"]:
        rows = t["rows"]
        de = t["quantity"] == "d2sigma_dOmega_dE"
        mono = True
        for a, b in zip(rows, rows[1:], strict=False):
            if de:
                same = a["angle_deg"] == b["angle_deg"]
                mono = mono and (b["angle_deg"] >= a["angle_deg"]) and (not same or b["e_mev_u"] > a["e_mev_u"])
            else:
                mono = mono and b["angle_deg"] > a["angle_deg"]
        grid: bool | None = None
        if de:
            grid = all(abs((r["e_mev_u"] - 7.5) - 5.0 * round((r["e_mev_u"] - 7.5) / 5.0)) < 1e-6
                       and r["e_err_mev_u"] == 2.5 for r in rows)  # fmt: skip
        out[t["subentry"]] = {"row_order_monotone": mono, "hist_grid_consistent": grid}
    return out


def e1_data(doc: Mapping[str, Any]) -> tuple[dict[Key, list[Mapping[str, Any]]], dict[Key, list[Mapping[str, Any]]]]:
    """(ddx_rows, da_rows) keyed by (node target H/C/O, species)."""
    inv = {v: k for k, v in TARGET_E1.items()}
    ddx: dict[Key, list[Mapping[str, Any]]] = {}
    da: dict[Key, list[Mapping[str, Any]]] = {}
    for t in doc["tables"]:
        key = (inv[t["target"]], t["species"])
        (ddx if t["quantity"] == "d2sigma_dOmega_dE" else da)[key] = t["rows"]
    return ddx, da




# --- evaluate ----------------------------------------------------------------------------------
def _scripts_tree() -> str:
    return str(sha256_bytes(b"".join((ROOT / rel).read_bytes() for rel in sorted((SELF_REL, B2_SELF_REL)))))


def hashed_texts(plan: Path) -> dict[str, str]:
    """The five hashed texts of the (6) precondition (clarification 3 (a)), plus the A-13 constant of
    ``v3009_c3`` (patched in tests)."""
    return {"a11": rule_text_sha256(plan), "d5": d5_rule_text_sha256(plan), "a12": a12_rule_text_sha256(plan),
            "a12r": a12r_rule_text_sha256(plan), "a13": a13_rule_text_sha256(plan),
            "a13_expected": C3.A13_HASH_EXPECTED}  # fmt: skip


def _header(st: Mapping[str, Any], plan_text: str, extra: Mapping[str, Any]) -> dict[str, Any]:
    sec = plan_section_bytes(plan_text, A14_HEADING)
    return {"schema": SCHEMA, "section": SECTION, "code_sha": st["code_sha"],
            "src_ionmc_tree": st["src_ionmc_tree"], "scripts_tree": _scripts_tree(),
            "c3_script_sha256": sha256_bytes((HERE / "v3009_c3.py").read_bytes()), "utc": utc_now(),
            "a14_text_sha256": None if sec is None else sha256_bytes(sec), "seeds": [],
            "attribution": ATTRIBUTION, "footer": FOOTER, "not_a_clinical_claim": True, **extra}  # fmt: skip


def evaluate(e1_path: Path, d1: Path, d2: Path, plan: Path, triggers_b2: Path, out: Path,
             reader_a: Path = READER_A_DEFAULT, reader_b: Path = READER_B_DEFAULT) -> dict[str, Any]:
    st = require_clean()
    present = [n for n in OUTPUT_NAMES if (out / n).exists()]
    if present:  # clarification 3 (b): graded once, the first attempt is preserved
        raise refuse(f"{present} exist under {out} (write-once; a repeat needs a dated clarification)")
    plan_text = plan.read_text(encoding="utf-8")
    if plan_section_bytes(plan_text, A14_HEADING) is None:
        raise refuse("A-14 section not found exactly once in the plan")
    ht = hashed_texts(plan)
    want = dict(HASH_PINS, a13_expected=HASH_PINS["a13"])
    bad = sorted(k for k in want if ht.get(k) != want[k])
    if bad:
        raise refuse(f"hashed text precondition failed: {bad}")
    problems, ident = e1_problems(e1_path, reader_a, reader_b)
    if problems:
        raise refuse(f"E1 precondition failed: {problems[0]}")
    t_b2 = triggers_b2.read_bytes()
    tsha = sha256_bytes(t_b2)
    if tsha != TRIGGERS_B2_SHA:
        raise refuse("b2/triggers.json sha256 differs from the pin")
    trig = json.loads(t_b2)
    if trig.get("rule_text_sha256") != HASH_PINS["a11"]:
        raise refuse("b2/triggers.json rule_text_sha256 differs from the A-11 pin")
    if not str(trig.get("table_id", "")).startswith(TABLE_ID_PREFIX):
        raise refuse("b2/triggers.json table_id does not start with d882c587")
    model = load_model_values(d1, d2)
    e1_raw = e1_path.read_bytes()
    e1 = json.loads(e1_raw)
    pins = {"d1_sha256": sha256_bytes(d1.read_bytes()), "d2_sha256": sha256_bytes(d2.read_bytes()),
            "b2_triggers_sha256": tsha, "e1_sha256": sha256_bytes(e1_raw)}  # fmt: skip
    acqs = [{"acquisition_id": e1["acquisition_id"], "sha256": e1["acquisition_sha256"], "role": "evaluation",
             "data_origin": "IAEA EXFOR O2170 (exfor_master, CC-BY-4.0)",
             "transcription_sha256": pins["e1_sha256"], "file": f"{A14_REL}/data/E1.json"},
            {"acquisition_id": O2218_ACQ_ID, "sha256": O2218_ACQ_SHA, "role": "evaluation",
             "data_origin": "IAEA EXFOR O2218 (provenance header 001 only)", "transcription_sha256": None,
             "file": None}]  # fmt: skip
    common = {"data_acquisitions": acqs, "inputs": pins, "model_pins": {"d1": D1_SHA, "d2": D2_SHA},
              "rule_text_sha256": ht["a11"], "hashed_texts": {k: ht[k] for k in HASH_PINS},
              "table_id": trig["table_id"], "t_mid_mev_u": t_mid_mev_per_u(E0), "e0_mev_u": E0}  # fmt: skip
    ddx, da = e1_data(e1)
    out.mkdir(parents=True, exist_ok=True)
    try:
        scan_nonfinite(e1)
        flags = table_flags(e1)
        c4, single = c4_angles(ddx, da)
        qres = qa(ddx, da, c4)
        n1 = [d1_node(t, ddx, da, c4, qres[t], model[t]) for t in TARGETS]
        n2 = [d2_node(t, ddx, da, c4, qres[t], model[t]) for t in TARGETS]
        res = outcomes(n1, n2)
    except (DefectStop, ArithmeticError, ValueError, KeyError, TypeError) as e:
        rec = _header(st, plan_text, {**common, "status": "DEFECT_STOP", "defect": f"{type(e).__name__}: {e}"})
        for name in OUTPUT_NAMES:
            (out / name).write_text(dumps(rec), encoding="utf-8")
        print(f"refused: DEFECT_STOP: {type(e).__name__}: {e}", file=sys.stderr)
        raise SystemExit(EXIT_DEFECT) from None
    c4_sorted = [list(k) for k in sorted(c4)]
    base = {**common, "status": "evaluated", "table_flags": flags, "c4_angles": c4_sorted,
            "c4_single_condition": single, "scope": SCOPE}  # fmt: skip
    d1r = _header(st, plan_text, {**base, "discriminator": "D1", "nodes": n1})
    d2r = _header(st, plan_text, {**base, "discriminator": "D2", "nodes": n2})
    carried = {h: {"hypothesis_status": trig["hypothesis_status"][h],
                   "per_projectile": trig["per_hypothesis_projectile"][h]} for h in ("H3", "H4", "H5")}  # fmt: skip
    shas = {}
    for name, rec in (("d1-a14.json", d1r), ("d2-a14.json", d2r)):
        (out / name).write_text(dumps(rec), encoding="utf-8")
        shas[name] = sha256_bytes((out / name).read_bytes())
    trg = _header(st, plan_text, {**base, **res, "records": shas, "nodes_d1": n1, "nodes_d2": n2,
                                  "carried_h3_h5_from_b2_triggers": carried, "reader_identity": ident,
                                  "subcommand": "evaluate"})  # fmt: skip
    (out / "triggers-a14.json").write_text(dumps(trg), encoding="utf-8")
    return trg


# --- disposition -------------------------------------------------------------------------------
def disposition(review_id: str, plan: Path, out: Path | None = None, hold_file: Path | None = None) -> dict[str, Any]:
    """Clarification 3 (i): reads only the canonical records (module globals, patched in tests) and
    writes only ``c3/hold-disposition.json``."""
    out = out if out is not None else OUT_DEFAULT
    hold_file = hold_file if hold_file is not None else HOLD_FILE_DEFAULT
    if not REVIEW_ID_RE.fullmatch(review_id):
        raise refuse("review id is not REVIEW-<32 hex>")
    trg = _read_json(out / "triggers-a14.json", "triggers-a14.json")
    if not isinstance(trg, dict) or trg.get("schema") != SCHEMA or trg.get("section") != SECTION:
        raise refuse("triggers-a14.json schema/section")
    if trg.get("status") == "DEFECT_STOP":
        raise refuse("triggers-a14.json is a DEFECT_STOP record")
    if trg.get("status") != "evaluated":
        raise refuse("triggers-a14.json is not an evaluated record")
    st = require_clean()
    if trg.get("code_sha") != st["code_sha"]:
        raise refuse("triggers-a14.json code_sha differs from HEAD")
    recs = trg.get("records")
    if not isinstance(recs, dict) or set(recs) != {"d1-a14.json", "d2-a14.json"}:
        raise refuse("triggers-a14.json records block malformed")
    for name, sha in recs.items():
        p = out / name
        if not p.is_file() or sha256_bytes(p.read_bytes()) != sha:
            raise refuse(f"{name} differs from the sha256 recorded in triggers-a14.json")
        d = json.loads(p.read_bytes())
        if d.get("status") != "evaluated" or d.get("code_sha") != trg["code_sha"]:
            raise refuse(f"{name} is not an evaluated record of the same code_sha")
    try:
        derived = _finite_or_none(outcomes(trg["nodes_d1"], trg["nodes_d2"]))
    except (KeyError, TypeError, ValueError):
        raise refuse("triggers-a14.json nodes cannot be re-derived") from None
    for k in ("per_hypothesis_projectile", "hypothesis_status", "h5_reading_c11"):
        if trg.get(k) != derived[k]:
            raise refuse(f"recorded {k} differs from the outcomes re-derived from the recorded nodes")
    hs = derived["hypothesis_status"]
    per = derived["per_hypothesis_projectile"]
    for h in ("H1", "H2"):
        if hs[h] not in ("NOT_FIRED", "UNDETERMINED") or per[h]["C"]["outcome"] not in ("NOT_FIRED", "NOT_EVALUABLE"):
            raise refuse(f"{h}-12C is {hs[h]}: no disposition written by A-14 (follow-up amendment)")
    sec = plan_section_bytes(plan.read_text(encoding="utf-8"), A14_HEADING)
    if sec is None:
        raise refuse("A-14 section not found exactly once in the plan")
    if trg.get("a14_text_sha256") != sha256_bytes(sec):
        raise refuse("A-14 section hash differs from the one recorded by evaluate")
    if hold_file.exists():
        raise refuse(f"{hold_file} exists (written once)")
    rec = {"schema": C3.SCHEMA_HOLD_DISPOSITION, "request_id": C3.HOLD_IR,
           "response_sha256": "68364ca3c4b37b16f4ef4d2dbc4089c978a52b3e590e44a3bcf21ed08225a537",
           "disposition": "no_model_change", "amendment_heading": A14_HEADING,
           "amendment_text_sha256": sha256_bytes(sec), "review_id": review_id,
           "recorded_at_utc": utc_now()}  # fmt: skip
    blob = dumps(rec).encode("utf-8")
    hold_disposition_load(blob)
    hold_file.parent.mkdir(parents=True, exist_ok=True)
    hold_file.write_bytes(blob)
    return rec


# --- CLI ---------------------------------------------------------------------------------------
def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0] if __doc__ else "")
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("e1-check")
    c.add_argument("--e1", type=Path, default=E1_DEFAULT)
    c.add_argument("--reader-a", type=Path, default=READER_A_DEFAULT)
    c.add_argument("--reader-b", type=Path, default=READER_B_DEFAULT)
    e = sub.add_parser("evaluate")  # outputs always go to the canonical directory (clarification 3 (b), (i))
    e.add_argument("--e1", type=Path, default=E1_DEFAULT)
    e.add_argument("--reader-a", type=Path, default=READER_A_DEFAULT)
    e.add_argument("--reader-b", type=Path, default=READER_B_DEFAULT)
    e.add_argument("--d1", type=Path, default=D1_DEFAULT)
    e.add_argument("--d2", type=Path, default=D2_DEFAULT)
    e.add_argument("--plan", type=Path, default=ROOT / PLAN_REL)
    e.add_argument("--triggers-b2", type=Path, default=TRIGGERS_B2_DEFAULT)
    d = sub.add_parser("disposition")
    d.add_argument("--review-id", required=True)
    d.add_argument("--plan", type=Path, default=ROOT / PLAN_REL)
    a = ap.parse_args(argv)
    try:
        return _run(a)
    except DefectStop as e_:
        raise refuse(f"DEFECT_STOP: {e_}") from None


def _run(a: argparse.Namespace) -> int:
    if a.cmd == "e1-check":
        problems, ident = e1_problems(a.e1, a.reader_a, a.reader_b)
        if problems:
            raise refuse(f"e1-check: {problems[0]}")
        print(f"e1-check OK: identity {ident['verdict']}, rows {ident['rows']}")
    elif a.cmd == "evaluate":
        trg = evaluate(a.e1, a.d1, a.d2, a.plan, a.triggers_b2, OUT_DEFAULT, a.reader_a, a.reader_b)
        print(f"evaluate OK: {trg['hypothesis_status']} {SCOPE}")
    else:
        rec = disposition(a.review_id, a.plan)
        print(f"disposition written: {rec['disposition']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
