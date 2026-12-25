"""V3-009 amendment A-12 candidate table K: a self-contained, CANDIDATE-ONLY calibration extension.

Plan v3-009 A-12 item (3) and clarification 1 (CANDIDATE ONLY, never a default table).  This module
extends the frozen 12C calibration (``ion_calibration.derive_calibration``, called unchanged for
the existing families and groups, so their factors, points and groups are bitwise those of the
default derivation) by two groups of 12C data from EXFOR O1044 (Golovchenko et al., PRC 66 (2002)
014609, HIMAC CR-39; ``exfor-o1044 (Golovchenko 2002)``; role ``calibration``):

* K1: family ``C`` (the 12C + C row), one group ``tot`` = Delta Z 1-6, fitted to the total
  charge-changing cross section of subentry 002 (254/212/174/112 MeV/u).
* K2: the water family gains the remainder group ``rem`` = Delta Z 4-6, fitted to subentry 004
  (12C + water total charge-changing cross section, 241/175/113 MeV/u): the objective is the total
  minus the frozen Delta Z 1-3 water terms (their factors are unchanged).

Same estimator as the frozen one (inverse-variance weighted ratio, here in the absolute form); no
``dropped`` term in either objective; sigma_R and the NUCFRG2 ``dropped`` share stay fixed
bitwise and the Delta Z = 0 share absorbs the change; the derived unregistered-channel and
partition-infeasible shares follow the calibrated channels exactly as in QUAL-7 (so sigma_eff of
the 12C rows changes; the sidecar block ``dropped_share_change`` records by how much).  The ramp
edge ``e_lo`` is per family (water: lowest water point; C: 112
MeV/u).  4He, 16O and every other projectile are untouched.

Isolation: no frozen module is modified.  The candidate is written under its own file namespace
``nuclear-ion-a12cand-<id>.{npz,json}`` in the cache's ``derived`` directory, so the default
loader (``NuclearIonTable.load``) cannot resolve it on any backend; ``load_candidate_a12`` is the
only reader and needs the explicit opt-in.  The builder is the frozen ``ion_build`` with two
module attributes replaced for the duration of one call (``ic.derive_calibration`` and
``ic.missing_calibration``, restored in ``finally``).  Not a clinical claim.
"""

from __future__ import annotations

import json
import shutil
import tempfile
import time
from collections.abc import Callable, Sequence
from contextlib import ExitStack
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from unittest import mock

import numpy as np
from numpy.typing import NDArray

from ionmc.data import cache
from ionmc.data.ame import load_ame2020
from ionmc.data.exfor import parse_entry
from ionmc.data.registry import DATASETS
from ionmc.nuclear import ion_build as ib
from ionmc.nuclear import ion_calibration as ic
from ionmc.nuclear.build import BuildError, BuildResult, table_id, write_npz_deterministic
from ionmc.nuclear.ion_tables import NuclearIonTable
from ionmc.nuclear.tables import NuclearTableStaleError

_FROZEN_DERIVE = ic.derive_calibration  # captured before the builder hooks are patched
_FROZEN_MISSING = ic.missing_calibration
CANDIDATE_A12 = "a12"
O1044_LABEL = "exfor-o1044 (Golovchenko 2002)"
FILE_PREFIX = "nuclear-ion-a12cand-"
KEY = (6, 12)
WATER = ("H", "O")
WATER_MULT = {"H": 2, "O": 1}
REM_DZ = (4, 5, 6)
TOT_DZ = (1, 2, 3, 4, 5, 6)
FROZEN_WATER_DZ = (1, 2, 3)


@dataclass(frozen=True)
class A12Point:
    """A candidate calibration point (string group ``rem`` / ``tot``; role ``calibration``)."""

    group: str
    family: str
    e_per_u: float
    sigma_mb: float
    delta_mb: float
    dataset_id: str
    role: str = "calibration"


def o1044_tcc_points(text: str) -> list[A12Point]:
    """Points of EXFOR O1044 (Golovchenko 2002): subentry 002 (12C + C total charge-changing cross
    section; family ``C``, group ``tot``; 4 points) and subentry 004 (12C + water total; family
    ``water``, group ``rem``; 3 points).  ``EN`` [MeV total] / A_P = 12 (as in subentry 007),
    ``DATA`` [mb], ``ERR-T`` [mb] (statistical; ``EN-ERR`` ignored)."""
    entry = parse_entry(text)
    out: list[A12Point] = []
    for number, fam, grp in (("O1044002", "C", "tot"), ("O1044004", "water", "rem")):
        s = ic._sub(entry, number)  # noqa: SLF001 - frozen helper, reused unchanged
        h = s.data.heads
        for row in s.data.rows:
            out.append(
                A12Point(
                    grp, fam, row[h.index("EN")] / 12.0, row[h.index("DATA")],
                    row[h.index("ERR-T")], f"{O1044_LABEL} subentry {number[-3:]}",
                )
            )  # fmt: skip
    return out


@dataclass(frozen=True)
class A12Calibration(ic.Calibration):
    """``Calibration`` with a per-family ramp edge and the calibration-point domains."""

    candidate: str | None = CANDIDATE_A12
    e_lo_by_symbol: dict[str, float] | None = None
    domains: list[dict[str, Any]] | None = None

    def f_for(self, symbol: str, e_per_u: float | None = None) -> list[float]:
        f = self.factors.get(symbol, [1.0] * ic.NDZ)
        e_lo = self.e_lo if self.e_lo_by_symbol is None else self.e_lo_by_symbol.get(symbol, 0.0)
        if e_per_u is None or e_lo <= 0.0:
            return f
        r = ic.ramp(float(e_per_u), e_lo)
        return [1.0 + (x - 1.0) * r for x in f]

    def to_json(self) -> dict[str, Any]:
        out = super().to_json()
        out["candidate"] = self.candidate
        out["e_lo_mev_u_by_element"] = self.e_lo_by_symbol
        out["domains"] = self.domains
        return out


def missing_calibration_a12(cal: ic.Calibration) -> list[str]:
    """Frozen completeness check plus, for 12C, water group ``rem`` and C group ``tot``."""
    out = _FROZEN_MISSING(cal)
    if (cal.zp, cal.ap) == KEY and cal.status == "calibrated":
        have = {(g["family"], g["group"]) for g in cal.groups}
        out += [
            f"missing {f} group {g}"
            for f, g in (("water", "rem"), ("C", "tot"))
            if (f, g) not in have
        ]
    return out


def _w_mb(node: ic.NodeChannels, zp: int, dzs: Sequence[int]) -> float:
    return float(ic.group_sums(node, zp)[list(dzs)].sum())


def derive_calibration_a12(
    zp: int,
    ap: int,
    points: Sequence[ic.DataPoint | A12Point],
    grid: NDArray[np.float64],
    node_fn: ic.NodeFn,
) -> ic.Calibration:
    """Frozen ``derive_calibration`` on the ordinary points (water Delta Z 1-3, unchanged bitwise),
    extended by the water group ``rem`` and the C-family group ``tot``.  Any other projectile, or a
    base calibration that is not "calibrated", is returned as the frozen function gives it."""
    base_pts = [p for p in points if isinstance(p, ic.DataPoint)]
    new_pts = [p for p in points if isinstance(p, A12Point)]
    base = _FROZEN_DERIVE(zp, ap, base_pts, grid, node_fn)
    if (zp, ap) != KEY or base.status != "calibrated" or not new_pts:
        return base
    nuc = {sym: (z, a) for sym, z, a in ic.ELEMENTS}
    f_water = list(base.factors["H"])
    groups = [dict(g) for g in base.groups]
    plist = [dict(p) for p in base.points]
    domains = [
        {"family": "water", "group": g["group"], "n_points": g["n_points"],
         "e_min_mev_u": min(p["e_per_u"] for p in base.points
                            if p["family"] == "water" and p["group"] == g["group"]),
         "e_max_mev_u": max(p["e_per_u"] for p in base.points
                            if p["family"] == "water" and p["group"] == g["group"])}
        for g in base.groups
    ]  # fmt: skip

    def fit(
        fam: str,
        gk: str,
        mult: dict[str, int],
        dzs: tuple[int, ...],
        f_vec: list[float],
        fixed_dz: tuple[int, ...],
    ) -> float:
        """Absolute-form estimator f = sum W (s - fixed)/d^2 / sum W^2/d^2 (module docstring)."""
        used = [p for p in new_pts if p.family == fam and p.group == gk]
        if not used:
            return float("nan")
        num = den = 0.0
        for p in used:
            nodes = {s: node_fn(zp, ap, *nuc[s], p.e_per_u) for s in mult}
            w = sum(m * _w_mb(nodes[s], zp, dzs) for s, m in mult.items())
            fixed = sum(
                m * float(f_vec[dz] * ic.group_sums(nodes[s], zp)[dz])
                for s, m in mult.items()
                for dz in fixed_dz
            )
            num += w * (p.sigma_mb - fixed) / p.delta_mb**2
            den += w * w / p.delta_mb**2
        f = num / den
        if not f > 0.0:
            raise ValueError(f"non-positive factor {f!r} for {fam} group {gk}")
        for dz in dzs:
            f_vec[dz] = f
        for p in used:
            nd = {s: node_fn(zp, ap, *nuc[s], p.e_per_u) for s in mult}
            gs = {s: ic.group_sums(nd[s], zp) for s in mult}
            model = sum(
                m * float(sum(f_vec[dz] * gs[s][dz] for dz in range(1, 7))) for s, m in mult.items()
            )
            unc = sum(float(m * gs[s][1:7].sum()) for s, m in mult.items())
            tol = max(2.0 * p.delta_mb, 0.10 * p.sigma_mb)
            plist.append(
                {"family": fam, "group": gk, "dataset": p.dataset_id, "role": p.role,
                 "e_per_u": p.e_per_u, "sigma_data_mb": p.sigma_mb, "delta_mb": p.delta_mb,
                 "sigma_uncalibrated_mb": unc, "sigma_calibrated_mb": model,
                 "residual_mb": model - p.sigma_mb, "tolerance_mb": tol,
                 "within_tolerance": bool(abs(model - p.sigma_mb) <= tol)}
            )  # fmt: skip
        groups.append(
            {"family": fam, "group": gk, "dz": list(dzs), "factor": f, "n_points": len(used),
             "uncalibrated_to_calibrated": [1.0, f]}
        )  # fmt: skip
        domains.append(
            {"family": fam, "group": gk, "n_points": len(used),
             "e_min_mev_u": min(p.e_per_u for p in used),
             "e_max_mev_u": max(p.e_per_u for p in used)}
        )  # fmt: skip
        return f

    try:
        fit("water", "rem", WATER_MULT, REM_DZ, f_water, FROZEN_WATER_DZ)
        f_c = [1.0] * ic.NDZ
        fit("C", "tot", {"C": 1}, TOT_DZ, f_c, ())
    except ValueError as exc:
        return A12Calibration(zp, ap, "infeasible", str(exc), {}, groups, plist, {}, base.e_lo,
                              CANDIDATE_A12, None, domains)  # fmt: skip
    factors = {"H": list(f_water), "O": list(f_water), "C": f_c}
    water_pts: list[ic.DataPoint | A12Point] = [*base_pts, *new_pts]
    e_lo_water = min(p.e_per_u for p in water_pts if p.family == "water")
    e_lo_c = min((p.e_per_u for p in new_pts if p.family == "C"), default=e_lo_water)
    e_lo_sym = {"H": e_lo_water, "O": e_lo_water, "C": e_lo_c}
    q_range: dict[str, list[float]] = {}
    feasible = True
    for sym, f_vec in factors.items():
        qs = [
            ic.q_value(
                node_fn(zp, ap, *nuc[sym], float(e)), zp,
                [1.0 + (x - 1.0) * ic.ramp(float(e), e_lo_sym[sym]) for x in f_vec],
            )
            for e in grid
        ]  # fmt: skip
        qs = [q for q in qs if np.isfinite(q)]
        q_range[sym] = [min(qs), max(qs)]
        feasible &= max(qs) < 1.0
    if not feasible:
        return A12Calibration(zp, ap, "infeasible", "Q >= 1 at a node: reverted to uncalibrated",
                              {}, groups, plist, q_range, e_lo_water, CANDIDATE_A12, e_lo_sym,
                              domains)  # fmt: skip
    return A12Calibration(zp, ap, "calibrated", "", factors, groups, plist, q_range, e_lo_water,
                          CANDIDATE_A12, e_lo_sym, domains)  # fmt: skip


def _default_table_arrays(
    info: dict[str, Any], cdir: Path, projectiles: Sequence[tuple[int, int]],
    elements: Sequence[Any],
) -> tuple[str, dict[str, Any]]:  # fmt: skip
    """The default (non-candidate) table of the same cache with the candidate's schema, builder,
    options and sources, loaded through the frozen ``NuclearIonTable.load`` (sidecar hash, id and
    schema checks apply; a loader error propagates).  Fail closed unless there is exactly one and
    its projectile and element order equal the candidate's."""
    keys = ("schema", "builder_version", "options", "sources")
    found = []
    for js in sorted((cdir / "derived").glob("nuclear-ion-*.json")):
        if js.name.startswith(FILE_PREFIX):
            continue
        other = json.loads(js.read_text(encoding="utf-8"))
        if "a12_candidate" not in other and all(other.get(k) == info.get(k) for k in keys):
            found.append(other)
    if len(found) != 1:
        raise BuildError(
            f"A-12 candidate build needs exactly one default table (same schema, builder, "
            f"options, sources) in {cdir / 'derived'} to compute dropped_share_change; "
            f"found {len(found)}: build the default table first"
        )
    base = NuclearIonTable.load(str(found[0]["table_id"]), cdir)
    cand_syms = [e if isinstance(e, str) else e[0] for e in elements]
    if base.projectiles != [tuple(p) for p in projectiles]:
        raise BuildError(
            f"A-12 baseline table {base.table_id}: projectile order {base.projectiles} differs "
            f"from the candidate's {list(projectiles)}; dropped_share_change refused"
        )
    if list(base.elements) != cand_syms:
        raise BuildError(
            f"A-12 baseline table {base.table_id}: element order {list(base.elements)} differs "
            f"from the candidate's {cand_syms}; dropped_share_change refused"
        )
    return base.table_id, dict(base.arrays)


def dropped_share_change(
    k: dict[str, Any], b: dict[str, Any], projectiles: Sequence[tuple[int, int]],
    elements: Sequence[Any],
) -> dict[str, Any]:  # fmt: skip
    """Max over grid nodes of |dropped_K/dropped_B - 1| and |sigma_eff_K/sigma_eff_B - 1| for each
    12C row and (max over rows and nodes) for every other projectile.  ``dropped`` is the stored
    ``dropped_sigma_mb`` (NUCFRG2 share + derived unregistered/partition shares);
    ``dropped_fixed`` is the NUCFRG2 share alone (stored minus the two derived shares)."""

    def rel(x: Any, y: Any) -> float:
        if np.any((y == 0.0) & (x != 0.0)):
            return float("inf")
        m = y != 0.0
        return float(np.max(np.abs(x[m] / y[m] - 1.0), initial=0.0))

    def fixed(a: dict[str, Any]) -> Any:
        return a["dropped_sigma_mb"] - a["partition_excluded_mb"] - a["unregistered_dropped_mb"]

    def eff(a: dict[str, Any]) -> Any:
        return a["sigma_r_mb"] - a["dropped_sigma_mb"]

    def block(ip: Any, it: Any) -> dict[str, float]:
        return {
            "dropped": rel(k["dropped_sigma_mb"][ip, it], b["dropped_sigma_mb"][ip, it]),
            "dropped_fixed": rel(fixed(k)[ip, it], fixed(b)[ip, it]),
            "sigma_eff": rel(eff(k)[ip, it], eff(b)[ip, it]),
        }

    i12 = list(projectiles).index((6, 12))
    syms = [e if isinstance(e, str) else e[0] for e in elements]
    out: dict[str, Any] = {
        "12C": {sym: block(i12, syms.index(sym)) for sym in ("H", "O", "C")},
        "other_projectiles": {},
    }
    for i, (z, a) in enumerate(projectiles):
        if i != i12:
            out["other_projectiles"][f"{z}-{a}"] = block(i, slice(None))
    return out


def candidate_sidecar_extras(
    meta: dict[str, Any], projectiles: Sequence[tuple[int, int]]
) -> dict[str, Any]:
    """Candidate-only sidecar keys (the default sidecar schema is otherwise unchanged)."""
    return {
        "a12_candidate": True,
        "candidate": {
            "name": CANDIDATE_A12,
            "plan": "validation/plans/v3-009-acceptance.md A-12 item (3), clarification 1",
            "status": "CANDIDATE ONLY: never a default table; loader opt-in required",
            "data": "exfor-o1044 (Golovchenko 2002, PRC 66 014609) subentry 002 (12C + C total "
            "charge-changing, family C, group tot, Delta Z 1-6) and subentry 004 (12C + water "
            "total, family water, group rem, Delta Z 4-6; Delta Z 1-3 groups frozen); role "
            "calibration; no dropped term; sigma_R fixed; Delta Z = 0 absorbs",
            "dropped_share": "NUCFRG2 dropped share fixed bitwise; the derived "
            "unregistered-channel and partition-infeasible shares follow the calibrated channels "
            "as in QUAL-7; sigma_eff of the 12C rows therefore changes (see dropped_share_change)",
            "e_lo": "per family (water unchanged, C = lowest C point)",
        },
        "calibrated_rows": [
            [f"{z}-{a}", sym]
            for z, a in projectiles
            for sym in sorted(meta["calibration"][f"{z}-{a}"]["factors"])
            if meta["calibration"][f"{z}-{a}"]["status"] == "calibrated"
        ],
    }


def build_candidate_a12(
    cache_dir: str | Path | None = None,
    options: ib.IonBuildOptions | None = None,
    log: Callable[[str], None] = lambda _: None,
) -> BuildResult:
    """Build the A-12 candidate table into ``<cache>/derived/nuclear-ion-a12cand-<id>.*``."""
    t0 = time.perf_counter()
    opt = options or ib.IonBuildOptions()
    cdir = cache.resolve_cache_dir(cache_dir)
    for sid in ib.SOURCE_IDS:
        cache.verify(sid, cdir)
    ame = load_ame2020(cache.verify("ame2020-mass", cdir).read_text(encoding="ascii"))
    ib.check_registry_masses(ame)
    projectiles = ib.registry_projectiles()
    sources = {
        sid: {"sha256": DATASETS[sid].sha256, "version": DATASETS[sid].version,
              "role": DATASETS[sid].role}
        for sid in ib.SOURCE_IDS
    }  # fmt: skip
    pts: dict[tuple[int, int], list[Any]] = {
        k: list(v) for k, v in ib.load_calibration_points(cdir).items()
    }
    pts[KEY] += o1044_tcc_points(cache.verify("exfor-o1044", cdir).read_text(encoding="ascii"))
    with ExitStack() as st:  # the frozen builder, with the two calibration hooks replaced
        st.enter_context(mock.patch.object(ic, "derive_calibration", derive_calibration_a12))
        st.enter_context(mock.patch.object(ic, "missing_calibration", missing_calibration_a12))
        arrays, meta = ib.build_ion_arrays(
            projectiles, ic.ELEMENTS, opt, ame, pts, frozenset(projectiles), log
        )
    if opt.strict and not all(meta["flags"].values()):
        raise BuildError(f"qualification failed: {meta['flags']}")
    out_dir = cdir / "derived"
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp = out_dir / "nuclear-ion-a12cand.tmp.npz"
    npz_sha = write_npz_deterministic(tmp, dict(arrays))
    info = ib.sidecar_document(arrays, meta, projectiles, ic.ELEMENTS, opt, npz_sha, sources)
    info.update(candidate_sidecar_extras(meta, projectiles))
    base_id, base_arrays = _default_table_arrays(info, cdir, projectiles, ic.ELEMENTS)
    info["dropped_share_change"] = {
        "baseline_table_id": base_id,
        **dropped_share_change(arrays, base_arrays, projectiles, ic.ELEMENTS),
    }
    tid = table_id(info)
    info["table_id"] = tid
    npz_path = out_dir / f"{FILE_PREFIX}{tid}.npz"
    json_path = out_dir / f"{FILE_PREFIX}{tid}.json"
    tmp.replace(npz_path)
    json_path.write_text(json.dumps(info, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    out_info = dict(info)
    out_info["timing_s"] = time.perf_counter() - t0
    return BuildResult(npz_path, json_path, tid, out_info)


def load_candidate_a12(
    cache_dir: str | Path | None, table_id_: str, *, allow_a12_candidate: bool
) -> NuclearIonTable:
    """Load a candidate table.  Refused unless ``allow_a12_candidate=True`` and unless the sidecar
    carries ``a12_candidate: true``; the frozen loader then validates it as for any table."""
    if allow_a12_candidate is not True:
        raise NuclearTableStaleError(
            f"nuclear-ion table {table_id_} is an A-12 candidate table (a12_candidate): "
            "refused without the explicit allow_a12_candidate opt-in"
        )
    cdir = cache.resolve_cache_dir(cache_dir)
    npz = cdir / "derived" / f"{FILE_PREFIX}{table_id_}.npz"
    js = npz.with_suffix(".json")
    if not npz.is_file() or not js.is_file():
        raise FileNotFoundError(f"A-12 candidate table {table_id_} is not in {cdir}")
    if json.loads(js.read_text(encoding="utf-8")).get("a12_candidate") is not True:
        raise NuclearTableStaleError(
            f"nuclear-ion table {table_id_}: sidecar lacks a12_candidate: true (not a candidate)"
        )
    with tempfile.TemporaryDirectory() as td:  # stage under the frozen loader's naming
        (Path(td) / "derived").mkdir()
        shutil.copyfile(npz, Path(td) / "derived" / f"nuclear-ion-{table_id_}.npz")
        shutil.copyfile(js, Path(td) / "derived" / f"nuclear-ion-{table_id_}.json")
        table = NuclearIonTable.load(table_id_, td)
    table.npz_path = npz
    return table
