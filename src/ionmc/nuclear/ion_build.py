"""Builder of the nuclear-ion table (decision 0047 sections 3, 6, 12; V3-009 step S2c).

``ionmc data build nuclear-ion`` writes ``<cache>/derived/nuclear-ion-<id>.npz`` and ``.json``.
Per (projectile, target element, E/A node): the total reaction cross section sigma_R (Tripathi,
:mod:`ionmc.nuclear.ion_xs`), the fragment channels (Z_F, A_F) of the "NUCFRG2-type (transcribed,
not reproduced)" abrasion-ablation model (:mod:`ionmc.nuclear.ion_partition`; plan v3-009
amendment A-2; QUAL-6 is a recorded FAIL), the frozen charge-changing calibration
(:mod:`ionmc.nuclear.ion_calibration`), the channel CDF and the per-channel particle partitions.

Normalisation (S2c): ``sum channels = sigma_R - dropped`` per node (``dropped_sigma_mb`` is stored);
``sigma_R = 0`` nodes have zero channels.  The N_R unitarity factors are computed (``n_r``) and
NOT applied; the transport applies no renormalisation either (ENG, recorded as ``n_r_applied``).
Id: sha256 of the canonical sidecar carrying ``npz_sha256`` (the 0041 pattern).  Not a clinical
claim.
"""

from __future__ import annotations

import json
import time
from collections.abc import Callable, Mapping, Sequence
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray

from ionmc.data import cache
from ionmc.data.ame import AmeEntry, load_ame2020, nuclear_mass_mev
from ionmc.data.registry import DATASETS
from ionmc.nuclear import ion_calibration as ic
from ionmc.nuclear import ion_partition as ipart
from ionmc.nuclear import ion_xs
from ionmc.nuclear.build import BuildError, BuildResult, table_id, write_npz_deterministic

# Format 2 adds sigma_eff_mb / rate_definition and the rate-weighted node sampling; format 1 was
# never released (V3-009 S2c development only), so no migration exists: the loader refuses it.
BUILDER_VERSION = "ionmc-nuclear-ion-builder-5"
"""4: grids to 1000 MeV/u (decision 0047 A-7(i)); 5: build-time partition-feasibility exclusion
(A-7(ii), array ``partition_excluded_mb``)."""
SCHEMA = "ionmc-nuclear-ion-table-2"
QUALIFICATION_FIELDS = (
    "sum_identity",
    "za_conservation",
    "sigma_nonneg_finite",
    "partition_weights_normalised",
    "calibration_feasible",
    "registry_closure",
)
SOURCE_IDS = (
    "ame2020-mass",
    "iaea-charge-radii-2024",
    "exfor-o1044",
    "exfor-o2435",
    "exfor-o2441",
    "toshito-2007-arxiv",
    "tripathi-tp3621",
    "tripathi-tp1999-209726",
    "nucfrg2-tp3533",
)
TOSHITO_JSON = Path(__file__).with_name("data") / "toshito_2007_table3.json"
Z1_SPECIES = ("proton", "deuteron", "triton")
MASS_TOLERANCE_MEV = 1.0e-3


@dataclass(frozen=True)
class IonBuildOptions:
    n_grid: int = 120
    e_min_per_u: float = 10.0
    e_max_per_u: float = 1000.0  # A-7: bounds both grid_e_per_u and z1_grid (was 500)
    z1_n_grid: int = 160
    z1_e_min_per_u: float = 1.0
    p_floor: float = 1.0e-3
    calibrated: tuple[tuple[int, int], ...] = ((2, 4), (6, 12))
    require_closure: bool = True
    strict: bool = True

    def canonical(self) -> str:
        return json.dumps(asdict(self), sort_keys=True, separators=(",", ":"))


def log_grid(lo: float, hi: float, n: int) -> NDArray[np.float64]:
    g = np.exp(np.linspace(np.log(lo), np.log(hi), n))
    g[0], g[-1] = (
        lo,
        hi,
    )  # exact end points (A-7: 1000 MeV/u itself lies on the grid)
    return np.asarray(g)


def load_calibration_points(
    cdir: Path | None, candidate: str | None = None
) -> dict[tuple[int, int], list[ic.DataPoint]]:
    """Calibration data sets: Toshito (committed JSON) + EXFOR O1044 for 12C, O2441 for 4He.
    ``candidate="a12"`` appends the O1044 subentry 002/004 total charge-changing points (after
    every existing point; needs the cache)."""
    tosh = json.loads(TOSHITO_JSON.read_text(encoding="utf-8"))
    p12 = ic.toshito_points(tosh)
    p4: list[ic.DataPoint] = []
    if cdir is not None:
        o1044 = cache.verify("exfor-o1044", cdir).read_text(encoding="ascii")
        p12 += ic.o1044_points(o1044)
        if candidate == ic.CANDIDATE_A12:
            p12 += ic.o1044_tcc_points(o1044)
        p4 = ic.o2441_points(cache.verify("exfor-o2441", cdir).read_text(encoding="ascii"))
    return {(6, 12): p12, (2, 4): p4}


def build_ion_arrays(
    projectiles: Sequence[tuple[int, int]],
    elements: Sequence[tuple[str, int, int]],
    opts: IonBuildOptions,
    ame: Mapping[tuple[int, int], AmeEntry],
    calibration_sets: Mapping[tuple[int, int], Sequence[ic.DataPoint]],
    registry_nuclides: frozenset[tuple[int, int]] | None = None,
    log: Callable[[str], None] = lambda _: None,
    candidate: str | None = None,
) -> tuple[dict[str, NDArray[Any]], dict[str, Any]]:
    """Pure table construction; returns ``(arrays, meta)`` (``meta`` feeds the sidecar).
    ``candidate="a12"``: the A-12 candidate calibration (see ``ion_calibration``); default
    ``None`` is the unchanged default build."""
    grid = log_grid(opts.e_min_per_u, opts.e_max_per_u, opts.n_grid)
    n_p, n_t, n_g = len(projectiles), len(elements), grid.size
    registered = registered_nuclides()  # channels of other nuclides are dropped (A-6 / fix 2)
    unreg_names: set[tuple[int, int]] = set()
    nuc = {s: (z, a) for s, z, a in ic.ELEMENTS}
    raw: dict[tuple[int, int, int], ic.NodeChannels] = {}
    for ip, (zp, ap) in enumerate(projectiles):
        for it, (_, zt, at) in enumerate(elements):
            for ig, e in enumerate(grid):
                raw[ip, it, ig] = ic.channel_node(zp, ap, zt, at, float(e), ame)
        log(f"channels {zp}-{ap}")

    def node_fn(zp: int, ap: int, zt: int, at: int, e: float) -> ic.NodeChannels:
        return ic.channel_node(zp, ap, zt, at, e, ame)

    cals: dict[tuple[int, int], ic.Calibration] = {}
    for zp, ap in projectiles:
        if (zp, ap) in opts.calibrated:
            cals[zp, ap] = ic.derive_calibration(
                zp, ap, list(calibration_sets.get((zp, ap), ())), grid, node_fn, candidate
            )
        else:
            cals[zp, ap] = ic.uncalibrated(zp, ap, "not in the calibrated set (f = 1, flagged)")
    for key_, cal_ in cals.items():  # fail closed: a calibrated projectile must be complete
        if key_ in opts.calibrated and ic.missing_calibration(cal_):
            raise BuildError(
                f"calibration of {key_[0]}-{key_[1]} is incomplete: "
                + "; ".join(ic.missing_calibration(cal_))
            )
    # channel union per projectile
    keys: list[list[tuple[int, int, int, int]]] = []
    for ip in range(n_p):
        ks = {
            (int(za[0]), int(za[1]), int(o[0]), int(o[1]))
            for it in range(n_t)
            for ig in range(n_g)
            for za, o in zip(raw[ip, it, ig].za, raw[ip, it, ig].origin, strict=True)
            if (int(za[0]), int(za[1])) in registered
        }
        keys.append(sorted(ks))
    n_c = max(len(k) for k in keys)
    a_za = np.full((n_p, n_c, 2), -1, dtype=np.int16)
    a_org = np.full((n_p, n_c, 2), -1, dtype=np.int16)
    sig = np.zeros((n_p, n_t, n_g, n_c))
    cdf = np.ones((n_p, n_t, n_g, n_c))
    cnt = np.zeros((n_p, n_t, n_g, n_c, ipart.N_CAND, 6), dtype=np.int16)
    wgt = np.zeros((n_p, n_t, n_g, n_c, ipart.N_CAND))
    # absent channels carry weight 0 (the loader asserts sum weights = 1 for a drawn channel)
    sig_r = np.zeros((n_p, n_t, n_g))
    dropped = np.zeros((n_p, n_t, n_g))
    excluded = np.zeros((n_p, n_t, n_g))  # A-7(ii): zero-momentum closure infeasible (in dropped)
    unreg = np.zeros((n_p, n_t, n_g))
    n_r = np.zeros((n_p, n_t, n_g))
    calib = np.ones((n_p, n_t, ic.NDZ))
    flags = dict.fromkeys(QUALIFICATION_FIELDS, True)
    max_rel = 0.0
    max_drop_frac = 0.0
    max_excl_frac = 0.0
    from ionmc.nuclear.ion_events import zero_momentum_feasible  # noqa: PLC0415 (import cycle)
    from ionmc.physics.projectiles import PROTON  # noqa: PLC0415

    for ip, (zp, ap) in enumerate(projectiles):
        idx = {k: i for i, k in enumerate(keys[ip])}
        seen: set[tuple[int, int, int]] = set()
        for k, i in idx.items():
            a_za[ip, i] = k[:2]
            a_org[ip, i] = k[2:]
        for it, (sym, zt, at) in enumerate(elements):
            m_t = float(
                PROTON.mass_mev if (zt, at) == (1, 1) else nuclear_mass_mev(dict(ame), zt, at)
            )
            f = cals[zp, ap].f_for(sym)
            calib[ip, it] = f
            for ig in range(n_g):
                nd = raw[ip, it, ig]
                s = (
                    ic.apply_factors(nd, zp, cals[zp, ap].f_for(sym, float(grid[ig])))
                    if cals[zp, ap].status == "calibrated"
                    else nd.sigma_mb
                )
                sig_r[ip, it, ig], dropped[ip, it, ig], n_r[ip, it, ig] = (
                    nd.sigma_r_mb, nd.dropped_mb, nd.n_r,
                )  # fmt: skip
                for r, (za, o) in enumerate(zip(nd.za, nd.origin, strict=True)):
                    if (int(za[0]), int(za[1])) not in registered:
                        if s[r] > 0.0:  # excluded, never redistributed
                            unreg[ip, it, ig] += s[r]
                            unreg_names.add((int(za[0]), int(za[1])))
                        continue
                    c = idx[int(za[0]), int(za[1]), int(o[0]), int(o[1])]
                    sig[ip, it, ig, c] += s[r]
                    if (it, ig, c) not in seen:  # first row of this key at this node
                        seen.add((it, ig, c))
                        cnt[ip, it, ig, c] = nd.counts[r]
                        wgt[ip, it, ig, c] = nd.weights[r]
                # A-7(ii): a channel whose closure with ALL projectile-frame momenta zero is
                # infeasible at the LOWEST energy node this node can be drawn at (the lower node
                # of the interval below it: the node is also drawn as the upper node) is excluded,
                # never redistributed, and its sigma added to the dropped share.  One infeasible
                # partition candidate of nonzero weight excludes the channel.
                e_low = float(grid[max(ig - 1, 0)])
                for c in np.nonzero(sig[ip, it, ig] > 0.0)[0]:
                    cands = [
                        tuple(int(x) for x in cnt[ip, it, ig, c, k])
                        for k in range(ipart.N_CAND)
                        if wgt[ip, it, ig, c, k] > 0.0
                    ]
                    zf = (int(a_za[ip, c, 0]), int(a_za[ip, c, 1]))
                    if not all(
                        zero_momentum_feasible(zp, ap, m_t, zf, cn_, e_low * ap) for cn_ in cands
                    ):
                        excluded[ip, it, ig] += sig[ip, it, ig, c]
                        sig[ip, it, ig, c] = 0.0
                        cnt[ip, it, ig, c] = 0
                        wgt[ip, it, ig, c] = 0.0
                dropped[ip, it, ig] += unreg[ip, it, ig] + excluded[ip, it, ig]
                if nd.sigma_r_mb > 0.0:
                    tot = float(sig[ip, it, ig].sum())
                    gone = unreg[ip, it, ig] + excluded[ip, it, ig]
                    eff = nd.sigma_r_mb - nd.dropped_mb - gone
                    max_rel = max(max_rel, abs(tot - eff) / nd.sigma_r_mb)
                    max_drop_frac = max(max_drop_frac, (nd.dropped_mb + gone) / nd.sigma_r_mb)
                    max_excl_frac = max(max_excl_frac, excluded[ip, it, ig] / nd.sigma_r_mb)
                    live_c = np.nonzero(sig[ip, it, ig] > 0.0)[0]
                    if live_c.size == 0:  # every channel excluded: a zero-rate node
                        cdf[ip, it, ig] = 0.0
                    else:
                        c_sum = np.cumsum(sig[ip, it, ig])
                        last = int(live_c[-1])
                        cdf[ip, it, ig] = c_sum / c_sum[last]
                        cdf[ip, it, ig, last:] = 1.0
    flags["sum_identity"] = bool(max_rel <= 1.0e-12)
    flags["sigma_nonneg_finite"] = bool(
        np.all(np.isfinite(sig)) and np.all(sig >= 0.0) and np.all(np.isfinite(sig_r))
    )
    pz = np.array([[zp, ap] for zp, ap in projectiles])
    valid = sig > 0.0
    za_f = np.broadcast_to(a_za[:, None, None, :, 0].astype(np.int64), sig.shape)
    af_f = np.broadcast_to(a_za[:, None, None, :, 1].astype(np.int64), sig.shape)
    cc = cnt.astype(np.int64)
    z_out = cc[..., 1] + cc[..., 2] + cc[..., 3] + 2 * cc[..., 4] + 2 * cc[..., 5]
    a_out = (
        cc[..., 0] + cc[..., 1] + 2 * cc[..., 2] + 3 * cc[..., 3] + 3 * cc[..., 4] + 4 * cc[..., 5]
    )
    zp_b = pz[:, 0][:, None, None, None, None]
    ap_b = pz[:, 1][:, None, None, None, None]
    ok = (zp_b == za_f[..., None] + z_out) & (ap_b == af_f[..., None] + a_out)
    flags["za_conservation"] = bool(np.all(ok[valid[..., None] & (wgt > 0.0)]))
    flags["partition_weights_normalised"] = bool(
        np.all(np.abs(wgt.sum(axis=-1) - 1.0)[valid] <= 1.0e-12)
    )
    flags["calibration_feasible"] = all(c_.status != "infeasible" for c_ in cals.values())
    if opts.require_closure and registry_nuclides is not None:
        safe = np.where(sig_r > 0.0, sig_r, 1.0)[..., None]
        probs = sig / safe
        support = {
            (int(a_za[ip, i, 0]), int(a_za[ip, i, 1]))
            for ip in range(n_p)
            for i in range(n_c)
            if a_za[ip, i, 0] >= 2 and np.any(probs[ip, ..., i] >= opts.p_floor)
        }
        flags["registry_closure"] = support <= set(registry_nuclides)
    else:
        support = set()
    z1_grid = log_grid(opts.z1_e_min_per_u, opts.e_max_per_u, opts.z1_n_grid)
    z1 = np.zeros((3, n_t, z1_grid.size))
    z1_nuc = {"proton": (1, 1), "deuteron": (1, 2), "triton": (1, 3)}
    for i, sp in enumerate(Z1_SPECIES):
        zs, as_ = z1_nuc[sp]
        for it, (_, zt, at) in enumerate(elements):
            z1[i, it] = ion_xs.sigma_r_tripathi(  # AME2020 masses, never the fallback
                z1_grid, zs, as_, zt, at,
                m_p_mev=nuclear_mass_mev(dict(ame), zs, as_),
                m_t_mev=nuclear_mass_mev(dict(ame), zt, at),
            )  # fmt: skip
    arrays: dict[str, NDArray[Any]] = {
        "grid_e_per_u": grid,
        "sigma_r_mb": sig_r,
        "dropped_sigma_mb": dropped,
        "unregistered_dropped_mb": unreg,
        "partition_excluded_mb": excluded,
        "sigma_eff_mb": sig.sum(axis=-1),
        "n_r": n_r,
        "chan_za": a_za,
        "chan_origin": a_org,
        "chan_sigma_mb": sig,
        "chan_cdf": cdf,
        "part_counts": cnt,
        "part_w": wgt,
        "calib_factor": calib,
        "z1_grid": z1_grid,
        "z1_sigma_r_mb": z1,
        "qualification": np.array([int(flags[k]) for k in QUALIFICATION_FIELDS], dtype=np.int8),
    }
    meta = {
        "candidate": candidate,
        "calibrated_rows": [
            [f"{z}-{a}", sym]
            for z, a in projectiles
            for sym in sorted(cals[z, a].factors)
            if cals[z, a].status == "calibrated"
        ],
        "calibration": {f"{z}-{a}": cals[z, a].to_json() for z, a in projectiles},
        "max_sum_identity_rel": max_rel,
        "max_dropped_fraction": max_drop_frac,
        "max_partition_excluded_fraction": max_excl_frac,
        "partition_excluded_sum_mb": float(excluded.sum()),
        "support": sorted([list(k) for k in support]),
        "unregistered_nuclides": sorted([list(k) for k in unreg_names]),
        "flags": flags,
        "nuclides": nuc,
    }
    return arrays, meta


def _radii(nuclides: Sequence[tuple[int, int]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for z, a in sorted(set(nuclides)):
        src = ion_xs.nearest_measured(z, a)
        val, unc = ion_xs.R_RMS_FM[src]
        rec: dict[str, Any] = {"r_rms_fm": val, "unc_fm": unc}
        if src != (z, a):
            rec["substituted_from"] = list(src)
        out[f"{z}-{a}"] = rec
    return out


def sidecar_document(
    arrays: Mapping[str, NDArray[Any]],
    meta: Mapping[str, Any],
    projectiles: Sequence[tuple[int, int]],
    elements: Sequence[tuple[str, int, int]],
    opts: IonBuildOptions,
    npz_sha: str,
    sources: Mapping[str, Mapping[str, str]],
) -> dict[str, Any]:
    flags = {k: bool(v) for k, v in meta["flags"].items()}
    doc: dict[str, Any] = {
        "schema": SCHEMA,
        "builder_version": BUILDER_VERSION,
        "options": json.loads(opts.canonical()),
        "sources": {k: dict(v) for k, v in sources.items()},
        "npz_sha256": npz_sha,
        "npz_arrays": {k: [list(v.shape), str(v.dtype)] for k, v in sorted(arrays.items())},
        "units": {"energy": "MeV/u", "cross_section": "mb"},
        "projectiles": [list(p) for p in projectiles],
        "elements": [{"symbol": s, "z": z, "a": a} for s, z, a in elements],
        "target_nuclides": "dominant natural isotope (decision 0047 section 14)",
        "radii": _radii([*projectiles, *[(z, a) for _, z, a in elements]]),
        "tripathi": {
            "citations": [
                "NASA TP-3621 eqs.(3)-(11)",
                "NASA TP-1999-209726 eqs.(3)-(16), Tables 1-2",
            ],
            "role_rule": "lighter partner in the projectile role (decision 0047 A-1)",
            "kappa_z1_note": "recorded, not multiplied in",
        },
        "nucfrg2": {
            "construction": "nucfrg2-type-transcribed-not-reproduced",
            "qual6_record": "validation/results/nuclear/v3-009/qual6-attempt-3.json",
            "qual6_verdict": "FAIL (amendment A-2)",
            "citation": "NASA TP-3533 eqs.(1)-(37), (A1)-(A13)",
            "constants": {
                k: getattr(ipart, k)
                for k in (
                    "R_POINT_FM",
                    "R_FACTOR",
                    "LAMBDA_COEF",
                    "LAMBDA_EXP",
                    "SURFACE_COEF",
                    "EX_COEF",
                    "MEV_PER_NUCLEON",
                    "RUDSTAM_R",
                    "RUDSTAM_D",
                    "RUDSTAM_S",
                    "RUDSTAM_T",
                    "N_PERIPHERAL",
                    "N_CENTRAL",
                    "E_TOT_FLOOR",
                    "N_CAND",
                )
            },
            "unbound_fraction": {str(k): v for k, v in ipart.UNBOUND_FRACTION.items()},
        },
        "calibration": meta["calibration"],
        "rate_definition": (
            "sigma_eff = sigma_r - dropped (retained channels); "
            "dropped share excluded, not redistributed"
        ),
        "normalisation": "sum channels = sigma_R - dropped_sigma_mb; sigma_R = 0 -> zero channels",
        "n_r_applied": False,
        "max_dropped_fraction": meta["max_dropped_fraction"],
        "partition_exclusion": {
            "rule": "decision 0047 A-7(ii): a channel (any partition candidate of nonzero weight) "
            "whose closure with ALL projectile-frame momenta zero is infeasible (K < g_min, "
            "ion_events.closure_terms) at the lowest energy node the node can be drawn at "
            "(grid[max(k-1, 0)]; feasibility is non-decreasing in energy) is excluded from the "
            "node CDF and its sigma added to dropped_sigma_mb (excluded, not redistributed); "
            "per node in the array partition_excluded_mb",
            "max_excluded_fraction": meta["max_partition_excluded_fraction"],
            "excluded_sum_mb": meta["partition_excluded_sum_mb"],
        },
        "max_sum_identity_rel": meta["max_sum_identity_rel"],
        "kinematics": {
            "sigma0_mev_c": ion_xs.SIGMA0_MEV_C,
            "sigma0_unc_mev_c": ion_xs.SIGMA0_UNC_MEV_C,
            "sigma_d_mev_c": ion_xs.SIGMA_D_MEV_C,
            "parallel_shift_mev_c": ion_xs.PARALLEL_SHIFT_MEV_C,
            "wide_z1": "absent",
            "redraw_max": 16,
        },
        "kappa_z1": ion_xs.KAPPA_Z1,
        "capacity": {"max_charged_pieces": 8, "max_sum_z": 8},
        "support": meta["support"],
        "unregistered_dropped": {
            "nuclides": meta["unregistered_nuclides"],
            "rule": "channels of nuclides outside the species registry are removed at build time; "
            "their sigma is added to dropped_sigma_mb (excluded, not redistributed); "
            "per node in the array unregistered_dropped_mb",
        },
        "qualification": flags,
    }
    if meta.get("candidate") is not None:  # candidate-only keys; the default sidecar is unchanged
        doc["a12_candidate"] = True
        doc["candidate"] = {
            "name": meta["candidate"],
            "plan": "validation/plans/v3-009-acceptance.md A-12 item (3), clarification 1",
            "status": "CANDIDATE ONLY: never a default table; loader opt-in required",
            "data": "exfor-o1044 (Golovchenko 2002, PRC 66 014609) subentry 002 (12C + C total "
            "charge-changing, family C, group tot, Delta Z 1-6) and subentry 004 (12C + water "
            "total, family water, group rem, Delta Z 4-6; Delta Z 1-3 groups frozen); role "
            "calibration; no dropped term; sigma_R and dropped fixed; Delta Z = 0 absorbs",
            "e_lo": "per family (water unchanged, C = lowest C point)",
        }
        doc["calibrated_rows"] = meta["calibrated_rows"]
    return doc


def write_ion_table(
    out_dir: Path,
    arrays: Mapping[str, NDArray[Any]],
    meta: Mapping[str, Any],
    projectiles: Sequence[tuple[int, int]],
    elements: Sequence[tuple[str, int, int]],
    opts: IonBuildOptions,
    sources: Mapping[str, Mapping[str, str]],
) -> BuildResult:
    # candidate-ness travels in ``meta["candidate"]``; the file name carries the (distinct) id
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp = out_dir / "nuclear-ion.tmp.npz"
    npz_sha = write_npz_deterministic(tmp, dict(arrays))
    info = sidecar_document(arrays, meta, projectiles, elements, opts, npz_sha, sources)
    tid = table_id(info)
    info["table_id"] = tid
    npz_path = out_dir / f"nuclear-ion-{tid}.npz"
    json_path = out_dir / f"nuclear-ion-{tid}.json"
    tmp.replace(npz_path)
    json_path.write_text(json.dumps(info, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return BuildResult(npz_path, json_path, tid, dict(info))


def registered_nuclides() -> frozenset[tuple[int, int]]:
    """Nuclides of the species registry plus the full-disintegration marker ``(0, 0)``."""
    from ionmc.species import REGISTRY  # noqa: PLC0415

    return frozenset(
        [(s.projectile.z, s.projectile.a) for s in REGISTRY if s.projectile is not None] + [(0, 0)]
    )


def registry_projectiles() -> list[tuple[int, int]]:
    """Every registered transported species with Z >= 2, in registry order."""
    from ionmc.species import REGISTRY  # noqa: PLC0415

    return [
        (s.projectile.z, s.projectile.a)
        for s in REGISTRY
        if s.projectile is not None and s.projectile.z >= 2
    ]


def check_registry_masses(ame: Mapping[tuple[int, int], AmeEntry]) -> None:
    """Every registered ion with Z >= 2: projectiles.py nuclear mass = AME2020 (fail closed)."""
    from ionmc.data.ame import nuclear_mass_mev  # noqa: PLC0415
    from ionmc.species import REGISTRY  # noqa: PLC0415

    for s in REGISTRY:
        p = s.projectile
        if p is None or p.z < 2:
            continue
        if abs(p.mass_mev - nuclear_mass_mev(dict(ame), p.z, p.a)) > MASS_TOLERANCE_MEV:
            raise BuildError(f"projectile {p.name}: mass differs from AME2020")


def build_nuclear_ion(
    cache_dir: str | Path | None = None,
    options: IonBuildOptions | None = None,
    log: Callable[[str], None] = lambda _: None,
    candidate: str | None = None,
) -> BuildResult:
    t0 = time.perf_counter()
    opt = options or IonBuildOptions()
    cdir = cache.resolve_cache_dir(cache_dir)
    for sid in SOURCE_IDS:
        cache.verify(sid, cdir)
    ame = load_ame2020(cache.verify("ame2020-mass", cdir).read_text(encoding="ascii"))
    check_registry_masses(ame)
    projectiles = registry_projectiles()
    sources = {
        sid: {"sha256": DATASETS[sid].sha256, "version": DATASETS[sid].version,
              "role": DATASETS[sid].role}
        for sid in SOURCE_IDS
    }  # fmt: skip
    pts = load_calibration_points(cdir, candidate)
    arrays, meta = build_ion_arrays(
        projectiles, ic.ELEMENTS, opt, ame, pts, frozenset(projectiles), log, candidate
    )
    if opt.strict and not all(meta["flags"].values()):
        raise BuildError(f"qualification failed: {meta['flags']}")
    res = write_ion_table(cdir / "derived", arrays, meta, projectiles, ic.ELEMENTS, opt, sources)
    info = dict(res.info)
    info["timing_s"] = time.perf_counter() - t0
    return BuildResult(res.npz_path, res.json_path, res.table_id, info)
