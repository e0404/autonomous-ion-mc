"""V3-009 S8a: fail-closed reader of the TOPAS outputs of the V3-009 bundles (numpy + the TOPAS
parsers of ``ionmc.reference.parsers``; the observable definitions are those of
``v3009_observables.py``, imported, not copied).  Not a clinical claim.

Units (stated once, tested on a synthetic file in tests/ionmc/test_v3_009_topas_io.py):

* ``EnergyDeposit`` CSV ``Sum`` is the run total in MeV per bin; divided by the number of histories
  it is MeV per primary per bin, the unit of the ionmc IDD summary.
* ``Fluence`` ``Sum`` is TOPAS' run total of (step length x weight) / bin volume, i.e. already per
  mm^2 (header unit ``/mm2``): the division by the bin volume is part of the TOPAS quantity and is
  NOT applied again.  Divided by the number of histories it is the fluence per primary per mm^2.
  A bin that TOPAS did not write is a zero bin (the parser marks it NaN); a written NaN or a
  negative value refuses.

Per part: scalar observables of one 5000-primary part (R80_T, R20 - R80, S(x*) with x* = 0.9 R80_T,
per-Z plane values at 0.25/0.5/0.75/0.95 R80_T, the tail fractions R80 + 1..10 cm, the lateral
second moment at 0.5/0.95 R80_T for Z = 1, 2, and for THIN slabs the last-plane per-Z fluence over
the entrance Z_P fluence for Z_P - 1, Z_P - 2).  Combination over the K = 4 parts: the point value
is the observable of the part-mean curves (equal N per part), the SE the part-to-part sample
standard deviation over sqrt(K) of the per-part values.  Undefined values are ``None`` in every
serialised record (never NaN).  No arrays are committed or returned in records.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
from pathlib import Path
from typing import Any, NamedTuple

import numpy as np
from numpy.typing import NDArray

from ionmc.reference.parsers import ParseError, parse_topas_binary, parse_topas_csv

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("_v3009_observables_for_io", HERE / "v3009_observables.py")
assert _spec is not None and _spec.loader is not None
OBS = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(OBS)

F64 = NDArray[np.float64]
FLUENCE_UNITS = ("/mm2", "mm-2", "1/mm2")
EDEP_UNIT = "MeV"
ENERGY_FLUENCE_UNITS = ("MeV/mm2", "MeV/mm-2")
# EXPECTED values of the frozen scorer grids (bin widths [mm] per axis); the pitches used by the
# observables are the ones read from, and validated against, the file's own axis metadata.
EXPECTED_WIDTHS_MM = {"idd": (100.0, 100.0, 1.0), "flu": (100.0, 100.0, 2.0), "lat": (5.0, 5.0, 2.0)}
LAT_N = 20
UNIT_TO_MM = {"mm": 1.0, "cm": 10.0, "m": 1000.0}
X_STAR_FRACTION = 0.9
LAT_FRACTIONS = (0.5, 0.95)
LAT_Z = (1, 2)
# THIN-PV isotope table per Z >= 3 (identical to gen_v3009_topas_bundles.PV_ISOTOPES; a test asserts equality)
PV_ISOTOPES = {
    4: (7, 8, 9, 10, 11, 12),
    5: (8, 9, 10, 11, 12, 13, 14),
    6: (9, 10, 11, 12, 13, 14, 15, 16),
    7: (12, 13, 14, 15, 16, 17, 18),
}
K_PARTS = 4
MANIFEST_SCHEMA = "ionmc-v3009-topas-frozen-bundles-1"
MANIFEST_SCHEMA_C2 = "ionmc-v3009-topas-frozen-bundles-c2-1"


class TopasIoError(ValueError):
    """A TOPAS output or bundle does not meet the frozen structure (fail closed)."""


# ----------------------------------------------------------------------------- bundle binding
def read_bundle(
    bundle_dir: Path, manifest: dict[str, Any] | None = None, schema: str = MANIFEST_SCHEMA
) -> dict[str, Any]:
    """The bundle's case.json; with ``manifest`` (the frozen bundle manifest of ``schema``: the
    campaign-1 or the campaign-2 one) the sha256 of case.json and input.txt must equal the frozen
    entry."""
    bundle_dir = Path(bundle_dir)
    try:
        raw = (bundle_dir / "case.json").read_bytes()
        inp = (bundle_dir / "input.txt").read_bytes()
    except OSError as exc:
        raise TopasIoError(f"{bundle_dir}: bundle file missing ({exc})") from exc
    if manifest is not None:
        if manifest.get("schema") != schema:
            raise TopasIoError("frozen bundle manifest has the wrong schema")
        ent = manifest.get("bundles", {}).get(bundle_dir.name)
        if ent is None:
            raise TopasIoError(f"{bundle_dir.name}: not in the frozen bundle manifest")
        if ent["case.json"] != hashlib.sha256(raw).hexdigest() or ent[
            "input.txt"
        ] != hashlib.sha256(inp).hexdigest():
            raise TopasIoError(f"{bundle_dir.name}: bundle bytes differ from the frozen manifest")
    case = json.loads(raw)
    for k in ("histories", "seeds", "expected_outputs"):
        if k not in case:
            raise TopasIoError(f"{bundle_dir.name}: case.json lacks {k!r}")
    return case  # type: ignore[no-any-return]


# ----------------------------------------------------------------------------- scorer readers
def _clean(a: F64, what: str) -> F64:
    v = np.where(np.isnan(a), 0.0, a)  # bins TOPAS did not write are zero bins
    if not np.all(np.isfinite(v)) or np.any(v < 0.0):
        raise TopasIoError(f"{what}: non-finite or negative values")
    return np.asarray(v)


COMPONENT = "Water"


def _check_header(
    s: Any, what: str, quantity: str, units: tuple[str, ...], bins: tuple[int, int, int], kind: str,
    scorer: str,
) -> tuple[float, float, float]:  # fmt: skip
    """Validate scorer name, component, quantity, unit, bin counts, bin widths and axis units;
    return the widths [mm]."""
    if s.meta.get("scorer") != scorer:
        raise TopasIoError(f"{what}: scorer {s.meta.get('scorer')!r}, expected {scorer!r}")
    if s.meta.get("component") != COMPONENT:
        raise TopasIoError(
            f"{what}: component {s.meta.get('component')!r}, expected {COMPONENT!r}"
        )
    if s.quantity != quantity:
        raise TopasIoError(f"{what}: quantity {s.quantity!r}, expected {quantity!r}")
    if s.unit not in units:
        raise TopasIoError(f"{what}: unit {s.unit!r}, expected one of {units}")
    if tuple(s.bins) != bins:
        raise TopasIoError(f"{what}: bins {tuple(s.bins)}, expected {bins}")
    if "Sum" not in s.values:
        raise TopasIoError(f"{what}: no Sum statistic")
    widths = []
    for ax, w, u, exp in zip("XYZ", s.bin_width, s.bin_unit, EXPECTED_WIDTHS_MM[kind], strict=True):
        if u not in UNIT_TO_MM:
            raise TopasIoError(f"{what}: axis {ax} bin unit {u!r} (expected mm, cm or m)")
        w_mm = float(w) * UNIT_TO_MM[u]
        if not math.isclose(w_mm, exp, rel_tol=1e-9):
            raise TopasIoError(f"{what}: axis {ax} bin width {w_mm:g} mm, expected {exp:g} mm")
        widths.append(w_mm)
    return widths[0], widths[1], widths[2]


class Scored(NamedTuple):
    """Per-primary values and the validated bin widths [mm] of the file's axes."""

    values: F64
    widths_mm: tuple[float, float, float]


def _csv_curve(
    path: Path, quantity: str, units: tuple[str, ...], nz: int, histories: int, kind: str,
    scorer: str,
) -> Scored:  # fmt: skip
    if histories < 1:
        raise TopasIoError(f"{path}: histories must be >= 1")
    try:
        text = path.read_text()
        for line in text.splitlines():  # a WRITTEN non-finite value refuses (unwritten bins are zeros)
            if line.strip() and not line.startswith("#"):
                if not all(math.isfinite(float(t)) for t in line.split(",")):
                    raise TopasIoError(f"{path}: non-finite value in a data row")
        s = parse_topas_csv(text, str(path))
    except (OSError, ParseError, ValueError) as exc:
        if isinstance(exc, TopasIoError):
            raise
        raise TopasIoError(f"{path}: {exc}") from exc
    w = _check_header(s, str(path), quantity, units, (1, 1, nz), kind, scorer)
    return Scored(_clean(s.values["Sum"].reshape(nz), str(path)) / float(histories), w)


def read_idd(path: Path, nz: int, histories: int, scorer: str = "IDD") -> Scored:
    """Energy deposit per primary [MeV] in each of the ``nz`` depth bins (1 x 1 x nz CSV)."""
    return _csv_curve(Path(path), "EnergyDeposit", (EDEP_UNIT,), nz, histories, "idd", scorer)


def read_fluence_curve(path: Path, nz: int, histories: int, scorer: str) -> Scored:
    """Fluence per primary [mm^-2] in each of the ``nz`` planes (1 x 1 x nz CSV)."""
    return _csv_curve(Path(path), "Fluence", FLUENCE_UNITS, nz, histories, "flu", scorer)


def read_energy_fluence(path: Path, nz: int, histories: int, scorer: str) -> Scored:
    """Energy fluence per primary [MeV/mm^2] in each of the ``nz`` planes (1 x 1 x nz CSV)."""
    return _csv_curve(Path(path), "EnergyFluence", ENERGY_FLUENCE_UNITS, nz, histories, "flu", scorer)


def read_lateral(bin_path: Path, nz: int, histories: int, scorer: str) -> Scored:
    """Lateral fluence per primary [mm^-2], shape ``[20, 20, nz]`` (binary x-fastest float64)."""
    bin_path = Path(bin_path)
    hdr = bin_path.with_suffix(".binheader")
    if histories < 1:
        raise TopasIoError(f"{bin_path}: histories must be >= 1")
    try:
        s = parse_topas_binary(hdr.read_text(), bin_path.read_bytes(), str(bin_path), order="F")
    except (OSError, ParseError) as exc:
        raise TopasIoError(f"{bin_path}: {exc}") from exc
    w = _check_header(s, str(bin_path), "Fluence", FLUENCE_UNITS, (LAT_N, LAT_N, nz), "lat", scorer)
    return Scored(_clean(s.values["Sum"], str(bin_path)) / float(histories), w)


# ----------------------------------------------------------------------------- one part
def part_curves(
    outputs: Path, case: dict[str, Any], z_p: int, thin: bool, pa: bool = False, pv: bool = False
) -> dict[str, Any]:
    """Per-primary curves of one part from the TOPAS output directory ``outputs`` (every file of
    ``case['expected_outputs']`` must exist).

    Campaign-2 THIN bundles (A-7(iv)): ``pa`` also reads the THIN-PA fluences ``FluPAZ{z}``
    (``flu_pa_z{z}.csv``, z = Z_P - 1, Z_P - 2 >= 1) into ``cur['flu_pa'][z]``; ``pv`` reads the
    THIN-PV fluences into ``cur['flu_pv'][z]``: for z = 1 the SUM of ``FluPV1p``, ``FluPV1d``,
    ``FluPV1t`` (``flu_pv_z1p/d/t.csv``), for z >= 3 the SUM of ``FluPV{z}A{a}`` (``flu_pv_z{z}a{a}.csv``) over ``PV_ISOTOPES[z]``.  Scorer
    name, quantity, unit, component, bins (10 planes) and bin widths are validated like FluZ."""
    if (pa or pv) and not thin:
        raise TopasIoError(f"{outputs}: THIN-PA / THIN-PV scorers exist only on THIN bundles")
    outputs = Path(outputs)
    missing = [f for f in case["expected_outputs"] if not (outputs / f).is_file()]
    if missing:
        raise TopasIoError(f"{outputs}: missing outputs {missing}")
    n = int(case["histories"])
    nz_idd, nz_flu = (20, 10) if thin else (400, 200)
    idd = read_idd(outputs / "idd_edep.csv", nz_idd, n)
    out: dict[str, Any] = {"idd": idd.values, "flu": {}, "lat": {}}
    flu = [read_fluence_curve(outputs / f"flu_z{z}.csv", nz_flu, n, f"FluZ{z}") for z in range(1, z_p + 1)]
    prim = read_fluence_curve(outputs / f"flu_prim_z{z_p}.csv", nz_flu, n, f"FluPrimZ{z_p}")
    lat = [read_lateral(outputs / f"lat_z{z}.bin", nz_flu, n, f"LatZ{z}") for z in LAT_Z]
    out["flu"] = {z: f.values for z, f in zip(range(1, z_p + 1), flu, strict=True)}
    out["flu_prim_zp"] = prim.values
    out["lat"] = {z: f.values for z, f in zip(LAT_Z, lat, strict=True)}
    widths = {f.widths_mm for f in flu} | {prim.widths_mm}
    if len(widths) != 1 or len({f.widths_mm for f in lat}) != 1:
        raise TopasIoError(f"{outputs}: scorers of one kind disagree on their bin widths")
    if pa or pv:
        zs = [z for z in (z_p - 1, z_p - 2) if z >= 1]
        extra_w: set[tuple[float, float, float]] = set()
        if pa:
            out["flu_pa"] = {}
            for z in zs:
                f = read_fluence_curve(outputs / f"flu_pa_z{z}.csv", nz_flu, n, f"FluPAZ{z}")
                out["flu_pa"][z] = f.values
                extra_w.add(f.widths_mm)
        if pv:
            out["flu_pv"] = {}
            for z in zs:
                names = (
                    [(f"FluPV1{t}", f"flu_pv_z1{t}.csv") for t in "pdt"]
                    if z == 1
                    else [(f"FluPV{z}A{a}", f"flu_pv_z{z}a{a}.csv") for a in PV_ISOTOPES[z]]
                )
                parts = [read_fluence_curve(outputs / fn, nz_flu, n, nm) for nm, fn in names]
                out["flu_pv"][z] = np.sum([f.values for f in parts], axis=0)
                extra_w |= {f.widths_mm for f in parts}
        if extra_w - widths:
            raise TopasIoError(f"{outputs}: PA/PV scorers disagree with FluZ on their bin widths")
    out["pitch_idd_mm"] = idd.widths_mm[2]
    out["pitch_flu_mm"] = next(iter(widths))[2]
    out["pitch_lat_mm"] = lat[0].widths_mm[0]
    return out


def _lat_axes(pitch: float) -> tuple[F64, F64]:
    c = np.asarray((np.arange(LAT_N) + 0.5) * pitch - 0.5 * LAT_N * pitch, dtype=np.float64)
    return c, c


def observables(cur: dict[str, Any], z_p: int, thin: bool) -> dict[str, Any]:
    """Scalar observables of (part-mean) curves; NaN where undefined (see :func:`jsonable`).

    IDD: ``idd_total_mev_per_primary`` (sum of the 1 mm bins) and ``idd_peak_fraction`` (largest bin
    over the total).

    THIN: the last-plane fluence of Z_P - 1 and Z_P - 2 over the entrance Z_P fluence.  Z_P - 2 is
    undefined for He (Z = 0 is not scored); the key is absent."""
    flu, lat = cur["flu"], cur["lat"]
    out: dict[str, Any] = {}
    if thin:
        ent = float(np.mean(flu[z_p][:3]))
        out["thin_partial"] = {
            f"z{z_p - d}": (float(flu[z_p - d][-1]) / ent if ent > 0.0 else float("nan"))
            for d in (1, 2)
            if z_p - d >= 1
        }
        out["entrance_fluence_zp"] = ent

        def ratio(num: float, den: float) -> float:
            return num / den if den > 0.0 else float("nan")

        if "flu_pa" in cur:  # THIN-PA: same normalisation; PA == THIN is the recorded expectation
            pa = cur["flu_pa"]
            out["thin_partial_pa"] = {
                f"z{z}": (float(pa[z][-1]) / ent if ent > 0.0 else float("nan")) for z in pa
            }
            rel = [abs(ratio(float(pa[z][-1]), float(flu[z][-1])) - 1.0) for z in pa]
            out["pa_equals_thin_max_rel"] = float(max(rel)) if rel else float("nan")
        if "flu_pv" in cur:  # THIN-PV: projectile-velocity partial and the fraction it removes
            pv = cur["flu_pv"]
            out["thin_partial_pv"] = {
                f"z{z}": (float(pv[z][-1]) / ent if ent > 0.0 else float("nan")) for z in pv
            }
            out["pv_removed_fraction"] = {
                f"z{z}": (
                    (float(flu[z][-1]) - float(pv[z][-1])) / float(flu[z][-1])
                    if float(flu[z][-1]) > 0.0
                    else float("nan")
                )
                for z in pv
            }
        return out
    z_idd = OBS.centres(cur["idd"].size, cur["pitch_idd_mm"])
    r80, r20, width = OBS.r80_r20(z_idd, cur["idd"])
    out.update({"r80_t_mm": r80, "r20_mm": r20, "r20_minus_r80_mm": width})
    idd_total = float(np.sum(cur["idd"]))  # MeV per primary, whole 1 mm IDD
    out["idd_total_mev_per_primary"] = idd_total
    out["idd_peak_fraction"] = (  # largest 1 mm bin over the total (DIST absolute branch, S8b)
        float(np.max(cur["idd"])) / idd_total if idd_total > 0.0 else float("nan")
    )
    if not math.isfinite(r80):
        return out
    out["tail_fractions"] = OBS.tail_fractions(z_idd, cur["idd"], r80)
    n = flu[z_p].size
    s_zp = OBS.survival(flu[z_p])
    # survival normalised to the entrance Z_P (all generations) for both, like the ionmc S(x)
    s_prim = cur["flu_prim_zp"] / float(np.mean(flu[z_p][:3]))
    k = OBS.plane_index(X_STAR_FRACTION * r80, 1.0, cur["pitch_flu_mm"], n)
    out["s_xstar_all_gen"] = float(s_zp[k])
    out["s_xstar_primary_only"] = float(s_prim[k])
    out["plane_values"] = {
        f"z{z}": OBS.plane_values(flu[z], r80, cur["pitch_flu_mm"]) for z in range(1, z_p + 1)
    }
    xc, yc = _lat_axes(cur["pitch_lat_mm"])
    out["lateral_second_moment_mm2"] = {}
    for z in LAT_Z:
        m = OBS.lateral_second_moment(lat[z], xc, yc)
        out["lateral_second_moment_mm2"][f"z{z}"] = [
            float(m[OBS.plane_index(r80, f, cur["pitch_flu_mm"], m.size)]) for f in LAT_FRACTIONS
        ]
    return out


def _flat(o: Any, prefix: str = "") -> dict[str, float]:
    out: dict[str, float] = {}
    if isinstance(o, dict):
        for k, v in o.items():
            out.update(_flat(v, f"{prefix}{k}/"))
    elif isinstance(o, list):
        for i, v in enumerate(o):
            out[f"{prefix}{i}"] = float(v)
    else:
        out[prefix.rstrip("/")] = float(o)
    return out


def _unflat(flat: dict[str, Any], like: Any, prefix: str = "") -> Any:
    if isinstance(like, dict):
        return {k: _unflat(flat, v, f"{prefix}{k}/") for k, v in like.items()}
    if isinstance(like, list):
        return [flat[f"{prefix}{i}"] for i in range(len(like))]
    return flat[prefix.rstrip("/")]


def combine_parts(parts: list[dict[str, Any]], z_p: int, thin: bool) -> dict[str, Any]:
    """Point values (observables of the part-mean curves) and part-to-part SEs of K parts."""
    if len(parts) != K_PARTS:
        raise TopasIoError(f"expected K = {K_PARTS} parts, got {len(parts)}")

    def mean_curves() -> dict[str, Any]:
        out = {
            "idd": np.mean([p["idd"] for p in parts], axis=0),
            "flu": {z: np.mean([p["flu"][z] for p in parts], axis=0) for z in parts[0]["flu"]},
            "flu_prim_zp": np.mean([p["flu_prim_zp"] for p in parts], axis=0),
            "lat": {z: np.mean([p["lat"][z] for p in parts], axis=0) for z in LAT_Z},
            **{k: parts[0][k] for k in ("pitch_idd_mm", "pitch_flu_mm", "pitch_lat_mm")},
        }
        for key in ("flu_pa", "flu_pv"):  # campaign-2 THIN scorers: mean like ``flu``
            if any((key in p) != (key in parts[0]) for p in parts):
                raise TopasIoError(f"parts disagree on the presence of {key}")
            if key in parts[0]:
                out[key] = {z: np.mean([p[key][z] for p in parts], axis=0) for z in parts[0][key]}
        # pitches are validated per file; the parts must agree
        if any(p[k] != parts[0][k] for p in parts for k in ("pitch_idd_mm", "pitch_flu_mm", "pitch_lat_mm")):
            raise TopasIoError("parts disagree on the validated bin widths")
        return out

    point = observables(mean_curves(), z_p, thin)
    per = [_flat(observables(p, z_p, thin)) for p in parts]
    se: dict[str, float] = {}
    for key in _flat(point):
        v = np.array([q.get(key, float("nan")) for q in per])
        v = v[np.isfinite(v)]
        se[key] = float(np.std(v, ddof=1) / math.sqrt(v.size)) if v.size >= 2 else float("nan")
    return {
        "k_parts": K_PARTS,
        "point": jsonable(point),
        "se_part_to_part": jsonable(_unflat(se, point)),
        "per_part": [
            jsonable(_unflat({k: q.get(k, float("nan")) for k in _flat(point)}, point)) for q in per
        ],
    }


def jsonable(o: Any) -> Any:
    """Recursively convert to JSON types; NaN and +-inf become ``None`` (never NaN in a record)."""
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return jsonable(o.tolist())
    if isinstance(o, (np.floating, float)):
        f = float(o)
        return f if math.isfinite(f) else None
    if isinstance(o, np.integer):
        return int(o)
    return o


def dumps(record: Any) -> str:
    """Strict JSON text of a record (``allow_nan=False``: a NaN that escaped ``jsonable`` raises)."""
    return json.dumps(jsonable(record), sort_keys=True, indent=1, allow_nan=False) + "\n"


# ----------------------------------------------------------------------------- P-FILT consistency
FILT_MIN_FLUENCE = 1.0e-6  # [mm^-2 per primary]: bins below this charged fluence are not evaluated
FILT_MAX_RESIDUAL = 0.02  # bound on non-nuclear charged particles (e+, pi+-, mu+-), relative


def filter_consistency(outputs: Path, histories: int, z_p: int, nz: int = 200) -> dict[str, Any]:
    """P-FILT smoke criteria on the filtered fluences of one run (files of the P-FILT bundle).

    Per depth bin: ``sum_z`` (fluence summed over Z = 1..Z_P), ``charged`` (OnlyIncludeParticlesCharged
    = Positive, Negative), their relative difference ``(charged - sum_z) / charged`` and the counting
    relative sigma of each, ``1 / sqrt(fluence * A_bin * N)`` (A_bin the transverse bin area [mm^2], N
    the histories; about the number of tracks crossing the bin).  Criteria over the bins with
    ``charged >= 1e-6`` mm^-2 per primary: (a) ``sum_z <= charged (1 + 3 sigma)`` in every bin, sigma the
    quadrature sum of the two relative sigmas (Z-filtered set contained in the charged set); (b) max
    ``(charged - sum_z) / charged <= 2 %`` (non-nuclear charged particles); (c) the primary-only Z_P
    fluence does not exceed the all-generation Z_P fluence in any bin; (d) the ancestor-filtered
    fluence is at least the Z_P fluence in every bin; (e) the Z_P EnergyFluence (EFluZP) is >= 0 and
    zero in every bin where the all-generation Z_P fluence is zero.

    Aggregates only (REG-4): per criterion the pass flag, the extreme value with its bin index and
    the number of failing bins; the entrance-bin values; no per-bin arrays."""
    outputs = Path(outputs)
    n = int(histories)

    def rd(name: str, scorer: str) -> Scored:
        return read_fluence_curve(outputs / name, nz, n, scorer)

    zs = [rd(f"flu_z{z}.csv", f"FluZ{z}") for z in range(1, z_p + 1)]
    ch = rd("flu_charged_all.csv", "FluChargedAll")
    prim = rd(f"flu_prim_z{z_p}.csv", f"FluPrimZ{z_p}")
    anc = rd("flu_ancestor.csv", "FluAncestor")
    efl = read_energy_fluence(outputs / "eflu_zp.csv", nz, n, "EFluZP")
    if len({f.widths_mm for f in [*zs, ch, prim, anc, efl]}) != 1:
        raise TopasIoError(f"{outputs}: filtered scorers disagree on their bin widths")
    area = ch.widths_mm[0] * ch.widths_mm[1]
    sum_z = np.sum([f.values for f in zs], axis=0)
    charged = ch.values
    zp_all = zs[-1].values
    sel = charged >= FILT_MIN_FLUENCE
    if not np.any(sel):
        raise TopasIoError(f"{outputs}: no bin has a charged fluence >= {FILT_MIN_FLUENCE:g}")
    idx = np.flatnonzero(sel)  # evaluated bin indices

    def sig(f: F64) -> F64:
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.asarray(np.where(f > 0.0, 1.0 / np.sqrt(f * area * n), np.inf))

    sig_c, sig_s = sig(charged), sig(sum_z)
    sigma = np.sqrt(sig_c**2 + sig_s**2)
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = np.where(charged > 0.0, (charged - sum_z) / charged, 0.0)
        excess = np.where(sel, sum_z / np.where(sel, charged, 1.0) - 1.0 - 3.0 * sigma, -np.inf)
    tol = 1.0 + 1e-12
    bad_a = sel & (excess > 0.0)
    bad_b = sel & (rel > FILT_MAX_RESIDUAL)
    bad_c = sel & (prim.values > zp_all * tol)
    bad_d = sel & (anc.values * tol < zp_all)
    efluence = efl.values
    bad_e = (efluence < 0.0) | ((zp_all == 0.0) & (efluence != 0.0))
    ia = int(np.argmax(excess))
    ib = int(idx[np.argmax(rel[idx])])
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio_c = np.where(sel & (zp_all > 0.0), prim.values / np.where(zp_all > 0.0, zp_all, 1.0), -np.inf)
        ratio_d = np.where(sel & (zp_all > 0.0), anc.values / np.where(zp_all > 0.0, zp_all, 1.0), np.inf)
    ic, idn = int(np.argmax(ratio_c)), int(np.argmin(ratio_d))
    ok = [not b.any() for b in (bad_a, bad_b, bad_c, bad_d, bad_e)]
    out: dict[str, Any] = jsonable(
        {
            "histories": n,
            "z_p": z_p,
            "bin_area_mm2": area,
            "min_charged_fluence": FILT_MIN_FLUENCE,
            "n_bins": int(charged.size),
            "n_bins_evaluated": int(sel.sum()),
            "entrance_bin": {
                "sum_z": float(sum_z[0]),
                "charged": float(charged[0]),
                "zp_all_generations": float(zp_all[0]),
                "zp_primary_only": float(prim.values[0]),
                "ancestor": float(anc.values[0]),
                "energy_fluence_zp_mev_mm2": float(efluence[0]),
                "sigma_rel_charged": float(sig_c[0]),
                "sigma_rel_sum_z": float(sig_s[0]),
            },
            "criteria": {
                "a_sum_z_within_charged": {
                    "pass": ok[0],
                    "max_excess_over_3sigma": float(excess[ia]),
                    "bin_of_max": ia,
                    "n_bins_failing": int(bad_a.sum()),
                },
                "b_residual_le_2pct": {
                    "pass": ok[1],
                    "max_rel_difference": float(rel[ib]),
                    "bin_of_max": ib,
                    "n_bins_failing": int(bad_b.sum()),
                },
                "c_primary_le_all_generations": {
                    "pass": ok[2],
                    "max_ratio": float(ratio_c[ic]) if np.isfinite(ratio_c[ic]) else None,
                    "bin_of_max": ic,
                    "n_bins_failing": int(bad_c.sum()),
                },
                "d_ancestor_ge_zp": {
                    "pass": ok[3],
                    "min_ratio": float(ratio_d[idn]) if np.isfinite(ratio_d[idn]) else None,
                    "bin_of_min": idn,
                    "n_bins_failing": int(bad_d.sum()),
                },
                "e_energy_fluence_zp_nonneg_and_zero_where_fluence_zero": {
                    "pass": ok[4],
                    "n_bins_failing": int(bad_e.sum()),
                },
            },
            "all_pass": bool(all(ok)),
        }
    )
    return out
