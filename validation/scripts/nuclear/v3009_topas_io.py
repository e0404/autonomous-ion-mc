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
from typing import Any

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
PLANE_PITCH_MM = 2.0
IDD_PITCH_MM = 1.0
LAT_N, LAT_PITCH_MM = 20, 5.0
X_STAR_FRACTION = 0.9
LAT_FRACTIONS = (0.5, 0.95)
LAT_Z = (1, 2)
K_PARTS = 4
MANIFEST_SCHEMA = "ionmc-v3009-topas-frozen-bundles-1"


class TopasIoError(ValueError):
    """A TOPAS output or bundle does not meet the frozen structure (fail closed)."""


# ----------------------------------------------------------------------------- bundle binding
def read_bundle(bundle_dir: Path, manifest: dict[str, Any] | None = None) -> dict[str, Any]:
    """The bundle's case.json; with ``manifest`` (the frozen bundle manifest) the sha256 of
    case.json and input.txt must equal the frozen entry."""
    bundle_dir = Path(bundle_dir)
    try:
        raw = (bundle_dir / "case.json").read_bytes()
        inp = (bundle_dir / "input.txt").read_bytes()
    except OSError as exc:
        raise TopasIoError(f"{bundle_dir}: bundle file missing ({exc})") from exc
    if manifest is not None:
        if manifest.get("schema") != MANIFEST_SCHEMA:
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


def _check_header(s: Any, what: str, quantity: str, units: tuple[str, ...], bins: tuple[int, int, int]) -> None:
    if s.quantity != quantity:
        raise TopasIoError(f"{what}: quantity {s.quantity!r}, expected {quantity!r}")
    if s.unit not in units:
        raise TopasIoError(f"{what}: unit {s.unit!r}, expected one of {units}")
    if tuple(s.bins) != bins:
        raise TopasIoError(f"{what}: bins {tuple(s.bins)}, expected {bins}")
    if "Sum" not in s.values:
        raise TopasIoError(f"{what}: no Sum statistic")


def _csv_curve(path: Path, quantity: str, units: tuple[str, ...], nz: int, histories: int) -> F64:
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
    _check_header(s, str(path), quantity, units, (1, 1, nz))
    return _clean(s.values["Sum"].reshape(nz), str(path)) / float(histories)


def read_idd(path: Path, nz: int, histories: int) -> F64:
    """Energy deposit per primary [MeV] in each of the ``nz`` depth bins (1 x 1 x nz CSV)."""
    return _csv_curve(Path(path), "EnergyDeposit", (EDEP_UNIT,), nz, histories)


def read_fluence_curve(path: Path, nz: int, histories: int) -> F64:
    """Fluence per primary [mm^-2] in each of the ``nz`` planes (1 x 1 x nz CSV)."""
    return _csv_curve(Path(path), "Fluence", FLUENCE_UNITS, nz, histories)


def read_lateral(bin_path: Path, nz: int, histories: int) -> F64:
    """Lateral fluence per primary [mm^-2], shape ``[20, 20, nz]`` (binary x-fastest float64)."""
    bin_path = Path(bin_path)
    hdr = bin_path.with_suffix(".binheader")
    if histories < 1:
        raise TopasIoError(f"{bin_path}: histories must be >= 1")
    try:
        s = parse_topas_binary(hdr.read_text(), bin_path.read_bytes(), str(bin_path), order="F")
    except (OSError, ParseError) as exc:
        raise TopasIoError(f"{bin_path}: {exc}") from exc
    _check_header(s, str(bin_path), "Fluence", FLUENCE_UNITS, (LAT_N, LAT_N, nz))
    return _clean(s.values["Sum"], str(bin_path)) / float(histories)


# ----------------------------------------------------------------------------- one part
def part_curves(outputs: Path, case: dict[str, Any], z_p: int, thin: bool) -> dict[str, Any]:
    """Per-primary curves of one part from the TOPAS output directory ``outputs`` (every file of
    ``case['expected_outputs']`` must exist)."""
    outputs = Path(outputs)
    missing = [f for f in case["expected_outputs"] if not (outputs / f).is_file()]
    if missing:
        raise TopasIoError(f"{outputs}: missing outputs {missing}")
    n = int(case["histories"])
    nz_idd, nz_flu = (20, 10) if thin else (400, 200)
    out: dict[str, Any] = {"idd": read_idd(outputs / "idd_edep.csv", nz_idd, n), "flu": {}, "lat": {}}
    for z in range(1, z_p + 1):
        out["flu"][z] = read_fluence_curve(outputs / f"flu_z{z}.csv", nz_flu, n)
    out["flu_prim_zp"] = read_fluence_curve(outputs / f"flu_prim_z{z_p}.csv", nz_flu, n)
    for z in LAT_Z:
        out["lat"][z] = read_lateral(outputs / f"lat_z{z}.bin", nz_flu, n)
    return out


def _lat_axes() -> tuple[F64, F64]:
    c = (np.arange(LAT_N) + 0.5) * LAT_PITCH_MM - 0.5 * LAT_N * LAT_PITCH_MM
    return c, c


def observables(cur: dict[str, Any], z_p: int, thin: bool) -> dict[str, Any]:
    """Scalar observables of (part-mean) curves; NaN where undefined (see :func:`jsonable`)."""
    flu, lat = cur["flu"], cur["lat"]
    out: dict[str, Any] = {}
    if thin:
        ent = float(np.mean(flu[z_p][:3]))
        out["thin_partial"] = {
            f"z{z_p - d}": (float(flu[z_p - d][-1]) / ent if ent > 0.0 else float("nan"))
            for d in (1, 2)
        }
        out["entrance_fluence_zp"] = ent
        return out
    z_idd = OBS.centres(cur["idd"].size, IDD_PITCH_MM)
    r80, r20, width = OBS.r80_r20(z_idd, cur["idd"])
    out.update({"r80_t_mm": r80, "r20_mm": r20, "r20_minus_r80_mm": width})
    if not math.isfinite(r80):
        return out
    out["tail_fractions"] = OBS.tail_fractions(z_idd, cur["idd"], r80)
    n = flu[z_p].size
    s_zp = OBS.survival(flu[z_p])
    # survival normalised to the entrance Z_P (all generations) for both, like the ionmc S(x)
    s_prim = cur["flu_prim_zp"] / float(np.mean(flu[z_p][:3]))
    k = OBS.plane_index(X_STAR_FRACTION * r80, 1.0, PLANE_PITCH_MM, n)
    out["s_xstar_all_gen"] = float(s_zp[k])
    out["s_xstar_primary_only"] = float(s_prim[k])
    out["plane_values"] = {
        f"z{z}": OBS.plane_values(flu[z], r80, PLANE_PITCH_MM) for z in range(1, z_p + 1)
    }
    xc, yc = _lat_axes()
    out["lateral_second_moment_mm2"] = {}
    for z in LAT_Z:
        m = OBS.lateral_second_moment(lat[z], xc, yc)
        out["lateral_second_moment_mm2"][f"z{z}"] = [
            float(m[OBS.plane_index(r80, f, PLANE_PITCH_MM, m.size)]) for f in LAT_FRACTIONS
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
        return {
            "idd": np.mean([p["idd"] for p in parts], axis=0),
            "flu": {z: np.mean([p["flu"][z] for p in parts], axis=0) for z in parts[0]["flu"]},
            "flu_prim_zp": np.mean([p["flu_prim_zp"] for p in parts], axis=0),
            "lat": {z: np.mean([p["lat"][z] for p in parts], axis=0) for z in LAT_Z},
        }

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
