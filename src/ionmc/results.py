"""Persisted result bundle ``ionmc.result/1`` (decision 0045 sections 1 and 2).

A bundle is a directory with ``result.json`` (strict canonical JSON), ``arrays.npz`` (deterministic
zip of ``.npy`` members), ``report.md`` and ``plots/*.svg`` (derived, :mod:`ionmc.report`).
:func:`save` writes it atomically from a :class:`~ionmc.simulation.Result`; :func:`load` reads
it fail-closed (:class:`ResultFormatError`) under explicit resource budgets and never
reconstructs transport internals or recomputes ``evidence_at_run``.

Scope: ``report.md`` and ``plots/*.svg`` are pure functions of ``result.json`` and the arrays
(:func:`ionmc.report.render_all`, plan V3-006 step S5); ``provenance`` is built by
:mod:`ionmc.provenance` (code identity, environment, data, models) and checked there against
the path set P before writing. No table values are ever persisted: array names are checked
against an allowlist.

Strictness of ``load``: unknown/missing fields are refused at every level of the blocks this
module defines; ``requested`` is checked by ``configio.validate_dict_structure``,
``input_manifest`` by key forms, ``effective`` and ``provenance`` against the DECLARED schema of
``ionmc._result_shapes`` (every nested field typed; open engine tables listed there) and bound to
``requested``, the run block and the arrays (see ``_check_effective_binding``).

Integrity is two-layered: the sha256 of every file (``files``; depends on the zlib level) and the
``content_sha256`` of every array (``dtype.str | shape | C-order bytes``; the digest of
:func:`ionmc.configio.array_content_sha256`, independent of compression); the content digests are
the authoritative identity of the data.
"""

from __future__ import annotations

import collections
import contextlib
import copy
import ctypes
import errno
import hashlib
import json
import math
import os
import re
import struct
import tempfile
import zipfile
import zlib
from collections.abc import Callable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field, fields, replace
from pathlib import Path
from typing import Any

import numpy as np

from ionmc import _result_schema_1_0 as frozen
from ionmc import _result_schema_1_1 as frozen11
from ionmc import _result_schema_1_2 as frozen12
from ionmc import _result_shapes as shapes
from ionmc import contract
from ionmc import provenance as prov
from ionmc import report as report_mod
from ionmc.config import SimulationConfig, a13_candidate_record, validate
from ionmc.configio import (
    SPOTS_ROLE,
    ConfigError,
    DatasetError,
    InputManifest,
    array_content_sha256,
    from_dict,
    manifest_for_api_config,
    reader_item_sha256s,
    sha256_canonical,
    spots_item_sha256,
    to_dict,
    validate_dict_structure,
)
from ionmc.errors import UnsupportedCombinationError
from ionmc.geometry import VoxelGeometry
from ionmc.influence import InfluenceMatrix, SpeciesInfluence, slice_name
from ionmc.lookup import LookupTable
from ionmc.physics.stopping_models import (
    DATASET_OF,
    ICRU_DATASET_ID,
    ICRU_MODEL_ID,
    ICRU_SPECIES,
    NIST_MODEL_ID,
    STOPPING_MODELS,
    _canonical,
    spec_sha256,
)
from ionmc.physics.stopping_selection import validate_identity_block
from ionmc.scoring import (
    reduce_batches,
    reduce_ratio,
)
from ionmc.simulation import (
    IonNuclearTransportCounters,
    IonTransportCounters,
    NuclearEnergyBalance,
    NuclearTransportCounters,
    Result,
    TransportCounters,
    _channel_sums,
)
from ionmc.sources import (
    CANONICAL_TABLE_COLUMNS,
    Beamlet,
    BeamletSet,
    canonical_table_of,
    canonical_table_sha256,
    envelope_of,
)
from ionmc.species import producible, species_by_name
from ionmc.transport.channels import (
    CLASS_LOCAL,
    CLASS_STEP,
    EXCLUDED_CHANNEL_NAME,
    LOCAL_PIECE_COUNT_NAME,
    PIECE_COUNT_NAME,
    _generation_range,
    _spectrum_spec,
    fe_exponent,
)
from ionmc.transport.species_raw import SpeciesBeamletRaw

SCHEMA = "ionmc.result"
# SCHEMA_VERSION is the FROZEN V3-006 schema 1.0 (readable, strict: rel 1e-9 for every precision);
# WRITTEN_SCHEMA_VERSION is what save() emits for EVERY run since V3-007 S6a fix 2 (schema 1.1 =
# 1.0 plus the optional beamlets/influence blocks; one written version, one rule per version).
SCHEMA_VERSION = "1.0"
# V3-009 S5a: the writer emits 1.2 for every run (decision 0047 section 13); 1.1 stays writable
# (explicit schema_version) except for an ion + nuclear run.
WRITTEN_SCHEMA_VERSION = frozen12.SCHEMA_VERSION
SCHEMA_VERSION_BEAMLETS = frozen11.SCHEMA_VERSION  # the 1.1 rules (1.2 inherits them)
KNOWN_VERSIONS = ("1.0", "1.1", "1.2")
KIND = "transport"
KIND_INFLUENCE = frozen11.KIND_INFLUENCE

MAX_TOTAL_BYTES = 8 * 2**30
MAX_ARRAY_BYTES = 4 * 2**30
MAX_JSON_BYTES = 16 * 2**20
MAX_DERIVED_BYTES = 64 * 2**20  # report.md and plots/*.svg, each and together
MAX_CENTRAL_DIRECTORY_BYTES = 2**20
MAX_JSON_TOKENS = 2_000_000
MAX_JSON_DEPTH = 64
MAX_NDIM = 4
MAX_NDIM_SPECTRUM_BATCH = 5  # (batch, x, y, z, energy bin) of a spectrum quantity's batch arrays
MAX_NPY_HEADER_BYTES = 1024
ZLIB_LEVEL = 6
_EOCD_WINDOW = 65_557

GRID_CONVENTION = (
    "origin = corner of voxel (0,0,0); C order [ix, iy, iz]; lengths in mm (decision 0037)"
)
UNIT_VOCABULARY = frozenset(
    {
        "MeV",
        "Gy",
        "g",
        "mm",
        "mm^-2",
        "keV/um",
        "MeV/mm",
        "g/cm3",
        "1",
        "bool",
        "count",
        "channel-unit",
    }
)
UNITS_TABLE = {
    "energy": "MeV",
    "dose": "Gy",
    "length": "mm",
    "mass": "g",
    "density": "g/cm3",
    "let": "keV/um",
    "fluence": "mm^-2",
    "counts": "count",
    "dimensionless": "1",
    "mask": "bool",
}

# array-name allowlist: (base, units, definition) of every persisted array
# schema 1.2, ion + nuclear runs only (decision 0047 rule E): one slice per (Z, class), last axis
SPECIES_GRID_ARRAYS: dict[str, tuple[str, str]] = {
    "species_energy_mev": ("MeV", "mean deposited energy per primary history, per species slice"),
    "species_dose_gy": ("Gy", "dose per primary history, per species slice (NaN where mass is 0)"),
}
GRID_ARRAYS: dict[str, tuple[str, str]] = {
    "energy_mev": ("MeV", "mean deposited energy per primary history"),
    "energy_std_mev": ("MeV", "standard error of the mean of energy_mev (batch statistics)"),
    "dose_gy": ("Gy", "dose per primary history (NaN where the voxel mass is 0)"),
    "dose_std_gy": ("Gy", "standard error of the mean of dose_gy"),
    "relative_uncertainty": ("1", "std / mean (NaN where the mean is 0)"),
    "defined_mask": ("bool", "positive mean energy and positive voxel mass"),
    "mass_g": ("g", "exact voxel mass"),
    "n_nonzero_batches": ("count", "batches with a nonzero sum"),
    "sparse_mask": ("bool", "defined voxels with fewer than B/2 nonzero batches"),
    "batch_energy_mev": ("MeV", "per-batch energy estimates E_b / (N/B)"),
}
QUANTITY_ARRAYS = ("mean", "std", "defined_mask", "n_nonzero", "rounding_bound")
# per-batch numerator and denominator channel sums of a quantity (decision 0045 amendment A-2)
QUANTITY_BATCH_ARRAYS = ("batch_num", "batch_den")
GEOMETRY_ARRAYS: dict[str, tuple[str, str]] = {
    "material_index": ("1", "index of the voxel material in the geometry material list"),
    "density_g_cm3": ("g/cm3", "per-voxel density override"),
}
DIAGNOSTIC_ARRAYS: dict[str, tuple[str, str]] = {
    "end_position_mm": ("mm", "track end position"),
    "end_code": ("1", "track end reason code"),
    "end_direction": ("1", "track end unit direction"),
    "control_residual": ("1", "control residual per track"),
    "control_displacement": ("1", "control displacement per track"),
    "end_energy_mev": ("MeV", "track end kinetic energy"),
    "escape_history": ("count", "history index of an escaping particle"),
    "escape_position_mm": ("mm", "escape position"),
    "escape_direction": ("1", "escape unit direction"),
    "escape_energy_mev": ("MeV", "escape kinetic energy"),
    "trace_end_history": ("count", "traced history index"),
    "trace_end_code": ("1", "end code of a traced history"),
    "trace_end_energy_mev": ("MeV", "end energy of a traced history"),
}
EFFECTIVE_TOP_KEYS = shapes.EFFECTIVE_TOP_KEYS
STAT_TEXT = {
    "normalisation": "per primary history",
    "uncertainty": (
        "batch standard error of the mean over B batches (history h in batch h mod B); "
        "ratio quantities by the delta method (decision 0040)"
    ),
    "defined_mask": "positive mean energy and positive voxel mass",
    "sparse_mask": "defined voxels with fewer than B/2 nonzero batches",
}
LOW_BATCH_COUNT = 10  # GridResult.low_batch_count is n_batches < 10 (simulation.py)
_ALLOWED_DTYPES = frozenset({"<f8", "<f4", "<i4", "<i8", "<u4", "|b1", "|u1", "|i1"})
_NAME_RE = re.compile(r"^[a-z0-9_-]{1,64}$")
_MEMBER_RE = re.compile(r"^[a-z0-9_-]{1,64}\.npy$")
_FILE_RE = re.compile(r"^(?:[a-z0-9_-]{1,64}\.[a-z0-9]{1,8}|plots/[a-z0-9_-]{1,64}\.svg)$")
_SHA_RE = re.compile(r"^[0-9a-f]{64}$")
_TOKEN_RE = re.compile(
    rb'"(?:[^"\\]++|\\.)*+"|-?[0-9][0-9.eE+\-]*+|true|false|null|[{}\[\]:,]', re.DOTALL
)


class ResultFormatError(Exception):
    """A result bundle is malformed, tampered with, unsafe or over budget (fail closed)."""


def _fail(msg: str) -> ResultFormatError:
    return ResultFormatError(msg)


# ---------------------------------------------------------------------------------------------
# safe names and canonical JSON


def safe_name(raw: str, used: set[str], maxlen: int = 20) -> str:
    """Map a user name to ``[a-z0-9_-]`` (lower case, <= ``maxlen``); collisions get an index
    suffix. ``used`` is updated."""
    base = re.sub(r"[^a-z0-9_-]+", "-", str(raw).lower()).strip("-")[:maxlen] or "x"
    name, i = base, 1
    while name in used:
        suffix = f"-{i}"
        name = base[: maxlen - len(suffix)] + suffix
        i += 1
    used.add(name)
    return name


def canonical_bytes(doc: Any) -> bytes:
    """Canonical result.json bytes: sorted keys, two-space indent, UTF-8, one final newline."""
    try:
        text = json.dumps(doc, allow_nan=False, sort_keys=True, indent=2, ensure_ascii=False)
        return text.encode("utf-8") + b"\n"
    except (ValueError, TypeError, UnicodeEncodeError) as exc:
        raise _fail(f"result document is not strict JSON: {exc}") from exc


def _sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def _sha256_path(path: Path) -> tuple[str, int]:
    h, n = hashlib.sha256(), 0
    with open(path, "rb") as fh:
        while chunk := fh.read(1 << 20):
            h.update(chunk)
            n += len(chunk)
    return h.hexdigest(), n


def _scalar(value: float | None, units: str, reason: str = "") -> dict[str, Any]:
    if value is None or not math.isfinite(value):
        return {"value": None, "status": "undefined", "reason": reason, "units": units}
    return {"value": float(value), "units": units}


# ---------------------------------------------------------------------------------------------
# catalogue (writer side)


@dataclass(frozen=True)
class _Arr:
    name: str
    data: np.ndarray[Any, Any]
    axes: tuple[str, ...]
    grid: str | None
    units: str
    definition: str
    origin: dict[str, Any]

    def entry(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "dtype": self.data.dtype.str,
            "shape": [int(n) for n in self.data.shape],
            "axes": list(self.axes),
            "grid": self.grid,
            "units": self.units,
            "definition": self.definition,
            "content_sha256": array_content_sha256(self.data),
            "origin": self.origin,
        }


_SPATIAL = ("x", "y", "z")
#: [2026-12-05, V3-009 S6b-2] raw LS2 sub-accumulators of a quantity: ``batch_sub_NN`` (NN = the
#: position in ``recombined_from``), int64 ``[n_batches, *grid]`` in units of the sub's quantum
_SUB_ARRAY_RE = re.compile(r"batch_sub_\d\d")


def _member_pattern(origin: Mapping[str, Any]) -> re.Pattern[str] | None:
    kind, arr = origin.get("kind"), origin.get("array")
    if not isinstance(arr, str):
        return None
    sn = r"[a-z0-9_-]{1,20}"
    if kind == "grid" and (arr in GRID_ARRAYS or arr in SPECIES_GRID_ARRAYS):
        return re.compile(rf"grid__{sn}__{re.escape(arr)}")
    if kind == "quantity" and (
        arr in (*QUANTITY_ARRAYS, *QUANTITY_BATCH_ARRAYS) or _SUB_ARRAY_RE.fullmatch(arr)
    ):
        return re.compile(rf"grid__{sn}__q__{sn}__{re.escape(arr)}")
    if kind == "geometry" and arr in GEOMETRY_ARRAYS:
        return re.compile(rf"geometry__{re.escape(arr)}")
    if kind == "diagnostic" and (arr in DIAGNOSTIC_ARRAYS or arr.startswith("trace_")):
        return re.compile(rf"diag__{re.escape(arr)}")
    if kind == "influence" and arr in frozen11.INFLUENCE_ARRAYS:
        sp = origin.get("name")  # schema 1.2: the species slice s00..s15 of an ion + nuclear run
        if sp is None:
            return re.compile(rf"influence__{re.escape(arr)}")
        if isinstance(sp, str) and re.fullmatch(r"s(0[0-9]|1[0-5])", sp):
            return re.compile(rf"influence__{sp}__{re.escape(arr)}")
        return None
    if kind == "beamlet" and (
        arr in frozen11.BEAMLET_ARRAYS
        or arr in frozen.NUCLEAR_TALLY_NAMES
        or arr in frozen12.ION_NUCLEAR_BALANCE_KEYS
    ):
        return re.compile(rf"beamlet__{re.escape(arr)}")
    return None


def _trace_columns() -> tuple[str, ...]:
    from ionmc.transport.tally import TRACE_COLUMNS

    return tuple(TRACE_COLUMNS)


def _unit_ok(units: str, origin: Mapping[str, Any]) -> bool:
    if units in UNIT_VOCABULARY:
        return True
    if units in frozen11.EXTRA_UNITS and origin.get("kind") in frozen11.ORIGIN_KINDS:
        return True
    q = origin.get("quantity")
    return bool(
        origin.get("kind") == "quantity"
        and isinstance(q, str)
        and q.startswith("lookup_")
        and units
        and units.isprintable()
    )


def check_allowlist(entries: list[dict[str, Any]]) -> None:
    """Refuse any array name outside the allowlist (never persisted: table arrays)."""
    seen: set[str] = set()
    for e in entries:
        name, origin = e.get("name"), e.get("origin")
        if not isinstance(name, str) or not isinstance(origin, Mapping):
            raise _fail(f"catalogue entry without name or origin: {e!r}")
        pat = _member_pattern(origin)
        if pat is None or not pat.fullmatch(name):
            raise _fail(f"array {name!r} is not in the persisted-array allowlist")
        if origin.get("kind") == "diagnostic" and origin["array"].startswith("trace_"):
            if origin["array"][len("trace_") :] not in _trace_columns() and (
                origin["array"] not in DIAGNOSTIC_ARRAYS
            ):
                raise _fail(f"array {name!r} is not in the persisted-array allowlist")
        if name in seen:
            raise _fail(f"duplicate array name {name!r}")
        seen.add(name)
        if not _MEMBER_RE.fullmatch(name + ".npy"):
            raise _fail(f"unsafe array name {name!r}")
        if not _unit_ok(str(e.get("units")), origin):
            raise _fail(f"array {name!r}: units {e.get('units')!r} outside the vocabulary")


def _shaped_sums(eff: Any, ch: Any, ci: int, shape: tuple[int, ...]) -> np.ndarray[Any, Any]:
    """Per-batch sums of channel ``ci`` as ``[B, *grid, (bins)]``."""
    a = _channel_sums(eff, ch, ci)
    bins = a.shape[1] // int(np.prod(shape[1:]))
    return np.ascontiguousarray(a.reshape((*shape, bins) if bins > 1 else shape))


def _quantity_batches(
    result: Result,
) -> dict[tuple[str, str], tuple[np.ndarray[Any, Any], np.ndarray[Any, Any] | None]]:
    """Per-batch numerator (and denominator) channel sums ``[B, *grid, (bins)]`` of every quantity
    of every grid, from the run's channel accumulators; empty without them."""
    eff, ch = result.effective_config, result.channel_raw
    plan = eff.channels
    out: dict[tuple[str, str], tuple[np.ndarray[Any, Any], np.ndarray[Any, Any] | None]] = {}
    if plan is None or ch is None:
        return out
    nb = result.n_batches
    for gi, g in enumerate(eff.requested.scoring):

        def put(name: str, num: int, den: int | None, g: Any = g) -> None:
            sh = (nb, *g.shape)
            out[(g.name, name)] = (
                _shaped_sums(eff, ch, num, sh),
                None if den is None else _shaped_sums(eff, ch, den, sh),
            )

        for qd in plan.quantities:
            if qd.request.grid == g.name:
                put(qd.request.name, qd.numerator, qd.denominator)
        for ci in plan.channel_index("E", gi):
            if plan.channels[ci].class_mask == CLASS_LOCAL:
                put(EXCLUDED_CHANNEL_NAME, ci, None)
        put(PIECE_COUNT_NAME, plan.count_channel(gi, CLASS_STEP), None)
        put(LOCAL_PIECE_COUNT_NAME, plan.count_channel(gi, CLASS_LOCAL), None)
    return out


def _lookup_plan(result: Result) -> list[dict[str, Any]]:
    """Per FE channel the largest table value ``f_max`` of the species the channel selects (the
    value its quantum and bound rest on; ``EffectiveConfig.summary`` carries only ``k`` and the
    bound). Persisted in ``effective_extra.lookup_plan`` so that the reader can bind the plan."""
    eff = result.effective_config
    plan = eff.channels
    if plan is None:
        return []
    cfg = eff.requested
    prod = {s for s, _ in producible(cfg.source.projectile, cfg.physics.nuclear)}
    out: list[dict[str, Any]] = []
    for ci, c in enumerate(plan.channels):
        if c.kind != "FE":
            continue
        table = plan.lookups[c.lookup]
        ids = {i for i, v in enumerate(c.species) if v}
        names = [n for n in table.values if n in prod and species_by_name(n).id in ids]
        f_max = float(max(float(table.values[n].max()) for n in names))
        if fe_exponent(f_max) != c.k:
            raise _fail(f"lookup channel {ci}: f_max {f_max!r} disagrees with the compiled quantum")
        out.append({"channel": ci, "lookup": table.name, "f_max": f_max})
    return out


def _sub_accumulators(result: Result, grid: Any, qname: str) -> list[np.ndarray[Any, Any]]:
    """Raw int64 sub-accumulators ``[B, *grid]`` of the LS2 numerator of quantity ``qname`` of an
    ion + nuclear run, in the order of ``recombined_from`` (empty for every other quantity)."""
    eff, ch = result.effective_config, result.channel_raw
    plan = eff.channels
    if plan is None or ch is None:
        return []
    for qd in plan.quantities:
        if qd.request.grid == grid.name and qd.request.name == qname:
            c = plan.channels[qd.numerator]
            return [
                np.ascontiguousarray(
                    ch.acc[
                        :, plan.channels[j].offset : plan.channels[j].offset + plan.channels[j].size
                    ].reshape(result.n_batches, *np.shape(grid.energy_mev))
                )
                for j in c.recombined_from
            ]
    return []


def _collect_arrays(result: Result, persist_batches: bool) -> list[_Arr]:
    out: list[_Arr] = []
    qbatch = _quantity_batches(result) if persist_batches else {}
    used_g: set[str] = set()
    for g in result.grids:
        gs = safe_name(g.name, used_g)
        used_q: set[str] = set()
        for base, (units, definition) in GRID_ARRAYS.items():
            if base == "batch_energy_mev" and not persist_batches:
                continue
            axes = (("batch",) if base == "batch_energy_mev" else ()) + _SPATIAL
            out.append(
                _Arr(
                    f"grid__{gs}__{base}",
                    np.ascontiguousarray(getattr(g, base)),
                    axes,
                    g.name,
                    units,
                    definition,
                    {"kind": "grid", "grid": g.name, "array": base},
                )
            )
        for base, (units, definition) in SPECIES_GRID_ARRAYS.items():
            data = getattr(g, base)
            if data is None:
                continue
            out.append(
                _Arr(
                    f"grid__{gs}__{base}",
                    np.ascontiguousarray(data),
                    (*_SPATIAL, "species"),
                    g.name,
                    units,
                    definition,
                    {"kind": "grid", "grid": g.name, "array": base},
                )
            )
        for qi, (qname, q) in enumerate(g.quantities.items()):
            qs = safe_name(qname, used_q)
            axes = _SPATIAL + (("energy_bin",) if np.ndim(q.mean) == 4 else ())
            for base in QUANTITY_ARRAYS:
                units = {"defined_mask": "bool", "n_nonzero": "count"}.get(base, q.units)
                out.append(
                    _Arr(
                        f"grid__{gs}__q__{qs}__{base}",
                        np.ascontiguousarray(getattr(q, base)),
                        axes,
                        g.name,
                        units,
                        f"{q.definition} [{base}]",
                        {
                            "kind": "quantity",
                            "grid": g.name,
                            "name": q.name,
                            "quantity": q.quantity,
                            "index": qi,
                            "array": base,
                        },
                    )
                )
            if (g.name, qname) in qbatch:
                for jj, sub in enumerate(_sub_accumulators(result, g, qname)):
                    out.append(
                        _Arr(
                            f"grid__{gs}__q__{qs}__batch_sub_{jj:02d}",
                            sub,
                            ("batch", *axes),
                            g.name,
                            "count",
                            f"{q.definition} [batch_sub_{jj:02d}]",
                            {
                                "kind": "quantity",
                                "grid": g.name,
                                "name": q.name,
                                "quantity": q.quantity,
                                "index": qi,
                                "array": f"batch_sub_{jj:02d}",
                            },
                        )
                    )
                num, den = qbatch[(g.name, qname)]
                for base, data in (("batch_num", num), ("batch_den", den)):
                    if data is None:
                        continue
                    out.append(
                        _Arr(
                            f"grid__{gs}__q__{qs}__{base}",
                            data,
                            ("batch", *axes),
                            g.name,
                            "channel-unit",
                            f"{q.definition} [{base}]",
                            {
                                "kind": "quantity",
                                "grid": g.name,
                                "name": q.name,
                                "quantity": q.quantity,
                                "index": qi,
                                "array": base,
                            },
                        )
                    )
    geom = result.effective_config.geometry
    if isinstance(geom, VoxelGeometry):
        for base in GEOMETRY_ARRAYS:
            arr = geom.material_index if base == "material_index" else geom.density_g_cm3
            if arr is None:
                continue
            units, definition = GEOMETRY_ARRAYS[base]
            out.append(
                _Arr(
                    f"geometry__{base}",
                    np.ascontiguousarray(arr),
                    _SPATIAL,
                    None,
                    units,
                    definition,
                    {"kind": "geometry", "array": base},
                )
            )
    out.extend(_diagnostic_arrays(result))
    if isinstance(result.requested_config.source, BeamletSet):
        out.extend(_beamlet_arrays(result))
    return out


def _bl_arr(
    prefix: str, base: str, data: Any, table: Mapping[str, Any], species: str | None = None
) -> _Arr:
    dtype, units, axes, definition = table[base]
    a = np.ascontiguousarray(data, dtype=np.dtype(dtype))
    kind = "influence" if prefix == "influence" else "beamlet"
    origin = {"kind": kind, "array": base}
    if species is None:
        return _Arr(f"{prefix}__{base}", a, axes, None, units, definition, origin)
    origin["name"] = species  # schema 1.2 species slice "s<idx>" of the influence arrays
    return _Arr(f"{prefix}__{species}__{base}", a, axes, None, units, definition, origin)


def _influence_matrix(result: Result) -> InfluenceMatrix | SpeciesInfluence:
    """The canonical CSC matrix of a beamlet run with ``InfluenceOptions`` (from the sparse exact
    accumulations of ``result.beamlet_raw``, plan section B.4/B.5); a :class:`SpeciesInfluence`
    (composite + 16 slices, V3-009 S5b) for an ion + nuclear run."""
    cfg = result.requested_config
    inf, raw = cfg.influence, result.beamlet_raw
    assert inf is not None and isinstance(cfg.source, BeamletSet)
    if raw is None or not raw.accumulations:
        raise _fail("influence was requested but the result carries no influence accumulations")
    g = next((x for x in result.grids if x.name == inf.grid), None)
    if g is None:
        raise _fail(f"influence grid {inf.grid!r} is not a scoring grid of the result")
    kw: dict[str, Any] = {
        "grid_shape": g.energy_mev.shape, "mass_g": g.mass_g, "n_batches": result.n_batches,
        "threshold_rel": inf.threshold_rel, "persist_batches": inf.persist_batches,
        "weights": [b.weight for b in cfg.source.beamlets],
        "labels": [b.label for b in cfg.source.beamlets],
    }  # fmt: skip
    if result.ion_nuclear_tallies:
        if not isinstance(raw, SpeciesBeamletRaw):
            raise _fail("an ion + nuclear influence run must carry its species accumulations")
        return SpeciesInfluence.from_accumulation(raw, **kw)
    return InfluenceMatrix.from_accumulation(raw, **kw)


def _beamlet_arrays(result: Result) -> list[_Arr]:
    """``beamlet__*`` (table-derived arrays and per-beamlet balances) and, with influence,
    ``influence__*`` arrays of a beamlet run (schema 1.1)."""
    cfg = result.requested_config
    bs = cfg.source
    assert isinstance(bs, BeamletSet)
    raw = result.beamlet_raw
    if raw is None or len(raw.balances) != bs.n_beamlets:
        raise _fail("a beamlet run must carry one balance per beamlet (result.beamlet_raw)")
    inf = cfg.influence
    n_grids = len(cfg.scoring)
    bal = raw.balances
    t = frozen11.BEAMLET_ARRAYS
    w = [b.weight for b in bs.beamlets]
    cols: dict[str, Any] = {
        "direction": bs.unit_directions(),
        "offsets": bs.offsets(),
        "histories": np.array([b.n_histories for b in bs.beamlets], dtype=np.int64),
        "weights": np.array([0.0 if x is None else float(x) for x in w], dtype=np.float64),
        "weights_defined": np.array([x is not None for x in w], dtype=bool),
        "initial_mev": [b.tallies["initial"] for b in bal],
        "deposited_mev": [b.deposited_mev for b in bal],
        "cutoff_mev": [b.tallies["cutoff"] for b in bal],
        "escaped_mev": [b.tallies["escaped"] for b in bal],
        "truncated_mev": [b.tallies["truncated"] for b in bal],
        "unaccounted_mev": [b.tallies["unaccounted"] for b in bal],
        "closure_residual_mev": [b.closure_residual_mev for b in bal],
        "outside_mev": [list(b.outside_mev) for b in bal],
        "quantization_mev": [list(b.quantization_mev) or [0.0] * n_grids for b in bal],
    }
    out: list[_Arr] = []
    for base, data in cols.items():
        shape = (bs.n_beamlets, n_grids) if base in frozen11.BEAMLET_PER_GRID else None
        a = np.asarray(data, dtype=np.dtype(t[base][0]))
        out.append(_bl_arr("beamlet", base, a.reshape(shape) if shape else a, t))
    if inf is not None:
        ing = [b.in_grid_mev for b in bal]
        if any(x is None for x in ing):
            raise _fail("influence was requested but a beamlet balance has no in-grid energy")
        out.append(_bl_arr("beamlet", "in_grid_mev", ing, t))
    if cfg.physics.nuclear:
        nuc_t = {n: frozen11.nuclear_entry(n) for n in frozen.NUCLEAR_TALLY_NAMES}
        for n in frozen.NUCLEAR_TALLY_NAMES:
            out.append(_bl_arr("beamlet", n, [b.tallies[n] for b in bal], nuc_t))
    if result.ion_nuclear_tallies:  # 1.2: the per-beamlet ion + nuclear balance terms
        for n in frozen12.ION_NUCLEAR_BALANCE_KEYS:
            out.append(_bl_arr("beamlet", n, [b.tallies[n] for b in bal],
                               {n: frozen12.beamlet_entry(n)}))  # fmt: skip
    if inf is not None:
        mm = _influence_matrix(result)
        comp = mm.composite if isinstance(mm, SpeciesInfluence) else mm
        mats: list[tuple[str | None, InfluenceMatrix]] = [(None, comp)]
        if isinstance(mm, SpeciesInfluence):
            mats += [(slice_name(i), m) for i, m in enumerate(mm.slices)]
        ti = frozen11.INFLUENCE_ARRAYS
        for sp, m in mats:
            for base in ti:
                if base == "batch_energy_mev":
                    if m.batch_energy_mev is not None:
                        out.append(_bl_arr("influence", base, m.batch_energy_mev, ti, sp))
                    continue
                out.append(_bl_arr("influence", base, getattr(m, base), ti, sp))
    return out


def _diagnostic_arrays(result: Result) -> list[_Arr]:
    out: list[_Arr] = []
    cols = _trace_columns()
    for key, val in result.diagnostics.items():
        if key in ("nuclear", "trace_columns"):
            continue
        if key == "trace" and isinstance(val, Mapping):
            for col, data in val.items():
                if col not in cols:
                    raise _fail(f"diagnostic trace column {col!r} is not in the allowlist")
                out.append(_diag(f"trace_{col}", data, "1", "trace column " + str(col)))
            continue
        if key not in DIAGNOSTIC_ARRAYS:
            raise _fail(f"diagnostic array {key!r} is not in the persisted-array allowlist")
        units, definition = DIAGNOSTIC_ARRAYS[key]
        out.append(_diag(key, val, units, definition))
    return out


def _diag(key: str, data: Any, units: str, definition: str) -> _Arr:
    a = np.ascontiguousarray(np.asarray(data))
    axes = ("record",) + tuple(f"c{i}" for i in range(a.ndim - 1))
    return _Arr(
        f"diag__{key}", a, axes, None, units, definition, {"kind": "diagnostic", "array": key}
    )


# ---------------------------------------------------------------------------------------------
# deterministic npz


def write_npz(path: Path, arrays: list[_Arr], zlib_level: int = ZLIB_LEVEL) -> None:
    """Write ``arrays`` (catalogue order) as a deterministic zip of ``.npy`` members."""
    with zipfile.ZipFile(
        path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=zlib_level, allowZip64=True
    ) as zf:
        for a in sorted(arrays, key=lambda x: x.name):
            zi = zipfile.ZipInfo(a.name + ".npy", date_time=(1980, 1, 1, 0, 0, 0))
            zi.compress_type = zipfile.ZIP_DEFLATED
            zi._compresslevel = zlib_level  # type: ignore[attr-defined]
            zi.create_system = 3
            zi.external_attr = 0o600 << 16
            with zf.open(zi, "w", force_zip64=a.data.nbytes > 2**30) as fh:
                np.lib.format.write_array(fh, a.data, allow_pickle=False)


# ---------------------------------------------------------------------------------------------
# document blocks


def _strip(obj: Any, keys: frozenset[str]) -> Any:
    if isinstance(obj, Mapping):
        return {k: _strip(v, keys) for k, v in obj.items() if k not in keys}
    if isinstance(obj, list | tuple):
        return [_strip(v, keys) for v in obj]
    return obj


def _profile_axis(direction: Any) -> int:
    d = [abs(float(c)) for c in direction]
    return d.index(max(d))


def _material_def(m: Any) -> dict[str, Any]:
    st = m.sternheimer
    return {
        "name": m.name,
        "density_g_cm3": m.density_g_cm3,
        "mass_fractions": {k: float(v) for k, v in sorted(m.mass_fractions.items())},
        "I_eV_requested": m.I_eV,
        "I_eV_effective": float(math.exp(m.ln_I)),
        "sternheimer": None
        if st is None
        else {k: float(getattr(st, k)) for k in ("x0", "x1", "cbar", "a", "m")},
        "source": m.source,
    }


def _balance(result: Result) -> dict[str, Any]:
    eb = result.energy_balance
    d: dict[str, Any] = {
        f.name: (
            list(getattr(eb, f.name))
            if isinstance(getattr(eb, f.name), tuple)
            else getattr(eb, f.name)
        )
        for f in fields(eb)
        if f.name != "nuclear_mev"
    }
    d["closure_residual_mev"] = eb.closure_residual_mev
    if isinstance(eb, NuclearEnergyBalance):
        nuc = {k: float(v) for k, v in sorted(eb.nuclear_mev.items())}
        if result.ion_nuclear_tallies:  # 1.2: the six nuclear keys plus the ion + nuclear block
            nuc.pop(frozen12.ION_NUCLEAR_ADDITIVE, None)
            d["ion_nuclear_mev"] = {
                k: float(result.ion_nuclear_tallies[k]) for k in frozen12.ION_NUCLEAR_BALANCE_KEYS
            }
        d["nuclear_mev"] = nuc
    return d


def _cons5(counters: Mapping[str, int], initial: float, above: float, n: int) -> dict[str, Any]:
    """``counters_summary`` (src/ionmc/transport/run.py) of the persisted counters, the initial
    energy, the above-domain energy and N: the one place the CONS-5 bounds are read from."""
    from types import SimpleNamespace

    from ionmc.transport.run import counters_summary

    raw = SimpleNamespace(
        counters=dict(counters), tallies={"initial": initial, "fragment_above_domain_energy": above}
    )
    return counters_summary(raw, n)


def _path_terms(result: Result) -> dict[str, dict[str, float]]:
    """Per-species path-bound terms of the run (empty without scoring tallies), read from the
    effective ``tallies.bounds`` keys ``path_term:<species>:<field>``."""
    ch = result.effective_config.channels
    out: dict[str, dict[str, float]] = {}
    for k, v in sorted(({} if ch is None else ch.bounds).items()):
        if k.startswith("path_term:"):
            _, sp, field = k.split(":")
            if sp != "energy":  # the v2 energy term lives in tallies.bounds (_check_path_terms)
                out.setdefault(sp, {})[field] = float(v)
    return out


def _ion_nuclear_accounting(result: Result) -> dict[str, Any]:
    t, eb = result.ion_nuclear_tallies, result.energy_balance
    initial = eb.initial_mev
    out: dict[str, Any] = {f"m_num_{s}": float(t[f"m_num_{s}"]) for s in "pdt"}
    for s in "pdt":
        out[f"M_{s}_estimate"] = out[f"m_num_{s}"] / initial
    out["M_estimate"] = sum(out[f"M_{s}_estimate"] for s in "pdt")
    out["kappa_z1"] = float(result.effective_config.ion_nuclear.kappa_z1)  # type: ignore[union-attr]
    from ionmc.transport.ion_path_terms import PATH_TERMS_RULE

    out["path_terms_rule"] = PATH_TERMS_RULE  # [2026-12-01, V3-009 S6a: path-term provenance]
    out["path_terms"] = _path_terms(result)
    out["lookup_z_keys"] = {  # [2026-12-02, V3-009 S6b: lookup Z-key provenance]
        lk.name: {k: list(v) for k, v in lk.z_key_expansion.items()}
        for lk in (
            ()
            if result.effective_config.channels is None
            else result.effective_config.channels.lookups
        )
        if lk.z_key_expansion
    }
    out["cons5"] = _cons5(
        result.counters.as_dict(), initial, float(t["fragment_above_domain_energy"]),
        result.n_histories,
    )  # fmt: skip
    return out


def _grid_stats(result: Result) -> list[dict[str, Any]]:
    out = []
    for g in result.grids:
        m = np.asarray(g.defined_mask, dtype=bool)
        any_def = bool(m.any())
        why = "no voxel has positive mean energy and mass"
        dmax = float(np.max(g.dose_gy[m])) if any_def else None
        rmax = float(np.max(g.relative_uncertainty[m])) if any_def else None
        out.append(
            {
                "name": g.name,
                "valid": bool(g.valid),
                "low_batch_count": bool(g.low_batch_count),
                "shape": [int(n) for n in g.energy_mev.shape],
                "n_defined_voxels": int(m.sum()),
                "n_sparse_voxels": int(np.asarray(g.sparse_mask).sum()),
                "energy_total_mev": _scalar(float(np.sum(g.energy_mev)), "MeV"),
                "dose_max_gy": _scalar(dmax, "Gy", why),
                "relative_uncertainty_max": _scalar(rmax, "1", why),
            }
        )
    return out


def _cache_dir_fields(stopping: Mapping[str, Any]) -> tuple[Any, str]:
    cd = stopping.get("cache_dir")
    if cd is None:
        return None, "not-used"
    if os.environ.get("IONMC_CACHE_DIR") == cd:
        return cd, "IONMC_CACHE_DIR"
    if str(Path.home() / ".cache" / "ionmc") == cd:
        return cd, "default"
    return cd, "explicit"


def _quantity_batch_status(
    result: Result, arrays: list[_Arr], persist_batches: bool
) -> dict[str, str]:
    if any(a.origin.get("array") == "batch_num" for a in arrays):
        return {"status": "persisted"}
    if not persist_batches:
        reason = "user option persist_batches=false"
    elif not any(g.quantities for g in result.grids):
        reason = "the result has no tally quantities"
    else:
        reason = "the result carries no channel accumulators"
    return {"status": "not-persisted", "reason": reason}


def _snapshot(result: Result) -> Mapping[str, Any]:
    snap = result.environment.get("provenance_snapshot")
    return snap if isinstance(snap, Mapping) else {}


def _code_at_run(result: Result) -> dict[str, Any]:
    """The code identity captured when the run was made; the save-time package tree oid is
    recorded as ``saved_with`` only when it differs (never overwriting the run-time identity)."""
    snap = _snapshot(result).get("code")
    code = dict(snap) if isinstance(snap, Mapping) else prov.code_identity()
    now = prov.package_tree_oid()
    if now != code.get("package_tree_oid"):
        code["saved_with"] = now
    return code


def _environment_at_run(result: Result) -> dict[str, Any]:
    snap = _snapshot(result).get("environment")
    return dict(snap) if isinstance(snap, Mapping) else prov.environment_block()


def _snap_or(result: Result, key: str, fallback: Callable[[], dict[str, Any]]) -> dict[str, Any]:
    snap = _snapshot(result).get(key)
    return copy.deepcopy(dict(snap)) if isinstance(snap, Mapping) else fallback()


def _discarded_summary(
    count: np.ndarray[Any, Any], frac: np.ndarray[Any, Any], defined: np.ndarray[Any, Any]
) -> dict[str, Any]:
    """The ``influence.discarded`` summary (per-beamlet arrays: ``influence__discarded_*``)."""
    mf = float(np.max(frac[defined])) if bool(defined.any()) else None
    return {
        "n_beamlets_with_discards": int((count > 0).sum()),
        "total_count": sum(int(c) for c in count.tolist()),  # Python ints: never an int64 wrap
        "max_fraction": _scalar(mf, "1", "no beamlet has in-grid energy"),
        "per_beamlet": "influence__discarded_* arrays (NaN fraction where the mask is false)",
    }


def _batches_record(persisted: bool) -> dict[str, str]:
    if persisted:
        return {"status": "persisted"}
    return {"status": "not-persisted", "reason": "user option persist_batches=false"}


def _beamlets_block(cfg: Any, requested: Mapping[str, Any]) -> dict[str, Any]:
    bs = cfg.source
    return {
        "n_beamlets": bs.n_beamlets,
        "n_histories_total": bs.n_histories_total,
        "offsets": [int(x) for x in bs.offsets()],
        "table_sha256": bs.canonical_sha256(),
        "table_columns": list(CANONICAL_TABLE_COLUMNS),
        "unit_direction_status": frozen11.UNIT_DIRECTION_STATUS,
        "profile_axis_source": frozen11.BEAMLET_PROFILE_AXIS_TEXT,
        "balances": frozen11.BEAMLET_BALANCE_TEXT,
        "rows": copy.deepcopy(requested["source"]["beamlets"]),
    }


def _influence_block(
    result: Result, summary: Mapping[str, Any], arrays: list[_Arr]
) -> dict[str, Any]:
    cfg = result.requested_config
    inf = cfg.influence
    assert inf is not None
    g = next(x for x in cfg.scoring if x.name == inf.grid)
    by = {
        a.origin["array"]: a.data
        for a in arrays
        if a.origin["kind"] == "influence" and "name" not in a.origin  # the composite arrays
    }
    es = summary["influence"]
    return {
        "grid": inf.grid,
        "shape": [int(n) for n in g.shape],
        "n_voxels": int(np.prod(g.shape)),
        "representation": frozen11.REPRESENTATION,
        "units": frozen11.INFLUENCE_UNITS,
        "normalisation": frozen11.INFLUENCE_NORMALISATION,
        "threshold_rel": inf.threshold_rel,
        "group_size": es["group_size"],
        "group_size_origin": es["group_size_origin"],
        "persist_batches": inf.persist_batches,
        "batches": _batches_record("batch_energy_mev" in by),
        "n_batches": result.n_batches,
        "nnz": int(by["voxel"].shape[0]),
        "discarded": _discarded_summary(
            by["discarded_count"], by["discarded_fraction"], by["discarded_fraction_defined"]
        ),
        "mass_source": frozen11.INFLUENCE_MASS_SOURCE,
    }


def build_document(
    result: Result,
    manifest: InputManifest | None,
    arrays: list[_Arr],
    persist_batches: bool,
    output_path: str,
    schema_version: str = WRITTEN_SCHEMA_VERSION,
) -> dict[str, Any]:
    """The result.json document without the ``files`` block."""
    eff = result.effective_config
    summary = _snapshot(result).get("effective_summary") or eff.summary()
    cfg = result.requested_config
    manifest_dict = (manifest or manifest_for_api_config(cfg)).to_dict()
    requested = to_dict(cfg, manifest=manifest)
    stopping = summary.get("stopping", {})
    cache_dir, cache_source = _cache_dir_fields(stopping)
    counters = result.counters.as_dict()
    ch = result.channel_raw
    channel_counters = {
        "lookup_out_of_domain": 0 if ch is None else int(ch.lookup_out_of_domain),
        "path_bound_exceeded": 0 if ch is None else int(ch.path_bound_exceeded),
    }
    geom = eff.geometry
    by_origin = {
        (a.origin["kind"], a.origin["array"]): a.name
        for a in arrays
        if a.origin["kind"] == "geometry"
    }
    evidence = contract.evidence_from_origins(
        (a.origin, array_content_sha256(a.data) if a.origin["kind"] == "geometry" else None,
         tuple(int(n) for n in a.data.shape))
        for a in arrays
    )  # fmt: skip
    is_bl = isinstance(cfg.source, BeamletSet)
    if isinstance(cfg.source, BeamletSet):
        axis_dir = cfg.source.beamlets[0].unit_direction()  # profile axis from beamlet 0 (B.8)
    else:
        axis_dir = summary["unit_direction"]
    doc: dict[str, Any] = {
        "schema": SCHEMA,
        "schema_version": schema_version,
        "kind": KIND_INFLUENCE if cfg.influence is not None else KIND,
        "valid": bool(result.valid),
        "requested": requested,
        "input_manifest": manifest_dict,
        "effective": summary,
        "effective_extra": {
            "materials": [_material_def(m) for m in geom.materials],
            "geometry_arrays": {
                "material_index": by_origin.get(("geometry", "material_index")),
                "density_g_cm3": by_origin.get(("geometry", "density_g_cm3")),
            },
            "grid_convention": GRID_CONVENTION,
            "profile_axis": _profile_axis(axis_dir),
            "resolutions": [r.to_dict() for r in contract.reconcile(requested, summary, evidence)],
            "resolutions_status": "computed: contract.reconcile(requested, effective)",
            "lookup_plan": _lookup_plan(result),
        },
        "provenance": {
            "code": _code_at_run(result),
            "environment": _environment_at_run(result),
            "data": _snap_or(result, "data", lambda: prov.data_block(summary, result.lookups)),
            "models": _snap_or(result, "models", lambda: prov.models_block(summary)),
        },
        "run": {
            "backend": result.backend,
            "device": result.device,
            "precision": result.precision,
            "production": summary["production"],
            "seed": result.seed,
            "rng": dict(result.rng),
            "n_histories": result.n_histories,
            "n_batches": result.n_batches,
            "histories_per_batch": result.n_histories // result.n_batches,
            "cpu_workers": summary["cpu_workers"],
            "chunk_histories": summary["chunk_histories"],
            "timings": {"deterministic": False, "values_s": dict(result.timings)},
            "output_path": output_path,
            "cache_dir": cache_dir,
            "cache_dir_source": cache_source,
        },
        "statistics": {
            **STAT_TEXT,
            "batch_arrays": (
                {"status": "persisted"}
                if persist_batches
                else {"status": "not-persisted", "reason": "user option persist_batches=false"}
            ),
            "quantity_batch_arrays": _quantity_batch_status(result, arrays, persist_batches),
            "grids": _grid_stats(result),
        },
        "accounting": {
            "energy_balance": _balance(result),
            "counters": counters,
            "channel_counters": channel_counters,
            "valid": bool(result.valid),
            "reasons": _invalidating(counters, channel_counters),
        },
        "units": dict(UNITS_TABLE),
        "arrays": [a.entry() for a in sorted(arrays, key=lambda x: x.name)],
    }
    if result.ion_nuclear_tallies and schema_version == frozen12.SCHEMA_VERSION:
        doc["accounting"]["ion_nuclear"] = _ion_nuclear_accounting(result)
        doc["species_axis"] = [dict(r) for r in frozen12.SPECIES_AXIS]
        doc["validation_status"] = dict(frozen12.VALIDATION_STATUS_ION_NUCLEAR)
    if is_bl:
        doc["beamlets"] = _beamlets_block(cfg, requested)
        if cfg.influence is not None:
            doc["influence"] = _influence_block(result, summary, arrays)
    return doc


# ---------------------------------------------------------------------------------------------
# path hygiene (set P)


def check_path_hygiene(doc: Mapping[str, Any]) -> None:
    """Outside the pointer set P no string may hold the home path, user name or host name
    (:func:`ionmc.provenance.privacy_violations`)."""
    bad = prov.privacy_violations(doc)
    if bad:
        raise _fail(f"path hygiene (set P): {bad[0]}")


# ---------------------------------------------------------------------------------------------
# save


def _honoured_extras(result: Result, arrays: list[_Arr]) -> None:
    """No quantity array of a tally that was not requested (checked after the reconciliation,
    whose refusal of a changed request names the cause first)."""
    cfg = result.requested_config
    plan = {t.name for t in cfg.tallies}
    companions = {"edep_excluded_from_let", *_PIECE_DEFINITIONS}
    grids = {t.grid for t in cfg.tallies}
    for a in arrays:
        o = a.origin
        if o["kind"] != "quantity":
            continue
        if not (o["grid"] in grids and (o["name"] in plan or o["name"] in companions)):
            raise _fail(f"array of tally {o['name']!r} on grid {o['grid']!r} was never requested")


def _honoured_influence(cfg: SimulationConfig, arrays: list[_Arr]) -> None:
    """PER-9, writer side: influence requested => every influence array is present (the batch
    array iff ``persist_batches``); no influence request => no influence array; a beamlet run has
    its ``beamlet__*`` arrays and a pencil run none."""
    have = {
        a.origin["array"]
        for a in arrays
        if a.origin["kind"] == "influence" and "name" not in a.origin
    }
    want = set(frozen11.INFLUENCE_ARRAYS) if cfg.influence is not None else set()
    if cfg.influence is not None and not cfg.influence.persist_batches:
        want.discard("batch_energy_mev")
    if have != want:
        raise _fail(f"influence arrays {sorted(have)} differ from the request {sorted(want)}")
    has_bl = any(a.origin["kind"] == "beamlet" for a in arrays)
    if has_bl != isinstance(cfg.source, BeamletSet):
        raise _fail("beamlet arrays present iff the source is a beamlet set")


def _writer_secondary(result: Result) -> list[str] | None:
    """The path-term species of the run's compiled plan (None without one)."""
    ch = result.effective_config.channels
    return None if ch is None else _secondary_names(ch.bounds)


def _honoured(result: Result, arrays: list[_Arr]) -> None:
    """Every requested feature left its trace (decision 0045 section 4 item 4): tally arrays for
    every request, nuclear tallies iff nuclear, trace arrays iff requested. A missing trace is an
    error, never a thinner bundle."""
    cfg = result.requested_config
    _honoured_influence(cfg, arrays)
    req = to_dict(cfg)
    plan_q = {
        q["name"]: q
        for q in derive_channel_plan(
            req, [lk.name for lk in cfg.lookups], _writer_secondary(result)
        )[1]
    }
    ents: dict[tuple[Any, Any], dict[str, _Arr]] = {}
    for a in arrays:
        if a.origin["kind"] == "quantity":
            ents.setdefault((a.origin["grid"], a.origin["name"]), {})[a.origin["array"]] = a
    expected: set[tuple[Any, Any]] = set()
    for gi, g in enumerate(cfg.scoring):
        for qi, (qn, q, qunits, shp, qdef) in enumerate(
            _quantity_plan(plan_q, req, gi, list(g.shape))
        ):
            expected.add((g.name, qn))
            got = ents.get((g.name, qn), {})
            what = f"requested tally {qn!r} on grid {g.name!r}"
            for base in QUANTITY_ARRAYS:
                arr = got.get(base)
                if arr is None:
                    raise _fail(f"{what} left no array ({base})")
                unit = {"defined_mask": "bool", "n_nonzero": "count"}.get(base, qunits)
                ident = (arr.origin["quantity"], arr.origin["index"], arr.units, arr.definition,
                         list(arr.data.shape))  # fmt: skip
                if ident != (q, qi, unit, f"{qdef} [{base}]", shp):
                    raise _fail(f"{what}: array {base!r} is not the requested quantity {q!r} "
                                f"(identity {ident!r})")  # fmt: skip
    diag = {a.origin["array"] for a in arrays if a.origin["kind"] == "diagnostic"}
    d = cfg.diagnostics
    for flag, key in (
        (d.track_end_positions, "end_position_mm"),
        (d.escape_records, "escape_history"),
    ):
        if flag and key not in diag:
            raise _fail(f"requested diagnostic {key!r} left no array")
    _honoured_trace(d.trace_histories > 0, diag)
    if d.trace_histories != 0:
        ends = [a for a in arrays if a.origin["kind"] == "diagnostic"
                and a.origin["array"] == "trace_end_history"]  # fmt: skip
        _honoured_trace_count(d.trace_histories, result.effective_config.n_histories,
                              [int(a.data.shape[0]) for a in ends])  # fmt: skip
    nuclear = cfg.physics.nuclear
    if nuclear != isinstance(result.energy_balance, NuclearEnergyBalance):
        raise _fail("nuclear request and nuclear energy balance disagree")
    ion_nuc = result.effective_config.ion_nuclear is not None
    if nuclear != isinstance(
        result.counters, IonNuclearTransportCounters if ion_nuc else NuclearTransportCounters
    ):
        raise _fail("nuclear request and nuclear counters disagree")
    if ion_nuc != bool(result.ion_nuclear_tallies):
        raise _fail("ion + nuclear setup and ion + nuclear tallies disagree")
    if nuclear != (result.effective_config.nuclear is not None or ion_nuc):
        raise _fail("nuclear request and nuclear setup of the effective configuration disagree")


def _honoured_trace(requested: bool, diag: set[Any]) -> None:
    trace = {k for k in diag if str(k).startswith("trace_")}
    if requested:
        missing = sorted({f"trace_{c}" for c in _trace_columns()} - trace)
        if missing:
            raise _fail(f"requested trace diagnostics left no array: {missing}")
    elif trace:
        raise _fail("trace arrays present although no trace was requested")


def _honoured_trace_count(requested: int, n_histories: int, realised: list[int]) -> None:
    """The exact trace count: ``trace_end_history`` holds exactly ``trace_histories`` traced
    primaries (transport.tally.build_diagnostics), one array, no more and no fewer; a request
    for more traces than histories is refused (no run realises it, ``validate`` refuses it)."""
    if int(requested) < 0:
        raise _fail(f"trace count: requested {requested} is negative")
    if int(requested) > int(n_histories):
        raise _fail(f"trace count: requested {requested} traces of {n_histories} histories")
    if realised != [int(requested)]:
        raise _fail(f"trace count: requested {requested}, trace_end_history holds {realised}")


def _check_honoured(doc: dict[str, Any]) -> None:
    """The reader's half of the honoured check, from ``result.json`` alone."""
    rq, eff = doc["requested"], doc["effective"]
    origins = [e["origin"] for e in doc["arrays"]]
    have = {(o.get("grid"), o.get("name")) for o in origins if o["kind"] == "quantity"}
    want = {(t["grid"], t["name"]) for t in rq.get("tallies", [])}
    _need(want <= have, "tally arrays differ from the requested tallies")
    diag = {o["array"] for o in origins if o["kind"] == "diagnostic"}
    d = rq["diagnostics"]
    for flag, key in ((d["track_end_positions"], "end_position_mm"),
                      (d["escape_records"], "escape_history")):  # fmt: skip
        _need(bool(flag) == (key in diag), f"diagnostic {key!r} presence disagrees with requested")
    try:
        _honoured_trace(d["trace_histories"] > 0, diag)
        if d["trace_histories"] != 0:  # the exact count; a negative count is refused
            ends = [int(e["shape"][0]) for e in doc["arrays"]
                    if e["origin"]["kind"] == "diagnostic"
                    and e["origin"]["array"] == "trace_end_history"]  # fmt: skip
            _honoured_trace_count(d["trace_histories"], eff["n_histories"], ends)
    except ResultFormatError as exc:
        raise _fail(str(exc)) from exc
    kinds = {o["kind"] for o in origins}
    _need(("influence" in kinds) == (rq.get("influence") is not None),
          "influence arrays presence disagrees with the request (PER-9)")  # fmt: skip
    _need(("beamlet" in kinds) == _is_beamlet_doc(doc),
          "beamlet arrays presence disagrees with the source type")  # fmt: skip
    nuc = bool(rq["physics"]["nuclear"])
    _need(("nuclear" in eff) == nuc, "effective.nuclear presence disagrees with requested")
    _need(("nuclear_mev" in doc["accounting"]["energy_balance"]) == nuc,
          "nuclear energy balance presence disagrees with requested")  # fmt: skip


def not_a_result_bundle(dest: Path) -> str | None:
    """Why ``dest`` is NOT an ionmc result bundle this writer may replace (None when it is one):
    a real directory (no symlink) holding a regular ``result.json`` (no symlink, at most
    MAX_JSON_BYTES) that parses as JSON with ``schema == SCHEMA`` and a ``files`` map, whose every
    other entry is a regular file named in ``files`` or the ``plots`` directory holding only such
    files, AND that passes the complete tier-1 :func:`load` (schema version, strict file tree,
    every recorded hash, every array and every invariant). Anything else (an unrelated
    directory, a sentinel file, a planted link, a spoofed files map, a damaged bundle) is never
    renamed or deleted (REVIEW-3a75af27 finding 1, REVIEW-01dd96ba finding 1)."""
    import stat as _stat

    st = os.lstat(dest)
    if _stat.S_ISLNK(st.st_mode):
        return "it is a symbolic link"
    if not _stat.S_ISDIR(st.st_mode):
        return "it is not a directory"
    rj = dest / "result.json"
    try:
        rst = os.lstat(rj)
    except FileNotFoundError:
        return "it holds no result.json"
    if _stat.S_ISLNK(rst.st_mode) or not _stat.S_ISREG(rst.st_mode):
        return "result.json is not a regular file"
    if rst.st_size > MAX_JSON_BYTES:
        return "result.json exceeds max_json_bytes"
    try:
        doc = json.loads(rj.read_bytes().decode("utf-8"))
    except (ValueError, UnicodeDecodeError):
        return "result.json is not JSON"
    if not isinstance(doc, dict) or doc.get("schema") != SCHEMA:
        return f"result.json does not declare schema {SCHEMA!r}"
    files = doc.get("files")
    if not isinstance(files, dict) or not all(isinstance(k, str) for k in files):
        return "result.json has no files map"
    for de in os.scandir(dest):
        dst = de.stat(follow_symlinks=False)
        if de.name == "result.json":
            continue
        if _stat.S_ISLNK(dst.st_mode):
            return f"{de.name!r} is a symbolic link"
        if de.name == "plots" and _stat.S_ISDIR(dst.st_mode):
            for pe in os.scandir(dest / "plots"):
                pst = pe.stat(follow_symlinks=False)
                if _stat.S_ISLNK(pst.st_mode) or not _stat.S_ISREG(pst.st_mode):
                    return f"plots/{pe.name!r} is not a regular file"
                if f"plots/{pe.name}" not in files:
                    return f"plots/{pe.name!r} is not listed in the bundle's files"
            continue
        if not _stat.S_ISREG(dst.st_mode):
            return f"{de.name!r} is not a regular file"
        if de.name not in files:
            return f"{de.name!r} is not listed in the bundle's files"
    try:  # ownership is proven by the reader itself: a spoofed or damaged bundle never loads
        load(dest)
    except ResultFormatError as exc:
        return f"it does not load as a result bundle ({exc})"
    return None


def _check_writable_version(result: Result, version: str) -> None:
    cfg = result.requested_config
    is_beamlet = isinstance(cfg.source, BeamletSet)
    ion_nuclear = bool(result.ion_nuclear_tallies)
    if version not in KNOWN_VERSIONS:
        raise UnsupportedCombinationError(
            f"schema_version {version!r} cannot be written; admitted: "
            f"{WRITTEN_SCHEMA_VERSION!r}, {frozen11.SCHEMA_VERSION!r} and (float64 pencil runs "
            f"only) {SCHEMA_VERSION!r}"
        )
    if ion_nuclear and version != WRITTEN_SCHEMA_VERSION:
        raise UnsupportedCombinationError("ion + nuclear results require schema 1.2")
    if version != SCHEMA_VERSION:
        return
    if is_beamlet:
        raise UnsupportedCombinationError(
            "schema 1.0 cannot persist a beamlet-set run (its blocks are schema 1.1)"
        )
    if cfg.run.precision != "float64":
        raise UnsupportedCombinationError(
            "schema 1.0 cannot persist a float32 run: its grid-level identity is a "
            "schema-1.1 rule (decision 0045 later observation)"
        )


def save(
    result: Result,
    path: str | os.PathLike[str],
    *,
    manifest: InputManifest | None = None,
    persist_batches: bool = True,
    overwrite: bool = False,
    zlib_level: int = ZLIB_LEVEL,
    on_replaced: Callable[[Path | None], None] | None = None,
    schema_version: str = WRITTEN_SCHEMA_VERSION,
) -> Path:
    """Write ``result`` as a bundle directory at ``path`` (temporary sibling + atomic rename).
    ``schema_version`` is "1.2" (default), "1.1" (not for an ion + nuclear run) or, only for a
    pencil source with float64 precision, "1.0" (the byte-identical V3-006 document; used by the
    V3-006 golden generator, REP-2).
    With ``overwrite`` an existing bundle is replaced and KEPT as ``<path>.previous-<token>``
    (``on_replaced`` receives where it is, or None if another process moved it). The writer
    deletes nothing: a write that fails after its temporary directory exists leaves it as
    ``<path>.failed-<token>`` and says so in a note of the exception (decision 0045 amendment
    A-5)."""
    if not isinstance(result, Result):
        raise TypeError(f"only a Result can be saved, not {type(result).__name__}")
    _check_writable_version(result, schema_version)
    dest = Path(path)
    parent = dest.parent
    if not parent.is_dir():
        raise _fail(f"parent directory {parent.name!r} does not exist")
    replaced: tuple[os.stat_result, str] | None = (
        None  # the exact bundle authorised for replacement
    )
    if os.path.lexists(dest):
        if not overwrite:
            raise FileExistsError(f"{dest.name!r} exists (pass overwrite=True)")
        why = not_a_result_bundle(dest)
        if why is not None:
            raise _fail(f"refusing to overwrite {dest.name!r}: {why}")
        replaced = (os.lstat(dest), _sha256_path(dest / "result.json")[0])
    if not result.valid and not result.requested_config.run.allow_invalid_result:
        raise _fail("invalid result: the run did not set allow_invalid_result")
    if manifest is not None:
        manifest.verify(result.requested_config)
    arrays = _collect_arrays(result, persist_batches)
    _honoured(result, arrays)
    doc = build_document(result, manifest, arrays, persist_batches, str(dest), schema_version)
    _honoured_extras(result, arrays)
    check_allowlist(doc["arrays"])
    check_path_hygiene(doc)
    tmp = Path(tempfile.mkdtemp(dir=parent, prefix=".ionmc-tmp-"))
    st_tmp = os.lstat(tmp)  # our temporary directory object; cleanup is bound to it
    try:
        write_npz(tmp / "arrays.npz", arrays, zlib_level)
        derived = report_mod.render_all(doc, {a.name: a.data for a in arrays})
        for name, text in derived.items():  # report.md and plots/<safe>.svg (decision 0045 s5)
            if not _file_name_ok(name):
                raise _fail(f"unsafe derived file name {name!r}")
            target = tmp / name
            target.parent.mkdir(exist_ok=True)
            target.write_text(text, encoding="utf-8", newline="\n")
        doc["files"] = {}
        for name in ("arrays.npz", *sorted(derived)):
            sha, size = _sha256_path(tmp / name)
            doc["files"][name] = {"sha256": sha, "size": size}
        (tmp / "result.json").write_bytes(canonical_bytes(doc))
        os.chmod(tmp, 0o755)
        _commit_bundle(tmp, st_tmp, dest, replaced, on_replaced)
    except BaseException as exc:
        where = _park_failed_tmp(tmp, st_tmp, dest)  # the writer deletes nothing (amendment A-5)
        exc.add_note(
            f"partial bundle kept at {where.name!r}" if where is not None
            else "the temporary directory of this write was moved by another process"
        )  # fmt: skip
        raise
    return dest


_RENAME_NOREPLACE = 1  # linux/fs.h
_RENAME_EXCHANGE = 2
_AT_FDCWD = -100


def _renameat2(src: Path, dst: Path, flags: int) -> None:
    """Linux ``renameat2`` through libc (atomic no-replace rename or exchange of two paths).
    ``NotImplementedError`` where the call or the flag is unsupported; ``OSError`` otherwise."""
    try:
        libc = ctypes.CDLL(None, use_errno=True)
        fn = libc.renameat2
    except (AttributeError, OSError) as exc:
        raise NotImplementedError("renameat2 is not available") from exc
    fn.argtypes = (ctypes.c_int, ctypes.c_char_p, ctypes.c_int, ctypes.c_char_p, ctypes.c_uint)
    fn.restype = ctypes.c_int
    rc = fn(_AT_FDCWD, os.fsencode(src), _AT_FDCWD, os.fsencode(dst), flags)
    if rc != 0:
        err = ctypes.get_errno()
        if err in (errno.ENOSYS, errno.EINVAL, errno.ENOTSUP):
            raise NotImplementedError(os.strerror(err))
        raise OSError(err, os.strerror(err), str(src), None, str(dst))


def _rename_noreplace(src: Path, dst: Path) -> None:
    """Atomic rename of ``src`` to ``dst`` that fails (``FileExistsError``) if anything exists at
    ``dst``. Fails closed (``ResultFormatError``) where the atomic primitive is unavailable:
    there is no portable rename that never replaces an entry (REVIEW-1f5c2754)."""
    try:
        _renameat2(src, dst, _RENAME_NOREPLACE)
    except NotImplementedError as exc:
        raise _fail(
            "atomic no-replace rename (renameat2) is unavailable on this platform or file "
            "system; refusing to write a bundle whose destination could be replaced"
        ) from exc


def _exchange(a: Path, b: Path) -> None:
    """Atomically swap the directory entries ``a`` and ``b`` (renameat2 RENAME_EXCHANGE); fails
    closed where the primitive is unavailable (a two-step swap is not atomic)."""
    try:
        _renameat2(a, b, _RENAME_EXCHANGE)
    except NotImplementedError as exc:
        raise _fail(
            "atomic exchange (renameat2) is unavailable on this platform or file system; "
            "refusing to replace an existing bundle"
        ) from exc


def _open_dir(path: Path) -> int:
    return os.open(path, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)


def _same_object(st: os.stat_result, st0: os.stat_result) -> bool:
    return (st.st_dev, st.st_ino) == (st0.st_dev, st0.st_ino)


def _object_at(path: Path) -> os.stat_result | None:
    try:
        return os.lstat(path)
    except OSError:
        return None


def _is_object(path: Path, st0: os.stat_result) -> bool:
    st = _object_at(path)
    return st is not None and _same_object(st, st0)


def _park_failed_tmp(tmp: Path, st_tmp: os.stat_result, dest: Path) -> Path | None:
    """A write that fails after its temporary directory exists leaves that directory under the
    visible sibling name ``<dest>.failed-<token>`` (amendment A-5): the writer deletes nothing,
    because POSIX offers no identity-bound unlink or rmdir. Returns where the directory is (the
    visible name, or the temporary name when the rename is refused), or None when the entry at
    the temporary name is no longer the directory this write created (moved by another
    process): then nothing is renamed either."""
    if not _is_object(tmp, st_tmp):
        return None
    keep = dest.parent / f"{dest.name}.failed-{tmp.name[len('.ionmc-tmp-') :]}"
    try:
        _rename_noreplace(tmp, keep)
    except (FileExistsError, ResultFormatError, OSError):
        return tmp if _is_object(tmp, st_tmp) else None
    return keep if _is_object(keep, st_tmp) else None


def _commit_bundle(
    tmp: Path,
    st_tmp: os.stat_result,
    dest: Path,
    replaced: tuple[os.stat_result, str] | None,
    on_replaced: Callable[[Path | None], None] | None,
) -> None:
    """Move the finished temporary bundle to ``dest``. Nothing is ever deleted (REVIEW-0003a8be,
    REVIEW-afa2f91f, REVIEW-1f5c2754, REVIEW-b025d078, REVIEW-dda2bd44). Every atomic
    operation is verified AFTER it happened by the identity (device and inode) of the objects
    it moved, so a swap of either side right before the call is detected: a destination that
    was absent takes the bundle by an atomic no-replace rename, after which the entry at
    ``dest`` must be the temporary directory object ``st_tmp`` (anything that appeared meanwhile
    makes the rename fail; a swapped source is reported, never silently published); an
    authorised destination is exchanged atomically with the finished bundle, after which
    ``dest`` must be ``st_tmp`` and the displaced entry must be the validated bundle (same object
    ``replaced[0]``, same result.json digest, still loadable) or the exchange is undone and the
    write fails. The displaced bundle is then KEPT under ``<dest>.previous-<token>`` (amendment
    A-5); if that rename is refused it stays at the temporary name. ``on_replaced`` receives
    where the previous bundle verifiably is (None if another process moved it) and never fails
    the write: once ``dest`` holds the new bundle the write has succeeded. Without the atomic
    primitives the write fails closed."""
    if replaced is None:
        try:
            _rename_noreplace(tmp, dest)
        except FileExistsError:
            raise _fail(f"{dest.name!r} appeared while the bundle was being written; nothing "
                        "was replaced") from None  # fmt: skip
        if not _is_object(dest, st_tmp):
            raise _fail(f"the entry published at {dest.name!r} is not the bundle that was "
                        "written (the temporary directory was swapped); nothing was "
                        "deleted")  # fmt: skip
        return
    st0, digest0 = replaced
    _exchange(tmp, dest)  # dest holds the new bundle, tmp the displaced object
    same = _is_object(dest, st_tmp)
    try:
        fd = _open_dir(tmp)
        try:
            same = same and _same_object(os.fstat(fd), st0)
            if same:
                rfd = os.open("result.json", os.O_RDONLY | os.O_NOFOLLOW, dir_fd=fd)
                with os.fdopen(rfd, "rb") as fh:
                    same = hashlib.sha256(fh.read()).hexdigest() == digest0
        finally:
            os.close(fd)
        same = same and not_a_result_bundle(tmp) is None
    except (OSError, ResultFormatError):
        same = False
    if not same:
        _exchange(tmp, dest)  # undo: dest holds the displaced object again
        raise _fail(f"{dest.name!r} or the bundle being written changed between validation and "
                    "replacement; nothing was deleted")  # fmt: skip
    token = tmp.name[len(".ionmc-tmp-") :]
    keep = dest.parent / f"{dest.name}.previous-{token}"
    try:
        _rename_noreplace(tmp, keep)
    except (FileExistsError, ResultFormatError, OSError):
        pass  # the previous bundle stays at the temporary name; the write has succeeded
    kept: Path | None  # where the previous bundle (object st0) actually is, never a guess
    if _is_object(keep, st0):
        kept = keep
    elif _is_object(tmp, st0):
        kept = tmp
    else:
        kept = None  # moved by another process between the exchange and the rename
    if on_replaced is not None:
        try:
            on_replaced(kept)
        except Exception:  # noqa: BLE001 - a reporting callback never fails a committed write
            pass


# ---------------------------------------------------------------------------------------------
# load: JSON pre-scan and structure


def prescan_json(data: bytes, max_tokens: int, max_depth: int) -> None:
    """Single pass over raw JSON bytes: every token (values, opening and closing delimiters,
    commas and colons) counts against one budget and the nesting depth is tracked. Allocation
    does not grow with the content (lazy regex iteration, early exit)."""
    tokens = depth = 0
    for m in _TOKEN_RE.finditer(data):
        c = m.group()[0]
        tokens += 1
        if c in b"{[":
            depth += 1
            if depth > max_depth:
                raise _fail(f"result.json nesting depth exceeds {max_depth}")
        elif c in b"}]":
            depth -= 1
        if tokens > max_tokens:
            raise _fail(f"result.json has more than {max_tokens} JSON tokens")


def _dup_hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    d: dict[str, Any] = {}
    for k, v in pairs:
        if k in d:
            raise _fail(f"duplicate JSON key {k!r}")
        d[k] = v
    return d


def _parse_float(s: str) -> float:
    v = float(s)
    if not math.isfinite(v):
        raise _fail(f"non-finite JSON number {s}")
    return v


def _parse_constant(s: str) -> Any:
    raise _fail(f"JSON constant {s} is not allowed (NaN and infinity are never written)")


_TOP = (
    "schema schema_version kind valid requested input_manifest effective effective_extra "
    "provenance run statistics accounting units arrays files"
).split()
_RUN = (
    "backend device precision production seed rng n_histories n_batches histories_per_batch "
    "cpu_workers chunk_histories timings output_path cache_dir cache_dir_source"
).split()
_STAT = (
    "normalisation uncertainty defined_mask sparse_mask batch_arrays quantity_batch_arrays grids"
).split()
_GRIDSTAT = (
    "name valid low_batch_count shape n_defined_voxels n_sparse_voxels energy_total_mev "
    "dose_max_gy relative_uncertainty_max"
).split()
_ACC = "energy_balance counters channel_counters valid reasons".split()
_PROV = "code environment data models".split()
_EXTRA = (
    "materials geometry_arrays grid_convention profile_axis resolutions resolutions_status "
    "lookup_plan"
).split()
_MANIFEST = "source base_dir config_file files config_sha256".split()
_ENTRY = "name dtype shape axes grid units definition content_sha256 origin".split()
_ORIGIN_KEYS = {"kind", "array", "grid", "name", "quantity", "index"}


def _keys(
    obj: Any, required: list[str], where: str, optional: tuple[str, ...] = ()
) -> dict[str, Any]:
    if not isinstance(obj, dict):
        raise _fail(f"{where}: expected an object")
    missing = [k for k in required if k not in obj]
    if missing:
        raise _fail(f"{where}: missing required field(s) {missing}")
    unknown = sorted(set(obj) - set(required) - set(optional))
    if unknown:
        raise _fail(f"{where}: unknown field(s) {unknown}")
    return obj


_UNAVAILABLE_KEYS = {"status", "reason"}
_MANIFEST_FILE = "role path sha256 content_sha256 item_sha256 bytes".split()


def _str_or_unavailable(v: Any, where: str) -> None:
    ok = isinstance(v, str) or (
        isinstance(v, dict) and set(v) == _UNAVAILABLE_KEYS and v["status"] == "unavailable"
    )
    if not ok:
        raise _fail(f"{where}: expected a string or an unavailable record")


def _is_unavailable(v: Any) -> bool:
    return isinstance(v, dict) and set(v) == _UNAVAILABLE_KEYS and v["status"] == "unavailable"


def _check_manifest(m: dict[str, Any]) -> None:
    """Strict keys and types of ``input_manifest`` (``InputManifest.to_dict`` forms)."""
    _need(m["source"] in ("toml", "api"), f"input_manifest.source: {m['source']!r} unknown")
    toml = m["source"] == "toml"
    cf = m["config_file"]
    if toml:
        _need(isinstance(m["base_dir"], str), "input_manifest.base_dir: toml needs a path")
        _need(
            isinstance(cf, dict) and set(cf) == {"path", "sha256"}
            and isinstance(cf["path"], str) and _hex(cf["sha256"]),
            "input_manifest.config_file: expected {path, sha256}",
        )  # fmt: skip
    else:
        _need(_is_unavailable(m["base_dir"]) and _is_unavailable(cf), "api manifest: unavailable")
    _need(_hex(m["config_sha256"]), "input_manifest.config_sha256 is malformed")
    _need(isinstance(m["files"], list), "input_manifest.files: expected a list")
    for i, f in enumerate(m["files"]):
        w = f"input_manifest.files[{i}]"
        _keys(f, _MANIFEST_FILE, w)
        _need(isinstance(f["role"], str), f"{w}.role: expected a string")
        _str_or_unavailable(f["path"], f"{w}.path")
        _str_or_unavailable(f["sha256"], f"{w}.sha256")
        _need(_is_unavailable(f["sha256"]) or _hex(f["sha256"]), f"{w}.sha256: not a digest")
        _need(_is_unavailable(f["path"]) == _is_unavailable(f["sha256"]), f"{w}: path/sha256")
        _need(_is_unavailable(f["path"]) == (not toml), f"{w}: availability disagrees with source")
        _need(
            _is_unavailable(f["bytes"]) == _is_unavailable(f["path"])
            and (_is_unavailable(f["bytes"]) or (_is_int(f["bytes"]) and f["bytes"] >= 0)),
            f"{w}.bytes: expected a size (an unavailable record for an API array)",
        )
        for k in ("content_sha256", "item_sha256"):
            _need(_hex(f[k]), f"{w}.{k} is malformed")


_DIAGNOSTIC_COUNTERS = frozenset(
    {"mcs_table_bracket_miss", *frozen12.ION_NUCLEAR_COUNTER_KEYS}
)  # never invalidates (simulation.py)
_COUNTER_KEYS = {
    "base": tuple(f.name for f in fields(TransportCounters)),
    "ion": tuple(f.name for f in fields(IonTransportCounters)),
    "nuclear": tuple(f.name for f in fields(NuclearTransportCounters)),
    "ion_nuclear": tuple(f.name for f in fields(IonNuclearTransportCounters)),
}
_CHANNEL_COUNTER_KEYS = ("lookup_out_of_domain", "path_bound_exceeded")


def _invalidating(counters: Mapping[str, int], channel: Mapping[str, int]) -> list[str]:
    """Names of the nonzero counters that invalidate a result (not the diagnostic ones)."""
    both = {**counters, **channel}
    return sorted(k for k, v in both.items() if v and k not in _DIAGNOSTIC_COUNTERS)


def _run_type(doc: Mapping[str, Any]) -> str:
    eff = doc["effective"]
    if "nuclear" in eff:
        return "ion_nuclear" if eff["source"]["z"] >= 2 else "nuclear"
    return "ion" if eff["source"]["z"] >= 2 else "base"


def _is_int(v: Any) -> bool:
    return isinstance(v, int) and not isinstance(v, bool)


_BALANCE_LISTS = ("in_grid_mev", "outside_mev", "quantization_mev")
_BALANCE_SCALARS = (
    "initial_mev step_deposit_mev cutoff_mev escaped_mev truncated_mev unaccounted_mev "
    "closure_residual_mev"
).split()


def _is_num(v: Any) -> bool:
    return isinstance(v, int | float) and not isinstance(v, bool) and math.isfinite(v)


def _close12(got: Any, want: float, what: str) -> None:
    _need(_is_num(got) and abs(got - want) <= frozen12.RTOL_DERIVED * max(1.0, abs(want)),
          f"{what} disagrees with its derivation")  # fmt: skip


def _require_readable_rule(doc: Mapping[str, Any]) -> None:
    """[2026-12-05, V3-009 S6b-2 fix 1] Refuse a recorded path-term rule the 1.2 reader cannot read,
    before any channel-plan derivation: v1 (historical name, no bundle of that layout is readable)
    and any unknown rule string. Documents without an ion + nuclear block are not concerned."""
    acc = doc.get("accounting")
    blk = acc.get("ion_nuclear") if isinstance(acc, Mapping) else None
    if not isinstance(blk, Mapping) or "path_terms_rule" not in blk:
        return
    rule = blk["path_terms_rule"]
    if rule in frozen12.READABLE_PATH_TERMS_RULES:
        return
    if rule in frozen12.PATH_TERMS_RULES:
        raise _fail(f"path_terms_rule {rule}: no bundle of this layout is readable; "
                    "the frozen 1.2 rule is ion-nuclear-path-terms-v2")  # fmt: skip
    raise _fail(f"accounting.ion_nuclear.path_terms_rule {rule!r}: unknown path-term rule; "
                "the frozen 1.2 rule is ion-nuclear-path-terms-v2")  # fmt: skip


def _check_path_terms(doc: dict[str, Any], blk: dict[str, Any]) -> None:
    """``accounting.ion_nuclear.path_terms_rule`` equals the frozen rule id and ``path_terms`` is
    exactly the per-species ``{n_max, t_lab_max_mev, mpb_mm}`` of the
    ``path_term:<species>:<field>`` entries of ``effective.tallies.bounds`` (the species and every
    value bound by equality)."""
    _require_readable_rule(doc)
    rule = blk["path_terms_rule"]
    tl = doc["effective"]["tallies"]
    bounds = {} if tl is None else tl["bounds"]
    want: dict[str, dict[str, Any]] = {}
    for k, v in bounds.items():
        if k.startswith("path_term:"):
            parts = k.split(":")
            if len(parts) == 3 and parts[1] == "energy":
                continue  # the v2 energy term, checked below
            _need(len(parts) == 3 and parts[2] in _PATH_TERM_FIELDS,
                  f"effective.tallies.bounds.{k}: malformed path-term key")  # fmt: skip
            want.setdefault(parts[1], {})[parts[2]] = v
    if tl is not None:
        _check_b_l_rule(rule, bounds)
    got = blk["path_terms"]
    _need(isinstance(got, dict) and set(got) == set(want),
          "accounting.ion_nuclear.path_terms: species differ from the tallies bounds")  # fmt: skip
    for sp, rec in got.items():
        w = f"accounting.ion_nuclear.path_terms.{sp}"
        _need(isinstance(rec, dict) and set(rec) == set(_PATH_TERM_FIELDS)
              and set(want[sp]) == set(_PATH_TERM_FIELDS),
              f"{w}: keys must be exactly {list(_PATH_TERM_FIELDS)}")  # fmt: skip
        n = rec["n_max"]
        _need(_is_num(n) and n >= 0 and float(n) == int(n), f"{w}.n_max: expected an integer >= 0")
        for f in _PATH_TERM_FIELDS:
            _need(_is_num(rec[f]) and rec[f] >= 0.0, f"{w}.{f}: expected a finite number >= 0")
            _need(_is_num(want[sp][f]) and rec[f] == want[sp][f],
                  f"{w}.{f} differs from effective.tallies.bounds")  # fmt: skip


_PATH_TERM_FIELDS = ("n_max", "t_lab_max_mev", "mpb_mm")
_ENERGY_TERM_FIELDS = ("e_avail_mev", "s_min_lin", "bound_mm")


def _secondary_names(bounds: Mapping[str, Any]) -> list[str]:
    """Path-term species names (secondary species of an ion + nuclear run) of a bounds block."""
    return sorted({k.split(":")[1] for k in bounds if k.startswith("path_term:")} - {"energy"})


def _check_b_l_rule(rule: str, bounds: Mapping[str, Any]) -> None:
    """``B_L_mm`` recomputed by the recorded path-term rule from the ``path_term:*`` entries of
    ``effective.tallies.bounds`` ([2026-12-05, V3-009 S6b-2]): ``v1``: ``1.25 (mpb(E_hi) +
    sum_s N_s mpb_s)``; ``v2``: ``1.25 (mpb(E_hi) + min(sum_s N_s mpb_s, E_avail / S*_min))`` with
    ``bound_mm = E_avail / S*_min`` and ``E_avail = E_bound_mev``. ``1.25 mpb(E_hi)`` is the
    recorded ``B_L_term_primary_mm`` (a declared table-derived limit)."""
    try:
        marg = frozen12.STRAGGLING_MARGIN
        sec = sum(float(bounds[f"path_term:{sp}:n_max"]) * float(bounds[f"path_term:{sp}:mpb_mm"])
                  for sp in _secondary_names(bounds))  # fmt: skip
        prim = float(bounds["B_L_term_primary_mm"])
        if rule == "ion-nuclear-path-terms-v2":
            e = {f: bounds[f"path_term:energy:{f}"] for f in _ENERGY_TERM_FIELDS}
            _need(all(_is_num(v) and v > 0.0 for v in e.values()),
                  "bounds.path_term:energy: expected positive numbers")  # fmt: skip
            _need(e["e_avail_mev"] == bounds["E_bound_mev"],
                  "path_term:energy:e_avail_mev differs from bounds.E_bound_mev")  # fmt: skip
            _close12(e["bound_mm"], e["e_avail_mev"] / e["s_min_lin"], "path_term:energy:bound_mm")
            want = prim + marg * min(sec, e["bound_mm"])
        else:
            _need(not any(k.startswith("path_term:energy:") for k in bounds),
                  "a v1 path-term record carries no energy term")  # fmt: skip
            want = prim + marg * sec
        _close12(bounds["B_L_mm"], want, "effective.tallies.bounds.B_L_mm")
    except (KeyError, TypeError, ValueError) as exc:
        raise _fail(f"effective.tallies path-term bounds are inconsistent: {exc}") from exc


def _check_lookup_z_keys(doc: dict[str, Any], blk: dict[str, Any]) -> None:
    """``accounting.ion_nuclear.lookup_z_keys`` ([2026-12-02, V3-009 S6b: lookup Z-key
    provenance]): lookup name -> ``{"Z=<z>": sorted species names}``; every name is a species of
    that persisted (expanded) lookup with charge z, and no species is listed twice."""
    got = blk["lookup_z_keys"]
    _need(isinstance(got, dict), "accounting.ion_nuclear.lookup_z_keys: expected an object")
    have = {x["name"]: set(x["species"]) for x in doc["provenance"]["data"]["lookups"]}
    for name, rec in got.items():
        w = f"accounting.ion_nuclear.lookup_z_keys.{name}"
        _need(name in have and isinstance(rec, dict) and bool(rec), f"{w}: not a persisted lookup")
        seen: set[str] = set()
        for key, names in rec.items():
            _need(isinstance(key, str) and re.fullmatch(r"Z=[0-9]+", key) is not None,
                  f"{w}: key {key!r} must be 'Z=<integer>'")  # fmt: skip
            _need(isinstance(names, list) and names == sorted(set(names)) and bool(names)
                  and all(isinstance(n, str) for n in names),
                  f"{w}.{key}: sorted species names")  # fmt: skip
            z = int(key[2:])
            for n in names:
                za = frozen12.SPECIES_ZA.get(n)  # frozen 1.2 table, never the live registry
                ok = za is not None and za[0] == z and n in have[name] and n not in seen
                _need(ok, f"{w}.{key}: species {n!r} is not a persisted species of Z = {z}")
                seen.add(n)


def _check_ion_nuclear(doc: dict[str, Any]) -> None:
    """Tier-1 derived fields of the 1.2 ion + nuclear block (rel. 1e-12): ``M_s_estimate =
    m_num_s / initial``, ``M_estimate`` their sum, ``kappa_z1`` bound to ``effective.nuclear``,
    ``cons5`` recomputed from the counters and N."""
    acc = doc["accounting"]
    blk, eb = acc["ion_nuclear"], acc["energy_balance"]
    initial = float(eb["initial_mev"])
    _need(initial > 0.0, "accounting.ion_nuclear: initial_mev must be positive")
    total = 0.0
    for s in frozen12.ION_NUCLEAR_SPECIES:
        m = blk[f"m_num_{s}"]
        _need(_is_num(m) and m >= 0.0, f"accounting.ion_nuclear.m_num_{s}: expected a number >= 0")
        _close12(blk[f"M_{s}_estimate"], m / initial, f"accounting.ion_nuclear.M_{s}_estimate")
        total += m / initial
    _close12(blk["M_estimate"], total, "accounting.ion_nuclear.M_estimate")
    kz = doc["effective"]["nuclear"].get("kappa_z1")
    _need(_is_num(blk["kappa_z1"]) and blk["kappa_z1"] == kz,
          "accounting.ion_nuclear.kappa_z1 differs from effective.nuclear.kappa_z1")  # fmt: skip
    _check_path_terms(doc, blk)
    _check_lookup_z_keys(doc, blk)
    want = _cons5(acc["counters"], initial,
                  float(eb["ion_nuclear_mev"][frozen12.ION_NUCLEAR_ADDITIVE]),
                  doc["run"]["n_histories"])  # fmt: skip
    _need(blk["cons5"] == want, "accounting.ion_nuclear.cons5 differs from counters_summary")


def _check_accounting(doc: dict[str, Any]) -> None:
    acc = doc["accounting"]
    rt = _run_type(doc)
    for blk, keys in (("counters", _COUNTER_KEYS[rt]), ("channel_counters", _CHANNEL_COUNTER_KEYS)):
        c = acc[blk]
        if not isinstance(c, dict) or set(c) != set(keys):
            raise _fail(f"accounting.{blk}: keys must be exactly {sorted(keys)} ({rt} run)")
        if not all(_is_int(v) and v >= 0 for v in c.values()):
            raise _fail(f"accounting.{blk}: values must be non-negative integers")
    if not isinstance(acc["valid"], bool):
        raise _fail("accounting.valid must be a boolean")
    if not (isinstance(acc["reasons"], list) and all(isinstance(r, str) for r in acc["reasons"])):
        raise _fail("accounting.reasons: expected a list of strings")
    eb = acc["energy_balance"]
    nuc_types = ("nuclear", "ion_nuclear")
    want = {*_BALANCE_SCALARS, *_BALANCE_LISTS} | ({"nuclear_mev"} if rt in nuc_types else set())
    if rt == "ion_nuclear":
        want.add("ion_nuclear_mev")
    if not isinstance(eb, dict) or set(eb) != want:
        raise _fail(f"accounting.energy_balance: keys must be exactly {sorted(want)}")
    if not all(_is_num(eb[k]) for k in _BALANCE_SCALARS):
        raise _fail("accounting.energy_balance: scalar fields must be finite numbers")
    for k in _BALANCE_LISTS:
        if not (isinstance(eb[k], list) and all(_is_num(x) for x in eb[k])):
            raise _fail(f"accounting.energy_balance.{k}: expected a list of numbers")
    if rt in nuc_types and not (
        isinstance(eb["nuclear_mev"], dict) and all(_is_num(x) for x in eb["nuclear_mev"].values())
    ):
        raise _fail("accounting.energy_balance.nuclear_mev: expected numbers")
    if rt == "ion_nuclear":
        ion = eb["ion_nuclear_mev"]
        if not (
            isinstance(ion, dict) and set(ion) == set(frozen12.ION_NUCLEAR_BALANCE_KEYS)
            and all(_is_num(x) for x in ion.values())
        ):  # fmt: skip
            raise _fail(
                "accounting.energy_balance.ion_nuclear_mev: keys must be exactly "
                f"{list(frozen12.ION_NUCLEAR_BALANCE_KEYS)}"
            )
        blk = acc.get("ion_nuclear")
        if not (isinstance(blk, dict) and set(blk) == set(frozen12.ION_NUCLEAR_ACCOUNTING_KEYS)):
            raise _fail(
                "accounting.ion_nuclear: keys must be exactly "
                f"{list(frozen12.ION_NUCLEAR_ACCOUNTING_KEYS)}"
            )
        _check_ion_nuclear(doc)


_CACHE_SOURCES = ("explicit", "IONMC_CACHE_DIR", "default", "not-used")
_MATERIAL_KEYS = (
    "name density_g_cm3 mass_fractions I_eV_requested I_eV_effective sternheimer source"
).split()
_SCALAR_FLOAT = ("value", "units")
_SCALAR_UNDEF = ("value", "status", "reason", "units")


def _need(cond: bool, msg: str) -> None:
    if not cond:
        raise _fail(msg)


def _is_str_list(v: Any) -> bool:
    return isinstance(v, list) and all(isinstance(x, str) for x in v)


def _hex(v: Any) -> bool:
    return isinstance(v, str) and bool(_SHA_RE.fullmatch(v))


def _check_scalar_record(r: Any, where: str) -> None:
    _need(isinstance(r, dict) and r.get("units") in UNIT_VOCABULARY, f"{where}: malformed record")
    if "status" in r:
        _need(set(r) == set(_SCALAR_UNDEF), f"{where}: malformed undefined record")
        _need(r["status"] == "undefined" and r["value"] is None, f"{where}: malformed undefined")
        _need(isinstance(r["reason"], str), f"{where}: reason must be a string")
    else:
        _need(set(r) == set(_SCALAR_FLOAT) and _is_num(r["value"]), f"{where}: malformed value")


def _check_run(r: dict[str, Any]) -> None:
    for k in ("backend", "device", "precision", "output_path"):
        _need(isinstance(r[k], str), f"run.{k}: expected a string")
    for k in ("seed", "n_histories", "n_batches", "histories_per_batch", "cpu_workers"):
        _need(_is_int(r[k]) and r[k] >= 0, f"run.{k}: expected a non-negative integer")
    _need(r["n_batches"] >= 1, "run.n_batches must be positive")
    _need(_is_int(r["chunk_histories"]), "run.chunk_histories: expected an integer")
    _need(isinstance(r["production"], bool), "run.production: expected a boolean")
    _need(isinstance(r["rng"], dict), "run.rng: expected an object")
    _need(r["cache_dir"] is None or isinstance(r["cache_dir"], str), "run.cache_dir: type")
    _need(r["cache_dir_source"] in _CACHE_SOURCES, "run.cache_dir_source: unknown value")
    t = r["timings"]
    _need(isinstance(t, dict) and set(t) == {"deterministic", "values_s"}, "run.timings: keys")
    _need(t["deterministic"] is False, "run.timings.deterministic must be false")
    _need(
        isinstance(t["values_s"], dict) and all(_is_num(v) for v in t["values_s"].values()),
        "run.timings.values_s: expected numbers",
    )


def _check_statistics(st: dict[str, Any]) -> None:
    for k in ("normalisation", "uncertainty", "defined_mask", "sparse_mask"):
        _need(isinstance(st[k], str), f"statistics.{k}: expected a string")
    for key in ("batch_arrays", "quantity_batch_arrays"):
        ba = st[key]
        _need(isinstance(ba, dict), f"statistics.{key}: expected an object")
        if ba.get("status") == "persisted":
            _need(set(ba) == {"status"}, f"statistics.{key}: unknown field(s)")
        else:
            _need(
                set(ba) == {"status", "reason"} and ba["status"] == "not-persisted"
                and isinstance(ba["reason"], str),
                f"statistics.{key}: malformed record",
            )  # fmt: skip
    _need(
        st["batch_arrays"]["status"] == "persisted"
        or st["quantity_batch_arrays"]["status"] == "not-persisted",
        "statistics.quantity_batch_arrays cannot be persisted without batch_arrays",
    )
    for i, g in enumerate(st["grids"]):
        w = f"statistics.grids[{i}]"
        _need(isinstance(g, dict), f"{w}: expected an object")
        _need(isinstance(g["name"], str), f"{w}.name: expected a string")
        for k in ("valid", "low_batch_count"):
            _need(isinstance(g[k], bool), f"{w}.{k}: expected a boolean")
        _need(
            isinstance(g["shape"], list) and all(_is_int(n) and n >= 0 for n in g["shape"]),
            f"{w}.shape: expected integers",
        )
        for k in ("n_defined_voxels", "n_sparse_voxels"):
            _need(_is_int(g[k]) and g[k] >= 0, f"{w}.{k}: expected a non-negative integer")
        for k in ("energy_total_mev", "dose_max_gy", "relative_uncertainty_max"):
            _check_scalar_record(g[k], f"{w}.{k}")


def _check_extra(x: dict[str, Any]) -> None:
    _need(isinstance(x["materials"], list), "effective_extra.materials: expected a list")
    for i, m in enumerate(x["materials"]):
        w = f"effective_extra.materials[{i}]"
        _keys(m, _MATERIAL_KEYS, w)
        _need(isinstance(m["name"], str) and isinstance(m["source"], str), f"{w}: strings")
        _need(_is_num(m["density_g_cm3"]) and _is_num(m["I_eV_effective"]), f"{w}: numbers")
        _need(m["I_eV_requested"] is None or _is_num(m["I_eV_requested"]), f"{w}.I_eV_requested")
        _need(
            isinstance(m["mass_fractions"], dict)
            and all(_is_num(v) for v in m["mass_fractions"].values()),
            f"{w}.mass_fractions: expected numbers",
        )
        _need(m["sternheimer"] is None or isinstance(m["sternheimer"], dict), f"{w}.sternheimer")
    ga = x["geometry_arrays"]
    _need(
        isinstance(ga, dict) and set(ga) == set(GEOMETRY_ARRAYS)
        and all(v is None or isinstance(v, str) for v in ga.values()),
        "effective_extra.geometry_arrays: malformed",
    )  # fmt: skip
    _need(x["grid_convention"] == GRID_CONVENTION, "effective_extra.grid_convention differs")
    _need(_is_int(x["profile_axis"]) and 0 <= x["profile_axis"] <= 2, "profile_axis: 0, 1 or 2")
    _need(
        isinstance(x["resolutions"], list) and all(isinstance(r, dict) for r in x["resolutions"]),
        "effective_extra.resolutions: expected a list of objects",
    )
    _need(isinstance(x["resolutions_status"], str), "effective_extra.resolutions_status: type")
    lp = x["lookup_plan"]
    _need(isinstance(lp, list), "effective_extra.lookup_plan: expected a list")
    for i, e in enumerate(lp):
        w = f"effective_extra.lookup_plan[{i}]"
        _keys(e, ["channel", "lookup", "f_max"], w)
        _need(_is_int(e["channel"]) and e["channel"] >= 0, f"{w}.channel: expected an index")
        _need(isinstance(e["lookup"], str), f"{w}.lookup: expected a string")
        _need(_is_num(e["f_max"]) and e["f_max"] > 0, f"{w}.f_max: expected a positive number")


def _schema(value: Any, spec: Any, path: str) -> None:
    try:
        shapes.check(value, spec, path)
    except shapes.SchemaError as exc:
        raise _fail(str(exc)) from exc


def _check_effective(eff: dict[str, Any], beamlets: bool = False) -> None:
    """``effective`` against the declared schema of ``EffectiveConfig.summary()`` (every nested
    field typed; exact integers, finite numbers, list lengths; the beamlet-set variant for a
    schema-1.1 document)."""
    try:
        shapes.check_effective(eff, beamlets)
    except shapes.SchemaError as exc:
        raise _fail(str(exc)) from exc


_HEX40 = re.compile(r"^[0-9a-f]{40}$")
_VERSION_RE = re.compile(r"^[0-9A-Za-z][0-9A-Za-z.+!_-]{0,63}$")


def _check_provenance(p: dict[str, Any]) -> None:
    for blk, spec in (
        ("code", shapes.PROVENANCE_CODE),
        ("environment", shapes.PROVENANCE_ENVIRONMENT),
        ("data", shapes.PROVENANCE_DATA),
        ("models", shapes.PROVENANCE_MODELS),
    ):
        _schema(p[blk], spec, f"provenance.{blk}")
    c = p["code"]
    _need(c["source"] in ("stamp", "git", "unavailable"), "provenance.code.source")
    _need(c["status"] in ("ok", "unknown"), "provenance.code.status")
    for k in ("git_commit", "package_tree_oid", "saved_with"):
        _need(
            c.get(k) is None or _HEX40.match(c[k]) is not None, f"provenance.code.{k}: not 40 hex"
        )
    known = c["git_commit"] is not None and c["git_dirty"] is not None
    _need((c["status"] == "ok") == known, "provenance.code.status disagrees with commit/dirty")
    _need((c["reason"] == "") == known, "provenance.code.reason")
    _need(c["source"] != "unavailable" or (c["git_commit"] is None and c["git_dirty"] is None),
          "provenance.code: source 'unavailable' with a commit")  # fmt: skip
    _need(c["source"] != "git" or known, "provenance.code: source 'git' without commit")
    _need(c["ionmc_version"] is None or _VERSION_RE.match(c["ionmc_version"]) is not None,
          "provenance.code.ionmc_version")  # fmt: skip


def _bind(cond: bool, what: str) -> None:
    _need(cond, f"{what} disagrees with requested")


def _bind_histories(rq: dict[str, Any], run: dict[str, Any], eff: dict[str, Any]) -> None:
    """Bind ``run.n_histories`` and ``effective.n_histories`` to the requested count. A requested
    ``null`` is the derived representation of decision 0046 (plan v3-007 A-1 item 1: an omitted
    count of a beamlet set is the sum of the beamlets' histories): it is admissible only for a
    ``type = "beamlets"`` source, and then ``run`` and ``effective`` must carry the same positive
    integer equal to the sum of the persisted beamlet table (reconciliation row
    ``derived:sum-of-beamlets``). Any other ``null`` is refused."""
    requested = rq["run"]["n_histories"]
    if requested is None:
        src = rq.get("source")
        if not isinstance(src, dict) or src.get("type") != "beamlets":
            raise _fail("requested.run.n_histories is null but the source is not a beamlet set")
        rows = src.get("beamlets")
        if not isinstance(rows, list) or not rows:
            raise _fail("requested beamlet table is empty")
        total = 0
        for row in rows:
            n = row.get("n_histories") if isinstance(row, dict) else None
            if not isinstance(n, int) or isinstance(n, bool) or n < 1:
                raise _fail("requested beamlet n_histories must be a positive integer")
            total += n
        _bind(run["n_histories"] == total, "run.n_histories (derived: sum of the beamlet table)")
        _bind(eff["n_histories"] == total,
              "effective.n_histories (derived: sum of the beamlet table)")  # fmt: skip
        return
    _bind(run["n_histories"] == requested, "run.n_histories")
    _bind(eff["n_histories"] == requested, "effective.n_histories")


def _check_run_binding(doc: dict[str, Any]) -> None:
    """Bind run, provenance and statistics scalars to ``requested`` (the configuration) and to
    ``effective``: a field of ``run`` or ``effective`` that is changed without ``requested`` is
    refused."""
    eff, run, rq = doc["effective"], doc["run"], doc["requested"]
    rrun = rq["run"]
    for k in ("backend", "precision", "seed", "n_batches", "cpu_workers", "chunk_histories"):
        _bind(run[k] == rrun[k], f"run.{k}")
        _bind(eff[k] == rrun[k], f"effective.{k}")
    _bind_histories(rq, run, eff)
    _need(run["production"] == eff["production"], "run.production disagrees with effective")
    rng = frozen.rng_identity(rrun["precision"])  # the frozen schema-1.0 record (Philox4x32-10)
    _need(run["rng"] == rng and eff["rng"] == rng,
          "run.rng / effective.rng differ from the frozen schema-1.0 RNG identity")  # fmt: skip
    _need(run["n_histories"] >= 1, "run.n_histories must be positive")
    _need(run["n_histories"] % run["n_batches"] == 0, "n_histories is not a multiple of n_batches")
    _need(run["histories_per_batch"] == run["n_histories"] // run["n_batches"],
          "run.histories_per_batch disagrees with n_histories / n_batches")  # fmt: skip
    dev = run["device"].lower()
    _need(
        ("cuda" in dev) == (run["backend"] == "warp-cuda") or run["backend"] == "python",
        "run.device disagrees with the requested backend",
    )
    ms = rrun["max_steps"]
    _bind(eff["max_steps_origin"] == ("user" if ms is not None else "computed"),
          "effective.max_steps_origin")  # fmt: skip
    if ms is not None:
        _bind(eff["max_steps"] == ms, "effective.max_steps")
    _need(eff["max_steps"] >= 1, "effective step bounds")
    # the frozen maximum of the document's own schema version (never the live engine constant)
    max_pieces = (
        frozen.MAX_SCORING_PIECES
        if doc["schema_version"] == SCHEMA_VERSION
        else frozen11.MAX_SCORING_PIECES
    )
    sp = eff["scoring_pieces"]
    _need(isinstance(sp, int) and not isinstance(sp, bool) and 1 <= sp <= max_pieces,
          f"effective.scoring_pieces {sp!r}: expected an integer in [1, {max_pieces}]")  # fmt: skip
    cd = run["cache_dir"]
    _need(cd == (eff["stopping"] or {}).get("cache_dir"), "run.cache_dir disagrees with effective")
    _need((cd is None) == (run["cache_dir_source"] == "not-used"), "run.cache_dir_source")
    _need(run["cache_dir_source"] != "default" or cd.replace("\\", "/").endswith("/.cache/ionmc"),
          "run.cache_dir_source 'default' disagrees with run.cache_dir")  # fmt: skip
    p = doc["provenance"]
    st, nuc = eff["stopping"], eff.get("nuclear")
    ph = eff["physics"]
    m = p["models"]
    want_models = {
        "stopping_model_id_effective": st["model_id_effective"],
        "stopping_version": st["version"],
        "stopping_spec_sha256": st["spec_sha256"],
        "evidence_at_run": st["evidence_at_run"],
        "straggling_model": ph["straggling_model"] if ph["straggling"] else None,
        "mcs_model": ph["mcs_model"] if ph["multiple_scattering"] else None,
        "end_of_range_model": ph["end_of_range_model_effective"],
        "delta_electrons": ph["delta_electrons"],
        "nuclear_table_id": None if nuc is None else nuc["table_id"],
    }
    _need(m == want_models, "provenance.models disagrees with effective")
    d = p["data"]
    want_data = {
        "stopping_data_used": _strip(st["data_used"], frozenset({"cache_dir"})),
        "stopping_content_sha256": st["content_sha256"],
        "table_sha256": eff["tables"]["sha256"],
        "table_stopping_source": eff["tables"]["stopping_source"],
        "table_materials": eff["tables"]["materials"],
        "nuclear": None if nuc is None else _strip(nuc, frozenset({"cache_dir"})),
    }
    _need({k: d[k] for k in want_data} == want_data, "provenance.data disagrees with effective")
    _need(len(d["lookups"]) == len(rq.get("lookups", [])),
          "provenance.data.lookups disagrees with requested.lookups")  # fmt: skip
    for pl, rl in zip(d["lookups"], rq.get("lookups", []), strict=True):
        _need(pl["units"] == rl.get("units") and pl["content_sha256"] == rl["content_sha256"],
              "provenance.data.lookups disagrees with requested.lookups")  # fmt: skip
    if not _is_beamlet_doc(doc):  # a beamlet set: bound in _check_beamlet_source (beamlet 0)
        _need(doc["effective_extra"]["profile_axis"] == _profile_axis(eff["unit_direction"]),
              "effective_extra.profile_axis disagrees with the source direction")  # fmt: skip
    _need(doc["accounting"]["valid"] == doc["valid"], "accounting.valid disagrees with valid")


_PHYSICS_BOUND = (
    "nuclear straggling straggling_model multiple_scattering mcs_model delta_electrons e_cut_mev "
    "max_step_mm max_energy_loss_fraction range_alpha range_rho_f_mm short_step_fraction "
    "truncated_hinge_diagnostic e_cut_ion_mev_per_u end_of_range_model"
).split()


def _check_pencil_source(doc: dict[str, Any]) -> None:
    eff, rq = doc["effective"], doc["requested"]
    src, rs = eff["source"], rq["source"]
    rp = rs["projectile"]
    if isinstance(rp, str):
        rz, ra, rmass = frozen.PROJECTILES[rp]
        want = {"projectile": rp, "z": rz, "a": ra, "mass_mev": rmass}
    else:
        want = {
            k: rp[{"projectile": "name"}.get(k, k)] for k in ("projectile", "z", "a", "mass_mev")
        }
    for k, v in want.items():
        _bind(src[k] == v, f"effective.source.{k}")
    for k in ("position_mm", "kinetic_energy_mev", "energy_sigma_mev", "lateral_sigma_mm"):
        _bind(src[k] == rs[k], f"effective.source.{k}")
    _need(src["kinetic_energy_mev"] > 0 and src["energy_sigma_mev"] >= 0, "source energies")
    _need(src["lateral_sigma_mm"] >= 0 and src["z"] >= 1 and src["a"] >= 1, "source values")
    d, rd = eff["unit_direction"], rs["direction"]
    nrm = math.sqrt(sum(float(c) ** 2 for c in rd))
    _need(nrm > 0, "requested.source.direction is zero")
    _need(all(abs(a - float(b) / nrm) <= 1e-9 for a, b in zip(d, rd, strict=True)),
          "effective.unit_direction is not the normalised requested direction")  # fmt: skip


def _check_effective_binding(doc: dict[str, Any]) -> None:
    """Bind the nested ``effective`` block to ``requested`` and check value semantics (positive
    bounds, finite geometry): physics options, source, geometry, materials, scoring grids and
    the compiled channel plan."""
    eff, rq = doc["effective"], doc["requested"]
    ph, rph = eff["physics"], rq["physics"]
    for k in _PHYSICS_BOUND:
        _bind(ph[k] == rph[k], f"effective.physics.{k}")
    _bind(("nuclear" in eff) == bool(rph["nuclear"]), "effective.nuclear presence")
    if "nuclear" in eff:
        _bind(ph["e_cut_deuteron_mev"] == rph["e_cut_deuteron_mev"], "physics.e_cut_deuteron_mev")
        _need(ph["e_cut_deuteron_mev"] > 0, "effective.physics.e_cut_deuteron_mev must be positive")
        ctl = eff["nuclear"].get("nuclear_control")
        if ctl is not None:  # the 1.2 ion + nuclear block [2026-12-05, V3-009 S7a]
            _need(
                ctl in frozen12.NUCLEAR_CONTROLS,
                f"effective.nuclear.nuclear_control {ctl!r} is not one of the frozen controls",
            )
            _bind(ctl == rph.get("nuclear_control", "none"), "effective.nuclear.nuclear_control")
        cand = eff["nuclear"].get("ion_candidate")  # [2026-12-20, V3-009 A-13] explicit K arm
        _bind(
            (cand is None) == (rph.get("nuclear_ion_candidate", "none") == "none"),
            "effective.nuclear.ion_candidate presence",
        )
        if cand is not None:
            _need(
                cand == a13_candidate_record(),
                "effective.nuclear.ion_candidate is not the frozen A-13 candidate record",
            )
            _bind(eff["nuclear"]["table_id"] == cand["table_id"], "ion_candidate table_id")
    smid = rph["stopping_model"]
    if isinstance(smid, str):
        _bind(eff["stopping"]["model_id_requested"] == smid, "effective.stopping model id")
    for k in ("e_cut_mev", "e_cut_ion_mev_per_u", "e_cut_effective_mev", "max_step_mm",
              "range_alpha", "range_rho_f_mm", "short_step_fraction"):  # fmt: skip
        _need(ph[k] > 0, f"effective.physics.{k} must be positive")
    _need(0 < ph["max_energy_loss_fraction"] <= 1, "max_energy_loss_fraction must be in (0, 1]")
    # source
    if _is_beamlet_doc(doc):
        _check_beamlet_source(doc)
    else:
        _check_pencil_source(doc)
    # geometry and materials
    geo, rg = eff["geometry"], rq["geometry"]
    if rg["type"] == "voxel":
        want_g = {k: rg[k] for k in ("origin_mm", "spacing_mm", "shape", "materials", "z_exit_mm")}
    else:
        want_g = {"origin_mm": rg["lower_mm"], "spacing_mm": rg["size_mm"], "shape": [1, 1, 1],
                  "materials": [rg["material"]], "z_exit_mm": None}  # fmt: skip
    _bind(geo == want_g, "effective.geometry")
    names = {m["name"] for m in rq.get("materials", [])}
    _need(set(geo["materials"]) <= names and bool(geo["materials"]),
          "effective.geometry.materials are not defined in requested.materials")  # fmt: skip
    _need(all(x > 0 for x in geo["spacing_mm"]) and all(n >= 1 for n in geo["shape"]),
          "effective.geometry: spacing and shape must be positive")  # fmt: skip
    _need([m["name"] for m in doc["effective_extra"]["materials"]] == geo["materials"],
          "effective_extra.materials disagrees with effective.geometry.materials")  # fmt: skip
    for g in eff["scoring"]:
        _need(all(x > 0 for x in g["spacing_mm"]) and all(n >= 1 for n in g["shape"]),
              "effective.scoring: spacing and shape must be positive")  # fmt: skip
    _check_channel_plan(doc)
    _check_materials(doc)
    _check_reconciliation(doc)
    _check_honoured(doc)
    try:
        validate_identity_block(eff["stopping"])
    except (ValueError, KeyError, TypeError, IndexError) as exc:
        raise _fail(f"effective.stopping identity block is inconsistent: {exc}") from exc
    _check_stopping_pins(doc)
    # statistics definitions and units
    st = doc["statistics"]
    for k, v in STAT_TEXT.items():
        _need(st[k] == v, f"statistics.{k} differs from the engine definition")
    nb = doc["run"]["n_batches"]
    for g in st["grids"]:
        _need(g["valid"] == doc["valid"], "statistics.grids.valid disagrees with valid")
        _need(g["low_batch_count"] == (nb < LOW_BATCH_COUNT), "statistics low_batch_count")
        for k, u in (("energy_total_mev", "MeV"), ("dose_max_gy", "Gy"),
                     ("relative_uncertainty_max", "1")):  # fmt: skip
            _need(g[k]["units"] == u, f"statistics.grids.{k}: units must be {u!r}")
    _check_energy_structure(doc)


def _expected_pin_datasets(model_id: str, projectile: str) -> list[str] | None:
    """Dataset ids a registered tabulated model reads for ``projectile``; ``None`` when the
    model's pin rule is not known to this schema version."""
    if model_id == NIST_MODEL_ID:
        return [DATASET_OF[projectile]] if projectile in DATASET_OF else []
    if model_id == ICRU_MODEL_ID:
        return [ICRU_DATASET_ID] if projectile in ICRU_SPECIES else []
    return None


def _check_material_rule(doc: dict[str, Any], names: list[str], rule: str) -> None:
    """The registered material rule of the model on the geometry materials (and the water row):
    ``any``; structural liquid water (H and O within 1e-4 of the water fractions, density 1 within
    1e-6); ``water_i78`` additionally a requested mean excitation energy of 78 eV."""
    if rule == "any":
        return
    defs = {m["name"]: m for m in doc["effective_extra"]["materials"]}
    defs.setdefault("water", frozen.material_definition({"name": "water"}))
    for n in names:
        m = defs.get(n)
        _need(m is not None, f"material {n!r} has no persisted definition")
        assert m is not None
        fr = m["mass_fractions"]
        ok = (set(fr) == set(frozen.WATER_FRACTIONS)
              and all(abs(fr[k] - v) <= 1e-4 for k, v in frozen.WATER_FRACTIONS.items())
              and abs(m["density_g_cm3"] - 1.0) <= 1e-6)  # fmt: skip
        if rule == "water_i78":
            i_req = m["I_eV_requested"] if m["I_eV_requested"] is not None else m["I_eV_effective"]
            ok = ok and abs(i_req - frozen.ICRU_I_VALUE_EV) <= 1e-9
        _need(ok, f"material {n!r} is outside the material rule of the stopping model")


def _source_top(eff: Mapping[str, Any]) -> float:
    """Upper end of the source energy interval: ``E0 + 6 sigma_E`` of a pencil source, the
    envelope ``e_cap`` (``max_j (E_j + 6 sigma_j)``) of a beamlet set."""
    src = eff["source"]
    if "envelope" in src:
        return float(src["envelope"]["e_cap_mev"])
    return float(src["kinetic_energy_mev"] + 6.0 * src["energy_sigma_mev"])


def _check_stopping_pins(doc: dict[str, Any]) -> None:
    """Registry-backed check of the COMPLETE derivable identity of ``effective.stopping`` (specs
    are immutable): version, kind, spec hash, interpolation, range start, decision, domain,
    declared pins and options (the requested spec's options plus the class and the requested and
    effective LS mode) equal the registered spec's, and ``data_used`` is exactly the multiset of
    ``(projectile, material, pin)`` uses of the run: the source projectile x the geometry
    materials (plus water when tallies need the LET row) x the pins the model reads for that
    projectile; none for an analytic model. A user stopping object is bound to the requested
    record's class, model id and spec hash (and nothing else); a model that is not registered
    keeps its declared binding limit."""
    eff, rq = doc["effective"], doc["requested"]
    st = eff["stopping"]
    rec = rq["physics"].get("stopping")
    _need(st["selected_by"] == ("stopping-object" if isinstance(rec, dict) else "stopping_model"),
          "effective.stopping.selected_by differs from the requested selection path")  # fmt: skip
    _need(st["range_construction"] == frozen.RANGE_CONSTRUCTION,
          "effective.stopping.range_construction differs from the frozen rule")  # fmt: skip
    if isinstance(rec, dict):  # a user stopping object: the requested record is all there is
        obj = rec.get("stopping_object", {})
        _need(st["model_id_requested"] == obj.get("model_id")
              and st["options"].get("class") == obj.get("class"),
              "effective.stopping model id or class differs from the request")  # fmt: skip
        if st["model_id_effective"] == st["model_id_requested"]:
            _need(st["spec_sha256"] == obj.get("spec_sha256"),
                  "effective.stopping.spec_sha256 differs from the request")  # fmt: skip
    spec = STOPPING_MODELS.get(st["model_id_effective"])
    req_spec = STOPPING_MODELS.get(st["model_id_requested"])
    if spec is None or req_spec is None:
        return
    declared = [_canonical(p) for p in spec.data]
    ls_req = str(req_spec.options.get("ls", "off"))
    cls = (rec.get("stopping_object", {}).get("class") if isinstance(rec, dict)
           else _REGISTERED_SOURCE_CLASS.get(st["model_id_requested"]))  # fmt: skip
    options = {**_canonical(req_spec.options), "class": cls,
               "ls_requested": ls_req,
               "ls_effective": ls_req if eff["source"]["z"] >= 2 else "off"}  # fmt: skip
    for key, want in (
        ("spec_sha256", spec_sha256(spec)), ("version", spec.version), ("kind", spec.kind),
        ("interpolation", spec.interpolation), ("range_start", spec.range_start),
        ("decision", spec.decision), ("domain", _canonical(spec.domain)),
        ("data_declared", declared), ("options", options),
    ):  # fmt: skip
        _need(isinstance(cls, str) and st[key] == want,
              f"effective.stopping.{key} differs from the registered model")  # fmt: skip
    mats = list(eff["geometry"]["materials"])
    if rq.get("tallies") and "water" not in mats:
        mats.append("water")  # the LET water row is a table of the run
    proj = eff["source"]["projectile"]
    mid = spec.model_id
    window = _REGISTERED_E_MAX_PER_U.get(mid)
    if window is not None:
        for sp in st["species_transported"]:
            _need(sp in window, f"stopping model {mid!r} does not support projectile {sp!r}")
        # the source interval [E_cut, E0 + 6 sigma_E] lies inside the window (config validation)
        a_src = eff["source"]["a"]
        top = _source_top(eff)
        _need(eff["physics"]["e_cut_effective_mev"] / a_src
              >= frozen.REGISTERED_E_MIN_PER_U * (1.0 - 1e-12)
              and top / a_src <= window[proj] * (1.0 + 1e-12),
              "the source energy interval is outside the window of the stopping model")  # fmt: skip
        if "nuclear" in eff and "transport_energy_bound_mev" in eff["nuclear"]:
            # the deuteron cutoff and interval [e_cut_d, transport bound] (config; proton nuclear)
            ec_d, t_bound = eff["nuclear"]["e_cut_deuteron_mev"], eff["nuclear"][
                "transport_energy_bound_mev"]  # fmt: skip
            d_a = frozen.PROJECTILES[frozen.DEUTERON_NAME][1]
            lo_u = frozen.REGISTERED_E_MIN_PER_U
            _need(ec_d == eff["physics"]["e_cut_deuteron_mev"],
                  "effective.nuclear.e_cut_deuteron_mev differs from physics")  # fmt: skip
            _need(ec_d / d_a >= lo_u * (1.0 - 1e-12) and ec_d >= 2.0 * lo_u * d_a
                  and t_bound / d_a <= window[frozen.DEUTERON_NAME] * (1.0 + 1e-12)
                  and t_bound <= window[proj] * a_src,
                  "the deuteron interval is outside the window of the model")  # fmt: skip
        _check_material_rule(doc, mats, _REGISTERED_MATERIAL_RULE[mid])
        resolved = {proj: {"e_min_per_u": frozen.REGISTERED_E_MIN_PER_U,
                           "e_max_per_u": window[proj]}}  # fmt: skip
        _need(st.get("domain_resolved") == (resolved if spec.kind == "tabulated" else None),
              "effective.stopping.domain_resolved differs from the registered window")  # fmt: skip
        if mid == NIST_MODEL_ID:  # the registry declares the content digest per projectile
            _need(st["content_sha256"] == spec.options["content_sha256"][proj],
                  "effective.stopping.content_sha256 differs from the NIST digest")  # fmt: skip
    ids = [] if spec.kind == "analytic" else _expected_pin_datasets(spec.model_id, proj)
    got: collections.Counter[tuple[str, str, str]] = collections.Counter()
    for use in st["data_used"]:
        reg = [d for d in declared if d["dataset_id"] == use["pin"].get("dataset_id")]
        _need(len(reg) == 1 and use["pin"] == reg[0] and len(use["table"]) == 2,
              "effective.stopping.data_used pin differs from the registered pin")  # fmt: skip
        got[(use["table"][0], use["table"][1], use["pin"]["dataset_id"])] += 1
    digest = st["content_sha256"]  # of the parsed table arrays: only the cache object has it
    if spec.kind == "analytic":
        _need(digest is None, "effective.stopping.content_sha256 of an analytic model must be null")
    elif ids:
        _need(isinstance(digest, str) and _hex(digest),
              "effective.stopping.content_sha256 of a tabulated model is not a digest")  # fmt: skip
    if ids is not None:  # a registered model without a known per-projectile rule: pins only
        want = collections.Counter((proj, m, i) for i in ids for m in mats)
        _need(got == want, "effective.stopping.data_used differs from the uses of the run: "
              f"{sorted(got.items())} != {sorted(want.items())}")  # fmt: skip


def _check_materials(doc: dict[str, Any]) -> None:
    """``effective_extra.materials`` is the complete definition of every geometry material of
    ``requested`` (composition, density, I, Sternheimer parameters, source); the effective I is
    recomputed by the library (Bragg additivity when none is requested)."""
    rq, eff = doc["requested"], doc["effective"]
    defs = {m["name"]: m for m in rq.get("materials", [])}
    got = doc["effective_extra"]["materials"]
    _need(len(got) == len(eff["geometry"]["materials"]), "effective_extra.materials: count")
    for g, name in zip(got, eff["geometry"]["materials"], strict=True):
        try:
            want = frozen.material_definition(defs[name])
        except (ValueError, KeyError, TypeError) as exc:
            raise _fail(f"requested material {name!r} is not a valid definition: {exc}") from exc
        gi, wi = g["I_eV_effective"], want["I_eV_effective"]
        _need(abs(gi - wi) <= 1e-12 * abs(wi), f"effective_extra.materials[{name!r}]: effective I")
        _need({k: v for k, v in g.items() if k != "I_eV_effective"}
              == {k: v for k, v in want.items() if k != "I_eV_effective"},
              f"effective_extra.materials[{name!r}] disagrees with requested.materials"
              )  # fmt: skip


@dataclass(frozen=True)
class _FrozenSpecies:
    """A species of the frozen 1.2 table: just what ``contract.reconcile`` reads."""

    name: str
    id: int
    z: int
    a: int

    @property
    def projectile(self) -> _FrozenSpecies:
        return self


def _frozen_species(name: str) -> _FrozenSpecies:
    if name not in frozen12.SPECIES_ZA:
        raise ValueError(f"unknown species {name!r}")
    z, a, _ = frozen12.SPECIES_ZA[name]
    return _FrozenSpecies(name, frozen12.SPECIES_IDS[name], z, a)


def _frozen_ion_nuclear_species(prim: Any) -> tuple[_FrozenSpecies, ...]:
    """Frozen twin of ``species.ion_nuclear_species`` (Z <= Z_P, A <= A_P, id order, ions only)."""
    fs = (_frozen_species(n) for n in frozen12.SPECIES_ZA)
    return tuple(sorted((f for f in fs if f.z <= prim.z and f.a <= prim.a), key=lambda f: f.id))


def _check_reconciliation(doc: dict[str, Any]) -> None:
    """Fields of ``effective`` that need no table, lookup or stopping object, bound to their
    ``requested`` counterpart by the frozen reconciliation table of decision 0045 section 4:
    the one implementation ``contract.reconcile`` that ``Simulation`` and ``save`` also call. The
    persisted ``effective_extra.resolutions`` must be exactly its output."""
    eff, rq = doc["effective"], doc["requested"]
    evidence = contract.evidence_from_origins(
        (
            e["origin"],
            e["content_sha256"] if e["origin"]["kind"] == "geometry" else None,
            tuple(int(n) for n in e["shape"]),
        )
        for e in doc["arrays"]
    )
    try:
        if doc.get("schema_version") == frozen12.SCHEMA_VERSION:
            # [2026-12-05, V3-009 S6b-1 fix 1] 1.2: the frozen species table, never the live one
            res = contract.reconcile(
                rq,
                eff,
                evidence,
                species_resolver=_frozen_species,
                ion_nuclear_species_fn=_frozen_ion_nuclear_species,
            )
        else:
            res = contract.reconcile(rq, eff, evidence)
    except UnsupportedCombinationError as exc:
        head = (
            "effective.scoring disagrees with requested.scoring"
            if str(exc).startswith("scoring")
            else "effective disagrees with requested"
        )
        raise _fail(f"{head}: {exc}") from exc
    _need([r.to_dict() for r in res] == doc["effective_extra"]["resolutions"],
          "effective_extra.resolutions differ from the reconciliation")  # fmt: skip
    ph = eff["physics"]
    _need(ph["scattering_E_s_mev"] == frozen.SCATTERING_E_S_MEV
          and ph["max_rejection_attempts"] == frozen.MAX_REJECTION_ATTEMPTS,
          "effective.physics engine constants differ from the library")  # fmt: skip


def _check_energy_structure(doc: dict[str, Any]) -> None:
    """Accounting identities that need no array (decision 0045 amendment A-1, item 4): per grid
    ``in_grid + quantization + outside = step_deposit + cutoff + nuclear_local`` and the closure
    ``initial - (step + cutoff + escaped + truncated + unaccounted + signed nuclear terms) =
    closure_residual_mev``; tolerance ``1e-9 max(1, |reference|)`` (sums in different float
    order); a nuclear result persists exactly the engine's nuclear key set."""
    eb, n = doc["accounting"]["energy_balance"], len(doc["effective"]["scoring"])
    for k in ("in_grid_mev", "outside_mev"):
        _need(len(eb[k]) == n, f"accounting.energy_balance.{k}: one entry per scoring grid")
    _need(len(eb["quantization_mev"]) in (0, n), "energy_balance.quantization_mev length")
    nuc = eb.get("nuclear_mev")
    nuc_dest = local = 0.0
    if "nuclear_mev" in eb:
        _need(
            isinstance(nuc, dict) and set(nuc) == set(frozen.NUCLEAR_TALLY_NAMES)
            and all(_is_num(v) for v in nuc.values()),
            "energy_balance.nuclear_mev: keys must be exactly "
            f"{sorted(frozen.NUCLEAR_TALLY_NAMES)}",
        )  # fmt: skip
        assert nuc is not None
        local = nuc["nuclear_local"]
        # nuclear_binding and nuclear_imbalance are SIGNED (NuclearEnergyBalance): only the
        # genuinely unsigned destinations are checked
        _need(all(nuc[k] >= 0 for k in frozen.NUCLEAR_UNSIGNED_DESTINATIONS),
              "energy_balance.nuclear_mev: unsigned destinations must be non-negative")  # fmt: skip
        _need(0 <= nuc["nuclear_alpha_local"] <= nuc["nuclear_local"] * (1 + 1e-12) + 1e-300,
              "energy_balance.nuclear_mev: 0 <= nuclear_alpha_local <= nuclear_local")  # fmt: skip
        nuc_dest = (nuc["nuclear_local"] + nuc["nuclear_escaped_neutron"]
                    + nuc["nuclear_escaped_gamma"] + nuc["nuclear_binding"]
                    + nuc["nuclear_imbalance"])  # fmt: skip
    ion = eb.get("ion_nuclear_mev")
    if ion is not None:  # schema 1.2 ion + nuclear: the additive destination and the sub-terms
        _need(isinstance(ion, dict) and set(ion) == set(frozen12.ION_NUCLEAR_BALANCE_KEYS)
              and all(_is_num(v) and v >= 0 for v in ion.values()),
              "energy_balance.ion_nuclear_mev: exact keys, all non-negative numbers")  # fmt: skip
        nuc_dest += ion[frozen12.ION_NUCLEAR_ADDITIVE]
        z_sum = sum(ion[f"fragment_escaped_z{z}"] for z in range(1, 9))
        _need(z_sum <= eb["escaped_mev"] + 1e-9 * max(1.0, abs(eb["initial_mev"])),
              "ion_nuclear_mev: sum of fragment_escaped_z exceeds escaped_mev")  # fmt: skip
    total = sum(eb[k] for k in ("step_deposit_mev", "cutoff_mev", "escaped_mev", "truncated_mev",
                                "unaccounted_mev")) + nuc_dest  # fmt: skip
    tol = 1e-9 * max(1.0, abs(eb["initial_mev"]))
    resid = eb["initial_mev"] - total - eb["closure_residual_mev"]
    _need(abs(resid) <= tol, "energy_balance: closure_residual_mev disagrees with identity")
    grid_total = eb["step_deposit_mev"] + eb["cutoff_mev"] + local
    gtol = 1e-9 * max(1.0, abs(grid_total))
    if (
        doc.get("schema_version") in (frozen11.SCHEMA_VERSION, frozen12.SCHEMA_VERSION)
        and doc.get("run", {}).get("precision") == "float32"
    ):
        # schema 1.1 ONLY (schema 1.0 keeps its frozen 1e-9 for every precision: version
        # stability of the V3-006 contract; decision 0045 later observation): the same float32
        # step-geometry rounding of the apportioning as INF-7 (plan A-9): the grid-level closure
        # is a weighted mean of the per-step errors, so the float32 bound of the bundle's own n_p
        # applies (never below the float64 tolerance)
        try:
            f32_rtol = frozen11.rtol_inf7("float32", doc["effective"].get("scoring_pieces"))
        except ValueError as exc:
            raise _fail(f"energy_balance: {exc}") from exc
        gtol = max(gtol, f32_rtol * max(1.0, abs(grid_total)))
    for i in range(n):
        quant = eb["quantization_mev"][i] if eb["quantization_mev"] else 0.0
        _need(eb["in_grid_mev"][i] >= 0 and eb["outside_mev"][i] >= 0,
              f"energy_balance: negative in-grid or outside energy of grid {i}")  # fmt: skip
        _need(abs(eb["in_grid_mev"][i] + quant + eb["outside_mev"][i] - grid_total) <= gtol,
              f"energy_balance: in_grid + quantization + outside != deposits, grid {i}"
              )  # fmt: skip


# ---- the channel plan derived from the REQUESTED tallies (no value of effective.tallies is used)

_QRULES = {  # quantity -> (numerator kind, class, denominator, units, definition)
    "fluence": ("L", frozen.CLASS_STEP, None, "mm", "sum of path lengths"),
    "let_t": ("LS", frozen.CLASS_STEP, ("L", frozen.CLASS_STEP), "MeV/mm",
              "sum(l S)/sum(l), S = unrestricted electronic stopping power in water"),
    "let_d": ("LS2", frozen.CLASS_STEP, ("LS", frozen.CLASS_STEP), "MeV/mm",
              "sum(l S^2)/sum(l S), S in water"),
    "let_d_eps": ("ES", frozen.CLASS_STEP, ("E", frozen.CLASS_STEP), "MeV/mm",
                  "sum(eps S)/sum(eps) over step deposits, S in water"),
}  # fmt: skip


def _derive_channel_plan(
    doc: dict[str, Any],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], int, int]:
    """The channel plan of a document: ``derive_channel_plan`` of its ``requested`` block with the
    lookup names of ``provenance.data.lookups``."""
    _require_readable_rule(doc)
    names = [x["name"] for x in doc["provenance"]["data"]["lookups"]]
    tl = doc.get("effective", {}).get("tallies")
    sec = None if not tl else _secondary_names(tl.get("bounds", {}))
    return derive_channel_plan(doc["requested"], names, sec)


def _ion_species_ids(rq: Mapping[str, Any]) -> frozenset[int]:
    """The species ids an ion + nuclear run transports (``IonCapacity.species_ids``), from the
    frozen 1.2 table ``ION_NUCLEAR_SPECIES_IDS`` (never the live registry) by the requested
    projectile; empty for every other run type. These are the fragment ids ``compile_channels``
    adds to the default and automatic species rows."""
    pr = rq["source"]["projectile"]
    name = pr if isinstance(pr, str) else pr["name"]
    if not rq["physics"]["nuclear"]:
        return frozenset()
    return frozenset(frozen12.ION_NUCLEAR_SPECIES_IDS.get(name, ()))


def _frozen_species_row(
    species: tuple[str, ...] | None, *, include_pseudo: bool, extra_ids: frozenset[int]
) -> tuple[int, ...]:
    """``channels._species_row`` on the frozen 1.2 species ids."""
    row = [0] * frozen12.N_SPECIES_SLOTS
    if species is None:
        for i in (*frozen12.TRANSPORTED_IDS, *sorted(extra_ids)):
            row[i] = 1
        if include_pseudo:
            row[frozen12.NUCLEAR_LOCAL_ID] = 1
    else:
        for n in species:
            row[frozen12.SPECIES_IDS[n]] = 1
    return tuple(row)


def derive_channel_plan(
    rq: Mapping[str, Any], lnames: Sequence[str], secondary: Sequence[str] | None = None
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], int, int]:
    """``(channels, quantities, total_size, n_residual_columns)`` that ``compile_channels`` builds
    from the requested tallies, grids and lookup units (the species rows of an ion + nuclear run
    carry its transported fragment ids, ``_ion_species_ids``): the channel specs, their
    deduplication and order, the automatic channels of every used grid, the sizes, offsets and
    the quantity definitions. The numerical quanta and bounds (``k``, ``bound_per_history``) are
    not derived. ``secondary`` (ion + nuclear runs): the path-term species names (the secondary
    species of the run, from the persisted bounds); with it every LS2 channel is expanded into its
    single-species sub-accumulators (``frozen12.ls2_sub_parts``) and carries ``recombined_from``
    ([2026-12-05, V3-009 S6b-2: per-species LS2 sub-accumulators])."""
    grids = rq["scoring"]
    gi_of = {g["name"]: i for i, g in enumerate(grids)}
    lunits = [r["units"] for r in rq.get("lookups", [])]
    extra_ids = _ion_species_ids(rq)
    specs: dict[tuple[Any, ...], dict[str, Any]] = {}

    def get(kind: str, gi: int, cls: int, species: Any, gen: tuple[int, int], li: int = -1,
            sp: Any = None, pseudo: bool = False) -> tuple[Any, ...]:  # fmt: skip
        row = _frozen_species_row(None if species is None else tuple(species),
                                  include_pseudo=pseudo, extra_ids=extra_ids)  # fmt: skip
        key = (kind, gi, cls, row, gen, li, None if sp is None else (sp.edges, sp.log))
        specs.setdefault(key, {"kind": kind, "grid": gi, "class_mask": cls, "row": row,
                               "gen": gen, "li": li, "sp": sp})  # fmt: skip
        return key

    qdefs: list[tuple[dict[str, Any], str, tuple[Any, ...], Any, str, str]] = []
    used: set[int] = set()
    both = frozen.CLASS_STEP | frozen.CLASS_LOCAL
    for t in rq.get("tallies", []):
        gi = gi_of[t["grid"]]
        used.add(gi)
        if t.get("let_medium") not in frozen.TALLY_LET_MEDIUM:
            raise _fail(f"requested tally {t['name']!r}: let_medium {t.get('let_medium')!r} is "
                        f"not realised by any channel kind "
                        f"({list(frozen.TALLY_LET_MEDIUM)})")  # fmt: skip
        if t.get("dose_reference") not in frozen.TALLY_DOSE_REFERENCE:
            raise _fail(f"requested tally {t['name']!r}: dose_reference "
                        f"{t.get('dose_reference')!r} is not realised by any channel kind "
                        f"({list(frozen.TALLY_DOSE_REFERENCE)})")  # fmt: skip
        gen, q, sps = _generation_range(t["generation"]), t["quantity"], t["species"]
        li, lu, sp = -1, "", None
        if t["lookup"] is not None:
            li = lnames.index(t["lookup"])
            lu = lunits[li]
        if t["energy_edges_mev_per_u"] is not None:
            sp = _spectrum_spec(t["name"], tuple(t["energy_edges_mev_per_u"]))

        def spec(kind: str, cls: int, li: int = -1, sp: Any = None, _g: int = gi,
                 _gen: tuple[int, int] = gen, _s: Any = sps) -> tuple[Any, ...]:  # fmt: skip
            pseudo = kind == "E" and bool(cls & frozen.CLASS_LOCAL) and _s is None
            return get(kind, _g, cls, _s, _gen, li, sp, pseudo=pseudo)

        if q in ("edep", "dose"):
            qdefs.append((t, "linear", spec("E", both), None, "MeV", f"sum of deposits ({q})"))
        elif q in _QRULES:
            nk, nc, den, units, defn = _QRULES[q]
            qdefs.append((t, "ratio" if den else "linear", spec(nk, nc),
                          None if den is None else spec(*den), units, defn))  # fmt: skip
        elif q == "lookup_sum":
            qdefs.append((t, "linear", spec("FE", frozen.CLASS_STEP, li=li), None, f"MeV*[{lu}]",
                          "sum(eps f)"))  # fmt: skip
        elif q == "lookup_dose_avg":
            qdefs.append((t, "ratio", spec("FE", frozen.CLASS_STEP, li=li),
                          spec("E", frozen.CLASS_STEP), lu,
                          "sum(eps f)/sum(eps) over step deposits"))  # fmt: skip
        elif q == "fluence_spectrum":
            qdefs.append((t, "linear", spec("FL", frozen.CLASS_STEP, sp=sp), None, "mm",
                          "sum of path lengths per energy bin per nucleon (under/overflow "
                          "included)"))  # fmt: skip
        else:
            raise _fail(f"requested tally {t['name']!r}: unknown quantity {q!r}")
    for gi in sorted(used):
        get("N", gi, frozen.CLASS_STEP, None, (0, frozen.GEN_MAX))
        get("N", gi, frozen.CLASS_LOCAL, None, (0, frozen.GEN_MAX), pseudo=True)
        get("E", gi, frozen.CLASS_LOCAL, None, (0, frozen.GEN_MAX), pseudo=True)
    children: dict[tuple[Any, ...], list[tuple[Any, ...]]] = {}
    if secondary is not None and extra_ids:
        pr = rq["source"]["projectile"]
        proj_id = frozen12.SPECIES_IDS[pr if isinstance(pr, str) else pr["name"]]
        sec_ids = tuple(frozen12.SPECIES_IDS[n] for n in secondary)
        for key, s in list(specs.items()):
            if s["kind"] != "LS2":
                continue
            row_ids = [i for i, v in enumerate(s["row"]) if v]
            kids: list[tuple[Any, ...]] = []
            for sid, g in frozen12.ls2_sub_parts(row_ids, s["gen"], proj_id, sec_ids):
                row = tuple(int(i == sid) for i in range(len(s["row"])))
                ck = ("LS2", s["grid"], s["class_mask"], row, g, s["li"], None)
                specs.setdefault(ck, {"kind": "LS2", "grid": s["grid"],
                                      "class_mask": s["class_mask"], "row": row, "gen": g,
                                      "li": s["li"], "sp": None})  # fmt: skip
                kids.append(ck)
            if kids and not (len(kids) == 1 and kids[0] == key):
                children[key] = kids
    ordered = sorted(specs.items(), key=lambda kv: kv[1]["grid"])
    channels: list[dict[str, Any]] = []
    index: dict[tuple[Any, ...], int] = {}
    offset = n_res = 0
    for key, s in ordered:
        shp = grids[s["grid"]]["shape"]
        nvox = int(shp[0]) * int(shp[1]) * int(shp[2])
        sp = s["sp"]
        size = nvox * (sp.n_bins + 2 if sp is not None else 1)
        index[key] = len(channels)
        channels.append({
            "kind": s["kind"], "grid": s["grid"], "class_mask": s["class_mask"],
            "species": [i for i, v in enumerate(s["row"]) if v], "generation": list(s["gen"]),
            "lookup": s["li"],
            "spectrum": None if sp is None else {"edges": list(sp.edges), "log": sp.log},
            "size": size, "offset": offset,
        })  # fmt: skip
        offset += size
        n_res += s["kind"] != "N" and key not in children
    for pk, kids2 in children.items():
        channels[index[pk]]["recombined_from"] = [index[ck] for ck in kids2]
    quantities = [
        {"name": t["name"], "kind": kind, "numerator": index[num],
         "denominator": None if den is None else index[den], "units": units, "definition": defn}
        for t, kind, num, den, units, defn in qdefs
    ]  # fmt: skip
    return channels, quantities, offset, n_res


def _check_channel_numerics(doc: dict[str, Any], got: list[dict[str, Any]]) -> None:
    """Quantum exponent ``k`` and ``bound_per_history`` of EVERY channel, recomputed as
    ``compile_channels`` does: E channels ``k = 30`` with the common history energy bound
    ``e_hist`` (``bounds.E_hi_mev`` for a primary-only run, ``bounds.E_bound_mev`` for a nuclear
    run); N channels ``k = 0`` with ``max_steps 2 scoring_pieces`` (times ``max_particles`` for a
    nuclear run); L and FL ``B_L``, LS ``B_LS``, LS2 ``B_LS2``, ES ``B_ES`` with
    ``k = adaptive_exponent(histories_per_batch, bound)`` (FL shares the exponent of L); FE
    channels are bound by ``lookup_plan`` (``_check_lookup_plan``). The table-derived inputs
    (``e_hist`` of a primary-only run beyond ``E_hi``, ``S_w_max``, ``B_L``) are declared limits;
    their algebraic relations (``B_LS = S_w_max B_L``, ``B_LS2 = S_w_max B_LS``,
    ``B_ES = S_w_max e_hist``) are enforced."""
    eff, tl = doc["effective"], doc["effective"]["tallies"]
    b = tl["bounds"]
    nuclear = "nuclear" in eff
    ion_run = _run_type(doc) == "ion_nuclear"
    try:
        hpb = doc["run"]["n_histories"] // doc["run"]["n_batches"]
        ebs = {c["bound_per_history"] for c in got if c["kind"] == "E"}
        _need(len(ebs) == 1, "the energy channels have no common per-history bound")
        e_hist = next(iter(ebs))
        _need(("E_bound_mev" in b) == nuclear and ("max_particles" in b) == nuclear,
              "effective.tallies.bounds nuclear entries disagree with the nuclear run")  # fmt: skip
        # E_hi = min(E0 + 6 sigma, table maximum) as compile_channels: the table maximum of a
        # registered model is its frozen window end (MeV/u) times the mass number; for a user
        # stopping object it is a declared limit, so only E0 <= E_hi <= E0 + 6 sigma holds
        e0, sg = eff["source"]["kinetic_energy_mev"], eff["source"]["energy_sigma_mev"]
        e_hi, want = b["E_hi_mev"], e0 + 6.0 * sg
        cap_u = _REGISTERED_E_MAX_PER_U.get(eff["stopping"]["model_id_effective"], {}).get(
            eff["source"]["projectile"])  # fmt: skip
        if cap_u is None:
            _need(e0 <= e_hi <= want, "bounds.E_hi_mev is outside [E0, E0 + 6 sigma_E]")
        else:
            _need(e_hi == min(want, cap_u * eff["source"]["a"]),
                  "bounds.E_hi_mev differs from min(E0 + 6 sigma_E, table maximum)")  # fmt: skip
        if ion_run:  # e_hist = max(E_hi, E_hi - Q_min) (config._ion_capacity), Q_min recorded
            q_min = b["Q_min_mev"]
            _need(_is_num(q_min), "effective.tallies.bounds.Q_min_mev: expected a finite number")
            e_nuc = max(e_hi, e_hi - q_min)
        elif nuclear:  # e_hist = max(E_hi, the persisted nuclear history-energy bound)
            e_nuc = max(e_hi, eff["nuclear"]["history_energy_bound_mev"])
        if nuclear:
            _need(b["E_bound_mev"] == e_hist == e_nuc
                  and float(b["max_particles"]) == frozen.NUCLEAR_MAX_PARTICLES,
                  "effective.tallies.bounds energy bound or particle limit differs")  # fmt: skip
        else:
            _need(e_hi == e_hist, "the energy-channel bound differs from bounds.E_hi_mev")
        s_max, b_l = b["S_w_max_mev_per_mm"], b["B_L_mm"]
        _need(b["B_LS_mev"] == s_max * b_l and b["B_LS2"] == s_max * b["B_LS_mev"]
              and b["B_ES"] == s_max * e_hist,
              "effective.tallies.bounds B_LS, B_LS2 or B_ES differ from S_w_max B_L")  # fmt: skip
        n_bound = float(eff["max_steps"]) * 2.0 * eff["scoring_pieces"] * (
            frozen.NUCLEAR_MAX_PARTICLES if nuclear else 1)  # fmt: skip
        bound = {"E": e_hist, "N": n_bound, "L": b_l, "FL": b_l, "LS": b["B_LS_mev"],
                 "LS2": b["B_LS2"], "ES": b["B_ES"]}  # fmt: skip
        k_l = frozen.adaptive_exponent(hpb, b_l) if any(
            c["kind"] in ("L", "FL") for c in got) else 0  # fmt: skip
        sub_mode = ion_run and any(k.startswith("ls2_sub:") for k in b)
        if sub_mode:
            _check_ls2_sub_accumulators(doc, got, hpb)
        for c in got:
            kind = c["kind"]
            if kind == "FE" or (sub_mode and kind == "LS2"):
                continue
            if kind == "E":
                k = frozen.E_QUANTUM_EXPONENT
            elif kind == "N":
                k = 0
            elif kind in ("L", "FL"):
                k = k_l
            else:
                k = frozen.adaptive_exponent(hpb, bound[kind])
            _need(c["k"] == k and c["bound_per_history"] == bound[kind],
                  f"effective.tallies channel of kind {kind}: the quantum exponent or the "
                  "bound per history differs from the recomputed plan")  # fmt: skip
    except (KeyError, TypeError, ValueError) as exc:
        raise _fail(f"effective.tallies numerical plan is inconsistent: {exc}") from exc


def _recombine_ls2(subs: list[tuple[Any, int]]) -> tuple[Any, int]:
    """Exact recombination ``A = sum a_s 2^(K - k_s)`` (Python integers, an object array) with
    ``K = max k_s``; the value is ``A 2^-K`` (converted once to float64 by the caller). The
    persisted ``batch_sub_NN`` arrays of a quantity are int64 in units of ``2^-k_s``
    ([2026-12-05, V3-009 S6b-2]); the frozen twin of ``channels.recombine_ls2``."""
    k_top = max(k for _, k in subs)
    total: Any = None
    for a, k in subs:
        t = np.asarray(a).astype(object) * (1 << (k_top - k))
        total = t if total is None else total + t
    return total, int(k_top)


def _check_ls2_sub_accumulators(doc: dict[str, Any], got: list[dict[str, Any]], hpb: int) -> None:
    """[2026-12-05, V3-009 S6b-2: per-species LS2 sub-accumulators] Numerics of the LS2 channels of
    an ion + nuclear run. Every single-species sub-accumulator (a LS2 channel without
    ``recombined_from``) has the label ``primary`` (projectile, generation (0, 0)) or its species
    name, ``bound_per_history = S_bar_max^2 B_L,sigma`` from the recorded
    ``ls2_sub:<label>:{s_bar_max,b_l_mm}`` and ``k = adaptive_exponent(hpb, bound)``;
    ``B_L,sigma`` is ``B_L_term_primary_mm`` (primary) or ``1.25 min(N_s mpb_s, bound_mm)``
    (secondary, the v2 rule). A recombined channel has ``k`` = the largest ``k`` of its
    sub-accumulators and the global ``B_LS2``. The recorded labels are exactly the used ones. The
    raw int64 sub-accumulators are not persisted, so the recombined values cannot be re-summed:
    the reader verifies the plan (indices, per-key bounds and exponents) that fixes the
    recombination ``A 2^-K`` of ``recombine_ls2``."""
    b = doc["effective"]["tallies"]["bounds"]
    pr = doc["requested"]["source"]["projectile"]
    proj_id = frozen12.SPECIES_IDS[pr if isinstance(pr, str) else pr["name"]]
    name_of = {v: k for k, v in frozen12.SPECIES_IDS.items()}
    used: set[str] = set()
    try:
        for c in got:
            if c["kind"] != "LS2":
                continue
            rec = c.get("recombined_from")
            if rec is not None:
                _need(isinstance(rec, list) and len(rec) > 0
                      and all(isinstance(j, int) for j in rec),
                      "recombined_from: expected a non-empty list of channel indices")  # fmt: skip
                subs = [got[j] for j in rec]
                _need(all(x["kind"] == "LS2" and "recombined_from" not in x for x in subs)
                      and len(set(rec)) == len(rec),
                      "recombined_from: entries must be distinct LS2 sub-accumulators")  # fmt: skip
                _need(c["k"] == max(x["k"] for x in subs) and c["bound_per_history"] == b["B_LS2"],
                      "recombined LS2 channel: k or bound differs from its subs")  # fmt: skip
                continue
            ids = c["species"]
            _need(len(ids) == 1, "LS2 sub-accumulator: expected exactly one species")
            lab = "primary" if ids[0] == proj_id and c["generation"] == [0, 0] else name_of[ids[0]]
            used.add(lab)
            sb, bl = b[f"ls2_sub:{lab}:s_bar_max"], b[f"ls2_sub:{lab}:b_l_mm"]
            _need(_is_num(sb) and sb > 0.0 and _is_num(bl) and bl > 0.0,
                  f"ls2_sub:{lab}: expected positive numbers")  # fmt: skip
            if lab == "primary":
                _need(bl == b["B_L_term_primary_mm"], "ls2_sub:primary:b_l_mm differs from B_L")
            else:
                _need(_is_num(b["path_term:energy:bound_mm"]), "no v2 energy term for a sub-key")
                want = frozen12.STRAGGLING_MARGIN * min(
                    float(b[f"path_term:{lab}:n_max"]) * float(b[f"path_term:{lab}:mpb_mm"]),
                    b["path_term:energy:bound_mm"])  # fmt: skip
                _need(bl == want, f"ls2_sub:{lab}:b_l_mm differs from its path terms")
            bound = sb * (sb * bl)
            k_want = frozen.adaptive_exponent(hpb, bound)
            _need(c["bound_per_history"] == bound and c["k"] == k_want,
                  f"LS2 sub-accumulator {lab}: the quantum exponent or the bound differs from "
                  "the recomputed plan")  # fmt: skip
        recorded = {k.split(":")[1] for k in b if k.startswith("ls2_sub:")}
        _need(recorded == used, "ls2_sub bounds entries differ from the sub-accumulators used")
    except (KeyError, TypeError, ValueError, IndexError) as exc:
        raise _fail(f"effective.tallies LS2 sub-accumulator plan is inconsistent: {exc}") from exc


def _check_channel_plan(doc: dict[str, Any]) -> None:
    """``effective.tallies`` must EQUAL the plan derived from ``requested`` (its channels except
    the numerical quanta and bounds, its quantities, sizes, residual columns, histories per batch
    and memory); without requested tallies it must be null."""
    eff, rq = doc["effective"], doc["requested"]
    tl = eff["tallies"]
    if not rq.get("tallies"):
        _need(tl is None, "effective.tallies must be null without requested tallies")
        return
    _need(tl is not None, "effective.tallies is null although tallies were requested")
    assert tl is not None
    ion_ids = _ion_species_ids(rq)
    if ion_ids:  # the persisted transported set is the registry rule of the projectile
        sp = doc["effective"]["nuclear"].get("species")
        _need(
            isinstance(sp, dict) and {k for k in sp} == {str(i) for i in ion_ids},
            "effective.nuclear.species differs from the transported species of the projectile",
        )
    channels, quantities, total, n_res = _derive_channel_plan(doc)
    got = tl["channels"]
    _need(len(got) == len(channels), "effective.tallies.channels differ from the requested plan")
    for c, w in zip(got, channels, strict=True):
        core = {k: v for k, v in c.items() if k not in ("k", "bound_per_history")}
        _need(core == w, "effective.tallies.channels differ from the plan from requested.tallies")
        # k may be negative (a coarse quantum is legal): only the bound is signed
        _need(c["bound_per_history"] >= 0, "channel bound is negative")
    _check_channel_numerics(doc, got)
    _need(
        tl["quantities"] == quantities,
        "effective.tallies.quantities differ from the plan from requested.tallies",
    )
    run = doc["run"]
    nvox = sum(int(g["shape"][0]) * int(g["shape"][1]) * int(g["shape"][2]) for g in rq["scoring"])
    planes = frozen12.N_SPECIES if _run_type(doc) == "ion_nuclear" else 0  # species slice planes
    want = {
        "n_channels": len(channels), "total_size": total, "n_residual_columns": n_res,
        "histories_per_batch": run["n_histories"] // run["n_batches"],
        "memory_bytes": run["n_batches"] * (nvox * (1 + planes) + total) * 8 * run["cpu_workers"],
    }  # fmt: skip
    _need({k: tl[k] for k in want} == want, "effective.tallies sizes differ from the plan")
    _need(tl["lookups"] == doc["provenance"]["data"]["lookups"],
          "effective.tallies.lookups differ from provenance.data.lookups")  # fmt: skip
    _check_lookup_plan(doc, got)


_F_MIN, _F_MAX = math.ldexp(1.0, -60), math.ldexp(1.0, 60)  # channels.FE_F_{MIN,MAX}_EXPONENT


def _check_lookup_plan(doc: dict[str, Any], got: list[dict[str, Any]]) -> None:
    """The numerical plan of the lookup channels from the persisted per-channel ``f_max``:
    ``k = fe_exponent(f_max)`` (frozen), ``bound_per_history = f_max * e_hist`` (``e_hist`` is the
    bound of the energy channels), ``bounds.f_max`` the maximum. The ``f_max`` values themselves
    need the table values and stay bound to the lookup digests only (a declared limit)."""
    tl = doc["effective"]["tallies"]
    plan = doc["effective_extra"]["lookup_plan"]
    fe = [(i, c) for i, c in enumerate(got) if c["kind"] == "FE"]
    _need([e["channel"] for e in plan] == [i for i, _ in fe],
          "effective_extra.lookup_plan does not list exactly the FE channels")  # fmt: skip
    ebounds = {c["bound_per_history"] for c in got if c["kind"] == "E"}
    _need(len(ebounds) == 1, "the energy channels have no common per-history bound")
    e_hist = next(iter(ebounds))
    names = [x["name"] for x in doc["provenance"]["data"]["lookups"]]
    for e, (_i, c) in zip(plan, fe, strict=True):
        f = float(e["f_max"])
        _need(c["lookup"] in range(len(names)) and e["lookup"] == names[c["lookup"]],
              "effective_extra.lookup_plan names a different lookup than its channel")  # fmt: skip
        _need(_F_MIN <= f <= _F_MAX, "lookup_plan f_max is outside the admissible lookup range")
        _need(c["k"] == frozen.fe_exponent(f),
              "FE channel quantum disagrees with its persisted f_max")  # fmt: skip
        _need(c["bound_per_history"] == f * e_hist,
              "FE channel bound disagrees with its persisted f_max")  # fmt: skip
    want = max((float(e["f_max"]) for e in plan), default=0.0)
    _need(tl["bounds"].get("f_max") == want, "effective.tallies.bounds.f_max is not the maximum")


_REGISTERED_SOURCE_CLASS = {**frozen.REGISTERED_SOURCE_CLASS, **frozen12.REGISTERED_SOURCE_CLASS}
_REGISTERED_E_MAX_PER_U = {**frozen.REGISTERED_E_MAX_PER_U, **frozen12.REGISTERED_E_MAX_PER_U}
_REGISTERED_MATERIAL_RULE = {**frozen.REGISTERED_MATERIAL_RULE, **frozen12.REGISTERED_MATERIAL_RULE}
_TOP_OPTIONAL = ("beamlets", "influence")  # schema 1.1, beamlet-set sources only
_TOP_OPTIONAL_12 = frozen12.TOP_KEYS_1_2  # schema 1.2, ion + nuclear runs only


def _is_beamlet_doc(doc: Mapping[str, Any]) -> bool:
    rq = doc.get("requested")
    src = rq.get("source") if isinstance(rq, dict) else None
    return isinstance(src, dict) and src.get("type") == "beamlets"


_BEAMLET_12_NAMES = frozenset(f"beamlet__{k}" for k in frozen12.ION_NUCLEAR_BALANCE_KEYS)


def _check_ion_nuclear_keys(doc: dict[str, Any], version: str) -> None:
    """Schema 1.2 keys: refused in 1.0/1.1 (naming the key); required in a 1.2 ion + nuclear
    document and refused in any other 1.2 document."""
    acc = doc.get("accounting")
    acc = acc if isinstance(acc, dict) else {}
    eb = acc.get("energy_balance")
    eb = eb if isinstance(eb, dict) else {}
    cn = acc.get("counters")
    cn = cn if isinstance(cn, dict) else {}
    _entries = doc["arrays"] if isinstance(doc.get("arrays"), list) else []
    found = (
        [k for k in frozen12.TOP_KEYS_1_2 if k in doc]
        + (["accounting.ion_nuclear"] if "ion_nuclear" in acc else [])
        + (["energy_balance.ion_nuclear_mev"] if "ion_nuclear_mev" in eb else [])
        + [f"counters.{k}" for k in frozen12.ION_NUCLEAR_COUNTER_KEYS if k in cn]
        + [
            e["name"] for e in _entries
            if isinstance(e, dict) and isinstance(e.get("name"), str)
            and (re.fullmatch(r"influence__s\d\d__\w+", e["name"])
                 or e["name"] in _BEAMLET_12_NAMES)
        ]  # the 1.2 beamlet / species-slice arrays
    )  # fmt: skip
    eff = doc.get("effective")
    src = eff.get("source") if isinstance(eff, dict) else None
    ion_nuc = (
        isinstance(eff, dict) and "nuclear" in eff and isinstance(src, dict)
        and isinstance(src.get("z"), int) and src["z"] >= 2
    )  # fmt: skip
    if version != frozen12.SCHEMA_VERSION:
        if found:
            raise _fail(f"key {found[0]!r} requires schema {frozen12.SCHEMA_VERSION}")
        if ion_nuc:
            raise _fail("ion + nuclear results require schema 1.2")
        return
    have = {"species_axis", "accounting.ion_nuclear", "energy_balance.ion_nuclear_mev"} & set(found)
    if ion_nuc:
        missing = {
            "species_axis",
            "accounting.ion_nuclear",
            "energy_balance.ion_nuclear_mev",
        } - have
        if missing:
            raise _fail(f"ion + nuclear document: missing {sorted(missing)}")
        _need(doc["species_axis"] == [dict(r) for r in frozen12.SPECIES_AXIS],
              "species_axis differs from the frozen species axis")  # fmt: skip
        if "validation_status" in doc:
            _need(doc["validation_status"] == frozen12.VALIDATION_STATUS_ION_NUCLEAR,
                  "validation_status differs from the frozen value")  # fmt: skip
    elif found:
        raise _fail(f"key {found[0]!r} is only part of an ion + nuclear document")


def _check_version_and_kind(doc: dict[str, Any]) -> None:
    """Schema 1.0, 1.1 and 1.2 are known ('1.3', '2.0' are refused); ``kind = "influence"`` and the
    optional blocks exist only in 1.1 and only for a beamlet-set source (PER-3, PER-4)."""
    version, kind, is_bl = doc["schema_version"], doc["kind"], _is_beamlet_doc(doc)
    if version not in KNOWN_VERSIONS:
        raise _fail(f"unknown schema_version {version!r}; known: {KNOWN_VERSIONS}")
    if kind not in (KIND, KIND_INFLUENCE):
        raise _fail(f"unknown kind {kind!r}")
    _check_ion_nuclear_keys(doc, version)
    if version == SCHEMA_VERSION:
        if kind != KIND:
            raise _fail(f"kind {kind!r} requires schema_version {SCHEMA_VERSION_BEAMLETS}")
        if is_bl:
            raise _fail(f"a beamlet-set bundle requires schema_version {SCHEMA_VERSION_BEAMLETS}")
        extra = [k for k in _TOP_OPTIONAL if k in doc]
        if extra:
            raise _fail(f"block(s) {extra} are not part of schema {SCHEMA_VERSION}")
        return
    if not is_bl:
        # a 1.1 pencil document (the written version of every run since S6a fix 2): kind
        # transport, none of the optional blocks and no beamlet__* / influence__* array
        if kind != KIND:
            raise _fail(f"kind {kind!r} requires a beamlet-set source")
        extra = [k for k in _TOP_OPTIONAL if k in doc]
        if extra:
            raise _fail(f"block(s) {extra} require a beamlet-set source")
        arrs = doc.get("arrays")
        bad = [
            e["name"] for e in (arrs if isinstance(arrs, list) else [])
            if isinstance(e, dict) and isinstance(e.get("name"), str)
            and e["name"].startswith(("beamlet__", "influence__"))
        ]  # fmt: skip
        if bad:
            raise _fail(f"array(s) {bad} require a beamlet-set source")
        return
    _need("beamlets" in doc, "beamlets block is missing (schema 1.1)")
    inf = doc["requested"].get("influence")
    _need((kind == KIND_INFLUENCE) == (inf is not None),
          "kind disagrees with requested.influence")  # fmt: skip
    if kind == KIND_INFLUENCE:
        _need("influence" in doc, "influence block is missing for kind 'influence'")
    else:
        _need("influence" not in doc, "influence block present for kind 'transport'")


def _check_structure(doc: Any) -> None:
    _keys(doc, _TOP, "result.json", (*_TOP_OPTIONAL, *_TOP_OPTIONAL_12))
    if doc["schema"] != SCHEMA:
        raise _fail(f"schema {doc['schema']!r} is not {SCHEMA!r}")
    _check_version_and_kind(doc)
    if not isinstance(doc["valid"], bool):
        raise _fail("valid must be a boolean")
    _check_run(_keys(doc["run"], _RUN, "run"))
    st = _keys(doc["statistics"], _STAT, "statistics")
    if not isinstance(st["grids"], list):
        raise _fail("statistics.grids: expected a list")
    for i, g in enumerate(st["grids"]):
        _keys(g, _GRIDSTAT, f"statistics.grids[{i}]")
    _check_statistics(st)
    _keys(doc["accounting"], _ACC, "accounting", ("ion_nuclear",))
    for k in ("requested", "effective", "units", "provenance"):
        if not isinstance(doc[k], dict):
            raise _fail(f"{k}: expected an object")
    _keys(doc["provenance"], _PROV, "provenance")
    _need(doc["units"] == UNITS_TABLE, "units: differs from the unit table")
    _check_extra(_keys(doc["effective_extra"], _EXTRA, "effective_extra"))
    try:
        validate_dict_structure(doc["requested"])
    except ConfigError as exc:
        raise _fail(f"requested: {exc}") from exc
    _check_effective(doc["effective"], _is_beamlet_doc(doc))
    _check_provenance(doc["provenance"])
    _check_run_binding(doc)
    _check_effective_binding(doc)
    _check_accounting(doc)
    _check_manifest(_keys(doc["input_manifest"], _MANIFEST, "input_manifest"))
    if not isinstance(doc["arrays"], list):
        raise _fail("arrays: expected a list")
    for i, e in enumerate(doc["arrays"]):
        _keys(e, _ENTRY, f"arrays[{i}]")
        if not isinstance(e["origin"], dict) or not set(e["origin"]) <= _ORIGIN_KEYS:
            raise _fail(f"arrays[{i}].origin: unknown field(s)")
        for k in ("name", "dtype", "units", "definition"):
            if not isinstance(e[k], str):
                raise _fail(f"arrays[{i}].{k}: expected a string")
        if not (isinstance(e["axes"], list) and all(isinstance(a, str) for a in e["axes"])):
            raise _fail(f"arrays[{i}].axes: expected a list of strings")
        if e["grid"] is not None and not isinstance(e["grid"], str):
            raise _fail(f"arrays[{i}].grid: expected a string or null")
        for k, v in e["origin"].items():
            if not (_is_int(v) if k == "index" else isinstance(v, str)):
                raise _fail(f"arrays[{i}].origin.{k}: wrong type")
        if not (isinstance(e["shape"], list) and all(_is_int(n) for n in e["shape"])):
            raise _fail(f"arrays[{i}].shape: expected a list of integers")
        if not _hex(e["content_sha256"]):
            raise _fail(f"arrays[{i}].content_sha256 is malformed")
    files = doc["files"]
    if not isinstance(files, dict):
        raise _fail("files: expected an object")
    for name, f in files.items():
        _keys(f, ["sha256", "size"], f"files[{name!r}]")
        if not _hex(f["sha256"]):
            raise _fail(f"files[{name!r}].sha256 is malformed")
        if not _is_int(f["size"]) or f["size"] < 0:
            raise _fail(f"files[{name!r}].size is malformed")
    _check_manifest_binding(doc)


def _array_positions(doc: dict[str, Any]) -> list[tuple[str, dict[str, Any]]]:
    """(role, requested record) of every array position of ``requested``, in position order."""
    req = doc["requested"]
    g = req["geometry"]
    recs: list[tuple[str, dict[str, Any]]] = []
    if g["type"] == "voxel":
        recs.append(("material_index", g["material_index"]))
        if g.get("density") is not None:
            recs.append(("density", g["density"]))
    names = [x["name"] for x in doc["provenance"]["data"]["lookups"]]
    for n, r in zip(names, req.get("lookups", []), strict=True):
        recs.append((f"lookup:{n}", r))
    return recs


def _check_manifest_binding(doc: dict[str, Any]) -> None:
    """Bind ``input_manifest`` to the persisted ``requested`` document (no file is opened):
    config digest, exact unique roles for every array position (whatever the record kind),
    reference and content digests per role."""
    req, m = doc["requested"], doc["input_manifest"]
    if sha256_canonical(req) != m["config_sha256"]:
        raise _fail("input_manifest.config_sha256 does not match the requested document")
    _need(
        len(doc["provenance"]["data"]["lookups"]) == len(req.get("lookups", [])),
        "provenance.data.lookups disagrees with requested.lookups",
    )
    recs = _array_positions(doc)
    files = m["files"]
    roles = [f["role"] for f in files]
    _need(len(set(roles)) == len(roles), "input_manifest.files repeats a role")
    implied = sorted(r for r, _ in recs)
    if SPOTS_ROLE in roles:  # a spot file (V3-007 S6): only a beamlet source, bound by its table
        _need(
            req["source"].get("type") == "beamlets",
            "input_manifest has a spots entry but the requested source is not a beamlet set",
        )
        sf = next(f for f in files if f["role"] == SPOTS_ROLE)
        beams = _beamlet_rows(doc)
        table_sha = canonical_table_sha256(canonical_table_of(beams), [b.label for b in beams])
        _need(
            sf["content_sha256"] == table_sha, "spots entry: content digest differs from the table"
        )
        implied = sorted([*implied, SPOTS_ROLE])
    _need(
        sorted(roles) == implied,
        f"input_manifest roles {sorted(roles)} differ from the roles implied by requested",
    )
    by_role = {f["role"]: f for f in files}
    for role, r in recs:
        f = by_role[role]
        _need(
            f["content_sha256"] == r.get("content_sha256"), f"role {role!r}: content digests differ"
        )
        if "ref" in r:
            _need(r["ref"] == role, f"requested reference {r['ref']!r} has the wrong role {role!r}")
            _need(
                f["sha256"] == r["sha256"],
                f"requested reference {role!r} disagrees with the manifest entry",
            )
        else:
            _need(
                not isinstance(f["sha256"], str),
                f"role {role!r}: expected a reference",
            )
    refs = [r["ref"] for _, r in recs if "ref" in r]
    for f in files:
        if isinstance(f["sha256"], str) and f["role"] != SPOTS_ROLE:
            _need(f["role"] in refs, f"manifest file {f['role']!r} is not referenced")


# ---------------------------------------------------------------------------------------------
# schema 1.1: beamlet sets and influence matrices (tier 1 bindings, plan V3-007 PER-4)


def _beamlet_rows(doc: Mapping[str, Any]) -> list[Beamlet]:
    """The beamlets of ``requested.source`` re-validated by the schema-1.1 rules: construction
    (types, finiteness, nonzero direction), label grammar and uniqueness (A-5 item 3), the weight
    domain (WGT-1: ``None`` or a finite float >= 0), ``n_j`` a positive multiple of ``B``,
    ``1 <= J <= 4096`` and ``sum n_j <= 2**32``."""
    rows = doc["requested"]["source"].get("beamlets")
    _need(isinstance(rows, list) and bool(rows), "requested beamlet table is empty")
    _need(len(rows) <= frozen11.MAX_BEAMLETS, f"more than {frozen11.MAX_BEAMLETS} beamlets")
    nb = doc["run"]["n_batches"]
    pat = re.compile(frozen11.LABEL_PATTERN)
    out: list[Beamlet] = []
    seen: set[str] = set()
    for i, r in enumerate(rows):
        try:
            b = Beamlet(
                position_mm=tuple(r["position_mm"]), direction=tuple(r["direction"]),
                kinetic_energy_mev=r["kinetic_energy_mev"], energy_sigma_mev=r["energy_sigma_mev"],
                lateral_sigma_mm=r["lateral_sigma_mm"], n_histories=r["n_histories"],
                weight=r["weight"], label=r["label"],
            )  # fmt: skip
        except (ConfigError, UnsupportedCombinationError, ValueError, TypeError, KeyError) as exc:
            raise _fail(f"requested beamlet {i} is invalid: {exc}") from exc
        w = b.weight
        _need(w is None or (isinstance(w, int | float) and not isinstance(w, bool)
                            and math.isfinite(w) and w >= 0.0),
              f"stored weight of beamlet {i} must be None or finite >= 0 (WGT-1)")  # fmt: skip
        if b.label is not None:
            _need(pat.fullmatch(b.label) is not None,
                  f"label of beamlet {i} violates the label grammar")  # fmt: skip
            _need(b.label not in seen, f"label {b.label!r} of beamlet {i} is not unique")
            seen.add(b.label)
        _need(b.n_histories >= nb and b.n_histories % nb == 0,
              f"n_histories of beamlet {i} is not a positive multiple of n_batches")  # fmt: skip
        out.append(b)
    _need(sum(b.n_histories for b in out) <= frozen11.MAX_HISTORIES_TOTAL,
          "the beamlet histories exceed 2**32")  # fmt: skip
    return out


def _check_beamlet_blocks_shape(doc: dict[str, Any]) -> None:
    b = _keys(doc["beamlets"], list(frozen11.DOC_BEAMLETS_KEYS), "beamlets")
    _need(_is_int(b["n_beamlets"]) and _is_int(b["n_histories_total"]), "beamlets: integer counts")
    _need(isinstance(b["offsets"], list) and all(_is_int(x) for x in b["offsets"]),
          "beamlets.offsets: expected a list of integers")  # fmt: skip
    _need(isinstance(b["rows"], list) and isinstance(b["table_columns"], list),
          "beamlets: rows and table_columns must be lists")  # fmt: skip
    _need(isinstance(b["table_sha256"], str) and _hex(b["table_sha256"]),
          "beamlets.table_sha256 is malformed")  # fmt: skip
    if "influence" not in doc:
        return
    i = _keys(doc["influence"], list(frozen11.DOC_INFLUENCE_KEYS), "influence")
    _need(isinstance(i["grid"], str) and isinstance(i["shape"], list)
          and len(i["shape"]) == 3 and all(_is_int(n) for n in i["shape"]),
          "influence.grid / shape malformed")  # fmt: skip
    for k in ("n_voxels", "n_batches", "nnz"):
        _need(_is_int(i[k]) and i[k] >= 0, f"influence.{k}: expected a non-negative integer")
    _need(_is_num(i["threshold_rel"]) and isinstance(i["persist_batches"], bool),
          "influence.threshold_rel / persist_batches malformed")  # fmt: skip
    _need(i["group_size"] is None or _is_int(i["group_size"]), "influence.group_size malformed")
    bt = i["batches"]
    _need(isinstance(bt, dict) and bt.get("status") in ("persisted", "not-persisted"),
          "influence.batches: status must be persisted or not-persisted")  # fmt: skip
    _need(isinstance(i["discarded"], dict), "influence.discarded: expected an object")


def _check_beamlet_source(doc: dict[str, Any]) -> None:
    """Bind the schema-1.1 ``effective.source``, ``beamlets`` and ``influence`` blocks to the
    requested beamlet table (``requested.source`` is the single source of truth)."""
    eff, rq, run = doc["effective"], doc["requested"], doc["run"]
    rs = rq["source"]
    beams = _beamlet_rows(doc)
    n = [b.n_histories for b in beams]
    total = sum(n)
    _check_beamlet_blocks_shape(doc)
    _need(rq["run"]["n_histories"] in (None, total),
          "requested.run.n_histories differs from the sum of the beamlet histories")  # fmt: skip
    _need(run["n_histories"] == total, "run.n_histories differs from the sum of the beamlet "
          "histories")  # fmt: skip
    rp = rs["projectile"]
    if isinstance(rp, str):
        rz, ra, rmass = frozen.PROJECTILES[rp]
        want: dict[str, Any] = {"projectile": rp, "z": rz, "a": ra, "mass_mev": rmass}
    else:
        keys = ("projectile", "z", "a", "mass_mev")
        want = {k: rp[{"projectile": "name"}.get(k, k)] for k in keys}
    table = canonical_table_of(beams)
    sha = canonical_table_sha256(table, [b.label for b in beams])
    want |= {
        "type": "beamlets", "n_beamlets": len(beams), "n_histories_total": total,
        "envelope": envelope_of(beams).to_dict(), "beamlets_sha256": sha,
    }  # fmt: skip
    for k, v in want.items():
        _bind(canonical_bytes(eff["source"][k]) == canonical_bytes(v), f"effective.source.{k}")
    _need(eff["unit_direction"] is None
          and eff["unit_direction_status"] == frozen11.UNIT_DIRECTION_STATUS,
          "effective.unit_direction must be null with the status "
          f"{frozen11.UNIT_DIRECTION_STATUS!r}")  # fmt: skip
    _need(doc["effective_extra"]["profile_axis"] == _profile_axis(beams[0].unit_direction()),
          "effective_extra.profile_axis disagrees with the direction of beamlet 0")  # fmt: skip
    b = doc["beamlets"]
    offsets = [0]
    for x in n:
        offsets.append(offsets[-1] + x)
    expect = {
        "n_beamlets": len(beams), "n_histories_total": total, "offsets": offsets,
        "table_sha256": sha, "table_columns": list(CANONICAL_TABLE_COLUMNS),
        "unit_direction_status": frozen11.UNIT_DIRECTION_STATUS,
        "profile_axis_source": frozen11.BEAMLET_PROFILE_AXIS_TEXT,
        "balances": frozen11.BEAMLET_BALANCE_TEXT,
    }  # fmt: skip
    for k, v in expect.items():
        _need(b[k] == v, f"beamlets.{k} disagrees with the requested beamlet table"
              f"{' (offsets are not the cumulative n_j)' if k == 'offsets' else ''}")  # fmt: skip
    _need(canonical_bytes(b["rows"]) == canonical_bytes(rs["beamlets"]),
          "beamlets.rows differ from requested.source.beamlets (the beamlet table must equal "
          "the request)")  # fmt: skip
    if "influence" not in doc:
        return
    inf, rinf = doc["influence"], rq["influence"]
    sc = {g["name"]: g for g in eff["scoring"]}
    _need(inf["grid"] == rinf["grid"] and inf["grid"] in sc,
          "influence.grid is not the requested scoring grid")  # fmt: skip
    shp = list(sc[inf["grid"]]["shape"])
    ein = eff["influence"]
    _need(ein is not None, "effective.influence is null although influence was requested")
    expect_i: dict[str, Any] = {
        "shape": shp, "n_voxels": shp[0] * shp[1] * shp[2],
        "representation": frozen11.REPRESENTATION, "units": frozen11.INFLUENCE_UNITS,
        "normalisation": frozen11.INFLUENCE_NORMALISATION,
        "mass_source": frozen11.INFLUENCE_MASS_SOURCE,
        "threshold_rel": rinf["threshold_rel"], "persist_batches": rinf["persist_batches"],
        "group_size": ein["group_size"], "group_size_origin": ein["group_size_origin"],
        "n_batches": run["n_batches"],
    }  # fmt: skip
    for k, v in expect_i.items():
        _need(canonical_bytes(inf[k]) == canonical_bytes(v),
              f"influence.{k} disagrees with the request and effective configuration")  # fmt: skip
    _need(0.0 <= inf["threshold_rel"] < 1.0, "influence.threshold_rel outside [0, 1)")
    persisted = inf["batches"] == _batches_record(True)
    _need(persisted == bool(rinf["persist_batches"])
          and (persisted or inf["batches"] == _batches_record(False)),
          "influence.batches disagrees with persist_batches")  # fmt: skip


def _bl(arrays: Mapping[str, np.ndarray[Any, Any]], by: Mapping[Any, str],
        kind: str, base: str) -> np.ndarray[Any, Any]:  # fmt: skip
    return arrays[by[(kind, None, None, base)]]


def _rel_ok(a: Any, b: Any, rtol: float) -> Any:
    """``|a - b| <= rtol max(|a|, |b|)`` elementwise (exact when both are zero)."""
    a, b = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    return np.abs(a - b) <= rtol * np.maximum(np.abs(a), np.abs(b))


def _check_beamlet_bundle(
    doc: dict[str, Any], arrays: dict[str, np.ndarray[Any, Any]], by: Mapping[Any, str]
) -> None:
    """Array-level tier-1 bindings of a schema-1.1 bundle: the table-derived ``beamlet__*``
    arrays, the per-beamlet balances (closure, sum = composite balance) and, for
    ``kind = "influence"``, the CSC arrays (``_check_influence_arrays``)."""
    beams = _beamlet_rows(doc)
    n_j = np.array([b.n_histories for b in beams], dtype=np.int64)
    n_beams = n_beamlets_ = len(beams)

    def a(base: str) -> np.ndarray[Any, Any]:
        return _bl(arrays, by, "beamlet", base)

    _close(a("direction"), np.array([b.unit_direction() for b in beams]).reshape(-1, 3),
           frozen11.RTOL_DERIVED, "beamlet__direction")  # fmt: skip
    _need(np.array_equal(a("offsets"), np.concatenate([[0], np.cumsum(n_j)])),
          "beamlet__offsets differ from the cumulative histories of the beamlet table")  # fmt: skip
    _need(np.array_equal(a("histories"), n_j), "beamlet__histories differ from the beamlet table")
    w = [b.weight for b in beams]
    defined = np.array([x is not None for x in w], dtype=bool)
    wd, wv = a("weights_defined").astype(bool), a("weights")
    _need(bool(np.all(wv[~wd] == 0.0)),
          "a masked (undefined) stored weight must be exactly zero (beamlet__weights)")  # fmt: skip
    _need(np.array_equal(wd, defined)
          and np.array_equal(wv, np.array([0.0 if x is None else float(x) for x in w])),
          "beamlet__weights / weights_defined differ from the beamlet table")  # fmt: skip
    eb = doc["accounting"]["energy_balance"]
    nuclear = bool(doc["requested"]["physics"]["nuclear"])
    s = {k: np.asarray(a(k), dtype=np.float64)
         for k in frozen11.BEAMLET_SCALARS}  # fmt: skip
    for k, v in s.items():
        _need(v.shape == (n_beams,) and bool(np.all(np.isfinite(v))),
              f"beamlet__{k}: expected {n_beams} finite values")  # fmt: skip
    for k in ("initial_mev", "deposited_mev", "cutoff_mev", "escaped_mev", "truncated_mev",
              "unaccounted_mev"):  # fmt: skip
        _need(bool(np.all(s[k] >= 0.0)), f"beamlet__{k} must be non-negative")
    nuc_other: Any = np.zeros(n_beams)
    nuc: dict[str, np.ndarray[Any, Any]] = {}
    if nuclear:
        nuc = {k: np.asarray(a(k), dtype=np.float64) for k in frozen.NUCLEAR_TALLY_NAMES}
        nuc_other = sum(nuc[k] for k in ("nuclear_escaped_neutron", "nuclear_escaped_gamma",
                                         "nuclear_binding", "nuclear_imbalance"))  # fmt: skip
    if nuclear:
        # every persisted per-beamlet nuclear tally: finite; the unsigned destinations (and the
        # alpha part of the local deposit) >= 0 as the composite balance requires; binding and
        # imbalance are SIGNED, exactly as in the 1.0 energy-balance rules
        for k, v in nuc.items():
            _need(v.shape == (n_beams,) and bool(np.all(np.isfinite(v))),
                  f"beamlet__{k}: expected {n_beams} finite values")  # fmt: skip
        for k in (*frozen.NUCLEAR_UNSIGNED_DESTINATIONS, "nuclear_alpha_local"):
            _need(bool(np.all(nuc[k] >= 0.0)), f"beamlet__{k} must be non-negative")
        a_loc, loc = nuc["nuclear_alpha_local"], nuc["nuclear_local"]
        _need(bool(np.all(a_loc <= loc * (1 + 1e-12) + 1e-300)),
              "beamlet__nuclear_alpha_local must not exceed beamlet__nuclear_local")  # fmt: skip
        # the composite tallies are the plain SUM over the beamlets of the per-beamlet totals
        # (MeV, not per primary), the same rule as the initial/deposited balance terms below
        for k, v in nuc.items():
            _need(
                abs(math.fsum(v) - eb["nuclear_mev"][k])
                <= 1e-9 * max(1.0, abs(eb["nuclear_mev"][k])),
                f"beamlet__{k} does not sum to the composite energy_balance.nuclear_mev.{k}",
            )
    ion_nuc = _run_type(doc) == "ion_nuclear"
    if ion_nuc:
        # schema 1.2: every per-beamlet ion + nuclear balance term is finite and >= 0, sums to the
        # composite energy_balance.ion_nuclear_mev entry (1e-9), the fragment_escaped_z* are
        # sub-terms of escaped (their sum never exceeds it) and the above-domain energy is an
        # additive destination of the closure
        inb = {k: np.asarray(a(k), dtype=np.float64) for k in frozen12.ION_NUCLEAR_BALANCE_KEYS}
        for k, v in inb.items():
            _need(v.shape == (n_beamlets_,) and bool(np.all(np.isfinite(v))),
                  f"beamlet__{k}: expected {n_beamlets_} finite values")  # fmt: skip
            _need(bool(np.all(v >= 0.0)), f"beamlet__{k} must be non-negative")
            ref = eb["ion_nuclear_mev"][k]
            _need(abs(math.fsum(v) - ref) <= 1e-9 * max(1.0, abs(ref)),
                  f"beamlet__{k} does not sum to the composite "
                  f"energy_balance.ion_nuclear_mev.{k}")  # fmt: skip
        esc_z = sum(inb[f"fragment_escaped_z{z}"] for z in range(1, 9))
        _need(bool(np.all(esc_z <= s["escaped_mev"] * (1 + 1e-9) + 1e-9)),
              "sum of beamlet__fragment_escaped_z* exceeds beamlet__escaped_mev")  # fmt: skip
        nuc_other = nuc_other + inb[frozen12.ION_NUCLEAR_ADDITIVE]
    resid = (s["initial_mev"] - s["deposited_mev"] - s["escaped_mev"] - s["truncated_mev"]
             - s["unaccounted_mev"] - nuc_other)  # fmt: skip
    tol = 1e-9 * np.maximum(1.0, np.abs(s["initial_mev"]))
    _need(bool(np.all(np.abs(resid - s["closure_residual_mev"]) <= tol)),
          "beamlet balance: closure_residual_mev disagrees with the energy identity")  # fmt: skip
    out_a, qua_a = a("outside_mev"), a("quantization_mev")
    n_g = len(doc["effective"]["scoring"])
    _need(out_a.shape == (n_beams, n_g) and qua_a.shape == (n_beams, n_g)
          and bool(np.all(np.isfinite(out_a) & np.isfinite(qua_a))),
          "beamlet__outside_mev / quantization_mev: expected finite [J, grids] values")  # fmt: skip
    # energy deposited outside a scoring grid is non-negative (the composite balance enforces it)
    bad = np.argwhere(out_a < 0.0)
    if bad.size:
        jb, gb = (int(x) for x in bad[0])
        raise _fail(
            f"beamlet {jb}: beamlet__outside_mev[grid {gb}] = {out_a[jb, gb]:.6g} is negative"
        )

    def sums_equal(name: str, got: float, ref: float) -> None:
        _need(
            abs(got - ref) <= 1e-9 * max(1.0, abs(ref)),
            f"the per-beamlet {name} do not sum to the composite energy balance",
        )

    sums_equal("initial_mev", math.fsum(s["initial_mev"]), eb["initial_mev"])
    sums_equal("cutoff_mev", math.fsum(s["cutoff_mev"]), eb["cutoff_mev"])
    sums_equal("escaped_mev", math.fsum(s["escaped_mev"]), eb["escaped_mev"])
    sums_equal("truncated_mev", math.fsum(s["truncated_mev"]), eb["truncated_mev"])
    sums_equal("unaccounted_mev", math.fsum(s["unaccounted_mev"]), eb["unaccounted_mev"])
    local = eb["nuclear_mev"]["nuclear_local"] if nuclear else 0.0
    sums_equal("deposited_mev", math.fsum(s["deposited_mev"]),
               eb["step_deposit_mev"] + eb["cutoff_mev"] + local)  # fmt: skip
    for gi in range(n_g):
        sums_equal(f"outside_mev[{gi}]", math.fsum(out_a[:, gi]), eb["outside_mev"][gi])
        if eb["quantization_mev"]:
            sums_equal(f"quantization_mev[{gi}]", math.fsum(qua_a[:, gi]),
                       eb["quantization_mev"][gi])  # fmt: skip
    if "influence" in doc:
        _check_influence_arrays(doc, arrays, by, n_j, s["deposited_mev"], out_a, qua_a)
        if ion_nuc:
            _check_influence_species_slices(doc, arrays, by, n_j, s["deposited_mev"], out_a, qua_a)


def _check_influence_arrays(
    doc: dict[str, Any],
    arrays: dict[str, np.ndarray[Any, Any]],
    by: Mapping[Any, str],
    n_j: np.ndarray[Any, Any],
    deposited: np.ndarray[Any, Any],
    outside: np.ndarray[Any, Any],
    quant: np.ndarray[Any, Any],
    species: str | None = None,
) -> None:
    """CSC arrays of the influence matrix: the composite (plain names) or, with ``species`` set
    (``"s<idx>"``, schema 1.2), one species slice, for which the bindings to the beamlet balances
    (INF-7, composite identity, ``influence.nnz`` / ``discarded`` summary) are checked on the
    composite only."""
    inf, nb = doc["influence"], doc["run"]["n_batches"]
    gname = inf["grid"]
    gnames = [g["name"] for g in doc["effective"]["scoring"]]
    gi = gnames.index(gname)
    n_vox, tau = int(inf["n_voxels"]), float(inf["threshold_rel"])
    n_beams = int(n_j.shape[0])

    def g(base: str) -> np.ndarray[Any, Any]:
        return arrays[by[("influence", None, species, base)]]

    ptr, voxel = g("indptr"), g("voxel")
    nnz = int(voxel.shape[0])
    entry = {k: g(k) for k in frozen11.INFLUENCE_PER_ENTRY}
    _need(all(v.ndim == 1 and v.shape[0] == nnz for v in entry.values()),
          "the per-entry influence arrays have unequal lengths")  # fmt: skip
    _need(ptr.shape == (n_beams + 1,), "influence__indptr must have length J + 1")
    _need(int(ptr[0]) == 0 and int(ptr[-1]) == nnz,
          f"influence__indptr must start at 0 and end at nnz = {nnz}")  # fmt: skip
    _need(bool(np.all(np.diff(ptr) >= 0)), "influence__indptr is not monotone non-decreasing")
    _need(species is not None or inf["nnz"] == nnz, "influence.nnz disagrees with the arrays")
    if nnz:
        _need(int(voxel.min()) >= 0 and int(voxel.max()) < n_vox,
              "influence__voxel holds an index outside the influence grid")  # fmt: skip
        exempt = np.zeros(max(nnz - 1, 0), dtype=bool)
        starts = ptr[1:-1]
        exempt[starts[(starts > 0) & (starts < nnz)] - 1] = True
        _need(bool(np.all((np.diff(voxel) > 0) | exempt)),
              "influence__voxel is not strictly increasing within a column "
              "(unsorted or duplicate indices)")  # fmt: skip
    en, es, dose, dstd = (entry[k] for k in ("energy_mev", "energy_std_mev", "dose_gy",
                                             "dose_std_gy"))  # fmt: skip
    nz = entry["n_nonzero_batches"]
    _need(bool(np.all(np.isfinite(es)) and np.all(es >= 0.0)),
          "influence__energy_std_mev: negative or non-finite standard error")  # fmt: skip
    _need(bool(np.all(np.isfinite(en)) and np.all(en >= 0.0)),
          "influence__energy_mev must be finite and non-negative")  # fmt: skip
    mass = arrays[by[("grid", gname, None, "mass_g")]].reshape(-1)
    mv = mass[voxel]
    pos = mv > 0.0
    with np.errstate(divide="ignore", invalid="ignore"):
        scale = np.where(pos, frozen.MEV_PER_G_TO_GY / np.where(pos, mv, 1.0), np.nan)
    _close(dose, np.where(pos, en * scale, np.nan), frozen11.RTOL_DERIVED, "influence__dose_gy")
    _close(dstd, np.where(pos, es * scale, np.nan), frozen11.RTOL_DERIVED, "influence__dose_std_gy")
    _need(bool(np.all(dstd[pos] >= 0.0)), "influence__dose_std_gy must be non-negative")
    dmask = (en > 0.0) & pos
    _need(np.array_equal(entry["defined"].astype(bool), dmask), "influence__defined")
    _need(bool(np.all((nz >= 0) & (nz <= nb))) and np.array_equal(nz > 0, en > 0.0),
          "influence__n_nonzero_batches disagrees with the energy or leaves [0, B]")  # fmt: skip
    _need(np.array_equal(entry["sparse"].astype(bool), dmask & (nz < 0.5 * nb)),
          "influence__sparse")  # fmt: skip
    if tau == 0.0:
        _need(bool(np.all(en > 0.0)), "explicit zero entries are not allowed at threshold 0")
    if inf["batches"]["status"] == "persisted":
        x = g("batch_energy_mev")
        _need(x.shape == (nb, nnz), "influence__batch_energy_mev must have shape [B, nnz]")
        _need(bool(np.all(np.isfinite(x)) and np.all(x >= 0.0)),
              "influence__batch_energy_mev must be finite and non-negative")  # fmt: skip
        mean = x.mean(axis=0)
        sem = np.sqrt(((x - mean) ** 2).sum(axis=0) / (nb * (nb - 1)))
        _close(mean, en, frozen11.RTOL_BATCH, "influence batch mean (energy_mev)")
        _close(sem, es, frozen11.RTOL_BATCH, "influence batch standard error (energy_std_mev)")
        _need(np.array_equal((x != 0).sum(axis=0), nz),
              "influence__n_nonzero_batches disagrees with the batch values")  # fmt: skip
    # ---- discarded accounting (decision 0046 section 4) and zero columns
    cnt, de, df = g("discarded_count"), g("discarded_energy_mev"), g("discarded_fraction")
    dd = g("discarded_fraction_defined").astype(bool)
    dmax, dvar, ig = g("discarded_max_dose_gy"), g("discarded_var_gy2"), g("in_grid_energy_mev")
    for k, v in (("discarded_energy_mev", de), ("discarded_max_dose_gy", dmax),
                 ("discarded_var_gy2", dvar), ("in_grid_energy_mev", ig)):  # fmt: skip
        _need(bool(np.all(np.isfinite(v)) and np.all(v >= 0.0)),
              f"influence__{k} must be finite and non-negative")  # fmt: skip
    col_n = np.diff(ptr)
    zero = col_n == 0
    _need(bool(np.all(cnt[zero] == 0) and np.all(de[zero] == 0.0)),
          "zero column with a nonzero discarded count")  # fmt: skip
    _need(not bool(np.any(dd[zero])), "zero column with a defined discarded fraction")
    _need(bool(np.all(ig[zero] == 0.0)) and not bool(np.any((ig > 0.0) & zero)),
          "zero column with in-grid energy")  # fmt: skip
    _need(bool(np.all(cnt >= 0)), "discarded accounting: negative discarded_count")
    over = np.flatnonzero(cnt.astype(object) > n_vox - col_n.astype(object))
    _need(over.size == 0,
          f"discarded accounting: beamlet {int(over[0]) if over.size else -1} claims more "
          "discarded entries than the influence grid holds (count > n_voxels - kept)")  # fmt: skip
    _need(np.array_equal(cnt == 0, de == 0.0),
          "discarded accounting: discarded_count and discarded_energy_mev disagree")  # fmt: skip
    _need(bool(np.all(dmax[cnt == 0] == 0.0) and np.all(dvar[cnt == 0] == 0.0)),
          "discarded accounting: a column without discards has max dose or variance")  # fmt: skip
    if tau == 0.0:
        _need(not bool(np.any(cnt)), "discarded accounting: entries discarded at threshold 0")
    _need(np.array_equal(dd, ig > 0.0),
          "discarded accounting: discarded_fraction_defined vs the in-grid energy")  # fmt: skip
    _need(bool(np.all(np.isnan(df[~dd]))),
          "discarded accounting: discarded_fraction must be NaN where undefined")  # fmt: skip
    if dd.any():
        fr = df[dd]
        _need(bool(np.all(np.isfinite(fr) & (fr >= 0.0) & (fr <= 1.0))),
              "discarded accounting: discarded_fraction must lie in [0, 1]")  # fmt: skip
        _need(bool(np.all(_rel_ok(fr, de[dd] / ig[dd], frozen11.RTOL_DERIVED))),
              "discarded accounting: discarded_fraction differs from discarded energy / "
              "in-grid energy")  # fmt: skip
    if tau > 0.0:
        for j in np.flatnonzero(cnt > 0):
            sl = slice(int(ptr[j]), int(ptr[j + 1]))
            d_j = dose[sl][np.isfinite(dose[sl])]
            top = float(d_j.max()) if d_j.size else 0.0
            _need(float(dmax[j]) <= tau * top * (1.0 + 1e-9),
                  f"discarded accounting: a discarded dose of beamlet {int(j)} exceeds the "
                  "threshold")  # fmt: skip
    if species is not None:
        # a slice obeys INF-7 energy bookkeeping per column: in-grid == kept + discarded
        kept_s = np.array([math.fsum(en[int(ptr[j]) : int(ptr[j + 1])]) for j in range(n_beams)])
        _need(bool(np.all(_rel_ok(ig, kept_s + de, frozen11.RTOL_INF7))),
              "INF-7: in_grid_energy_mev differs from the column energy plus the discarded "
              "energy (species slice)")  # fmt: skip
        return  # the slice is bound to the composite by _check_species_slices
    _need(canonical_bytes(inf["discarded"]) == canonical_bytes(_discarded_summary(cnt, df, dd)),
          "influence.discarded summary disagrees with the arrays")  # fmt: skip
    # ---- INF-7: kept + discarded energy is what the beamlet deposited in the grid
    kept = np.array([math.fsum(en[int(ptr[j]) : int(ptr[j + 1])]) for j in range(n_beams)])
    total = kept + de
    _need(bool(np.all(_rel_ok(ig, total, frozen11.RTOL_INF7))),
          "INF-7: in_grid_energy_mev differs from the column energy plus the discarded energy "
          "(columns do not belong to their beamlets)")  # fmt: skip
    in_grid = _bl(arrays, by, "beamlet", "in_grid_mev")
    _need(bool(np.all(_rel_ok(in_grid, ig * n_j, frozen11.RTOL_INF7))),
          "INF-7: beamlet__in_grid_mev differs from the column energy times n_j")  # fmt: skip
    inf7 = in_grid + outside[:, gi] + quant[:, gi]
    try:
        rtol = frozen11.rtol_inf7(
            doc["run"].get("precision"), doc["effective"].get("scoring_pieces")
        )
    except ValueError as exc:
        raise _fail(f"INF-7: {exc}") from exc
    _need(bool(np.all(np.abs(inf7 - deposited) <= rtol * np.maximum(
        1.0, np.abs(deposited)))),
          "INF-7: in-grid energy + outside + quantization differs from the deposited energy "
          "of a beamlet")  # fmt: skip
    _check_composite_identity(doc, arrays, by, n_j, total)


def _check_influence_species_slices(
    doc: dict[str, Any],
    arrays: dict[str, np.ndarray[Any, Any]],
    by: Mapping[Any, str],
    n_j: np.ndarray[Any, Any],
    deposited: np.ndarray[Any, Any],
    outside: np.ndarray[Any, Any],
    quant: np.ndarray[Any, Any],
) -> None:
    """Schema 1.2 ion + nuclear influence: every species slice obeys the per-array rules of the
    composite (finite >= 0 energies, dose derived with the exact NaN pattern, CSC structure,
    batch statistics, discarded accounting), and the slices sum to the composite (rule D of
    decision 0047 section 13): the energies and, if persisted, the batch values to 1e-12 of the
    maximum, entry by entry (a slice entry without a composite entry, or a composite entry that no
    slice explains, is refused)."""
    n_vox, persisted = (
        int(doc["influence"]["n_voxels"]),
        "batch_energy_mev" in {k[3] for k in by if k[0] == "influence" and k[2] is None},
    )
    n_beams = int(n_j.shape[0])
    comp_ptr = arrays[by[("influence", None, None, "indptr")]]
    comp_vox = arrays[by[("influence", None, None, "voxel")]]
    comp_key = np.repeat(np.arange(n_beams, dtype=np.int64), np.diff(comp_ptr)) * n_vox + comp_vox
    names = [slice_name(int(r["index"])) for r in frozen12.SPECIES_AXIS]  # type: ignore[call-overload]
    tau = float(doc["influence"]["threshold_rel"])
    keys_l: list[np.ndarray[Any, Any]] = []
    dose_l: list[np.ndarray[Any, Any]] = []
    sum_e = np.zeros(comp_key.shape[0])
    sum_ig = np.zeros(n_beams)
    sum_b = np.zeros((doc["run"]["n_batches"], comp_key.shape[0])) if persisted else None
    for sp in names:
        try:
            _check_influence_arrays(doc, arrays, by, n_j, deposited, outside, quant, sp)
        except ResultFormatError as exc:
            raise _fail(f"species slice {sp}: {exc}") from exc
        ptr, vox = (
            arrays[by[("influence", None, sp, "indptr")]],
            arrays[by[("influence", None, sp, "voxel")]],
        )
        key = np.repeat(np.arange(n_beams, dtype=np.int64), np.diff(ptr)) * n_vox + vox
        sum_ig += arrays[by[("influence", None, sp, "in_grid_energy_mev")]]
        if tau > 0.0:  # documented bound below: collect the truncated slice doses
            keys_l.append(key)
            dose_l.append(arrays[by[("influence", None, sp, "dose_gy")]])
            continue
        pos = np.searchsorted(comp_key, key)
        ok = pos < comp_key.shape[0]
        ok[ok] = comp_key[pos[ok]] == key[ok]
        _need(bool(np.all(ok)),
              f"species slice {sp}: an entry has no composite entry "
              "(slice/composite mismatch)")  # fmt: skip
        np.add.at(sum_e, pos, arrays[by[("influence", None, sp, "energy_mev")]])
        if sum_b is not None:
            np.add.at(sum_b.T, pos, arrays[by[("influence", None, sp, "batch_energy_mev")]].T)
    # The pre-threshold in-grid energy per column is independent of tau (the energy a beamlet
    # deposited on the influence grid before any truncation), so it is additive over the species
    # for every tau; kept and discarded energies separately are additive only at tau = 0 (each
    # slice truncates against its own column maximum), where discarded is zero and kept == in-grid.
    ig_c = arrays[by[("influence", None, None, "in_grid_energy_mev")]]
    tol_ig = frozen12.RTOL_DERIVED * max(float(np.max(ig_c)) if ig_c.size else 0.0, 1e-300)
    _need(bool(np.all(np.abs(sum_ig - ig_c) <= tol_ig)),
          "the species slices' in_grid_energy_mev do not sum to the composite in-grid energy "
          "(1e-12)")  # fmt: skip
    if tau > 0.0:
        # tau > 0: |composite - sum of truncated slices| <= n_sp tau max_v composite[:, j] per dose
        # entry (each slice drops entries below tau times its own column maximum <= the
        # composite maximum); entries with an undefined (NaN) dose are not thresholded
        cd = arrays[by[("influence", None, None, "dose_gy")]]
        allk = np.concatenate([comp_key, *keys_l])
        uk, inv = np.unique(allk, return_inverse=True)
        sd, cdv = np.zeros(uk.shape[0]), np.zeros(uk.shape[0])
        np.add.at(sd, inv[comp_key.shape[0] :], np.nan_to_num(np.concatenate(dose_l)))
        cdv[inv[: comp_key.shape[0]]] = np.nan_to_num(cd)
        colmax = np.zeros(n_beams)
        for j in range(n_beams):
            c = cd[int(comp_ptr[j]) : int(comp_ptr[j + 1])]
            c = c[np.isfinite(c)]
            colmax[j] = float(c.max()) if c.size else 0.0
        bound = len(names) * tau * colmax[uk // n_vox] * (1.0 + 1e-9)
        _need(bool(np.all(np.abs(cdv - sd) <= bound + 1e-300)),
              "the species slices differ from the composite by more than n_sp tau of the column "
              "maximum (slice/composite mismatch)")  # fmt: skip
        return
    en = arrays[by[("influence", None, None, "energy_mev")]]
    tol = frozen12.RTOL_DERIVED * max(float(np.max(en)) if en.size else 0.0, 1e-300)
    _need(bool(np.all(np.abs(sum_e - en) <= tol)),
          "the species slices do not sum to the composite influence energy (1e-12)")  # fmt: skip
    if sum_b is not None:
        bt = arrays[by[("influence", None, None, "batch_energy_mev")]]
        _need(bool(np.all(np.abs(sum_b - bt) <= tol)),
              "the species slices do not sum to the composite batch energies (1e-12)")  # fmt: skip


def _check_composite_identity(
    doc: dict[str, Any],
    arrays: Mapping[str, np.ndarray[Any, Any]],
    by: Mapping[Any, str],
    n_j: np.ndarray[Any, Any],
    kept_plus_discarded: np.ndarray[Any, Any],
) -> None:
    """Thresholded composite identity (plan A-4 item 3): ``sum_j (n_j/N) (kept_j + discarded_j)``
    equals the composite in-grid energy per primary of the influence grid (rel 1e-9)."""
    n_tot = float(n_j.sum())
    lhs = math.fsum((n_j.astype(np.float64) / n_tot * kept_plus_discarded).tolist())
    rhs = float(np.sum(arrays[by[("grid", doc["influence"]["grid"], None, "energy_mev")]]))
    _need(abs(lhs - rhs) <= frozen11.RTOL_COMPOSITE * max(abs(lhs), abs(rhs)),
          "composite identity: sum_j (n_j/N)(kept_j + discarded_j) differs from the composite "
          f"in-grid energy ({lhs!r} vs {rhs!r})")  # fmt: skip


# ---------------------------------------------------------------------------------------------
# load: files and ZIP


_PLOT_RE = re.compile(r"^plots/[a-z0-9_-]{1,64}\.svg$")
_FIXED_FILES = ("arrays.npz", "report.md")


def _file_name_ok(name: Any) -> bool:
    return isinstance(name, str) and (name in _FIXED_FILES or bool(_PLOT_RE.fullmatch(name)))


def _zip_preflight(fh: Any, size: int, max_entries: int, max_total: int, max_cd: int) -> None:
    """End-of-central-directory preflight on the private snapshot of the archive (exactly the
    bytes whose size and hash were checked), before any ZipFile object exists."""
    if size > max_total:
        raise _fail(f"arrays.npz ({size} bytes) exceeds max_total_bytes")
    tail_len = min(size, _EOCD_WINDOW)
    fh.seek(size - tail_len)
    tail = fh.read(tail_len)
    i = tail.rfind(b"PK\x05\x06")
    if i < 0 or len(tail) - i < 22:
        raise _fail("arrays.npz has no end-of-central-directory record")
    _sig, _d, _cd, n_this, n_total, cd_size, cd_off, _cl = struct.unpack(
        "<4s4H2LH", tail[i : i + 22]
    )
    if 0xFFFF in (n_this, n_total) or 0xFFFFFFFF in (cd_size, cd_off):
        eocd_pos = size - tail_len + i
        if eocd_pos < 20:
            raise _fail("arrays.npz: truncated ZIP64 locator")
        fh.seek(eocd_pos - 20)
        loc = fh.read(20)
        if loc[:4] != b"PK\x06\x07":
            raise _fail("arrays.npz: ZIP64 values without a ZIP64 locator")
        z64_off = struct.unpack("<4sLQL", loc)[2]
        if z64_off + 56 > size:
            raise _fail("arrays.npz: ZIP64 record offset outside the file")
        fh.seek(z64_off)
        rec = fh.read(56)
        if len(rec) < 56 or rec[:4] != b"PK\x06\x06":
            raise _fail("arrays.npz: malformed ZIP64 end record")
        n_total, cd_size, cd_off = struct.unpack("<QQQ", rec[32:56])
    if n_total > max_entries:
        raise _fail(
            f"arrays.npz declares {n_total} entries, more than the {max_entries} catalogued"
        )
    if cd_size > max_cd:
        raise _fail(f"arrays.npz central directory ({cd_size} bytes) exceeds the budget")
    if cd_off > size or cd_off + cd_size > size:
        raise _fail("arrays.npz central directory lies outside the file")


def _entry_nbytes(e: dict[str, Any], max_array: int) -> tuple[np.dtype[Any], tuple[int, ...], int]:
    if e["dtype"] not in _ALLOWED_DTYPES:
        raise _fail(f"array {e['name']!r}: dtype {e['dtype']!r} is not allowed")
    dt = np.dtype(e["dtype"])
    shape = tuple(e["shape"])
    origin = e.get("origin")
    spectrum_batch = (
        isinstance(origin, dict)
        and origin.get("kind") == "quantity"
        and origin.get("array") in QUANTITY_BATCH_ARRAYS
    )
    if len(shape) > (MAX_NDIM_SPECTRUM_BATCH if spectrum_batch else MAX_NDIM) or any(
        n < 0 for n in shape
    ):
        raise _fail(f"array {e['name']!r}: invalid shape {shape}")
    n = 1
    for d in shape:
        n *= d
    nbytes = n * dt.itemsize
    if nbytes > max_array:
        raise _fail(f"array {e['name']!r}: {nbytes} bytes exceed max_array_bytes")
    return dt, shape, nbytes


def _read_member(
    zf: zipfile.ZipFile, info: zipfile.ZipInfo, e: dict[str, Any], dt: Any, shape: Any, nbytes: int
) -> np.ndarray[Any, Any]:
    name = e["name"]
    if info.file_size > nbytes + MAX_NPY_HEADER_BYTES:
        raise _fail(f"member {name!r} declares {info.file_size} bytes, over its catalogue budget")
    try:
        with zf.open(info) as fh:
            ver = np.lib.format.read_magic(fh)
            if ver == (1, 0):
                hshape, fortran, hdt = np.lib.format.read_array_header_1_0(fh, MAX_NPY_HEADER_BYTES)
            elif ver == (2, 0):
                hshape, fortran, hdt = np.lib.format.read_array_header_2_0(fh, MAX_NPY_HEADER_BYTES)
            else:
                raise _fail(f"member {name!r}: unsupported NPY version {ver}")
            if fortran or tuple(hshape) != shape or hdt.str != dt.str:
                raise _fail(f"member {name!r}: NPY header disagrees with the catalogue")
            arr = np.empty(shape, dtype=dt)
            view = memoryview(arr.reshape(-1).view(np.uint8)) if nbytes else memoryview(b"")
            got = 0
            while got < nbytes:
                chunk = fh.read(min(nbytes - got, 1 << 22))
                if not chunk:
                    raise _fail(f"member {name!r} is shorter than its catalogue size")
                view[got : got + len(chunk)] = chunk
                got += len(chunk)
            if fh.read(1):
                raise _fail(f"member {name!r} inflates beyond its declared size")
    except (zipfile.BadZipFile, zlib.error, ValueError, EOFError, OSError) as exc:
        raise _fail(f"member {name!r} is corrupt: {exc}") from exc
    return arr


# ---------------------------------------------------------------------------------------------
# load: cross-field invariants


_UNIT_OVERRIDE = {"dose": "Gy", "fluence": "mm^-2", "fluence_spectrum": "mm^-2"}
_PER_VOLUME = ("fluence", "fluence_spectrum")
_EXCLUDED_DEFINITION = "energy of cutoff and zero-length deposits, excluded from LET and lookups"
_PIECE_DEFINITIONS = {
    "scoring_pieces": "scoring pieces of class step per primary",
    "scoring_pieces_local": "scoring pieces of class local (point deposits) per primary",
}


_F8, _B1, _I4 = {"<f8"}, {"|b1"}, {"<i4", "<i8"}
_GRID_DTYPES = {
    "defined_mask": _B1, "sparse_mask": _B1, "n_nonzero_batches": _I4,
}  # fmt: skip
_QUANTITY_DTYPES = {"mean": _F8, "std": _F8, "rounding_bound": _F8, "defined_mask": _B1}


@dataclass(frozen=True)
class _Expect:
    name: str
    dtypes: set[str]
    shape: list[int] | None
    axes: list[str] | None
    units: str
    quantity: str | None = None
    index: int | None = None
    definition: str | None = None


_QPlan = tuple[str, str, str, list[int], str]  # name, quantity, units, shape, definition


def _quantity_plan(
    plan_q: Mapping[str, Mapping[str, Any]], req: Mapping[str, Any], gi: int, shape: list[int]
) -> list[_QPlan]:
    """Ordered quantities of grid ``gi`` the run must have: the requested tallies (units and
    definitions from the plan derived from ``requested``, never from ``effective.tallies``), the
    excluded-energy channel and the two piece counts that every grid with tallies has."""
    grid = req["scoring"][gi]["name"]
    out: list[_QPlan] = []
    for t in req.get("tallies", []):
        if t["grid"] != grid:
            continue
        q = t["quantity"]
        shp = list(shape)
        if q == "fluence_spectrum":
            shp.append(len(t["energy_edges_mev_per_u"]) + 1)
        pq = plan_q[t["name"]]
        defn = pq["definition"] + (" per volume" if q in _PER_VOLUME else "")
        out.append((t["name"], q, _UNIT_OVERRIDE.get(q, pq["units"]), shp, defn))
    if not out:
        return out
    out.append(("edep_excluded_from_let", "edep", "MeV", list(shape), _EXCLUDED_DEFINITION))
    for n, d in _PIECE_DEFINITIONS.items():
        out.append((n, "count", "1", list(shape), d))
    return out


def _expected_catalogue(doc: dict[str, Any], gs: dict[str, str]) -> dict[tuple[Any, ...], _Expect]:
    """Every array the bundle must hold, derived from ``requested``/``effective`` only."""
    req, eff = doc["requested"], doc["effective"]
    nb = doc["run"]["n_batches"]
    persisted = doc["statistics"]["batch_arrays"]["status"] == "persisted"
    d_channels, d_quantities = _derive_channel_plan(doc)[:2]
    plan_q = {q["name"]: q for q in d_quantities}
    qbatch = doc["statistics"]["quantity_batch_arrays"]["status"] == "persisted"
    exp: dict[tuple[Any, ...], _Expect] = {}
    for gi, g in enumerate(eff["scoring"]):
        n, shape = g["name"], list(g["shape"])
        for base, (units, _d) in GRID_ARRAYS.items():
            if base == "batch_energy_mev" and not persisted:
                continue
            batch = base == "batch_energy_mev"
            exp[("grid", n, None, base)] = _Expect(
                f"grid__{gs[n]}__{base}",
                _GRID_DTYPES.get(base, _F8),
                ([nb] if batch else []) + shape,
                (["batch"] if batch else []) + list(_SPATIAL),
                units,
            )
        if _run_type(doc) == "ion_nuclear":
            for base, (units, _d) in SPECIES_GRID_ARRAYS.items():
                exp[("grid", n, None, base)] = _Expect(
                    f"grid__{gs[n]}__{base}",
                    _F8,
                    [*shape, frozen12.N_SPECIES],
                    [*_SPATIAL, "species"],
                    units,
                )
        plan = _quantity_plan(plan_q, req, gi, shape)
        used: set[str] = set()
        for qi, (qn, q, qunits, shp, qdef) in enumerate(plan):
            qs = safe_name(qn, used)
            axes = list(_SPATIAL) + (["energy_bin"] if len(shp) == 4 else [])
            for base in QUANTITY_ARRAYS:
                qu: str = {"defined_mask": "bool", "n_nonzero": "count"}.get(base, qunits)
                dt = _I4 if base == "n_nonzero" else _QUANTITY_DTYPES[base]
                exp[("quantity", n, qn, base)] = _Expect(
                    f"grid__{gs[n]}__q__{qs}__{base}", dt, shp, axes, qu, q, qi, f"{qdef} [{base}]"
                )
            if qbatch:
                ratio = plan_q.get(qn, {}).get("kind") == "ratio"
                for base in ("batch_num", "batch_den") if ratio else ("batch_num",):
                    exp[("quantity", n, qn, base)] = _Expect(
                        f"grid__{gs[n]}__q__{qs}__{base}", _F8, [nb, *shp], ["batch", *axes],
                        "channel-unit", q, qi, f"{qdef} [{base}]",
                    )  # fmt: skip
                nci = plan_q.get(qn, {}).get("numerator")
                n_sub = 0 if nci is None else len(d_channels[nci].get("recombined_from", ()))
                for jj in range(n_sub):
                    exp[("quantity", n, qn, f"batch_sub_{jj:02d}")] = _Expect(
                        f"grid__{gs[n]}__q__{qs}__batch_sub_{jj:02d}", {"<i8"}, [nb, *shp],
                        ["batch", *axes], "count", q, qi, f"{qdef} [batch_sub_{jj:02d}]",
                    )  # fmt: skip
    geom = eff["geometry"]
    gshape = list(geom["shape"])
    exp[("geometry", None, None, "material_index")] = _Expect(
        "geometry__material_index", _I4, gshape, list(_SPATIAL), "1"
    )
    if req["geometry"].get("density") is not None:
        exp[("geometry", None, None, "density_g_cm3")] = _Expect(
            "geometry__density_g_cm3", _F8, gshape, list(_SPATIAL), "g/cm3"
        )
    d = req.get("diagnostics", {})
    want: set[str] = set()
    if d.get("track_end_positions"):
        want |= {k for k in DIAGNOSTIC_ARRAYS if k.startswith(("end_", "control_"))}
    if d.get("escape_records"):
        want |= {k for k in DIAGNOSTIC_ARRAYS if k.startswith("escape_")}
    if d.get("trace_histories", 0) > 0:
        want |= {k for k in DIAGNOSTIC_ARRAYS if k.startswith("trace_")}
        want |= {f"trace_{c}" for c in _trace_columns()}
    for k in want:
        exp[("diagnostic", None, None, k)] = _Expect(
            f"diag__{k}", set(_ALLOWED_DTYPES), None, None, DIAGNOSTIC_ARRAYS.get(k, ("1", ""))[0]
        )
    if _is_beamlet_doc(doc):
        _expected_beamlet_arrays(doc, exp)
    return exp


def _expected_beamlet_arrays(doc: dict[str, Any], exp: dict[tuple[Any, ...], _Expect]) -> None:
    """``beamlet__*`` (always) and ``influence__*`` (``kind = "influence"``) of a schema-1.1
    bundle. The per-entry arrays have the free length nnz: their shapes are bound by
    ``_check_influence_arrays`` (PER-4: equal lengths, ``indptr[J] = nnz``)."""
    rq = doc["requested"]
    n_j, n_g = len(rq["source"]["beamlets"]), len(doc["effective"]["scoring"])
    has_inf = "influence" in doc
    dims = {"beamlet": n_j, "beamlet_ptr": n_j + 1, "component": 3, "grid": n_g}

    def shape(axes: tuple[str, ...]) -> list[int] | None:
        return [dims[a] for a in axes] if all(a in dims for a in axes) else None

    for base, (dt, units, axes, defn) in frozen11.BEAMLET_ARRAYS.items():
        if base in frozen11.BEAMLET_INFLUENCE_ONLY and not has_inf:
            continue
        exp[("beamlet", None, None, base)] = _Expect(
            f"beamlet__{base}", {dt}, shape(axes), list(axes), units, definition=defn
        )
    if rq["physics"]["nuclear"]:
        for n in frozen.NUCLEAR_TALLY_NAMES:
            dt, units, axes, defn = frozen11.nuclear_entry(n)
            exp[("beamlet", None, None, n)] = _Expect(
                f"beamlet__{n}", {dt}, shape(axes), list(axes), units, definition=defn
            )
    ion_nuc = _run_type(doc) == "ion_nuclear"
    if ion_nuc:  # schema 1.2: the per-beamlet ion + nuclear balance terms
        for n in frozen12.ION_NUCLEAR_BALANCE_KEYS:
            dt, units, axes, defn = frozen12.beamlet_entry(n)
            exp[("beamlet", None, None, n)] = _Expect(
                f"beamlet__{n}", {dt}, shape(axes), list(axes), units, definition=defn
            )
    if not has_inf:
        return
    persisted = doc["influence"]["batches"]["status"] == "persisted"
    names: list[str | None] = [None]
    if ion_nuc:  # the composite (plain names) plus the 16 species slices s00..s15
        names += [slice_name(r["index"]) for r in frozen12.SPECIES_AXIS]  # type: ignore[arg-type]
    for sp in names:
        for base, (dt, units, axes, defn) in frozen11.INFLUENCE_ARRAYS.items():
            if base == "batch_energy_mev" and not persisted:
                continue
            exp[("influence", None, sp, base)] = _Expect(
                f"influence__{base}" if sp is None else f"influence__{sp}__{base}",
                {dt}, shape(axes), list(axes), units, definition=defn,
            )  # fmt: skip


def _grid_meta(g: Mapping[str, Any]) -> tuple[Any, ...]:
    return (g.get("name"), g.get("origin_mm"), g.get("spacing_mm"), g.get("shape"))


def _check_catalogue(doc: dict[str, Any]) -> dict[tuple[Any, Any, Any, Any], str]:
    """Compare the catalogue to the exact expectation derived from ``requested``/``effective``
    (names, dtype, shape, axes, units, quantity metadata) and require unique origins."""
    sc, rsc = doc["effective"]["scoring"], doc["requested"]["scoring"]
    if not (isinstance(sc, list) and all(isinstance(g, dict) for g in sc)):
        raise _fail("effective.scoring: expected a list of objects")
    for g in sc:
        if not (isinstance(g.get("name"), str) and isinstance(g.get("shape"), list)):
            raise _fail("effective.scoring: malformed grid entry")
        if len(g["shape"]) != 3 or not all(_is_int(n) for n in g["shape"]):
            raise _fail("effective.scoring: malformed grid shape")
    gnames = [g["name"] for g in sc]
    if len(set(gnames)) != len(gnames):
        raise _fail("effective.scoring: duplicate grid names")
    if [_grid_meta(g) for g in rsc] != [_grid_meta(g) for g in sc]:
        raise _fail("effective.scoring disagrees with requested.scoring")
    geo = doc["effective"]["geometry"]
    if not (
        isinstance(geo, dict) and isinstance(geo.get("shape"), list) and len(geo["shape"]) == 3
        and all(_is_int(n) for n in geo["shape"])
    ):  # fmt: skip
        raise _fail("effective.geometry.shape: expected three integers")
    rg = doc["requested"]["geometry"]
    if rg["type"] == "voxel" and list(rg["shape"]) != list(geo["shape"]):
        raise _fail("effective.geometry.shape disagrees with requested.geometry.shape")
    entries = doc["arrays"]
    if [e["name"] for e in entries] != sorted(e["name"] for e in entries):
        raise _fail("arrays: catalogue must be in sorted member-name order")
    by: dict[tuple[Any, Any, Any, Any], str] = {}
    qidx: dict[str, dict[str, int]] = {}
    for e in entries:
        o = e["origin"]
        key = (o.get("kind"), o.get("grid"), o.get("name"), o.get("array"))
        if key in by:  # reachable: the allowlist pattern does not bind the grid part of a name
            raise _fail(f"arrays: duplicate semantic origin {key!r}")
        by[key] = e["name"]
        if len(e["axes"]) != len(e["shape"]) and o.get("kind") != "diagnostic":
            raise _fail(f"array {e['name']!r}: axes and shape lengths differ")
        if e["grid"] != o.get("grid"):
            raise _fail(f"array {e['name']!r}: grid field and origin disagree")
        if o.get("kind") == "quantity":
            if not _is_int(o.get("index")) or not isinstance(o.get("name"), str):
                raise _fail(f"array {e['name']!r}: malformed quantity origin")
            if qidx.setdefault(o.get("grid"), {}).setdefault(o["name"], o["index"]) != o["index"]:
                raise _fail(f"quantity {o['name']!r}: inconsistent index")
    used: set[str] = set()
    gs = {n: safe_name(n, used) for n in gnames}
    exp = _expected_catalogue(doc, gs)
    if set(exp) != set(by):
        missing = sorted(set(exp) - set(by), key=str)
        extra = sorted(set(by) - set(exp), key=str)
        raise _fail(f"array inventory differs from the request: missing {missing}, extra {extra}")
    for e in entries:
        o = e["origin"]
        x = exp[(o["kind"], o.get("grid"), o.get("name"), o["array"])]
        bad = (
            e["name"] != x.name
            or e["dtype"] not in x.dtypes
            or (x.shape is not None and list(e["shape"]) != x.shape)
            or (x.axes is not None and list(e["axes"]) != x.axes)
            or (x.units is not None and e["units"] != x.units)
            or (x.quantity is not None and o.get("quantity") != x.quantity)
            or (x.index is not None and o.get("index") != x.index)
            or (x.definition is not None and e["definition"] != x.definition)
        )
        if bad:
            raise _fail(f"array {e['name']!r} does not match its semantic origin and the request")
    for g, names in qidx.items():
        if sorted(names.values()) != list(range(len(names))):
            raise _fail(f"grid {g!r}: quantity indices are not 0..n-1")
    ga = doc["effective_extra"]["geometry_arrays"]
    for base in GEOMETRY_ARRAYS:
        if ga.get(base) != by.get(("geometry", None, None, base)):
            raise _fail(f"effective_extra.geometry_arrays.{base} disagrees with the catalogue")
    return by


_RTOL_DERIVED = 1e-12  # arrays that are the engine's own elementwise transform of another
_RTOL_BATCH = 1e-9  # mean and batch standard error of the persisted batch arrays
_RATIO_QUANTITIES = ("let_t", "let_d", "let_d_eps", "lookup_dose_avg")


def _close(a: np.ndarray[Any, Any], b: np.ndarray[Any, Any], rtol: float, what: str) -> None:
    """Equal NaN pattern and equal values to ``rtol`` (relative to the largest finite value)."""
    nan_a, nan_b = np.isnan(a), np.isnan(b)
    ok = a.shape == b.shape and bool(np.array_equal(nan_a, nan_b))
    if ok:
        x, y = a[~nan_a], b[~nan_b]
        scale = float(np.max(np.abs(y))) if y.size else 0.0
        ok = bool(np.all(np.abs(x - y) <= rtol * np.maximum(np.abs(y), 1e-3 * scale)))
    _need(ok, f"{what} disagrees with the arrays it is derived from")


def _mass_from_geometry(
    doc: dict[str, Any], arrays: dict[str, np.ndarray[Any, Any]], by: Mapping[Any, str], gi: int
) -> np.ndarray[Any, Any]:
    """``mass_g`` of scoring grid ``gi``: the overlap integral of the persisted density (the
    density array, else the material density of ``effective_extra.materials`` by material index)
    over the grid voxels (the formula of ``ionmc.scoring.voxel_mass_g``)."""
    geo, sg = doc["effective"]["geometry"], doc["effective"]["scoring"][gi]
    dens = by.get(("geometry", None, None, "density_g_cm3"))
    if dens is not None:
        rho = arrays[dens]
    else:
        nominal = np.array([m["density_g_cm3"] for m in doc["effective_extra"]["materials"]])
        idx = arrays[by[("geometry", None, None, "material_index")]]
        _need(bool(np.all((idx >= 0) & (idx < len(nominal)))), "geometry material_index range")
        rho = nominal[idx]

    def edges(o: Any, d: Any, n: Any, axis: int, exit_mm: Any = None) -> np.ndarray[Any, Any]:
        e = o[axis] + d[axis] * np.arange(n[axis] + 1, dtype=np.float64)
        out: np.ndarray[Any, Any] = e if exit_mm is None or axis != 2 else np.minimum(e, exit_mm)
        return out

    return banded_voxel_mass(
        [edges(sg["origin_mm"], sg["spacing_mm"], sg["shape"], a) for a in range(3)],
        [edges(geo["origin_mm"], geo["spacing_mm"], geo["shape"], a, geo["z_exit_mm"])
         for a in range(3)],
        rho,
    )  # fmt: skip


_OVERLAP_CHUNK_BYTES = 64 * 1024 * 1024  # workspace bound of one banded contraction step


def banded_overlap(
    edges_a: np.ndarray[Any, Any], edges_b: np.ndarray[Any, Any]
) -> tuple[np.ndarray[Any, Any], np.ndarray[Any, Any], np.ndarray[Any, Any]]:
    """The nonzero entries ``(i, j, length)`` of ``scoring.overlap_matrix(edges_a, edges_b)``
    without the dense ``(n, m)`` matrix: both edge arrays are nondecreasing, so interval ``i``
    of ``a`` can overlap only the band of ``b`` intervals between the one holding its lower edge
    and the one holding its upper edge; at most ``n + m`` entries, O(n + m) memory. The lengths
    are the same expression as the dense matrix (``clip(min(hi) - max(lo), 0)``)."""
    a = np.asarray(edges_a, dtype=np.float64)
    b = np.asarray(edges_b, dtype=np.float64)
    n, m = a.size - 1, b.size - 1
    if n <= 0 or m <= 0:
        z = np.zeros(0, dtype=np.int64)
        return z, z, np.zeros(0, dtype=np.float64)
    j_lo = np.clip(np.searchsorted(b, a[:-1], side="right") - 1, 0, m - 1)
    j_hi = np.clip(np.searchsorted(b, a[1:], side="left"), j_lo + 1, m)
    counts = j_hi - j_lo
    i = np.repeat(np.arange(n, dtype=np.int64), counts)
    j = (np.arange(int(counts.sum()), dtype=np.int64)
         - np.repeat(np.cumsum(counts) - counts, counts) + np.repeat(j_lo, counts))  # fmt: skip
    length = np.clip(np.minimum(a[i + 1], b[j + 1]) - np.maximum(a[i], b[j]), 0.0, None)
    keep = length > 0
    return i[keep], j[keep], length[keep]


def _contract_axis(
    arr: np.ndarray[Any, Any], axis: int, n_out: int, band: tuple[Any, Any, Any]
) -> np.ndarray[Any, Any]:
    """``out[..., i, ...] = sum_j length[i, j] arr[..., j, ...]`` along ``axis`` with the banded
    entries, in slabs of bounded workspace."""
    i, j, w = band
    src = np.moveaxis(arr, axis, 0)
    out = np.zeros((n_out, *src.shape[1:]), dtype=np.float64)
    slab = int(np.prod(src.shape[1:], dtype=np.int64)) * 8
    step = max(1, _OVERLAP_CHUNK_BYTES // max(slab, 1))
    for s0 in range(0, i.size, step):
        sl = slice(s0, s0 + step)
        gathered = src[j[sl]] * w[sl].reshape((-1, *([1] * (src.ndim - 1))))
        np.add.at(out, i[sl], gathered)
    return np.moveaxis(out, 0, axis)


def banded_voxel_mass(
    grid_edges: Sequence[np.ndarray[Any, Any]],
    geometry_edges: Sequence[np.ndarray[Any, Any]],
    rho: np.ndarray[Any, Any],
) -> np.ndarray[Any, Any]:
    """``scoring.voxel_mass_g`` (the overlap integral of the density over every scoring voxel,
    g, volumes mm3 -> cm3) for an untrusted bundle: per-axis banded overlaps and three bounded
    contractions, never a dense ``(n, m)`` overlap matrix (REVIEW-5b86e36f finding 2).

    The axes are contracted in ascending order of ``n_out / n_in`` (reductions first, expansions
    last), so every intermediate is no larger than the larger of the density array and the mass
    array (REVIEW-ab52bc7a finding 2: geometry ``[1, N, N]`` with a grid ``[N, 1, 1]`` would
    otherwise pass through ``[N, N, N]``); the bound is also asserted against the array budget."""
    out = np.asarray(rho, dtype=np.float64)
    n_in = [int(x) for x in out.shape]
    n_out = [int(len(e) - 1) for e in grid_edges]
    bound = max(int(np.prod(n_in, dtype=np.int64)), int(np.prod(n_out, dtype=np.int64)))
    for axis in sorted(range(3), key=lambda a: n_out[a] / max(n_in[a], 1)):
        size = int(out.size // max(n_in[axis], 1)) * n_out[axis]
        if size > bound or size * 8 > MAX_ARRAY_BYTES:
            raise _fail(f"voxel mass: intermediate of {size} elements exceeds the bound {bound}")
        band = banded_overlap(grid_edges[axis], geometry_edges[axis])
        out = _contract_axis(out, axis, n_out[axis], band)
    return out * 1.0e-3


def _quantity_channels(doc: dict[str, Any], gname: str, qname: str) -> tuple[int, int | None]:
    """Numerator and denominator channel of a persisted quantity: a requested tally from the plan
    derived from ``requested``; the excluded-energy channel is the energy channel of class local
    only; the piece counts are the automatic N channels of their class."""
    gi = [g["name"] for g in doc["requested"]["scoring"]].index(gname)
    channels, quantities, _t, _n = _derive_channel_plan(doc)
    tallies = doc["requested"].get("tallies", [])
    for t, q in zip(tallies, quantities, strict=True):
        if t["grid"] == gname and t["name"] == qname:
            return q["numerator"], q["denominator"]

    def find(kind: str, cls: int) -> int:
        return next(
            i for i, c in enumerate(channels)
            if c["kind"] == kind and c["grid"] == gi and c["class_mask"] == cls
        )  # fmt: skip

    if qname == EXCLUDED_CHANNEL_NAME:
        return find("E", frozen.CLASS_LOCAL), None
    if qname == PIECE_COUNT_NAME:
        return find("N", frozen.CLASS_STEP), None
    if qname == LOCAL_PIECE_COUNT_NAME:
        return find("N", frozen.CLASS_LOCAL), None
    raise _fail(f"quantity {qname!r} of grid {gname!r} has no channel in the plan")


def _check_rounding_bound(
    doc: dict[str, Any],
    arrays: dict[str, np.ndarray[Any, Any]],
    by: Mapping[Any, str],
    gname: str,
    qname: str,
    quant: str,
    scale: np.ndarray[Any, Any] | None,
    want_mean: np.ndarray[Any, Any],
    want_mask: np.ndarray[Any, Any],
) -> None:
    """Recompute ``rounding_bound`` from the persisted channel plan (quantum exponents ``k``) and
    the persisted per-batch piece counts, with the formulas of ``simulation._grid_quantities``:
    linear ``n_pp(c) 2^-k / 2 * scale`` and ratio ``ratio_rounding_bound(xbar, n_pp(num) q/2,
    ybar, n_pp(den) q/2, mean)`` (``NaN`` where undefined, ``+inf`` kept), where ``n_pp(c)`` is
    the sum over the piece-count channels of the classes of ``c`` of the mean batch count per
    primary (``channels.piece_count_indices``); compared at ``1e-9``."""
    nb = doc["run"]["n_batches"]
    hpb = doc["run"]["n_histories"] // nb
    chans = doc["effective"]["tallies"]["channels"]
    num_ci, den_ci = _quantity_channels(doc, gname, qname)

    def counts(name: str) -> np.ndarray[Any, Any]:
        a = arrays[by[("quantity", gname, name, "batch_num")]].reshape(nb, -1)
        return a.mean(axis=0) / hpb  # type: ignore[no-any-return]

    pp = {
        frozen.CLASS_STEP: counts(PIECE_COUNT_NAME),
        frozen.CLASS_LOCAL: counts(LOCAL_PIECE_COUNT_NAME),
    }

    def half_bound(ci: int) -> np.ndarray[Any, Any]:
        c = chans[ci]
        total = np.zeros_like(pp[frozen.CLASS_STEP])
        for cls, n in pp.items():
            if c["class_mask"] & cls:
                total = total + n
        k_c = c["k"]
        if c.get("recombined_from"):  # each piece is rounded once, at its sub-accumulator quantum
            k_c = min(chans[j]["k"] for j in c["recombined_from"])
        return total * (math.ldexp(1.0, -k_c) / 2.0)

    num = arrays[by[("quantity", gname, qname, "batch_num")]].reshape(nb, -1)
    if den_ci is None:
        assert scale is not None
        want = np.repeat(half_bound(num_ci), num.shape[1] // half_bound(num_ci).size) * scale
    else:
        den = arrays[by[("quantity", gname, qname, "batch_den")]].reshape(nb, -1)
        bound = frozen.ratio_rounding_bound(
            num.mean(axis=0) / hpb, half_bound(num_ci), den.mean(axis=0) / hpb,
            half_bound(den_ci), want_mean,
        )  # fmt: skip
        want = np.where(want_mask, bound, np.nan)
    got = arrays[by[("quantity", gname, qname, "rounding_bound")]].reshape(-1)
    w = f"quantity {qname!r} of grid {gname!r}: rounding_bound"
    _need(bool(np.array_equal(np.isinf(got), np.isinf(want))), f"{w} (infinite entries)")
    _close(np.where(np.isinf(got), 0.0, got), np.where(np.isinf(want), 0.0, want), _RTOL_BATCH, w)


def _check_quantity_batches(
    doc: dict[str, Any],
    arrays: dict[str, np.ndarray[Any, Any]],
    by: Mapping[Any, str],
    gname: str,
    qname: str,
    quant: str,
) -> None:
    """Means, standard errors, masks and counts of a quantity from its persisted per-batch
    numerator and denominator sums (tolerance ``1e-9``; the engine's own reductions)."""
    nb = doc["run"]["n_batches"]
    hpb = doc["run"]["n_histories"] // nb
    mean, qstd, qmask, qn = (
        arrays[by[("quantity", gname, qname, b)]]
        for b in ("mean", "std", "defined_mask", "n_nonzero")
    )
    num = arrays[by[("quantity", gname, qname, "batch_num")]].reshape(nb, -1)
    w = f"quantity {qname!r} of grid {gname!r}: batch arrays"
    num_ci = _quantity_channels(doc, gname, qname)[0]
    rec = doc["effective"]["tallies"]["channels"][num_ci].get("recombined_from")
    if rec:  # [2026-12-05, V3-009 S6b-2] re-verify the recombined value from the sub-accumulators
        chans = doc["effective"]["tallies"]["channels"]
        subs = [
            (arrays[by[("quantity", gname, qname, f"batch_sub_{jj:02d}")]].reshape(nb, -1),
             chans[j]["k"])
            for jj, j in enumerate(rec)
        ]  # fmt: skip
        a_int, k_top = _recombine_ls2(subs)
        _need(k_top == chans[num_ci]["k"], f"{w}: recombination exponent differs from the plan")
        want_num = a_int.astype(np.float64) * math.ldexp(1.0, -k_top)
        _need(bool(np.array_equal(num, want_num)),
              f"{w}: the recombined value differs from its sub-accumulators")  # fmt: skip
    den_key = ("quantity", gname, qname, "batch_den")
    _need(bool(np.all(np.isfinite(num)) and np.all(num >= 0)),
          f"{w} are not finite and non-negative")  # fmt: skip
    if quant in _RATIO_QUANTITIES:
        den = arrays[by[den_key]].reshape(nb, -1)
        _need(bool(np.all(np.isfinite(den)) and np.all(den >= 0)),
              f"{w} (denominator) are not finite and non-negative")  # fmt: skip
        st = reduce_ratio(num, den)
        want_mean, want_std = st.mean, np.sqrt(st.variance_of_mean)
        want_mask, want_nz = st.defined_mask, st.n_nonzero
    else:
        _need(den_key not in by, f"{w}: a linear quantity has no denominator")
        bst = reduce_batches(num, hpb)
        g = next(x for x in doc["effective"]["scoring"] if x["name"] == gname)
        if quant == "dose":
            mass = arrays[by[("grid", gname, None, "mass_g")]].reshape(-1)
            with np.errstate(divide="ignore", invalid="ignore"):
                sc = np.where(
                    mass > 0, frozen.MEV_PER_G_TO_GY / np.where(mass > 0, mass, 1.0), np.nan
                )
        elif quant in _PER_VOLUME:
            sc = np.full(int(np.prod(g["shape"])), 1.0 / float(np.prod(g["spacing_mm"])))
        else:
            sc = np.ones(int(np.prod(g["shape"])))
        bins = num.shape[1] // sc.size
        sc = np.repeat(sc, bins) if bins > 1 else sc
        want_mean, want_std = bst.mean * sc, np.sqrt(bst.variance_of_mean) * sc
        want_nz = bst.n_nonzero
        want_mask = want_mean > 0
    _check_rounding_bound(doc, arrays, by, gname, qname, quant, sc if den_key not in by else None,
                          want_mean, want_mask)  # fmt: skip
    _close(mean.reshape(-1), want_mean, _RTOL_BATCH, f"{w}: mean")
    _close(qstd.reshape(-1), want_std, _RTOL_BATCH, f"{w}: standard error")
    _need(bool(np.array_equal(qn.reshape(-1), want_nz)), f"{w}: n_nonzero")
    _need(bool(np.array_equal(qmask.reshape(-1).astype(bool), want_mask)), f"{w}: defined_mask")


def _check_array_invariants(
    doc: dict[str, Any], arrays: dict[str, np.ndarray[Any, Any]], by: Mapping[Any, str]
) -> None:
    """Array invariants of decision 0045 amendment A-1, item 5 (tolerances: derived arrays
    ``1e-12``, batch statistics ``1e-9``, in-grid energy ``1e-9`` relative): standard errors finite
    and non-negative; dose, dose standard error and relative uncertainty are the engine's
    transforms of ``energy_mev``/``energy_std_mev``/``mass_g``; ``defined_mask``,
    ``n_nonzero_batches`` and ``sparse_mask`` agree with the energy and the batch count; the batch
    arrays reproduce mean and batch standard error; quantity companions follow the decision-0040
    rules; ``in_grid_mev`` equals the energy array times the number of histories."""
    nb, nh = doc["run"]["n_batches"], doc["run"]["n_histories"]
    persisted = doc["statistics"]["batch_arrays"]["status"] == "persisted"
    eb = doc["accounting"]["energy_balance"]
    for i, g in enumerate(doc["effective"]["scoring"]):
        n = g["name"]

        def get(base: str, n: str = n) -> np.ndarray[Any, Any]:
            return arrays[by[("grid", n, None, base)]]

        en, std, mass = get("energy_mev"), get("energy_std_mev"), get("mass_g")
        dose, dstd, rel = get("dose_gy"), get("dose_std_gy"), get("relative_uncertainty")
        mask, nnz, sparse = (
            get("defined_mask").astype(bool),
            get("n_nonzero_batches"),
            get("sparse_mask").astype(bool),
        )
        _need(bool(np.all(np.isfinite(en)) and np.all(en >= 0)), f"grid {n!r}: energy_mev")
        _need(bool(np.all(np.isfinite(std)) and np.all(std >= 0)), f"grid {n!r}: energy_std_mev")
        _need(bool(np.all(np.isfinite(mass)) and np.all(mass >= 0)), f"grid {n!r}: mass_g")
        _close(mass, _mass_from_geometry(doc, arrays, by, i), _RTOL_DERIVED,
               f"grid {n!r}: mass_g (persisted density x voxel volume)")  # fmt: skip
        pos = mass > 0
        with np.errstate(divide="ignore", invalid="ignore"):
            scale = np.where(pos, frozen.MEV_PER_G_TO_GY / np.where(pos, mass, 1.0), np.nan)
            _close(dose, np.where(pos, en * scale, np.nan), _RTOL_DERIVED, f"grid {n!r}: dose_gy")
            _close(dstd, np.where(pos, std * scale, np.nan), _RTOL_DERIVED,
                   f"grid {n!r}: dose_std_gy")  # fmt: skip
            _close(rel, np.where(en > 0, std / np.where(en > 0, en, 1.0), np.nan),
                   _RTOL_DERIVED, f"grid {n!r}: relative_uncertainty")  # fmt: skip
        _need(bool(np.array_equal(mask, (en > 0) & pos)), f"grid {n!r}: defined_mask")
        _need(bool(np.all((nnz >= 0) & (nnz <= nb))), f"grid {n!r}: n_nonzero_batches range")
        _need(bool(np.array_equal(nnz > 0, en > 0)), f"grid {n!r}: n_nonzero_batches vs energy")
        _need(bool(np.array_equal(sparse, mask & (nnz < 0.5 * nb))), f"grid {n!r}: sparse_mask")
        if persisted:
            x = get("batch_energy_mev").reshape(nb, -1)
            mean = x.mean(axis=0)
            sem = np.sqrt(((x - mean) ** 2).sum(axis=0) / (nb * (nb - 1)))
            _close(mean, en.reshape(-1), _RTOL_BATCH, f"grid {n!r}: batch mean")
            _close(sem, std.reshape(-1), _RTOL_BATCH, f"grid {n!r}: batch standard error")
            _need(bool(np.array_equal((x > 0).sum(axis=0), nnz.reshape(-1))),
                  f"grid {n!r}: n_nonzero_batches vs batch arrays")  # fmt: skip
        dep = float(np.sum(en)) * nh
        _need(abs(eb["in_grid_mev"][i] - dep) <= 1e-9 * max(1.0, abs(dep)),
              f"accounting.energy_balance.in_grid_mev[{i}] disagrees with the energy array of "
              f"grid {n!r}")  # fmt: skip
    ent = {e["name"]: e for e in doc["arrays"]}
    for (kind, gname, qname, base), name in by.items():
        if kind != "quantity" or base != "mean":
            continue
        quant = ent[name]["origin"]["quantity"]
        mean, qstd, qmask, qn, bound = (
            arrays[by[("quantity", gname, qname, b)]]
            for b in ("mean", "std", "defined_mask", "n_nonzero", "rounding_bound")
        )
        qmask = qmask.astype(bool)
        w = f"quantity {qname!r} of grid {gname!r}"
        _need(bool(np.all((qn >= 0) & (qn <= nb))), f"{w}: n_nonzero range")
        if quant in _RATIO_QUANTITIES:
            for a in (mean, qstd, bound):
                _need(bool(np.all(np.isnan(a[~qmask]))), f"{w}: undefined ratio values are NaN")
            _need(bool(np.array_equal(qmask, qn >= frozen.min_defined_batches(nb))),
                  f"{w}: defined_mask is n_nonzero >= max(2, ceil(B/2))")  # fmt: skip
        else:
            _need(bool(np.array_equal(qmask, mean > 0)), f"{w}: defined_mask is mean > 0")
        _need(bool(np.all(np.isfinite(mean[qmask])) and np.all(np.isfinite(qstd[qmask]))),
              f"{w}: defined values must be finite")  # fmt: skip
        _need(bool(np.all(qstd[qmask] >= 0) and np.all(bound[qmask] >= 0)),
              f"{w}: standard error and rounding bound are non-negative")  # fmt: skip
        _need(not bool(np.any(np.isinf(qstd))), f"{w}: infinite standard error")
        if doc["statistics"]["quantity_batch_arrays"]["status"] == "persisted":
            _check_quantity_batches(doc, arrays, by, gname, qname, quant)


# ---- tier 2: re-derivation of ``effective`` (decision 0045 amendment A-2)

LOOKUP_PLAN_EXCLUSIONS = (
    "effective.tallies.channels[kind == 'FE'].k",
    "effective.tallies.channels[kind == 'FE'].bound_per_history",
    "effective.tallies.bounds.f_max",
    "effective.tallies.lookups[*].content_sha256",
    "effective_extra.lookup_plan[*].f_max",
)
REDERIVE_EXCLUSIONS = (
    "effective.stopping.evidence_at_run (persisted verbatim, never recomputed)",
    "every cache_dir (a path of the writing machine)",
)
MAX_INPUT_FILE_BYTES = 256 * 2**20


class VerificationError(Exception):
    """Tier-2 verification could not be carried out or failed hard: a data-cache object is
    missing, an input file does not match the manifest, or the requested configuration is refused
    by this code. Never raised by :func:`load` (tier 1 touches no cache and no input file)."""


@dataclass(frozen=True)
class VerificationReport:
    """Outcome of :func:`verify_effective`. ``ok`` is True iff the rebuilt ``summary()`` equals the
    persisted ``effective`` byte for byte outside ``exclusions``; ``differences`` are JSON
    pointers (relative to the bundle) of the differing leaves; ``not_rederivable`` names what
    could not be rebuilt (a user stopping object). A bundle of an earlier code version that
    differs is not thereby invalid (tier 1 decides validity)."""

    ok: bool
    status: str  # "reproduced" | "differs" | "not-rederivable"
    differences: tuple[str, ...] = ()
    exclusions: tuple[str, ...] = REDERIVE_EXCLUSIONS
    not_rederivable: tuple[str, ...] = ()
    lookups_from: dict[str, str] = field(default_factory=dict)  # role -> "input_file"|"placeholder"


def _placeholder_lookup(p: Mapping[str, Any], fmax: float) -> LookupTable:
    lo, hi = p["axis_range"]
    n = int(p["n_points"])
    axis = np.geomspace(lo, hi, n) if p["axis_spacing"] == "log" else np.linspace(lo, hi, n)
    return LookupTable(
        name=p["name"], quantity=p["quantity"], units=p["units"], axis=p["axis"],
        axis_spacing=p["axis_spacing"], axis_values=axis,
        values={sp: np.full(n, fmax) for sp in p["species"]}, citation=p["citation"],
        license=p["license"], source=p["source"], synthetic=p["synthetic"],
        file_sha256=p["file_sha256"], resampling=p["resampling"],
    )  # fmt: skip


def _comparable(eff: Mapping[str, Any], placeholders: bool) -> dict[str, Any]:
    e = _strip(eff, frozenset({"cache_dir"}))
    e["stopping"].pop("evidence_at_run", None)
    if placeholders and e["tallies"] is not None:
        for c in e["tallies"]["channels"]:
            if c["kind"] == "FE":
                c.pop("k"), c.pop("bound_per_history")
        e["tallies"]["bounds"].pop("f_max", None)
        for lk in e["tallies"]["lookups"]:
            lk.pop("content_sha256", None)
    return e  # type: ignore[no-any-return]


def _diff(a: Any, b: Any, ptr: str, out: list[str]) -> None:
    if len(out) >= 50:
        return
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                out.append(f"{ptr}/{k}")
            else:
                _diff(a[k], b[k], f"{ptr}/{k}", out)
    elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b, strict=True)):
            _diff(x, y, f"{ptr}/{i}", out)
    elif canonical_bytes(a) != canonical_bytes(b):
        out.append(ptr)


def _input_lookup(role: str, path: Path, entry: Mapping[str, Any], max_bytes: int) -> LookupTable:
    """A trusted lookup file: bounded size, sha256 against the manifest before it is parsed,
    then the content and item digests of the manifest entry."""
    try:
        size = path.stat().st_size
    except OSError as exc:
        raise VerificationError(f"input file of {role!r} is not readable: {exc}") from exc
    if size > max_bytes:
        raise VerificationError(f"input file of {role!r} ({size} bytes) exceeds {max_bytes} bytes")
    if _is_int(entry["bytes"]) and size != entry["bytes"]:
        raise VerificationError(
            f"input file of {role!r} has {size} bytes, the manifest records {entry['bytes']}"
        )
    sha, _n = _sha256_path(path)
    ref = entry["sha256"]
    if isinstance(ref, str) and sha != ref:
        raise VerificationError(f"input file of {role!r} does not match the manifest sha256")
    try:
        table = LookupTable.from_file(path)
    except (UnsupportedCombinationError, OSError, ValueError, TypeError, KeyError) as exc:
        raise VerificationError(f"input file of {role!r} is not a lookup table: {exc}") from exc
    if (
        table.content_sha256 != entry["content_sha256"]
        or sha256_canonical(table.provenance()) != entry["item_sha256"]
    ):
        raise VerificationError(f"input file of {role!r} does not match the manifest digests")
    return table


@contextlib.contextmanager
def _cache_env(cache_dir: str | os.PathLike[str] | None) -> Iterator[None]:
    old = os.environ.get("IONMC_CACHE_DIR")
    if cache_dir is not None:
        os.environ["IONMC_CACHE_DIR"] = str(cache_dir)
    try:
        yield
    finally:
        if cache_dir is not None:
            if old is None:
                os.environ.pop("IONMC_CACHE_DIR", None)
            else:
                os.environ["IONMC_CACHE_DIR"] = old


def verify_effective(
    bundle: LoadedResult | str | os.PathLike[str],
    *,
    cache_dir: str | os.PathLike[str] | None = None,
    input_files: Mapping[str, str | os.PathLike[str]] | None = None,
    max_input_file_bytes: int = MAX_INPUT_FILE_BYTES,
    **budgets: int,
) -> VerificationReport:
    """Tier 2 (explicit trust, decision 0045 amendment A-2): rebuild the configuration from
    ``requested`` (geometry arrays from the bundle; lookup tables from ``input_files``, a mapping
    role -> path, each file size-bounded and checked against the manifest before use, otherwise
    placeholder tables), ``validate`` it and compare ``summary()`` byte for byte with the persisted
    ``effective``. The caller trusts this installation, its data cache (``cache_dir``, default
    the environment) and the given input files. A user ``stopping`` object is reported as not
    re-derivable; a missing cache object raises :class:`VerificationError`. The bundle is never
    modified. ``budgets`` are those of :func:`load` (when a path is given)."""
    loaded = bundle if isinstance(bundle, LoadedResult) else load(bundle, **budgets)
    doc, arrays = loaded.doc, loaded.arrays
    rq, eff = doc["requested"], doc["effective"]
    user = rq["physics"].get("stopping")
    if isinstance(user, dict) and "status" in user:
        return VerificationReport(
            False, "not-rederivable",
            not_rederivable=("requested.physics.stopping is a user stopping object",),
        )  # fmt: skip
    lookups = doc["provenance"]["data"]["lookups"]
    files = {f["role"]: f for f in doc["input_manifest"]["files"]}
    given = {str(k): Path(v) for k, v in (input_files or {}).items()}
    unknown = sorted(set(given) - {f"lookup:{p['name']}" for p in lookups})
    if unknown:
        raise VerificationError(f"input_files names roles without a lookup table: {unknown}")
    by = {(e["origin"]["kind"], e["origin"]["array"]): e["name"] for e in doc["arrays"]
          if e["origin"]["kind"] == "geometry"}  # fmt: skip
    geo = {
        role: arrays[by[("geometry", base)]]
        for role, base in (("material_index", "material_index"), ("density", "density_g_cm3"))
        if ("geometry", base) in by
    }
    fplan: dict[str, float] = {}
    for e in doc["effective_extra"]["lookup_plan"]:
        fplan[e["lookup"]] = max(fplan.get(e["lookup"], 0.0), float(e["f_max"]))
    source: dict[str, str] = {}
    try:
        with _cache_env(cache_dir):
            cfg = from_dict({k: v for k, v in rq.items() if k != "lookups"}, arrays=geo)
            tables = []
            for p in lookups:
                role = f"lookup:{p['name']}"
                if role in given:
                    tables.append(
                        _input_lookup(role, given[role], files[role], max_input_file_bytes)
                    )
                    source[role] = "input_file"
                else:
                    fmax = fplan.get(p["name"], eff["tallies"]["bounds"]["f_max"])
                    tables.append(_placeholder_lookup(p, fmax))
                    source[role] = "placeholder"
            if lookups:
                cfg = replace(cfg, lookups=tuple(tables))
            want = validate(cfg).summary()
    except (DatasetError, UnsupportedCombinationError, ConfigError) as exc:
        raise VerificationError(f"effective not re-derivable here: {exc}") from exc
    except OSError as exc:
        raise VerificationError(f"effective not re-derivable here (data cache): {exc}") from exc
    placeholders = "placeholder" in source.values()
    w, h = _comparable(want, placeholders), _comparable(eff, placeholders)
    excl = REDERIVE_EXCLUSIONS + (LOOKUP_PLAN_EXCLUSIONS if placeholders else ())
    if canonical_bytes(w) == canonical_bytes(h):
        return VerificationReport(True, "reproduced", exclusions=excl, lookups_from=source)
    diffs: list[str] = []
    _diff(w, h, "/effective", diffs)
    return VerificationReport(False, "differs", tuple(diffs), excl, lookups_from=source)


def _binding_limits(doc: Mapping[str, Any]) -> tuple[str, ...]:
    """What tier 1 does NOT bind (hash-protected only), recorded in ``binding_limits``."""
    eff = doc["effective"]
    out = [
        "effective.tables.*, effective.mcs_mapping (except the evaluation mode), "
        "effective.scattering_length_g_cm2, effective.max_steps (computed) and "
        "effective.scoring_pieces derive from registry tables: integrity-protected by the file "
        "hashes only (verify_effective rebuilds them)",
        "effective.stopping.content_sha256 of the ICRU 90 model (the registry declares only a "
        "model-level digest, not the per-projectile one) and of a user stopping object, and "
        "evidence_at_run / circular_rows: format-checked only (verify_effective rebuilds them); "
        "of a user stopping object only the class, model id, spec hash (when the model in effect "
        "is the requested one), selection path and range construction are bound",
        "effective.tallies bounds S_w_max and B_L (tables), the nuclear history-energy bound "
        "(effective.nuclear) and, for a user stopping object, the table cap of E_hi: bound only "
        "through their algebraic relations and [E0, E0 + 6 sigma_E]",
    ]
    if eff["tallies"] is not None and doc["effective_extra"]["lookup_plan"]:
        out.append(
            "effective_extra.lookup_plan[*].f_max (largest table value per FE channel) is bound "
            "to the lookup content_sha256/item_sha256 only; the table values are not in the bundle"
        )
    if "nuclear" in eff:
        out.append("effective.nuclear except table_id: engine table summary, hash-protected only")
    user = doc["requested"]["physics"].get("stopping")
    if isinstance(user, dict) and "status" in user:
        out.append(
            "requested.physics.stopping is a user object (not reconstructible): effective.stopping "
            "is bound to its recorded class, model id, spec hash (when the model in effect is the "
            "requested one), the selection path, the range construction and, for a registered "
            "model id, the registry fields; its tables and data pins are not re-derived"
        )
    if doc["statistics"]["quantity_batch_arrays"]["status"] != "persisted":
        out.append(
            "quantity means, standard errors and rounding bounds are not recomputed: no "
            "per-batch sums"
        )
    if doc["statistics"]["batch_arrays"]["status"] != "persisted":
        out.append("grid means and standard errors are not recomputed: no batch arrays")
    return tuple(out)


def _frozen_material_dict(name: str) -> dict[str, Any]:
    """The ``configio._material_dict`` form of a built-in material from the FROZEN schema-1.0
    definitions (never the live registry, which may have drifted since the bundle was written)."""
    if name not in frozen.MATERIALS:
        raise _fail(f"requested material {name!r} is not a built-in material of schema 1.0")
    rho, fractions, i_ev, st, source = frozen.MATERIALS[name]
    return {
        "name": name,
        "density_g_cm3": float(rho),
        "mass_fractions": {k: float(v) for k, v in fractions.items()},
        "I_eV": None if i_ev is None else float(i_ev),
        "sternheimer": None if st is None else dict(zip(
            ("x0", "x1", "cbar", "a", "m"), (float(x) for x in st), strict=True)),
        "source": source,
    }  # fmt: skip


def _check_species_slices(
    gname: str,
    en: np.ndarray[Any, Any],
    sp: np.ndarray[Any, Any],
    ds: np.ndarray[Any, Any],
    mass: np.ndarray[Any, Any],
) -> None:
    """Schema 1.2 species arrays (last axis = the 16 slices), every slice bound: energy finite and
    >= 0; dose of every slice = energy slice x (MEV_PER_G_TO_GY / mass) with NaN exactly where the
    voxel mass is 0 (the formula of ``dose_gy``, rel. 1e-12); and the sum over the slices equals
    ``energy_mev`` within 1e-12 of the grid maximum (the writer reduces each slice separately, so
    the sum equals the composite to rounding, not bitwise)."""
    pos = (mass > 0.0)[..., None]
    _need(bool(np.all(np.isfinite(sp)) and np.all(sp >= 0.0)),
          f"grid {gname!r}: species energy slices must be finite and non-negative")  # fmt: skip
    tol = frozen12.RTOL_DERIVED * float(np.max(np.abs(en), initial=0.0))
    _need(bool(np.all(np.abs(sp.sum(axis=-1) - en) <= tol)),
          f"grid {gname!r}: species energy slices do not sum to energy_mev")  # fmt: skip
    scale = np.where(pos, frozen.MEV_PER_G_TO_GY / np.where(pos, mass[..., None], 1.0), np.nan)
    want = np.where(pos, sp * scale, np.nan)
    _need(bool(np.array_equal(np.isnan(ds), np.isnan(want))),
          f"grid {gname!r}: species dose NaN pattern differs from the voxel mass")  # fmt: skip
    ok = ~np.isnan(want)
    dtol = frozen12.RTOL_DERIVED * np.abs(want[ok]) + 1e-300
    _need(bool(np.all(np.abs(ds[ok] - want[ok]) <= dtol)),
          f"grid {gname!r}: species dose slices differ from the energy slices")  # fmt: skip


def _check_invariants(doc: dict[str, Any], arrays: dict[str, np.ndarray[Any, Any]]) -> None:
    scoring = {g["name"]: tuple(g["shape"]) for g in doc["effective"].get("scoring", [])}
    nb = doc["run"]["n_batches"]
    by = _check_catalogue(doc)
    for e in doc["arrays"]:
        if e["grid"] is not None:
            if e["grid"] not in scoring:
                raise _fail(f"array {e['name']!r}: unknown grid {e['grid']!r}")
            shp, gshape = tuple(e["shape"]), scoring[e["grid"]]
            if e["axes"] and e["axes"][0] == "batch":
                if len(shp) not in (4, 5) or shp[0] != nb or shp[1:4] != gshape:
                    raise _fail(f"array {e['name']!r}: shape {shp} disagrees with grid {gshape}")
            elif shp[:3] != gshape:
                raise _fail(f"array {e['name']!r}: shape {shp} disagrees with grid {gshape}")
    stats = {g["name"]: g for g in doc["statistics"]["grids"]}
    if set(stats) != set(scoring):
        raise _fail("statistics.grids disagree with the effective scoring grids")
    for gname in scoring:

        def get(base: str, gname: str = gname) -> np.ndarray[Any, Any]:
            n = by.get(("grid", gname, None, base))
            if n is None:
                raise _fail(f"grid {gname!r}: missing array {base!r}")
            return arrays[n]

        mask, mass = get("defined_mask").astype(bool), get("mass_g")
        rel, dose, dstd, en = (
            get(b) for b in ("relative_uncertainty", "dose_gy", "dose_std_gy", "energy_mev")
        )
        bad = ~mask & (mass > 0) & ~np.isnan(rel)
        if bad.any() or (mask & ~(np.isfinite(rel) & np.isfinite(dose) & (en > 0))).any():
            raise _fail(f"grid {gname!r}: undefined voxels must be NaN, never 0 (defined_mask)")
        if ((mass <= 0) & ~(np.isnan(dose) & np.isnan(dstd))).any():
            raise _fail(f"grid {gname!r}: dose must be NaN where the voxel mass is 0")
        s = stats[gname]
        for key, arr in (("dose_max_gy", dose), ("relative_uncertainty_max", rel)):
            rec = s[key]
            if mask.any():
                want = float(np.max(arr[mask]))
                if rec.get("status") is not None or rec.get("value") != want:
                    raise _fail(f"statistics.grids[{gname!r}].{key} disagrees with the arrays")
            elif rec.get("status") != "undefined" or rec.get("value") is not None:
                raise _fail(f"statistics.grids[{gname!r}].{key} must be an undefined record")
        if s["n_defined_voxels"] != int(mask.sum()):
            raise _fail(f"statistics.grids[{gname!r}].n_defined_voxels disagrees with the mask")
    for (kind, gname, qname, base), name in by.items():
        if kind == "quantity" and base == "mean":
            q = next((e for e in doc["arrays"] if e["name"] == name), None)
            if q is not None and q["origin"].get("quantity") not in (
                None,
                "dose",
                "edep",
                "fluence",
                "fluence_spectrum",
                "count",
                "lookup_sum",
            ):
                m = arrays[by[("quantity", gname, qname, "defined_mask")]].astype(bool)
                if (~m & ~np.isnan(arrays[name])).any():
                    raise _fail(f"quantity {qname!r}: ratio values must be NaN where undefined")
    for g, st in zip(doc["effective"]["scoring"], doc["statistics"]["grids"], strict=True):
        n = g["name"]
        _need(
            st["name"] == n and st["shape"] == g["shape"],
            f"statistics.grids[{n!r}] shape or name differs",
        )
        en = arrays[by[("grid", n, None, "energy_mev")]]
        _need(st["energy_total_mev"].get("value") == float(np.sum(en)),
              f"statistics.grids[{n!r}].energy_total_mev disagrees with the array")  # fmt: skip
        sp = arrays[by[("grid", n, None, "sparse_mask")]]
        _need(
            st["n_sparse_voxels"] == int(sp.sum()),
            f"statistics.grids[{n!r}].n_sparse_voxels differs",
        )
    _check_array_invariants(doc, arrays, by)
    if _run_type(doc) == "ion_nuclear":
        for gname in scoring:
            en = arrays[by[("grid", gname, None, "energy_mev")]]
            sp = arrays[by[("grid", gname, None, "species_energy_mev")]]
            ds = arrays[by[("grid", gname, None, "species_dose_gy")]]
            mass = arrays[by[("grid", gname, None, "mass_g")]]
            _check_species_slices(gname, en, sp, ds, mass)
    if _is_beamlet_doc(doc):
        _check_beamlet_bundle(doc, arrays, by)
    geo = {
        role: arrays[by[("geometry", None, None, base)]]
        for role, base in (("material_index", "material_index"), ("density", "density_g_cm3"))
        if ("geometry", None, None, base) in by
    }
    items = reader_item_sha256s(
        doc["requested"], geo, doc["provenance"]["data"]["lookups"], _frozen_material_dict
    )
    for f in doc["input_manifest"]["files"]:
        if f["role"] == SPOTS_ROLE:  # bound to the beamlet table by _check_manifest_binding
            items[SPOTS_ROLE] = spots_item_sha256(f["content_sha256"])
        _need(
            items.get(f["role"]) == f["item_sha256"],
            f"manifest item_sha256 of {f['role']!r} differs",
        )
    acc = doc["accounting"]
    nonzero = _invalidating(acc["counters"], acc["channel_counters"])
    if doc["valid"] != (not nonzero) or acc["valid"] != doc["valid"]:
        raise _fail("valid disagrees with the transport-limit counters")
    if acc["reasons"] != nonzero:
        raise _fail("accounting.reasons disagree with the counters")
    req = doc["requested"]
    have = {(o[1], o[2]) for o in by if o[0] == "quantity"}
    for t in req.get("tallies", []):
        if (t.get("grid"), t.get("name")) not in have:
            raise _fail(f"requested tally {t.get('name')!r} has no array in the bundle")
    want_diag = {
        "track_end_positions": "end_position_mm",
        "escape_records": "escape_history",
    }
    present = {k[3] for k in by if k[0] == "diagnostic"}
    d = req.get("diagnostics", {})
    for flag, key in want_diag.items():
        if bool(d.get(flag)) != (key in present):
            raise _fail(f"diagnostic {key!r} presence disagrees with the request")
    if (d.get("trace_histories", 0) > 0) != ("trace_end_history" in present):
        raise _fail("trace diagnostics presence disagrees with the request")


# ---------------------------------------------------------------------------------------------
# load


@dataclass(frozen=True)
class LoadedResult:
    """A verified bundle: the JSON document and every array (read-only)."""

    path: Path
    doc: dict[str, Any]
    arrays: dict[str, np.ndarray[Any, Any]] = field(repr=False)
    effective_binding: str = "bundle-local"
    binding_limits: tuple[str, ...] = ()

    def grid_array(self, grid: str, base: str) -> np.ndarray[Any, Any]:
        for e in self.doc["arrays"]:
            o = e["origin"]
            if o["kind"] == "grid" and o.get("grid") == grid and o["array"] == base:
                return self.arrays[e["name"]]
        raise KeyError(f"no array {base!r} on grid {grid!r}")

    def dump(self) -> dict[str, Any]:
        """Canonical dump (document, content digests, file digests) for clean-process checks."""
        return {
            "doc": self.doc,
            "content_sha256": {n: array_content_sha256(a) for n, a in sorted(self.arrays.items())},
        }


def load(
    path: str | os.PathLike[str],
    *,
    max_total_bytes: int = MAX_TOTAL_BYTES,
    max_array_bytes: int = MAX_ARRAY_BYTES,
    max_json_bytes: int = MAX_JSON_BYTES,
    max_central_directory_bytes: int = MAX_CENTRAL_DIRECTORY_BYTES,
    max_json_tokens: int = MAX_JSON_TOKENS,
    max_json_depth: int = MAX_JSON_DEPTH,
    max_derived_bytes: int = MAX_DERIVED_BYTES,
) -> LoadedResult:
    """Tier 1 (decision 0045 amendment A-2): read and verify a bundle from ``result.json`` and
    ``arrays.npz`` only; never the data cache, a registry table, an input file or transport.
    Raises :class:`ResultFormatError` on any defect (a malformed bundle never surfaces as a bare
    ``TypeError``/``KeyError``). The keyword-only budgets are documented in decision 0045
    section 1. ``LoadedResult.binding_limits`` lists what stays hash-protected only; the full
    re-derivation of ``effective`` is :func:`verify_effective`."""
    try:
        return _load(
            path,
            max_total_bytes=max_total_bytes,
            max_array_bytes=max_array_bytes,
            max_json_bytes=max_json_bytes,
            max_central_directory_bytes=max_central_directory_bytes,
            max_json_tokens=max_json_tokens,
            max_json_depth=max_json_depth,
            max_derived_bytes=max_derived_bytes,
        )
    except ResultFormatError:
        raise
    except (
        KeyError, TypeError, ValueError, AttributeError, IndexError, OverflowError, OSError,
        RecursionError, ConfigError,
    ) as exc:  # fmt: skip
        raise _fail(f"malformed bundle ({type(exc).__name__}: {exc})") from exc


def _load(
    path: str | os.PathLike[str],
    *,
    max_total_bytes: int = MAX_TOTAL_BYTES,
    max_array_bytes: int = MAX_ARRAY_BYTES,
    max_json_bytes: int = MAX_JSON_BYTES,
    max_central_directory_bytes: int = MAX_CENTRAL_DIRECTORY_BYTES,
    max_json_tokens: int = MAX_JSON_TOKENS,
    max_json_depth: int = MAX_JSON_DEPTH,
    max_derived_bytes: int = MAX_DERIVED_BYTES,
) -> LoadedResult:
    root = Path(path)
    root_fd = _open_bundle_root(root)
    held: list[int] = [root_fd]
    try:
        # result.json through its own descriptor: size, bytes and parse of ONE object
        # (REVIEW-a20f2265: a member is never reopened by name after it was checked)
        rfd = _open_member(root_fd, "result.json")
        held.append(rfd)
        rsize = os.fstat(rfd).st_size
        if rsize > max_json_bytes:
            raise _fail("result.json exceeds max_json_bytes")
        raw = _read_exact(rfd, rsize)
        prescan_json(raw, max_json_tokens, max_json_depth)
        try:
            doc = json.loads(
                raw.decode("utf-8"),
                object_pairs_hook=_dup_hook,
                parse_float=_parse_float,
                parse_constant=_parse_constant,
            )
        except (ValueError, UnicodeDecodeError, RecursionError) as exc:
            if isinstance(exc, ResultFormatError):
                raise
            raise _fail(f"result.json is not valid JSON: {exc}") from exc
        _check_structure(doc)
        entries = doc["arrays"]
        check_allowlist(entries)
        files = doc["files"]
        for name in files:
            if not _file_name_ok(name):
                raise _fail(f"unsafe file name {name!r} in the files map")
        import stat as _stat

        plots_fd: int | None = None
        for de in list(os.scandir(root_fd)):
            st = de.stat(follow_symlinks=False)
            if de.name == "result.json":
                continue
            if _stat.S_ISLNK(st.st_mode):
                raise _fail(f"{de.name!r} is a symbolic link (refused)")
            if de.name == "plots" and _stat.S_ISDIR(st.st_mode):
                plots_fd = _open_subdir(root_fd, "plots")
                held.append(plots_fd)
                for pe in list(os.scandir(plots_fd)):
                    pst = pe.stat(follow_symlinks=False)
                    if _stat.S_ISLNK(pst.st_mode) or not _stat.S_ISREG(pst.st_mode):
                        raise _fail(f"plots/{pe.name!r} is a symbolic link or not a regular file")
                    if f"plots/{pe.name}" not in files:
                        raise _fail(f"unexpected entry 'plots/{pe.name}' in the bundle")
                continue
            if de.name not in files:
                raise _fail(f"unexpected entry {de.name!r} in the bundle")
        for need in _FIXED_FILES:
            if need not in files:
                raise _fail(f"files has no entry for {need}")
        # every listed file is opened ONCE (O_NOFOLLOW, relative to the bundle's descriptors);
        # sizes and budgets come from fstat of that descriptor, the hash from reading it, and
        # arrays.npz is parsed through the same descriptor (REVIEW-92b2e8cf, REVIEW-a20f2265)
        fds: dict[str, int] = {}
        derived_total = 0
        for name, rec in files.items():
            if name.startswith("plots/"):
                if plots_fd is None:
                    raise _fail(f"file {name!r} listed in the bundle is missing")
                fd = _open_member(plots_fd, name[len("plots/") :])
            else:
                fd = _open_member(root_fd, name)
            held.append(fd)
            fds[name] = fd
            size = os.fstat(fd).st_size
            if size != rec["size"]:
                raise _fail(f"file {name!r} has {size} bytes, its recorded size is {rec['size']}")
            if name == "arrays.npz":
                if size > max_total_bytes:
                    raise _fail(f"arrays.npz ({size} bytes) exceeds max_total_bytes")
            else:
                derived_total += size
                if size > max_derived_bytes or derived_total > max_derived_bytes:
                    raise _fail(f"file {name!r}: report and plot files exceed max_derived_bytes "
                                f"({max_derived_bytes} bytes, each and together)")  # fmt: skip
        # hashes from bounded private snapshots of the checked sizes: the derived files and
        # result.json as bytes, arrays.npz copied into an unlinked temporary file that is then
        # the ONLY source of the archive parse (REVIEW-5c897f4b: an opened inode is mutable)
        for name, rec in files.items():
            if name == "arrays.npz":
                continue
            if _sha256_exact(fds[name], rec["size"]) != rec["sha256"]:
                raise _fail(f"file {name!r} does not match its recorded sha256 and size")
        npz_rec = files["arrays.npz"]
        with tempfile.TemporaryFile() as zfh:
            if _copy_exact(fds["arrays.npz"], npz_rec["size"], zfh) != npz_rec["sha256"]:
                raise _fail("file 'arrays.npz' does not match its recorded sha256 and size")
            npz_size = npz_rec["size"]
            _zip_preflight(zfh, npz_size, len(entries), max_total_bytes,
                           max_central_directory_bytes)  # fmt: skip
            by_member = {e["name"] + ".npy": e for e in entries}
            total = 0
            sizes = {n: _entry_nbytes(e, max_array_bytes) for n, e in by_member.items()}
            total = sum(v[2] for v in sizes.values())
            if total > max_total_bytes:
                raise _fail("catalogue arrays exceed max_total_bytes")
            arrays: dict[str, np.ndarray[Any, Any]] = {}
            try:
                zfh.seek(0)
                zf = zipfile.ZipFile(zfh)
            except (zipfile.BadZipFile, OSError) as exc:
                raise _fail(f"arrays.npz is not a readable zip archive: {exc}") from exc
            with zf:
                infos = zf.infolist()
                names = [i.filename for i in infos]
                if len(set(names)) != len(names):
                    raise _fail("arrays.npz has duplicate members")
                for n in names:
                    if not _MEMBER_RE.fullmatch(n) or n not in by_member:
                        raise _fail(f"arrays.npz member {n!r} is not in the catalogue")
                if set(names) != set(by_member):
                    raise _fail("arrays.npz lacks catalogued members")
                for info in infos:
                    e = by_member[info.filename]
                    dt, shape, nbytes = sizes[info.filename]
                    a = _read_member(zf, info, e, dt, shape, nbytes)
                    if array_content_sha256(a) != e["content_sha256"]:
                        raise _fail(f"array {e['name']!r}: content_sha256 mismatch")
                    a.flags.writeable = False
                    arrays[e["name"]] = a
    finally:
        for fd in reversed(held):
            try:
                os.close(fd)
            except OSError:
                pass
    _check_invariants(doc, arrays)
    return LoadedResult(root, doc, arrays, "bundle-local", _binding_limits(doc))


def _open_bundle_root(root: Path) -> int:
    """The bundle directory as a descriptor (never following a symbolic link)."""
    try:
        return os.open(root, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    except OSError as exc:
        raise _fail("bundle path is not a directory") from exc


def _open_subdir(dir_fd: int, name: str) -> int:
    try:
        return os.open(name, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW, dir_fd=dir_fd)
    except OSError as exc:
        raise _fail(f"{name!r} is not a directory of the bundle") from exc


def _open_member(dir_fd: int, name: str) -> int:
    """A listed file as a descriptor relative to the bundle directory: ``O_NOFOLLOW`` refuses a
    symbolic link, ``fstat`` must show a regular file; every later size, hash and parse of
    that file goes through this descriptor, never through the name again."""
    import stat as _stat

    try:
        fd = os.open(name, os.O_RDONLY | os.O_NOFOLLOW | os.O_CLOEXEC, dir_fd=dir_fd)
    except FileNotFoundError as exc:
        raise _fail(f"file {name!r} listed in the bundle is missing") from exc
    except OSError as exc:  # ELOOP for a symbolic link, EISDIR, ...
        raise _fail(f"{name!r} is not a regular file (symlinks are refused)") from exc
    if not _stat.S_ISREG(os.fstat(fd).st_mode):
        os.close(fd)
        raise _fail(f"{name!r} is not a regular file (symlinks are refused)")
    return fd


def _read_exact(fd: int, size: int) -> bytes:
    """Exactly the first ``size`` bytes (the size ``fstat`` reported and the budgets admitted) of
    the open file as a private, immutable snapshot: a file that grows meanwhile is never read
    beyond ``size``, a file that shrinks makes the read short and the load fail. Every later
    hash and parse uses these bytes, not the file (REVIEW-5c897f4b)."""
    os.lseek(fd, 0, os.SEEK_SET)
    chunks: list[bytes] = []
    got = 0
    while got < size:
        chunk = os.read(fd, min(size - got, 1 << 20))
        if not chunk:
            raise _fail("a bundle file shrank while it was being read")
        chunks.append(chunk)
        got += len(chunk)
    return b"".join(chunks)


def _sha256_exact(fd: int, size: int) -> str:
    """sha256 of exactly the first ``size`` bytes of the open file (see ``_read_exact``)."""
    return hashlib.sha256(_read_exact(fd, size)).hexdigest()


def _copy_exact(fd: int, size: int, dst: Any) -> str:
    """Copy exactly ``size`` bytes of the open file into the private unlinked temporary file
    ``dst`` (bounded I/O; nothing beyond the checked size is read) and return the sha256 of
    the bytes copied; the archive is then parsed from ``dst``, so the hash describes the parsed
    bytes whatever happens to the bundle file afterwards."""
    os.lseek(fd, 0, os.SEEK_SET)
    h = hashlib.sha256()
    got = 0
    while got < size:
        chunk = os.read(fd, min(size - got, 1 << 20))
        if not chunk:
            raise _fail("arrays.npz shrank while it was being read")
        h.update(chunk)
        dst.write(chunk)
        got += len(chunk)
    dst.flush()
    return h.hexdigest()
