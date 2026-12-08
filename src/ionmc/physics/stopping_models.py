"""Registry of stopping-power models (decision 0044, section 1; V3-013 step S1).

A model is described by an immutable :class:`StoppingModelSpec` (no evidence status: that lives in
the append-only registry of :mod:`ionmc.physics.stopping_evidence`, keyed by :func:`spec_sha256`).
:func:`resolve` maps a registered ``model_id`` to the existing source class and never returns a
source of another id; :func:`spec_of` identifies a source *instance* from its fields, so a modified
source is never reported under a registered id.

Registered in step S1: the default ``bethe-ionmc-v1`` and its two Lindhard-Sorensen sensitivity
variants; in step S3 ``nist-pstar-astar-water-2005`` (its source is built in
:mod:`ionmc.physics.stopping_nist` from the cached PSTAR/ASTAR objects); in step S4
``icru90-water-v1`` (built in :mod:`ionmc.physics.stopping_icru90` from the cached ICRU 90 object).

The default is guarded like ``A16_INTENDED_CHANGE``: the default id and its ``spec_sha256`` are
pinned by a test, and a change requires ``STOPPING_DEFAULT_INTENDED_CHANGE`` to name a decision.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Callable, Iterator, Mapping
from contextlib import contextmanager
from dataclasses import dataclass, fields, is_dataclass, replace
from types import MappingProxyType
from typing import Any

from ionmc.data.registry import DATASETS
from ionmc.physics.projectiles import FRAGMENT_PROJECTILES
from ionmc.physics.stopping import (
    V3_E_MAX_PER_U,
    BetheOptions,
    BetheStoppingSource,
    NistStarStoppingSource,
    StoppingSource,
)

DEFAULT_STOPPING_MODEL_ID = "bethe-ionmc-v1"

# None in V3-013. A future change of the default id or of its spec_sha256 must replace this by a
# record that names a decision (decision 0044 section 5), mirroring A16_INTENDED_CHANGE.
STOPPING_DEFAULT_INTENDED_CHANGE: Mapping[str, str] | None = None

UNREGISTERED_ID = "unregistered"
USE_ROLES = ("construction-permitted", "evaluation-only", "lineage-only")
KINDS = ("analytic", "tabulated")

_BETHE_SPECIES = ("proton", "deuteron", "alpha", "carbon12", "oxygen16")
# bethe-ionmc-v2 (decision 0047 section 8): the v1 species plus the Z = 1 and Z = 2 secondaries and
# every appended Li...O fragment species (V3-009 S2c; projectiles.FRAGMENT_PROJECTILES).
_BETHE_V2_SPECIES = (
    _BETHE_SPECIES + ("triton", "helium3") + tuple(p.name for p in FRAGMENT_PROJECTILES)
)
MATERIAL_RULE_ANY = "any ionmc.materials material (evidence: liquid water only)"
MATERIAL_RULE_WATER = "structural liquid water (composition and density, not the name)"
_BETHE_MATERIAL_RULE = MATERIAL_RULE_ANY
_BETHE_INTERPOLATION = "analytic on a log grid; range exact-loglog-quadrature-v1"
_BETHE_RANGE_START = "constant-S approximation a*E_min/S(E_min)"


def _deep_freeze(value: Any) -> Any:
    """Recursively immutable copy: mappings to ``MappingProxyType`` over copies, lists to tuples,
    sets to frozensets (a nested mutation of a spec raises ``TypeError``)."""
    if isinstance(value, Mapping):
        return MappingProxyType({k: _deep_freeze(v) for k, v in value.items()})
    if isinstance(value, list | tuple):
        return tuple(_deep_freeze(v) for v in value)
    if isinstance(value, set | frozenset):
        return frozenset(_deep_freeze(v) for v in value)
    return value


def _freeze(mapping: Mapping[str, Any]) -> Mapping[str, Any]:
    return _deep_freeze(mapping)  # type: ignore[no-any-return]


@dataclass(frozen=True)
class StoppingDomain:
    """Species, material rule and per-species energy window (MeV per nucleon) of a model."""

    species: frozenset[str]
    material_rule: str
    e_min_per_u: Mapping[str, float]
    e_max_per_u: Mapping[str, float]

    def __post_init__(self) -> None:
        object.__setattr__(self, "species", frozenset(self.species))
        object.__setattr__(self, "e_min_per_u", _freeze(self.e_min_per_u))
        object.__setattr__(self, "e_max_per_u", _freeze(self.e_max_per_u))


@dataclass(frozen=True)
class DataPin:
    """A construction-data member of a tabulated model (none in S1)."""

    dataset_id: str
    archive_sha256: str
    member: str | None
    member_sha256: str | None
    parser: str
    licence: str
    use_role: str

    def __post_init__(self) -> None:
        if self.use_role not in USE_ROLES:
            raise ValueError(f"DataPin.use_role must be one of {USE_ROLES}, got {self.use_role!r}")


@dataclass(frozen=True)
class StoppingModelSpec:
    """Immutable description of a stopping model; carries no evidence status."""

    model_id: str
    version: str
    kind: str
    options: Mapping[str, Any]
    interpolation: str
    range_start: str
    data: tuple[DataPin, ...]
    domain: StoppingDomain
    decision: str

    def __post_init__(self) -> None:
        if self.kind not in KINDS:
            raise ValueError(f"StoppingModelSpec.kind must be one of {KINDS}, got {self.kind!r}")
        object.__setattr__(self, "options", _freeze(self.options))
        object.__setattr__(self, "data", tuple(self.data))
        object.__setattr__(self, "domain", self.domain)  # StoppingDomain freezes itself


def snapshot(cls: type) -> dict[str, Any]:
    """The functions and properties defined on ``cls`` now (taken at the end of the module that
    defines a trusted class); :func:`_pristine` compares the live class with it."""
    return {k: v for k, v in vars(cls).items() if callable(v) or isinstance(v, property)}


def _pristine(obj: object, cls: type, snap: Mapping[str, Any]) -> bool:
    """``obj`` is exactly a ``cls`` with no instance ``__dict__`` (no per-instance shadowing of a
    method) and ``cls`` still holds the implementations of ``snap`` (no class-level patch)."""
    return (
        type(obj) is cls
        and not hasattr(obj, "__dict__")
        and all(vars(cls).get(k) is v for k, v in snap.items())
    )


def _exact_ro(*arrays: Any) -> bool:
    """Every array is an exact read-only float64 ``np.ndarray`` (no subclass, no other array-like:
    a stateful or memoryview-backed object cannot be digested and consumed consistently)."""
    import numpy as np  # noqa: PLC0415

    return all(
        type(a) is np.ndarray and not a.flags.writeable and a.dtype == np.float64 for a in arrays
    )


def _canonical(value: Any) -> Any:
    """JSON-ready structure: dataclasses and mappings to dicts, sets to sorted lists."""
    if is_dataclass(value) and not isinstance(value, type):
        return {f.name: _canonical(getattr(value, f.name)) for f in fields(value)}
    if isinstance(value, Mapping):
        return {str(k): _canonical(v) for k, v in value.items()}
    if isinstance(value, frozenset | set):
        return sorted(_canonical(v) for v in value)
    if isinstance(value, list | tuple):
        return [_canonical(v) for v in value]
    return value


def spec_sha256(spec: StoppingModelSpec) -> str:
    """SHA-256 of the canonical JSON of ``spec`` (sorted keys, no whitespace, float ``repr``)."""
    text = json.dumps(
        _canonical(spec), sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False
    )
    return hashlib.sha256(text.encode("ascii")).hexdigest()


V3_GRID_RULE = (
    "the bethe-ionmc-v2 nodes (log grid to 500 MeV/u) + an extension segment (500, 1000] MeV/u "
    "with the same points per decade, starting after the last v2 node"
)


def _bethe_options(source: BetheStoppingSource) -> dict[str, Any]:
    o = source.options
    return {
        "shell": bool(o.shell),
        "barkas": bool(o.barkas),
        "bloch": bool(o.bloch),
        "mott": bool(o.mott),
        "effective_charge": bool(o.effective_charge),
        "effective_charge_model": "barkas-125",
        "ls": str(o.ls),
        "points_per_decade": int(source.points_per_decade),
        "i_value": "material",
        "source_name": str(source.name),
        **({"grid": V3_GRID_RULE} if source.name == BETHE_V3_ID else {}),  # v1/v2 specs unchanged
    }


def _bethe_domain(
    source: BetheStoppingSource, species: tuple[str, ...] = _BETHE_SPECIES
) -> StoppingDomain:
    lo, hi = float(source.e_min_per_u), float(source.e_max_per_u)
    return StoppingDomain(
        frozenset(species),
        _BETHE_MATERIAL_RULE,
        {s: lo for s in species},
        {s: hi for s in species},
    )


def _bethe_spec(
    model_id: str,
    version: str,
    source: BetheStoppingSource,
    decision: str,
    species: tuple[str, ...] = _BETHE_SPECIES,
) -> StoppingModelSpec:
    return StoppingModelSpec(
        model_id,
        version,
        "analytic",
        _bethe_options(source),
        _BETHE_INTERPOLATION,
        _BETHE_RANGE_START,
        (),
        _bethe_domain(source, species),
        decision,
    )


def _registered_bethe(ls: str) -> BetheStoppingSource:
    return BetheStoppingSource(options=BetheOptions(ls=ls))


BETHE_V2_ID = "bethe-ionmc-v2"  # same implementation as v1, wider species domain (0047)


def _registered_bethe_v2() -> BetheStoppingSource:
    """Same numerics as v1; ``name = "bethe-ionmc-v2"`` gives the instance (its spec's
    ``source_name`` and its tables' ``model_id`` metadata) an identity that :func:`spec_of` and
    ``table_model_id`` resolve to v2, not to v1."""
    return BetheStoppingSource(options=BetheOptions(ls="off"), name=BETHE_V2_ID)


BETHE_V3_ID = "bethe-ionmc-v3"  # v2 numerics, every species to 1000 MeV/u (0047 amendment A-7)


def _registered_bethe_v3() -> BetheStoppingSource:
    """The v2 numerics (Sternheimer density effect included) on the v3 grid: the v2 nodes plus an
    extension segment to 1000 MeV/u; ``name = "bethe-ionmc-v3"`` gives the instance its identity."""
    return BetheStoppingSource(
        options=BetheOptions(ls="off"), e_max_per_u=V3_E_MAX_PER_U, name=BETHE_V3_ID
    )


_LS_IDS = {
    "bethe-ionmc-v1": "off",
    "bethe-ionmc-v1+ls-eff": "eff",
    "bethe-ionmc-v1+ls-bare_mixed": "bare_mixed",
}

NIST_MODEL_ID = "nist-pstar-astar-water-2005"
PROGRAM_OF = {"proton": "PSTAR", "alpha": "ASTAR"}
# Expected parsed-content digests (canonical serialisation of stopping_nist.py: per program over
# energy, electronic S and CSDA range) of the two pinned tables; digests only, no table values.
# spec_of recomputes them from the live arrays of an instance (decision 0044 section 2).
NIST_CONTENT_SHA256 = {
    "proton": "e6cb1332843e86f1dc2fb52b3f45976de9f06353d156d5b85197c0a6acd1e435",
    "alpha": "0ec8830790f65f9e29442980c1b70c1b79905af0cc67e660a461b49dc9dc2e68",
}
DATASET_OF = {"proton": "nist-pstar-water-2005", "alpha": "nist-astar-water-2005"}
_E_MIN_PER_U = 1.0
_E_MAX_PER_U_CAP = 500.0  # the NistStarStoppingSource default; the grid ends at the table end below
_POINTS_PER_DECADE = 200
NIST_INTERPOLATION = "log-log on the NIST nodes"
NIST_RANGE_START = "NIST CSDA range at e_min (log-log interpolation)"


def nist_pins() -> tuple[DataPin, ...]:
    """The two construction pins (PSTAR, ASTAR), from the dataset registry (no table values)."""
    return tuple(
        DataPin(
            DATASET_OF[sp],
            DATASETS[DATASET_OF[sp]].sha256,
            None,
            None,
            DATASETS[DATASET_OF[sp]].parser,
            DATASETS[DATASET_OF[sp]].license,
            "construction-permitted",
        )
        for sp in ("proton", "alpha")
    )


def nist_options(source_name: str, ppd: int, content_sha256: Mapping[str, str]) -> dict[str, Any]:
    return {
        "content_sha256": dict(content_sha256),
        "points_per_decade": int(ppd),
        "source_name": source_name,
        "programs": dict(PROGRAM_OF),
        "grid": "e_min_per_u to min(e_max_per_u, table end); log grid",
        "i_value": "table (75 eV); requested I recorded in the table metadata",
    }


def registered_nist_spec() -> StoppingModelSpec:
    """The spec registered as ``nist-pstar-astar-water-2005`` (windows: lower end and the grid cap;
    the upper end of each program is read from its cached table at resolve time)."""
    species = frozenset(PROGRAM_OF)
    return StoppingModelSpec(
        NIST_MODEL_ID,
        "1",
        "tabulated",
        nist_options("nist-star", _POINTS_PER_DECADE, NIST_CONTENT_SHA256),
        NIST_INTERPOLATION,
        NIST_RANGE_START,
        nist_pins(),
        StoppingDomain(
            species,
            MATERIAL_RULE_WATER,
            dict.fromkeys(species, _E_MIN_PER_U),
            dict.fromkeys(species, _E_MAX_PER_U_CAP),
        ),
        "0044",
    )


ICRU_MODEL_ID = "icru90-water-v1"
ICRU_DATASET_ID = "geant4-icru90-stopping-11.4.2"
ICRU_SPECIES = ("proton", "alpha")
ICRU_I_VALUE_EV = 78.0
# Expected parsed-content digest (canonical serialisation of stopping_icru90.py: both projectiles,
# energy per nucleon and electronic S); a digest only, no array values.
ICRU_CONTENT_SHA256 = "e12bdbd66f064d35972df092b332ff5d5d18ed0e21818863a911cf5a6b96442e"
# Digest of the start ranges the instance uses (Icru90WaterSource.start_range_sha256); a digest of
# computed numbers only.
ICRU_START_RANGE_SHA256 = "4dcb13f45f4e80ddcda25d36d14b9076a257eb4cb48647ddb0bae7f087d830de"
# per-species upper window ends [MeV per nucleon]: proton 500 MeV, alpha 250 MeV/u (the alpha array
# ends at 1000 MeV total = 250 MeV/u, decision 0044 Q8; the resolved end is read from the array)
_ICRU_E_MAX_PER_U = {"proton": 500.0, "alpha": 250.0}
MATERIAL_RULE_WATER_I78 = (
    "structural liquid water (composition and density, not the name) and requested I = 78 eV "
    "(any other requested I fails closed)"
)
ICRU_INTERPOLATION = "log-log of S onto 200/decade from 1 MeV/u"
ICRU_RANGE_START = "icru90-integrated-from-lowest-node-v1"


def icru_pins() -> tuple[DataPin, ...]:
    """The single construction pin (the Geant4 ICRU 90 source file), from the dataset registry
    (no table values). The dataset's own role stays ``evaluation``; the per-use role of this model
    is ``construction-permitted`` (licence-role extension of decision 0044 section 1)."""
    ds = DATASETS[ICRU_DATASET_ID]
    return (
        DataPin(
            ICRU_DATASET_ID, ds.sha256, None, None, ds.parser, ds.license, "construction-permitted"
        ),
    )


def icru_options(
    source_name: str, ppd: int, content_sha256: str, start_range_sha256: str
) -> dict[str, Any]:
    return {
        "content_sha256": content_sha256,
        "start_range_sha256": start_range_sha256,
        "points_per_decade": int(ppd),
        "source_name": source_name,
        "arrays": "ICRU 90 liquid water electronic S; alpha energy is total, converted to MeV/u",
        "grid": "1 MeV/u to min(e_max_per_u, array end); log grid",
        "i_value": "78 eV required: any other requested water I fails closed",
    }


def registered_icru_spec() -> StoppingModelSpec:
    """The spec registered as ``icru90-water-v1`` (windows: lower end 1 MeV/u and the per-species
    upper ends; the upper end of each array is checked at resolve time)."""
    species = frozenset(ICRU_SPECIES)
    return StoppingModelSpec(
        ICRU_MODEL_ID,
        "1",
        "tabulated",
        icru_options("icru90", _POINTS_PER_DECADE, ICRU_CONTENT_SHA256, ICRU_START_RANGE_SHA256),
        ICRU_INTERPOLATION,
        ICRU_RANGE_START,
        icru_pins(),
        StoppingDomain(
            species,
            MATERIAL_RULE_WATER_I78,
            dict.fromkeys(species, _E_MIN_PER_U),
            dict(_ICRU_E_MAX_PER_U),
        ),
        "0044",
    )


_BETHE_SNAP = snapshot(BetheStoppingSource)
_NISTSTAR_SNAP = snapshot(NistStarStoppingSource)

_REGISTRY: dict[str, StoppingModelSpec] = {
    **{mid: _bethe_spec(mid, "1", _registered_bethe(ls), "0044") for mid, ls in _LS_IDS.items()},
    BETHE_V2_ID: _bethe_spec(BETHE_V2_ID, "2", _registered_bethe_v2(), "0047", _BETHE_V2_SPECIES),
    BETHE_V3_ID: _bethe_spec(BETHE_V3_ID, "3", _registered_bethe_v3(), "0047", _BETHE_V2_SPECIES),
    NIST_MODEL_ID: registered_nist_spec(),
    ICRU_MODEL_ID: registered_icru_spec(),
}
STOPPING_MODELS: Mapping[str, StoppingModelSpec] = MappingProxyType(_REGISTRY)
# constructors of the registered models that are not one of the Bethe variants (empty in src; the
# test hook below is the only writer)
_FACTORIES: dict[str, Callable[[], StoppingSource]] = {}


def resolve(model_id: str, *, cache_dir: str | None = None) -> StoppingSource:
    """Return the source of the registered ``model_id``; an unknown id raises ``ValueError``.

    ``cache_dir`` is for tabulated models (the NIST model of S3, the ICRU 90 model of S4); the
    analytic models read no data. A missing or corrupt cache object raises (``FileNotFoundError``,
    ``IntegrityError``, ``ValueError``), never a fallback.
    """
    if model_id not in STOPPING_MODELS:  # the module-level mapping, looked up at call time
        raise ValueError(
            f"unknown stopping model id {model_id!r}; registered: {sorted(STOPPING_MODELS)}"
        )
    spec = STOPPING_MODELS[model_id]
    for pin in spec.data:  # row ROLE-1: only construction-permitted data can build a source
        if pin.use_role != "construction-permitted":
            raise ValueError(
                f"stopping model {model_id!r} cannot be resolved: its data pin "
                f"{pin.dataset_id!r} has use_role {pin.use_role!r}, not 'construction-permitted'"
            )
    if model_id == NIST_MODEL_ID:  # reads the verified cache; never downloads (row DOM-6)
        from ionmc.physics.stopping_nist import load_nist_model  # noqa: PLC0415

        return load_nist_model(cache_dir)
    if model_id == ICRU_MODEL_ID:  # reads the verified cache; never downloads (row DOM-6)
        from ionmc.physics.stopping_icru90 import load_icru90_model  # noqa: PLC0415

        return load_icru90_model(cache_dir)
    if model_id in _FACTORIES:
        return _FACTORIES[model_id]()
    if model_id == BETHE_V2_ID:
        return _registered_bethe_v2()
    if model_id == BETHE_V3_ID:
        return _registered_bethe_v3()
    if model_id not in _LS_IDS:
        raise ValueError(f"stopping model {model_id!r} is registered without a constructor")
    return _registered_bethe(_LS_IDS[model_id])


@contextmanager
def register_test_model(
    spec: StoppingModelSpec, factory: Callable[[], StoppingSource]
) -> Iterator[StoppingModelSpec]:
    """TEST ONLY: register ``spec`` and its constructor ``factory`` for the duration of a ``with``.

    Extends the registry (``STOPPING_MODELS``, the ``resolve`` constructor map and an
    ``unvalidated`` record in ``STOPPING_EVIDENCE``) and restores all three on exit, also on an
    exception. This is the hook of the consumer-consistency rows (plan v3-013 A.2); it is never
    used in ``src`` and a model registered through it is not part of the library. It refuses an id
    that does not start with ``"test-"``, an id already registered and a spec whose ``spec_sha256``
    equals a registered one, and a spec with data pins (a test model has none).
    """
    from ionmc.physics import stopping_evidence as ev  # noqa: PLC0415

    mid = spec.model_id
    if not mid.startswith("test-"):
        raise ValueError(f"a test model id must start with 'test-', got {mid!r}")
    if mid in _REGISTRY or mid in _FACTORIES:
        raise ValueError(f"stopping model id {mid!r} is already registered")
    if spec.data:
        raise ValueError("a test model cannot declare data pins")
    digest = spec_sha256(spec)
    if any(spec_sha256(s) == digest for s in _REGISTRY.values()):
        raise ValueError(f"spec_sha256 of {mid!r} equals a registered model's")
    _REGISTRY[mid] = spec
    _FACTORIES[mid] = factory
    ev.add_test_record(
        ev.EvidenceRecord(digest, "unvalidated", None, "test-only registration", None)
    )
    try:
        yield spec
    finally:
        _REGISTRY.pop(mid, None)
        _FACTORIES.pop(mid, None)
        ev.remove_test_record(digest)


def _nist_star_instance_spec(source: NistStarStoppingSource) -> StoppingModelSpec:
    """Spec of a directly constructed ``NistStarStoppingSource``, built from its instance fields.

    One program is not the combined model ``nist-pstar-astar-water-2005`` (that is
    :class:`~ionmc.physics.stopping_nist.NistStarCombinedSource`), so it is always reported as
    ``unregistered`` with ``data = ()`` (no registered pins, so ``data_used`` stays empty).
    """
    program = str(source.star_table.program)
    species = {"PSTAR": "proton", "ASTAR": "alpha"}.get(program)
    members = frozenset() if species is None else frozenset({species})
    lo, hi = float(source.e_min_per_u), float(source.e_max_per_u)
    return StoppingModelSpec(
        UNREGISTERED_ID,
        "1",
        "tabulated",
        {
            "points_per_decade": int(source.points_per_decade),
            "source_name": str(source.name),
            "program": program,
            "table_dataset_id": source.star_table.dataset_id,
            "i_value": "table (75 eV)",
        },
        "log-log interpolation of S onto the grid; range from the table CSDA range at e_min",
        "table CSDA range at e_min (log-log interpolation)",
        (),
        StoppingDomain(
            members,
            MATERIAL_RULE_WATER,
            {s: lo for s in members},
            {s: hi for s in members},
        ),
        "user",
    )


def _structure(spec: StoppingModelSpec) -> tuple[Any, ...]:
    """The fields that define a model apart from its name, version and decision."""
    return (
        spec.kind,
        _canonical(spec.options),
        spec.interpolation,
        spec.range_start,
        _canonical(spec.data),
        _canonical(spec.domain),
    )


def _exact_types(obj: Any, spec: Mapping[str, type]) -> bool:
    """Every named attribute of ``obj`` has exactly the given primitive type (``bool`` is not an
    ``int``, no numpy scalar, no subclass); checked before any value is normalised."""
    return all(type(getattr(obj, name)) is tp for name, tp in spec.items())


_SETTINGS = {"e_min_per_u": float, "e_max_per_u": float, "points_per_decade": int, "name": str}
_BETHE_FIELDS = {
    "shell": bool,
    "barkas": bool,
    "bloch": bool,
    "mott": bool,
    "effective_charge": bool,
    "ls": str,
}


def _bethe_exact(source: Any) -> bool:
    return (
        type(source.options) is BetheOptions
        and _exact_types(source.options, _BETHE_FIELDS)
        and _exact_types(source, _SETTINGS)
    )


def _tabulated_exact(inner: Any) -> bool:
    meta = inner.metadata
    return (
        _exact_types(inner, {**_SETTINGS, "start_range_id": str, "material_rule": str})
        and type(meta) is dict
        and all(type(meta.get(k)) is str for k in ("model_id", "version"))
        and all(type(meta.get(k, "")) is str for k in ("dataset_id", "dataset_sha256", "decision"))
    )


def _nist_provider_exact(table: Any) -> bool:
    """The table provider of a NIST program is exactly a ``StarTable`` (frozen, slotted) holding
    exact read-only float64 arrays; any look-alike (stateful or not) is not trusted."""
    from ionmc.data.nist_star import StarTable  # noqa: PLC0415

    return (
        type(table) is StarTable
        and _exact_ro(table.energy_mev, table.s_electronic, table.csda_range)
        and all(
            type(getattr(table, k)) in (str, type(None))
            for k in ("program", "dataset_id", "sha256")
        )
    )


def _icru_arrays_trusted(source: Any) -> bool:
    """The consumed arrays of both inner sources and of their start rules are exact read-only
    ndarrays, and each start rule holds the same values as its inner source's arrays."""
    for name, inner in (("proton", source.proton), ("alpha", source.alpha)):
        if type(inner._arrays) is not dict or set(inner._arrays) != {name}:
            return False
        pair = inner._arrays[name]
        if type(pair) is not tuple or len(pair) != 2:
            return False
        e, s = pair
        st = inner.start_range
        if not _exact_ro(e, s, st._e_u, st._s):
            return False
        if st._e_u.tobytes() != e.tobytes() or st._s.tobytes() != s.tobytes():
            return False
    return True


def spec_of(source: StoppingSource) -> tuple[str, StoppingModelSpec]:
    """Identify ``source`` from its instance fields (decision 0044 section 2).

    An exact structural match with a registered spec (class, every option, grid bounds and
    density, start-range rule, data pins) yields ``(model_id, spec)``; any other supported source
    yields ``("unregistered", spec built from the instance)`` with ``decision = "user"``. A source
    type without support raises ``TypeError`` (fail closed). The identification is purely
    structural: the z = 1 no-op of the Lindhard-Sorensen variants is handled by the effective id
    of the selection layer, not here.
    """
    if type(source) is NistStarStoppingSource:
        return UNREGISTERED_ID, _nist_star_instance_spec(source)
    from ionmc.physics.stopping_icru90 import Icru90WaterSource  # noqa: PLC0415
    from ionmc.physics.stopping_nist import NistStarCombinedSource  # noqa: PLC0415
    from ionmc.physics.stopping_tabulated import (  # noqa: PLC0415
        _SNAP as _TAB_SNAP,
    )
    from ionmc.physics.stopping_tabulated import TabulatedStoppingSource  # noqa: PLC0415

    # Trust is decided here, from exact types read as plain attributes; no method of the source is
    # consulted (a subclass can override any of them).
    if isinstance(source, Icru90WaterSource):
        from ionmc.physics import stopping_icru90 as icru  # noqa: PLC0415

        candidate = Icru90WaterSource.instance_spec(source)
        trusted = (
            _pristine(source, Icru90WaterSource, icru._SNAP)
            and _pristine(source.proton, TabulatedStoppingSource, _TAB_SNAP)
            and _pristine(source.alpha, TabulatedStoppingSource, _TAB_SNAP)
            and _pristine(source.proton.start_range, icru._IcruStartRange, icru._START_SNAP)
            and _pristine(source.alpha.start_range, icru._IcruStartRange, icru._START_SNAP)
            and _icru_arrays_trusted(source)
            and type(source.name) is str
            and type(source.cache_dir) is str
            and _tabulated_exact(source.proton)
            and _tabulated_exact(source.alpha)
        )
        if trusted and _structure(STOPPING_MODELS[ICRU_MODEL_ID]) == _structure(candidate):
            return ICRU_MODEL_ID, STOPPING_MODELS[ICRU_MODEL_ID]
        return UNREGISTERED_ID, replace(
            candidate,
            model_id=UNREGISTERED_ID,
            decision="user",
            data=() if not trusted else candidate.data,
        )
    if isinstance(source, NistStarCombinedSource):
        candidate = NistStarCombinedSource.instance_spec(source)
        from ionmc.physics import stopping_nist as nist  # noqa: PLC0415

        trusted = (
            _pristine(source, NistStarCombinedSource, nist._SNAP)
            and _pristine(source.pstar, NistStarStoppingSource, _NISTSTAR_SNAP)
            and _pristine(source.astar, NistStarStoppingSource, _NISTSTAR_SNAP)
            and _nist_provider_exact(source.pstar.star_table)
            and _nist_provider_exact(source.astar.star_table)
            and type(source.name) is str
            and type(source.cache_dir) is str
            and _exact_types(source.pstar, _SETTINGS)
            and _exact_types(source.astar, _SETTINGS)
        )
        if trusted and _structure(STOPPING_MODELS[NIST_MODEL_ID]) == _structure(candidate):
            return NIST_MODEL_ID, STOPPING_MODELS[NIST_MODEL_ID]
        return UNREGISTERED_ID, replace(
            candidate,
            model_id=UNREGISTERED_ID,
            decision="user",
            data=() if not trusted else candidate.data,
        )

    if isinstance(source, TabulatedStoppingSource):  # structural match, content digest included
        candidate = source.instance_spec()
        for model_id, spec in STOPPING_MODELS.items():
            if (
                _pristine(source, TabulatedStoppingSource, _TAB_SNAP) and _tabulated_exact(source)
            ) and _structure(spec) == _structure(candidate):
                return model_id, spec
        return UNREGISTERED_ID, replace(candidate, model_id=UNREGISTERED_ID, decision="user")
    if type(source) is not BetheStoppingSource:
        hook = getattr(source, "stopping_spec", None)
        if callable(hook):  # the one documented hook: a source declares itself (decision "user")
            declared = hook()
            if not isinstance(declared, StoppingModelSpec):
                raise TypeError(
                    f"{type(source).__name__}.stopping_spec() must return a StoppingModelSpec, "
                    f"got {type(declared).__name__}"
                )
            if declared.data:
                raise ValueError(
                    f"{type(source).__name__}.stopping_spec() must declare data=() (a user source "
                    "has no registered data pins)"
                )
            return UNREGISTERED_ID, replace(declared, model_id=UNREGISTERED_ID, decision="user")
        raise TypeError(
            "spec_of supports BetheStoppingSource and NistStarStoppingSource only in this step, "
            f"and a source that declares itself by a stopping_spec() method; got "
            f"{type(source).__module__}.{type(source).__qualname__}"
        )
    candidate = _bethe_spec(UNREGISTERED_ID, "1", source, "user")
    if candidate.options["source_name"] in (BETHE_V2_ID, BETHE_V3_ID):  # the identity field selects
        candidate = replace(  # the v2 / v3 domain (species set; v3 also the 1000 MeV/u window)
            candidate, domain=STOPPING_MODELS[candidate.options["source_name"]].domain
        )
    if _pristine(source, BetheStoppingSource, _BETHE_SNAP) and _bethe_exact(source):
        for model_id, spec in STOPPING_MODELS.items():
            if _structure(spec) == _structure(candidate):
                return model_id, spec
    return UNREGISTERED_ID, candidate
