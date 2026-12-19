"""Loader of the derived nuclear-ion table (decision 0047 section 12; V3-009 step S2c).

``NuclearIonTable.load(table_id, cache_dir)`` reads ``<cache>/derived/nuclear-ion-<id>.npz`` and
``.json`` (``np.load(allow_pickle=False)``), re-hashes the npz against ``npz_sha256``, checks that
every source pin equals the registry pin, that the id is the sha256 of the canonical sidecar
without its id, that the qualification array equals the sidecar flags and that every flag is
true.  Failures use the exception classes of :mod:`ionmc.nuclear.tables` (missing, stale, pin,
unqualified), and refuse a table of another format (schema/builder version) or one that lacks
``sigma_eff_mb`` or ``rate_definition``.

Interpolation between nodes is linear in ln(E/A).  The interaction rate ``sigma_rate`` is
``(1 - w) sigma_eff,k + w sigma_eff,k+1`` (the dropped share is excluded, not redistributed).
Off-grid events use stochastic node interpolation weighted by the bracket rates: the upper node is
drawn with probability ``w sigma_eff,k+1 / sigma_rate`` (a zero-rate node is never selected),
and the channel and the partition candidate are drawn from that SAME node (``sample_event_channel``;
transport never calls it at zero rate, it raises).  Not a clinical claim.
"""

from __future__ import annotations

import hashlib
import io
import json
from collections.abc import Mapping
from pathlib import Path
from types import MappingProxyType
from typing import Any

import numpy as np
from numpy.typing import NDArray

from ionmc._frozen import freeze_array, freeze_json
from ionmc.data import cache
from ionmc.data.registry import DATASETS
from ionmc.errors import UnsupportedCombinationError
from ionmc.nuclear.build import table_id as compute_table_id
from ionmc.nuclear.ion_build import BUILDER_VERSION, QUALIFICATION_FIELDS, SCHEMA, SOURCE_IDS
from ionmc.nuclear.ion_calibration import NDZ
from ionmc.nuclear.ion_partition import N_CAND
from ionmc.nuclear.tables import (
    NuclearTableMissingError,
    NuclearTablePinError,
    NuclearTableStaleError,
    NuclearTableUnqualifiedError,
)

ARRAY_SCHEMA: Mapping[str, tuple[tuple[int | str, ...], str]] = MappingProxyType(
    {
        "grid_e_per_u": (("G",), "float64"),
        "sigma_r_mb": (("P", "T", "G"), "float64"),
        "dropped_sigma_mb": (("P", "T", "G"), "float64"),
        "unregistered_dropped_mb": (("P", "T", "G"), "float64"),
        "partition_excluded_mb": (("P", "T", "G"), "float64"),
        "sigma_eff_mb": (("P", "T", "G"), "float64"),
        "n_r": (("P", "T", "G"), "float64"),
        "chan_za": (("P", "C", 2), "int16"),
        "chan_origin": (("P", "C", 2), "int16"),
        "chan_sigma_mb": (("P", "T", "G", "C"), "float64"),
        "chan_cdf": (("P", "T", "G", "C"), "float64"),
        "part_counts": (("P", "T", "G", "C", N_CAND, 6), "int16"),
        "part_w": (("P", "T", "G", "C", N_CAND), "float64"),
        "calib_factor": (("P", "T", NDZ), "float64"),
        "z1_grid": (("Z",), "float64"),
        "z1_sigma_r_mb": ((3, "T", "Z"), "float64"),
        "qualification": ((len(QUALIFICATION_FIELDS),), "int8"),
    }
)
"""Canonical array schema of a nuclear-ion table: name -> (shape rule, dtype).  Symbols: P
projectiles, T elements, G energy nodes, C channels, Z the Z = 1 grid; every name is required and
no other name is allowed."""


def _validate_arrays(table_id: str, info: dict[str, Any], arrays: dict[str, NDArray[Any]]) -> None:
    """Loader invariants (refuse a malformed bundle, ``NuclearTableStaleError``): the exact array
    manifest (names, shapes, dtypes), finiteness, monotone channel CDFs ending at 1, partition
    weights summing to 1 for every live channel, every candidate conserving Z and A,
    ``sigma_eff`` = the retained channel sum and ``<= sigma_r``, qualification flags exactly 0/1."""

    def bad(msg: str) -> NuclearTableStaleError:
        return NuclearTableStaleError(f"nuclear-ion table {table_id}: {msg}")

    # a legacy (verification-only) builder-3/4 table predates the A-7(ii) exclusion array
    legacy = info.get("builder_version") != BUILDER_VERSION
    schema = {
        k: v for k, v in ARRAY_SCHEMA.items() if not (legacy and k == "partition_excluded_mb")
    }
    if set(arrays) != set(schema):
        diff = sorted(set(arrays) ^ set(schema))
        raise bad(f"array names differ from the canonical schema ({diff})")
    dims = {
        "P": len(info["projectiles"]),
        "T": len(info["elements"]),
        "G": arrays["grid_e_per_u"].shape[0],
        "C": arrays["chan_za"].shape[1] if arrays["chan_za"].ndim == 3 else -1,
        "Z": arrays["z1_grid"].shape[0],
    }
    for name, (rule, dtype) in schema.items():
        want = tuple(dims[d] if isinstance(d, str) else d for d in rule)
        if arrays[name].shape != want or str(arrays[name].dtype) != dtype:
            got = f"{arrays[name].shape}/{arrays[name].dtype}"
            raise bad(f"array {name}: {got} != canonical {want}/{dtype}")
    man = info.get("npz_arrays")
    if not isinstance(man, dict) or set(man) != set(schema):
        raise bad("the sidecar manifest npz_arrays differs from the canonical array set")
    for name, (shape, dtype) in man.items():
        a = arrays[name]
        if list(a.shape) != list(shape) or str(a.dtype) != dtype:
            raise bad(f"array {name}: shape/dtype {a.shape}/{a.dtype} differ from the manifest")
        if a.dtype.kind == "f" and not np.all(np.isfinite(a)):
            raise bad(f"array {name} is not finite")
    q = arrays["qualification"]
    if q.dtype.kind not in "iu" or not np.all((q == 0) | (q == 1)):
        raise bad("qualification flags must be integers 0 or 1")
    if not np.all(q == 1):
        raise NuclearTableUnqualifiedError(f"nuclear-ion table {table_id} is not qualified")
    sig, eff, srr = arrays["chan_sigma_mb"], arrays["sigma_eff_mb"], arrays["sigma_r_mb"]
    cdf, w = arrays["chan_cdf"], arrays["part_w"]
    scale = max(float(np.max(srr)), 1e-300)
    if np.any(sig < 0.0) or np.any(eff < 0.0):
        raise bad("negative cross section")
    if np.max(np.abs(sig.sum(axis=-1) - eff)) > 1e-12 * scale:
        raise bad("sigma_eff differs from the sum of the retained channels")
    if np.any(eff > srr * (1.0 + 1e-12) + 1e-300):
        raise bad("sigma_eff exceeds sigma_r")
    ex = arrays.get("partition_excluded_mb", np.zeros_like(srr))
    drp, unr = arrays["dropped_sigma_mb"], arrays["unregistered_dropped_mb"]
    if np.any(ex < 0.0) or np.any(drp < unr + ex - 1e-12 * scale):
        raise bad("partition_excluded_mb is negative or exceeds the dropped share (A-7(ii))")
    pos = srr > 0.0
    if np.any(pos & (np.abs(srr - drp - eff) > 1e-12 * scale)):
        raise bad("sigma_eff differs from sigma_r - dropped_sigma_mb (A-7(ii) exclusion)")
    rec = info.get("partition_exclusion")
    want_frac = float(np.max(np.where(pos, ex / np.where(pos, srr, 1.0), 0.0)))
    if not legacy and (
        not isinstance(rec, dict)
        or abs(float(rec.get("excluded_sum_mb", -1.0)) - float(ex.sum())) > 1e-12 * scale
        or abs(float(rec.get("max_excluded_fraction", -1.0)) - want_frac) > 1e-12
    ):
        raise bad("partition_excluded_mb differs from the sidecar partition_exclusion record")
    if np.any(np.diff(cdf, axis=-1) < -1e-15):
        raise bad("a channel CDF is not monotone non-decreasing")
    last = cdf[..., -1]
    zero_row = np.all(cdf == 0.0, axis=-1)
    live_rows = eff > 0.0
    derived = np.cumsum(sig, axis=-1) / np.where(live_rows, eff, 1.0)[..., None]
    if np.any(live_rows[..., None] & (np.abs(cdf - derived) > 1e-12)):
        raise bad("chan_cdf inconsistent with chan_sigma_mb (cumsum / sigma_eff)")
    off = np.abs(last - 1.0) > 1e-12
    if np.any((eff > 0.0) & off) or np.any((eff <= 0.0) & ~zero_row & off):
        raise bad("a CDF row does not end at 1")
    live = sig > 0.0  # [P, T, G, C]
    if np.any(live & (np.abs(w.sum(axis=-1) - 1.0) > 1e-12)):
        raise bad("partition weights of a live channel do not sum to 1")
    if np.any(w < 0.0) or np.any(w > 1.0 + 1e-12):
        raise bad("partition weights outside [0, 1]")
    pz = np.array([p[0] for p in info["projectiles"]], dtype=np.int64)[:, None, None, None, None]
    pa = np.array([p[1] for p in info["projectiles"]], dtype=np.int64)[:, None, None, None, None]
    za = arrays["chan_za"].astype(np.int64)[:, None, None, :, :]
    cc = arrays["part_counts"].astype(np.int64)
    z_out = cc[..., 1] + cc[..., 2] + cc[..., 3] + 2 * cc[..., 4] + 2 * cc[..., 5]
    a_out = (
        cc[..., 0] + cc[..., 1] + 2 * cc[..., 2] + 3 * cc[..., 3] + 3 * cc[..., 4] + 4 * cc[..., 5]
    )
    if np.any(cc < 0):  # a signed null transformation would pass the algebra below
        raise bad("a partition multiplicity is negative")
    ok = (pz == za[..., 0][..., None] + z_out) & (pa == za[..., 1][..., None] + a_out)
    if not np.all(ok[live[..., None] & (w > 0.0)]):
        raise bad("a partition candidate does not conserve Z and A")


def _assert_registered_channels(
    table_id: str, info: dict[str, Any], arrays: dict[str, NDArray[Any]]
) -> None:
    """Every channel with a nonzero cross section is a registered nuclide (or the full
    disintegration marker); an unregistered channel makes the table stale."""
    from ionmc.nuclear.ion_build import registered_nuclides  # noqa: PLC0415

    reg = registered_nuclides()
    if "unregistered_dropped_mb" not in arrays or "unregistered_dropped" not in info:
        raise NuclearTableStaleError(f"nuclear-ion table {table_id}: no unregistered-drop record")
    live = np.any(arrays["chan_sigma_mb"] > 0.0, axis=(1, 2))  # [P, C]
    for ip, ic_ in zip(*np.nonzero(live), strict=True):
        za = arrays["chan_za"][ip, ic_]
        if (int(za[0]), int(za[1])) not in reg:
            raise NuclearTableStaleError(
                f"nuclear-ion table {table_id}: channel ({int(za[0])},{int(za[1])}) is not in "
                "the species registry"
            )


def _check_source_records(table_id: str, sources: Any) -> None:
    """The sidecar must carry exactly the canonical source set, each with string version, role
    and a 64-hex sha256 (the pin comparison itself follows in the loader)."""

    def bad(msg: str) -> NuclearTableStaleError:
        return NuclearTableStaleError(f"nuclear-ion table {table_id}: {msg}")

    if not isinstance(sources, dict):
        raise bad("sources record missing or not a mapping")
    missing = [s for s in SOURCE_IDS if s not in sources]
    if missing:
        raise bad(f"sources missing required id(s) {missing}")
    extra = sorted(str(s) for s in sources if s not in SOURCE_IDS)
    if extra:
        raise bad(f"sources has unknown id(s) {extra}")
    for sid in SOURCE_IDS:
        rec = sources[sid]
        if not isinstance(rec, dict) or set(rec) != {"sha256", "version", "role"}:
            raise bad(f"source {sid} record must have exactly sha256, version, role")
        sha = rec["sha256"]
        if not (
            isinstance(sha, str) and len(sha) == 64 and all(c in "0123456789abcdef" for c in sha)
        ):
            raise bad(f"source {sid} sha256 is not a 64-hex string")
        for k in ("version", "role"):
            if not (isinstance(rec[k], str) and rec[k]):
                raise bad(f"source {sid} {k} is not a non-empty string")


class NuclearIonTable:
    """A loaded, verified, frozen nuclear-ion table."""

    def __init__(self, info: dict[str, Any], arrays: dict[str, NDArray[Any]], npz_path: Path):
        self.info = freeze_json(info)
        self.arrays = arrays
        self.npz_path = npz_path
        self.table_id: str = info["table_id"]
        self.projectiles = [tuple(p) for p in info["projectiles"]]
        self.elements = [e["symbol"] for e in info["elements"]]

    @classmethod
    def load(
        cls,
        table_id: str,
        cache_dir: str | Path | None = None,
        *,
        legacy_builders: tuple[str, ...] = (),
        allow_a12_candidate: bool = False,
    ) -> NuclearIonTable:
        """Load a qualified table.  ``legacy_builders`` (default empty: a table of another builder
        version is stale) names builder versions accepted READ-ONLY; it exists only for the
        verification of the sealed campaign-1 records (decision 0047 A-7, ``validate(...,
        purpose="verify-sealed")``) and is never passed by transport.  A table whose sidecar
        carries ``a12_candidate`` (plan v3-009 A-12 candidate table K) is refused unless
        ``allow_a12_candidate=True``; transport and the default loader paths never pass it."""
        cdir = cache.resolve_cache_dir(cache_dir)
        npz_path = cdir / "derived" / f"nuclear-ion-{table_id}.npz"
        json_path = npz_path.with_suffix(".json")
        if not npz_path.is_file() or not json_path.is_file():
            raise NuclearTableMissingError(f"nuclear-ion table {table_id} is not in {cdir}")
        raw = npz_path.read_bytes()
        info = json.loads(json_path.read_text(encoding="utf-8"))
        if info.get("a12_candidate", False) is not False and not allow_a12_candidate:
            raise NuclearTableStaleError(
                f"nuclear-ion table {table_id} is an A-12 candidate table (a12_candidate): "
                "refused without the explicit allow_a12_candidate opt-in"
            )
        if hashlib.sha256(raw).hexdigest() != info.get("npz_sha256"):
            raise NuclearTableStaleError(f"nuclear-ion table {table_id}: npz bytes changed (stale)")
        _check_source_records(table_id, info.get("sources"))
        for sid, rec in info["sources"].items():
            pin = DATASETS.get(sid)
            if pin is None or pin.sha256 != rec["sha256"]:
                raise NuclearTablePinError(f"nuclear-ion table {table_id}: source {sid} pin")
            for fld in ("version", "role"):  # the builder writes these from DATASETS[sid]
                if rec[fld] != getattr(pin, fld):
                    raise NuclearTableStaleError(
                        f"nuclear-ion table {table_id}: source {sid} {fld} differs from registry"
                    )
        if info.get("schema") != SCHEMA or info.get("builder_version") not in (
            BUILDER_VERSION,
            *legacy_builders,
        ):
            raise NuclearTableStaleError(
                f"nuclear-ion table {table_id}: format mismatch (schema {info.get('schema')!r}, "
                f"builder {info.get('builder_version')!r}; expected {SCHEMA!r}, "
                f"{BUILDER_VERSION!r})"
            )
        if "rate_definition" not in info:
            raise NuclearTableStaleError(f"nuclear-ion table {table_id}: no rate_definition")
        if info.get("table_id") != table_id or compute_table_id(info) != table_id:
            raise NuclearTableStaleError(f"nuclear-ion table {table_id}: id not reproduced")
        with np.load(io.BytesIO(raw), allow_pickle=False) as z:
            arrays = {k: freeze_array(z[k], z[k].dtype, k) for k in z.files}
        if "sigma_eff_mb" not in arrays:
            raise NuclearTableStaleError(f"nuclear-ion table {table_id}: lacks sigma_eff_mb")
        _validate_arrays(table_id, info, arrays)
        _assert_registered_channels(table_id, info, arrays)
        flags = [bool(x) for x in arrays["qualification"]]
        if flags != [bool(info["qualification"][k]) for k in QUALIFICATION_FIELDS]:
            raise NuclearTableStaleError(f"nuclear-ion table {table_id}: flags differ (stale)")
        failed = [k for k, v in zip(QUALIFICATION_FIELDS, flags, strict=True) if not v]
        if failed:
            raise NuclearTableUnqualifiedError(
                f"nuclear-ion table {table_id} is not qualified: failed flags {failed}"
            )
        return cls(info, arrays, npz_path)

    # -- indexing and interpolation ---------------------------------------------------------
    def _ix(self, zp: int, ap: int, element: str) -> tuple[int, int]:
        try:
            return self.projectiles.index((zp, ap)), self.elements.index(element)
        except ValueError:
            raise UnsupportedCombinationError(
                f"nuclear-ion table: ({zp},{ap}) on {element} is not tabulated"
            ) from None

    def _node(self, e: float) -> tuple[int, float]:
        g = self.arrays["grid_e_per_u"]
        if not g[0] <= e <= g[-1]:
            raise UnsupportedCombinationError(f"E/A {e} outside the table grid {g[0]}..{g[-1]}")
        i = min(int(np.searchsorted(g, e, side="right")) - 1, g.size - 2)
        return i, float(np.log(e / g[i]) / np.log(g[i + 1] / g[i]))

    def _lerp(self, name: str, p: int, t: int, e: float) -> float:
        i, w = self._node(e)
        s = self.arrays[name][p, t]
        return float((1.0 - w) * s[i] + w * s[i + 1])

    def sigma_r(self, zp: int, ap: int, element: str, e_per_u: float) -> float:
        """Tripathi total reaction cross section [mb], linear in ln E/A between nodes."""
        return self._lerp("sigma_r_mb", *self._ix(zp, ap, element), e_per_u)

    def sigma_rate(self, zp: int, ap: int, element: str, e_per_u: float) -> float:
        """Interaction-rate cross section [mb] used by transport: ``sigma_eff = sigma_r - dropped``
        (retained channels; the dropped share is excluded, not redistributed)."""
        return self._lerp("sigma_eff_mb", *self._ix(zp, ap, element), e_per_u)

    def sample_event_channel(
        self,
        zp: int,
        ap: int,
        element: str,
        e_per_u: float,
        u_node: float,
        u_channel: float,
        u_partition: float,
    ) -> tuple[int, tuple[int, int], tuple[int, ...]]:
        """One interaction: draw the node (rate-weighted: the upper node with probability
        ``w sigma_eff,k+1 / sigma_rate`` (``sigma_rate = (1 - w) sigma_eff,k + w sigma_eff,k+1``),
        else the lower), then the channel from that node's CDF and the partition candidate from
        the same node.  Returns ``(node, (Z_F, A_F), (n, p, d, t, 3He, alpha))``.  A drawn channel
        must carry weights summing to 1 (``NuclearTableStaleError`` otherwise).  A zero-rate node
        is never selected; at zero interpolated rate this raises (transport never calls it
        there)."""
        p, t = self._ix(zp, ap, element)
        i, w = self._node(e_per_u)
        s = self.arrays["sigma_eff_mb"][p, t]
        lo, hi = (1.0 - w) * float(s[i]), w * float(s[i + 1])
        if lo + hi <= 0.0:
            raise UnsupportedCombinationError(
                "sample_event_channel called at zero interaction rate"
            )
        node = i + 1 if u_node * (lo + hi) < hi else i
        cdf = self.arrays["chan_cdf"][p, t, node]
        k = min(int(np.searchsorted(cdf, u_channel, side="right")), cdf.size - 1)
        wt = self.arrays["part_w"][p, t, node, k]
        if abs(float(wt.sum()) - 1.0) > 1e-12:
            raise NuclearTableStaleError(
                f"nuclear-ion table {self.table_id}: drawn channel {k} has no partition weights"
            )
        j = min(int(np.searchsorted(np.cumsum(wt), u_partition, side="right")), wt.size - 1)
        za = self.arrays["chan_za"][p, k]
        counts = tuple(int(x) for x in self.arrays["part_counts"][p, t, node, k, j])
        return node, (int(za[0]), int(za[1])), counts

    def z1_sigma_r(self, species: str, element: str, e_per_u: float) -> float:
        """sigma_R [mb] estimate of an EM-only Z = 1 secondary (proton, deuteron, triton), linear in
        ln(E/A) between nodes;
        ``kappa_z1`` is NOT applied."""
        s = ("proton", "deuteron", "triton").index(species)
        t = self.elements.index(element)
        g = self.arrays["z1_grid"]
        if not g[0] <= e_per_u <= g[-1]:
            raise UnsupportedCombinationError(f"E/A {e_per_u} outside the Z = 1 grid")
        # linear in ln(E/A), like every other accessor
        return float(np.interp(np.log(e_per_u), np.log(g), self.arrays["z1_sigma_r_mb"][s, t]))
