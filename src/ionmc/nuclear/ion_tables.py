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
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray

from ionmc._frozen import freeze_array, freeze_json
from ionmc.data import cache
from ionmc.data.registry import DATASETS
from ionmc.errors import UnsupportedCombinationError
from ionmc.nuclear.build import table_id as compute_table_id
from ionmc.nuclear.ion_build import BUILDER_VERSION, QUALIFICATION_FIELDS, SCHEMA
from ionmc.nuclear.tables import (
    NuclearTableMissingError,
    NuclearTablePinError,
    NuclearTableStaleError,
    NuclearTableUnqualifiedError,
)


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
    def load(cls, table_id: str, cache_dir: str | Path | None = None) -> NuclearIonTable:
        cdir = cache.resolve_cache_dir(cache_dir)
        npz_path = cdir / "derived" / f"nuclear-ion-{table_id}.npz"
        json_path = npz_path.with_suffix(".json")
        if not npz_path.is_file() or not json_path.is_file():
            raise NuclearTableMissingError(f"nuclear-ion table {table_id} is not in {cdir}")
        raw = npz_path.read_bytes()
        info = json.loads(json_path.read_text(encoding="utf-8"))
        if hashlib.sha256(raw).hexdigest() != info.get("npz_sha256"):
            raise NuclearTableStaleError(f"nuclear-ion table {table_id}: npz bytes changed (stale)")
        for sid, rec in info["sources"].items():
            pin = DATASETS.get(sid)
            if pin is None or pin.sha256 != rec["sha256"]:
                raise NuclearTablePinError(f"nuclear-ion table {table_id}: source {sid} pin")
        if info.get("schema") != SCHEMA or info.get("builder_version") != BUILDER_VERSION:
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
        """sigma_R [mb] estimate of an EM-only Z = 1 secondary (proton, deuteron, triton);
        ``kappa_z1`` is NOT applied."""
        s = ("proton", "deuteron", "triton").index(species)
        t = self.elements.index(element)
        g = self.arrays["z1_grid"]
        if not g[0] <= e_per_u <= g[-1]:
            raise UnsupportedCombinationError(f"E/A {e_per_u} outside the Z = 1 grid")
        return float(np.interp(e_per_u, g, self.arrays["z1_sigma_r_mb"][s, t]))
