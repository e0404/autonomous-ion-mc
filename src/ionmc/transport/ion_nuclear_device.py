"""Device data of the ion + nuclear backend (V3-009 B1 phase 2, plan A-8; design note
``validation/plans/v3-009-b1-design.md``).

``build_host_pack(it, eff)`` packs everything the phase-3 Warp transport kernel reads about the
transported species of a validated ion + nuclear configuration into float64 / int32 numpy arrays
(:class:`IonNuclearHostPack`); :func:`upload` copies them to Warp arrays on an explicit device
(:class:`IonNuclearDevicePack`, one :class:`~ionmc.transport.ion_nuclear_funcs.IonNucData` struct
for the kernels); :func:`cached_ion_nuclear_device` keeps at most four packs per process.  No
transport kernel and no public-contract wiring here: ``Simulation`` and ``validate`` keep refusing
warp-cpu with ion nuclear (plan CAP-B1).

Layout (``K`` species slots, ``n_mat`` geometry materials, row ``= off[k] + m``)

* species slots (2.1): ``sid_list`` = the sorted keys of ``it.species`` (p, d, t = ids 0, 1, 2);
  ``slot_of_sid[max_sid + 1]`` (-1: not transported), ``sid_of_slot``, ``z``, ``a``, ``zf``,
  ``mass`` (``it.species[sid].mass_mev``), ``e_cut`` (``it.e_cut_mev``), ``e_table_max``
  (``it.tables[sid].e_max_mev.min()``), ``pdt`` (0/1/2 for the Z = 1 ids, else -1),
  ``has_rows`` (the species has ion Sigma rows), ``map_ok`` (the exact-Omega pack was built; 1 for
  every slot when multiple scattering is off and nothing is built).
* concatenated transport tables (2.2): ``tab_off[k] = k n_mat``; 2-D arrays are padded to the widest
  species with each row's last value (the padding is never read: ``n_e[k]`` and ``n_r[k]`` are the
  per-slot bin counts passed to ``log_bin_index``).  Table values are float64 in every variant.
* ion Sigma rows (2.3) of the slots with rows on the shared E/A grid ``grid_eu`` (``lg_eu`` =
  ``np.log`` on the host, as the reference's ``_lng``): ``nuc_off[k]`` (-1: no rows),
  ``sigma_mass``, ``sig_hat_window``, ``sig_hat_end``.  Every row set must carry the shared grid
  bitwise.  Element cumulative rates are not packed (host-side selection; see
  ``ion_nuclear_funcs``).
* Z = 1 omitted-interaction rows (2.4): ``z1_g``, ``z1_lg`` (host ``np.log``), ``z1_sig``
  (``[3 n_el_tab, n_z1]``: the raw ``z1_sigma_r_mb[s, t]`` rows, row ``s n_el_tab + t``),
  ``mat_el_t`` / ``mat_el_w`` / ``n_mat_el`` per material, ``kappa_z1``.
* exact-Omega mapping packs (2.5): ``map_off[k] = k n_mat``; the ion, proton-path, composition and
  (evaluation "table") ``pv_eq/pv`` rows of every Z >= 2 slot, the primary's from
  ``eff.ion_mapping``, the others from :func:`species_mapping_data`;
  Z = 1 slots and failed builds hold zero rows.  A build failure is stored per slot
  (``errors[k]``, ``map_ok[k] = 0``) and re-raised only when that slot is first needed
  (:meth:`IonNuclearHostPack.require_slot`), as the Python reference builds a fragment's mapping
  on first use.

Not a clinical claim.
"""

from __future__ import annotations

import dataclasses
import hashlib
from dataclasses import dataclass
from typing import Any

import numpy as np
import warp as wp
from numpy.typing import NDArray

from ionmc.transport.ion_nuclear_funcs import IonNucData

INT_FIELDS = (
    "slot_of_sid", "sid_of_slot", "z", "a", "pdt", "has_rows", "map_ok", "n_e", "n_r",
    "tab_off", "nuc_off", "map_off", "n_mat_el", "mat_el_t",
)  # fmt: skip
"""Integer arrays (int32)."""
REAL_FIELDS = (
    "zf", "mass", "e_cut", "e_table_max",
    "ln_s_mass", "r_mass", "f_mass", "d_f", "ln_e_of_r",
    "ln_e0", "inv_dln_e", "ln_r0", "inv_dln_r", "z_over_a", "inv_rho_xs",
    "grid_eu", "lg_eu", "sigma_mass", "sig_hat_window", "sig_hat_end",
    "z1_g", "z1_lg", "z1_sig", "mat_el_w",
    "map_ion", "map_pro", "map_comp", "map_quad", "map_tab",
)  # fmt: skip
"""Float64 arrays."""
SCALAR_FIELDS = ("n_slots", "n_mat", "n_el_tab", "kappa_z1")
"""Scalars of the device struct (part of the content hash)."""

_MAX_CACHED_DEVICES = 4
_ION_DEVICE_CACHE: dict[tuple[Any, ...], IonNuclearDevicePack] = {}
_IDENTITY_INDEX: dict[str, tuple[Any, ...]] = {}
_MAPPING_CACHE: dict[tuple[Any, ...], Any] = {}
_MAX_CACHED_MAPPINGS = 64
"""Fragment mapping memo bound: above the species count of the heaviest supported configuration
(16O: 27 non-primary Z >= 2 species), so that sequential rebuilding of one configuration never
evicts an entry before its reuse."""


@dataclass(frozen=True)
class IonNuclearHostPack:
    """The packed host arrays (``arrays``: name -> contiguous float64 / int32 array, the names of
    :data:`REAL_FIELDS` and :data:`INT_FIELDS`) and the metadata of one configuration."""

    table_id: str
    npz_sha256: str | None
    materials: tuple[str, ...]
    sid_list: tuple[int, ...]
    species_sha256: tuple[str, ...]
    n_slots: int
    n_mat: int
    n_g: int
    n_el_tab: int
    n_z1: int
    kappa_z1: float
    map_eval: str  # "table", "root" or "unused" (multiple scattering off)
    arrays: dict[str, NDArray[Any]]
    errors: dict[int, BaseException]  # slot -> exact-Omega mapping build failure

    def require_slot(self, k: int) -> None:
        """Raise the stored mapping build failure of slot ``k`` (nothing if it was built)."""
        err = self.errors.get(k)
        if err is not None:
            raise err

    def slot_of(self, sid: int) -> int:
        """Slot of species id ``sid`` (``KeyError`` if it is not transported)."""
        s = self.arrays["slot_of_sid"]
        if not 0 <= sid < s.size or int(s[sid]) < 0:
            raise KeyError(f"species id {sid} is not a transported species of this pack")
        return int(s[sid])


def _hash_arrays(table_id: str, arrays: dict[str, NDArray[Any]], scalars: dict[str, float]) -> str:
    h = hashlib.sha256()
    h.update(table_id.encode())
    for name in (*INT_FIELDS, *REAL_FIELDS):
        arr = np.ascontiguousarray(arrays[name])
        h.update(f"{name}|{arr.dtype.str}|{arr.shape}".encode())
        h.update(arr.tobytes())
    for name in SCALAR_FIELDS:
        h.update(f"{name}|{float(scalars[name]).hex()}".encode())
    return h.hexdigest()


def _scalars(host: IonNuclearHostPack) -> dict[str, float]:
    return {
        "n_slots": host.n_slots,
        "n_mat": host.n_mat,
        "n_el_tab": host.n_el_tab,
        "kappa_z1": host.kappa_z1,
    }


def host_sha256(host: IonNuclearHostPack) -> str:
    """Content identity of the packed arrays (table id, every array in the fixed field order with
    dtype, shape and bytes, the scalars); equals ``device_sha256`` of an upload of ``host``."""
    return _hash_arrays(host.table_id, host.arrays, _scalars(host))


def _pad_to(rows: list[NDArray[Any]], width: int, *, last: bool) -> NDArray[np.float64]:
    """Stack 1-D rows into ``[len(rows), width]``, padding each with its last value (``last``) or
    zeros."""
    out = np.zeros((len(rows), width), dtype=np.float64)
    for i, r in enumerate(rows):
        out[i, : r.size] = r
        if last and r.size < width:
            out[i, r.size :] = r[-1]
    return out


def _envelope_e_hi(eff: Any) -> float:
    """The source's E/A envelope [MeV/u] (``_source_e_hi``): the single reader of the source
    section in this module (V3-007 source-field audit), shared by the mapping domain and the
    validated-input identity."""
    from ionmc.config import _source_e_hi

    return float(_source_e_hi(eff.requested.source))


def species_mapping_e_hi(it: Any, eff: Any, species: int) -> float:
    """Upper energy [MeV] of the exact-Omega mapping domain of ``species``: fragments move at
    about the projectile's velocity, so the domain is the source's E/A band (+10 %) scaled to the
    species, bounded by the species' table (the ``e_hi`` of ``_Reference._load_mapping``, same
    arithmetic)."""
    a_p = it.species[it.primary_id].a
    return float(
        min(
            1.1 * it.species[species].a * _envelope_e_hi(eff) / a_p,
            float(it.tables[species].e_max_mev.min()),
        )
    )


def species_mapping_data(it: Any, eff: Any, species: int) -> Any:
    """Exact-Omega mapping packs of the Z >= 2 species ``species``, built over its own domain with
    the arguments of ``_Reference._load_mapping`` (a test compares the two bitwise)."""
    from ionmc.config import _ion_mapping_data

    cut = it.e_cut_mev[species]
    e_hi = species_mapping_e_hi(it, eff, species)
    return _ion_mapping_data(
        it.tables[species], eff.geometry, eff.requested, cut, e_hi,
        projectile=it.species[species], e_cut_mev=cut,
    )  # fmt: skip


def _species_mapping(it: Any, eff: Any, sid: int) -> Any:
    """Mapping data of fragment species ``sid`` through ``species_mapping_data``, memoised in
    process (at most 64 entries) by the species and its table digest, the geometry materials, the
    physics options, the species, its cutoff and the domain ``e_hi`` (strategy Q5); failures are
    not cached."""
    tab = it.tables[sid]
    key = (
        sid,
        tab.sha256,
        tuple(repr(m) for m in eff.geometry.materials),
        repr(eff.requested.physics),
        repr(it.species[sid]),
        repr(it.species[it.primary_id]),
        float(it.e_cut_mev[sid]),
        float(species_mapping_e_hi(it, eff, sid)),
    )
    im = _MAPPING_CACHE.get(key)
    if im is None:
        im = species_mapping_data(it, eff, sid)
        while len(_MAPPING_CACHE) >= _MAX_CACHED_MAPPINGS:
            _MAPPING_CACHE.pop(next(iter(_MAPPING_CACHE)))
        _MAPPING_CACHE[key] = im
    return im


def clear_ion_nuclear_device_cache() -> None:
    """Drop the per-process device cache and the fragment mapping cache."""
    _ION_DEVICE_CACHE.clear()
    _IDENTITY_INDEX.clear()
    _MAPPING_CACHE.clear()


def build_host_pack(it: Any, eff: Any) -> IonNuclearHostPack:
    """Pack the ion + nuclear data of ``it`` (``eff.ion_nuclear``) for ``eff`` (the effective
    configuration of the run; the geometry materials define the row order).  Raises
    ``ValueError`` if the species tables or the ion Sigma rows are mutually inconsistent."""
    sid_list = tuple(sorted(it.species))
    n_k = len(sid_list)
    mats = tuple(eff.geometry.materials)
    n_mat = len(mats)
    mat_names = tuple(m.name for m in mats)
    tabs = [it.tables[s] for s in sid_list]
    for s, t in zip(sid_list, tabs, strict=True):
        if tuple(m.name for m in t.materials) != mat_names:
            raise ValueError(f"species {s}: transport-table materials differ from the geometry's")
    if len(it.mat_elements) != n_mat:
        raise ValueError("mat_elements does not have one entry per geometry material")

    # 2.1 species slots
    max_sid = max(sid_list)
    slot_of_sid = np.full(max_sid + 1, -1, dtype=np.int32)
    for k, s in enumerate(sid_list):
        slot_of_sid[s] = k
    sp = [it.species[s] for s in sid_list]
    has_rows = np.array([1 if s in it.rows else 0 for s in sid_list], dtype=np.int32)
    a: dict[str, NDArray[Any]] = {
        "slot_of_sid": slot_of_sid,
        "sid_of_slot": np.array(sid_list, dtype=np.int32),
        "z": np.array([p.z for p in sp], dtype=np.int32),
        "a": np.array([p.a for p in sp], dtype=np.int32),
        "zf": np.array([float(p.z) for p in sp], dtype=np.float64),
        "mass": np.array([float(p.mass_mev) for p in sp], dtype=np.float64),
        "e_cut": np.array([float(it.e_cut_mev[s]) for s in sid_list], dtype=np.float64),
        "e_table_max": np.array([float(t.e_max_mev.min()) for t in tabs], dtype=np.float64),
        "pdt": np.array([s if s in (0, 1, 2) else -1 for s in sid_list], dtype=np.int32),
        "has_rows": has_rows,
    }

    # 2.2 concatenated transport tables
    n_e = np.array([t.n_e for t in tabs], dtype=np.int32)
    n_r = np.array([t.n_r for t in tabs], dtype=np.int32)
    a["n_e"], a["n_r"] = n_e, n_r
    a["tab_off"] = (np.arange(n_k, dtype=np.int32) * n_mat).astype(np.int32)
    w_e, w_r = int(n_e.max()), int(n_r.max())

    def cat2(name: str, width: int) -> NDArray[np.float64]:
        rows = [np.asarray(getattr(t, name)[m]) for t in tabs for m in range(n_mat)]
        return _pad_to(rows, width, last=True)

    def cat1(name: str) -> NDArray[np.float64]:
        return np.concatenate([np.asarray(getattr(t, name), dtype=np.float64) for t in tabs])

    for name in ("ln_s_mass", "r_mass", "f_mass", "d_f"):
        a[name] = cat2(name, w_e)
    a["ln_e_of_r"] = cat2("ln_e_of_r", w_r)
    for name in ("ln_e0", "inv_dln_e", "ln_r0", "inv_dln_r", "z_over_a"):
        a[name] = cat1(name)
    a["inv_rho_xs"] = cat1("inv_rho_xs_cm2_g")

    # 2.3 ion Sigma rows on the shared E/A grid (log on the host, as the reference's _lng)
    table = it.table
    grid = np.ascontiguousarray(table.arrays["grid_e_per_u"], dtype=np.float64)
    a["grid_eu"] = grid
    a["lg_eu"] = np.log(grid)
    row_slots = [k for k in range(n_k) if has_rows[k]]
    nuc_off = np.full(n_k, -1, dtype=np.int32)
    sig = np.zeros((max(len(row_slots), 1) * n_mat, grid.size))
    win, end = np.zeros_like(sig), np.zeros_like(sig)
    for i, k in enumerate(row_slots):
        nuc_off[k] = i * n_mat
        rows = it.rows[sid_list[k]]
        if len(rows) != n_mat:
            raise ValueError(f"species {sid_list[k]}: ion rows do not cover every material")
        for m, r in enumerate(rows):
            if np.asarray(r.grid_e_per_u, dtype=np.float64).tobytes() != grid.tobytes():
                raise ValueError(
                    f"species {sid_list[k]} material {m}: the Sigma grid differs from the shared "
                    "E/A grid of the table"
                )
            sig[i * n_mat + m] = r.sigma_mass_cm2_g
            win[i * n_mat + m] = r.sigma_hat_window
            end[i * n_mat + m] = r.sigma_hat_end
    a["nuc_off"], a["sigma_mass"], a["sig_hat_window"], a["sig_hat_end"] = nuc_off, sig, win, end

    # 2.4 Z = 1 omitted-interaction rows
    z1_g = np.ascontiguousarray(table.arrays["z1_grid"], dtype=np.float64)
    z1_raw = np.ascontiguousarray(table.arrays["z1_sigma_r_mb"], dtype=np.float64)
    n_el_tab = int(z1_raw.shape[1])
    a["z1_g"], a["z1_lg"] = z1_g, np.log(z1_g)
    a["z1_sig"] = np.ascontiguousarray(z1_raw.reshape(3 * n_el_tab, z1_g.size))
    width = max([len(me) for me in it.mat_elements] + [1])
    mat_t = np.zeros((n_mat, width), dtype=np.int32)
    mat_w = np.zeros((n_mat, width), dtype=np.float64)
    for m, me in enumerate(it.mat_elements):
        for j, (sym, w_over_a) in enumerate(me):
            mat_t[m, j] = table.elements.index(sym)
            mat_w[m, j] = w_over_a
    a["mat_el_t"], a["mat_el_w"] = mat_t, mat_w
    a["n_mat_el"] = np.array([len(me) for me in it.mat_elements], dtype=np.int32)

    # 2.5 exact-Omega mapping packs
    a["map_off"] = a["tab_off"].copy()
    errors: dict[int, BaseException] = {}
    packs: list[Any] = [None] * n_k
    im0 = eff.ion_mapping
    used = bool(eff.requested.physics.multiple_scattering) and im0 is not None and not im0.unused
    map_ok = np.ones(n_k, dtype=np.int32)
    if used:
        for k, s in enumerate(sid_list):
            if sp[k].z < 2:
                continue
            try:
                packs[k] = im0 if s == it.primary_id else _species_mapping(it, eff, s)
            except Exception as exc:  # stored, re-raised when the slot is first needed
                errors[k] = exc
                map_ok[k] = 0
    a["map_ok"] = map_ok
    built = [p for p in packs if p is not None]
    map_eval = "unused"
    if built:
        map_eval = str(built[0].evaluation)
        if any(p.evaluation != map_eval for p in built):
            raise ValueError("the exact-Omega evaluation differs between species")
        quad = np.ascontiguousarray(built[0].quad, dtype=np.float64)
        if any(not np.array_equal(p.quad, quad) for p in built):
            raise ValueError("the Gauss-Legendre rule differs between species")
        a["map_quad"] = quad

        def cat_map(attr: str) -> NDArray[np.float64]:
            parts = [None if p is None else np.asarray(getattr(p, attr)) for p in packs]
            w = max(x.shape[1] for x in parts if x is not None)
            out = np.zeros((n_k * n_mat, w), dtype=np.float64)
            for k, x in enumerate(parts):
                if x is not None:
                    out[k * n_mat : (k + 1) * n_mat, : x.shape[1]] = x
            return out

        a["map_ion"], a["map_pro"], a["map_comp"] = (
            cat_map("ion"),
            cat_map("proton"),
            cat_map("comp"),
        )
        a["map_tab"] = cat_map("table") if map_eval == "table" else np.zeros((1, 1))
    else:
        a["map_quad"] = np.zeros(1)
        for name in ("map_ion", "map_pro", "map_comp", "map_tab"):
            a[name] = np.zeros((1, 1))

    for name in INT_FIELDS:
        a[name] = np.ascontiguousarray(a[name], dtype=np.int32)
    for name in REAL_FIELDS:
        a[name] = np.ascontiguousarray(a[name], dtype=np.float64)
    return IonNuclearHostPack(
        table_id=str(table.table_id),
        npz_sha256=table.info.get("npz_sha256"),
        materials=mat_names,
        sid_list=sid_list,
        species_sha256=tuple(str(t.sha256) for t in tabs),
        n_slots=n_k,
        n_mat=n_mat,
        n_g=int(grid.size),
        n_el_tab=n_el_tab,
        n_z1=int(z1_g.size),
        kappa_z1=float(it.kappa_z1),
        map_eval=map_eval,
        arrays=a,
        errors=errors,
    )


class IonNuclearDevicePack:
    """The packed arrays on one device (explicit; float64 tables, int32 indices).

    ``data`` is the :class:`IonNucData` struct for kernels, ``arrays`` the ``wp.array`` objects by
    field name, ``sha256`` the content identity of the uploaded host pack and ``errors`` the
    stored per-slot mapping build failures."""

    def __init__(self, host: IonNuclearHostPack, device: str) -> None:
        self.device = str(device)
        self.host_meta = dataclasses.replace(host, arrays={}, errors={})
        self.errors = dict(host.errors)
        self.sha256 = host_sha256(host)
        self.arrays: dict[str, Any] = {}
        data = IonNucData()
        for name in INT_FIELDS:
            arr: Any = wp.array(host.arrays[name], dtype=wp.int32, device=self.device)
            self.arrays[name] = arr
            setattr(data, name, arr)
        for name in REAL_FIELDS:
            arr = wp.array(host.arrays[name], dtype=wp.float64, device=self.device)
            self.arrays[name] = arr
            setattr(data, name, arr)
        data.n_slots, data.n_mat, data.n_el_tab = host.n_slots, host.n_mat, host.n_el_tab
        data.kappa_z1 = wp.float64(host.kappa_z1)
        self.data = data

    def require_slot(self, k: int) -> None:
        """Raise the stored mapping build failure of slot ``k`` (nothing if it was built)."""
        err = self.errors.get(k)
        if err is not None:
            raise err

    def device_sha256(self) -> str:
        """``sha256`` recomputed from the bytes read back from the device (equals ``sha256``)."""
        return device_sha256(self)


def upload(host: IonNuclearHostPack, device: str) -> IonNuclearDevicePack:
    """Copy ``host`` to Warp arrays on ``device`` (explicit, e.g. ``"cpu"``)."""
    return IonNuclearDevicePack(host, device)


def readback(pack: IonNuclearDevicePack) -> dict[str, NDArray[Any]]:
    """The uploaded arrays copied back to the host (their device dtype)."""
    return {k: pack.arrays[k].numpy() for k in (*INT_FIELDS, *REAL_FIELDS)}


def device_sha256(pack: IonNuclearDevicePack) -> str:
    """Content hash of the bytes read back from the device (same scheme as :func:`host_sha256`)."""
    m = pack.host_meta
    return _hash_arrays(m.table_id, readback(pack), _scalars(m))


def ion_nuclear_device_key(
    host: IonNuclearHostPack, device: str, precision: str = "float64"
) -> tuple[Any, ...]:
    """Cache key: table id and npz sha256, the species table digests and slot ids, the material
    names, the exact-Omega evaluation, the precision, the device string and the content hash of all
    packed host arrays (so that an edited row never reuses a stale device pack)."""
    return (
        host.table_id,
        host.npz_sha256,
        host.sid_list,
        host.species_sha256,
        host.materials,
        host.map_eval,
        precision,
        str(device),
        host_sha256(host),
    )


def ion_nuclear_identity_sha256(it: Any, eff: Any, device: str, precision: str = "float64") -> str:
    """Identity of the validated inputs of :func:`build_host_pack`, computed WITHOUT building
    anything (no mapping is evaluated): sha256 over the device and precision, the table id and
    file digest, the shared grids (bytes), per species the id, (z, a, name, mass), cutoff, table
    digest, table energy range and bin counts and the ion Sigma rows (bytes), the geometry
    materials, the Z = 1 element composition and kappa, the physics options (multiple scattering,
    model ids, cutoffs), the primary and the source E/A envelope with the per-species mapping
    domain ``e_hi`` and, for the primary, the exact-Omega mapping pack (bytes).  Any change of
    one of these changes the digest; the content hash of the built pack stays the second check."""

    h = hashlib.sha256()

    def put(*parts: Any) -> None:
        h.update("|".join(repr(p) for p in parts).encode())
        h.update(b"\n")

    def put_arr(x: Any) -> None:
        arr = np.ascontiguousarray(x)
        h.update(f"{arr.dtype.str}|{arr.shape}".encode())
        h.update(arr.tobytes())

    table = it.table
    put("device", str(device), precision, str(table.table_id), table.info.get("npz_sha256"))
    for name in ("grid_e_per_u", "z1_grid", "z1_sigma_r_mb"):
        put(name)
        put_arr(table.arrays[name])
    put("elements", tuple(table.elements), tuple(it.mat_elements), float(it.kappa_z1))
    mats = tuple(eff.geometry.materials)
    put("materials", tuple(repr(m) for m in mats))
    put("physics", repr(eff.requested.physics))
    put("primary", it.primary_id, repr(it.species[it.primary_id]))
    put("source_e_hi", _envelope_e_hi(eff))
    for sid in sorted(it.species):
        t = it.tables[sid]
        put(
            "species", sid, repr(it.species[sid]), float(it.e_cut_mev[sid]), str(t.sha256),
            float(t.e_max_mev.min()), t.n_e, t.n_r, float(species_mapping_e_hi(it, eff, sid)),
            tuple(m.name for m in t.materials),
        )  # fmt: skip
        for r in it.rows.get(sid, ()):
            for x in (r.grid_e_per_u, r.sigma_mass_cm2_g, r.sigma_hat_window, r.sigma_hat_end):
                put_arr(x)
    im0 = eff.ion_mapping
    if im0 is None:
        put("ion_mapping", None)
    else:
        put("ion_mapping", bool(im0.unused), str(im0.evaluation))
        for attr in ("ion", "proton", "comp", "quad", "table"):
            x = getattr(im0, attr)
            if x is not None:
                put_arr(x)
    return h.hexdigest()


def cached_ion_nuclear_device(
    it: Any, eff: Any, *, device: str, host: IonNuclearHostPack | None = None
) -> IonNuclearDevicePack:
    """The :class:`IonNuclearDevicePack` of ``it`` / ``eff`` on ``device``, packed and uploaded
    once per process; at most four entries are kept (oldest dropped first).  Without ``host`` the
    cache is looked up first by the validated-input identity
    (:func:`ion_nuclear_identity_sha256`, nothing is built) and the pack is built only on a miss;
    the entry is stored under the content key of the built pack (:func:`ion_nuclear_device_key`,
    the second check: an equal pack is never uploaded twice) and the identity indexes it.  With
    an explicit ``host`` only the content key is used.  The arrays are read-only for the
    kernels."""
    ident = None
    if host is None:
        ident = ion_nuclear_identity_sha256(it, eff, device)
        ckey = _IDENTITY_INDEX.get(ident)
        dev = None if ckey is None else _ION_DEVICE_CACHE.get(ckey)
        if dev is not None:
            return dev
        host = build_host_pack(it, eff)
    key = ion_nuclear_device_key(host, device)
    dev = _ION_DEVICE_CACHE.get(key)
    if dev is None:
        dev = upload(host, device)
        while len(_ION_DEVICE_CACHE) >= _MAX_CACHED_DEVICES:
            old = next(iter(_ION_DEVICE_CACHE))
            _ION_DEVICE_CACHE.pop(old)
            for i in [i for i, k in _IDENTITY_INDEX.items() if k == old]:
                del _IDENTITY_INDEX[i]
        _ION_DEVICE_CACHE[key] = dev
    if ident is not None:
        _IDENTITY_INDEX[ident] = key
    return dev


__all__ = [
    "INT_FIELDS",
    "REAL_FIELDS",
    "IonNuclearDevicePack",
    "IonNuclearHostPack",
    "build_host_pack",
    "cached_ion_nuclear_device",
    "clear_ion_nuclear_device_cache",
    "device_sha256",
    "host_sha256",
    "ion_nuclear_device_key",
    "ion_nuclear_identity_sha256",
    "readback",
    "upload",
]
