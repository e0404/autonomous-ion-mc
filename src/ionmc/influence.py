"""Sparse dose influence matrix of a beamlet run (V3-007 S4, decision 0046 section 3-5).

``InfluenceMatrix`` is the canonical compressed-sparse-column (CSC) container: one column per
beamlet ``j``, one row per flat C-order voxel of the influence grid. Every value is **per primary
of beamlet j** (MeV or Gy); a plan scales column ``j`` by its weight ``x_j`` (primaries delivered).

Assembly (:meth:`InfluenceMatrix.from_accumulation`) starts from the sparse exact integer cells
of the transport (:class:`ionmc.transport.tally.BeamletAccumulation`, quanta of ``QUANTUM_MEV``)
and never densifies. Per column the integer batch quanta become float64 per-batch sums, which
:func:`ionmc.scoring.reduce_batches` (decision 0040) reduces to the per-primary mean and the batch
standard error with ``hpb_j = n_j / B`` histories per batch. Dose is ``energy * MEV_PER_G_TO_GY /
mass`` with the exact voxel mass of the existing scoring path (``ionmc.scoring.voxel_mass_g``).

Thresholding (plan section B.5): ``threshold_rel = tau in [0, 1)``. ``tau = 0`` is lossless (every
cell with a nonzero integer sum over the batches is stored). ``tau > 0`` drops the entries with
``dose_gy < tau * max_v dose_gy[:, j]`` of that column; the per-beamlet discarded energy, count,
maximum dose, variance and (defined) fraction of the in-grid energy are recorded. The fraction is
undefined (NaN, mask ``discarded_fraction_defined`` False) for a column without deposition in the
influence grid, at every tau. A threshold is never silent: it is a constructor argument recorded in
the matrix.

Independence (decision 0037): the beamlets use disjoint counter ranges, so their per-entry
estimates are statistically independent and for plan weights ``x`` the dose variance in voxel
``v`` is ``sum_j x_j**2 sigma_vj**2`` (:meth:`plan_uncertainty`). No cross-beamlet covariance is
stored. Entries dropped by a threshold are excluded from :meth:`plan_dose` and
:meth:`plan_uncertainty`; ``discarded_var_gy2`` (sum of ``sigma**2`` over the dropped entries of a
column) quantifies the omitted variance.

SciPy is not a dependency. Zero-copy wrapping of the arrays (recipe only)::

    import scipy.sparse as sp
    A = sp.csc_matrix((m.dose_gy, m.voxel, m.indptr), shape=(m.n_voxels, m.n_beamlets))

The numpy helpers here (``to_dense``, ``matvec``, ``rmatvec``) are for tests and small grids.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import numpy as np
from numpy.typing import NDArray

from ionmc._result_schema_1_2 import SPECIES_AXIS
from ionmc.errors import UnsupportedCombinationError
from ionmc.scoring import MEV_PER_G_TO_GY, reduce_batches
from ionmc.transport.species_raw import SpeciesBeamletRaw
from ionmc.transport.tally import QUANTUM_MEV, BeamletAccumulation, BeamletRaw

if TYPE_CHECKING:
    from ionmc.results import LoadedResult

__all__ = ["InfluenceMatrix", "SpeciesInfluence"]

F64 = NDArray[np.float64]
I64 = NDArray[np.int64]
BOOL = NDArray[np.bool_]

UNITS = "per primary of beamlet j (energy in MeV, dose in Gy)"
MASS_SOURCE = "ionmc.scoring.voxel_mass_g (exact overlap integral of the geometry density)"


def _vector(name: str, v: Any, length: int, *, nonneg: bool) -> F64:
    """A finite numeric float64 vector of the given length (every violation is a ``ValueError``)."""
    a = np.asarray(v)
    if a.dtype.kind not in "iuf":
        raise ValueError(f"{name} must be a numeric vector (got dtype {a.dtype})")
    a = a.astype(np.float64)
    if a.ndim != 1 or a.shape[0] != length:
        raise ValueError(f"{name} must have length {length}, got shape {a.shape}")
    if not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be finite (no NaN or infinity)")
    if nonneg and np.any(a < 0.0):
        raise ValueError(f"{name} must be non-negative")
    return a


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(f"InfluenceMatrix: {msg}")


@dataclass(frozen=True, eq=False)
class InfluenceMatrix:
    """Canonical CSC influence matrix by beamlet (J columns, ``n_voxels`` rows). See the module
    docstring. ``indptr`` int64[J+1]; ``voxel`` int64[nnz] strictly increasing within a column;
    ``energy_mev``, ``energy_std_mev``, ``dose_gy``, ``dose_std_gy`` float64[nnz] (std = batch
    standard error); ``n_nonzero_batches`` int32[nnz]; ``defined``/``sparse`` bool[nnz] (as for
    grids: defined = mean > 0 and mass > 0; sparse = defined and fewer than B/2 nonzero batches);
    ``batch_energy_mev`` float64[B, nnz] (per primary of beamlet j, per batch) or None with
    ``batches = "not-persisted"``. Per-beamlet arrays (length J): ``discarded_energy_mev``,
    ``discarded_fraction`` (NaN where ``discarded_fraction_defined`` is False), ``discarded_count``
    int64, ``discarded_max_dose_gy``, ``discarded_var_gy2``, ``in_grid_energy_mev`` (kept +
    discarded energy per primary), ``histories_per_beamlet`` int64, ``weights`` (0.0 where
    ``weights_defined`` is False) and ``labels``."""

    grid_name: str
    grid_shape: tuple[int, int, int]
    indptr: I64
    voxel: I64
    energy_mev: F64
    energy_std_mev: F64
    dose_gy: F64
    dose_std_gy: F64
    n_nonzero_batches: NDArray[np.int32]
    defined: BOOL
    sparse: BOOL
    batch_energy_mev: F64 | None
    discarded_energy_mev: F64
    discarded_fraction: F64
    discarded_fraction_defined: BOOL
    discarded_count: I64
    discarded_max_dose_gy: F64
    discarded_var_gy2: F64
    in_grid_energy_mev: F64
    histories_per_beamlet: I64
    weights: F64
    weights_defined: BOOL
    labels: tuple[str | None, ...]
    threshold_rel: float
    n_batches: int
    batches: str = "persisted"
    units: str = UNITS
    mass_source: str = MASS_SOURCE

    def __post_init__(self) -> None:
        j = self.indptr.shape[0] - 1 if self.indptr.ndim == 1 else -1
        _check(j >= 0, "indptr must be a one-dimensional array of length J + 1")
        nnz = self.voxel.shape[0] if self.voxel.ndim == 1 else -1
        _check(nnz >= 0, "voxel must be one-dimensional")
        for name, a, dt in (
            ("indptr", self.indptr, np.int64),
            ("voxel", self.voxel, np.int64),
            ("energy_mev", self.energy_mev, np.float64),
            ("energy_std_mev", self.energy_std_mev, np.float64),
            ("dose_gy", self.dose_gy, np.float64),
            ("dose_std_gy", self.dose_std_gy, np.float64),
            ("n_nonzero_batches", self.n_nonzero_batches, np.int32),
            ("defined", self.defined, np.bool_),
            ("sparse", self.sparse, np.bool_),
            ("discarded_energy_mev", self.discarded_energy_mev, np.float64),
            ("discarded_fraction", self.discarded_fraction, np.float64),
            ("discarded_fraction_defined", self.discarded_fraction_defined, np.bool_),
            ("discarded_count", self.discarded_count, np.int64),
            ("discarded_max_dose_gy", self.discarded_max_dose_gy, np.float64),
            ("discarded_var_gy2", self.discarded_var_gy2, np.float64),
            ("in_grid_energy_mev", self.in_grid_energy_mev, np.float64),
            ("histories_per_beamlet", self.histories_per_beamlet, np.int64),
            ("weights", self.weights, np.float64),
            ("weights_defined", self.weights_defined, np.bool_),
        ):
            _check(
                isinstance(a, np.ndarray) and a.dtype == dt,
                f"{name} must be a {np.dtype(dt)} array",
            )
            if name in ("indptr",):
                continue
            _check(a.ndim == 1, f"{name} must be one-dimensional")
            per_entry = name in (
                "voxel", "energy_mev", "energy_std_mev", "dose_gy", "dose_std_gy",
                "n_nonzero_batches", "defined", "sparse",
            )  # fmt: skip
            _check(a.shape[0] == (nnz if per_entry else j), f"{name} has an inconsistent length")
        _check(len(self.labels) == j, "labels must have length J")
        _check(len(self.grid_shape) == 3, "grid_shape must have three entries")
        _check(self.n_batches >= 2, "n_batches must be >= 2")
        _check(
            0.0 <= self.threshold_rel < 1.0 and math.isfinite(self.threshold_rel),
            "threshold_rel must be in [0, 1)",
        )
        _check(
            self.batches in ("persisted", "not-persisted"),
            "batches must be persisted or not-persisted",
        )
        _check(
            (self.batch_energy_mev is None) == (self.batches == "not-persisted"),
            "batch_energy_mev must be present iff batches == 'persisted'",
        )
        if self.batch_energy_mev is not None:
            b = self.batch_energy_mev
            _check(
                b.dtype == np.float64 and b.shape == (self.n_batches, nnz),
                "batch_energy_mev must be float64[B, nnz]",
            )
        ip = self.indptr
        _check(int(ip[0]) == 0 and int(ip[-1]) == nnz, "indptr must start at 0 and end at nnz")
        _check(bool(np.all(np.diff(ip) >= 0)), "indptr must be monotone non-decreasing")
        if nnz:
            _check(int(self.voxel.min()) >= 0 and int(self.voxel.max()) < self.n_voxels,
                   "voxel indices must lie in [0, n_voxels)")  # fmt: skip
            inc = np.diff(self.voxel) > 0
            starts = ip[1:-1]  # first entry of columns 1..J-1 is exempt from the order check
            exempt = np.zeros(max(nnz - 1, 0), dtype=bool)
            inner = starts[(starts > 0) & (starts < nnz)] - 1
            exempt[inner] = True
            _check(bool(np.all(inc | exempt)), "voxel must be strictly increasing within a column")
            if self.threshold_rel == 0.0:
                zero = (self.energy_mev == 0.0) | (self.dose_gy == 0.0)
                _check(
                    not bool(np.any(zero)), "explicit zero entries are not allowed at threshold 0"
                )
        _check(bool(np.all(self.histories_per_beamlet >= 1)), "histories_per_beamlet must be >= 1")
        undefined = ~self.discarded_fraction_defined
        _check(bool(np.all(np.isnan(self.discarded_fraction[undefined]))),
               "discarded_fraction must be NaN where undefined")  # fmt: skip
        fr = self.discarded_fraction[~undefined]
        _check(bool(np.all(np.isfinite(fr) & (fr >= 0.0) & (fr <= 1.0))),
               "discarded_fraction must be finite and within [0, 1] where defined")  # fmt: skip
        _check(bool(np.all(self.weights[~self.weights_defined] == 0.0)),
               "a masked (undefined) stored weight must be exactly 0.0")  # fmt: skip
        for jj in np.flatnonzero(self.weights_defined):
            w = float(self.weights[jj])
            _check(
                math.isfinite(w) and w >= 0.0,
                f"stored weight of beamlet {int(jj)} must be finite and non-negative",
            )

    # ------------------------------------------------------------------ shape
    @property
    def n_beamlets(self) -> int:
        return int(self.indptr.shape[0] - 1)

    @property
    def n_voxels(self) -> int:
        return int(math.prod(self.grid_shape))

    @property
    def nnz(self) -> int:
        return int(self.voxel.shape[0])

    def column(self, j: int) -> slice:
        """Entry slice of column ``j``."""
        return slice(int(self.indptr[j]), int(self.indptr[j + 1]))

    # --------------------------------------------------------------- assembly
    @classmethod
    def from_accumulation(
        cls,
        raw: BeamletRaw,
        *,
        grid_shape: Sequence[int],
        mass_g: Any,
        n_batches: int,
        threshold_rel: float = 0.0,
        persist_batches: bool = True,
        weights: Sequence[float | None] | None = None,
        labels: Sequence[str | None] | None = None,
    ) -> InfluenceMatrix:
        """Assemble from the sparse per-beamlet accumulations of ``raw`` (never densifies).

        ``mass_g`` is the exact voxel mass [g] of the influence grid (``GridResult.mass_g`` of the
        same grid); ``weights`` are the stored plan weights (None entries are undefined)."""
        if not raw.accumulations or raw.influence_grid is None:
            raise ValueError("the beamlet run carries no influence accumulations")
        if not 0.0 <= threshold_rel < 1.0:
            raise ValueError("threshold_rel must be in [0, 1)")
        shape = (int(grid_shape[0]), int(grid_shape[1]), int(grid_shape[2]))
        v_inf = math.prod(shape)
        mass = np.asarray(mass_g, dtype=np.float64).reshape(-1)
        if mass.shape[0] != v_inf:
            raise ValueError("mass_g does not match the influence grid shape")
        n_j = len(raw.accumulations)
        if len(raw.balances) != n_j:
            raise ValueError("one balance per beamlet is required")
        w_in: Sequence[float | None] = [None] * n_j if weights is None else weights
        lab: Sequence[str | None] = [None] * n_j if labels is None else labels
        if len(w_in) != n_j or len(lab) != n_j:
            raise ValueError("weights and labels must have one entry per beamlet")
        for jj, w in enumerate(w_in):
            if w is not None and not (math.isfinite(float(w)) and float(w) >= 0.0):
                raise ValueError(f"stored weight of beamlet {jj} must be finite and non-negative")
        with np.errstate(divide="ignore", invalid="ignore"):
            scale = np.where(mass > 0.0, MEV_PER_G_TO_GY / np.where(mass > 0.0, mass, 1.0), np.nan)
        cols: dict[str, list[Any]] = {
            k: [] for k in ("v", "e", "es", "d", "ds", "nz", "df", "sp", "bt")
        }
        counts = np.zeros(n_j, dtype=np.int64)
        d_en = np.zeros(n_j)
        d_frac = np.full(n_j, np.nan)
        d_def = np.zeros(n_j, dtype=bool)
        d_cnt = np.zeros(n_j, dtype=np.int64)
        d_max = np.zeros(n_j)
        d_var = np.zeros(n_j)
        in_grid = np.zeros(n_j)
        hist = np.zeros(n_j, dtype=np.int64)
        for j, acc in enumerate(raw.accumulations):
            _check(acc.beamlet_id == j, "accumulations must be in beamlet order")
            nj = raw.balances[j].n_histories
            _check(nj % n_batches == 0 and nj >= n_batches, "n_j must be a multiple of B")
            hpb = nj // n_batches
            hist[j] = nj
            q = acc.batch_quanta
            _check(q.shape == (n_batches, acc.voxel.shape[0]), "batch_quanta has the wrong shape")
            # A cell is kept iff ANY batch quantum is nonzero (the S3 BeamletAccumulation.from_dense
            # rule). Never sum the int64 batches: a sum over B >= 5 batches can wrap to zero.
            keep0 = np.any(q != 0, axis=0)
            vox = acc.voxel[keep0]
            sums = q[:, keep0].astype(np.float64) * QUANTUM_MEV
            st = reduce_batches(sums, hpb)
            e, es = st.mean, np.sqrt(st.variance_of_mean)
            sc = scale[vox]
            d, ds = e * sc, es * sc
            defined = (e > 0.0) & (mass[vox] > 0.0)
            sparse = defined & (st.n_nonzero < 0.5 * n_batches)
            in_grid[j] = math.fsum(e.tolist())
            drop = np.zeros(vox.shape[0], dtype=bool)
            if threshold_rel > 0.0 and vox.shape[0]:
                finite = d[np.isfinite(d)]
                dmax = float(finite.max()) if finite.size else 0.0
                drop = d < threshold_rel * dmax
            if drop.any():
                d_en[j] = math.fsum(e[drop].tolist())
                d_cnt[j] = int(drop.sum())
                d_max[j] = float(d[drop].max())
                d_var[j] = math.fsum((ds[drop] ** 2).tolist())
            if in_grid[j] > 0.0:
                d_def[j] = True
                d_frac[j] = d_en[j] / in_grid[j]
            k = ~drop
            counts[j] = int(k.sum())
            for key, arr in (
                ("v", vox), ("e", e), ("es", es), ("d", d), ("ds", ds),
                ("nz", st.n_nonzero), ("df", defined), ("sp", sparse),
            ):  # fmt: skip
                cols[key].append(arr[k])
            if persist_batches:
                cols["bt"].append((sums / float(hpb))[:, k])

        def cat(key: str, dt: Any) -> Any:
            return np.concatenate(cols[key]).astype(dt) if cols[key] else np.zeros(0, dtype=dt)

        indptr = np.concatenate([[0], np.cumsum(counts)]).astype(np.int64)
        batch: F64 | None = None
        if persist_batches:
            batch = (
                np.concatenate(cols["bt"], axis=1) if cols["bt"] else np.zeros((n_batches, 0))
            ).astype(np.float64)
        return cls(
            grid_name=raw.influence_grid,
            grid_shape=shape,
            indptr=indptr,
            voxel=cat("v", np.int64),
            energy_mev=cat("e", np.float64),
            energy_std_mev=cat("es", np.float64),
            dose_gy=cat("d", np.float64),
            dose_std_gy=cat("ds", np.float64),
            n_nonzero_batches=cat("nz", np.int32),
            defined=cat("df", np.bool_),
            sparse=cat("sp", np.bool_),
            batch_energy_mev=batch,
            discarded_energy_mev=d_en,
            discarded_fraction=d_frac,
            discarded_fraction_defined=d_def,
            discarded_count=d_cnt,
            discarded_max_dose_gy=d_max,
            discarded_var_gy2=d_var,
            in_grid_energy_mev=in_grid,
            histories_per_beamlet=hist,
            weights=np.array([0.0 if w is None else float(w) for w in w_in], dtype=np.float64),
            weights_defined=np.array([w is not None for w in w_in], dtype=bool),
            labels=tuple(lab),
            threshold_rel=float(threshold_rel),
            n_batches=int(n_batches),
            batches="persisted" if persist_batches else "not-persisted",
        )

    @classmethod
    def from_loaded(cls, loaded: LoadedResult, *, species: str | None = None) -> InfluenceMatrix:
        """Rehydrate (``species``: the slice ``"s<idx>"`` of a schema-1.2 ion + nuclear bundle,
        else the composite or the only matrix) the matrix of a loaded ``kind = "influence"``
        bundle (schema 1.1), exactly.

        Every field is the persisted value: the ``influence__*`` arrays (CSC structure, energies,
        doses, standard errors, batch values when ``influence.batches.status`` is ``persisted``
        else None with ``batches = "not-persisted"``, the discarded accounting including the NaN
        fraction and its mask, the in-grid energy), ``beamlet__histories`` and
        ``beamlet__weights`` / ``beamlet__weights_defined`` (a masked weight is exactly 0.0), the
        labels of ``requested.source.beamlets`` and the ``influence`` block (grid, shape,
        ``threshold_rel``, ``n_batches``). The arrays are the read-only arrays of ``loaded`` (no
        copy); the constructor re-checks the canonical form. Refuses any other document kind with
        ``UnsupportedCombinationError``."""
        doc, arr = loaded.doc, loaded.arrays
        kind = doc.get("kind")
        if kind != "influence" or "influence" not in doc:
            raise UnsupportedCombinationError(
                f"InfluenceMatrix.from_loaded needs a bundle of kind 'influence', got kind={kind!r}"
            )
        blk = doc["influence"]

        pre = "influence__" if species is None else f"influence__{species}__"

        def i(name: str) -> Any:
            return arr[pre + name]

        persisted = blk["batches"]["status"] == "persisted"
        shape = blk["shape"]
        return cls(
            grid_name=str(blk["grid"]),
            grid_shape=(int(shape[0]), int(shape[1]), int(shape[2])),
            indptr=i("indptr"),
            voxel=i("voxel"),
            energy_mev=i("energy_mev"),
            energy_std_mev=i("energy_std_mev"),
            dose_gy=i("dose_gy"),
            dose_std_gy=i("dose_std_gy"),
            n_nonzero_batches=i("n_nonzero_batches"),
            defined=i("defined"),
            sparse=i("sparse"),
            batch_energy_mev=i("batch_energy_mev") if persisted else None,
            discarded_energy_mev=i("discarded_energy_mev"),
            discarded_fraction=i("discarded_fraction"),
            discarded_fraction_defined=i("discarded_fraction_defined"),
            discarded_count=i("discarded_count"),
            discarded_max_dose_gy=i("discarded_max_dose_gy"),
            discarded_var_gy2=i("discarded_var_gy2"),
            in_grid_energy_mev=i("in_grid_energy_mev"),
            histories_per_beamlet=arr["beamlet__histories"],
            weights=arr["beamlet__weights"],
            weights_defined=arr["beamlet__weights_defined"],
            labels=tuple(b["label"] for b in doc["requested"]["source"]["beamlets"]),
            threshold_rel=float(blk["threshold_rel"]),
            n_batches=int(blk["n_batches"]),
            batches="persisted" if persisted else "not-persisted",
        )

    @classmethod
    def from_dense(
        cls,
        dense: Any,
        *,
        grid_shape: Sequence[int],
        n_batches: int = 2,
        grid_name: str = "dense",
        dose_std: Any = None,
    ) -> InfluenceMatrix:
        """Lossless (tau = 0) conversion of a dense dose matrix ``float64[V, J]`` (test and
        interchange helper). Energies and batch values are not available (NaN / not persisted);
        explicit zeros of ``dense`` are not stored."""
        a = np.asarray(dense, dtype=np.float64)
        if a.ndim != 2 or a.shape[0] != math.prod(int(s) for s in grid_shape):
            raise ValueError("dense must have shape [prod(grid_shape), J]")
        s = np.zeros_like(a) if dose_std is None else np.asarray(dose_std, dtype=np.float64)
        if s.shape != a.shape:
            raise ValueError("dose_std must have the shape of dense")
        j = a.shape[1]
        vox, d, ds, ptr = [], [], [], [0]
        for c in range(j):
            idx = np.flatnonzero(a[:, c] != 0.0)
            vox.append(idx)
            d.append(a[idx, c])
            ds.append(s[idx, c])
            ptr.append(ptr[-1] + idx.shape[0])
        nnz = ptr[-1]
        cat = lambda x, dt: (np.concatenate(x) if x else np.zeros(0)).astype(dt)  # noqa: E731
        return cls(
            grid_name=grid_name,
            grid_shape=(int(grid_shape[0]), int(grid_shape[1]), int(grid_shape[2])),
            indptr=np.array(ptr, dtype=np.int64),
            voxel=cat(vox, np.int64),
            energy_mev=np.full(nnz, np.nan),
            energy_std_mev=np.full(nnz, np.nan),
            dose_gy=cat(d, np.float64),
            dose_std_gy=cat(ds, np.float64),
            n_nonzero_batches=np.zeros(nnz, dtype=np.int32),
            defined=np.ones(nnz, dtype=bool),
            sparse=np.zeros(nnz, dtype=bool),
            batch_energy_mev=None,
            discarded_energy_mev=np.zeros(j),
            discarded_fraction=np.full(j, np.nan),
            discarded_fraction_defined=np.zeros(j, dtype=bool),
            discarded_count=np.zeros(j, dtype=np.int64),
            discarded_max_dose_gy=np.zeros(j),
            discarded_var_gy2=np.zeros(j),
            in_grid_energy_mev=np.zeros(j),
            histories_per_beamlet=np.full(j, n_batches, dtype=np.int64),
            weights=np.zeros(j),
            weights_defined=np.zeros(j, dtype=bool),
            labels=(None,) * j,
            threshold_rel=0.0,
            n_batches=int(n_batches),
            batches="not-persisted",
        )

    # ---------------------------------------------------------------- helpers
    def _column_index(self) -> I64:
        return np.repeat(np.arange(self.n_beamlets, dtype=np.int64), np.diff(self.indptr))

    def to_dense(self) -> F64:
        """Dense dose ``float64[V, J]`` (Gy per primary of beamlet j); small grids only."""
        out = np.zeros((self.n_voxels, self.n_beamlets))
        out[self.voxel, self._column_index()] = self.dose_gy
        return out

    def matvec(self, w: Any) -> F64:
        """``D @ w`` for any finite numeric ``w`` of length J: Gy per voxel, float64[V]."""
        x = _vector("w", w, self.n_beamlets, nonneg=False)
        out = np.zeros(self.n_voxels)
        np.add.at(out, self.voxel, self.dose_gy * x[self._column_index()])
        return out

    def rmatvec(self, y: Any) -> F64:
        """``D.T @ y`` for any finite numeric ``y`` of length V: float64[J]."""
        v = _vector("y", y, self.n_voxels, nonneg=False)
        out = np.zeros(self.n_beamlets)
        np.add.at(out, self._column_index(), self.dose_gy * v[self.voxel])
        return out

    def _plan_weights(self, weights: Any) -> F64:
        if weights is None:
            if not bool(np.all(self.weights_defined)):
                raise ValueError("stored weights are undefined for at least one beamlet")
            return self.weights
        return _vector("weights", weights, self.n_beamlets, nonneg=True)

    def plan_dose(self, weights: Any = None) -> F64:
        """Plan dose ``sum_j x_j D[:, j]`` [Gy] with the stored weights (None) or an explicit
        vector (length J, finite, >= 0, numeric; each violation ``ValueError``). Entries dropped by
        a threshold are excluded."""
        return self.matvec(self._plan_weights(weights))

    def plan_uncertainty(self, weights: Any = None) -> F64:
        """Standard error of the plan dose ``sqrt(sum_j x_j**2 sigma_vj**2)`` [Gy] (beamlets use
        disjoint counter ranges and are independent, decision 0037, so there is no covariance
        term). Same weight rules as :meth:`plan_dose`; dropped entries are excluded, the omitted
        variance of column j is ``discarded_var_gy2[j]``."""
        x = self._plan_weights(weights)
        var = np.zeros(self.n_voxels)
        np.add.at(var, self.voxel, (self.dose_std_gy * x[self._column_index()]) ** 2)
        out: F64 = np.sqrt(var)
        return out


def slice_name(index: int) -> str:
    """Array-name part of species slice ``index`` (``influence__s03__<array>``)."""
    return f"s{index:02d}"


@dataclass(frozen=True, eq=False)
class SpeciesInfluence:
    """Species-resolved influence of an ion + nuclear beamlet run (V3-009 S5b, decision 0047
    section 13, rule E): ``slices`` are the 16 :class:`InfluenceMatrix` of the species axis
    ``species_axis`` (index = 2 (Z - 1) + {0 primary, 1 secondary}) and ``composite`` is their sum.

    The composite is assembled from the EXACT int64 sum of the slice quanta (before conversion
    to Gy) and truncated on its own: its discarded accounting is measured on the composite, as in
    schema 1.1; each slice is thresholded on its own column maximum with its own accounting.
    At ``tau = 0`` the slices therefore sum to the composite to rounding (1e-12). At ``tau > 0``
    (documented property) every dose entry satisfies ``|composite - sum of truncated slices| <=
    n_sp * tau * max_v composite[:, j]`` (each slice drops entries below ``tau`` times its own
    column maximum, which is at most the composite maximum).
    ``plan_dose`` / ``plan_uncertainty`` act on the composite; :meth:`plan_dose_by_species`
    returns the 16 slice plan doses, which sum to ``plan_dose`` to rounding (1e-12)
    only at ``tau = 0``; at ``tau > 0`` the bound above applies."""

    composite: InfluenceMatrix
    slices: tuple[InfluenceMatrix, ...]
    species_axis: tuple[dict[str, object], ...] = SPECIES_AXIS

    def __post_init__(self) -> None:
        if len(self.slices) != len(self.species_axis):
            raise ValueError("SpeciesInfluence: one InfluenceMatrix per species slice is required")
        for m in self.slices:
            if (
                m.n_beamlets != self.composite.n_beamlets
                or m.grid_shape != self.composite.grid_shape
            ):
                raise ValueError("SpeciesInfluence: slice and composite shapes differ")

    @property
    def n_beamlets(self) -> int:
        return self.composite.n_beamlets

    @classmethod
    def from_accumulation(
        cls,
        raw: SpeciesBeamletRaw,
        *,
        grid_shape: Sequence[int],
        mass_g: Any,
        n_batches: int,
        threshold_rel: float = 0.0,
        persist_batches: bool = True,
        weights: Sequence[float | None] | None = None,
        labels: Sequence[str | None] | None = None,
    ) -> SpeciesInfluence:
        """Assemble the 16 slices and the composite from ``raw`` (never densifies)."""
        if not isinstance(raw, SpeciesBeamletRaw) or len(raw.species_accumulations) != len(
            SPECIES_AXIS
        ):
            raise ValueError("the beamlet run carries no species influence accumulations")
        kw: dict[str, Any] = {
            "grid_shape": grid_shape, "mass_g": mass_g, "n_batches": n_batches,
            "persist_batches": persist_batches, "weights": weights, "labels": labels,
        }  # fmt: skip

        def as_raw(accs: Sequence[BeamletAccumulation]) -> BeamletRaw:
            return BeamletRaw(raw.offsets, raw.group_size, raw.balances, tuple(accs),
                              raw.influence_grid)  # fmt: skip

        slices = tuple(
            InfluenceMatrix.from_accumulation(as_raw(a), threshold_rel=threshold_rel, **kw)
            for a in raw.species_accumulations
        )
        # raw.accumulations is the exact int64 slice sum: the composite is assembled from it and
        # truncated on ITS OWN (tau, its own measured discarded accounting, as in schema 1.1)
        return cls(
            InfluenceMatrix.from_accumulation(raw, threshold_rel=threshold_rel, **kw), slices
        )

    @classmethod
    def from_loaded(cls, loaded: LoadedResult) -> SpeciesInfluence:
        """Rehydrate the composite (the plain ``influence__*`` arrays) and the 16 slices
        (``influence__s<idx>__*``) of a loaded schema-1.2 ion + nuclear influence bundle, exactly.
        Refuses any other document with ``UnsupportedCombinationError``."""
        doc = loaded.doc
        if doc.get("kind") != "influence" or "species_axis" not in doc:
            raise UnsupportedCombinationError(
                "SpeciesInfluence.from_loaded needs an ion + nuclear bundle of kind 'influence' "
                "(schema 1.2)"
            )
        axis = tuple(dict(r) for r in doc["species_axis"])
        slices = tuple(
            InfluenceMatrix.from_loaded(loaded, species=slice_name(int(r["index"]))) for r in axis
        )
        return cls(InfluenceMatrix.from_loaded(loaded), slices, axis)

    def plan_dose(self, weights: Any = None) -> F64:
        """Composite plan dose [Gy] (the rules of :meth:`InfluenceMatrix.plan_dose`)."""
        return self.composite.plan_dose(weights)

    def plan_uncertainty(self, weights: Any = None) -> F64:
        """Standard error of the composite plan dose [Gy]."""
        return self.composite.plan_uncertainty(weights)

    def plan_dose_by_species(self, weights: Any = None) -> list[F64]:
        """The 16 plan-dose vectors of the species slices (same weights). At threshold
        tau = 0 their sum equals :meth:`plan_dose` to rounding (1e-12 of the maximum); for
        tau > 0 only the bound |composite - sum of truncated slices| <= n_sp tau (column maximum
        of the composite dose) applies."""
        return [m.plan_dose(weights) for m in self.slices]
