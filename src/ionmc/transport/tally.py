"""Partition-independent reduction of per-history tallies and diagnostics (V3-003B).

Every backend writes, for each history, one row of independently accumulated float64 tallies
and one row of int32 transport-limit counters (``COUNTER_NAMES``). The tally row has
``N_FIXED_TALLIES + 2 n_grids + n_channel_columns`` columns, in this order:

* the fixed tallies (``TALLY_NAMES``);
* the energy deposited outside each scoring grid (``n_grids`` columns);
* the quantization residual of each grid (``n_grids`` columns);
* with scoring channels (``n_channel_columns = C_res + 2``, 0 without channels; decision 0040,
  ``ionmc.transport.channels``): ``C_res`` quantization-residual columns, one per channel but N;
  then the column ``C_res`` with the number of lookup arguments outside their table axis
  (``lookup_out_of_domain``); then the column ``C_res + 1`` with ``path_bound_exceeded``, 1.0 for a
  history whose scored path length exceeded the per-history bound ``B_L`` on which the channel
  quanta rest, else 0.0 (summed over histories it is ``ChannelRaw.path_bound_exceeded``; a nonzero
  value invalidates the result).

Column numbers of the channel block count from its first column. ``rows_to_partial`` stores the
columns unchanged and ``merge_partials`` indexes the last two from the end
(``n_channel_columns - 2`` and ``n_channel_columns - 1``). A history's row depends only on that
history, so it does not depend on how histories are split into chunks, worker processes or
threads. The host reduces the rows *exactly*: the sum of the float64 values of a column is
held as a Shewchuk-style expansion (a list of floats whose exact sum is the exact sum of the
column), expansions of different chunks and workers are concatenated, and the result is the
correctly rounded exact sum (``math.fsum``). The reduced tallies are therefore bit-identical
for any partition of the histories (test T13); counters are integer sums.

The per-voxel energy-deposit grids are int64 fixed-point accumulators (quantum ``QUANTUM_MEV`` =
2**-30 MeV): each deposit piece (see the track-length scoring in ``ionmc.transport.reference``)
is rounded to the nearest quantum by a deterministic function of the piece and added with an
integer (associative) addition, so the grids are bit-identical for any partition of the
histories and across chunk sizes and worker processes on one device kind (CPU against CUDA
is compared statistically, T12, never bit for bit). The rounding
error is at most q/2 per piece (random walk q/2 sqrt(N) over N pieces in a voxel) and is
tallied per history and grid (``quantization`` columns) so that the energy balance closes.
Conversion to float64 and the sum over workers happen at the reduction.

The scoring channels (decision 0040) are int64 accumulators ``acc[B, sum_c size_c]`` with the same
associativity argument; they are summed over chunks and workers as exact integers.

Diagnostic arrays are per history (end state) and per step (trace); they are concatenated in
history order.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np
from numpy.typing import NDArray

END_CUTOFF = 0
END_ESCAPED = 1
END_TRUNCATED = 2
END_SOURCE_REJECTED = 3
END_MISSED_WORLD = 4

TRACE_COLUMNS = (
    "history",
    "step",
    "ix",
    "iy",
    "iz",
    "reason",
    "blocks",
    "attempts",
    "x_mm",
    "y_mm",
    "z_mm",
    "ux",
    "uy",
    "uz",
    "energy_mev",
    "deposit_mev",
    "step_mm",
)
"""Columns of the per-step trace (state after the step; ``blocks`` is the number of Philox
blocks drawn by the history so far, ``reason`` the step-limit reason of the shared
``select_step`` (0 geometry, 1 energy loss, 2 range, 3 maximum step)). The first eight columns
are discrete (``TRACE_N_DISCRETE``), the last nine continuous."""
TRACE_N_DISCRETE = 8
TRACE_N_CONTINUOUS = len(TRACE_COLUMNS) - TRACE_N_DISCRETE

COUNTER_NAMES = (
    "step_truncation",
    "stall",
    "straggling_rejection",
    "genealogy_overflow",
    "queue_overflow",
    "source_energy_out_of_range",
    "energy_inversion",
    "accumulator_overflow",
    "scoring_pieces_overflow",
)
TALLY_NAMES = ("initial", "cutoff", "step_deposit", "escaped", "truncated", "unaccounted")
N_FIXED_TALLIES = len(TALLY_NAMES)

NUCLEAR_TALLY_NAMES = (
    "nuclear_local",
    "nuclear_alpha_local",
    "nuclear_escaped_neutron",
    "nuclear_escaped_gamma",
    "nuclear_binding",
    "nuclear_imbalance",
)
"""Conditional tally block of a ``nuclear=True`` run (decision 0041 section 5): extra per-history
tally columns appended AFTER every other column (``TALLY_NAMES`` is never extended)."""
NUCLEAR_COUNTER_NAMES = ("majorant_violation", "nuclear_rejection_limit", "nuclear_conservation")
"""Conditional counter block of a ``nuclear=True`` run, appended after ``COUNTER_NAMES``."""
ION_COUNTER_NAMES = ("mcs_mapping_failure", "mcs_table_bracket_miss")
"""Conditional counter block of an ion run (z >= 2, decision 0043): ``mcs_mapping_failure``,
steps whose exact-Omega mapping of f_dM did not converge (status != 0; any nonzero value
invalidates the result), and ``mcs_table_bracket_miss``, steps of the table-accelerated root whose
initial tight bracket had no sign change (the widened or the full bracket was needed; a
performance diagnostic, it never invalidates a result; a step without a starting guess is not
counted). Appended after
``COUNTER_NAMES``; before ``NUCLEAR_COUNTER_NAMES`` in an ion + nuclear run (0047 section 9)."""

ION_NUCLEAR_COUNTER_NAMES = (
    "generation_cap_overflow",
    "fragment_above_domain",
    "secondary_proton_above_250",
    "partition_failure",
    "fragment_untabulated",
    "partition_lambda_fallback",
)
"""Counter block of an ion + nuclear run (decision 0047 section 9), appended after
``COUNTER_NAMES + ION_COUNTER_NAMES + NUCLEAR_COUNTER_NAMES``."""
ION_NUCLEAR_TALLY_NAMES = (
    "fragment_above_domain_energy",
    *(f"fragment_escaped_z{z}" for z in range(1, 9)),
    "secondary_energy_p",
    "secondary_energy_d",
    "secondary_energy_t",
    "m_num_p",
    "m_num_d",
    "m_num_t",
)
"""Tally block of an ion + nuclear run, appended after ``NUCLEAR_TALLY_NAMES`` (0047 section 9).
Only ``fragment_above_domain_energy`` is an additive term of the energy identity;
``fragment_escaped_z*`` are sub-terms of ``escaped``; ``secondary_energy_*`` and ``m_num_*`` (the
numerators of the omitted-interaction estimate M, section 6) are report-only."""

QUANTUM_MEV = 2.0**-30
"""Fixed-point quantum of the deposit grids [MeV]: every deposit piece is rounded to the nearest
multiple (``floor(x / q + 1/2)``, a deterministic function of the piece) and accumulated in int64,
so the grids are bit-identical for any partition of the histories."""
QUANTUM_SCALE = 2.0**30
MAX_QUANTA = 2**62
"""Capacity bound of one voxel accumulator in quanta (validated before, checked after a run)."""


@dataclass
class ChannelRaw:
    """Reduced scoring channels of a run (decision 0040): ``acc`` the int64 accumulators
    ``[B, sum_c size_c]`` in the quanta of the channels, ``residual[r]`` the exact total of the
    quantization residual column ``r`` (``sum(x - n q_c)`` over all pieces, float64) and
    ``lookup_out_of_domain`` the number of lookup arguments outside their table axis (a nonzero
    value invalidates the result) and ``path_bound_exceeded`` the number of histories whose scored
    path length exceeded the per-history bound ``B_L`` on which the quanta rest (a nonzero value
    invalidates the result: the capacity proof is conditional on this check, decision 0040)."""

    acc: NDArray[np.int64]
    residual: list[float]
    lookup_out_of_domain: int
    path_bound_exceeded: int = 0


@dataclass(frozen=True)
class BeamletBalance:
    """Exact energy balance of beamlet ``beamlet_id`` (V3-007): the totals of the per-history
    tally rows of ``h in [s_j, s_j + n_j)``, each the correctly rounded exact sum
    (:func:`exact_components` + ``math.fsum``), so that they are independent of any grouping.

    ``tallies`` holds ``TALLY_NAMES`` (+ ``NUCLEAR_TALLY_NAMES`` when nuclear); ``outside_mev``
    and ``quantization_mev`` one value per scoring grid, ``counters`` the int64 counter sums.
    ``in_grid_mev`` is ``(sum of all quanta of the influence grid) * QUANTUM_MEV`` (None without
    influence). The nuclear signed terms are in ``tallies`` (secondaries are booked to the history
    of their primary, so to this beamlet)."""

    beamlet_id: int
    n_histories: int
    tallies: dict[str, float]
    outside_mev: tuple[float, ...]
    quantization_mev: tuple[float, ...]
    counters: dict[str, int]
    in_grid_mev: float | None = None

    @property
    def deposited_mev(self) -> float:
        """``step_deposit + cutoff`` (+ ``nuclear_local`` of a nuclear run): what the grids of this
        beamlet receive or lose outside, before quantization."""
        return (
            self.tallies["step_deposit"]
            + self.tallies["cutoff"]
            + self.tallies.get("nuclear_local", 0.0)
        )

    @property
    def closure_residual_mev(self) -> float:
        """``initial`` minus every destination (``step_deposit``, ``cutoff``, ``escaped``,
        ``truncated``, ``unaccounted``, the nuclear destinations of a nuclear run and, in an ion +
        nuclear run, ``fragment_above_domain_energy``; 0047 section 9)."""
        t = self.tallies
        nuc = sum(
            t.get(k, 0.0)
            for k in (
                "nuclear_local",
                "nuclear_escaped_neutron",
                "nuclear_escaped_gamma",
                "nuclear_binding",
                "nuclear_imbalance",
                "fragment_above_domain_energy",  # additive destination of an ion + nuclear run
            )
        )
        dest = (
            t["step_deposit"] + t["cutoff"] + t["escaped"] + t["truncated"] + t["unaccounted"] + nuc
        )
        return t["initial"] - dest


@dataclass(frozen=True)
class BeamletAccumulation:
    """Sparse exact per-beamlet influence data of beamlet ``beamlet_id`` (the hand-over to the CSC
    conversion, V3-007 S4, which builds the CSC directly from these cells).

    ``voxel`` (int64 ``[nnz]``) are the sorted flat C-order indices of the influence-grid cells
    that hold a nonzero integer in any batch; ``batch_quanta`` (int64 ``[B, nnz]``, quanta of
    ``QUANTUM_MEV``, row = batch ``h mod B``) holds the per-batch integer sums of exactly the
    ``n_j`` histories of the beamlet in those cells. Cells outside ``voxel`` are exactly zero, so
    nothing is lost (also at threshold 0). Retained host memory is ``8 (B + 1) nnz`` bytes per
    beamlet instead of the dense ``8 B V_inf`` (plan section B.3); the backends convert each
    beamlet right after its group's reduction and drop the dense group copy."""

    beamlet_id: int
    voxel: NDArray[np.int64]
    batch_quanta: NDArray[np.int64]

    @classmethod
    def from_dense(cls, beamlet_id: int, dense: NDArray[np.int64]) -> BeamletAccumulation:
        """Sparsify one beamlet's dense ``int64[B, V_inf]`` accumulators (copies the kept cells)."""
        voxel = np.flatnonzero(np.any(dense != 0, axis=0)).astype(np.int64)
        return cls(beamlet_id, voxel, np.ascontiguousarray(dense[:, voxel], dtype=np.int64))

    def dense(self, v_inf: int) -> NDArray[np.int64]:
        """The dense ``int64[B, V_inf]`` accumulators (tests and diagnostics only)."""
        out = np.zeros((self.batch_quanta.shape[0], v_inf), dtype=np.int64)
        out[:, self.voxel] = self.batch_quanta
        return out

    @property
    def nnz(self) -> int:
        return int(self.voxel.shape[0])

    @property
    def nbytes(self) -> int:
        """Bytes held by the retained arrays."""
        return int(self.voxel.nbytes + self.batch_quanta.nbytes)


@dataclass
class BeamletRaw:
    """Per-beamlet output of a beamlet run: ``offsets`` (int64, ``s_j``), the effective
    ``group_size`` (None without influence), one :class:`BeamletBalance` per beamlet and, with
    influence, one :class:`BeamletAccumulation` per beamlet (in beamlet order, produced group by
    group; ``influence_grid`` is its name)."""

    offsets: NDArray[np.int64]
    group_size: int | None
    balances: tuple[BeamletBalance, ...]
    accumulations: tuple[BeamletAccumulation, ...] = ()
    influence_grid: str | None = None


@dataclass
class RawTransport:
    """Raw reduced output of a transport run (float64).

    ``meta`` holds backend facts (device, compile time, chunking, worker reports); it is not
    part of the physics result. ``channels`` is None without scoring channels.
    """

    edep_mev: list[NDArray[np.float64]]
    tallies: dict[str, float]
    outside_mev: list[float]
    counters: dict[str, int]
    quantization_mev: list[float] = field(default_factory=list)
    diagnostics: dict[str, Any] = field(default_factory=dict)
    meta: dict[str, Any] = field(default_factory=dict)
    channels: ChannelRaw | None = None
    beamlets: BeamletRaw | None = None


@dataclass
class HistoryDiagnostics:
    """End state of every history of a range and the per-step trace rows of the traced ones.

    ``trace_int`` (rows, 8) and ``trace_float`` (rows, 9) hold the trace rows of this range in
    history/step order (columns of ``TRACE_COLUMNS``). ``control_residual`` is the maximum over a
    history's steps of the snap displacement relative to the step and ``control_displacement`` the
    vector sum of its snap displacements [mm] (both zero unless ``truncated_hinge_diagnostic``).
    """

    end_position_mm: NDArray[np.float64]
    end_direction: NDArray[np.float64]
    end_energy_mev: NDArray[np.float64]
    end_code: NDArray[np.int8]
    control_residual: NDArray[np.float64]
    control_displacement: NDArray[np.float64]
    trace_int: NDArray[np.int32]
    trace_float: NDArray[np.float64]


@dataclass
class PartialTransport:
    """Result of the histories ``[h0, h1)`` (one chunk sequence of one worker).

    ``tally_components[c]`` is the exact-sum expansion of tally column ``c`` (``N_FIXED_TALLIES``
    fixed columns, then one per scoring grid for the outside deposit, then one per grid for the
    quantization residual ``sum(piece - quanta * q)`` of the deposits inside the grid);
    ``counter_sums`` the int64 sums of the counters; ``edep`` one ``(B, n_voxels)`` int64 array
    (quanta of ``QUANTUM_MEV``) per grid.
    """

    h0: int
    h1: int
    tally_components: list[list[float]]
    counter_sums: list[int]
    edep: list[NDArray[np.int64]]
    diagnostics: HistoryDiagnostics | None
    meta: dict[str, Any] = field(default_factory=dict)
    channel_acc: NDArray[np.int64] | None = None
    beamlets: BeamletRaw | None = None


def exact_components(values: NDArray[np.float64]) -> list[float]:
    """Floats whose exact sum equals the exact sum of ``values`` (all must be finite).

    Repeated correctly rounded sums of the residual (``math.fsum``) give a non-overlapping
    expansion; it ends when the residual rounds to zero, which for a sum of doubles means that
    it is exactly zero.
    """
    v = np.asarray(values, dtype=np.float64)
    if not np.all(np.isfinite(v)):
        raise ValueError("tally values must be finite")
    xs = v.reshape(-1).tolist()
    comps: list[float] = []
    for _ in range(64):
        s = math.fsum(xs + [-c for c in comps])
        if s == 0.0:
            return comps
        comps.append(s)
    raise ArithmeticError("exact summation did not terminate")  # pragma: no cover


def rows_to_partial(
    h0: int,
    h1: int,
    tally_rows: NDArray[np.float64],
    counter_rows: NDArray[np.int32],
    edep: list[NDArray[np.int64]],
    diagnostics: HistoryDiagnostics | None,
    meta: dict[str, Any] | None = None,
    channel_acc: NDArray[np.int64] | None = None,
) -> PartialTransport:
    """Reduce per-history rows ``(n, 6 + 2 G [+ C + 2])`` (fixed tallies, outside deposits,
    quantization residuals, and with scoring channels one residual column per channel but the
    count channels, the lookup out-of-domain count and the path-bound-exceeded flag) and
    ``(n, 9)`` (counters) of one range to a partial result."""
    return rows_to_partial_many(
        h0,
        h1,
        [exact_components(tally_rows[:, c]) for c in range(tally_rows.shape[1])],
        [int(x) for x in counter_rows.astype(np.int64).sum(axis=0)],
        edep,
        diagnostics,
        meta,
        channel_acc,
    )


def rows_to_partial_many(
    h0: int,
    h1: int,
    tally_components: list[list[float]],
    counter_sums: list[int],
    edep: list[NDArray[np.int64]],
    diagnostics: HistoryDiagnostics | None,
    meta: dict[str, Any] | None = None,
    channel_acc: NDArray[np.int64] | None = None,
) -> PartialTransport:
    """Assemble a :class:`PartialTransport` from already reduced pieces (chunked backends). The
    ``accumulator_overflow`` counter is set here: a voxel of ``edep`` or of a scoring channel at
    or above ``MAX_QUANTA`` (or negative, i.e. wrapped) invalidates the result."""
    counter_sums = list(counter_sums)
    grids = list(edep) + ([] if channel_acc is None else [channel_acc])
    bad = any(int(a.max()) >= MAX_QUANTA or int(a.min()) < 0 for a in grids if a.size)
    counter_sums[COUNTER_NAMES.index("accumulator_overflow")] += int(bad)
    return PartialTransport(
        h0, h1, tally_components, counter_sums, edep, diagnostics, dict(meta or {}), channel_acc
    )


def concat_partials(partials: list[PartialTransport]) -> PartialTransport:
    """One partial result for the contiguous range covered by ``partials`` (exact: expansions are
    concatenated, counters and integer grids are summed; diagnostics are dropped). Fails closed on
    gaps or overlaps."""
    parts = sorted(partials, key=lambda p: p.h0)
    if not parts:
        raise ValueError("no partial results")
    for a, b in zip(parts, parts[1:], strict=False):
        if a.h1 != b.h0:
            raise ValueError(f"partial results are not contiguous: {a.h1} then {b.h0}")
    n_cols = len(parts[0].tally_components)
    comps = [[c for p in parts for c in p.tally_components[col]] for col in range(n_cols)]
    counters = [sum(p.counter_sums[i] for p in parts) for i in range(len(parts[0].counter_sums))]
    edep = []
    for g in range(len(parts[0].edep)):
        acc = np.zeros_like(parts[0].edep[g], dtype=np.int64)
        for p in parts:
            acc += p.edep[g]
        edep.append(acc)
    chan = None
    if parts[0].channel_acc is not None:
        chan = np.zeros_like(parts[0].channel_acc, dtype=np.int64)
        for p in parts:
            assert p.channel_acc is not None
            chan += p.channel_acc
    return PartialTransport(parts[0].h0, parts[-1].h1, comps, counters, edep, None, {}, chan)


def merge_partials(
    partials: list[PartialTransport],
    n_histories: int,
    n_grids: int,
    n_channel_columns: int = 0,
    nuclear: bool = False,
    ion: bool = False,
    ion_nuclear: bool = False,
) -> RawTransport:
    """Reduce the partial results of a complete, contiguous partition of ``[0, n_histories)``.

    ``n_channel_columns`` is 0 without scoring channels, else ``C + 2``: the residual columns of
    the ``C`` channels with a residual, the lookup out-of-domain count and the number of histories
    whose path exceeded the bound ``B_L``.

    ``nuclear`` (a ``nuclear=True`` run) adds the conditional blocks: the ``NUCLEAR_TALLY_NAMES``
    columns after all others and the ``NUCLEAR_COUNTER_NAMES`` counters after ``COUNTER_NAMES``;
    they appear in ``tallies`` / ``counters`` only then. ``ion`` (a z >= 2 run) appends
    ``ION_COUNTER_NAMES`` after ``COUNTER_NAMES``. ``ion_nuclear`` (an ion + nuclear run, with
    ``ion`` and ``nuclear`` both set) adds ``ION_NUCLEAR_TALLY_NAMES`` columns after the nuclear
    block and ``ION_NUCLEAR_COUNTER_NAMES`` last: counter order ``COUNTER_NAMES``,
    ``ION_COUNTER_NAMES``, ``NUCLEAR_COUNTER_NAMES``, ``ION_NUCLEAR_COUNTER_NAMES`` (0047 sec. 9).

    Fails closed (``ValueError``) for gaps, overlaps, a different number of columns or grids.
    """
    parts = sorted(partials, key=lambda p: p.h0)
    pos = 0
    for p in parts:
        if p.h0 != pos or p.h1 < p.h0:
            raise ValueError(
                f"partial results do not tile [0, {n_histories}): gap or overlap at {pos}"
            )
        pos = p.h1
    if pos != n_histories:
        raise ValueError(f"partial results cover [0, {pos}), expected [0, {n_histories})")
    n_nuc_t = len(NUCLEAR_TALLY_NAMES) if nuclear else 0
    n_ion_nuc_t = len(ION_NUCLEAR_TALLY_NAMES) if ion_nuclear else 0
    counter_names = (
        COUNTER_NAMES
        + (ION_COUNTER_NAMES if ion else ())
        + (NUCLEAR_COUNTER_NAMES if nuclear else ())
        + (ION_NUCLEAR_COUNTER_NAMES if ion_nuclear else ())
    )
    n_cols = N_FIXED_TALLIES + 2 * n_grids + n_channel_columns + n_nuc_t + n_ion_nuc_t
    for p in parts:
        if (p.channel_acc is not None) != (n_channel_columns > 0):
            raise ValueError("partial result and configuration disagree about scoring channels")
    for p in parts:
        if (
            len(p.tally_components) != n_cols
            or len(p.counter_sums) != len(counter_names)
            or len(p.edep) != n_grids
        ):
            raise ValueError("partial result has the wrong number of tally columns or grids")
    totals = [math.fsum(c for p in parts for c in p.tally_components[col]) for col in range(n_cols)]
    counters = {
        name: int(sum(p.counter_sums[i] for p in parts)) for i, name in enumerate(counter_names)
    }
    edep = []
    for g in range(n_grids):
        acc = np.zeros_like(parts[0].edep[g], dtype=np.int64)
        for p in parts:  # integer sums are associative: any order gives the same grid
            acc += p.edep[g]
        edep.append(acc.astype(np.float64) * QUANTUM_MEV)
    tallies = dict(zip(TALLY_NAMES, totals[:N_FIXED_TALLIES], strict=True))
    if nuclear:
        nuc_cols = totals[n_cols - n_ion_nuc_t - n_nuc_t : n_cols - n_ion_nuc_t]
        tallies.update(zip(NUCLEAR_TALLY_NAMES, nuc_cols, strict=True))
    if ion_nuclear:
        tallies.update(zip(ION_NUCLEAR_TALLY_NAMES, totals[n_cols - n_ion_nuc_t :], strict=True))
    base = N_FIXED_TALLIES + 2 * n_grids
    channels = None
    if n_channel_columns > 0:
        chan = np.zeros_like(parts[0].channel_acc, dtype=np.int64)
        for p in parts:
            assert p.channel_acc is not None
            chan += p.channel_acc
        channels = ChannelRaw(
            acc=chan,
            residual=totals[base : base + n_channel_columns - 2],
            lookup_out_of_domain=int(round(totals[base + n_channel_columns - 2])),
            path_bound_exceeded=int(round(totals[base + n_channel_columns - 1])),
        )
    return RawTransport(
        edep_mev=edep,
        tallies=tallies,
        outside_mev=totals[N_FIXED_TALLIES : N_FIXED_TALLIES + n_grids],
        quantization_mev=totals[N_FIXED_TALLIES + n_grids : base],
        counters=counters,
        channels=channels,
    )


def merge_nuclear_diagnostics(blocks: list[dict[str, Any]]) -> dict[str, Any]:
    """Sum the per-target nuclear event records (``events``, ``light`` counts per species,
    ``residual`` counts by ``"Z_r,A_r"``) of several partial results."""
    out: dict[str, Any] = {}
    for blk in blocks:
        for tgt, rec in blk.items():
            o = out.setdefault(
                tgt, {"events": 0, "light": dict.fromkeys(rec["light"], 0), "residual": {}}
            )
            o["events"] += rec["events"]
            for k, v in rec["light"].items():
                o["light"][k] += v
            for k, v in rec["residual"].items():
                o["residual"][k] = o["residual"].get(k, 0) + v
    return out


def build_diagnostics(
    partials: list[PartialTransport],
    track_end_positions: bool,
    escape_records: bool,
    trace_histories: int,
) -> dict[str, Any]:
    """Diagnostics dictionary (the keys of the reference backend) from the partial results."""
    parts = sorted(partials, key=lambda p: p.h0)
    out: dict[str, Any] = {}
    nuc = [p.meta["nuclear_diagnostics"] for p in parts if "nuclear_diagnostics" in p.meta]
    if nuc:  # nuclear event counts per table target (sum over the partials)
        out["nuclear"] = merge_nuclear_diagnostics(nuc)
    if not (track_end_positions or escape_records or trace_histories > 0):
        return out
    diags = []
    for p in parts:
        if p.diagnostics is None:
            raise ValueError("diagnostics were requested but a partial result has none")
        diags.append(p.diagnostics)
    pos = np.concatenate([d.end_position_mm for d in diags], axis=0)
    direc = np.concatenate([d.end_direction for d in diags], axis=0)
    energy = np.concatenate([d.end_energy_mev for d in diags])
    code = np.concatenate([d.end_code for d in diags])
    if track_end_positions:
        out["end_position_mm"] = pos
        out["end_code"] = code
        out["end_direction"] = direc
        out["control_residual"] = np.concatenate([d.control_residual for d in diags])
        out["control_displacement"] = np.concatenate([d.control_displacement for d in diags])
        out["end_energy_mev"] = energy
    if escape_records:
        sel = np.nonzero(code == END_ESCAPED)[0]
        out["escape_history"] = sel.astype(np.int64)
        out["escape_position_mm"] = pos[sel]
        out["escape_direction"] = direc[sel]
        out["escape_energy_mev"] = energy[sel]
    if trace_histories > 0:
        ti = np.concatenate([d.trace_int for d in diags], axis=0)
        tf = np.concatenate([d.trace_float for d in diags], axis=0)
        table = np.concatenate([ti.astype(np.float64), tf], axis=1)
        out["trace"] = {name: table[:, i] for i, name in enumerate(TRACE_COLUMNS)}
        out["trace_columns"] = TRACE_COLUMNS
        k = min(trace_histories, len(code))
        out["trace_end_history"] = np.arange(k, dtype=np.int64)
        out["trace_end_code"] = code[:k].astype(np.int64)
        out["trace_end_energy_mev"] = energy[:k]
    return out
