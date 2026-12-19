"""V3-009 B1 phase 4: the warp-cpu float64 ion + nuclear round driver (plan A-8 row PAR-HIST).

CAP-B1: this module is an INTERNAL qualification entry only.  The public contract still refuses
``warp-cpu`` + ion nuclear (``config.validate``); ``run_qualification`` is the only way in, it
persists nothing and marks the partial ``backend_qualification = "b1-unqualified"``.

[2026-12-16, CAP-B1 flip] The two sentences above describe ``run_qualification``, which stays the
internal qualification entry.  The public contract now accepts ``warp-cpu`` float64 pencil-source
ion + nuclear (``config.validate``); ``run_public_range`` is the public entry, called only by
``transport.run.run_range``, and marks every partial with ``BACKEND_QUALIFICATION``.

One round = one launch of ``ion_nuclear_transport`` over the active history rows (one thread per
history, a per-history LIFO particle stack on the device).  The kernel returns at an accepted
candidate (an EVENT exit), at a mapping error, or when the history is done.  The host then runs
each event with the unchanged pure functions of ``ion_event_host`` (the same code the Python
reference runs, on the same Philox blocks), replays the outcome on :class:`_WarpSink` (counters
and tallies into the per-history rows, point deposits queued for the next launch, children pushed
onto the history's device stack) and the next round continues.  Every per-history accumulation
therefore happens in the reference order.  Not a clinical claim."""

from __future__ import annotations

import time
from typing import Any

import numpy as np
import warp as wp

from ionmc._wpfunc import python_twin
from ionmc.errors import UnsupportedCombinationError
from ionmc.physics.kinematics import make_kinematics
from ionmc.physics.nuclear import make_nuclear
from ionmc.rng.philox import PURPOSE_NUCLEAR, draw_block, key_from_seed, u01_py
from ionmc.species import PSEUDO_BASE
from ionmc.transport import ion_event_host
from ionmc.transport import ion_nuclear_device as DV
from ionmc.transport.channel_device import empty_channel_data, make_channel_data
from ionmc.transport.ion_event_host import (
    IonEventContext,
    IonEventOutcome,
    IonEventRequest,
    apply_ion_event_outcome,
    partition_failure_resume,
)
from ionmc.transport.ion_nuclear_kernel import (
    COUNTER_COLUMNS,
    END_NUCLEAR,
    PEND_CAPACITY,
    SLOT_EVENT,
    SLOT_MAP_ERROR,
    SLOT_RESUME,
    STACK_DEPTH,
    TALLY_NUCLEAR_COLUMNS,
    make_ion_nuclear_kernel,
)
from ionmc.transport.ion_nuclear_support import (
    build_ion_chan_ext,
    build_ion_ctl,
    make_ion_support,
    n_sub_path_columns,
)
from ionmc.transport.run import channel_columns
from ionmc.transport.tally import (
    N_FIXED_TALLIES,
    TALLY_NAMES,
    TRACE_N_CONTINUOUS,
    TRACE_N_DISCRETE,
    HistoryDiagnostics,
    PartialTransport,
    rows_to_partial,
)

wp.config.log_level = wp.LOG_WARNING

_N_SLICES = 16  # reference.N_SPECIES_SLICES (2 (Z - 1) + class, Z <= 8)
_CTR = {name: i for i, name in enumerate(COUNTER_COLUMNS)}
_NT = {name: i for i, name in enumerate(TALLY_NUCLEAR_COLUMNS)}
_FT = {name: i for i, name in enumerate(TALLY_NAMES)}


def event_record(req: IonEventRequest, out: IonEventOutcome) -> dict[str, Any]:
    """Backend-neutral record of one executed ion event for the PAR-HIST comparison: the discrete
    fields (``d``) and the floating point fields (``f``) separately, keyed by the particle and
    the event base block.  Tolerates the stub outcome of a forced partition failure."""
    ev = out.event
    d: list[Any] = [
        out.status,
        out.element_index,
        getattr(ev, "node", None),
        getattr(ev, "za_f", None),
        getattr(ev, "counts", None),
        getattr(ev, "n_draws", None),
        out.lambda_fallback,
        out.conservation_violation,
        out.child_generation,
    ]
    f: list[float] = [req.t1, *req.pos, *req.direction]
    for name in ("t_res_mev", "e_star_mev", "q_mev", "lam"):
        f.append(float(getattr(ev, name, 0.0)))
    f += [out.t_sum, out.local, out.q_mev, out.miss]
    for p in out.products:
        d.append((p.species_id, p.z, p.a, int(p.disposition), p.cid, p.birth_order))
        f.append(p.t)
    return {"key": (req.history, req.gid, req.nc), "d": d, "f": f}


class _WarpSink:
    """Side-effect sink of one event of one history row: the same operations as the reference
    sink, on the per-history rows of the device arrays (numpy views of the same memory)."""

    __slots__ = ("gen", "row", "run", "z")

    def __init__(self, run: IonNuclearWarpRunner, row: int, parent_z: int, parent_gen: int) -> None:
        self.run, self.row, self.z, self.gen = run, row, parent_z, parent_gen

    def count(self, name: str, k: int) -> None:
        self.run._v["counter_rows"][self.row, _CTR[name]] += k

    def ntally(self, name: str, x: float) -> None:
        self.run._v["tally_rows"][self.row, self.run._col_nt + _NT[name]] += x

    def tally(self, name: str, x: float) -> None:
        self.run._v["tally_rows"][self.row, _FT[name]] += x

    def deposit_point(
        self, pos: tuple[float, float, float], e: float, species: int, gen: int
    ) -> None:
        v, r = self.run._v, self.row
        j = int(v["pend_n"][r])
        if j >= PEND_CAPACITY:
            raise RuntimeError("pending deposit buffer overflow (design bound 17 per event)")
        if species < PSEUDO_BASE:
            sl = 2 * (self.run._z_of[species] - 1) + (1 if gen > 0 else 0)
            ch_sp = species
        else:  # nuclear_local: booked to the interacting parent, channel species 64
            sl = 2 * (self.z - 1) + (1 if self.gen > 0 else 0)
            ch_sp = PSEUDO_BASE
        v["pend_f"][r, j, :] = (pos[0], pos[1], pos[2], e)
        v["pend_i"][r, j, :] = (sl, ch_sp, gen)
        v["pend_n"][r] = j + 1

    def push(self, entry: tuple[float, ...]) -> bool:
        v, r = self.run._v, self.row
        n = int(v["stk_n"][r])
        if n >= STACK_DEPTH:
            return False
        v["stk_f"][r, n, :] = (*entry[0:7], entry[13])
        v["stk_i"][r, n, :] = [int(x) for x in entry[7:13]]
        v["stk_n"][r] = n + 1
        return True


class IonNuclearWarpRunner:
    """Round driver of the warp-cpu float64 ion + nuclear backend (internal, CAP-B1)."""

    def __init__(
        self,
        eff: Any,
        *,
        device: str = "cpu",
        chunk: int = 1024,
        record_events: bool = False,
    ) -> None:
        cfg = eff.requested
        if str(device) != "cpu":
            raise UnsupportedCombinationError("the B1 ion nuclear backend runs on warp-cpu only")
        if cfg.run.precision != "float64":
            raise UnsupportedCombinationError("the B1 ion nuclear backend is float64 only")
        if eff.ion_nuclear is None:
            raise UnsupportedCombinationError("the B1 backend needs an ion + nuclear run")
        if eff.nuclear is not None:
            raise UnsupportedCombinationError("the proton nuclear model is not part of B1")
        if cfg.influence is not None:
            raise UnsupportedCombinationError("B1 supports no influence accumulation")
        if cfg.physics.truncated_hinge_diagnostic:
            raise UnsupportedCombinationError("truncated_hinge_diagnostic is not part of B1")
        if chunk < 1:
            raise ValueError("chunk must be >= 1")
        self.eff, self.device, self.chunk = eff, str(device), int(chunk)
        self.record_events = record_events
        self.events: list[dict[str, Any]] = []
        it = eff.ion_nuclear
        self.it = it
        self._z_of = it.z_of
        self.pack = DV.cached_ion_nuclear_device(it, eff, device=self.device)
        self.meta = self.pack.host_meta
        self.primary_slot = int(self.pack.arrays["slot_of_sid"].numpy()[it.primary_id])
        try:  # a beamlet set (anything but a pencil source) is refused by the control builder
            build_ion_ctl(eff, self.primary_slot)
        except ValueError as exc:
            raise UnsupportedCombinationError(f"B1 supports a pencil source only: {exc}") from exc
        self.key = key_from_seed(cfg.run.seed)
        frag_local = "fragments_local" in cfg.physics.nuclear_control.split("+")
        self.ctx = IonEventContext(
            it,
            frag_local,
            python_twin(make_kinematics),
            float,
            python_twin(make_nuclear),
            {i: float(p.mass_mev) for i, p in it.species.items()},
            {},
        )
        self.n_g = len(cfg.scoring)
        self._col_chan = N_FIXED_TALLIES + 2 * self.n_g
        self.n_chan_cols = channel_columns(eff)
        self._col_nt = self._col_chan + self.n_chan_cols
        self.n_cols = self._col_nt + len(TALLY_NUCLEAR_COLUMNS)
        self.n_sub = n_sub_path_columns(eff)
        diag = cfg.diagnostics
        self.want_diag = bool(
            diag.track_end_positions or diag.escape_records or diag.trace_histories > 0
        )
        t0 = time.perf_counter()
        self.kernel = make_ion_nuclear_kernel(self.want_diag, False, self.meta.map_eval)
        wp.load_module(self.kernel.module, device=self.device)
        self.compile_s = time.perf_counter() - t0
        self._runs = 0
        self._v: dict[str, Any] = {}
        geo = eff.geometry
        self._sizes = [g.n_voxels for g in cfg.scoring]
        self._offs = np.concatenate(([0], np.cumsum(self._sizes)[:-1])).astype(np.int64)
        self._total_vox = int(sum(self._sizes))

        def f64(a: Any) -> Any:
            return wp.array(
                np.ascontiguousarray(a, dtype=np.float64), dtype=wp.float64, device=self.device
            )

        self._mat: Any = wp.array(
            np.ascontiguousarray(geo.material_index), dtype=wp.int32, device=self.device
        )
        self._dens = f64(geo.densities_g_cm3())
        self._g_origin = f64([list(g.origin_mm) for g in cfg.scoring])
        self._g_spacing = f64([list(g.spacing_mm) for g in cfg.scoring])
        self._g_inv = f64([[1.0 / x for x in g.spacing_mm] for g in cfg.scoring])
        self._g_shape: Any = wp.array(
            np.array([list(g.shape) for g in cfg.scoring], dtype=np.int64),
            dtype=int,
            device=self.device,
        )
        self._g_off: Any = wp.array(self._offs, dtype=int, device=self.device)
        self._cx = build_ion_chan_ext(eff, self.meta, self.device)

    # -- one history range ----------------------------------------------------------------
    def run_range(self, h0: int, h1: int) -> PartialTransport:
        t_start = time.perf_counter()
        eff, cfg, dev = self.eff, self.eff.requested, self.device
        n = h1 - h0
        n_b = cfg.run.n_batches
        sup = make_ion_support()
        ctl = build_ion_ctl(eff, self.primary_slot, trace_h0=h0)
        if eff.channels is None:
            chan = empty_channel_data(sup.S, dev)
        else:
            chan = make_channel_data(
                sup.S, eff.channels, eff.tables, n_batches=n_b, n_grids=self.n_g,
                a_nucleon=int(self.it.species[self.it.primary_id].a),
                species_id=int(self.it.primary_id),
                generation=0, device=dev,
            )  # fmt: skip
        edep = wp.zeros((n_b, self._total_vox), dtype=wp.int64, device=dev)
        edep_sp = wp.zeros((n_b, _N_SLICES, self._total_vox), dtype=wp.int64, device=dev)
        k_loc = max(0, min(h1, int(cfg.diagnostics.trace_histories)) - h0)
        if self.want_diag:
            t_shape = (max(k_loc, 1), eff.max_steps if k_loc else 1)
            trace_i = wp.zeros((*t_shape, TRACE_N_DISCRETE), dtype=wp.int32, device=dev)
            trace_f = wp.zeros((*t_shape, TRACE_N_CONTINUOUS), dtype=wp.float64, device=dev)
        else:
            trace_i = wp.zeros((1, 1, TRACE_N_DISCRETE), dtype=wp.int32, device=dev)
            trace_f = wp.zeros((1, 1, TRACE_N_CONTINUOUS), dtype=wp.float64, device=dev)
        trace_n = wp.zeros(max(k_loc, 1), dtype=wp.int32, device=dev)
        dbg_n = wp.zeros(1, dtype=wp.int32, device=dev)
        dbg_i = wp.zeros((1, 10), dtype=wp.int32, device=dev)
        dbg_f = wp.zeros((1, 18), dtype=wp.float64, device=dev)

        tally_all = np.zeros((n, self.n_cols), dtype=np.float64)
        counter_all = np.zeros((n, len(COUNTER_COLUMNS)), dtype=np.int32)
        end_state_all = np.zeros((n, 11), dtype=np.float64)
        end_code_all = np.full(n, -1, dtype=np.int32)
        rounds: list[int] = []
        shared = (
            ctl, self.pack.data, chan, self._cx, self._mat, self._dens, self._g_origin,
            self._g_spacing, self._g_inv, self._g_shape, self._g_off,
        )  # fmt: skip
        for c0 in range(0, n, self.chunk):
            nc_rows = min(self.chunk, n - c0)
            rounds.append(
                self._run_chunk(
                    h0 + c0,
                    nc_rows,
                    shared,
                    edep,
                    edep_sp,
                    trace_i,
                    trace_f,
                    trace_n,
                    (dbg_n, dbg_i, dbg_f),
                    tally_all[c0 : c0 + nc_rows],
                    counter_all[c0 : c0 + nc_rows],
                    end_state_all[c0 : c0 + nc_rows],
                    end_code_all[c0 : c0 + nc_rows],
                    chan,
                )  # fmt: skip
            )
        wp.synchronize()
        edep_np = edep.numpy().astype(np.int64)
        edep_grids = [
            edep_np[:, int(o) : int(o) + s].copy()
            for o, s in zip(self._offs, self._sizes, strict=True)
        ]
        sp_np = edep_sp.numpy().astype(np.int64)
        species_edep = [
            sp_np[:, :, int(o) : int(o) + s].copy()
            for o, s in zip(self._offs, self._sizes, strict=True)
        ]
        diagnostics = None
        if self.want_diag:
            if k_loc:
                tn = trace_n.numpy()
                ti, tf = trace_i.numpy(), trace_f.numpy()
                trace_int = np.concatenate([ti[k, : tn[k]] for k in range(k_loc)], axis=0)
                trace_float = np.concatenate([tf[k, : tn[k]] for k in range(k_loc)], axis=0)
            else:
                trace_int = np.zeros((0, TRACE_N_DISCRETE), dtype=np.int32)
                trace_float = np.zeros((0, TRACE_N_CONTINUOUS))
            unset = end_code_all < 0  # no end record: NaN defaults, as the reference
            pos, dirn, en = (
                end_state_all[:, 0:3].copy(),
                end_state_all[:, 3:6].copy(),
                end_state_all[:, 6].copy(),
            )
            pos[unset] = np.nan
            dirn[unset] = np.nan
            en[unset] = np.nan
            diagnostics = HistoryDiagnostics(
                end_position_mm=pos,
                end_direction=dirn,
                end_energy_mev=en,
                end_code=end_code_all.astype(np.int8),
                control_residual=np.zeros(n),
                control_displacement=np.zeros((n, 3)),
                trace_int=trace_int,
                trace_float=trace_float,
            )
        channel_acc = None if eff.channels is None else chan.acc.numpy().astype(np.int64)
        part = rows_to_partial(
            h0, h1, tally_all, counter_all, edep_grids, diagnostics, channel_acc=channel_acc
        )
        part.meta["species_edep"] = species_edep
        part.meta["device"] = str(wp.get_device(dev))
        part.meta["compile_s"] = self.compile_s if self._runs == 0 else 0.0
        part.meta["rounds"] = rounds
        part.meta["total_s"] = time.perf_counter() - t_start
        self._runs += 1
        return part

    def _run_chunk(
        self, hc: int, n: int, shared: tuple[Any, ...], edep: Any, edep_sp: Any, trace_i: Any,
        trace_f: Any, trace_n: Any, dbg: tuple[Any, ...], tally_out: Any, counter_out: Any,
        end_state_out: Any, end_code_out: Any, chan: Any,
    ) -> int:  # fmt: skip
        dev, it = self.device, self.it
        pk = [
            ("stk_f", (n, STACK_DEPTH, 8), wp.float64), ("stk_i", (n, STACK_DEPTH, 6), wp.int32),
            ("stk_n", (n,), wp.int32), ("pend_n", (n,), wp.int32),
            ("pend_f", (n, PEND_CAPACITY, 4), wp.float64),
            ("pend_i", (n, PEND_CAPACITY, 3), wp.int32), ("slot", (n,), wp.int32),
            ("ps_f", (n, 16), wp.float64), ("ps_i", (n, 16), wp.int32),
            ("tally_rows", (n, self.n_cols), wp.float64),
            ("counter_rows", (n, len(COUNTER_COLUMNS)), wp.int32),
            ("hpath", (n, 1 + max(self.n_sub, 1)), wp.float64), ("hflag", (n, 2), wp.int32),
            ("end_state", (n, 11), wp.float64),
        ]  # fmt: skip
        z: dict[str, Any] = {k: wp.zeros(s, dtype=t, device=dev) for k, s, t in pk}
        z["end_code"] = wp.array(np.full(n, -1, dtype=np.int32), dtype=wp.int32, device=dev)
        z["hist_h"] = wp.array((hc + np.arange(n)).astype(np.uint32), dtype=wp.uint32, device=dev)
        z["fresh"] = wp.array(np.ones(n, dtype=np.int32), dtype=wp.int32, device=dev)
        v = {k: a.numpy() for k, a in z.items()}  # zero-copy views on the CPU device
        self._v = v
        n_rounds = 0
        act_np = np.arange(n, dtype=np.int32)
        seed_h = hc
        while act_np.size:
            act: Any = wp.array(act_np, dtype=wp.int32, device=dev)
            inputs = [
                *shared, act, z["hist_h"], z["fresh"], z["stk_f"], z["stk_i"], z["stk_n"],
                z["pend_n"], z["pend_f"], z["pend_i"], z["slot"], z["ps_f"], z["ps_i"], edep,
                edep_sp, z["tally_rows"], z["counter_rows"], z["hpath"], z["hflag"],
                z["end_state"], z["end_code"], trace_i, trace_f, trace_n, *dbg,
            ]  # fmt: skip
            wp.launch(self.kernel, dim=int(act_np.size), inputs=inputs, device=dev)
            wp.synchronize()
            n_rounds += 1
            v["fresh"][:] = 0
            slot = v["slot"]
            bad = np.nonzero(slot == SLOT_MAP_ERROR)[0]
            if bad.size:
                k = int(v["ps_i"][bad[0], 1])
                self.pack.require_slot(k)
                raise RuntimeError(f"mapping error of species slot {k} without a stored failure")
            for row in np.nonzero(slot == SLOT_EVENT)[0]:
                self._event(int(row), seed_h + int(row), it)
            act_np = np.nonzero((slot == SLOT_RESUME) | (v["stk_n"] > 0) | (v["pend_n"] > 0))[
                0
            ].astype(np.int32)
        if self.n_chan_cols:  # global path bound or any LS2 sub-accumulator bound exceeded
            flag = (v["hflag"][:, 0] != 0) | (v["hflag"][:, 1] != 0)
            v["tally_rows"][flag, self._col_chan + self.n_chan_cols - 1] = 1.0
        tally_out[:] = v["tally_rows"]
        counter_out[:] = v["counter_rows"]
        end_state_out[:] = v["end_state"]
        end_code_out[:] = v["end_code"]
        return n_rounds

    def _event(self, row: int, h: int, it: Any) -> None:
        v = self._v
        ps_i, ps_f = v["ps_i"][row], v["ps_f"][row]
        sid, gid, gen = int(ps_i[0]), int(ps_i[2]), int(ps_i[3])
        pos = (float(ps_f[0]), float(ps_f[1]), float(ps_f[2]))
        direction = (float(ps_f[3]), float(ps_f[4]), float(ps_f[5]))
        t1 = float(ps_f[6])
        nc = int(ps_i[7])
        sp = it.species[sid]
        req = IonEventRequest(
            h, gid, gen, sid, -1, nc, float(ps_f[9]), t1, pos, direction,
            (int(ps_i[4]), int(ps_i[5]), int(ps_i[6])), int(sp.z), int(sp.a),
        )  # fmt: skip
        rows = it.rows[sid][int(ps_i[12])]  # the SAME objects as the reference (ctx.lng keys by id)
        key = self.key

        def block(b: int) -> list[float]:
            return [u01_py(x, "float64") for x in draw_block(key, h, gid, b, PURPOSE_NUCLEAR)]

        out = ion_event_host.ion_event_outcome(self.ctx, req, rows, block)
        ok = apply_ion_event_outcome(out, _WarpSink(self, row, int(sp.z), gen))
        if self.record_events:
            self.events.append(event_record(req, out))
        if ok:
            if gen == 0:  # the primary ended in the event: end record END_NUCLEAR
                v["end_state"][row, 0:3] = pos
                v["end_state"][row, 3:6] = direction
                v["end_state"][row, 6] = t1
                v["end_state"][row, 7:11] = 0.0
                v["end_code"][row] = END_NUCLEAR
            v["slot"][row] = 0
        else:  # partition_failure: the parent continues with a resampled optical depth
            nc2, lam = partition_failure_resume(nc, block)
            ps_i[7] = nc2
            ps_f[8] = lam
            v["slot"][row] = SLOT_RESUME


def run_qualification(eff: Any, h0: int, n: int, *, device: str = "cpu") -> PartialTransport:
    """The ONLY entry point of the B1 backend: transport histories ``[h0, h0 + n)`` of the
    ion + nuclear configuration ``eff`` on warp-cpu float64.  No Simulation, CLI, config or
    persistence wiring; nothing is written to disk."""
    part = IonNuclearWarpRunner(eff, device=device).run_range(h0, h0 + n)
    part.meta["backend_qualification"] = "b1-unqualified"
    return part


QUALIFICATION_EVIDENCE_SHA = "0fe30eb8145ef931e2ab8ae6c0db0e5273204c54"
BACKEND_QUALIFICATION = (
    "qualified: plan v3-009 A-8 B1 rows (PY-REF, PAR-FN, PAR-HIST, PERF at 8a9570d1; "
    "PAR-STAT-B per A-9 at 36b0d632), evidence " + QUALIFICATION_EVIDENCE_SHA
)
_RUNNER_CACHE_KEY = "ion_nuclear_warp_runner"


def run_public_range(
    eff: Any, h0: int, h1: int, cache: dict[str, Any] | None = None
) -> PartialTransport:
    """The public warp-cpu float64 ion + nuclear entry (CAP-B1 flip): transport histories
    ``[h0, h1)`` of ``eff`` and mark the partial with ``BACKEND_QUALIFICATION``.  Called by
    ``transport.run.run_range`` only; the runner is reused across calls of one ``Simulation`` via
    ``cache``."""
    if eff.backend != "warp-cpu":
        raise UnsupportedCombinationError(
            f"run_public_range serves backend 'warp-cpu' only, not {eff.backend!r}"
        )
    runner = None if cache is None else cache.get(_RUNNER_CACHE_KEY)
    if runner is None or runner.eff is not eff:
        runner = IonNuclearWarpRunner(eff, device="cpu")
        if cache is not None:
            cache[_RUNNER_CACHE_KEY] = runner
    part = runner.run_range(h0, h1)
    part.meta["backend_qualification"] = BACKEND_QUALIFICATION
    return part
