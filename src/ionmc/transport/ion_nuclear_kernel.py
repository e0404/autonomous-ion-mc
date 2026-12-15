# mypy: ignore-errors
# ruff: noqa: UP018
# (Warp kernel sources use Warp types in annotations; see ionmc._wpfunc.)
"""The warp-cpu float64 ion + nuclear transport kernel (V3-009 B1 phase 3, plan A-8).

``make_ion_nuclear_kernel(diag, debug, ion_eval)`` returns a cached kernel
(``module="unique"``, backward off) that transports the active history rows of one round.  One
thread transports one history, depth first, in the order of the Python reference
(``ionmc.transport.reference._Reference._history``): particles are popped from a per-history LIFO
stack and transported by a statement-by-statement copy of ``_particle_inner``.  The thread
returns only at an accepted nuclear candidate (generation below the cap: slot ``EVENT``), when
the stack is empty (slot 0) or on a mapping error (slot ``MAP_ERROR``).  The host runs the event
(the unchanged phase-1 functions), pushes the children onto the history's stack and relaunches
(slot ``RESUME`` continues the parent after a partition failure).  Every per-history accumulation
therefore happens in exactly the reference order and is written in place into the history's own
rows; nothing is held in registers across a return.  Layout of the arguments, the particle-state
columns and the Philox purposes: ``validation`` note of V3-009 B1 phase 3 (``ps_f`` columns 0-2
position, 3-5 direction, 6 energy (``t1`` at an event), 7 ``p1v1``, 8 ``n_lam``, 9 ``u_target``,
10 ``T_birth``, 11 ``m_tau``, 12 ``s_act`` of the last step; ``ps_i`` columns 0 species id, 1 slot,
2 genealogy id, 3 generation, 4-6 voxel, 7 nuclear block counter, 8 steps, 9 blocks, 10 zero run,
11 birth, 12 material at the step start).

Counter columns (20) = ``COUNTER_NAMES + ION_COUNTER_NAMES + NUCLEAR_COUNTER_NAMES +
ION_NUCLEAR_COUNTER_NAMES``; tally columns = 6 fixed, ``G`` outside, ``G`` quantization, the
channel columns, then ``NUCLEAR_TALLY_NAMES + ION_NUCLEAR_TALLY_NAMES``.  ``debug=True`` writes the
recorded-input twin records (STEP, M, CAND, EXIT) into ``dbg_n`` / ``dbg_i`` / ``dbg_f`` (layout at
``DBG_STEP``; ``dbg_n[0]`` counts every record, so ``dbg_n[0] > capacity`` flags an overflow; the
three arrays are arguments of every variant and unused when ``debug`` is False; ``ps_i`` column 13
is the walk ordinal).  Not a clinical claim.
"""

import functools
import math

import warp as wp

from ionmc._wpfunc import named_func
from ionmc.config import MAX_REJECTION_ATTEMPTS
from ionmc.physics.em import make_em
from ionmc.physics.ion_mcs import make_ion_mcs
from ionmc.physics.kinematics import make_kinematics
from ionmc.physics.nuclear import make_nuclear
from ionmc.rng.philox import PURPOSE_NUCLEAR, PURPOSE_SOURCE, PURPOSE_TRANSPORT, make_philox
from ionmc.transport.funcs import BIG_LENGTH_MM, make_transport_funcs
from ionmc.transport.ion_nuclear_funcs import (
    IonNucData,
    ion_k0,
    ion_majorant,
    ion_sigma,
    stopping_range,
    z1_m_step,
)
from ionmc.transport.ion_nuclear_support import make_ion_support
from ionmc.transport.tally import (
    COUNTER_NAMES,
    END_CUTOFF,
    END_ESCAPED,
    END_MISSED_WORLD,
    END_SOURCE_REJECTED,
    END_TRUNCATED,
    ION_COUNTER_NAMES,
    ION_NUCLEAR_COUNTER_NAMES,
    ION_NUCLEAR_TALLY_NAMES,
    NUCLEAR_COUNTER_NAMES,
    NUCLEAR_TALLY_NAMES,
)

wp.set_module_options({"enable_backward": False})

END_NUCLEAR = 5
"""History end code of a primary that ended in a nuclear event (``reference.END_NUCLEAR``)."""
SLOT_NONE, SLOT_EVENT, SLOT_RESUME, SLOT_MAP_ERROR = 0, 1, 2, 3
STACK_DEPTH = 32  # reference.STACK_CAPACITY = MAX_PARTICLES
PEND_CAPACITY = 17
COUNTER_COLUMNS = (
    COUNTER_NAMES + ION_COUNTER_NAMES + NUCLEAR_COUNTER_NAMES + ION_NUCLEAR_COUNTER_NAMES
)
TALLY_NUCLEAR_COLUMNS = NUCLEAR_TALLY_NAMES + ION_NUCLEAR_TALLY_NAMES
_TWO_PI = 2.0 * math.pi

# debug record layout (``debug=True``); one row of ``dbg_i`` / ``dbg_f`` per record, all in the
# order of the reference calls of the thread (rows of different histories interleave):
#   dbg_i columns: 0 kind, 1 history row, 2 genealogy id, 3 walk ordinal (number of STEP records
#   of this particle written before this one), 4 aux (STEP -; M material; CAND outcome code;
#   EXIT species id), 5-7 voxel (CAND, EXIT), 8 nuclear block counter (CAND: the counter before
#   the draw; EXIT: the event base), 9 generation (EXIT).
#   dbg_f columns: STEP 0-2 p0, 3-5 d0, 6 leg1, 7-9 hinge, 10-12 d1, 13 leg2, 14 deposit, 15 s_act,
#   16 s_start, 17 s_end;  M 0 rho, 1 s_act, 2 e_mid, 3 m_tau after the step;  CAND 0 s_hat,
#   1 energy, 2-4 position, 5-7 direction;  EXIT 0 t1, 1-3 position, 4-6 direction, 7 u_target.
DBG_STEP, DBG_M, DBG_CAND, DBG_EXIT = 1, 2, 3, 4
DBG_CAND_FICTITIOUS, DBG_CAND_CAP, DBG_CAND_VIOLATION, DBG_CAND_EVENT = 0, 1, 2, 3
DBG_NI, DBG_NF = 10, 18


@functools.cache
def make_ion_nuclear_kernel(diag: bool, debug: bool, ion_eval: str) -> wp.Kernel:
    """The cached kernel ``ion_nuclear_transport`` (see the module docstring)."""
    if ion_eval not in ("table", "root", "unused"):
        raise ValueError(f"ion_eval must be 'table', 'root' or 'unused', got {ion_eval!r}")
    name = "float64"
    D = wp.float64
    SP = make_ion_support()
    ctl_t, cx_t, chan_t = SP.ctl, SP.cx, SP.chan
    F = make_transport_funcs(D)
    EM = make_em(D)
    K = make_kinematics(D)
    PH = make_philox(D)
    NU = make_nuclear(D)
    IMD = make_ion_mcs(D)
    v3 = F.vec3
    FD = F
    deposit_point_sp = SP.deposit_point_sp
    deposit_step_sp = SP.deposit_step_sp
    deposit_residual_sp = SP.deposit_residual_sp
    energy_from_range_sp = SP.energy_from_range_sp
    step_state_ion = SP.step_state_ion

    if ion_eval == "root":

        @named_func(name)
        def ion_var(
            d: IonNucData, mr: int, z: D, mass_mev: D, pv_mid: D, pv_end: D, p1v1: D, birth: int,
            inv_x: D, rho: D, s_mm: D,
        ) -> tuple[D, int, int]:  # fmt: skip
            var, st = IMD.mcs_variance(
                d.map_ion, d.map_pro, d.map_comp, d.map_quad, mr, z, mass_mev, pv_mid, pv_end,
                p1v1, birth, inv_x, rho, s_mm,
            )  # fmt: skip
            return var, st, 0

    elif ion_eval == "table":

        @named_func(name)
        def ion_var(
            d: IonNucData, mr: int, z: D, mass_mev: D, pv_mid: D, pv_end: D, p1v1: D, birth: int,
            inv_x: D, rho: D, s_mm: D,
        ) -> tuple[D, int, int]:  # fmt: skip
            return IMD.mcs_variance_table(
                d.map_ion, d.map_pro, d.map_comp, d.map_quad, d.map_tab, mr, z, mass_mev, pv_mid,
                pv_end, p1v1, birth, inv_x, rho, s_mm,
            )  # fmt: skip

    else:

        @named_func(name)
        def ion_var(
            d: IonNucData, mr: int, z: D, mass_mev: D, pv_mid: D, pv_end: D, p1v1: D, birth: int,
            inv_x: D, rho: D, s_mm: D,
        ) -> tuple[D, int, int]:  # fmt: skip
            return D(0.0), 0, 0

    @named_func(name)
    def end_write(
        end_state: wp.array2d(dtype=D),
        end_code: wp.array(dtype=wp.int32),
        row: int,
        code: int,
        px: D,
        py: D,
        pz: D,
        ux: D,
        uy: D,
        uz: D,
        e: D,
    ):
        """End record of a generation-0 particle (the control columns are 0: no trunc_diag)."""
        end_state[row, 0] = px
        end_state[row, 1] = py
        end_state[row, 2] = pz
        end_state[row, 3] = ux
        end_state[row, 4] = uy
        end_state[row, 5] = uz
        end_state[row, 6] = e
        end_state[row, 7] = D(0.0)
        end_state[row, 8] = D(0.0)
        end_state[row, 9] = D(0.0)
        end_state[row, 10] = D(0.0)
        end_code[row] = code

    @named_func(name)
    def dbg_open(
        dbg_n: wp.array(dtype=wp.int32),
        dbg_i: wp.array2d(dtype=wp.int32),
        dbg_f: wp.array2d(dtype=D),
        kind: int,
        row: int,
        gid: int,
        ordinal: int,
    ) -> int:
        """Reserve the next debug record (``-1`` once the buffer is full: ``dbg_n[0]`` keeps
        counting, so ``dbg_n[0] > capacity`` is the overflow flag) and write its header."""
        di = wp.atomic_add(dbg_n, 0, 1)
        if di >= dbg_i.shape[0]:
            return -1
        dbg_i[di, 0] = kind
        dbg_i[di, 1] = row
        dbg_i[di, 2] = gid
        dbg_i[di, 3] = ordinal
        for c in range(4, dbg_ni):
            dbg_i[di, c] = 0
        for c in range(dbg_nf):
            dbg_f[di, c] = D(0.0)
        return di

    @named_func(name)
    def dbg_cand(
        dbg_n: wp.array(dtype=wp.int32),
        dbg_i: wp.array2d(dtype=wp.int32),
        dbg_f: wp.array2d(dtype=D),
        row: int,
        gid: int,
        ordinal: int,
        outcome: int,
        ix: int,
        iy: int,
        iz: int,
        nc_before: int,
        s_hat: D,
        energy: D,
        px: D,
        py: D,
        pz: D,
        ux: D,
        uy: D,
        uz: D,
    ):
        """CAND record: the thinning decision of one candidate (outcome code ``DBG_CAND_*``)."""
        dr = dbg_open(dbg_n, dbg_i, dbg_f, rec_cand, row, gid, ordinal)
        if dr >= 0:
            dbg_i[dr, 4] = outcome
            dbg_i[dr, 5] = ix
            dbg_i[dr, 6] = iy
            dbg_i[dr, 7] = iz
            dbg_i[dr, 8] = nc_before
            dbg_f[dr, 0] = s_hat
            dbg_f[dr, 1] = energy
            dbg_f[dr, 2] = px
            dbg_f[dr, 3] = py
            dbg_f[dr, 4] = pz
            dbg_f[dr, 5] = ux
            dbg_f[dr, 6] = uy
            dbg_f[dr, 7] = uz

    u_zero = wp.constant(wp.uint32(0))
    p_transport = wp.constant(wp.uint32(PURPOSE_TRANSPORT))
    p_source = wp.constant(wp.uint32(PURPOSE_SOURCE))
    p_nuclear = wp.constant(wp.uint32(PURPOSE_NUCLEAR))
    two_pi = wp.constant(D(_TWO_PI))
    max_attempts = wp.constant(MAX_REJECTION_ATTEMPTS)
    big_len = wp.constant(D(BIG_LENGTH_MM))
    code_cutoff = wp.constant(END_CUTOFF)
    code_escaped = wp.constant(END_ESCAPED)
    code_truncated = wp.constant(END_TRUNCATED)
    code_rejected = wp.constant(END_SOURCE_REJECTED)
    code_missed = wp.constant(END_MISSED_WORLD)
    code_nuclear = wp.constant(END_NUCLEAR)
    with_diag = wp.constant(diag)
    with_debug = wp.constant(debug)
    dbg_ni = wp.constant(DBG_NI)
    dbg_nf = wp.constant(DBG_NF)
    rec_step = wp.constant(DBG_STEP)
    rec_m = wp.constant(DBG_M)
    rec_cand = wp.constant(DBG_CAND)
    rec_exit = wp.constant(DBG_EXIT)
    slot_event = wp.constant(SLOT_EVENT)
    slot_resume = wp.constant(SLOT_RESUME)
    slot_map_error = wp.constant(SLOT_MAP_ERROR)
    cn = COUNTER_COLUMNS
    c_trunc = wp.constant(cn.index("step_truncation"))
    c_stall = wp.constant(cn.index("stall"))
    c_strag = wp.constant(cn.index("straggling_rejection"))
    c_src = wp.constant(cn.index("source_energy_out_of_range"))
    c_inv = wp.constant(cn.index("energy_inversion"))
    c_pieces = wp.constant(cn.index("scoring_pieces_overflow"))
    c_map = wp.constant(cn.index("mcs_mapping_failure"))
    c_miss = wp.constant(cn.index("mcs_table_bracket_miss"))
    c_viol = wp.constant(cn.index("majorant_violation"))
    c_capov = wp.constant(cn.index("generation_cap_overflow"))
    tn = TALLY_NUCLEAR_COLUMNS
    nt_frag0 = wp.constant(tn.index("fragment_escaped_z1") - 1)  # + Z
    nt_m0 = wp.constant(tn.index("m_num_p"))  # + the Z = 1 id

    def transport(
        ctl: ctl_t,
        d: IonNucData,
        chan: chan_t,
        cx: cx_t,
        mat: wp.array3d(dtype=wp.int32),
        dens: wp.array3d(dtype=D),
        g_origin: wp.array2d(dtype=D),
        g_spacing: wp.array2d(dtype=D),
        g_inv: wp.array2d(dtype=D),
        g_shape: wp.array2d(dtype=int),
        g_off: wp.array(dtype=int),
        act: wp.array(dtype=wp.int32),
        hist_h: wp.array(dtype=wp.uint32),
        fresh: wp.array(dtype=wp.int32),
        stk_f: wp.array3d(dtype=D),
        stk_i: wp.array3d(dtype=wp.int32),
        stk_n: wp.array(dtype=wp.int32),
        pend_n: wp.array(dtype=wp.int32),
        pend_f: wp.array3d(dtype=D),
        pend_i: wp.array3d(dtype=wp.int32),
        slot: wp.array(dtype=wp.int32),
        ps_f: wp.array2d(dtype=D),
        ps_i: wp.array2d(dtype=wp.int32),
        edep: wp.array2d(dtype=wp.int64),
        edep_sp: wp.array3d(dtype=wp.int64),
        tally_rows: wp.array2d(dtype=wp.float64),
        counter_rows: wp.array2d(dtype=wp.int32),
        hpath: wp.array2d(dtype=wp.float64),
        hflag: wp.array2d(dtype=wp.int32),
        end_state: wp.array2d(dtype=D),
        end_code: wp.array(dtype=wp.int32),
        trace_i: wp.array3d(dtype=wp.int32),
        trace_f: wp.array3d(dtype=wp.float64),
        trace_n: wp.array(dtype=wp.int32),
        dbg_n: wp.array(dtype=wp.int32),
        dbg_i: wp.array2d(dtype=wp.int32),
        dbg_f: wp.array2d(dtype=D),
    ):
        tid = wp.tid()
        row = act[tid]
        h = hist_h[row]
        batch = int(h % wp.uint32(ctl.n_batches))
        key = wp.vec2ui(ctl.seed0, ctl.seed1)
        nx = ctl.nx
        ny = ctl.ny
        nz = ctl.nz
        zd = D(0.0)
        one_d = D(1.0)
        c_pflag = ctl.col_chan + ctl.n_chan_cols - 1  # the path-bound flag column
        running = int(1)

        # particle state (loaded from the stack / the saved state)
        px = D(0.0)
        py = D(0.0)
        pz = D(0.0)
        ux = D(0.0)
        uy = D(0.0)
        uz = D(0.0)
        energy = D(0.0)
        p1v1 = D(0.0)
        n_lam = D(0.0)
        t_birth = D(0.0)
        m_tau = D(0.0)
        s_act_last = D(0.0)
        sid = int(0)
        k = int(0)
        gid = int(0)
        gen = int(0)
        ix = int(0)
        iy = int(0)
        iz = int(0)
        nc = int(0)
        steps = int(0)
        blocks = int(0)
        zero_run = int(0)
        birth = int(1)
        walk_ord = int(0)  # debug: STEP records written for the current particle

        # 1. host point deposits of the previous event, applied first
        for jp in range(pend_n[row]):
            deposit_point_sp(
                edep, edep_sp, tally_rows, hpath, hflag, row, batch, pend_f[row, jp, 0],
                pend_f[row, jp, 1], pend_f[row, jp, 2], pend_f[row, jp, 3], g_origin, g_inv,
                g_shape, g_off, ctl.n_grids, chan, cx, pend_i[row, jp, 0], pend_i[row, jp, 1],
                pend_i[row, jp, 2],
            )  # fmt: skip
        pend_n[row] = 0

        # 2. the source prologue of a fresh history (reference._history, pencil source)
        if fresh[row] == 1:
            fresh[row] = 0
            k_src = ctl.primary_slot
            if d.z[k_src] >= 2 and ctl.mcs == 1 and d.map_ok[k_src] == 0:
                slot[row] = slot_map_error
                ps_i[row, 1] = k_src
                running = int(0)
            if running == 1:
                w = PH.philox_block(h, u_zero, u_zero, p_source, key)
                z1, z2 = F.gauss_pair(PH.u01(w[0]), PH.u01(w[1]))
                z3 = F.gauss_one(PH.u01(w[2]), PH.u01(w[3]))
                dsrc = ctl.dir
                e1v, e2v = F.orthonormal_basis(dsrc)
                energy = D(ctl.e0)
                if ctl.sigma_e > zd:
                    energy = energy + ctl.sigma_e * D(z3)
                px = D(ctl.pos0[0])
                py = D(ctl.pos0[1])
                pz = D(ctl.pos0[2])
                if ctl.sigma_lat > zd:
                    sg = ctl.sigma_lat
                    px = px + sg * (z1 * e1v[0] + z2 * e2v[0])
                    py = py + sg * (z1 * e1v[1] + z2 * e2v[1])
                    pz = pz + sg * (z1 * e1v[2] + z2 * e2v[2])
                ux = D(dsrc[0])
                uy = D(dsrc[1])
                uz = D(dsrc[2])
                if energy >= ctl.e_cut_src and energy <= ctl.e_table_max_src:
                    tally_rows[row, 0] = tally_rows[row, 0] + energy
                    p1v1 = K.pv_mev(energy, d.mass[k_src])
                    # entry into the world (vacuum outside)
                    t_in, t_out = F.ray_box(v3(px, py, pz), v3(ux, uy, uz), ctl.lo, ctl.hi)
                    if t_in > t_out or t_out < zd:
                        tally_rows[row, 3] = tally_rows[row, 3] + energy
                        if with_diag:
                            end_write(
                                end_state,
                                end_code,
                                row,
                                code_missed,
                                px,
                                py,
                                pz,
                                ux,
                                uy,
                                uz,
                                energy,
                            )
                    else:
                        t0 = wp.max(t_in, zd)
                        px = wp.min(wp.max(px + ux * t0, ctl.lo[0]), ctl.hi[0])
                        py = wp.min(wp.max(py + uy * t0, ctl.lo[1]), ctl.hi[1])
                        pz = wp.min(wp.max(pz + uz * t0, ctl.lo[2]), ctl.hi[2])
                        ix = wp.min(
                            wp.max(int(wp.floor((px - ctl.origin[0]) / ctl.spacing[0])), 0), nx - 1
                        )
                        iy = wp.min(
                            wp.max(int(wp.floor((py - ctl.origin[1]) / ctl.spacing[1])), 0), ny - 1
                        )
                        iz = wp.min(
                            wp.max(int(wp.floor((pz - ctl.origin[2]) / ctl.spacing[2])), 0), nz - 1
                        )
                        stk_f[row, 0, 0] = px
                        stk_f[row, 0, 1] = py
                        stk_f[row, 0, 2] = pz
                        stk_f[row, 0, 3] = ux
                        stk_f[row, 0, 4] = uy
                        stk_f[row, 0, 5] = uz
                        stk_f[row, 0, 6] = energy
                        stk_f[row, 0, 7] = p1v1
                        stk_i[row, 0, 0] = d.sid_of_slot[k_src]
                        stk_i[row, 0, 1] = 0
                        stk_i[row, 0, 2] = 0
                        stk_i[row, 0, 3] = ix
                        stk_i[row, 0, 4] = iy
                        stk_i[row, 0, 5] = iz
                        stk_n[row] = 1
                else:
                    counter_rows[row, c_src] = counter_rows[row, c_src] + 1
                    if with_diag:
                        end_write(
                            end_state, end_code, row, code_rejected, px, py, pz, ux, uy, uz, energy
                        )

        # 3. the particle loop
        while running == 1:
            have = int(0)
            resumed = int(0)
            if slot[row] == slot_resume:
                slot[row] = 0
                px = ps_f[row, 0]
                py = ps_f[row, 1]
                pz = ps_f[row, 2]
                ux = ps_f[row, 3]
                uy = ps_f[row, 4]
                uz = ps_f[row, 5]
                energy = ps_f[row, 6]
                p1v1 = ps_f[row, 7]
                n_lam = ps_f[row, 8]
                t_birth = ps_f[row, 10]
                m_tau = ps_f[row, 11]
                s_act_last = ps_f[row, 12]
                sid = ps_i[row, 0]
                k = ps_i[row, 1]
                gid = ps_i[row, 2]
                gen = ps_i[row, 3]
                ix = ps_i[row, 4]
                iy = ps_i[row, 5]
                iz = ps_i[row, 6]
                nc = ps_i[row, 7]
                steps = ps_i[row, 8]
                blocks = ps_i[row, 9]
                zero_run = ps_i[row, 10]
                birth = ps_i[row, 11]
                walk_ord = ps_i[row, 13]
                have = int(1)
                resumed = int(1)
            elif stk_n[row] > 0:
                i_top = stk_n[row] - 1
                px = stk_f[row, i_top, 0]
                py = stk_f[row, i_top, 1]
                pz = stk_f[row, i_top, 2]
                ux = stk_f[row, i_top, 3]
                uy = stk_f[row, i_top, 4]
                uz = stk_f[row, i_top, 5]
                energy = stk_f[row, i_top, 6]
                p1v1 = stk_f[row, i_top, 7]
                sid = stk_i[row, i_top, 0]
                gid = stk_i[row, i_top, 1]
                gen = stk_i[row, i_top, 2]
                ix = stk_i[row, i_top, 3]
                iy = stk_i[row, i_top, 4]
                iz = stk_i[row, i_top, 5]
                stk_n[row] = i_top
                k = d.slot_of_sid[sid]
                if d.z[k] >= 2 and ctl.mcs == 1 and d.map_ok[k] == 0:
                    slot[row] = slot_map_error
                    ps_i[row, 1] = k
                    running = int(0)
                else:
                    have = int(1)
            else:
                running = int(0)

            if have == 1:
                # particle prologue (reference._particle and the head of _particle_inner)
                m_on = int(0)
                if d.pdt[k] >= 0:
                    m_on = int(1)
                ion_on = int(0)
                if d.z[k] >= 2 and d.has_rows[k] == 1:
                    ion_on = int(1)
                trace_this = int(0)
                if with_diag:
                    if h < wp.uint32(ctl.trace_k) and gen == 0:
                        trace_this = int(1)
                cur_slice = 2 * (d.z[k] - 1)
                if gen > 0:
                    cur_slice = cur_slice + 1
                if resumed == 0:
                    walk_ord = int(0)
                    t_birth = energy
                    m_tau = D(0.0)
                    steps = int(0)
                    blocks = int(0)
                    zero_run = int(0)
                    birth = int(1)
                    if ion_on == 1:  # the optical depth to the first candidate (slot 0 of block 0)
                        wn0 = PH.philox_block(h, wp.uint32(gid), u_zero, p_nuclear, key)
                        n_lam = -wp.log(PH.u01(wn0[0]))
                        nc = int(1)
                alive = int(1)
                ev_exit = int(0)
                code = int(-1)
                if resumed == 1:  # the TAIL of the step that ended in the failed event
                    if s_act_last <= zd:
                        zero_run = zero_run + 1
                    else:
                        zero_run = int(0)
                    if zero_run > 3:
                        tally_rows[row, 4] = tally_rows[row, 4] + energy
                        counter_rows[row, c_stall] = counter_rows[row, c_stall] + 1
                        code = code_truncated
                        alive = int(0)
                while alive == 1:
                    if energy <= d.e_cut[k]:
                        code = code_cutoff
                        if ctl.eor == 1:
                            # continuous_residual_v1: the residual energy along the straight
                            # continuation, stepping through the materials it crosses
                            t_ci, t_co = F.ray_box(v3(px, py, pz), v3(ux, uy, uz), ctl.lo, ctl.hi)
                            l_in = wp.max(D(t_co), D(0.0))
                            if uz > zd:
                                l_in = wp.min(l_in, D((ctl.z_clip - pz) / uz))
                            e_esc, l_res, ovf_c = deposit_residual_sp(
                                edep, edep_sp, tally_rows, hpath, hflag, row, batch, ctl, d, k,
                                mat, dens, ix, iy, iz, v3(px, py, pz), v3(ux, uy, uz), energy,
                                l_in, g_origin, g_spacing, g_inv, g_shape, g_off, chan, cx,
                                cur_slice, sid, gen,
                            )  # fmt: skip
                            counter_rows[row, c_pieces] = counter_rows[row, c_pieces] + ovf_c
                            tally_rows[row, 1] = tally_rows[row, 1] + (energy - e_esc)
                            tally_rows[row, 3] = tally_rows[row, 3] + e_esc
                            if gen >= 1:  # reference._frag_escape (always adds, even 0.0)
                                c_fe = ctl.col_nt + nt_frag0 + d.z[k]
                                tally_rows[row, c_fe] = tally_rows[row, c_fe] + e_esc
                            if chan.n_ch > 0:
                                hpath[row, 0] = hpath[row, 0] + l_res
                                if hpath[row, 0] > chan.path_bound:
                                    hflag[row, 0] = 1
                                    tally_rows[row, c_pflag] = D(1.0)
                            if e_esc > zd:
                                # the segment leaves the world: an escape at the crossing
                                px = px + ux * l_in
                                py = py + uy * l_in
                                pz = pz + uz * l_in
                                energy = e_esc
                                code = code_escaped
                        else:
                            tally_rows[row, 1] = tally_rows[row, 1] + energy
                            deposit_point_sp(
                                edep, edep_sp, tally_rows, hpath, hflag, row, batch, px, py, pz,
                                energy, g_origin, g_inv, g_shape, g_off, ctl.n_grids, chan, cx,
                                cur_slice, sid, gen,
                            )  # fmt: skip
                        alive = int(0)
                    if alive == 1 and steps >= ctl.max_steps:
                        tally_rows[row, 4] = tally_rows[row, 4] + energy
                        counter_rows[row, c_trunc] = counter_rows[row, c_trunc] + 1
                        code = code_truncated
                        alive = int(0)
                    if alive == 1:
                        m = int(mat[ix, iy, iz])
                        rho = dens[ix, iy, iz]
                        row_t = d.tab_off[k] + m
                        s0, r0 = stopping_range(d, k, m, energy)
                        s_lin = s0 * rho / D(10.0)
                        r_mm = r0 * D(10.0) / rho
                        pvec = v3(px, py, pz)
                        dvec = v3(ux, uy, uz)
                        d_geo, axis_pre = F.dda_next_clip(
                            pvec, dvec, ix, iy, iz, ctl.origin, ctl.spacing, ctl.z_clip
                        )
                        s_el = FD.eloss_step_limit(energy, s_lin, ctl.c_frac)
                        s_rg = FD.range_step_limit(r_mm, ctl.c_alpha, ctl.c_rho_f)
                        s_hat = D(0.0)
                        s_d = D(0.0)
                        reason = int(0)
                        if ion_on == 1:
                            # majorant of the step: window value at the grid cell of E0 or the
                            # end-of-range value for a range-limited step
                            k0 = ion_k0(d, k, energy)
                            s_hat = ion_majorant(d, k, m, k0, s_rg, s_el)
                            d_nuc = big_len
                            if s_hat > zd:
                                d_nuc = NU.nuclear_step_limit(n_lam, rho, s_hat)
                            s_d, reason = F.select_step_nuclear(
                                D(d_geo), s_el, s_rg, ctl.c_smax, d_nuc
                            )
                        else:
                            s_d, reason = FD.select_step(D(d_geo), s_el, s_rg, ctl.c_smax)
                        s = D(s_d)

                        # block A
                        wa = PH.philox_block(h, wp.uint32(gid), wp.uint32(blocks), p_transport, key)
                        blocks = blocks + 1
                        ua0 = PH.u01(wa[0])
                        ua1 = PH.u01(wa[1])
                        ua2 = PH.u01(wa[2])
                        leg1 = ua0 * s

                        # multiple scattering
                        d1x = D(ux)
                        d1y = D(uy)
                        d1z = D(uz)
                        if ctl.mcs == 1:
                            e_mid = energy_from_range_sp(
                                d, row_t, d.n_r[k], r0 - rho * s_d / D(20.0)
                            )
                            inv_x = d.inv_rho_xs[row_t]
                            pv_mid = K.pv_mev(e_mid, d.mass[k])
                            var = D(0.0)
                            if d.z[k] >= 2:
                                e_end_i = energy
                                if birth == 1:
                                    e_end_i = wp.min(
                                        energy_from_range_sp(
                                            d, row_t, d.n_r[k], r0 - rho * s_d / D(10.0)
                                        ),
                                        energy,
                                    )
                                var, st_map, miss_map = ion_var(
                                    d, d.map_off[k] + m, d.zf[k], d.mass[k], pv_mid,
                                    K.pv_mev(e_end_i, d.mass[k]), p1v1, birth, inv_x, rho, s_d,
                                )  # fmt: skip
                                if st_map != 0:
                                    counter_rows[row, c_map] = counter_rows[row, c_map] + 1
                                counter_rows[row, c_miss] = counter_rows[row, c_miss] + miss_map
                            elif birth == 1:
                                e_end = wp.min(
                                    energy_from_range_sp(
                                        d, row_t, d.n_r[k], r0 - rho * s_d / D(10.0)
                                    ),
                                    energy,
                                )
                                var = EM.scattering_variance_birth(
                                    pv_mid,
                                    K.pv_mev(e_end, d.mass[k]),
                                    p1v1,
                                    one_d,
                                    inv_x,
                                    rho,
                                    s_d,
                                )
                            else:
                                t_pow = EM.scattering_power_dm(pv_mid, p1v1, one_d, inv_x, rho)
                                var = t_pow * s_d
                            theta = EM.polar_deflection(var, D(ua1))
                            nd = EM.rotate_dir(dvec, D(theta), two_pi * ua2)
                            d1x = nd[0]
                            d1y = nd[1]
                            d1z = nd[2]

                        # hinge and second leg
                        hx = px + ux * leg1
                        hy = py + uy * leg1
                        hz = pz + uz * leg1
                        leg2, axis2 = F.leg2_limit_clip(
                            v3(hx, hy, hz), v3(d1x, d1y, d1z), ix, iy, iz, ctl.origin, ctl.spacing,
                            s - leg1, ctl.z_clip,
                        )  # fmt: skip
                        nxp = hx + d1x * leg2
                        nyp = hy + d1y * leg2
                        nzp = hz + d1z * leg2
                        exited = int(0)
                        if axis2 == 3:  # the clip plane z = z_exit: the particle leaves there
                            nzp = ctl.z_clip
                            exited = int(1)
                        if axis2 >= 0 and axis2 < 3:
                            d1a = D(d1x)
                            if axis2 == 1:
                                d1a = d1y
                            if axis2 == 2:
                                d1a = d1z
                            upward = int(0)
                            if d1a > zd:
                                upward = int(1)
                            step_i = int(-1)
                            if upward == 1:
                                step_i = int(1)
                            if axis2 == 0:
                                nxp = F.plane_position(ix, upward, ctl.origin[0], ctl.spacing[0])
                                ix = ix + step_i
                            if axis2 == 1:
                                nyp = F.plane_position(iy, upward, ctl.origin[1], ctl.spacing[1])
                                iy = iy + step_i
                            if axis2 == 2:
                                nzp = F.plane_position(iz, upward, ctl.origin[2], ctl.spacing[2])
                                iz = iz + step_i
                            inside = int(0)
                            if ix >= 0 and ix < nx and iy >= 0 and iy < ny and iz >= 0 and iz < nz:
                                inside = int(1)
                            if inside == 0:
                                exited = int(1)
                        s_act = leg1 + leg2

                        # energy loss
                        tt = rho * s_act / D(10.0)
                        e_r1 = energy_from_range_sp(d, row_t, d.n_r[k], r0 - tt)
                        if ctl.c_fshort * r0 <= tt and tt < r0 and e_r1 > energy:
                            counter_rows[row, c_inv] = counter_rows[row, c_inv] + 1
                            e_r1 = D(energy)  # E1 > E0 from the inverse round trip
                        s_branch = D(s0)  # stopping power of the linear branch (midpoint energy)
                        if tt < ctl.c_fshort * r0:
                            e_half = energy - D(0.5) * s0 * tt
                            s_br, r_br = stopping_range(d, k, m, e_half)
                            s_branch = s_br
                        mean = EM.csda_mean_loss(energy, e_r1, s_branch, tt, r0, ctl.c_fshort)
                        attempts = int(1)
                        loss = D(mean)
                        if ctl.straggling == 1:
                            var_e = EM.bohr_variance(
                                energy - D(0.5) * mean, d.mass[k], d.zf[k], d.z_over_a[row_t],
                                rho, s_act,
                            )  # fmt: skip
                            accepted = int(0)
                            ka = int(0)
                            while ka < max_attempts and accepted == 0:
                                wb = PH.philox_block(
                                    h, wp.uint32(gid), wp.uint32(blocks), p_transport, key
                                )
                                blocks = blocks + 1
                                lw = D(0.0)
                                ok = int(0)
                                if ctl.straggle_gamma == 1:  # model bohr_gamma_v1
                                    lw, ok = EM.straggle_attempt_gamma(
                                        mean, var_e, D(PH.u01(wb[0])), D(PH.u01(wb[1])),
                                        D(PH.u01(wb[2])), D(PH.u01(wb[3])),
                                    )  # fmt: skip
                                else:
                                    lw, ok = EM.straggle_attempt(
                                        mean, var_e, D(PH.u01(wb[0])), D(PH.u01(wb[1])),
                                        D(PH.u01(wb[2])), D(PH.u01(wb[3])),
                                    )  # fmt: skip
                                attempts = ka + 1
                                if ok == 1:
                                    loss = lw
                                    accepted = int(1)
                                ka = ka + 1
                            if accepted == 0:
                                counter_rows[row, c_strag] = counter_rows[row, c_strag] + 1
                                loss = D(mean)
                        else:
                            blocks = blocks + 1  # one block is drawn and ignored
                        loss = wp.min(loss, energy)
                        e_new = energy - loss
                        deposit = energy - e_new

                        # scoring: the legs of a step with s_act > 0 are walked even when
                        # deposit = 0 if scoring channels are present
                        walk = int(0)
                        if deposit > zd:
                            walk = int(1)
                        if chan.n_ch > 0 and s_act > zd:
                            walk = int(1)
                        if walk == 1:
                            s_end_pw, r_end_pw = stopping_range(d, k, m, e_new)
                            ss_mid = zd
                            ss_k = zd
                            ss_e = zd
                            ss_dot = zd
                            if chan.n_ch > 0 and s_act > zd:
                                ss_e = energy - D(0.5) * mean
                                ss_mid, ss_k, ss_dot = step_state_ion(
                                    chan, cx, k, ss_e, mean, s_act
                                )
                            if with_debug:
                                dr = dbg_open(dbg_n, dbg_i, dbg_f, rec_step, row, gid, walk_ord)
                                walk_ord = walk_ord + 1
                                if dr >= 0:
                                    dbg_f[dr, 0] = px
                                    dbg_f[dr, 1] = py
                                    dbg_f[dr, 2] = pz
                                    dbg_f[dr, 3] = ux
                                    dbg_f[dr, 4] = uy
                                    dbg_f[dr, 5] = uz
                                    dbg_f[dr, 6] = leg1
                                    dbg_f[dr, 7] = hx
                                    dbg_f[dr, 8] = hy
                                    dbg_f[dr, 9] = hz
                                    dbg_f[dr, 10] = d1x
                                    dbg_f[dr, 11] = d1y
                                    dbg_f[dr, 12] = d1z
                                    dbg_f[dr, 13] = leg2
                                    dbg_f[dr, 14] = deposit
                                    dbg_f[dr, 15] = s_act
                                    dbg_f[dr, 16] = s0
                                    dbg_f[dr, 17] = s_end_pw
                            ovf_s = deposit_step_sp(
                                edep, edep_sp, tally_rows, hpath, hflag, row, batch,
                                v3(px, py, pz), v3(ux, uy, uz), leg1, v3(hx, hy, hz),
                                v3(d1x, d1y, d1z), leg2, deposit, s_act, s0, s_end_pw, g_origin,
                                g_spacing, g_inv, g_shape, g_off, ctl.n_grids, ctl.max_pieces,
                                chan, cx, ss_mid, ss_k, ss_e, ss_dot, cur_slice, sid, gen,
                            )  # fmt: skip
                            counter_rows[row, c_pieces] = counter_rows[row, c_pieces] + ovf_s
                        if deposit > zd:
                            tally_rows[row, 2] = tally_rows[row, 2] + deposit

                        if m_on == 1 and s_act > zd:
                            m_tau = z1_m_step(d, m_tau, k, m, rho, s_act, energy - D(0.5) * deposit)
                            if with_debug:
                                dr = dbg_open(dbg_n, dbg_i, dbg_f, rec_m, row, gid, walk_ord)
                                if dr >= 0:
                                    dbg_i[dr, 4] = m
                                    dbg_f[dr, 0] = rho
                                    dbg_f[dr, 1] = s_act
                                    dbg_f[dr, 2] = energy - D(0.5) * deposit
                                    dbg_f[dr, 3] = m_tau
                        px = D(nxp)
                        py = D(nyp)
                        pz = D(nzp)
                        ux = D(d1x)
                        uy = D(d1y)
                        uz = D(d1z)
                        energy = D(e_new)
                        steps = steps + 1
                        if chan.n_ch > 0:
                            hpath[row, 0] = hpath[row, 0] + s_act  # the scored path of the history
                            if hpath[row, 0] > chan.path_bound:
                                hflag[row, 0] = 1
                                tally_rows[row, c_pflag] = D(1.0)
                        if s_act > zd:
                            birth = int(0)
                        if with_diag:
                            if trace_this == 1:
                                ti = int(h) - ctl.trace_h0
                                trow = steps - 1
                                trace_i[ti, trow, 0] = int(h)
                                trace_i[ti, trow, 1] = steps
                                trace_i[ti, trow, 2] = ix
                                trace_i[ti, trow, 3] = iy
                                trace_i[ti, trow, 4] = iz
                                trace_i[ti, trow, 5] = reason
                                trace_i[ti, trow, 6] = blocks
                                trace_i[ti, trow, 7] = attempts
                                trace_f[ti, trow, 0] = px
                                trace_f[ti, trow, 1] = py
                                trace_f[ti, trow, 2] = pz
                                trace_f[ti, trow, 3] = ux
                                trace_f[ti, trow, 4] = uy
                                trace_f[ti, trow, 5] = uz
                                trace_f[ti, trow, 6] = energy
                                trace_f[ti, trow, 7] = deposit
                                trace_f[ti, trow, 8] = s_act
                                trace_n[ti] = steps
                        if ion_on == 1:
                            n_lam = n_lam - rho * s_hat * s_act / D(10.0)
                            # majorant check after EVERY step (the straggling tail is unbounded)
                            acc0, viol0 = NU.thinning_accept(
                                D(0.5), ion_sigma(d, k, m, energy), s_hat
                            )
                            if viol0 == 1:
                                counter_rows[row, c_viol] = counter_rows[row, c_viol] + 1
                                tally_rows[row, 5] = tally_rows[row, 5] + energy
                                code = code_nuclear
                                alive = int(0)
                            if alive == 1:
                                if (
                                    reason == 4
                                    and axis2 < 0
                                    and exited == 0
                                    and energy > d.e_cut[k]
                                ):
                                    # candidate at the post-step point (leg 2 not truncated)
                                    wc = PH.philox_block(
                                        h, wp.uint32(gid), wp.uint32(nc), p_nuclear, key
                                    )
                                    nc = nc + 1
                                    u_c0 = PH.u01(wc[0])
                                    u_c1 = PH.u01(wc[1])
                                    u_c2 = PH.u01(wc[2])
                                    acc_c, viol_c = NU.thinning_accept(
                                        u_c0, ion_sigma(d, k, m, energy), s_hat
                                    )
                                    if with_debug:
                                        oc = int(DBG_CAND_EVENT)
                                        if viol_c == 1:
                                            oc = int(DBG_CAND_VIOLATION)
                                        elif acc_c == 0:
                                            oc = int(DBG_CAND_FICTITIOUS)
                                        elif gen >= ctl.gen_cap:
                                            oc = int(DBG_CAND_CAP)
                                        dbg_cand(
                                            dbg_n, dbg_i, dbg_f, row, gid, walk_ord, oc, ix, iy, iz,
                                            nc - 1, s_hat, energy, px, py, pz, ux, uy, uz,
                                        )  # fmt: skip
                                    if viol_c == 1:
                                        counter_rows[row, c_viol] = counter_rows[row, c_viol] + 1
                                        tally_rows[row, 5] = tally_rows[row, 5] + energy
                                        code = code_nuclear
                                        alive = int(0)
                                    elif acc_c == 0:  # fictitious: resample the optical depth
                                        n_lam = -wp.log(u_c1)
                                    elif gen >= ctl.gen_cap:  # suppressed point, EM only
                                        counter_rows[row, c_capov] = counter_rows[row, c_capov] + 1
                                        n_lam = -wp.log(u_c1)
                                    else:
                                        # EVENT EXIT: the host runs the event
                                        ps_f[row, 0] = px
                                        ps_f[row, 1] = py
                                        ps_f[row, 2] = pz
                                        ps_f[row, 3] = ux
                                        ps_f[row, 4] = uy
                                        ps_f[row, 5] = uz
                                        ps_f[row, 6] = energy
                                        ps_f[row, 7] = p1v1
                                        ps_f[row, 8] = n_lam
                                        ps_f[row, 9] = u_c2
                                        ps_f[row, 10] = t_birth
                                        ps_f[row, 11] = m_tau
                                        ps_f[row, 12] = s_act
                                        ps_i[row, 0] = sid
                                        ps_i[row, 1] = k
                                        ps_i[row, 2] = gid
                                        ps_i[row, 3] = gen
                                        ps_i[row, 4] = ix
                                        ps_i[row, 5] = iy
                                        ps_i[row, 6] = iz
                                        ps_i[row, 7] = nc
                                        ps_i[row, 8] = steps
                                        ps_i[row, 9] = blocks
                                        ps_i[row, 10] = zero_run
                                        ps_i[row, 11] = birth
                                        ps_i[row, 12] = m
                                        ps_i[row, 13] = walk_ord
                                        if with_debug:
                                            dr = dbg_open(
                                                dbg_n, dbg_i, dbg_f, rec_exit, row, gid, walk_ord
                                            )
                                            if dr >= 0:
                                                dbg_i[dr, 4] = sid
                                                dbg_i[dr, 5] = ix
                                                dbg_i[dr, 6] = iy
                                                dbg_i[dr, 7] = iz
                                                dbg_i[dr, 8] = nc
                                                dbg_i[dr, 9] = gen
                                                dbg_f[dr, 0] = energy
                                                dbg_f[dr, 1] = px
                                                dbg_f[dr, 2] = py
                                                dbg_f[dr, 3] = pz
                                                dbg_f[dr, 4] = ux
                                                dbg_f[dr, 5] = uy
                                                dbg_f[dr, 6] = uz
                                                dbg_f[dr, 7] = u_c2
                                        slot[row] = slot_event
                                        ev_exit = int(1)
                                        running = int(0)
                                        alive = int(0)
                        if alive == 1 and exited == 1:
                            tally_rows[row, 3] = tally_rows[row, 3] + energy
                            if gen >= 1:  # reference._frag_escape
                                c_fe2 = ctl.col_nt + nt_frag0 + d.z[k]
                                tally_rows[row, c_fe2] = tally_rows[row, c_fe2] + energy
                            code = code_escaped
                            alive = int(0)
                        if alive == 1:
                            if s_act <= zd:
                                zero_run = zero_run + 1
                            else:
                                zero_run = int(0)
                            if zero_run > 3:
                                tally_rows[row, 4] = tally_rows[row, 4] + energy
                                counter_rows[row, c_stall] = counter_rows[row, c_stall] + 1
                                code = code_truncated
                                alive = int(0)

                # particle end: the omitted-interaction numerator of a Z = 1 track and the end
                # record of a generation-0 particle (an event exit does both on the host)
                if ev_exit == 0:
                    if m_on == 1:
                        c_mn = ctl.col_nt + nt_m0 + d.pdt[k]
                        tally_rows[row, c_mn] = tally_rows[row, c_mn] + t_birth * (
                            one_d - wp.exp(-m_tau)
                        )
                    if with_diag:
                        if gen == 0:
                            end_write(
                                end_state, end_code, row, code, px, py, pz, ux, uy, uz, energy
                            )

    kernel_name = f"ion_nuclear_transport_{'diag' if diag else 'plain'}_{ion_eval}"
    transport.__name__ = kernel_name
    transport.__qualname__ = kernel_name
    return wp.kernel(enable_backward=False, module="unique")(transport)
