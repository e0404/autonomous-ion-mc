# mypy: ignore-errors
# ruff: noqa: UP018
# (Warp function sources use Warp types in annotations; see ionmc._wpfunc.)
"""Support of the warp-cpu float64 ion + nuclear transport kernel (V3-009 B1 phase 3A, plan A-8).

``make_ion_support()`` returns the control struct (``IonCtl``), the per-species channel
extension (``IonChanExt``) and the species-indexed copies of the deposit and channel helpers of
``ionmc.transport.kernels.make_kernel_support`` (float64 only; every statement keeps the order
and the expression order of its original; only the changes listed below were made):

* every table read is the row ``tab_off[k] + m`` of the concatenated species tables of
  ``ionmc.transport.ion_nuclear_device`` (slot ``k``), with the per-slot bin counts ``n_e[k]``,
  ``n_r[k]``;
* the step state of the channel hook is the water row of the species (``step_state_ion``,
  ``floor_state_ion``; the python twin is ``ReferenceChannelScorer.begin_step`` with its
  ``species`` argument);
* ``score_piece_ion``: the per-nucleon axes divide by the mass number of the piece's species
  (``cx.a_sp``), a recombined channel (rule S6b-2) scores nothing itself but counts a piece that
  no sub-accumulator takes as out of domain, and the per-history sub-path sums of the LS2
  sub-accumulators are checked against their bounds (rule ``ls2-sub-path-guard``); the species
  and generation of the piece are arguments, not fields of the channel struct;
* ``deposit_voxel_sp``: no influence accumulator; the same quanta are added to the per-species
  slice ``edep_sp[batch, slice, off + voxel]`` (slice rule: the caller passes it).

Row conventions: every per-history output array is indexed by the history row of the launch
(``tid`` of these functions is that row, not the thread).  ``hpath[row, 0]`` is ``path_mm`` (the
scored path of the history, summed over all its particles), ``hpath[row, 1 + c]`` the scored path
of the LS2 sub-accumulator ``c``; ``hflag[row, 0]`` is the path-bound flag, ``hflag[row, 1]`` the
sub-path-bound flag (the tally column ``col_chan + n_res + 1`` is written together with a flag).

``build_ion_ctl`` and ``build_ion_chan_ext`` fill the two structs from an effective
configuration (host side).  Not a clinical claim.
"""

import functools
import math
from types import SimpleNamespace
from typing import Any

import numpy as np
import warp as wp

from ionmc._wpfunc import named_func
from ionmc.config import RESIDUAL_SUBSTEPS
from ionmc.rng.philox import key_from_seed
from ionmc.species import N_SPECIES_SLOTS
from ionmc.transport.channels import CLASS_RESIDUAL_FLOOR, CLASS_STEP
from ionmc.transport.funcs import BIG_LENGTH_MM, make_transport_funcs
from ionmc.transport.ion_nuclear_funcs import IonNucData
from ionmc.transport.kernels import make_kernel_support
from ionmc.transport.run import channel_columns
from ionmc.transport.scoring_funcs import make_scoring_funcs
from ionmc.transport.tally import N_FIXED_TALLIES, QUANTUM_MEV, QUANTUM_SCALE

wp.set_module_options({"enable_backward": False})

NAME = "float64"


@functools.cache
def make_ion_support() -> SimpleNamespace:
    """Control / channel-extension structs and the species-indexed helpers (float64)."""
    D = wp.float64
    S = make_kernel_support(D)
    F = make_transport_funcs(D)
    FD = F
    SC = make_scoring_funcs(D)
    v3 = F.vec3
    chan_t = S.chan
    n_fixed = wp.constant(N_FIXED_TALLIES)
    half_d = wp.constant(wp.float64(0.5))
    ten_d = wp.constant(wp.float64(10.0))
    q_scale = wp.constant(wp.float64(QUANTUM_SCALE))
    q_mev = wp.constant(wp.float64(QUANTUM_MEV))
    cls_step = wp.constant(CLASS_STEP)
    cls_floor = wp.constant(CLASS_RESIDUAL_FLOOR)

    class Ctl:
        pass

    Ctl.__annotations__ = {
        "seed0": wp.uint32,
        "seed1": wp.uint32,
        "n_batches": int,
        "max_steps": int,
        "mcs": int,
        "straggling": int,
        "straggle_gamma": int,
        "max_pieces": int,
        "n_sub": int,
        "eor": int,
        "nx": int,
        "ny": int,
        "nz": int,
        "n_grids": int,
        "trace_k": int,
        "trace_h0": int,
        "gen_cap": int,
        "primary_slot": int,
        "col_chan": int,
        "n_chan_cols": int,
        "col_nt": int,
        "z_clip": D,
        "e0": D,
        "sigma_e": D,
        "sigma_lat": D,
        "e_cut_src": D,
        "e_table_max_src": D,
        "c_alpha": D,
        "c_rho_f": D,
        "c_frac": D,
        "c_smax": D,
        "c_fshort": D,
        "pos0": v3,
        "dir": v3,
        "origin": v3,
        "spacing": v3,
        "lo": v3,
        "hi": v3,
    }
    Ctl.__name__ = "IonCtl_float64"
    Ctl.__qualname__ = Ctl.__name__
    ctl_t = wp.struct(Ctl)

    class Ext:
        pass

    Ext.__annotations__ = {
        "n_w": wp.array(dtype=wp.int32),
        "ln_e0_w": wp.array(dtype=D),
        "inv_dln_e_w": wp.array(dtype=D),
        "rho_w": wp.array(dtype=D),
        "ln_s_w": wp.array2d(dtype=D),
        "a_sp": wp.array(dtype=wp.int32),
        "rec_n": wp.array(dtype=wp.int32),
        "rec_off": wp.array(dtype=wp.int32),
        "rec_idx": wp.array(dtype=wp.int32),
        "sub_col": wp.array(dtype=wp.int32),
        "sub_bound": wp.array(dtype=D),
    }
    Ext.__name__ = "IonChanExt_float64"
    Ext.__qualname__ = Ext.__name__
    cx_t = wp.struct(Ext)

    @named_func(NAME)
    def step_state_ion(
        chan: chan_t, cx: cx_t, k: int, e_mid: D, de_mean: D, s_act: D
    ) -> tuple[D, D, D]:
        """``kernels.step_state`` with the water row of slot ``k`` (``begin_step``)."""
        iw, fw = FD.log_bin_index(e_mid, cx.ln_e0_w[k], cx.inv_dln_e_w[k], cx.n_w[k])
        ly0 = cx.ln_s_w[k, iw]
        ly1 = cx.ln_s_w[k, iw + 1]
        s_mass = FD.interp_exp(ly0, ly1, fw)
        gamma = SC.loglog_slope(ly0, ly1, cx.inv_dln_e_w[k])
        s_mid = s_mass * cx.rho_w[k] / ten_d
        kk = SC.let_ramp_slope(s_mid, gamma, de_mean, e_mid, s_act)
        return s_mid, kk, de_mean / s_act

    @named_func(NAME)
    def floor_state_ion(cx: cx_t, k: int, e_lo: D) -> tuple[D, D, D, D]:
        """Constant floor state ``(S_w(E_lo), 0, E_lo, 0)`` of slot ``k`` (``begin_floor_step``)."""
        iw, fw = FD.log_bin_index(e_lo, cx.ln_e0_w[k], cx.inv_dln_e_w[k], cx.n_w[k])
        ly0 = cx.ln_s_w[k, iw]
        ly1 = cx.ln_s_w[k, iw + 1]
        s_mass = FD.interp_exp(ly0, ly1, fw)
        s_mid = s_mass * cx.rho_w[k] / ten_d
        return s_mid, D(0.0), e_lo, D(0.0)

    @named_func(NAME)
    def score_piece_ion(
        chan: chan_t,
        cx: cx_t,
        tally_rows: wp.array2d(dtype=wp.float64),
        hpath: wp.array2d(dtype=wp.float64),
        hflag: wp.array2d(dtype=wp.int32),
        tid: int,
        batch: int,
        g: int,
        vox: int,
        length: D,
        tau: D,
        eps: D,
        species: int,
        gen: int,
        cls: int,
        s_mid: D,
        k: D,
        e_mid: D,
        e_dot: D,
    ):
        """``kernels.score_piece`` for a piece of ``species`` / ``gen`` (history row ``tid``)."""
        s_bar = D(0.0)
        e_bar = D(0.0)
        m1 = D(0.0)
        m2 = D(0.0)
        if (cls & cls_step) != 0:
            s_bar, e_bar = SC.piece_state(s_mid, k, e_mid, e_dot, tau)
            m1, m2 = SC.piece_moments(s_bar, k, length)
            if s_bar <= D(0.0):  # compile-time envelope violated: invalidate the result
                c_neg = chan.res_base + chan.n_res
                tally_rows[tid, c_neg] = tally_rows[tid, c_neg] + D(1.0)
        for ci in range(chan.ch_begin[g], chan.ch_end[g]):
            sel = int(0)
            if (chan.ch_i[ci, 1] & cls) != 0 and chan.ch_sp[ci, species] != 0:
                if gen >= chan.ch_i[ci, 2] and gen <= chan.ch_i[ci, 3]:
                    sel = int(1)
            if sel == 1 and cx.rec_n[ci] > 0:
                # recombined channel: scored by its single-species sub-accumulators; a piece that
                # no sub-accumulator takes would be lost silently: invalidate
                taken = int(0)
                for jr in range(cx.rec_n[ci]):
                    jj = cx.rec_idx[cx.rec_off[ci] + jr]
                    if chan.ch_sp[jj, species] != 0:
                        if gen >= chan.ch_i[jj, 2] and gen <= chan.ch_i[jj, 3]:
                            taken = int(1)
                if taken == 0:
                    c_rec = chan.res_base + chan.n_res
                    tally_rows[tid, c_rec] = tally_rows[tid, c_rec] + D(1.0)
                sel = int(0)
            if sel == 1:
                kind = chan.ch_i[ci, 0]
                f = D(1.0)
                col = chan.ch_i[ci, 4] + vox
                a_pc = D(cx.a_sp[species])
                if kind == 5:  # FE: lookup value at the piece argument
                    li = chan.ch_i[ci, 5]
                    xa = s_bar
                    if chan.lk_i[li, 2] == 0:
                        xa = e_bar / a_pc
                    i, fr, inside = SC.lookup_bin(
                        xa, chan.lk_f[li, 0], chan.lk_f[li, 1], chan.lk_i[li, 0], chan.lk_i[li, 1]
                    )
                    if inside == 0 and (cls & cls_floor) == 0:
                        c_ood = chan.res_base + chan.n_res
                        tally_rows[tid, c_ood] = tally_rows[tid, c_ood] + D(1.0)
                    row = chan.lk_row[li, species]
                    f = FD.lerp(chan.lk_vals[row + i], chan.lk_vals[row + i + 1], fr)
                if kind == 6:  # FL: energy bin of the piece (underflow 0, overflow n + 1)
                    nb = chan.ch_i[ci, 7]
                    b = SC.spectrum_bin(
                        e_bar / a_pc, chan.ch_f[ci, 2], chan.ch_f[ci, 3], nb, chan.ch_i[ci, 8],
                    )  # fmt: skip
                    col = chan.ch_i[ci, 4] + vox * (nb + 2) + b
                x = SC.channel_value(kind, eps, length, m1, m2, s_bar, f)
                c_sub = cx.sub_col[ci]
                if c_sub >= 0:  # rule ls2-sub-path-guard
                    hpath[tid, 1 + c_sub] = hpath[tid, 1 + c_sub] + length
                    if hpath[tid, 1 + c_sub] > cx.sub_bound[c_sub]:
                        hflag[tid, 1] = 1
                        tally_rows[tid, chan.res_base + chan.n_res + 1] = D(1.0)
                n = wp.int64(wp.floor(x * chan.ch_f[ci, 0] + half_d))
                wp.atomic_add(chan.acc, batch, col, n)
                rc = chan.ch_i[ci, 6]
                if rc >= 0:
                    c_res = chan.res_base + rc
                    tally_rows[tid, c_res] = tally_rows[tid, c_res] + (
                        x - wp.float64(n) * chan.ch_f[ci, 1]
                    )

    @named_func(NAME)
    def score_local_ion(
        chan: chan_t,
        cx: cx_t,
        tally_rows: wp.array2d(dtype=wp.float64),
        hpath: wp.array2d(dtype=wp.float64),
        hflag: wp.array2d(dtype=wp.int32),
        tid: int,
        batch: int,
        g: int,
        ix: int,
        iy: int,
        iz: int,
        nxg: int,
        nyg: int,
        nzg: int,
        de: D,
        ch_species: int,
        ch_gen: int,
    ):
        """``kernels.score_local`` of a piece of ``ch_species`` / ``ch_gen``."""
        if chan.n_ch > 0:
            if ix >= 0 and ix < nxg and iy >= 0 and iy < nyg and iz >= 0 and iz < nzg:
                score_piece_ion(
                    chan, cx, tally_rows, hpath, hflag, tid, batch, g,
                    (ix * nyg + iy) * nzg + iz, D(0.0), D(0.0), de, ch_species, ch_gen, 2,
                    D(0.0), D(0.0), D(0.0), D(0.0),
                )  # fmt: skip

    @named_func(NAME)
    def deposit_voxel_sp(
        edep: wp.array2d(dtype=wp.int64),
        edep_sp: wp.array3d(dtype=wp.int64),
        tally_rows: wp.array2d(dtype=wp.float64),
        tid: int,
        batch: int,
        g: int,
        ix: int,
        iy: int,
        iz: int,
        nxg: int,
        nyg: int,
        nzg: int,
        off: int,
        n_grids: int,
        de: D,
        sl: int,
    ):
        """``kernels.deposit_voxel`` without influence; the quanta are also added to the species
        slice ``sl``."""
        d64 = wp.float64(de)
        if ix >= 0 and ix < nxg and iy >= 0 and iy < nyg and iz >= 0 and iz < nzg:
            n = wp.int64(wp.floor(d64 * q_scale + wp.float64(0.5)))
            wp.atomic_add(edep, batch, off + (ix * nyg + iy) * nzg + iz, n)
            wp.atomic_add(edep_sp, batch, sl, off + (ix * nyg + iy) * nzg + iz, n)
            c = n_fixed + n_grids + g
            tally_rows[tid, c] = tally_rows[tid, c] + (d64 - wp.float64(n) * q_mev)
        else:
            tally_rows[tid, n_fixed + g] = tally_rows[tid, n_fixed + g] + d64

    @named_func(NAME)
    def deposit_point_sp(
        edep: wp.array2d(dtype=wp.int64),
        edep_sp: wp.array3d(dtype=wp.int64),
        tally_rows: wp.array2d(dtype=wp.float64),
        hpath: wp.array2d(dtype=wp.float64),
        hflag: wp.array2d(dtype=wp.int32),
        tid: int,
        batch: int,
        px: D,
        py: D,
        pz: D,
        de: D,
        g_origin: wp.array2d(dtype=D),
        g_inv: wp.array2d(dtype=D),
        g_shape: wp.array2d(dtype=int),
        g_off: wp.array(dtype=int),
        n_grids: int,
        chan: chan_t,
        cx: cx_t,
        sl: int,
        ch_species: int,
        ch_gen: int,
    ):
        """``kernels.deposit_point`` (point deposit in every grid) of a piece of ``ch_species``
        / ``ch_gen`` into the species slice ``sl``."""
        p = v3(px, py, pz)
        for g in range(n_grids):
            go = v3(g_origin[g, 0], g_origin[g, 1], g_origin[g, 2])
            gi = v3(g_inv[g, 0], g_inv[g, 1], g_inv[g, 2])
            nxg = g_shape[g, 0]
            nyg = g_shape[g, 1]
            nzg = g_shape[g, 2]
            ix, iy, iz, inside = F.grid_index(p, go, gi, nxg, nyg, nzg)
            deposit_voxel_sp(
                edep, edep_sp, tally_rows, tid, batch, g, ix, iy, iz, nxg, nyg, nzg, g_off[g],
                n_grids, de, sl,
            )  # fmt: skip
            score_local_ion(
                chan, cx, tally_rows, hpath, hflag, tid, batch, g, ix, iy, iz, nxg, nyg, nzg, de,
                ch_species, ch_gen,
            )  # fmt: skip

    @named_func(NAME)
    def ramp_weight_ion(ta: D, tb: D, s_start: D, s_end: D, s_act: D) -> D:
        """``kernels`` ramp weight (as ``reference.ramp_weight``)."""
        return (
            s_start * (tb - ta) + (s_end - s_start) * (tb * tb - ta * ta) / (D(2.0) * s_act)
        ) / (D(0.5) * (s_start + s_end) * s_act)

    @named_func(NAME)
    def deposit_leg_sp(
        edep: wp.array2d(dtype=wp.int64),
        edep_sp: wp.array3d(dtype=wp.int64),
        tally_rows: wp.array2d(dtype=wp.float64),
        hpath: wp.array2d(dtype=wp.float64),
        hflag: wp.array2d(dtype=wp.int32),
        tid: int,
        batch: int,
        g: int,
        px0: D,
        py0: D,
        pz0: D,
        ux: D,
        uy: D,
        uz: D,
        length: D,
        deposit: D,
        s_act: D,
        t_off: D,
        s_start: D,
        s_end: D,
        g_origin: wp.array2d(dtype=D),
        g_spacing: wp.array2d(dtype=D),
        g_inv: wp.array2d(dtype=D),
        g_shape: wp.array2d(dtype=int),
        g_off: wp.array(dtype=int),
        n_grids: int,
        max_pieces: int,
        chan: chan_t,
        cx: cx_t,
        s_mid: D,
        k_ramp: D,
        e_mid: D,
        e_dot: D,
        cls: int,
        sl: int,
        ch_species: int,
        ch_gen: int,
    ) -> int:
        """``kernels.deposit_leg`` (ramp-weighted share of ``deposit`` in every voxel crossed by
        the segment of grid ``g``; returns 1 if the walk exceeded ``max_pieces``)."""
        go = v3(g_origin[g, 0], g_origin[g, 1], g_origin[g, 2])
        gs = v3(g_spacing[g, 0], g_spacing[g, 1], g_spacing[g, 2])
        gi = v3(g_inv[g, 0], g_inv[g, 1], g_inv[g, 2])
        nxg = g_shape[g, 0]
        nyg = g_shape[g, 1]
        nzg = g_shape[g, 2]
        off = g_off[g]
        px = D(px0)
        py = D(py0)
        pz = D(pz0)
        uvec = v3(ux, uy, uz)
        ix, iy, iz, inside0 = F.grid_index(v3(px, py, pz), go, gi, nxg, nyg, nzg)
        remaining = D(length)
        tcur = D(t_off)
        for _it in range(max_pieces):
            if remaining > D(0.0):
                piece, axis = F.seg_piece(v3(px, py, pz), uvec, ix, iy, iz, go, gs, remaining)
                tb = tcur + D(piece)
                eps_p = deposit * ramp_weight_ion(tcur, tb, s_start, s_end, D(s_act))
                deposit_voxel_sp(
                    edep, edep_sp, tally_rows, tid, batch, g, ix, iy, iz, nxg, nyg, nzg, off,
                    n_grids, eps_p, sl,
                )  # fmt: skip
                if chan.n_ch > 0:
                    if ix >= 0 and ix < nxg and iy >= 0 and iy < nyg and iz >= 0 and iz < nzg:
                        score_piece_ion(
                            chan, cx, tally_rows, hpath, hflag, tid, batch, g,
                            (ix * nyg + iy) * nzg + iz, D(piece),
                            tcur + half_d * D(piece) - half_d * D(s_act), eps_p, ch_species,
                            ch_gen, cls, s_mid, k_ramp, e_mid, e_dot,
                        )  # fmt: skip
                tcur = tb
                remaining = remaining - piece
                if axis >= 0:
                    px = px + ux * piece
                    py = py + uy * piece
                    pz = pz + uz * piece
                    ua = D(ux)
                    if axis == 1:
                        ua = uy
                    if axis == 2:
                        ua = uz
                    upward = int(0)
                    step_i = int(-1)
                    if ua > D(0.0):
                        upward = int(1)
                        step_i = int(1)
                    if axis == 0:
                        px = F.plane_position(ix, upward, go[0], gs[0])
                        ix = ix + step_i
                    if axis == 1:
                        py = F.plane_position(iy, upward, go[1], gs[1])
                        iy = iy + step_i
                    if axis == 2:
                        pz = F.plane_position(iz, upward, go[2], gs[2])
                        iz = iz + step_i
        overflow = int(0)
        if remaining > D(0.0):
            overflow = int(1)
            eps_r = deposit * ramp_weight_ion(tcur, tcur + D(remaining), s_start, s_end, D(s_act))
            deposit_voxel_sp(
                edep, edep_sp, tally_rows, tid, batch, g, ix, iy, iz, nxg, nyg, nzg, off,
                n_grids, eps_r, sl,
            )  # fmt: skip
            if chan.n_ch > 0:
                if ix >= 0 and ix < nxg and iy >= 0 and iy < nyg and iz >= 0 and iz < nzg:
                    score_piece_ion(
                        chan, cx, tally_rows, hpath, hflag, tid, batch, g,
                        (ix * nyg + iy) * nzg + iz, D(remaining),
                        tcur + half_d * D(remaining) - half_d * D(s_act), eps_r, ch_species,
                        ch_gen, cls, s_mid, k_ramp, e_mid, e_dot,
                    )  # fmt: skip
        return overflow

    @named_func(NAME)
    def deposit_step_sp(
        edep: wp.array2d(dtype=wp.int64),
        edep_sp: wp.array3d(dtype=wp.int64),
        tally_rows: wp.array2d(dtype=wp.float64),
        hpath: wp.array2d(dtype=wp.float64),
        hflag: wp.array2d(dtype=wp.int32),
        tid: int,
        batch: int,
        p0: v3,
        d0: v3,
        leg1: D,
        hinge: v3,
        d1: v3,
        leg2: D,
        deposit: D,
        s_act: D,
        s_start: D,
        s_end: D,
        g_origin: wp.array2d(dtype=D),
        g_spacing: wp.array2d(dtype=D),
        g_inv: wp.array2d(dtype=D),
        g_shape: wp.array2d(dtype=int),
        g_off: wp.array(dtype=int),
        n_grids: int,
        max_pieces: int,
        chan: chan_t,
        cx: cx_t,
        s_mid: D,
        k_ramp: D,
        e_mid: D,
        e_dot: D,
        sl: int,
        ch_species: int,
        ch_gen: int,
    ) -> int:
        """``kernels.deposit_step`` (both hinge legs in every grid; returns the number of legs
        that exceeded ``max_pieces``)."""
        ovf = int(0)
        for g in range(n_grids):
            if s_act > D(0.0):
                ovf = ovf + deposit_leg_sp(
                    edep, edep_sp, tally_rows, hpath, hflag, tid, batch, g, p0[0], p0[1], p0[2],
                    d0[0], d0[1], d0[2], leg1, deposit, s_act, D(0.0), s_start, s_end, g_origin,
                    g_spacing, g_inv, g_shape, g_off, n_grids, max_pieces, chan, cx, s_mid,
                    k_ramp, e_mid, e_dot, cls_step, sl, ch_species, ch_gen,
                )  # fmt: skip
                ovf = ovf + deposit_leg_sp(
                    edep, edep_sp, tally_rows, hpath, hflag, tid, batch, g, hinge[0], hinge[1],
                    hinge[2], d1[0], d1[1], d1[2], leg2, deposit, s_act, D(leg1), s_start,
                    s_end, g_origin, g_spacing, g_inv, g_shape, g_off, n_grids, max_pieces,
                    chan, cx, s_mid, k_ramp, e_mid, e_dot, cls_step, sl, ch_species, ch_gen,
                )  # fmt: skip
            else:
                go = v3(g_origin[g, 0], g_origin[g, 1], g_origin[g, 2])
                gi = v3(g_inv[g, 0], g_inv[g, 1], g_inv[g, 2])
                nxg = g_shape[g, 0]
                nyg = g_shape[g, 1]
                nzg = g_shape[g, 2]
                ix, iy, iz, inside = F.grid_index(p0, go, gi, nxg, nyg, nzg)
                deposit_voxel_sp(
                    edep, edep_sp, tally_rows, tid, batch, g, ix, iy, iz, nxg, nyg, nzg, g_off[g],
                    n_grids, deposit, sl,
                )  # fmt: skip
                score_local_ion(
                    chan, cx, tally_rows, hpath, hflag, tid, batch, g, ix, iy, iz, nxg, nyg, nzg,
                    deposit, ch_species, ch_gen,
                )  # fmt: skip
        return ovf

    @named_func(NAME)
    def energy_from_range_sp(d: IonNucData, row: int, n_r: int, r_g_cm2: D) -> D:
        """``kernels.energy_from_range`` of the table row ``row`` of the concatenated tables."""
        i, f = FD.log_bin_index(r_g_cm2, d.ln_r0[row], d.inv_dln_r[row], n_r)
        return FD.interp_exp(d.ln_e_of_r[row, i], d.ln_e_of_r[row, i + 1], f)

    @named_func(NAME)
    def residual_energy_sp(d: IonNucData, row: int, n_r: int, r_g_cm2: D) -> D:
        """``kernels.residual_energy`` of the table row ``row``."""
        r_lo = d.r_mass[row, 0]
        e = wp.exp(d.ln_e0[row]) * r_g_cm2 / r_lo
        if r_g_cm2 >= r_lo:
            e = energy_from_range_sp(d, row, n_r, r_g_cm2)
        return e

    @named_func(NAME)
    def residual_range_sp(d: IonNucData, row: int, n_e: int, energy: D) -> D:
        """``kernels.residual_range`` of the table row ``row``."""
        ib, fb = FD.log_bin_index(energy, d.ln_e0[row], d.inv_dln_e[row], n_e)
        r = FD.range_in_bin(
            d.r_mass[row, ib], d.f_mass[row, ib], d.d_f[row, ib], D(1.0) / d.inv_dln_e[row], fb
        )
        if energy < wp.exp(d.ln_e0[row]):
            r = d.r_mass[row, 0] * energy / wp.exp(d.ln_e0[row])
        return r

    @named_func(NAME)
    def deposit_residual_sp(
        edep: wp.array2d(dtype=wp.int64),
        edep_sp: wp.array3d(dtype=wp.int64),
        tally_rows: wp.array2d(dtype=wp.float64),
        hpath: wp.array2d(dtype=wp.float64),
        hflag: wp.array2d(dtype=wp.int32),
        tid: int,
        batch: int,
        ctl: ctl_t,
        d: IonNucData,
        k: int,
        mat: wp.array3d(dtype=wp.int32),
        dens: wp.array3d(dtype=D),
        ix: int,
        iy: int,
        iz: int,
        p0: v3,
        d0: v3,
        energy: D,
        l_in: D,
        g_origin: wp.array2d(dtype=D),
        g_spacing: wp.array2d(dtype=D),
        g_inv: wp.array2d(dtype=D),
        g_shape: wp.array2d(dtype=int),
        g_off: wp.array(dtype=int),
        chan: chan_t,
        cx: cx_t,
        sl: int,
        ch_species: int,
        ch_gen: int,
    ) -> tuple[D, D, int]:
        """``kernels.deposit_residual`` (model ``continuous_residual_v1``) of slot ``k``: returns
        the escaped energy, the scored path length and the number of overflows."""
        n_sub = ctl.n_sub
        n_e = d.n_e[k]
        n_r = d.n_r[k]
        jx = int(ix)
        jy = int(iy)
        jz = int(iz)
        q = v3(p0[0], p0[1], p0[2])
        s_seg = D(0.0)
        e_prev = energy
        e_escape = D(0.0)
        path = D(0.0)
        ovf = int(0)
        n_cross = int(0)
        active = int(1)
        while active == 1:
            m = int(mat[jx, jy, jz])
            row_t = d.tab_off[k] + m
            rho = dens[jx, jy, jz]
            r_in = residual_range_sp(d, row_t, n_e, e_prev)
            l_rem = r_in * D(10.0) / rho
            l_world = wp.max(l_in - s_seg, D(0.0))
            stop = int(0)
            leg = l_world
            if l_rem <= l_world:
                stop = int(1)
                leg = l_rem
            # the transport voxels of the same medium along the leg (transport traversal)
            changed = int(0)
            d_acc = D(0.0)
            walking = int(1)
            while walking == 1:
                d_geo, axis = F.dda_next_clip(
                    q, d0, jx, jy, jz, ctl.origin, ctl.spacing, ctl.z_clip
                )  # fmt: skip
                d_next = d_acc + D(d_geo)
                if d_next >= leg or axis == 3:
                    walking = int(0)
                elif n_cross >= ctl.max_pieces:  # fail closed: the rest in this medium
                    ovf = ovf + 1
                    walking = int(0)
                else:
                    n_cross = n_cross + 1
                    ua = D(d0[0])
                    if axis == 1:
                        ua = d0[1]
                    if axis == 2:
                        ua = d0[2]
                    upward = int(0)
                    step_i = int(-1)
                    if ua > D(0.0):
                        upward = int(1)
                        step_i = int(1)
                    qx = q[0] + d0[0] * d_geo
                    qy = q[1] + d0[1] * d_geo
                    qz = q[2] + d0[2] * d_geo
                    if axis == 0:
                        qx = F.plane_position(jx, upward, ctl.origin[0], ctl.spacing[0])
                        jx = jx + step_i
                    if axis == 1:
                        qy = F.plane_position(jy, upward, ctl.origin[1], ctl.spacing[1])
                        jy = jy + step_i
                    if axis == 2:
                        qz = F.plane_position(jz, upward, ctl.origin[2], ctl.spacing[2])
                        jz = jz + step_i
                    q = v3(qx, qy, qz)
                    if jx < 0 or jx >= ctl.nx or jy < 0 or jy >= ctl.ny or jz < 0 or jz >= ctl.nz:
                        walking = 0  # the world boundary (l_in) ends the leg
                    elif int(mat[jx, jy, jz]) != m or dens[jx, jy, jz] != rho:
                        leg = d_next  # a new leg from the plane in the new medium
                        stop = int(0)
                        changed = int(1)
                        walking = int(0)
                    else:
                        d_acc = d_next
            n_leg = int(1)
            if l_rem > D(0.0):
                n_leg = wp.min(wp.max(int(wp.ceil(D(n_sub) * leg / l_rem)), 1), n_sub)
            l_sub = leg / D(n_leg)
            r_end = D(0.0)
            if stop == 0:
                r_end = wp.max(r_in - leg * rho / D(10.0), D(0.0))
            for j in range(n_leg):
                s0 = s_seg + D(j) * l_sub
                e_k = D(0.0)
                if stop == 0 or j < n_leg - 1:
                    r_k = r_end + (r_in - r_end) * D(n_leg - 1 - j) / D(n_leg)
                    e_k = wp.min(residual_energy_sp(d, row_t, n_r, r_k), e_prev)
                if l_sub <= D(0.0):
                    e_k = e_prev  # an empty leg deposits nothing
                de = e_prev - e_k
                if de > D(0.0):
                    pk = v3(p0[0] + d0[0] * s0, p0[1] + d0[1] * s0, p0[2] + d0[2] * s0)
                    path = path + l_sub
                    ss_mid = D(0.0)
                    ss_k = D(0.0)
                    ss_e = D(0.0)
                    ss_dot = D(0.0)
                    cls = int(cls_step)
                    if chan.n_ch > 0:
                        e_lo = wp.exp(d.ln_e0[row_t])
                        if e_k < e_lo:  # below the table floor: the constant floor state
                            ss_mid, ss_k, ss_e, ss_dot = floor_state_ion(cx, k, e_lo)
                            cls = cls_step | cls_floor
                        else:
                            ss_e = half_d * (e_prev + e_k)
                            ss_mid, ss_k, ss_dot = step_state_ion(chan, cx, k, ss_e, de, l_sub)
                    for g in range(ctl.n_grids):
                        ovf = ovf + deposit_leg_sp(
                            edep, edep_sp, tally_rows, hpath, hflag, tid, batch, g, pk[0], pk[1],
                            pk[2], d0[0], d0[1], d0[2], l_sub, de, l_sub, D(0.0), D(1.0), D(1.0),
                            g_origin, g_spacing, g_inv, g_shape, g_off, ctl.n_grids,
                            ctl.max_pieces, chan, cx, ss_mid, ss_k, ss_e, ss_dot, cls, sl,
                            ch_species, ch_gen,
                        )  # fmt: skip
                e_prev = e_k
            s_seg = s_seg + leg
            if changed == 0:
                active = int(0)
                if stop == 0:
                    e_escape = e_prev  # the energy left at the world boundary
        return e_escape, path, ovf

    return SimpleNamespace(
        ctl=ctl_t,
        cx=cx_t,
        chan=chan_t,
        S=S,
        step_state_ion=step_state_ion,
        floor_state_ion=floor_state_ion,
        score_piece_ion=score_piece_ion,
        score_local_ion=score_local_ion,
        deposit_voxel_sp=deposit_voxel_sp,
        deposit_point_sp=deposit_point_sp,
        deposit_leg_sp=deposit_leg_sp,
        deposit_step_sp=deposit_step_sp,
        energy_from_range_sp=energy_from_range_sp,
        residual_energy_sp=residual_energy_sp,
        residual_range_sp=residual_range_sp,
        deposit_residual_sp=deposit_residual_sp,
    )


# -- host-side builders ---------------------------------------------------------------------------


def n_sub_path_columns(eff: Any) -> int:
    """Number of LS2 sub-accumulators with a finite per-history path bound (the width of the
    per-history path array is ``1 + max(this, 1)``)."""
    plan = eff.channels
    if plan is None or not plan.sub_path_bound_mm:
        return 0
    return sum(1 for b in plan.sub_path_bound_mm if b < math.inf)


def build_ion_ctl(eff: Any, primary_slot: int, *, trace_h0: int = 0) -> Any:
    """The :class:`IonCtl` of ``eff`` (pencil source).  ``gen_cap`` is read from
    ``reference.ION_GENERATION_CAP`` at call time (run time, as the Python reference reads it);
    ``primary_slot`` is the species slot of the primary in the device pack."""
    from ionmc.sources import PencilBeamSource
    from ionmc.transport import reference

    cfg = eff.requested
    run, src, ph, diag = cfg.run, cfg.source, cfg.physics, cfg.diagnostics
    if not isinstance(src, PencilBeamSource):
        raise ValueError("the ion nuclear kernel supports a pencil source only")
    it = eff.ion_nuclear
    geo = eff.geometry
    SP = make_ion_support()
    v3 = make_transport_funcs(wp.float64).vec3

    def vec(x: tuple[float, float, float]) -> Any:
        return v3(wp.float64(x[0]), wp.float64(x[1]), wp.float64(x[2]))

    ctl = SP.ctl()
    s0, s1 = key_from_seed(run.seed)
    ctl.seed0, ctl.seed1 = wp.uint32(s0), wp.uint32(s1)
    ctl.n_batches = run.n_batches
    ctl.max_steps = eff.max_steps
    ctl.mcs = 1 if ph.multiple_scattering else 0
    ctl.straggling = 1 if ph.straggling else 0
    ctl.straggle_gamma = 1 if ph.straggling_model == "bohr_gamma_v1" else 0
    ctl.max_pieces = eff.scoring_pieces
    ctl.n_sub = RESIDUAL_SUBSTEPS
    ctl.eor = 1 if eff.end_of_range_model == "continuous_residual_v1" else 0
    ctl.nx, ctl.ny, ctl.nz = geo.shape
    ctl.n_grids = len(cfg.scoring)
    ctl.trace_k = int(diag.trace_histories)
    ctl.trace_h0 = int(trace_h0)
    ctl.gen_cap = int(reference.ION_GENERATION_CAP)
    ctl.primary_slot = int(primary_slot)
    ctl.col_chan = N_FIXED_TALLIES + 2 * len(cfg.scoring)
    ctl.n_chan_cols = channel_columns(eff)
    ctl.col_nt = ctl.col_chan + ctl.n_chan_cols
    ctl.z_clip = wp.float64(BIG_LENGTH_MM if geo.z_exit_mm is None else float(geo.z_exit_mm))
    ctl.e0 = wp.float64(src.kinetic_energy_mev)
    ctl.sigma_e = wp.float64(src.energy_sigma_mev)
    ctl.sigma_lat = wp.float64(src.lateral_sigma_mm)
    ctl.e_cut_src = wp.float64(it.e_cut_mev[it.primary_id])
    ctl.e_table_max_src = wp.float64(float(eff.tables.e_max_mev.min()))
    ctl.c_alpha = wp.float64(ph.range_alpha)
    ctl.c_rho_f = wp.float64(ph.range_rho_f_mm)
    ctl.c_frac = wp.float64(ph.max_energy_loss_fraction)
    ctl.c_smax = wp.float64(ph.max_step_mm)
    ctl.c_fshort = wp.float64(ph.short_step_fraction)
    ctl.pos0 = vec(src.position_mm)
    ctl.dir = vec(eff.single_unit_direction())
    ctl.origin = vec(geo.origin_mm)
    ctl.spacing = vec(geo.spacing_mm)
    ctl.lo = vec(geo.lower_mm)
    ctl.hi = vec(geo.world_upper_mm)
    return ctl


def build_ion_chan_ext(eff: Any, host: Any, device: str) -> Any:
    """The :class:`IonChanExt` of ``eff`` on ``device``: the water row of every species slot of
    ``host`` (anything with ``sid_list``: the host pack or ``IonNuclearDevicePack.host_meta``),
    the mass numbers per species id, the recombination lists and the LS2 sub-path columns of the
    channel plan.  Without channels: dummy arrays (``n_ch = 0`` never reads them)."""
    SP = make_ion_support()
    cx = SP.cx()
    plan = eff.channels
    tabs = eff.ion_nuclear.tables
    n_k = len(host.sid_list)

    def i32(x: Any) -> Any:
        return wp.array(np.ascontiguousarray(x, dtype=np.int32), dtype=wp.int32, device=device)

    def f64(x: Any) -> Any:
        return wp.array(np.ascontiguousarray(x, dtype=np.float64), dtype=wp.float64, device=device)

    n_w = np.zeros(n_k, dtype=np.int32)
    ln_e0 = np.zeros(n_k)
    inv = np.zeros(n_k)
    rho = np.zeros(n_k)
    rows: list[Any] = [np.zeros(2) for _ in range(n_k)]
    if plan is not None:
        for k, sid in enumerate(host.sid_list):
            t = tabs[sid]
            if t.water_ln_s_mass is None:
                raise ValueError(f"species id {sid}: scoring channels need a water row")
            rows[k] = np.asarray(t.water_ln_s_mass, dtype=np.float64)
            n_w[k] = t.n_water
            ln_e0[k], inv[k], rho[k] = t.water_ln_e0, t.water_inv_dln_e, t.water_density_g_cm3
    width = max(int(r.size) for r in rows)
    ln_s = np.zeros((n_k, width))
    for k, r in enumerate(rows):
        ln_s[k, : r.size] = r
        ln_s[k, r.size :] = r[-1]  # padded with the last value (never read)
    a_sp = np.full(N_SPECIES_SLOTS, int(eff.requested.source.projectile.a), dtype=np.int32)
    for sid, t in tabs.items():
        a_sp[sid] = int(t.projectile.a)
    n_ch = 0 if plan is None else len(plan.channels)
    rec_n = np.zeros(max(n_ch, 1), dtype=np.int32)
    rec_off = np.zeros(max(n_ch, 1), dtype=np.int32)
    rec_idx: list[int] = [0]
    sub_col = np.full(max(n_ch, 1), -1, dtype=np.int32)
    sub_bound: list[float] = []
    if plan is not None:
        for ci, c in enumerate(plan.channels):
            rec_n[ci] = len(c.recombined_from)
            rec_off[ci] = len(rec_idx)
            rec_idx.extend(int(j) for j in c.recombined_from)
            if plan.sub_path_bound_mm and plan.sub_path_bound_mm[ci] < math.inf:
                sub_col[ci] = len(sub_bound)
                sub_bound.append(float(plan.sub_path_bound_mm[ci]))
    sub_bound = sub_bound or [0.0]
    cx.n_w, cx.ln_e0_w, cx.inv_dln_e_w, cx.rho_w = i32(n_w), f64(ln_e0), f64(inv), f64(rho)
    cx.ln_s_w = f64(ln_s)
    cx.a_sp = i32(a_sp)
    cx.rec_n, cx.rec_off, cx.rec_idx = i32(rec_n), i32(rec_off), i32(rec_idx)
    cx.sub_col, cx.sub_bound = i32(sub_col), f64(sub_bound)
    return cx


__all__ = [
    "build_ion_chan_ext",
    "build_ion_ctl",
    "make_ion_support",
    "n_sub_path_columns",
]
