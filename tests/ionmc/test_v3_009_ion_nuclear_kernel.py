"""V3-009 B1 phase 3A: the warp-cpu float64 ion + nuclear kernel (plan A-8 row PAR-HIST, T3-A).

T3-A, single launch, no host: with ``reference.ION_GENERATION_CAP`` patched to 0 (before
``validate``) every accepted nuclear candidate is cap-suppressed, so a history is one launch of
the kernel and the Python reference ``_Reference.run_range`` is directly comparable.  Compared:
the counter rows, ``edep``, ``edep_sp``, the channel accumulators, the end codes and the discrete
trace columns identical; the tally rows by ``|w - p| <= 1e-14 + 1e-12 |p|`` (bitwise is
reported); the continuous trace columns and the end states at rtol = atol = 1e-10.  Cases: the
World3b configurations P1 (4He), P2 (12C), P3 (16O) without multiple scattering and without
tallies, and 12C 250 MeV/u with multiple scattering, scoring channels and a Gaussian source.
Synthetic in-memory table; fixtures only.  Not a clinical claim."""

from __future__ import annotations

import dataclasses
import importlib.util
import sys
from collections.abc import Callable, Iterator
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import warp as wp

from ionmc import config as cfg
from ionmc.scoring import ScoringGrid, TallyRequest, z_slice_fluence_request
from ionmc.sources import PencilBeamSource
from ionmc.species import species_by_name
from ionmc.transport import ion_nuclear_device as DV
from ionmc.transport import reference as ref
from ionmc.transport.channel_device import empty_channel_data, make_channel_data
from ionmc.transport.ion_nuclear_kernel import (
    COUNTER_COLUMNS,
    DBG_NF,
    DBG_NI,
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
from ionmc.transport.tally import N_FIXED_TALLIES, TRACE_N_CONTINUOUS, TRACE_N_DISCRETE

wp.config.log_level = wp.LOG_WARNING

N_SLICES = ref.N_SPECIES_SLICES
PEND = 17
TRACE_K = 2
REPORT: list[str] = []


def _load_world() -> Any:
    if "v3009_world" in sys.modules:
        return sys.modules["v3009_world"]
    p = Path(__file__).resolve().parent / "_v3_009_world.py"
    spec = importlib.util.spec_from_file_location("v3009_world", p)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_world"] = mod
    spec.loader.exec_module(mod)
    return mod


W = _load_world()


def _diag(c: Any) -> Any:
    return dataclasses.replace(
        c,
        diagnostics=cfg.DiagnosticsOptions(
            track_end_positions=True, escape_records=True, trace_histories=TRACE_K
        ),
    )


def _plain(proj: str, e_per_u: float, n: int) -> Any:
    return _diag(W.make_config(proj=proj, e_per_u=e_per_u, n=n, multiple_scattering=False))


def _c250(n: int) -> Any:
    """12C 250 MeV/u, multiple scattering on, Gaussian source, dose / LET / fluence tallies."""
    c = W.make_config(proj="carbon12", e_per_u=250.0, n=n, multiple_scattering=True)
    sp = species_by_name("carbon12").projectile
    assert sp is not None
    e_tot = 250.0 * sp.a
    grids = (
        ScoringGrid((-30.0, -30.0, 0.0), (60.0, 60.0, 2.0), (1, 1, 25), "idd"),
        ScoringGrid((-30.0, -30.0, 0.0), (60.0, 60.0, 5.0), (1, 1, 10), "flu"),
        ScoringGrid((-30.0, -30.0, 0.0), (5.0, 5.0, 5.0), (12, 12, 10), "lat"),
    )
    tallies = [TallyRequest(q, "idd", q) for q in ("dose", "let_d")]  # type: ignore[arg-type]
    tallies += [z_slice_fluence_request(f"fz{z}", "flu", z, sp) for z in range(1, sp.z + 1)]
    tallies += [z_slice_fluence_request(f"lz{z}", "lat", z, sp) for z in (1, 2)]
    src = PencilBeamSource(sp, (0.0, 0.0, -5.0), (0.0, 0.0, 1.0), e_tot, 0.005 * e_tot, 3.0)
    return _diag(dataclasses.replace(c, source=src, scoring=grids, tallies=tuple(tallies)))


CASES: dict[str, Callable[[], Any]] = {
    "P1": lambda: _plain("alpha", 220.0, 16),
    "P2": lambda: _plain("carbon12", 290.0, 16),
    "P3": lambda: _plain("oxygen16", 300.0, 12),
    "C250": lambda: _c250(8),
}


@pytest.fixture(scope="module")
def world_patch() -> Iterator[None]:
    with pytest.MonkeyPatch.context() as mp:
        W.get_world().patch(mp)
        yield


def _reference(eff: Any) -> tuple[Any, np.ndarray, np.ndarray]:
    captured: dict[str, Any] = {}
    real = ref.rows_to_partial

    def spy(h0: int, h1: int, tally_rows: Any, counter_rows: Any, *a: Any, **k: Any) -> Any:
        captured["t"] = np.array(tally_rows, copy=True)
        captured["c"] = np.array(counter_rows, copy=True)
        return real(h0, h1, tally_rows, counter_rows, *a, **k)

    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(ref, "rows_to_partial", spy)
        part = ref._Reference(eff).run_range(0, eff.requested.run.n_histories)
    return part, captured["t"], captured["c"]


def launch_once(
    eff: Any,
    device: str = "cpu",
    *,
    entries: list[tuple[float, ...]] | None = None,
    hists: list[int] | None = None,
    debug_cap: int = 0,
) -> dict[str, Any]:
    """One launch of the kernel over every history of ``eff`` (all rows fresh); returns the
    output arrays as numpy.  With ``entries`` (reference particle entries, 14-tuples of
    ``_particle_inner``) and ``hists`` (their history indices) every row is instead one recorded
    particle (fresh = 0, a stack of 1) run by the debug kernel (record buffer ``debug_cap``)."""
    cfgr = eff.requested
    it = eff.ion_nuclear
    n = cfgr.run.n_histories if entries is None else len(entries)
    n_b = cfgr.run.n_batches
    n_g = len(cfgr.scoring)
    pack = DV.cached_ion_nuclear_device(it, eff, device=device)
    meta = pack.host_meta
    prim_slot = int(pack.arrays["slot_of_sid"].numpy()[it.primary_id])
    SP = make_ion_support()
    ctl = build_ion_ctl(eff, prim_slot)
    cx = build_ion_chan_ext(eff, meta, device)
    a_prim = int(cfgr.source.projectile.a)
    if eff.channels is None:
        chan = empty_channel_data(SP.S, device)
    else:
        chan = make_channel_data(
            SP.S, eff.channels, eff.tables, n_batches=n_b, n_grids=n_g, a_nucleon=a_prim,
            species_id=int(it.primary_id), generation=0, device=device,
        )  # fmt: skip
    kern = make_ion_nuclear_kernel(entries is None, entries is not None, meta.map_eval)
    geo = eff.geometry
    sizes = [g.n_voxels for g in cfgr.scoring]
    offs = np.concatenate(([0], np.cumsum(sizes)[:-1])).astype(np.int64)
    total_vox = int(sum(sizes))

    def f64(a: Any) -> Any:
        return wp.array(np.ascontiguousarray(a, dtype=np.float64), dtype=wp.float64, device=device)

    mat: Any = wp.array(np.ascontiguousarray(geo.material_index), dtype=wp.int32, device=device)
    dens = f64(geo.densities_g_cm3())
    g_origin = f64([list(g.origin_mm) for g in cfgr.scoring])
    g_spacing = f64([list(g.spacing_mm) for g in cfgr.scoring])
    g_inv = f64([[1.0 / x for x in g.spacing_mm] for g in cfgr.scoring])
    g_shape: Any = wp.array(
        np.array([list(g.shape) for g in cfgr.scoring], dtype=np.int64), dtype=int, device=device
    )
    g_off: Any = wp.array(offs, dtype=int, device=device)
    n_cols = N_FIXED_TALLIES + 2 * n_g + channel_columns(eff) + len(TALLY_NUCLEAR_COLUMNS)
    n_sub = n_sub_path_columns(eff)
    k_tr = min(TRACE_K, n)
    z = {
        "act": wp.array(np.arange(n, dtype=np.int32), dtype=wp.int32, device=device),
        "hist_h": wp.array(
            np.arange(n, dtype=np.uint32) if hists is None else np.array(hists, dtype=np.uint32),
            dtype=wp.uint32,
            device=device,
        ),
        "fresh": wp.array(
            np.full(n, 1 if entries is None else 0, dtype=np.int32), dtype=wp.int32, device=device
        ),
        "stk_f": wp.zeros((n, STACK_DEPTH, 8), dtype=wp.float64, device=device),
        "stk_i": wp.zeros((n, STACK_DEPTH, 6), dtype=wp.int32, device=device),
        "stk_n": wp.zeros(n, dtype=wp.int32, device=device),
        "pend_n": wp.zeros(n, dtype=wp.int32, device=device),
        "pend_f": wp.zeros((n, PEND, 4), dtype=wp.float64, device=device),
        "pend_i": wp.zeros((n, PEND, 3), dtype=wp.int32, device=device),
        "slot": wp.zeros(n, dtype=wp.int32, device=device),
        "ps_f": wp.zeros((n, 16), dtype=wp.float64, device=device),
        "ps_i": wp.zeros((n, 16), dtype=wp.int32, device=device),
        "edep": wp.zeros((n_b, total_vox), dtype=wp.int64, device=device),
        "edep_sp": wp.zeros((n_b, N_SLICES, total_vox), dtype=wp.int64, device=device),
        "tally_rows": wp.zeros((n, n_cols), dtype=wp.float64, device=device),
        "counter_rows": wp.zeros((n, len(COUNTER_COLUMNS)), dtype=wp.int32, device=device),
        "hpath": wp.zeros((n, 1 + max(n_sub, 1)), dtype=wp.float64, device=device),
        "hflag": wp.zeros((n, 2), dtype=wp.int32, device=device),
        "end_state": wp.zeros((n, 11), dtype=wp.float64, device=device),
        "end_code": wp.array(np.full(n, -1, dtype=np.int32), dtype=wp.int32, device=device),
        "trace_i": wp.zeros(
            (max(k_tr, 1), eff.max_steps, TRACE_N_DISCRETE), dtype=wp.int32, device=device
        ),
        "trace_f": wp.zeros(
            (max(k_tr, 1), eff.max_steps, TRACE_N_CONTINUOUS), dtype=wp.float64, device=device
        ),
        "trace_n": wp.zeros(max(k_tr, 1), dtype=wp.int32, device=device),
        "dbg_n": wp.zeros(1, dtype=wp.int32, device=device),
        "dbg_i": wp.zeros((max(debug_cap, 1), DBG_NI), dtype=wp.int32, device=device),
        "dbg_f": wp.zeros((max(debug_cap, 1), DBG_NF), dtype=wp.float64, device=device),
    }
    if entries is not None:
        e = np.array(entries, dtype=np.float64)  # px py pz ux uy uz T sid gid gen ix iy iz p1v1
        z["stk_f"] = wp.array(
            np.pad(
                e[:, [0, 1, 2, 3, 4, 5, 6, 13]][:, None, :], ((0, 0), (0, STACK_DEPTH - 1), (0, 0))
            ),
            dtype=wp.float64, device=device,
        )  # fmt: skip
        z["stk_i"] = wp.array(
            np.pad(e[:, 7:13].astype(np.int32)[:, None, :], ((0, 0), (0, STACK_DEPTH - 1), (0, 0))),
            dtype=wp.int32, device=device,
        )  # fmt: skip
        z["stk_n"] = wp.array(np.ones(n, dtype=np.int32), dtype=wp.int32, device=device)
    inputs = [
        ctl, pack.data, chan, cx, mat, dens, g_origin, g_spacing, g_inv, g_shape, g_off,
        z["act"], z["hist_h"], z["fresh"], z["stk_f"], z["stk_i"], z["stk_n"], z["pend_n"],
        z["pend_f"], z["pend_i"], z["slot"], z["ps_f"], z["ps_i"], z["edep"], z["edep_sp"],
        z["tally_rows"], z["counter_rows"], z["hpath"], z["hflag"], z["end_state"],
        z["end_code"], z["trace_i"], z["trace_f"], z["trace_n"], z["dbg_n"], z["dbg_i"], z["dbg_f"],
    ]  # fmt: skip
    wp.launch(kern, dim=n, inputs=inputs, device=device)
    wp.synchronize()
    out = {k: v.numpy() for k, v in z.items()}
    out["offsets"], out["sizes"] = offs, sizes
    out["channel_acc"] = None if eff.channels is None else chan.acc.numpy()
    out["n_traced"] = k_tr
    return out


def _bitwise(a: np.ndarray, b: np.ndarray) -> bool:
    return bool(np.array_equal(a.view(np.uint64), np.ascontiguousarray(b).view(np.uint64)))


@pytest.mark.parametrize("name", list(CASES))
def test_single_launch_parity(name: str, world_patch: None) -> None:
    with pytest.MonkeyPatch.context() as mp:
        if name != "C250":  # validate accepts cap 0 without tallies; the path terms derive from it
            mp.setattr(ref, "ION_GENERATION_CAP", 0)
        eff = cfg.validate(CASES[name]())
        # with tallies the channel bounds need a positive cap: validated at the default cap and
        # run at cap 0 (both backends read the cap at run time; the bounds are then conservative)
        mp.setattr(ref, "ION_GENERATION_CAP", 0)
        assert eff.ion_nuclear is not None and eff.nuclear is None
        part, t_ref, c_ref = _reference(eff)
        out = launch_once(eff)
    n = eff.requested.run.n_histories
    n_g = len(eff.requested.scoring)
    # discrete outputs: identical
    assert out["slot"].max() == 0, "an event exit at cap 0"
    assert (out["stk_n"] == 0).all()
    assert np.array_equal(out["counter_rows"], c_ref), "counter rows"
    for g, a in enumerate(part.edep):
        o, s = int(out["offsets"][g]), out["sizes"][g]
        assert np.array_equal(out["edep"][:, o : o + s], a), f"edep[{g}]"
        sp_ref = part.meta["species_edep"][g]
        assert np.array_equal(out["edep_sp"][:, :, o : o + s], sp_ref), f"edep_sp[{g}]"
    if eff.channels is not None:
        assert np.array_equal(out["channel_acc"], part.channel_acc), "channel accumulators"
    diag = part.diagnostics
    assert np.array_equal(out["end_code"].astype(np.int8), diag.end_code), "end codes"
    n_tr = out["n_traced"]
    ti = np.concatenate([out["trace_i"][k, : out["trace_n"][k]] for k in range(n_tr)], axis=0)
    tf = np.concatenate([out["trace_f"][k, : out["trace_n"][k]] for k in range(n_tr)], axis=0)
    assert np.array_equal(ti, diag.trace_int), "trace (discrete columns)"
    # continuous outputs: by the rule
    w, p = out["tally_rows"], t_ref
    assert w.shape == p.shape
    tol = 1e-14 + 1e-12 * np.abs(p)
    bad = np.argwhere(np.abs(w - p) > tol)
    assert bad.size == 0, f"tally rows differ at (history, column) {bad[:5].tolist()}"
    rtol = 1e-10
    assert np.allclose(tf, diag.trace_float, rtol=rtol, atol=rtol), "trace (continuous)"
    end_pos, end_dir = out["end_state"][:, 0:3], out["end_state"][:, 3:6]
    assert np.allclose(end_pos, diag.end_position_mm, rtol=rtol, atol=rtol, equal_nan=True)
    assert np.allclose(end_dir, diag.end_direction, rtol=rtol, atol=rtol, equal_nan=True)
    assert np.allclose(out["end_state"][:, 6], diag.end_energy_mev, rtol=rtol, atol=rtol)
    bit = {
        "tally_rows": _bitwise(w, p),
        "trace_float": _bitwise(tf, diag.trace_float),
        "end_states": _bitwise(out["end_state"][:, :7], np.hstack(
            [diag.end_position_mm, diag.end_direction, diag.end_energy_mev[:, None]]
        )),
    }  # fmt: skip
    line = (
        f"T3-A {name}: n={n} G={n_g} steps(trace)={len(ti)} bitwise={bit} "
        f"max|w-p|={float(np.max(np.abs(w - p))):.3e} cap_overflow="
        f"{int(c_ref[:, COUNTER_COLUMNS.index('generation_cap_overflow')].sum())} "
        f"counters={dict(zip(COUNTER_COLUMNS, c_ref.sum(axis=0).tolist(), strict=True))}"
    )
    REPORT.append(line)
    print(line)
    cap_ref = int(c_ref[:, COUNTER_COLUMNS.index("generation_cap_overflow")].sum())
    cap_kern = int(out["counter_rows"][:, COUNTER_COLUMNS.index("generation_cap_overflow")].sum())
    assert cap_kern == cap_ref, f"{name}: cap overflow kernel {cap_kern} != reference {cap_ref}"
    if name == "P1":  # 4He at 220 MeV/u: no nuclear candidate is accepted within 50 mm
        assert cap_ref == 0, "P1: no accepted candidate expected"
    else:  # the fixture must keep exercising the cap branch (an accepted, suppressed candidate)
        assert cap_ref > 0, f"{name}: the cap-suppression branch is not covered"
