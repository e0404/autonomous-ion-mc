"""V3-009 B1 phase 4 (plan A-8 row PAR-HIST, CI set): the warp-cpu float64 ion + nuclear round
driver ``warp_ion_nuclear.run_qualification`` against the Python reference ``_Reference``.

Both backends run inside ONE ``MonkeyPatch`` context on the same validated ``eff`` (the forced
path builders of ``_v3_009_pyref_pin.CONFIGS`` patch both).  Compared, strict, no tie clause:
the counter rows and sums, ``edep`` / ``edep_sp`` / ``channel_acc``, the end codes and the discrete
trace columns identical; the continuous trace columns and end states at rtol = atol = 1e-10; the
event records (sorted by history, genealogy id and event block) discrete identical and floats at
1e-10; the per-history tally rows by ``|w - p| <= 1e-14 + 1e-12 |p|`` (bitwise equality is
REPORTED, not required); the exact tally components at the same tolerance.  Every forced case
asserts that its path was exercised on BOTH backends.  Synthetic in-memory table, fixtures only.
Not a clinical claim."""

from __future__ import annotations

import dataclasses
import importlib.util
import math
import os
import sys
import time
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc import config as cfg
from ionmc.errors import UnsupportedCombinationError
from ionmc.nuclear import ion_events as IE
from ionmc.scoring import ScoringGrid, TallyRequest, z_slice_fluence_request
from ionmc.sources import PencilBeamSource
from ionmc.species import species_by_name
from ionmc.transport import ion_event_host
from ionmc.transport import reference as ref
from ionmc.transport import warp_ion_nuclear as WN
from ionmc.transport.ion_event_host import Disposition
from ionmc.transport.run import channel_columns


def _load_pin() -> Any:
    if "v3009_pyref_pin" in sys.modules:
        return sys.modules["v3009_pyref_pin"]
    p = Path(__file__).resolve().parent / "_v3_009_pyref_pin.py"
    spec = importlib.util.spec_from_file_location("v3009_pyref_pin", p)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_pyref_pin"] = mod
    spec.loader.exec_module(mod)
    return mod


PIN = _load_pin()
W = PIN.world_module()
Builder = Callable[[Any, pytest.MonkeyPatch], Any]
RTOL = 1e-10


# -- configurations beyond the pinned P1-P9 ------------------------------------------------------


def _c250(world: Any, mp: pytest.MonkeyPatch) -> Any:
    """12C 250 MeV/u, multiple scattering on, Gaussian source, dose / LET / fluence tallies."""
    world.patch(mp)
    c = W.make_config(proj="carbon12", e_per_u=250.0, n=8, multiple_scattering=True)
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
    c = dataclasses.replace(c, source=src, scoring=grids, tallies=tuple(tallies))
    c = dataclasses.replace(c, diagnostics=cfg.DiagnosticsOptions(**PIN._DIAG))
    return cfg.validate(c)


def _p2(world: Any, mp: pytest.MonkeyPatch) -> Any:
    return PIN.CONFIGS["P2"][3](world, mp)


def _sigma40(world: Any, mp: pytest.MonkeyPatch) -> Any:
    eff = _p2(world, mp)
    it = eff.ion_nuclear
    for sid, rows in list(it.rows.items()):
        mp.setitem(
            it.rows,
            sid,
            tuple(
                dataclasses.replace(
                    r,
                    sigma_mass_cm2_g=r.sigma_mass_cm2_g * 40.0,
                    sigma_hat_window=r.sigma_hat_window * 40.0,
                    sigma_hat_end=r.sigma_hat_end * 40.0,
                )
                for r in rows
            ),
        )
    return eff


def _untabulated(world: Any, mp: pytest.MonkeyPatch) -> Any:
    PIN._force(mp, "oxygen16", (6, 12), (0, 0, 0, 0, 0, 1))  # 16O -> 12C + ...: 12C is a product
    eff = PIN._eff(world, mp, proj="oxygen16", n=16, e_per_u=300.0)
    mp.delitem(eff.ion_nuclear.rows, 5)  # 12C (species id 5) is not tabulated
    return eff


def _p4_overflow(world: Any, mp: pytest.MonkeyPatch) -> Any:
    """P4 (every 12C event forced to 3 alpha) with the live stack capacity shrunk to 2 on BOTH
    backends (the host-side push check; the kernel only pops), so the third child overflows."""
    mp.setattr(ref, "STACK_CAPACITY", 2)
    mp.setattr(WN, "STACK_DEPTH", 2)
    return PIN.CONFIGS["P4"][3](world, mp)


def _lambda_fallback(world: Any, mp: pytest.MonkeyPatch) -> Any:
    real = IE.sample_ion_event

    def wrapped(*a: Any, **k: Any) -> Any:
        ev = real(*a, **k)
        # a deterministic function of the event (the two backends run events in different order)
        if ev.status == "ok" and int(abs(a[5]) * 1.0e3) % 3 == 0:
            return dataclasses.replace(ev, lam=0.5)
        return ev

    mp.setattr(IE, "sample_ion_event", wrapped)
    return _sigma40(world, mp)


def _below_cutoff(world: Any, mp: pytest.MonkeyPatch) -> Any:
    eff = _sigma40(world, mp)
    mp.setitem(eff.ion_nuclear.e_cut_mev, 0, 250.0)  # protons below 250 MeV are deposited locally
    return eff


# name -> (builder, n histories, [(label, predicate on the run summary)])
def _cnt(name: str) -> Callable[[dict[str, Any]], bool]:
    return lambda s: s["counters"][name] > 0


def _disp(d: Disposition) -> Callable[[dict[str, Any]], bool]:
    return lambda s: any(p[3] == int(d) for e in s["events"] for p in e["d"][9:])


def _escape(s: dict[str, Any]) -> bool:
    ntn = WN._NT
    cols = [s["col_nt"] + ntn[f"fragment_escaped_z{z}"] for z in range(1, 9)]
    return bool(s["tally_rows"][:, cols].sum() > 0.0)


def _events(s: dict[str, Any]) -> bool:
    return len(s["events"]) > 0


def _deep(s: dict[str, Any]) -> bool:  # a fragment (generation >= 1) interacted
    return any(e["d"][8] >= 2 for e in s["events"])


CASES: dict[str, tuple[Builder, int, Callable[[dict[str, Any]], bool]]] = {
    "C250": (_c250, 8, _events),
    "P4": (_p4_overflow, 16, _cnt("queue_overflow")),
    "P5": (PIN.CONFIGS["P5"][3], 16, _disp(Disposition.LOCALISED)),
    "P6": (PIN.CONFIGS["P6"][3], 16, _cnt("fragment_above_domain")),
    "P7": (PIN.CONFIGS["P7"][3], 16, _cnt("partition_failure")),
    "P8": (PIN.CONFIGS["P8"][3], 16, _cnt("generation_cap_overflow")),
    "sigma40": (_sigma40, 8, _deep),
    "untabulated": (_untabulated, 16, _cnt("fragment_untabulated")),
    "lambda_fallback": (_lambda_fallback, 16, _cnt("partition_lambda_fallback")),
    "below_cutoff": (_below_cutoff, 16, _disp(Disposition.CUTOFF)),
    "fragment_escape": (_p2, 16, _escape),
}


# -- running both backends -----------------------------------------------------------------------


def _summary(
    part: Any, tally_rows: np.ndarray, counter_rows: np.ndarray, events: list[dict[str, Any]],
    eff: Any, seconds: float,
) -> dict[str, Any]:  # fmt: skip
    names = (
        WN.COUNTER_COLUMNS
    )  # the reference's counter_names of an ion + nuclear run (same order, asserted below)
    n_g = len(eff.requested.scoring)
    csum = counter_rows.astype(np.int64).sum(axis=0).tolist()
    return {
        "part": part,
        "tally_rows": tally_rows,
        "counter_rows": counter_rows,
        "counters": dict(zip(names, csum, strict=True)),
        "events": sorted(events, key=lambda e: e["key"]),
        "col_nt": 6 + 2 * n_g + channel_columns(eff),
        "seconds": seconds,
    }  # fmt: skip


def _both(
    builder: Builder, n: int, *, extra: Callable[[Any, pytest.MonkeyPatch], None] | None = None
) -> tuple[Any, dict[str, Any], dict[str, Any]]:
    """Run the reference and the warp-cpu driver on ``[0, n)`` inside ONE MonkeyPatch context."""
    world = W.get_world()
    cap: dict[str, Any] = {}
    ev_ref: list[dict[str, Any]] = []
    ev_warp: list[dict[str, Any]] = []
    real_rows = ref.rows_to_partial
    real_out = ion_event_host.ion_event_outcome

    def rows_spy(h0: int, h1: int, tr: Any, cr: Any, *a: Any, **k: Any) -> Any:
        cap["t"], cap["c"] = np.array(tr, copy=True), np.array(cr, copy=True)
        return real_rows(h0, h1, tr, cr, *a, **k)

    def rows_spy_w(h0: int, h1: int, tr: Any, cr: Any, *a: Any, **k: Any) -> Any:
        cap["tw"], cap["cw"] = np.array(tr, copy=True), np.array(cr, copy=True)
        return real_rows(h0, h1, tr, cr, *a, **k)

    def out_spy(sink: list[dict[str, Any]]) -> Callable[..., Any]:
        def f(ctx: Any, req: Any, rows: Any, block: Any) -> Any:
            out = real_out(ctx, req, rows, block)
            sink.append(WN.event_record(req, out))
            return out

        return f

    with pytest.MonkeyPatch.context() as mp:
        eff = builder(world, mp)
        if extra is not None:
            extra(eff, mp)
        assert eff.ion_nuclear is not None and eff.nuclear is None
        mp.setattr(ref, "rows_to_partial", rows_spy)
        mp.setattr(ref, "ion_event_outcome", out_spy(ev_ref))
        t0 = time.perf_counter()
        runner = ref._Reference(eff)
        p_ref = runner.run_range(0, n)
        s_ref = time.perf_counter() - t0
        assert tuple(runner.counter_names) == WN.COUNTER_COLUMNS
        mp.setattr(WN, "rows_to_partial", rows_spy_w)
        mp.setattr(ion_event_host, "ion_event_outcome", out_spy(ev_warp))
        t0 = time.perf_counter()
        p_warp = WN.run_qualification(eff, 0, n)
        s_warp = time.perf_counter() - t0
    r = _summary(p_ref, cap["t"], cap["c"], ev_ref, eff, s_ref)
    w = _summary(p_warp, cap["tw"], cap["cw"], ev_warp, eff, s_warp)
    return eff, r, w


def _bitwise(a: np.ndarray, b: np.ndarray) -> bool:
    return bool(np.array_equal(a.view(np.uint64), np.ascontiguousarray(b).view(np.uint64)))


def _first_event_mismatch(er: list[dict[str, Any]], ew: list[dict[str, Any]]) -> str:
    if len(er) != len(ew):
        return f"event count reference {len(er)} != warp {len(ew)}"
    for a, b in zip(er, ew, strict=True):
        if a["key"] != b["key"] or a["d"] != b["d"]:
            for i, (x, y) in enumerate(zip(a["d"], b["d"], strict=False)):
                if x != y:
                    return f"(h, gid, nc)={a['key']} d[{i}] reference {x!r} warp {y!r}"
            return f"(h, gid, nc)={a['key']} vs {b['key']}: discrete length"
        if not np.allclose(a["f"], b["f"], rtol=RTOL, atol=RTOL):
            return f"(h, gid, nc)={a['key']} floats reference {a['f']} warp {b['f']}"
    return ""


def _compare(name: str, eff: Any, r: dict[str, Any], w: dict[str, Any]) -> str:
    pr, pw = r["part"], w["part"]
    assert np.array_equal(w["counter_rows"], r["counter_rows"]), f"{name}: counter rows"
    assert list(pw.counter_sums) == list(pr.counter_sums), f"{name}: counter sums"
    for g, a in enumerate(pr.edep):
        assert np.array_equal(pw.edep[g], a), f"{name}: edep[{g}]"
        assert np.array_equal(pw.meta["species_edep"][g], pr.meta["species_edep"][g]), (
            f"{name}: edep_sp[{g}]"
        )
    if eff.channels is not None:
        assert np.array_equal(pw.channel_acc, pr.channel_acc), f"{name}: channel_acc"
    dr, dw = pr.diagnostics, pw.diagnostics
    assert dr is not None and dw is not None
    assert np.array_equal(dw.end_code, dr.end_code), f"{name}: end codes"
    assert np.array_equal(dw.trace_int, dr.trace_int), f"{name}: trace (discrete)"
    msg = _first_event_mismatch(r["events"], w["events"])
    assert not msg, f"{name}: first unresolved discrete/event mismatch: {msg}"
    assert np.allclose(dw.trace_float, dr.trace_float, rtol=RTOL, atol=RTOL), f"{name}: trace"
    for f in ("end_position_mm", "end_direction", "end_energy_mev"):
        a, b = getattr(dw, f), getattr(dr, f)
        assert np.allclose(a, b, rtol=RTOL, atol=RTOL, equal_nan=True), f"{name}: {f}"
    tw, tr = w["tally_rows"], r["tally_rows"]
    assert tw.shape == tr.shape
    bad = np.argwhere(np.abs(tw - tr) > 1e-14 + 1e-12 * np.abs(tr))
    assert bad.size == 0, f"{name}: tally rows differ at (history, column) {bad[:5].tolist()}"
    assert len(pw.tally_components) == len(pr.tally_components)
    for c, (cw, cr) in enumerate(zip(pw.tally_components, pr.tally_components, strict=True)):
        a, b = math.fsum(cw), math.fsum(cr)
        assert abs(a - b) <= 1e-14 + 1e-12 * abs(b), f"{name}: tally component {c}"
    nz = tr != 0.0
    rel = float(np.max(np.abs(tw - tr)[nz] / np.abs(tr)[nz])) if nz.any() else 0.0
    return (
        f"PAR-HIST {name}: n={tr.shape[0]} events={len(r['events'])} "
        f"tally_rows_bitwise={'yes' if _bitwise(tw, tr) else 'no'} max_rel_dev={rel:.3e} "
        f"rounds={pw.meta['rounds']} python_s={r['seconds']:.2f} warp_s={w['seconds']:.2f} "
        f"compile_s={pw.meta['compile_s']:.2f}"
    )


@pytest.mark.parametrize("name", list(CASES))
def test_par_hist(name: str) -> None:
    builder, n, covered = CASES[name]
    eff, r, w = _both(builder, n)
    line = _compare(name, eff, r, w)
    print(line)
    assert covered(r), f"{name}: the forced path is not exercised on the REFERENCE"
    assert covered(w), f"{name}: the forced path is not exercised on the WARP backend"


# -- chunking, persistence, public contract ------------------------------------------------------


def test_chunk_invariance_bitwise() -> None:
    world = W.get_world()
    with pytest.MonkeyPatch.context() as mp:
        eff = _c250(world, mp)
        a = WN.IonNuclearWarpRunner(eff, chunk=3).run_range(0, 8)
        b = WN.IonNuclearWarpRunner(eff, chunk=8).run_range(0, 8)
    assert a.tally_components == b.tally_components
    assert a.counter_sums == b.counter_sums
    for x, y in zip(a.edep, b.edep, strict=True):
        assert np.array_equal(x, y)
    for x, y in zip(a.meta["species_edep"], b.meta["species_edep"], strict=True):
        assert np.array_equal(x, y)
    assert np.array_equal(a.channel_acc, b.channel_acc)
    da, db = a.diagnostics, b.diagnostics
    assert da is not None and db is not None
    for f in dataclasses.fields(da):
        x, y = getattr(da, f.name), getattr(db, f.name)
        assert np.array_equal(x, y, equal_nan=True), f.name
    assert len(a.meta["rounds"]) == 3 and len(b.meta["rounds"]) == 1


def test_run_qualification_never_persists(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    world = W.get_world()
    monkeypatch.chdir(tmp_path)
    with pytest.MonkeyPatch.context() as mp:
        eff = _p2(world, mp)
        part = WN.run_qualification(eff, 0, 4)
        part_ref = ref._Reference(eff).run_range(0, 4)
    assert part.meta["backend_qualification"] == "b1-unqualified"
    assert WN.run_qualification is not WN.run_public_range
    # CAP-B1 (ii): the same runner result structure as ``_Reference.run_range``. The ion model of
    # decision 0047 runs with ``eff.nuclear`` None, so the reference attaches NO
    # ``nuclear_diagnostics`` block for ion + nuclear runs (reference.py: only ``if self.nuc is not
    # None``, the proton model of decision 0041); the qualification result mirrors the reference
    # key set exactly, plus its own qualification/timing keys only.
    assert "nuclear_diagnostics" not in part_ref.meta
    qual_keys = {"backend_qualification", "device", "compile_s", "rounds", "total_s"}
    assert set(part.meta) - qual_keys == set(part_ref.meta)
    assert part.tally_components is not None and part_ref.tally_components is not None
    assert type(part) is type(part_ref)
    assert os.listdir(tmp_path) == []  # nothing written to the working directory


def test_runner_refusals() -> None:
    world = W.get_world()
    with pytest.MonkeyPatch.context() as mp:
        eff = _p2(world, mp)
        with pytest.raises(UnsupportedCombinationError):
            WN.IonNuclearWarpRunner(eff, device="cuda")
        c32 = dataclasses.replace(
            eff.requested, run=dataclasses.replace(eff.requested.run, precision="float32")
        )
        with pytest.raises(UnsupportedCombinationError):
            WN.IonNuclearWarpRunner(dataclasses.replace(eff, requested=c32))
        with pytest.raises(UnsupportedCombinationError):
            WN.IonNuclearWarpRunner(dataclasses.replace(eff, ion_nuclear=None))


PRE_FLIP_WARP_BACKENDS_2026_12_16 = "not before V3-005B (rejected before transport)"
POST_FLIP_WARP_BACKENDS = (
    "warp-cpu float64 only, ion model of decision 0047, qualified by the plan A-8 B1 rows at "
    "0fe30eb8145ef931e2ab8ae6c0db0e5273204c54; warp-cuda rejected before transport"
)


def test_cap_b1_pre_flip_contract_history() -> None:
    """The pre-flip contract (2026-12-16, commit 0fe30eb) lives in the dated history fixture; the
    live contract now accepts warp-cpu float64 ion + nuclear and refuses the other three cells."""
    import json

    import ionmc

    hist = Path(__file__).resolve().parent / "data" / "cap_b1_history" / "pre-flip-2026-12-16.json"
    h = json.loads(hist.read_text())
    assert h["nuclear_section"]["warp_backends"] == PRE_FLIP_WARP_BACKENDS_2026_12_16
    assert ionmc.capabilities(nuclear=True)["nuclear"]["warp_backends"] != (
        PRE_FLIP_WARP_BACKENDS_2026_12_16
    )
    world = W.get_world()
    with pytest.MonkeyPatch.context() as mp:
        eff = _p2(world, mp)
        base = eff.requested
        for backend, precision, accepted in (
            ("warp-cpu", "float64", True),
            ("warp-cpu", "float32", False),
            ("warp-cuda", "float64", False),
            ("warp-cuda", "float32", False),
        ):
            run = dataclasses.replace(base.run, backend=backend, precision=precision)
            c = dataclasses.replace(base, run=run)
            if accepted:
                cfg.validate(c)
            else:
                with pytest.raises(UnsupportedCombinationError):
                    cfg.validate(c)


def test_cap_b1_post_flip_contract() -> None:
    import ionmc

    nuc = ionmc.capabilities(nuclear=True)["nuclear"]
    assert nuc["warp_backends"] == POST_FLIP_WARP_BACKENDS
    assert WN.QUALIFICATION_EVIDENCE_SHA in nuc["warp_backends"]
    assert len(WN.QUALIFICATION_EVIDENCE_SHA) == 40
    assert nuc["backends"] == ["python", "warp-cpu"]
    assert nuc["backends_by_source"]["proton"] == ["python"]
    ions = [k for k in nuc["backends_by_source"] if k != "proton"]
    assert ions and all(nuc["backends_by_source"][k] == ["python", "warp-cpu"] for k in ions)
    assert nuc["ion"]["backend_qualification"] == WN.BACKEND_QUALIFICATION
