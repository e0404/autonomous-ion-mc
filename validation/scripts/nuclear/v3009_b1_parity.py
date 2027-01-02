"""V3-009 B1 shared strict comparison (plan A-8 rows PAR-HIST, PAR-STAT, PAR-FN; B1 clarification 1).

Pure functions, no pytest, no import of ``tests``: the per-history capture of the Python reference and
of the warp-cpu float64 ion + nuclear qualification driver (``warp_ion_nuclear.run_qualification``),
the strict per-field comparison of two captures, the PAR-FN recorded-input twin evaluation with its
coverage assertions, and the PAR-STAT per-batch observables with the CONS-2 / CONS-5 checks.  The
rules of the per-history comparison are those of ``tests/ionmc/test_v3_009_b1_par_hist.py``
(counters, edep, channel_acc, end codes and discrete trace identical; continuous trace and end states
at rtol = atol = 1e-10; events discrete identical and floats 1e-10; tally rows
``<= 1e-14 + 1e-12 |p|``; tally components fsum at the same bound), returned as a per-field verdict
dictionary instead of asserts.  Nothing here changes ``src/ionmc``.  Not a clinical claim.
"""

from __future__ import annotations

import importlib.util
import math
import sys
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
import warp as wp

from ionmc.transport import ion_event_host
from ionmc.transport import ion_nuclear_device as D
from ionmc.transport import reference as ref
from ionmc.transport import warp_ion_nuclear as WN
from ionmc.physics.nuclear import make_nuclear
from ionmc.transport.run import channel_columns, counters_summary
from ionmc.transport.tally import TALLY_NAMES

wp.config.log_level = wp.LOG_WARNING

HERE = Path(__file__).resolve().parent
RTOL = 1e-10  # continuous trace, end states, event floats
ROW_ATOL, ROW_RTOL = 1e-14, 1e-12  # per-history tally rows and exact tally components
FN_ATOL, FN_RTOL = 1e-14, 1e-12  # PAR-FN continuous twins
CONS2_BOUND = 1e-9  # MeV per history, absolute (B1 clarification 1, point 4)
CONS5_Z_MAX = 3.5
FOOTER = "Not a clinical claim."
CONS2_DESTINATIONS = (
    "step_deposit", "cutoff", "escaped", "truncated", "unaccounted", "nuclear_local",
    "nuclear_escaped_neutron", "nuclear_escaped_gamma", "nuclear_binding", "nuclear_imbalance",
    "fragment_above_domain_energy",
)  # fmt: skip


def load_script(name: str) -> Any:
    """Import a sibling script module by path (the scripts directory is not a package)."""
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


OBS = load_script("v3009_observables")


# -- per-history capture --------------------------------------------------------------------------
def bitwise(a: np.ndarray, b: np.ndarray) -> bool:
    x = np.ascontiguousarray(a, dtype=np.float64).view(np.uint64)
    y = np.ascontiguousarray(b, dtype=np.float64).view(np.uint64)
    return x.shape == y.shape and bool(np.array_equal(x, y))


def capture(eff: Any, n: int, *, backend: str) -> dict[str, Any]:
    """Run ``[0, n)`` of ``eff`` on ``backend`` ("python" | "warp") with the attribute spies of the
    CI test (``rows_to_partial`` and ``ion_event_outcome``), restored in ``finally``.  Returns the
    ``_summary`` dictionary (part, tally rows, counter rows, sorted events, ...)."""
    import time

    cap: dict[str, Any] = {}
    events: list[dict[str, Any]] = []
    real_rows = ref.rows_to_partial
    real_out = ion_event_host.ion_event_outcome
    real_ref_out = ref.ion_event_outcome

    def rows_spy(h0: int, h1: int, tr: Any, cr: Any, *a: Any, **k: Any) -> Any:
        cap["t"], cap["c"] = np.array(tr, copy=True), np.array(cr, copy=True)
        return real_rows(h0, h1, tr, cr, *a, **k)

    def make_out_spy(real: Callable[..., Any]) -> Callable[..., Any]:
        def f(ctx: Any, req: Any, rows: Any, block: Any) -> Any:
            out = real(ctx, req, rows, block)
            events.append(WN.event_record(req, out))
            return out

        return f

    modules: list[tuple[Any, str, Any]] = []
    saved: list[tuple[Any, str, Any]] = []
    try:
        if backend == "python":
            modules += [(ref, "rows_to_partial", rows_spy),
                        (ref, "ion_event_outcome", make_out_spy(real_ref_out))]  # fmt: skip
        else:
            modules += [(WN, "rows_to_partial", rows_spy),
                        (ion_event_host, "ion_event_outcome", make_out_spy(real_out))]  # fmt: skip
        for m, a, f in modules:
            saved.append((m, a, getattr(m, a)))
            setattr(m, a, f)
        t0 = time.perf_counter()
        if backend == "python":
            runner = ref._Reference(eff)
            part = runner.run_range(0, n)
            assert tuple(runner.counter_names) == WN.COUNTER_COLUMNS
        else:
            part = WN.run_qualification(eff, 0, n)
        seconds = time.perf_counter() - t0
    finally:
        for m, a, f in saved:
            setattr(m, a, f)
    return summarize(part, cap["t"], cap["c"], events, eff, seconds)


def summarize(part: Any, tally_rows: np.ndarray, counter_rows: np.ndarray,
              events: list[dict[str, Any]], eff: Any, seconds: float) -> dict[str, Any]:  # fmt: skip
    n_g = len(eff.requested.scoring)
    csum = counter_rows.astype(np.int64).sum(axis=0).tolist()
    return {
        "part": part,
        "tally_rows": tally_rows,
        "counter_rows": counter_rows,
        "counters": dict(zip(WN.COUNTER_COLUMNS, csum, strict=True)),
        "events": sorted(events, key=lambda e: e["key"]),
        "col_nt": len(TALLY_NAMES) + 2 * n_g + channel_columns(eff),
        "seconds": seconds,
    }


def first_event_mismatch(er: list[dict[str, Any]], ew: list[dict[str, Any]]) -> str:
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


def _v(ok: bool, bit: bool, n_bad: int, first: str) -> dict[str, Any]:
    return {"pass": bool(ok), "bitwise": bool(bit), "n_mismatch": int(n_bad), "first": first}


def _exact(a: np.ndarray, b: np.ndarray) -> dict[str, Any]:
    a, b = np.asarray(a), np.asarray(b)
    if a.shape != b.shape:
        return _v(False, False, -1, f"shape {a.shape} vs {b.shape}")
    bad = np.argwhere(a != b)
    first = "" if bad.size == 0 else f"first at {bad[0].tolist()}: {a[tuple(bad[0])]} vs {b[tuple(bad[0])]}"
    return _v(bad.size == 0, bad.size == 0, len(bad), first)


def _close(a: np.ndarray, b: np.ndarray, tol: float) -> dict[str, Any]:
    a, b = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    if a.shape != b.shape:
        return _v(False, False, -1, f"shape {a.shape} vs {b.shape}")
    ok = np.isclose(a, b, rtol=tol, atol=tol, equal_nan=True)
    bad = np.argwhere(~ok)
    first = "" if bad.size == 0 else f"first at {bad[0].tolist()}: {a[tuple(bad[0])]} vs {b[tuple(bad[0])]}"
    return _v(bad.size == 0, bitwise(a, b), len(bad), first)


def compare_par_hist(r: dict[str, Any], w: dict[str, Any], *, traces: bool = True) -> dict[str, Any]:
    """Strict PAR-HIST comparison of the reference capture ``r`` and the warp capture ``w``.
    ``traces=False`` skips the diagnostics fields (the diagnostics-OFF warp kernel).  Returns
    ``{field: {"pass", "bitwise", "n_mismatch", "first"}, ..., "tally_rows_bitwise", "max_rel_dev",
    "pass"}``; never raises on a mismatch."""
    pr, pw = r["part"], w["part"]
    out: dict[str, Any] = {}
    out["counter_rows"] = _exact(w["counter_rows"], r["counter_rows"])
    out["counter_sums"] = _exact(np.asarray(pw.counter_sums), np.asarray(pr.counter_sums))
    ed = [_exact(pw.edep[g], a) for g, a in enumerate(pr.edep)]
    out["edep"] = _merge(ed) if len(pw.edep) == len(pr.edep) else _v(False, False, -1, "grid count")
    sp = [_exact(pw.meta["species_edep"][g], a) for g, a in enumerate(pr.meta["species_edep"])]
    out["edep_sp"] = _merge(sp)
    if pr.channel_acc is not None or pw.channel_acc is not None:
        out["channel_acc"] = _exact(pw.channel_acc, pr.channel_acc)
    if traces:
        dr, dw = pr.diagnostics, pw.diagnostics
        if dr is None or dw is None:
            out["diagnostics"] = _v(False, False, -1, "diagnostics missing")
        else:
            out["end_code"] = _exact(dw.end_code, dr.end_code)
            out["trace_discrete"] = _exact(dw.trace_int, dr.trace_int)
            out["trace_continuous"] = _close(dw.trace_float, dr.trace_float, RTOL)
            for f in ("end_position_mm", "end_direction", "end_energy_mev"):
                out[f] = _close(getattr(dw, f), getattr(dr, f), RTOL)
    msg = first_event_mismatch(r["events"], w["events"])
    out["events"] = _v(not msg, not msg, 0 if not msg else 1, msg)
    tw, tr = np.asarray(w["tally_rows"]), np.asarray(r["tally_rows"])
    if tw.shape != tr.shape:
        out["tally_rows"] = _v(False, False, -1, f"shape {tw.shape} vs {tr.shape}")
    else:
        bad = np.argwhere(np.abs(tw - tr) > ROW_ATOL + ROW_RTOL * np.abs(tr))
        first = "" if bad.size == 0 else f"(history, column) {bad[:5].tolist()}"
        out["tally_rows"] = _v(bad.size == 0, bitwise(tw, tr), len(bad), first)
    comp_bad = []
    if len(pw.tally_components) != len(pr.tally_components):
        comp_bad.append(-1)
    else:
        for c, (cw, cr) in enumerate(zip(pw.tally_components, pr.tally_components, strict=True)):
            a, b = math.fsum(cw), math.fsum(cr)
            if abs(a - b) > ROW_ATOL + ROW_RTOL * abs(b):
                comp_bad.append(c)
    out["tally_components"] = _v(not comp_bad, not comp_bad, len(comp_bad), f"components {comp_bad[:5]}" if comp_bad else "")
    nz = tr != 0.0
    rel = float(np.max(np.abs(tw - tr)[nz] / np.abs(tr)[nz])) if tw.shape == tr.shape and nz.any() else 0.0
    out["tally_rows_bitwise"] = bool(out["tally_rows"]["bitwise"])
    out["max_rel_dev"] = rel
    out["pass"] = all(v["pass"] for v in out.values() if isinstance(v, dict))
    return out


def _merge(vs: list[dict[str, Any]]) -> dict[str, Any]:
    firsts = [v["first"] for v in vs if v["first"]]
    return _v(all(v["pass"] for v in vs), all(v["bitwise"] for v in vs),
              sum(max(v["n_mismatch"], 0) for v in vs), firsts[0] if firsts else "")  # fmt: skip


def failed_fields(verdict: dict[str, Any]) -> list[str]:
    return [k for k, v in verdict.items() if isinstance(v, dict) and not v["pass"]]


# -- CONS-2 / CONS-5 ---------------------------------------------------------------------------
def cons2_per_history(rows: np.ndarray, col_nt: int) -> dict[str, Any]:
    """``initial - sum(destinations)`` per history (MeV, absolute) with the column set of
    ``test_v3_009_ion_transport._identity_residual``; the bound is ``CONS2_BOUND``."""
    ft = {name: i for i, name in enumerate(TALLY_NAMES)}
    nt = WN._NT
    rows = np.asarray(rows, dtype=np.float64)
    dest = np.zeros(rows.shape[0])
    for k in CONS2_DESTINATIONS:
        dest += rows[:, ft[k]] if k in ft else rows[:, col_nt + nt[k]]
    res = rows[:, ft["initial"]] - dest
    bad = np.nonzero(~(np.abs(res) <= CONS2_BOUND))[0]
    worst = np.argsort(-np.abs(res))[:5]
    return {
        "bound_abs_mev": CONS2_BOUND,
        "n_histories": int(rows.shape[0]),
        "n_violations": int(bad.size),
        "worst": [{"history": int(i), "residual": float(res[i])} for i in worst],
    }


def cons5_z(counts_a: dict[str, int], n_a: int, counts_b: dict[str, int], n_b: int) -> dict[str, Any]:
    """``z = (c_a/n_a - c_b/n_b) / sqrt(c_a/n_a^2 + c_b/n_b^2)`` of every counter non-zero in
    either sample; pass iff all ``|z| < 3.5``."""
    zs: dict[str, float] = {}
    for k in sorted(set(counts_a) | set(counts_b)):
        ca, cb = int(counts_a.get(k, 0)), int(counts_b.get(k, 0))
        if ca == 0 and cb == 0:
            continue
        zs[k] = (ca / n_a - cb / n_b) / math.sqrt(ca / n_a**2 + cb / n_b**2)
    worst = max((abs(z) for z in zs.values()), default=0.0)
    return {"z": zs, "max_abs_z": worst, "bound": CONS5_Z_MAX, "pass": bool(worst < CONS5_Z_MAX)}


# -- PAR-STAT per-batch observables ------------------------------------------------------------
IDD_GRID, FLU_GRID, LAT_GRID = "idd", "flu", "lat"
FLU_PITCH_MM = 2.0  # the 'flu' grid spacing of the campaign geometry


N_SUPER = 10  # PAR-STAT super-batches (B1 clarification 3)


def par_stat_observables(result: Any, z_p: int, n: int, n_batches: int) -> dict[str, Any]:
    """Per-SUPER-batch observables of one PAR-STAT sample (B1 clarification 3: the run has ``n_batches``
    internal batches, a multiple of 10; super-batch k = the union of the internal batches b with
    b mod 10 = k, i.e. N / 10 histories each; numerator sums are added over the group and normalised per
    primary of the group; the per-batch IDD rows are already per primary, so they are AVERAGED over the
    group).  Lists, JSON-ready (B = 10 below): ``idd`` (B, nz), per-Z
    fluence at every plane ``fz_all`` (B, Z_P, 200), lateral second moments of Z = 1, 2 at every plane
    ``lat_m2`` (B, 2, 200), ``total_deposit_mev`` (B,), ``r80_mm`` and ``r20_minus_r80_mm`` (B,),
    ``r80_fix_own`` (R80 of the sample's own mean IDD).  Per-batch fluence = per-batch numerator
    sums / ((N / B) voxel volume) [1/mm^2 per primary]; the batch mean must equal ``QuantityResult.mean`` to 1e-12 relative."""
    from ionmc.results import _quantity_batches

    if n_batches % N_SUPER or n % N_SUPER:
        raise SystemExit(f"fail closed: n = {n}, n_batches = {n_batches} are not multiples of {N_SUPER}")
    qb = _quantity_batches(result)
    hpb = n / N_SUPER  # histories of one super-batch

    def group(a: Any, mean: bool = False) -> np.ndarray:
        """Sum (raw accumulator sums) or mean (rows already normalised per primary) of the internal batches
        b with b mod 10 = k (axis 0 is the internal batch index)."""
        a = np.asarray(a, dtype=np.float64)
        g = a.reshape(n_batches // N_SUPER, N_SUPER, *a.shape[1:])
        return np.asarray(g.mean(axis=0) if mean else g.sum(axis=0))

    grid = {g.name: g for g in result.grids}
    sg = {g.name: g for g in result.effective_config.requested.scoring}
    bidd = np.asarray(grid[IDD_GRID].batch_energy_mev, dtype=np.float64)  # (internal B, 1, 1, nz)
    idd = group(bidd.reshape(bidd.shape[0], -1), mean=True)  # batch_energy_mev = E_b / (N / B) per primary
    e_ref = np.asarray(grid[IDD_GRID].energy_mev, dtype=np.float64).reshape(-1)
    err_idd = float(np.max(np.abs(idd.mean(axis=0) - e_ref) / np.maximum(np.abs(e_ref), 1e-300)
                           * (np.abs(e_ref) > 0)))  # fmt: skip
    if err_idd > 1e-12:
        raise SystemExit(f"fail closed: super-batch IDD mean differs from GridResult.energy_mev ({err_idd:.3e})")
    z_mm = OBS.centres(idd.shape[1], 1.0)

    def fluence(gname: str, qname: str) -> np.ndarray:
        num, den = qb[(gname, qname)]
        assert den is None, f"{qname}: unexpected denominator"
        vol = float(np.prod(sg[gname].spacing_mm))  # voxel volume [mm^3]; fluence [1/mm^2] per primary
        per_batch = group(num) / (hpb * vol)
        mean = np.asarray(grid[gname].quantities[qname].mean, dtype=np.float64)
        err = float(np.max(np.abs(per_batch.mean(axis=0) - mean) / np.maximum(np.abs(mean), 1e-300)
                           * (np.abs(mean) > 0)))  # fmt: skip
        if err > 1e-12:
            raise SystemExit(f"fail closed: per-batch {qname} mean differs from QuantityResult.mean ({err:.3e})")
        return per_batch

    fz = np.stack([fluence(FLU_GRID, f"fz{z}").reshape(N_SUPER, -1) for z in range(1, z_p + 1)], axis=1)
    lz = {z: fluence(LAT_GRID, f"lz{z}") for z in (1, 2)}
    lg = next(g for g in result.effective_config.requested.scoring if g.name == LAT_GRID)
    x = lg.origin_mm[0] + (np.arange(lg.shape[0]) + 0.5) * lg.spacing_mm[0]
    y = lg.origin_mm[1] + (np.arange(lg.shape[1]) + 0.5) * lg.spacing_mm[1]
    lat = np.stack([
        [OBS.lateral_second_moment(lz[z][b], x, y) for z in (1, 2)] for b in range(N_SUPER)
    ])  # fmt: skip
    r80s, r20m80 = [], []
    for b in range(N_SUPER):
        r80, _r20, d = OBS.r80_r20(z_mm, idd[b])
        r80s.append(r80)
        r20m80.append(d)
    own = OBS.r80_r20(z_mm, idd.mean(axis=0))[0]
    return {
        "idd": idd.tolist(), "fz_all": fz.tolist(), "lat_m2": lat.tolist(),
        "total_deposit_mev": idd.sum(axis=1).tolist(), "r80_mm": r80s,
        "r20_minus_r80_mm": r20m80, "r80_fix_own": float(own),
    }  # fmt: skip


def t12_from_record(rec: dict[str, Any], r80_fix: float, hpb: int) -> Any:
    """``parity.T12Observables`` of a persisted PAR-STAT record with every plane index fixed by
    ``r80_fix`` (the PYTHON sample's mean-IDD R80; B1 clarification 1, point 5)."""
    from ionmc.transport import parity

    obs = rec["observables"]
    idd = np.asarray(obs["idd"], dtype=np.float64)
    fz = np.asarray(obs["fz_all"], dtype=np.float64)  # (B, Z_P, planes)
    lat = np.asarray(obs["lat_m2"], dtype=np.float64)  # (B, 2, planes)
    z_mm = OBS.centres(idd.shape[1], 1.0)
    planes = fz.shape[2]
    pi = {f: OBS.plane_index(r80_fix, f, FLU_PITCH_MM, planes) for f in (0.25, 0.5, 0.75, 0.95)}
    arrays: dict[str, np.ndarray] = {"idd": idd}
    for f, i in pi.items():
        arrays[f"fz_r{int(round(100 * f))}"] = fz[:, :, i]
    arrays["dist_tail"] = np.asarray([OBS.tail_fractions(z_mm, idd[b], r80_fix) for b in range(idd.shape[0])])
    z_p = fz.shape[1]
    scalars: dict[str, np.ndarray] = {
        "r80_mm": np.asarray(obs["r80_mm"], dtype=np.float64),
        "r20_minus_r80_mm": np.asarray(obs["r20_minus_r80_mm"], dtype=np.float64),
        "survival_0p9": np.asarray([
            OBS.survival(fz[b, z_p - 1])[OBS.plane_index(r80_fix, 0.9, FLU_PITCH_MM, planes)]
            for b in range(fz.shape[0])
        ]),
        "total_deposit_mev": np.asarray(obs["total_deposit_mev"], dtype=np.float64),
    }  # fmt: skip
    for zi, z in enumerate((1, 2)):
        for f, tag in ((0.5, "0p5"), (0.95, "0p95")):
            scalars[f"lat_m2_z{z}_{tag}"] = lat[:, zi, pi[f]]
    return parity.T12Observables(arrays, scalars, int(idd.shape[0]), hpb, "float64")


def par_stat_pair(py: dict[str, Any], other: dict[str, Any]) -> dict[str, Any]:
    """T12 verdict of (python record, other record) with planes fixed by the python R80.  Any
    ``ValueError`` of the comparison (non-finite values) fails the pair; inconclusive fails."""
    from ionmc.transport import parity

    own = py["observables"].get("r80_fix_own")
    r80 = float(own) if own is not None else float("nan")  # null (non-finite when written) fails closed below
    if not math.isfinite(r80):
        return {"pass": False, "error": "the python R80 of the mean IDD is not finite", "r80_fix_mm": r80}
    a = t12_from_record(py, r80, int(py.get("super_batch_size", py["n"] // N_SUPER)))
    b = t12_from_record(other, r80, int(other.get("super_batch_size", other["n"] // N_SUPER)))
    try:
        v = parity.t12_compare(a, b)
    except ValueError as exc:
        return {"pass": False, "error": str(exc), "r80_fix_mm": r80}
    fam = {k: x["verdict"] for k, x in v["arrays"].items()}
    ok = all(s == "pass" for s in fam.values()) and all(x["pass"] for x in v["scalars"].values())
    return {"pass": bool(ok), "r80_fix_mm": r80, "families": fam,
            "scalars": {k: x["pass"] for k, x in v["scalars"].items()}, "t12": v}  # fmt: skip


def counters_of(raw: Any, n: int) -> dict[str, Any]:
    return counters_summary(raw, n)


# -- PAR-FN: recorded inputs and twin evaluation --------------------------------------------------
from ionmc.transport.ion_nuclear_funcs import (  # noqa: E402
    IonNucData,
    ion_k0,
    ion_majorant,
    ion_sigma,
    stopping_range,
    z1_m_step,
    z1_rate,
)


@wp.kernel(module="unique")
def _k_sigma(
    d: IonNucData,
    k: wp.array(dtype=wp.int32),  # type: ignore[valid-type]
    m: wp.array(dtype=wp.int32),  # type: ignore[valid-type]
    e: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
    out: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
) -> None:
    i = wp.tid()
    out[i] = ion_sigma(d, int(k[i]), int(m[i]), e[i])


@wp.kernel(module="unique")
def _k_k0(
    d: IonNucData,
    k: wp.array(dtype=wp.int32),  # type: ignore[valid-type]
    e: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
    out: wp.array(dtype=wp.int32),  # type: ignore[valid-type]
) -> None:
    i = wp.tid()
    out[i] = wp.int32(ion_k0(d, int(k[i]), e[i]))


_THINNING = make_nuclear(wp.float64).thinning_accept


@wp.kernel(module="unique")
def _k_thinning(
    u: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
    s1: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
    sh: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
    acc: wp.array(dtype=wp.int32),  # type: ignore[valid-type]
    viol: wp.array(dtype=wp.int32),  # type: ignore[valid-type]
) -> None:
    i = wp.tid()
    a, v = _THINNING(u[i], s1[i], sh[i])
    acc[i] = a
    viol[i] = v


@wp.kernel(module="unique")
def _k_majorant(
    d: IonNucData,
    k: wp.array(dtype=wp.int32),  # type: ignore[valid-type]
    m: wp.array(dtype=wp.int32),  # type: ignore[valid-type]
    k0: wp.array(dtype=wp.int32),  # type: ignore[valid-type]
    s_rg: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
    s_el: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
    out: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
) -> None:
    i = wp.tid()
    out[i] = ion_majorant(d, int(k[i]), int(m[i]), int(k0[i]), s_rg[i], s_el[i])


@wp.kernel(module="unique")
def _k_m_step(
    d: IonNucData,
    k: wp.array(dtype=wp.int32),  # type: ignore[valid-type]
    m: wp.array(dtype=wp.int32),  # type: ignore[valid-type]
    tau: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
    rho: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
    s_act: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
    e_mid: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
    out: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
    rate: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
) -> None:
    i = wp.tid()
    out[i] = z1_m_step(d, tau[i], int(k[i]), int(m[i]), rho[i], s_act[i], e_mid[i])
    rate[i] = z1_rate(d, int(k[i]), int(m[i]), e_mid[i])


@wp.kernel(module="unique")
def _k_stopping(
    d: IonNucData,
    k: wp.array(dtype=wp.int32),  # type: ignore[valid-type]
    m: wp.array(dtype=wp.int32),  # type: ignore[valid-type]
    e: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
    s: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
    rng: wp.array(dtype=wp.float64),  # type: ignore[valid-type]
) -> None:
    i = wp.tid()
    sr = stopping_range(d, int(k[i]), int(m[i]), e[i])
    s[i] = sr[0]
    rng[i] = sr[1]


def _i32(x: Any) -> Any:
    return wp.array(np.asarray(x, dtype=np.int32), dtype=wp.int32, device="cpu")


def _f64(x: Any) -> Any:
    return wp.array(np.asarray(x, dtype=np.float64), dtype=wp.float64, device="cpu")


def _out(n: int, dtype: Any = wp.float64) -> Any:
    return wp.zeros(n, dtype=dtype, device="cpu")


def _ordered(x: np.ndarray) -> np.ndarray:
    i = np.ascontiguousarray(x, dtype=np.float64).view(np.int64)
    return np.where(i < 0, np.int64(-(2**63)) - i, i)


def max_ulp(a: np.ndarray, b: np.ndarray) -> int:
    ka, kb = _ordered(a), _ordered(b)
    bad = np.nonzero(ka != kb)[0]
    return max((abs(int(ka[i]) - int(kb[i])) for i in bad), default=0)


def compare_continuous(got: np.ndarray, want: np.ndarray, *, arithmetic_only: bool = False) -> dict[str, Any]:
    """``|w - p| <= 1e-14 + 1e-12 |p|`` (bitwise for arithmetic-only functions); max ulp recorded."""
    got, want = np.asarray(got, dtype=np.float64), np.asarray(want, dtype=np.float64)
    if got.shape != want.shape:
        return {"calls": int(want.size), "pass": False, "max_ulp": -1, "max_rel": float("nan"), "n_bad": -1}
    err = np.abs(got - want)
    ok = np.array_equal(got.view(np.uint64), want.view(np.uint64)) if arithmetic_only else bool(np.all(err <= FN_ATOL + FN_RTOL * np.abs(want)))
    rel = np.where(want != 0.0, err / np.where(want != 0.0, np.abs(want), 1.0), err)
    return {"calls": int(want.size), "pass": bool(ok), "max_ulp": max_ulp(got, want),
            "max_rel": float(rel.max()) if want.size else 0.0,
            "n_bad": int((err > FN_ATOL + FN_RTOL * np.abs(want)).sum())}  # fmt: skip


class Recorded:
    """Arguments and results of the spied Python lookups of one run."""

    def __init__(self) -> None:
        self.sigma: list[tuple[int, int, float, float]] = []  # sid, m, e, result
        self.k0: list[tuple[int, int, float, int]] = []
        self.m_step: list[tuple[int, int, float, float, float, float, float]] = []
        self.stop: list[tuple[int, int, float, float, float]] = []


def material_name(eff: Any, m: int) -> str:
    mats = list(getattr(getattr(eff, "geometry", None), "materials", ()) or ())
    return str(getattr(mats[m], "name", f"m{m}")) if m < len(mats) else f"m{m}"


def record_calls(eff: Any, n: int) -> tuple[Recorded, dict[str, Any]]:
    """Run ``[0, n)`` on the Python reference with class-attribute spies on ``_sigma_ion``,
    ``_ion_k0``, ``_m_step`` and ``_stopping_range`` (restored in ``finally``); also returns the
    ``ion_event_outcome`` events of the run (element-selection coverage)."""
    it = eff.ion_nuclear
    rec = Recorded()
    ident = {id(r): (sid, m) for sid, rows in it.rows.items() for m, r in enumerate(rows)}
    cls = ref._Reference
    o_sigma, o_k0, o_step, o_stop = cls._sigma_ion, cls._ion_k0, cls._m_step, cls._stopping_range

    def sigma(self: Any, rows: Any, e: float) -> float:
        res = o_sigma(self, rows, e)
        sid, m = ident[id(rows)]
        rec.sigma.append((sid, m, e, res))
        return res

    def k0(self: Any, rows: Any, e: float) -> int:
        res = o_k0(self, rows, e)
        sid, m = ident[id(rows)]
        rec.k0.append((sid, m, e, res))
        return res

    def m_step(self: Any, m: int, rho: float, s_act: float, e_mid: float) -> None:
        before = self._m_tau
        o_step(self, m, rho, s_act, e_mid)
        rec.m_step.append((self.species_id, m, rho, s_act, e_mid, before, self._m_tau))

    def stop(self: Any, m: int, e: float) -> tuple[float, float]:
        s, r = o_stop(self, m, e)
        rec.stop.append((self.species_id, m, e, s, r))
        return s, r

    events: list[dict[str, Any]] = []
    real_out = ref.ion_event_outcome
    estats: dict[str, Any] = {"evaluated": {}, "selected": {}}
    thin: dict[str, dict[str, int]] = {}
    other = {"other_species_calls": 0, "other_species_accepted": 0, "majorant_check_calls": 0,
             "majorant_check_violations": 0}  # fmt: skip
    thin_calls: list[tuple[str, float, float, float, int, int]] = []  # key, u, sigma_e1, sigma_hat, acc, viol
    cur: list[str | None] = [None]  # the (species, material) of the candidate being decided

    def bump(kind: str, key: str, by: int = 1) -> None:
        estats[kind][key] = estats[kind].get(key, 0) + by

    def out_spy(ctx: Any, req: Any, rows: Any, block: Any) -> Any:
        out = real_out(ctx, req, rows, block)
        events.append(WN.event_record(req, out))
        sid, m = ident[id(rows)]
        sp = it.species[sid]
        for el in rows.element_order:  # every element of the material is evaluated at every event
            bump("evaluated", f"{sp.z}-{sp.a}:{el}")
        bump("selected", f"{sp.z}-{sp.a}:{out.element}")
        return out

    o_cand = cls._candidate

    def cand(self: Any, h: Any, batch: Any, gid: Any, nc: Any, rows: Any, *a: Any, **k: Any) -> Any:
        if id(rows) in ident:
            sid, m = ident[id(rows)]
            cur[0] = f"{it.species[sid].z}-{it.species[sid].a}/{material_name(eff, m)}"
        else:
            cur[0] = "other"
        try:
            return o_cand(self, h, batch, gid, nc, rows, *a, **k)
        finally:
            cur[0] = None

    class _NUSpy:
        """Delegates to the real nuclear helpers; counts the ACTUAL ``thinning_accept`` decisions."""

        def __init__(self, inner: Any) -> None:
            self._inner = inner

        def __getattr__(self, name: str) -> Any:
            return getattr(self._inner, name)

        def thinning_accept(self, *a: Any, **k: Any) -> Any:
            accepted, violation = self._inner.thinning_accept(*a, **k)
            key = cur[0]
            thin_calls.append((key or "majorant_check", float(a[0]), float(a[1]), float(a[2]),
                               int(accepted), int(violation)))  # fmt: skip
            if key is None:  # the per-step majorant check (fixed u = 0.5), not a thinning decision
                other["majorant_check_calls"] += 1
                other["majorant_check_violations"] += int(bool(violation))
            elif key == "other":
                other["other_species_calls"] += 1
                other["other_species_accepted"] += int(bool(accepted) and not violation)
            else:
                d = thin.setdefault(key, {"calls": 0, "accepted": 0, "rejected": 0, "violations": 0})
                d["calls"] += 1
                if violation:
                    d["violations"] += 1
                elif accepted:
                    d["accepted"] += 1
                else:
                    d["rejected"] += 1
            return accepted, violation

    try:
        cls._sigma_ion, cls._ion_k0, cls._m_step, cls._stopping_range = sigma, k0, m_step, stop  # type: ignore[method-assign]
        cls._candidate = cand  # type: ignore[method-assign]
        ref.ion_event_outcome = out_spy
        runner = cls(eff)
        runner.NU = _NUSpy(runner.NU)  # type: ignore[assignment]
        part = runner.run_range(0, n)
        viol = int(part.counter_sums[runner.counter_names.index("majorant_violation")])
        suppressed = int(part.counter_sums[runner.counter_names.index("generation_cap_overflow")])
    finally:
        cls._sigma_ion, cls._ion_k0, cls._m_step, cls._stopping_range = o_sigma, o_k0, o_step, o_stop  # type: ignore[method-assign]
        cls._candidate = o_cand  # type: ignore[method-assign]
        ref.ion_event_outcome = real_out
    accepted = sum(d["accepted"] for d in thin.values())
    thinning = {"per_species_material": thin, "accepted_suppressed_by_cap": suppressed,
                "events": len(events), "accepted": accepted, **other,
                "reconciled": bool(accepted == len(events) + suppressed)}  # fmt: skip
    return rec, {"events": events, "majorant_violation": viol, "element_stats": estats,
                 "thinning": thinning, "thinning_calls": thin_calls}  # fmt: skip


def edge_energies(g: np.ndarray, a: int) -> np.ndarray:
    nodes = g * a
    return np.concatenate([
        nodes, np.array([g[0] * a, g[-1] * a]), np.nextafter(nodes, np.inf), np.nextafter(nodes, 0.0),
        0.5 * (nodes[:-1] + nodes[1:]),
        np.array([g[0] * a * 0.99, g[0] * a * 0.5, g[-1] * a * 1.001, g[-1] * a * 3.0]),
        np.geomspace(g[0] * a * 0.9, g[-1] * a * 1.1, 200),
    ])  # fmt: skip


def _element_u(rows: Any, e: float, a: int) -> list[float]:
    """Deterministic ``u_target`` inputs of the element-selection sweep: the midpoint of every element's
    cumulative-fraction interval at ``e`` (so each element with a non-empty interval is selected through
    the host function itself), plus the grid ``ELEMENT_SWEEP_U``."""
    lg = np.log(rows.grid_e_per_u)
    le = math.log(max(e / a, float(rows.grid_e_per_u[0])))
    tot = float(np.interp(le, lg, rows.sigma_mass_cm2_g))
    us = list(ELEMENT_SWEEP_U)
    if tot > 0.0:
        lo = 0.0
        for k in range(len(rows.element_order)):
            hi = float(np.interp(le, lg, rows.cum_fraction[k] * rows.sigma_mass_cm2_g)) / tot
            if hi > lo:
                us.append(0.5 * (lo + hi))
            lo = hi
    return us


def node_class(e_per_u: float, g: np.ndarray) -> str:
    if e_per_u < g[0]:
        return "below_floor"
    if e_per_u == g[0]:
        return "floor_node"
    if e_per_u > g[-1]:
        return "above_last"
    if e_per_u == g[-1]:
        return "last_node"
    return "exact_node" if bool(np.any(g == e_per_u)) else "interior"


NODE_CLASSES = ("below_floor", "floor_node", "interior", "exact_node", "last_node", "above_last")
Z1_CLASSES = ("z1_low_clamp", "z1_high_clamp", "z1_interior")
# Classes transport cannot reach by construction (outside the validated energy windows, or exact float
# equality with a grid node): the sweep may supply them.  Every other class must be reached by transport.
SWEEP_OK_NODE = frozenset({"below_floor", "above_last", "floor_node", "exact_node", "last_node"})
SWEEP_OK_Z1 = frozenset({"z1_low_clamp", "z1_high_clamp"})
PAR_FN_LADDER = (20, 50, 100, 200, 500)
ELEMENT_SWEEP_U = (0.1, 0.5, 0.9)
# (u, sigma_e1, sigma_hat_e0): accept / reject / boundary / non-positive majorant / violation (S(E1) > S^(E0))
THINNING_SWEEP = ((0.5, 1.0, 2.0), (0.9, 1.0, 2.0), (0.5, 2.0, 1.0), (0.1, 5.0, 1.0), (0.5, 1.0, 1.0),
                  (0.5, 0.0, 0.0), (0.5, 1.0, 0.0), (0.5, 1.0, -1.0), (0.5, 0.0, 1.0))  # fmt: skip
ELEMENT_TWIN = "host-only (identity-asserted)"  # no device twin of the element cumulative rates


def par_fn_case(eff: Any, n_rec: int, sweep: bool = True) -> dict[str, Any]:
    """Recorded-input twin evaluation of one configuration: sigma / k0 / m_step / stopping on the
    recorded calls, the edge-energy sigma / k0 / majorant and Z = 1 clamp batches, the device-table
    readback, and the coverage facts.  Returns the per-function record (no asserts).

    The deterministic SWEEP (edge / interval-midpoint / clamp energies over every (species, material) row
    and (species, element) rate input of the table, fed to both twins with the same tolerances where a
    twin exists) supplements the transport-recorded calls (B1 clarification 2).  A (species (Z, A),
    material) pair or (species, element) input is covered when it is in the UNION transport + sweep
    (the pair lists record which; sweep-only entries are a reported limitation); node-class and Z = 1
    class coverage use the same union except that the classes transport can reach (``interior``,
    ``z1_interior``) must come from transport.  ``sweep=False`` drops the sweep batches."""
    it = eff.ion_nuclear
    host = D.build_host_pack(it, eff)
    dev = D.upload(host, "cpu")
    rec, extra = record_calls(eff, n_rec)
    slot = host.slot_of
    fn: dict[str, Any] = {}
    # recorded stopping / range
    rs = rec.stop
    s_o, r_o = _out(len(rs)), _out(len(rs))
    wp.launch(_k_stopping, len(rs), [dev.data, _i32([slot(x[0]) for x in rs]), _i32([x[1] for x in rs]),
                                    _f64([x[2] for x in rs]), s_o, r_o], device="cpu")  # fmt: skip
    fn["stopping"] = compare_continuous(s_o.numpy(), np.array([x[3] for x in rs]))
    fn["range"] = compare_continuous(r_o.numpy(), np.array([x[4] for x in rs]))
    # recorded sigma / k0
    rg = rec.sigma
    o = _out(len(rg))
    wp.launch(_k_sigma, len(rg), [dev.data, _i32([slot(x[0]) for x in rg]), _i32([x[1] for x in rg]),
                                 _f64([x[2] for x in rg]), o], device="cpu")  # fmt: skip
    fn["sigma"] = compare_continuous(o.numpy(), np.array([x[3] for x in rg]))
    r0 = rec.k0
    o0 = _out(len(r0), wp.int32)
    wp.launch(_k_k0, len(r0), [dev.data, _i32([slot(x[0]) for x in r0]), _f64([x[2] for x in r0]), o0], device="cpu")  # fmt: skip
    fn["k0"] = {"calls": len(r0), "discrete_mismatch": int((o0.numpy() != np.array([x[3] for x in r0], dtype=np.int32)).sum())}
    fn["k0"]["pass"] = fn["k0"]["discrete_mismatch"] == 0
    # recorded m_step
    rm = rec.m_step
    out, rate = _out(len(rm)), _out(len(rm))
    wp.launch(_k_m_step, len(rm), [dev.data, _i32([slot(x[0]) for x in rm]), _i32([x[1] for x in rm]),
                                  _f64([x[5] for x in rm]), _f64([x[2] for x in rm]), _f64([x[3] for x in rm]),
                                  _f64([x[4] for x in rm]), out, rate], device="cpu")  # fmt: skip
    fn["m_step"] = compare_continuous(out.numpy(), np.array([x[6] for x in rm]))
    # edge sigma / k0 / majorant on the real table
    g = np.asarray(it.table.arrays["grid_e_per_u"], dtype=np.float64)
    runner = ref._Reference(eff)
    ks, ms, es, want_s, want_k, classes = [], [], [], [], [], set()
    pairs_sweep: set[tuple[int, int]] = set()
    sw_eval: dict[str, int] = {}
    sw_sel: dict[str, int] = {}
    for sid in sorted(it.rows):
        sp = it.species[sid]
        runner.a_cur = sp.a
        for m, rows in enumerate(it.rows[sid]):
            for e in edge_energies(g, sp.a):
                ks.append(slot(sid)); ms.append(m); es.append(float(e)); pairs_sweep.add((sid, m))  # noqa: E702
                want_s.append(runner._sigma_ion(rows, float(e)))
                want_k.append(runner._ion_k0(rows, float(e)))
                classes.add(node_class(float(e) / sp.a, g))
                for u in _element_u(rows, float(e), sp.a):  # host element selection at these inputs
                    for el in rows.element_order:
                        sw_eval[f"{sp.z}-{sp.a}:{el}"] = sw_eval.get(f"{sp.z}-{sp.a}:{el}", 0) + 1
                    ix = ion_event_host.ion_element_index(runner._ev_ctx, rows, float(e), sp.a, u)
                    kk = f"{sp.z}-{sp.a}:{rows.element_order[ix]}"
                    sw_sel[kk] = sw_sel.get(kk, 0) + 1
    n = len(es)
    o_s, o_k = _out(n), _out(n, wp.int32)
    k_a, m_a, e_a = _i32(ks), _i32(ms), _f64(es)
    wp.launch(_k_sigma, n, [dev.data, k_a, m_a, e_a, o_s], device="cpu")
    wp.launch(_k_k0, n, [dev.data, k_a, e_a, o_k], device="cpu")
    fn["sigma_edges"] = compare_continuous(o_s.numpy(), np.array(want_s))
    fn["k0_edges"] = {"calls": n, "discrete_mismatch": int((o_k.numpy() != np.array(want_k, dtype=np.int32)).sum())}
    fn["k0_edges"]["pass"] = fn["k0_edges"]["discrete_mismatch"] == 0
    rng = np.random.default_rng(7)
    s_el = rng.uniform(0.1, 10.0, n)
    s_rg = np.where(rng.random(n) < 0.5, s_el * rng.uniform(0.5, 2.0, n), s_el)
    sid_of_slot = dev.arrays["sid_of_slot"].numpy()
    want_m = []
    for i in range(n):
        row = it.rows[int(sid_of_slot[ks[i]])][ms[i]]
        mrow = row.sigma_hat_end if float(s_rg[i]) < float(s_el[i]) else row.sigma_hat_window
        want_m.append(0.0 if want_k[i] < 0 else float(mrow[want_k[i]]))
    got_m = _out(n)
    wp.launch(_k_majorant, n, [dev.data, k_a, m_a, _i32(want_k), _f64(s_rg), _f64(s_el), got_m], device="cpu")
    fn["majorant"] = compare_continuous(got_m.numpy(), np.array(want_m), arithmetic_only=True)
    # Z = 1 clamps and rates
    z1_g = np.asarray(it.table.arrays["z1_grid"], dtype=np.float64)
    zk, zm, zt, zr, zs, ze, zw, z1_cls = [], [], [], [], [], [], [], set()
    for sid in (0, 1, 2):
        if sid not in it.species:
            continue
        a = it.species[sid].a
        nodes = z1_g * a
        e_list = np.concatenate([nodes, [nodes[0] * 0.5, nodes[0] * 1e-3, nodes[-1] * 1.5, nodes[-1] * 100.0],
                                 np.nextafter(nodes, np.inf), np.nextafter(nodes, 0.0),
                                 np.geomspace(nodes[0] * 0.2, nodes[-1] * 2.0, 100)])  # fmt: skip
        runner.species_id, runner.a_cur = sid, a
        for m in range(len(it.mat_elements)):
            for e in e_list:
                runner._m_tau = 0.25
                runner._m_step(m, 1.0 + 0.3 * m, 0.7, float(e))
                zk.append(slot(sid)); zm.append(m); zt.append(0.25); zr.append(1.0 + 0.3 * m)  # noqa: E702
                zs.append(0.7); ze.append(float(e)); zw.append(runner._m_tau)  # noqa: E702
                z1_cls.add("z1_low_clamp" if e / a < z1_g[0] else "z1_high_clamp" if e / a > z1_g[-1] else "z1_interior")
    nz = len(ze)
    o_z, o_rate = _out(nz), _out(nz)
    wp.launch(_k_m_step, nz, [dev.data, _i32(zk), _i32(zm), _f64(zt), _f64(zr), _f64(zs), _f64(ze), o_z, o_rate], device="cpu")
    fn["z1_clamps"] = compare_continuous(o_z.numpy(), np.array(zw))
    fn["z1_clamps"]["rate_finite_nonneg"] = bool(np.all(o_rate.numpy() >= 0.0) and np.all(np.isfinite(o_rate.numpy())))
    fn["z1_clamps"]["pass"] = bool(fn["z1_clamps"]["pass"] and fn["z1_clamps"]["rate_finite_nonneg"])
    # thinning decision: the Python outputs on the recorded inputs vs the Warp device function, call by call;
    # the violation branch (sigma_e1 > sigma_hat_e0) is covered by constructed sweep inputs on both twins
    tc = list(extra["thinning_calls"])
    n_tr = len(tc)
    if sweep:
        for u_, s1_, sh_ in THINNING_SWEEP:
            acc_, vio_ = runner.NU.thinning_accept(runner.R(u_), runner.R(s1_), runner.R(sh_))
            tc.append(("sweep", u_, s1_, sh_, int(acc_), int(vio_)))
    nt = len(tc)
    t_acc, t_vio = _out(nt, wp.int32), _out(nt, wp.int32)
    wp.launch(_k_thinning, nt, [_f64([x[1] for x in tc]), _f64([x[2] for x in tc]),
                                _f64([x[3] for x in tc]), t_acc, t_vio], device="cpu")  # fmt: skip
    bad_t = [i for i in range(nt) if (int(t_acc.numpy()[i]), int(t_vio.numpy()[i])) != (tc[i][4], tc[i][5])]
    fn["thinning"] = {"calls": nt, "calls_transport": n_tr, "calls_sweep": nt - n_tr,
                      "discrete_mismatch": len(bad_t), "pass": not bad_t,
                      "first_mismatches": [{"index": i, "key": tc[i][0], "inputs": list(tc[i][1:4]),
                                            "python": list(tc[i][4:]),
                                            "warp": [int(t_acc.numpy()[i]), int(t_vio.numpy()[i])]}
                                           for i in bad_t[:5]]}  # fmt: skip
    decisions = [x for x in tc[:n_tr] if x[0] != "majorant_check"]
    thin_branch = {
        "accept_transport": any(x[4] == 1 and x[5] == 0 for x in decisions),
        "reject_transport": any(x[4] == 0 and x[5] == 0 for x in decisions),
        "violation_sweep": bool(any(x[5] == 1 for x in tc[n_tr:])),
        "violation_transport": bool(any(x[5] == 1 for x in tc[:n_tr])),
    }
    # device tables equal host arrays element by element (bitwise)
    table_bad: list[str] = []
    for name, harr in host.arrays.items():
        if name not in dev.arrays:
            table_bad.append(f"{name}: missing on the device")
            continue
        d_arr, h_arr = np.asarray(dev.arrays[name].numpy()), np.asarray(harr)
        if d_arr.shape != h_arr.shape or d_arr.tobytes() != np.ascontiguousarray(h_arr).tobytes():
            table_bad.append(name)
    # coverage facts: pairs are keyed by (Z, A, material NAME), never by the per-case species id
    def mname(m: int) -> str:
        return material_name(eff, m)

    def pkey(sid: int, m: int) -> tuple[int, int, str]:
        return (it.species[sid].z, it.species[sid].a, mname(m))

    rec_classes = {node_class(x[2] / it.species[x[0]].a, g) for x in rec.sigma}
    pairs_seen = {pkey(x[0], x[1]) for x in rec.sigma}
    pairs_sweep_k = {pkey(*q) for q in pairs_sweep}
    z1_transport = {
        "z1_low_clamp" if x[4] / it.species[x[0]].a < z1_g[0]
        else "z1_high_clamp" if x[4] / it.species[x[0]].a > z1_g[-1] else "z1_interior"
        for x in rec.m_step if x[0] in (0, 1, 2) and x[0] in it.species}  # fmt: skip
    calls_sweep = {"sigma": n, "k0": n, "majorant": n, "m_step": nz, "element_rates": sum(sw_eval.values())}
    if not sweep:
        for name in ("sigma_edges", "k0_edges", "majorant", "z1_clamps"):
            fn.pop(name, None)
        pairs_sweep_k, classes, z1_cls, calls_sweep, sw_eval, sw_sel = set(), set(), set(), {}, {}, {}
        want_k, s_rg, s_el = [], np.zeros(0), np.zeros(0)
    node_by = {c: {"transport": c in rec_classes, "sweep": c in classes} for c in NODE_CLASSES}
    z1_by = {c: {"transport": c in z1_transport, "sweep": c in z1_cls} for c in Z1_CLASSES}
    # expected = EVERY configured species row of the ion table x EVERY material target-nuclide row
    pairs_expected = {pkey(s, m) for s in it.rows for m in range(len(it.mat_elements))}
    el_expected = sorted({f"{it.species[s].z}-{it.species[s].a}:{el}" for s in it.rows
                          for rows in it.rows[s] for el in rows.element_order})  # fmt: skip
    es_t = extra["element_stats"]
    k0_t = [x[3] for x in rec.k0]
    elem_counts: dict[str, int] = {}
    for ev in extra["events"]:
        key = str(ev["d"][1])
        elem_counts[key] = elem_counts.get(key, 0) + 1
    return {
        "functions": fn,
        "table_readback_mismatch": table_bad,
        "calls": {"sigma": len(rec.sigma), "k0": len(rec.k0), "m_step": len(rec.m_step), "stop": len(rec.stop)},
        "majorant_violation": extra["majorant_violation"],
        "pairs_expected": sorted(pairs_expected), "pairs_reached_by_transport": sorted(pairs_seen),
        "pairs_reached_by_sweep": sorted(pairs_sweep_k),
        "pairs_missing_transport": sorted(pairs_expected - pairs_seen), "n_rec": n_rec,
        "species_names": {f"{sp.z}-{sp.a}": sp.name for sp in it.species.values()},
        "element_dimension": {
            "expected": el_expected, "element_rates_twin": ELEMENT_TWIN,
            "transport": {**es_t, "thinning_note": "thinning is decided per (species, material) before the "
                                                   "element is drawn; its counts are in `thinning`"},
            "sweep": {"evaluated": sw_eval, "selected": sw_sel}},
        "thinning": {**extra["thinning"], "branches": thin_branch},
        "class_reach": {"node": node_by, "z1": z1_by},
        "calls_sweep": calls_sweep, "sweep": sweep,
        "node_classes": sorted(classes | rec_classes), "z1_classes": sorted(z1_cls),
        "k0_negative_seen": bool(any(k < 0 for k in k0_t)),  # transport-recorded (branch flags)
        "k0_nonnegative_seen": bool(any(k >= 0 for k in k0_t)),
        "k0_negative_sweep": bool(sweep and any(k < 0 for k in want_k)),
        # the (s_rg, s_el) order is decided inline in run_range and not recorded by transport: sweep only
        "majorant_orders_seen": [bool(sweep and np.any(s_rg < s_el)), bool(sweep and np.any(s_rg >= s_el))],
        "event_element_counts": elem_counts, "n_elements": max(len(me) for me in it.mat_elements),  # elements of the largest material
        "n_events": len(extra["events"]),
        "host_event_functions_shared": bool(ion_event_host.ion_event_outcome is ref.ion_event_outcome),
    }  # fmt: skip


def par_fn_coverage(cases: list[dict[str, Any]], n_calls_min: int = 10_000) -> dict[str, Any]:
    """Coverage assertions of the PAR-FN LV record over the cases (each failing item is listed)."""
    fails: list[str] = []
    tot = {k: sum(c["calls"][k] for c in cases) for k in ("sigma", "k0", "m_step", "stop")}
    if sum(tot.values()) < n_calls_min:
        fails.append(f"total recorded calls {sum(tot.values())} < {n_calls_min}")
    fails += [f"{k}: {v} calls <= 100" for k, v in tot.items() if v <= 100]
    exp = {tuple(x) for c in cases for x in c["pairs_expected"]}
    reach_t = {tuple(x) for c in cases for x in c["pairs_reached_by_transport"]}
    reach_s = {tuple(x) for c in cases for x in c["pairs_reached_by_sweep"]}
    sp_names = {k: v for c in cases for k, v in c["species_names"].items()}
    missing = sorted(exp - reach_t - reach_s)
    if missing:
        fails.append(f"(species (Z, A), material) pairs in neither transport nor sweep: {missing}")
    sweep_only = sorted((exp & reach_s) - reach_t)
    el_exp = {x for c in cases for x in c["element_dimension"]["expected"]}
    el_t = {k for c in cases for k, v in c["element_dimension"]["transport"]["selected"].items() if v > 0}
    el_s = {k for c in cases for k, v in c["element_dimension"]["sweep"]["selected"].items() if v > 0}
    if el_exp - el_t - el_s:
        fails.append(f"(species, element) pairs selected in neither transport nor sweep: "
                     f"{sorted(el_exp - el_t - el_s)}")  # fmt: skip
    br = [c["thinning"]["branches"] for c in cases]
    for key, what in (("accept_transport", "accepts"), ("reject_transport", "rejects")):
        if not any(b[key] for b in br):
            fails.append(f"thinning: no {what} reached by transport over the cases")
    if not any(b["violation_sweep"] for b in br):
        fails.append("thinning: the violation branch is not covered by the sweep")
    for i, c in enumerate(cases):
        th = c["thinning"]
        if not th["reconciled"]:
            fails.append(f"case {i}: thinning accepted {th['accepted']} != events {th['events']} + "
                         f"suppressed by the generation cap {th['accepted_suppressed_by_cap']}")  # fmt: skip
    for i, c in enumerate(cases):
        if not c["host_event_functions_shared"]:
            fails.append(f"case {i}: ion_event_outcome is not one function object on both backends")
        if c["majorant_violation"]:
            fails.append(f"case {i}: majorant_violation counter {c['majorant_violation']}")
        if c["table_readback_mismatch"]:
            fails.append(f"case {i}: device table readback {c['table_readback_mismatch']}")
        elem = c["event_element_counts"]
        if len([k for k, v in elem.items() if v > 0]) < c["n_elements"]:
            fails.append(f"case {i}: element-selection counts {elem} miss an element")
        for name, f in c["functions"].items():
            if not f["pass"]:
                fails.append(f"case {i}: function {name} fails")
    classes: set[str] = set()
    z1: set[str] = set()
    for kind, names, ok, acc in (("node", NODE_CLASSES, SWEEP_OK_NODE, classes),
                                 ("z1", Z1_CLASSES, SWEEP_OK_Z1, z1)):  # fmt: skip
        for x in names:
            by = [c["class_reach"][kind][x] for c in cases]
            t, sw = any(b["transport"] for b in by), any(b["sweep"] for b in by)
            if t or sw:
                acc.add(x)
            if not t and x not in ok:
                fails.append(f"{kind} class {x} not reached by transport (sweep-only is allowed only for {sorted(ok)})")
            elif not t and not sw:
                fails.append(f"{kind} class never covered: {x}")
    if not any(c["k0_negative_seen"] for c in cases) or not any(c["k0_nonnegative_seen"] for c in cases):
        fails.append("majorant: k0 < 0 and k0 >= 0 branches not both reached by transport")
    if not any(c["majorant_orders_seen"][0] for c in cases) or not any(c["majorant_orders_seen"][1] for c in cases):
        fails.append("majorant: both (s_rg, s_el) orders not covered")
    tot["sweep"] = sum(sum(c.get("calls_sweep", {}).values()) for c in cases)  # reported, separate key
    gaps = [f for f in fails if "not reached by transport" in f or "never covered" in f]
    gaps += [f"pair not reached by transport: {x}" for x in sorted(exp - reach_t)]
    return {"calls_total": tot, "node_classes": sorted(classes), "z1_classes": sorted(z1),
            "pairs_expected": sorted(exp), "pairs_reached_by_transport": sorted(reach_t),
            "pairs_sweep_only": [{"z": z, "a": a_, "material": mt, "name": sp_names.get(f"{z}-{a_}", "")}
                                 for z, a_, mt in sweep_only],
            "elements_sweep_only": sorted((el_exp & el_s) - el_t), "transport_gaps": gaps,
            "failures": fails, "pass": not fails}  # fmt: skip


def par_fn_ladder(make: dict[str, Any], ladder: tuple[int, ...] | None = None) -> dict[str, Any]:
    """Escalates N_rec through the ladder (default 20 -> 50 -> 100 -> 200 -> 500), re-recording every case
    from history 0 at the unchanged seed (``make[case](n)`` builds the validated eff), until transport alone
    reaches every pair and every transport-only class or the ladder ends (clarification 2: the verdict of
    the last level counts pairs as covered in transport + sweep; the ladder only reduces sweep-only pairs)."""
    ladder = PAR_FN_LADDER if ladder is None else ladder
    steps: list[dict[str, Any]] = []
    recs: dict[str, Any] = {}
    cov: dict[str, Any] = {}
    for n_rec in ladder:
        recs = {c: par_fn_case(mk(n_rec), n_rec) for c, mk in make.items()}
        cov = par_fn_coverage(list(recs.values()))
        transport_fails = cov["transport_gaps"]
        steps.append({"n_rec": n_rec, "transport_coverage_failures": transport_fails,
                      "pairs_unreached_by_transport": len(cov["pairs_expected"]) - len(cov["pairs_reached_by_transport"])})  # fmt: skip
        if not transport_fails:
            break
    return {"n_rec": steps[-1]["n_rec"], "n_rec_ladder": steps, "cases": recs, "coverage": cov,
            "pass": bool(cov["pass"])}  # fmt: skip
