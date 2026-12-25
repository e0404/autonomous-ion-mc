"""V3-009 B1 phase 3B: recorded-input step twins (T3-B), transcendental twins (T3-C) and the
cold-cache compile time (T3-D) of the warp-cpu float64 ion + nuclear kernel (plan A-8 row PAR-HIST).

T3-B: test-only spies on ``_Reference`` record every particle entry of ``_particle_inner`` and,
per entry, the ``_deposit_step`` (STEP), ``_m_step`` (M) and ``_candidate`` (CAND) calls and the
``ion_event_outcome`` request.  The debug kernel then runs EVERY recorded entry as its own row
(fresh = 0, a stack of 1, ``hist_h`` = the entry's history) and stops at its first event exit.  The
kernel record sequence of a row must equal the reference sequence up to (and including) the
accepted candidate; discrete values identical, continuous values by
``|w - p| <= 1e-14 + 1e-12 |p|``.  The default generation cap (6) is used.
T3-C: Warp CPU transcendental functions against ``math.*``, max ulp reported (expected 0).
T3-D: report-only cold / warm kernel compile time in fresh subprocesses.
Synthetic in-memory table; fixtures only.  Not a clinical claim."""

from __future__ import annotations

import dataclasses
import importlib.util
import json
import math
import platform
import subprocess
import sys
import tempfile
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import warp as wp

from ionmc import config as cfg
from ionmc.sources import PencilBeamSource
from ionmc.species import species_by_name
from ionmc.transport import reference as ref
from ionmc.transport.ion_nuclear_kernel import (
    DBG_CAND,
    DBG_CAND_CAP,
    DBG_CAND_EVENT,
    DBG_CAND_FICTITIOUS,
    DBG_CAND_VIOLATION,
    DBG_EXIT,
    DBG_M,
    DBG_STEP,
    SLOT_EVENT,
    SLOT_NONE,
)

wp.config.log_level = wp.LOG_WARNING


def _load_t3a() -> Any:
    name = "v3009_t3a_helpers"
    if name in sys.modules:
        return sys.modules[name]
    p = Path(__file__).resolve().parent / "test_v3_009_ion_nuclear_kernel.py"
    spec = importlib.util.spec_from_file_location(name, p)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


T3A = _load_t3a()  # the T3-A helpers (``launch_once``, the case builders)
W = T3A.W
ABS, REL = 1e-14, 1e-12
MIN_STEP_ROWS = 10_000
REPORT: list[str] = []

STEP_COLS = (
    ["p0x", "p0y", "p0z", "d0x", "d0y", "d0z", "leg1", "hx", "hy", "hz", "d1x", "d1y", "d1z"]
    + ["leg2", "deposit", "s_act", "s_start", "s_end"]
)  # fmt: skip
M_COLS = ["rho", "s_act", "e_mid", "m_tau"]
CAND_COLS = ["s_hat", "energy", "px", "py", "pz", "ux", "uy", "uz"]
EXIT_COLS = ["t1", "px", "py", "pz", "ux", "uy", "uz", "u_target"]
FLOAT_COLS = {"STEP": STEP_COLS, "M": M_COLS, "CAND": CAND_COLS, "EXIT": EXIT_COLS}


@pytest.fixture(scope="module")
def world_patch() -> Iterator[None]:
    with pytest.MonkeyPatch.context() as mp:
        W.get_world().patch(mp)
        yield


class _Recorder:
    """Test-only spies on ``_Reference`` (the reference file is not edited)."""

    def __init__(self) -> None:
        self.entries: list[dict[str, Any]] = []
        self.cur: dict[str, Any] | None = None

    def install(self, mp: pytest.MonkeyPatch) -> None:
        rec = self
        R = ref._Reference
        o_inner, o_step, o_m, o_cand = (
            R._particle_inner, R._deposit_step, R._m_step, R._candidate
        )  # fmt: skip
        o_outcome = ref.ion_event_outcome
        o_res = R._deposit_residual

        def inner(self: Any, h: int, entry: tuple[float, ...], stack: Any) -> Any:
            rec.cur = {
                "h": h, "entry": tuple(entry), "recs": [], "nstep": 0, "req": None, "res_esc": 0.0
            }  # fmt: skip
            rec.entries.append(rec.cur)
            return o_inner(self, h, entry, stack)

        def step(self: Any, batch: int, p0: Any, d0: Any, leg1: float, hinge: Any, d1: Any,
                 leg2: float, deposit: float, s_act: float, s_start: float, s_end: float,
                 ) -> Any:  # fmt: skip
            c = rec.cur
            assert c is not None
            vals = [*p0, *d0, leg1, *hinge, *d1, leg2, deposit, s_act, s_start, s_end]
            c["recs"].append(("STEP", c["nstep"], {}, vals))
            c["nstep"] += 1
            return o_step(self, batch, p0, d0, leg1, hinge, d1, leg2, deposit, s_act, s_start,
                          s_end)  # fmt: skip

        def mstep(self: Any, m: int, rho: float, s_act: float, e_mid: float) -> Any:
            c = rec.cur
            assert c is not None
            out = o_m(self, m, rho, s_act, e_mid)
            c["recs"].append(("M", c["nstep"], {"m": m}, [rho, s_act, e_mid, self._m_tau]))
            return out

        def outcome(ctx: Any, req: Any, rows: Any, block: Any) -> Any:
            assert rec.cur is not None
            rec.cur["req"] = req
            return o_outcome(ctx, req, rows, block)

        def cand(
            self: Any,
            h: int,
            batch: int,
            gid: int,
            nc: int,
            rows: Any,
            s_hat: float,
            energy: float,
            pos: Any,
            direction: Any,
            vox: Any,
            stack: Any,
        ) -> Any:
            c = rec.cur
            assert c is not None
            c["req"] = None
            viol0 = self.counters["majorant_violation"]
            cap0 = self.counters["generation_cap_overflow"]
            out = o_cand(self, h, batch, gid, nc, rows, s_hat, energy, pos, direction, vox, stack)
            if self.counters["majorant_violation"] > viol0:
                oc = DBG_CAND_VIOLATION
            elif self.counters["generation_cap_overflow"] > cap0:
                oc = DBG_CAND_CAP
            elif c["req"] is not None:
                oc = DBG_CAND_EVENT
            else:
                oc = DBG_CAND_FICTITIOUS
            c["recs"].append(
                (
                    "CAND",
                    c["nstep"],
                    {"outcome": oc, "nc": nc, "vox": tuple(vox), "req": c["req"]},
                    [s_hat, energy, *pos, *direction],
                )  # fmt: skip
            )
            return out

        def residual(self: Any, *a: Any) -> Any:
            out = o_res(self, *a)
            assert rec.cur is not None
            rec.cur["res_esc"] = float(out[0])
            return out

        mp.setattr(R, "_deposit_residual", residual)
        mp.setattr(R, "_particle_inner", inner)
        mp.setattr(R, "_deposit_step", step)
        mp.setattr(R, "_m_step", mstep)
        mp.setattr(R, "_candidate", cand)
        mp.setattr(ref, "ion_event_outcome", outcome)


def _edge_case(n: int) -> Any:
    """12C 144 MeV/u with 1% energy spread in the 50 mm world: the end of the Bragg range lies at
    the downstream face, so a few particles reach the cutoff within the residual range of the
    boundary (residual escape, ``e_esc > 0``)."""
    c = W.make_config(proj="carbon12", e_per_u=144.0, n=n, multiple_scattering=False)
    sp = species_by_name("carbon12").projectile
    assert sp is not None
    e_tot = 144.0 * sp.a
    src = PencilBeamSource(sp, (0.0, 0.0, -5.0), (0.0, 0.0, 1.0), e_tot, 0.01 * e_tot)
    return T3A._diag(dataclasses.replace(c, source=src))


KIND = {DBG_STEP: "STEP", DBG_M: "M", DBG_CAND: "CAND", DBG_EXIT: "EXIT"}
# (name, builder, n histories): sized so that the three cases give > 1e4 STEP rows in total
CASES = {
    "P2": lambda: T3A._plain("carbon12", 290.0, 80),
    "P3": lambda: T3A._plain("oxygen16", 300.0, 60),
    "C250": lambda: T3A._c250(24),
    "P2edge": lambda: _edge_case(200),
    "P2cap0": lambda: T3A._plain("carbon12", 290.0, 40),  # generation cap 0: every point suppressed
}
CAP = {"P2cap0": 0}  # per-case generation cap (default 6)


def _kernel_records(
    out: dict[str, Any], n_rows: int
) -> list[list[tuple[str, np.ndarray, np.ndarray]]]:
    n_rec = int(out["dbg_n"][0])
    assert n_rec <= out["dbg_i"].shape[0], f"debug buffer overflow: {n_rec} records"
    per_row: list[list[tuple[str, np.ndarray, np.ndarray]]] = [[] for _ in range(n_rows)]
    di, df = out["dbg_i"], out["dbg_f"]
    for r in range(n_rec):
        per_row[int(di[r, 1])].append((KIND[int(di[r, 0])], di[r], df[r]))
    return per_row


def _run_case(name: str) -> dict[str, Any]:
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(ref, "ION_GENERATION_CAP", CAP.get(name, 6))  # both backends read it at run time
        eff = cfg.validate(CASES[name]())
        assert eff.ion_nuclear is not None and eff.nuclear is None
        recorder = _Recorder()
        recorder.install(mp)
        ref._Reference(eff).run_range(0, eff.requested.run.n_histories)
        ents = recorder.entries
        n_rec_ref = sum(len(e["recs"]) for e in ents)
        out = T3A.launch_once(  # (the spies do not touch the kernel path)
            eff,
            entries=[e["entry"] for e in ents],
            hists=[e["h"] for e in ents],
            debug_cap=n_rec_ref + len(ents) + 16,
        )
    n_step = sum(1 for e in ents for r in e["recs"] if r[0] == "STEP")
    return {"eff": eff, "ents": ents, "out": out, "n_step": n_step}


def _rule(w: np.ndarray, p: np.ndarray) -> np.ndarray:
    return np.abs(w - p) <= ABS + REL * np.abs(p)


@pytest.fixture(scope="module")
def t3b(world_patch: None) -> dict[str, Any]:
    """Run P2, P3, C250: the reference with spies, the debug kernel on every recorded entry, and
    the comparison; returns the coverage statistics."""
    stats: dict[str, Any] = {
        "step_rows": 0, "m_rows": 0, "cand": {0: 0, 1: 0, 2: 0, 3: 0}, "entries": 0, "z1": 0,
        "z2p": 0, "events": 0, "ended": 0, "residual_escape": 0, "table_mode": False,
        "max_abs": {k: np.zeros(len(v)) for k, v in FLOAT_COLS.items()},
        "per_case": {}, "pool": [],
    }  # fmt: skip
    for name in CASES:
        res = _run_case(name)
        eff, ents, out = res["eff"], res["ents"], res["out"]
        it = eff.ion_nuclear
        pack = T3A.DV.cached_ion_nuclear_device(it, eff, device="cpu")
        pack_z, pack_a = pack.arrays["z"].numpy(), pack.arrays["a"].numpy()
        slot_of_sid = pack.arrays["slot_of_sid"].numpy()
        meta = pack.host_meta
        stats["table_mode"] = stats["table_mode"] or meta.map_eval == "table"
        assert out["slot"].max() <= SLOT_EVENT, "mapping error"
        krecs = _kernel_records(out, len(ents))
        n_case_step = 0
        for r, e in enumerate(ents):
            h = e["h"]
            ref_recs = e["recs"]
            kern = krecs[r]
            slot = int(out["slot"][r])
            where = f"{name} entry {r} (h={h}, gid={int(e['entry'][8])})"
            stats["entries"] += 1
            z_sp = int(pack_z[int(slot_of_sid[int(e["entry"][7])])])
            stats["z1" if z_sp == 1 else "z2p"] += 1
            if slot == SLOT_EVENT:
                stats["events"] += 1
                assert kern[-1][0] == "EXIT", where
                body = kern[:-1]
                first_event = next(
                    i
                    for i, q in enumerate(ref_recs)
                    if q[0] == "CAND" and q[2]["outcome"] == DBG_CAND_EVENT
                )
                assert len(body) == first_event + 1, (
                    f"{where}: record count {len(body)} vs {first_event + 1}"
                )
            else:
                assert slot == SLOT_NONE, where
                assert not any(
                    q[0] == "CAND" and q[2]["outcome"] == DBG_CAND_EVENT for q in ref_recs
                ), f"{where}: the reference has an event, the kernel none"
                body = kern
                assert len(body) == len(ref_recs), (
                    f"{where}: records {len(body)} vs {len(ref_recs)}"
                )
                stats["ended"] += 1
            for j, (kk, ki, kf) in enumerate(body):
                rk, rord, rdisc, rvals = ref_recs[j]
                assert kk == rk, f"{where} record {j}: {kk} vs {rk}"
                assert int(ki[3]) == rord, (
                    f"{where} record {j} ({kk}): ordinal {int(ki[3])} vs {rord}"
                )
                assert int(ki[2]) == int(e["entry"][8])
                nfl = len(rvals)
                w = np.asarray(kf[:nfl], dtype=np.float64)
                p = np.asarray(rvals, dtype=np.float64)
                if kk == "M":
                    assert int(ki[4]) == rdisc["m"], f"{where} record {j}: M material"
                    stats["m_rows"] += 1
                if kk == "CAND":
                    assert int(ki[4]) == rdisc["outcome"], f"{where} record {j}: CAND outcome"
                    assert int(ki[8]) == rdisc["nc"], f"{where} record {j}: CAND nc"
                    assert tuple(int(x) for x in ki[5:8]) == rdisc["vox"], (
                        f"{where} record {j}: vox"
                    )
                    stats["cand"][rdisc["outcome"]] += 1
                if kk == "STEP":
                    n_case_step += 1
                    stats["step_rows"] += 1
                stats["pool"].append(w)
                ok = _rule(w, p)
                assert ok.all(), (
                    f"{where} record {j} ({kk}): columns "
                    f"{[FLOAT_COLS[kk][c] for c in np.nonzero(~ok)[0]]} differ: "
                    f"w={w[~ok]} p={p[~ok]}"
                )
                stats["max_abs"][kk][:nfl] = np.maximum(stats["max_abs"][kk][:nfl], np.abs(w - p))
            if slot == SLOT_EVENT:  # the event-exit state against the recorded request
                _, ki, kf = kern[-1]
                req = next(
                    q[2]["req"]
                    for q in ref_recs
                    if q[0] == "CAND" and q[2]["outcome"] == DBG_CAND_EVENT
                )
                assert int(ki[4]) == req.species and int(ki[9]) == req.generation, where
                assert int(ki[8]) == req.nc and tuple(int(x) for x in ki[5:8]) == req.vox, where
                k_slot = int(out["ps_i"][r, 1])
                assert int(pack_z[k_slot]) == req.z and int(pack_a[k_slot]) == req.a, where
                w = np.asarray(kf[:8], dtype=np.float64)
                p = np.asarray([req.t1, *req.pos, *req.direction, req.u_target], dtype=np.float64)
                assert _rule(w, p).all(), f"{where}: event request {w} vs {p}"
                stats["max_abs"]["EXIT"] = np.maximum(stats["max_abs"]["EXIT"], np.abs(w - p))
                assert int(out["ps_i"][r, 12]) >= 0
        stats["per_case"][name] = {"entries": len(ents), "step_rows": n_case_step}
        for r, e in enumerate(ents):  # residual escape: the kernel books the escaped energy too
            if e["res_esc"] > 0.0:
                stats["residual_escape"] += 1
                assert out["tally_rows"][r, 3] > 0.0, f"{name} entry {r}: residual escape"
    return stats


def test_t3b_step_twins(t3b: dict[str, Any]) -> None:
    s = t3b
    ma = {
        k: {c: float(v) for c, v in zip(FLOAT_COLS[k], arr, strict=True)}
        for k, arr in s["max_abs"].items()
    }
    line = (
        f"T3-B total STEP rows={s['step_rows']} M rows={s['m_rows']} CAND outcomes="
        f"{s['cand']} entries={s['entries']} (Z=1 {s['z1']}, Z>=2 {s['z2p']}) event exits="
        f"{s['events']} ended={s['ended']} per_case={s['per_case']} max|w-p|={ma}"
    )
    REPORT.append(line)
    print(line)
    assert s["step_rows"] >= MIN_STEP_ROWS, line
    assert s["z1"] > 0 and s["z2p"] > 0, line
    assert s["table_mode"], "MCS table mode not covered: " + line
    assert s["cand"][DBG_CAND_CAP] > 0 and s["cand"][DBG_CAND_FICTITIOUS] > 0, line
    assert s["cand"][DBG_CAND_EVENT] > 0, line
    assert s["cand"][DBG_CAND_VIOLATION] == 0, "a majorant violation occurred: " + line
    assert s["residual_escape"] > 0, line


# ---- T3-C: transcendental twins ------------------------------------------------------------
FUNCS = ("log", "exp", "sqrt", "sin", "cos", "atan2", "pow", "sinh", "cosh")


def _make_math_kernel() -> Any:
    @wp.kernel(module="unique", enable_backward=False)
    def math_twins(
        x: wp.array(dtype=wp.float64),
        y: wp.array(dtype=wp.float64),
        o_log: wp.array(dtype=wp.float64),
        o_exp: wp.array(dtype=wp.float64),
        o_sqrt: wp.array(dtype=wp.float64),
        o_sin: wp.array(dtype=wp.float64),
        o_cos: wp.array(dtype=wp.float64),
        o_atan2: wp.array(dtype=wp.float64),
        o_pow: wp.array(dtype=wp.float64),
        o_sinh: wp.array(dtype=wp.float64),
        o_cosh: wp.array(dtype=wp.float64),
    ):
        i = wp.tid()
        a = x[i]
        b = y[i]
        o_log[i] = wp.log(a)
        o_exp[i] = wp.exp(b)
        o_sqrt[i] = wp.sqrt(a)
        o_sin[i] = wp.sin(b)
        o_cos[i] = wp.cos(b)
        o_atan2[i] = wp.atan2(b, a)
        o_pow[i] = wp.pow(a, b)
        o_sinh[i] = wp.sinh(b)
        o_cosh[i] = wp.cosh(b)

    return math_twins


def _ulp(w: np.ndarray, p: np.ndarray) -> np.ndarray:
    """Distance in units in the last place (ordered-integer view of float64)."""

    def ordered(v: np.ndarray) -> np.ndarray:
        i = np.ascontiguousarray(v).view(np.int64)
        return np.where(i < 0, np.int64(-(2**63)) - i, i)

    return np.abs(ordered(w) - ordered(p))


def test_t3c_transcendental_twins(t3b: dict[str, Any]) -> None:
    rng = np.random.default_rng(20260915)
    pool = np.concatenate(t3b["pool"])
    pool = pool[np.isfinite(pool) & (pool != 0.0)]
    pool = rng.choice(pool, size=min(len(pool), 150_000), replace=False)
    n_rand = 150_000
    # x: positive (log, sqrt, pow base, atan2 x); y: moderate (exp / trig / hyperbolic argument,
    # pow exponent); recorded values enter both roles (|v| as the base, v folded for y)
    x_rand = np.concatenate([
        rng.uniform(1e-12, 1.0, n_rand // 3), 10.0 ** rng.uniform(-30, 30, n_rand // 3),
        rng.uniform(1.0, 1000.0, n_rand - 2 * (n_rand // 3)),
    ])  # fmt: skip
    y_rand = np.concatenate([
        rng.uniform(-40.0, 5.0, n_rand // 3), rng.uniform(-2 * math.pi, 2 * math.pi, n_rand // 3),
        1.0 / rng.uniform(1.0, 12.0, n_rand - 2 * (n_rand // 3)),
    ])  # fmt: skip
    x = np.concatenate([np.abs(pool), x_rand])
    y = np.concatenate([np.fmod(pool, 40.0), y_rand])
    n = len(x)
    assert n >= 100_000
    kern = _make_math_kernel()
    xs = wp.array(x, dtype=wp.float64, device="cpu")
    ys = wp.array(y, dtype=wp.float64, device="cpu")
    outs = {f: wp.zeros(n, dtype=wp.float64, device="cpu") for f in FUNCS}
    wp.launch(kern, dim=n, inputs=[xs, ys, *[outs[f] for f in FUNCS]], device="cpu")
    wp.synchronize()
    ref_fn = {
        "log": lambda a, b: math.log(a), "exp": lambda a, b: math.exp(b),
        "sqrt": lambda a, b: math.sqrt(a), "sin": lambda a, b: math.sin(b),
        "cos": lambda a, b: math.cos(b), "atan2": lambda a, b: math.atan2(b, a),
        "pow": lambda a, b: math.pow(a, b), "sinh": lambda a, b: math.sinh(b),
        "cosh": lambda a, b: math.cosh(b),
    }  # fmt: skip
    xl, yl = x.tolist(), y.tolist()
    max_ulp: dict[str, int] = {}
    for f in FUNCS:
        fn = ref_fn[f]
        p = np.empty(n)
        for i in range(n):
            try:
                p[i] = fn(xl[i], yl[i])
            except (ValueError, OverflowError):
                p[i] = np.nan
        w = outs[f].numpy()
        good = np.isfinite(p) & np.isfinite(w)
        max_ulp[f] = int(_ulp(w[good], p[good]).max())
    line = f"T3-C n={n} max ulp per function {max_ulp}; wp.log1p does not exist (not used)"
    REPORT.append(line)
    print(line)
    assert all(v == 0 for v in max_ulp.values()), line


# ---- T3-D: cold-cache compile time (report only) -------------------------------------------
_COMPILE_SCRIPT = """
import json, sys, time
import warp as wp
wp.config.kernel_cache_dir = sys.argv[1]
wp.config.log_level = wp.LOG_WARNING
wp.init()
from ionmc.transport.ion_nuclear_kernel import make_ion_nuclear_kernel
res = {}
for label, diag, debug in (("plain", False, False), ("diag", True, False), ("debug", False, True)):
    k = make_ion_nuclear_kernel(diag, debug, sys.argv[2])
    t0 = time.perf_counter()
    wp.load_module(k.module, device="cpu")
    res[label] = time.perf_counter() - t0
print("RESULT " + json.dumps(res))
"""


def _cpu_model() -> str:
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or "unknown"


def _p9_ion_eval() -> str:
    """The MCS evaluation of the P9 configuration (the campaign table is needed); ``table`` when
    the cache has not got it (documented in the printed JSON)."""
    try:
        spec = importlib.util.spec_from_file_location(
            "v3009_pyref_pin_t3d", Path(__file__).resolve().parent / "_v3_009_pyref_pin.py"
        )
        assert spec is not None and spec.loader is not None
        mod = importlib.util.module_from_spec(spec)
        sys.modules["v3009_pyref_pin_t3d"] = mod
        spec.loader.exec_module(mod)
        with pytest.MonkeyPatch.context() as mp:
            eff = mod.CONFIGS["P9"][3](mod.world_module().get_world(), mp)
            it = eff.ion_nuclear
            return str(T3A.DV.cached_ion_nuclear_device(it, eff, device="cpu").host_meta.map_eval)
    except Exception as exc:  # report-only: fall back to the table variant
        print(f"T3-D: P9 ion_eval unavailable ({type(exc).__name__}: {exc}); using 'table'")
        return "table"


def test_t3d_compile_time() -> None:
    ion_eval = _p9_ion_eval()
    with tempfile.TemporaryDirectory() as cache_dir:
        runs = []
        for _ in range(2):  # cold (fresh cache dir), then warm (the same dir)
            proc = subprocess.run(
                [sys.executable, "-c", _COMPILE_SCRIPT, cache_dir, ion_eval],
                capture_output=True, text=True, check=True, timeout=3000,
            )  # fmt: skip
            line = next(x for x in proc.stdout.splitlines() if x.startswith("RESULT "))
            runs.append(json.loads(line[len("RESULT ") :]))
    info = {
        "ion_eval": ion_eval, "cold_s": runs[0], "warm_s": runs[1], "warp": wp.__version__,
        "numpy": np.__version__, "python": platform.python_version(), "cpu_model": _cpu_model(),
    }  # fmt: skip
    line = "T3-D " + json.dumps(info)
    REPORT.append(line)
    print(line)
    assert all(v > 0 for v in runs[0].values())  # report only: no time budget asserted here
