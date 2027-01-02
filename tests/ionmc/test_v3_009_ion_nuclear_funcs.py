"""V3-009 B1 phase 2 (plan A-8 row PAR-FN): the ``@wp.func`` twins of ``ion_nuclear_funcs`` against
the Python reference lookups.

Recorded-input parity (the V3-005B pattern of ``test_nuclear_funcs.py``): spies on
``_Reference._sigma_ion``, ``_ion_k0``, ``_m_step`` and ``_stopping_range`` record the arguments and
the results of a small Python run of the synthetic world (12C 290 + 16O 300 + 4He 220 MeV/u,
nuclear on); a Warp CPU float64 kernel (``@wp.kernel(module="unique")`` wrappers over the packed
device arrays) evaluates the twins on the recorded inputs.  Discrete outputs must be identical,
continuous ones within 1e-12 relative (decision 0001 class); the maximum ulp difference is reported
in the assertion message (target 0).  Edge cases: ``E/A == g[0]``, exact nodes, the last node,
above the last node, below the table floor, the Z = 1 clamps.  Synthetic fixtures only.  Not a
clinical claim.
"""

from __future__ import annotations

import collections
import importlib.util
import sys
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import warp as wp

from ionmc import config as cfg
from ionmc.transport import ion_nuclear_device as D
from ionmc.transport import reference as ref
from ionmc.transport.ion_nuclear_funcs import (
    IonNucData,
    ion_k0,
    ion_majorant,
    ion_sigma,
    stopping_range,
    z1_m_step,
    z1_rate,
)

wp.config.log_level = wp.LOG_WARNING

NUMPY_VERSION = np.__version__  # the np.interp replica is pinned against this numpy (recorded)
REL = 1.0e-12
CONFIGS = (("carbon12", 290.0), ("oxygen16", 300.0), ("alpha", 220.0))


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


# -- Warp kernels over the twins -------------------------------------------------------------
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


# -- helpers ---------------------------------------------------------------------------------
def _i32(x: Any) -> Any:
    return wp.array(np.asarray(x, dtype=np.int32), dtype=wp.int32, device="cpu")


def _f64(x: Any) -> Any:
    return wp.array(np.asarray(x, dtype=np.float64), dtype=wp.float64, device="cpu")


def _out(n: int, dtype: Any = wp.float64) -> Any:
    return wp.zeros(n, dtype=dtype, device="cpu")


def _ordered(x: np.ndarray) -> np.ndarray:
    i = np.ascontiguousarray(x, dtype=np.float64).view(np.int64)
    return np.where(i < 0, np.int64(-(2**63)) - i, i)


def _max_ulp(a: np.ndarray, b: np.ndarray) -> int:
    ka, kb = _ordered(a), _ordered(b)
    bad = np.nonzero(ka != kb)[0]
    return max((abs(int(ka[i]) - int(kb[i])) for i in bad), default=0)


def _check_continuous(name: str, got: np.ndarray, want: np.ndarray) -> int:
    assert got.shape == want.shape
    ulp = _max_ulp(got, want)
    err = np.abs(got - want)
    ok = err <= REL * np.abs(want)
    worst = float(
        np.max(np.where(want != 0.0, err / np.where(want != 0.0, np.abs(want), 1.0), err))
    )
    assert bool(ok.all()), (
        f"{name}: {int((~ok).sum())} of {want.size} outside 1e-12 relative (max rel {worst:.3e}, "
        f"max ulp {ulp}, numpy {NUMPY_VERSION})"
    )
    print(f"PAR-FN {name}: n={want.size} max ulp {ulp} max rel {worst:.3e} numpy {NUMPY_VERSION}")
    return ulp


class Recorded:
    """Arguments and results of the spied Python lookups of one run."""

    def __init__(self) -> None:
        self.sigma: list[tuple[int, int, float, float]] = []  # sid, m, e, result
        self.k0: list[tuple[int, int, float, int]] = []
        self.m_step: list[tuple[int, int, float, float, float, float, float]] = []
        self.stop: list[tuple[int, int, float, float, float]] = []


def _record(eff: Any, n: int) -> Recorded:
    it = eff.ion_nuclear
    rec = Recorded()
    ident = {id(r): (sid, m) for sid, rows in it.rows.items() for m, r in enumerate(rows)}
    o_sigma, o_k0 = ref._Reference._sigma_ion, ref._Reference._ion_k0
    o_step, o_stop = ref._Reference._m_step, ref._Reference._stopping_range

    def sigma(self: Any, rows: Any, e: float) -> float:
        res = o_sigma(self, rows, e)
        sid, m = ident[id(rows)]
        assert sid == self.species_id
        rec.sigma.append((sid, m, e, res))
        return res  # type: ignore[no-any-return]

    def k0(self: Any, rows: Any, e: float) -> int:
        res = o_k0(self, rows, e)
        sid, m = ident[id(rows)]
        rec.k0.append((sid, m, e, res))
        return res  # type: ignore[no-any-return]

    def m_step(self: Any, m: int, rho: float, s_act: float, e_mid: float) -> None:
        before = self._m_tau
        o_step(self, m, rho, s_act, e_mid)
        rec.m_step.append((self.species_id, m, rho, s_act, e_mid, before, self._m_tau))

    def stop(self: Any, m: int, e: float) -> tuple[float, float]:
        s, r = o_stop(self, m, e)
        rec.stop.append((self.species_id, m, e, s, r))
        return s, r

    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(ref._Reference, "_sigma_ion", sigma)
        mp.setattr(ref._Reference, "_ion_k0", k0)
        mp.setattr(ref._Reference, "_m_step", m_step)
        mp.setattr(ref._Reference, "_stopping_range", stop)
        runner = ref._Reference(eff)
        part = runner.run_range(0, n)
        assert int(part.counter_sums[runner.counter_names.index("majorant_violation")]) == 0
    return rec


class Case:
    def __init__(self, proj: str, e_per_u: float, mp: pytest.MonkeyPatch) -> None:
        W.get_world().patch(mp)
        self.proj = proj
        self.eff = cfg.validate(
            W.make_config(
                proj=proj, e_per_u=e_per_u, n=8, multiple_scattering=False, depth_mm=300.0
            )
        )
        self.it = self.eff.ion_nuclear
        self.host = D.build_host_pack(self.it, self.eff)
        self.dev = D.upload(self.host, "cpu")
        self.rec = _record(self.eff, 8)

    def slot(self, sid: int) -> int:
        return self.host.slot_of(sid)

    def runner(self) -> Any:
        return ref._Reference(self.eff)


@pytest.fixture(scope="module")
def cases() -> Iterator[list[Case]]:
    with pytest.MonkeyPatch.context() as mp:
        yield [Case(p, e, mp) for p, e in CONFIGS]


def test_recorded_call_volume(cases: list[Case]) -> None:
    tot: collections.Counter[str] = collections.Counter()
    for c in cases:
        tot["sigma"] += len(c.rec.sigma)
        tot["k0"] += len(c.rec.k0)
        tot["m_step"] += len(c.rec.m_step)
        tot["stop"] += len(c.rec.stop)
    assert sum(tot.values()) >= 10_000, dict(tot)
    assert all(v > 100 for v in tot.values()), dict(tot)


def test_stopping_range_parity_recorded(cases: list[Case]) -> None:
    for c in cases:
        r = c.rec.stop
        sids = {s for s, *_ in r}
        assert len(sids) >= 2  # primary and at least one fragment species (species-indexed rows)
        k = _i32([c.slot(s) for s, *_ in r])
        m = _i32([x[1] for x in r])
        e = _f64([x[2] for x in r])
        s_o, r_o = _out(len(r)), _out(len(r))
        wp.launch(_k_stopping, len(r), [c.dev.data, k, m, e, s_o, r_o], device="cpu")
        _check_continuous(f"{c.proj} stopping", s_o.numpy(), np.array([x[3] for x in r]))
        _check_continuous(f"{c.proj} range", r_o.numpy(), np.array([x[4] for x in r]))


def test_sigma_and_k0_parity_recorded(cases: list[Case]) -> None:
    for c in cases:
        r = c.rec.sigma
        k = _i32([c.slot(s) for s, *_ in r])
        out = _out(len(r))
        wp.launch(
            _k_sigma,
            len(r),
            [c.dev.data, k, _i32([x[1] for x in r]), _f64([x[2] for x in r]), out],
            device="cpu",
        )
        _check_continuous(f"{c.proj} sigma", out.numpy(), np.array([x[3] for x in r]))
        r0 = c.rec.k0
        o0 = _out(len(r0), wp.int32)
        wp.launch(
            _k_k0,
            len(r0),
            [c.dev.data, _i32([c.slot(s) for s, *_ in r0]), _f64([x[2] for x in r0]), o0],
            device="cpu",
        )
        np.testing.assert_array_equal(o0.numpy(), np.array([x[3] for x in r0], dtype=np.int32))


def test_m_step_parity_recorded(cases: list[Case]) -> None:
    for c in cases:
        r = c.rec.m_step
        n = len(r)
        out, rate = _out(n), _out(n)
        wp.launch(
            _k_m_step,
            n,
            [
                c.dev.data,
                _i32([c.slot(x[0]) for x in r]),
                _i32([x[1] for x in r]),
                _f64([x[5] for x in r]),
                _f64([x[2] for x in r]),
                _f64([x[3] for x in r]),
                _f64([x[4] for x in r]),
                out,
                rate,
            ],
            device="cpu",
        )
        _check_continuous(f"{c.proj} m_step tau", out.numpy(), np.array([x[6] for x in r]))


def _edge_energies(g: np.ndarray, a: int) -> np.ndarray:
    nodes = g * a
    return np.concatenate(
        [
            nodes,  # exact nodes (E = a g_j), including g[0] and the last node
            np.array([g[0] * a, g[-1] * a]),
            np.nextafter(nodes, np.inf),
            np.nextafter(nodes, 0.0),
            0.5 * (nodes[:-1] + nodes[1:]),
            np.array([g[0] * a * 0.99, g[0] * a * 0.5, g[-1] * a * 1.001, g[-1] * a * 3.0]),
            np.geomspace(g[0] * a * 0.9, g[-1] * a * 1.1, 200),
        ]
    )


def test_sigma_k0_majorant_edge_cases(cases: list[Case]) -> None:
    for c in cases:
        it = c.it
        g = np.asarray(it.table.arrays["grid_e_per_u"], dtype=np.float64)
        runner = c.runner()
        ks, ms, es, want_s, want_k = [], [], [], [], []
        for sid in sorted(it.rows):
            sp = it.species[sid]
            runner.a_cur = sp.a
            for m, rows in enumerate(it.rows[sid]):
                for e in _edge_energies(g, sp.a):
                    ks.append(c.slot(sid))
                    ms.append(m)
                    es.append(float(e))
                    want_s.append(runner._sigma_ion(rows, float(e)))
                    want_k.append(runner._ion_k0(rows, float(e)))
        n = len(es)
        out, k0 = _out(n), _out(n, wp.int32)
        k_a, m_a, e_a = _i32(ks), _i32(ms), _f64(es)
        wp.launch(_k_sigma, n, [c.dev.data, k_a, m_a, e_a, out], device="cpu")
        wp.launch(_k_k0, n, [c.dev.data, k_a, e_a, k0], device="cpu")
        _check_continuous(f"{c.proj} sigma edges", out.numpy(), np.array(want_s))
        np.testing.assert_array_equal(k0.numpy(), np.array(want_k, dtype=np.int32))
        # majorant: both orders of (s_rg, s_el) and equality, against the reference expression
        rng = np.random.default_rng(7)
        s_el = rng.uniform(0.1, 10.0, n)
        s_rg = np.where(rng.random(n) < 0.5, s_el * rng.uniform(0.5, 2.0, n), s_el)
        want_m = []
        sid_of_slot = c.dev.arrays["sid_of_slot"].numpy()
        for i in range(n):
            sid = int(sid_of_slot[ks[i]])
            row = it.rows[sid][ms[i]]
            mrow = row.sigma_hat_end if float(s_rg[i]) < float(s_el[i]) else row.sigma_hat_window
            want_m.append(0.0 if want_k[i] < 0 else float(mrow[want_k[i]]))
        got_m = _out(n)
        wp.launch(
            _k_majorant,
            n,
            [c.dev.data, k_a, m_a, _i32(want_k), _f64(s_rg), _f64(s_el), got_m],
            device="cpu",
        )
        np.testing.assert_array_equal(got_m.numpy(), np.array(want_m))


def test_z1_clamps_and_rate_edge_cases(cases: list[Case]) -> None:
    for c in cases:
        it = c.it
        z1_g = np.asarray(it.table.arrays["z1_grid"], dtype=np.float64)
        runner = c.runner()
        ks, ms, taus, rhos, sacts, es, want = [], [], [], [], [], [], []
        for sid in (0, 1, 2):
            if sid not in it.species:
                continue
            a = it.species[sid].a
            nodes = z1_g * a
            e_list = np.concatenate(
                [
                    nodes,
                    [nodes[0] * 0.5, nodes[0] * 1e-3, nodes[-1] * 1.5, nodes[-1] * 100.0],
                    np.nextafter(nodes, np.inf),
                    np.nextafter(nodes, 0.0),
                    np.geomspace(nodes[0] * 0.2, nodes[-1] * 2.0, 100),
                ]
            )
            runner.species_id, runner.a_cur = sid, a
            for m in range(len(it.mat_elements)):
                for e in e_list:
                    runner._m_tau = 0.25
                    runner._m_step(m, 1.0 + 0.3 * m, 0.7, float(e))
                    ks.append(c.slot(sid))
                    ms.append(m)
                    taus.append(0.25)
                    rhos.append(1.0 + 0.3 * m)
                    sacts.append(0.7)
                    es.append(float(e))
                    want.append(runner._m_tau)
        n = len(es)
        out, rate = _out(n), _out(n)
        wp.launch(
            _k_m_step,
            n,
            [
                c.dev.data,
                _i32(ks),
                _i32(ms),
                _f64(taus),
                _f64(rhos),
                _f64(sacts),
                _f64(es),
                out,
                rate,
            ],
            device="cpu",
        )
        _check_continuous(f"{c.proj} z1 clamps", out.numpy(), np.array(want))
        assert bool(np.all(rate.numpy() >= 0.0)) and bool(np.all(np.isfinite(rate.numpy())))


def test_numpy_version_is_recorded() -> None:
    assert NUMPY_VERSION == np.__version__ and NUMPY_VERSION.count(".") >= 2
