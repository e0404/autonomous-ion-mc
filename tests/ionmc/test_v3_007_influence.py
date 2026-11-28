"""Rows SPA-1..SPA-5, UNC-1, UNC-4, WGT-1 (in-memory part), INF-2(b) of plan v3-007 (step S4):
the canonical CSC ``InfluenceMatrix`` assembled from the sparse per-beamlet accumulations, the
threshold accounting, zero-deposition columns and the numpy planning helpers. Python backend,
at most 4 beamlets x 400 histories (CI cost). Fixed small seeds, not evidence. Not a clinical
claim."""

from __future__ import annotations

import dataclasses
import math
from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

from ionmc import InfluenceMatrix, configio
from ionmc.config import InfluenceOptions, PhysicsOptions, RunOptions, SimulationConfig
from ionmc.geometry import BoxPhantom
from ionmc.materials import WATER
from ionmc.physics.projectiles import PROTON
from ionmc.scoring import MEV_PER_G_TO_GY, ScoringGrid, reduce_batches
from ionmc.simulation import Result, Simulation
from ionmc.sources import Beamlet, BeamletSet
from ionmc.transport.tally import QUANTUM_MEV

B = 4
GRID = ScoringGrid((-30.0, -30.0, 0.0), (2.0, 2.0, 2.0), (30, 30, 100))
GRID_Z = ScoringGrid((-30.0, -30.0, 0.0), (2.0, 2.0, 2.0), (10, 30, 100))  # x in [-30, -10]
BOX = BoxPhantom((-30.0, -30.0, 0.0), (60.0, 60.0, 200.0), WATER)
POS = ((-10.0, 0.0), (10.0, 0.0), (0.0, -10.0), (0.0, 10.0))
ENERGIES = (40.0, 50.0, 60.0, 70.0)


def make_cfg(
    ns: tuple[int, ...],
    pos: tuple[tuple[float, float], ...] = POS,
    grid: ScoringGrid = GRID,
    weights: tuple[float | None, ...] | None = None,
    sigma_lat: float = 3.0,
) -> SimulationConfig:
    ws = weights if weights is not None else (None,) * len(ns)
    bs = tuple(
        Beamlet((x, y, -5.0), (0.0, 0.0, 1.0), e, 0.5, sigma_lat, n, weight=w)
        for (x, y), e, n, w in zip(pos, ENERGIES, ns, ws, strict=False)
    )
    ph = PhysicsOptions(nuclear=False, stopping_model="bethe-ionmc-v1", multiple_scattering=True)
    run = RunOptions(backend="python", precision="float64", seed=11, n_histories=None, n_batches=B)
    return SimulationConfig(
        BeamletSet(PROTON, bs), BOX, (grid,), ph, run, influence=InfluenceOptions("dose")
    )


def build(res: Result, tau: float = 0.0, persist: bool = True) -> InfluenceMatrix:
    cfg = res.effective_config.requested
    assert isinstance(cfg.source, BeamletSet)
    g = res.grids[0]
    return InfluenceMatrix.from_accumulation(
        res.beamlet_raw,  # type: ignore[arg-type]
        grid_shape=g.energy_mev.shape,
        mass_g=g.mass_g,
        n_batches=res.n_batches,
        threshold_rel=tau,
        persist_batches=persist,
        weights=[b.weight for b in cfg.source.beamlets],
        labels=[b.label for b in cfg.source.beamlets],
    )


@pytest.fixture(scope="module")
def base() -> Result:
    return Simulation(make_cfg((100,) * 4, weights=(1.5, 0.0, 2.0, 0.5))).run()


@pytest.fixture(scope="module")
def twin() -> Result:  # the same run with undefined stored weights (WGT-1)
    return Simulation(make_cfg((100,) * 4)).run()


@pytest.fixture(scope="module")
def unequal() -> Result:
    return Simulation(make_cfg((100, 200, 100, 200))).run()


@pytest.fixture(scope="module")
def zrun() -> Result:  # R-INF-Z: beamlet 1 (x = +10 mm) is aimed outside the influence grid
    cfg = make_cfg((100, 100), pos=((-20.0, 0.0), (10.0, 0.0)), grid=GRID_Z, sigma_lat=0.0)
    return Simulation(cfg).run()


def dense_dose(res: Result, j: int) -> tuple[Any, Any]:
    """Independent dense reference of column j: (energy, dose) from the dense integer batches."""
    acc = res.beamlet_raw.accumulations[j]  # type: ignore[union-attr]
    q = acc.dense(math.prod(res.grids[0].energy_mev.shape))
    n_j = res.beamlet_raw.balances[j].n_histories  # type: ignore[union-attr]
    st = reduce_batches(q.astype(np.float64) * QUANTUM_MEV, n_j // B)
    mass = res.grids[0].mass_g.reshape(-1)
    scale = np.where(mass > 0, MEV_PER_G_TO_GY / np.where(mass > 0, mass, 1.0), np.nan)
    return st.mean, st.mean * scale


def test_spa1_tau0_dense_csc_round_trip_is_bitwise(base: Result) -> None:
    m = build(base)
    assert m.threshold_rel == 0.0 and m.n_beamlets == 4 and m.grid_name == "dose"
    dense = m.to_dense()
    for j in range(4):
        acc = base.beamlet_raw.accumulations[j]  # type: ignore[union-attr]
        e, d = dense_dose(base, j)
        nz = acc.dense(m.n_voxels).sum(axis=0) != 0
        sl = m.column(j)
        assert sl.stop - sl.start == int(nz.sum()) > 0
        assert np.array_equal(m.voxel[sl], np.flatnonzero(nz))
        assert np.array_equal(m.energy_mev[sl], e[nz])
        assert np.array_equal(dense[:, j], np.where(nz, d, 0.0))
        assert m.discarded_count[j] == 0 and m.discarded_fraction[j] == 0.0
    back = InfluenceMatrix.from_dense(dense, grid_shape=m.grid_shape, n_batches=B)
    assert np.array_equal(back.indptr, m.indptr) and np.array_equal(back.voxel, m.voxel)
    assert np.array_equal(back.dose_gy, m.dose_gy) and np.array_equal(back.to_dense(), dense)
    assert m.indptr.dtype == np.int64 and m.voxel.dtype == np.int64
    assert m.n_nonzero_batches.dtype == np.int32 and m.energy_mev.dtype == np.float64
    assert m.batch_energy_mev is not None and m.batch_energy_mev.shape == (B, m.nnz)


def small() -> InfluenceMatrix:
    d = np.zeros((12, 3))
    d[[1, 4, 7], 0] = (1.0, 2.0, 3.0)
    d[[0, 7], 2] = (5.0, 6.0)
    return InfluenceMatrix.from_dense(d, grid_shape=(2, 2, 3))


def _rep(**kw: Any) -> Callable[[InfluenceMatrix], InfluenceMatrix]:
    return lambda m: dataclasses.replace(m, **kw)


SPA2 = [
    ("indptr must be monotone", _rep(indptr=np.array([0, 3, 2, 5], dtype=np.int64))),
    ("indptr must start at 0 and end at nnz", _rep(indptr=np.array([0, 3, 3, 4], dtype=np.int64))),
    ("indptr must be a int64", _rep(indptr=np.array([0, 3, 3, 5], dtype=np.int32))),
    ("strictly increasing", _rep(voxel=np.array([1, 7, 4, 0, 7], dtype=np.int64))),
    ("strictly increasing", _rep(voxel=np.array([1, 4, 4, 0, 7], dtype=np.int64))),
    ("voxel indices must lie", _rep(voxel=np.array([1, 4, 12, 0, 7], dtype=np.int64))),
    ("dose_gy has an inconsistent length", _rep(dose_gy=np.ones(4))),
    ("dose_gy must be a float64", _rep(dose_gy=np.ones(5, dtype=np.float32))),
    ("n_nonzero_batches must be a int32", _rep(n_nonzero_batches=np.zeros(5, dtype=np.int64))),
    ("explicit zero", _rep(dose_gy=np.array([1.0, 0.0, 3.0, 5.0, 6.0]))),
    ("threshold_rel", _rep(threshold_rel=1.0)),
    ("labels must have length", _rep(labels=("a",))),
    ("discarded_count has an inconsistent length", _rep(discarded_count=np.zeros(2, np.int64))),
    ("batch_energy_mev must be present", _rep(batches="persisted")),
    ("discarded_fraction must be NaN where undefined", _rep(discarded_fraction=np.zeros(3))),
]


@pytest.mark.parametrize(("needle", "mutate"), SPA2)
def test_spa2_canonical_form_control(needle: str, mutate: Callable[..., Any]) -> None:
    ok = small()
    assert ok.nnz == 5 and ok.indptr.tolist() == [0, 3, 3, 5]  # an empty column is canonical
    with pytest.raises(ValueError, match=needle):
        mutate(ok)


def test_spa3_threshold_accounting_and_never_silent(base: Result) -> None:
    m0 = build(base)
    ig = np.array([b.in_grid_mev for b in base.beamlet_raw.balances])  # type: ignore[union-attr]
    n = m0.histories_per_beamlet
    assert np.allclose(m0.in_grid_energy_mev, ig / n, rtol=1e-12)
    prev = m0.nnz
    for tau in (1e-4, 1e-2, 0.1):
        m = build(base, tau)
        assert m.threshold_rel == tau
        assert m.nnz <= prev
        prev = m.nnz
        for j in range(4):
            s0, s = m0.column(j), m.column(j)
            cut = tau * m0.dose_gy[s0].max()
            drop = m0.dose_gy[s0] < cut
            assert np.array_equal(m.voxel[s], m0.voxel[s0][~drop])
            assert np.array_equal(m.dose_gy[s], m0.dose_gy[s0][~drop])
            assert m.dose_gy[s].min() >= cut
            assert m.discarded_count[j] == int(drop.sum())
            assert m.discarded_energy_mev[j] == pytest.approx(
                m0.energy_mev[s0][drop].sum(), rel=1e-12
            )
            assert m.discarded_var_gy2[j] == pytest.approx(
                (m0.dose_std_gy[s0][drop] ** 2).sum(), rel=1e-12
            )
            exp_max = m0.dose_gy[s0][drop].max() if drop.any() else 0.0
            assert m.discarded_max_dose_gy[j] == exp_max
            kept = m.energy_mev[s].sum()
            assert kept + m.discarded_energy_mev[j] == pytest.approx(
                m.in_grid_energy_mev[j], rel=1e-12
            )
            assert m.discarded_fraction_defined[j]
            assert m.discarded_fraction[j] == pytest.approx(
                m.discarded_energy_mev[j] / m.in_grid_energy_mev[j], rel=1e-12
            )
    assert build(base, 0.1).discarded_count.sum() > 0


def test_spa3_zero_deposition_column_rinf_z(zrun: Result) -> None:
    for tau in (0.0, 0.1):
        m = build(zrun, tau)
        assert m.n_beamlets == 2 and m.column(1).stop == m.column(1).start  # nnz = 0
        assert m.column(0).stop > m.column(0).start
        assert not m.discarded_fraction_defined[1] and np.isnan(m.discarded_fraction[1])
        assert m.discarded_count[1] == 0 and m.discarded_energy_mev[1] == 0.0
        assert m.discarded_max_dose_gy[1] == 0.0 and m.discarded_var_gy2[1] == 0.0
        assert m.discarded_fraction_defined[0] and not np.isnan(m.discarded_fraction[0])
        if tau == 0.0:
            assert m.discarded_fraction[0] == 0.0
        assert zrun.beamlet_raw.balances[1].in_grid_mev == 0.0  # type: ignore[union-attr]
        assert np.all(m.to_dense()[:, 1] == 0.0)
        assert m.indptr.tolist() == [0, m.nnz, m.nnz]


BAD_VECTORS: list[tuple[str, Callable[[int], Any]]] = [
    ("finite", lambda j: [1.0] * (j - 1) + [float("inf")]),
    ("finite", lambda j: [1.0] * (j - 1) + [float("-inf")]),
    ("finite", lambda j: [1.0] * (j - 1) + [float("nan")]),
    ("length", lambda j: [1.0] * (j + 1)),
    ("length", lambda j: [1.0] * (j - 1)),
    ("non-negative", lambda j: [1.0] * (j - 1) + [-1.0]),
    ("numeric", lambda j: [1.0] * (j - 1) + ["2.0"]),
    ("numeric", lambda j: np.array([1.0] * j, dtype=object)),
]


def test_spa4_matvec_rmatvec_plan_dose_identities(base: Result) -> None:
    m = build(base)
    d = m.to_dense()
    x = np.array([0.3, 1.0, 2.5, 0.0])
    y = np.linspace(-1.0, 1.0, m.n_voxels)
    assert np.allclose(m.matvec(x), d @ x, rtol=1e-12, atol=0)
    assert np.allclose(m.rmatvec(y), d.T @ y, rtol=1e-12, atol=0)
    assert np.allclose(m.plan_dose(x), d @ x, rtol=1e-12, atol=0)
    assert np.allclose(m.plan_dose([1, 2, 3, 4]), d @ np.arange(1.0, 5.0), rtol=1e-12, atol=0)
    assert np.allclose(m.plan_dose(), d @ m.weights, rtol=1e-12, atol=0)  # stored weights
    assert m.weights.tolist() == [1.5, 0.0, 2.0, 0.5] and m.weights_defined.all()


@pytest.mark.parametrize(("needle", "make"), BAD_VECTORS)
def test_spa4_and_unc4_every_refusal_separately(
    base: Result, needle: str, make: Callable[[int], Any]
) -> None:
    m = build(base)
    with pytest.raises(ValueError, match=needle):
        m.plan_dose(make(4))
    with pytest.raises(ValueError, match=needle):
        m.plan_uncertainty(make(4))


def test_spa4_undefined_stored_weights_refused(twin: Result) -> None:
    m = build(twin)
    assert not m.weights_defined.any()
    with pytest.raises(ValueError, match="undefined"):
        m.plan_dose()
    with pytest.raises(ValueError, match="undefined"):
        m.plan_uncertainty()
    assert m.plan_dose([1.0, 1.0, 1.0, 1.0]).shape == (m.n_voxels,)


def test_unc4_plan_uncertainty_is_the_independent_quadrature_sum(base: Result) -> None:
    m = build(base)
    s = np.zeros((m.n_voxels, 4))
    for j in range(4):
        sl = m.column(j)
        s[m.voxel[sl], j] = m.dose_std_gy[sl]
    x = np.array([0.3, 1.0, 2.5, 4.0])
    assert np.allclose(m.plan_uncertainty(x), np.sqrt((s**2) @ (x**2)), rtol=1e-12, atol=0)
    assert np.allclose(m.plan_uncertainty(), np.sqrt((s**2) @ (m.weights**2)), rtol=1e-12, atol=0)
    assert np.all(m.plan_uncertainty([0.0] * 4) == 0.0)


def test_unc1_std_recomputed_from_batch_values(base: Result) -> None:
    m = build(base)
    bv = m.batch_energy_mev
    assert bv is not None and m.batches == "persisted"
    mean = bv.mean(axis=0)
    std = np.sqrt(((bv - mean) ** 2).sum(axis=0) / (B * (B - 1)))
    assert np.allclose(m.energy_mev, mean, rtol=1e-9, atol=0)
    assert np.allclose(m.energy_std_mev, std, rtol=1e-9, atol=0)
    assert np.array_equal(m.n_nonzero_batches, (bv > 0).sum(axis=0))
    mass = base.grids[0].mass_g.reshape(-1)[m.voxel]
    assert np.allclose(m.dose_std_gy, m.energy_std_mev * MEV_PER_G_TO_GY / mass, rtol=1e-12)
    assert np.array_equal(m.sparse, m.defined & (m.n_nonzero_batches < 0.5 * B))
    np_m = build(base, persist=False)  # opt-out is recorded, not silent
    assert np_m.batch_energy_mev is None and np_m.batches == "not-persisted"
    assert np.array_equal(np_m.energy_std_mev, m.energy_std_mev)


def test_wgt1_in_memory_weights_do_not_enter_the_transport(base: Result, twin: Result) -> None:
    a, b = build(base), build(twin)
    for f in dataclasses.fields(InfluenceMatrix):
        if f.name in ("weights", "weights_defined"):
            continue
        va, vb = getattr(a, f.name), getattr(b, f.name)
        if isinstance(va, np.ndarray):
            assert np.array_equal(va, vb, equal_nan=True), f.name
        else:
            assert va == vb, f.name
    assert not np.array_equal(a.weights, b.weights)
    assert np.array_equal(base.grids[0].energy_mev, twin.grids[0].energy_mev)
    assert np.array_equal(base.grids[0].batch_energy_mev, twin.grids[0].batch_energy_mev)
    ba, bb = base.beamlet_raw.balances, twin.beamlet_raw.balances  # type: ignore[union-attr]
    assert ba == bb
    assert base.counters == twin.counters
    # the bundle part (the persisted arrays are identical, config_sha256 differs) is S5
    assert configio.config_sha256(base.effective_config.requested, None) != configio.config_sha256(
        twin.effective_config.requested, None
    )


def test_inf2b_composite_identity_lossless(base: Result) -> None:
    m = build(base)
    n = m.histories_per_beamlet
    comp = base.grids[0].energy_mev.reshape(-1)
    tot = np.zeros(m.n_voxels)
    for j in range(4):
        sl = m.column(j)
        tot[m.voxel[sl]] += (n[j] / n.sum()) * m.energy_mev[sl]
    assert np.allclose(tot, comp, rtol=1e-12, atol=0)
    assert comp.sum() == pytest.approx(((n / n.sum()) * m.in_grid_energy_mev).sum(), rel=1e-12)


def test_inf2b_composite_identity_under_a_threshold_with_unequal_n(unequal: Result) -> None:
    m = build(unequal, 1e-2)
    n = m.histories_per_beamlet
    assert n.tolist() == [100, 200, 100, 200]
    assert np.all(m.discarded_count >= 1), m.discarded_count  # A-5 item 4: never weakened
    assert np.all(m.discarded_energy_mev > 0.0), m.discarded_energy_mev
    kept = np.array([m.energy_mev[m.column(j)].sum() for j in range(4)])
    comp = unequal.grids[0].energy_mev.sum()
    lhs = ((n / n.sum()) * (kept + m.discarded_energy_mev)).sum()
    assert lhs == pytest.approx(comp, rel=1e-9)
    assert ((n / n.sum()) * kept).sum() < comp  # the dropped part is a real, non-trivial share


def _raw_from_quanta(q: Any, b: int, hpb: int = 1) -> Any:
    from ionmc.transport.tally import BeamletAccumulation, BeamletBalance, BeamletRaw

    q = np.asarray(q, dtype=np.int64)
    acc = BeamletAccumulation(0, np.arange(q.shape[1], dtype=np.int64), q)
    bal = BeamletBalance(0, b * hpb, {}, (), (), {})
    return BeamletRaw(np.zeros(1, np.int64), None, (bal,), (acc,), "g")


def test_spa1_wrapping_batch_sum_does_not_drop_a_cell() -> None:
    b = 5
    # every cell below 2**62 as the tally guarantees: four times 2**62 - 1 and 4 sum to 2**64
    cells = np.array([[(1 << 62) - 1]] * 4 + [[4]], dtype=np.int64)
    near = np.array([[(1 << 62) - 3]] * 5, dtype=np.int64)  # near capacity, sum does not wrap
    with np.errstate(over="ignore"):
        assert int(cells.sum()) == 0  # the int64 sum wraps to exactly zero
    for q in (cells, near):
        raw = _raw_from_quanta(q, b)
        m = InfluenceMatrix.from_accumulation(
            raw, grid_shape=(1, 1, 1), mass_g=np.ones(1), n_batches=b, weights=[1.0]
        )
        assert m.nnz == 1 and m.voxel.tolist() == [0]
        exact = math.fsum(float(x) * QUANTUM_MEV for x in q[:, 0]) / b
        assert m.energy_mev[0] == pytest.approx(exact, rel=1e-12)


@pytest.mark.parametrize("bad", [math.nan, math.inf, -math.inf, -1.0])
def test_spa4_stored_weights_validated_at_assembly_and_construction(bad: float) -> None:
    raw = _raw_from_quanta(np.ones((2, 1), dtype=np.int64), 2)
    with pytest.raises(ValueError, match="stored weight of beamlet 0"):
        InfluenceMatrix.from_accumulation(
            raw, grid_shape=(1, 1, 1), mass_g=np.ones(1), n_batches=2, weights=[bad]
        )
    m = small()
    ok = dataclasses.replace(m, weights=np.ones(3), weights_defined=np.ones(3, dtype=bool))
    w = np.ones(3)
    w[1] = bad
    with pytest.raises(ValueError, match="stored weight of beamlet 1"):
        dataclasses.replace(ok, weights=w)  # refused before plan_dose can see it
    # a masked (undefined) entry must carry exactly 0.0 (S5, Codex REVIEW-f2b4174f)
    d = np.array([True, False, True])
    with pytest.raises(ValueError, match="masked"):
        dataclasses.replace(ok, weights=w, weights_defined=d)
    w0 = np.ones(3)
    w0[1] = 0.0
    assert dataclasses.replace(ok, weights=w0, weights_defined=d).weights_defined.sum() == 2


def test_discarded_fraction_defined_must_be_finite_and_in_unit_interval() -> None:
    m = small()
    on = np.ones(3, dtype=bool)
    for bad in (math.inf, 1.5, -0.1):
        with pytest.raises(ValueError, match=r"within \[0, 1\]"):
            dataclasses.replace(
                m, discarded_fraction=np.full(3, bad), discarded_fraction_defined=on
            )
    good = dataclasses.replace(
        m, discarded_fraction=np.array([0.0, 1.0, 0.5]), discarded_fraction_defined=on
    )
    assert good.discarded_fraction_defined.all()
    assert not m.discarded_fraction_defined.any() and np.isnan(m.discarded_fraction).all()


# ---- from_loaded: public rehydration of a persisted bundle ------------------------------

_FIELDS = tuple(f.name for f in dataclasses.fields(InfluenceMatrix))


def _same(a: Any, b: Any, name: str) -> None:
    if isinstance(a, np.ndarray):
        assert isinstance(b, np.ndarray) and a.dtype == b.dtype and a.shape == b.shape, name
        assert a.tobytes() == b.tobytes(), name  # bitwise, NaN included
    else:
        assert a == b and type(a) is type(b), name


@pytest.mark.parametrize(
    ("tau", "persist"), [(0.0, True), (1e-2, True), (0.0, False), (1e-2, False)]
)
def test_from_loaded_equals_the_in_memory_matrix_bitwise(
    base: Result, tmp_path: Any, tau: float, persist: bool
) -> None:
    from ionmc import results

    cfg = dataclasses.replace(
        base.requested_config,
        influence=InfluenceOptions("dose", threshold_rel=tau, persist_batches=persist),
    )
    res = Simulation(cfg).run()
    results.save(res, tmp_path / "b")
    loaded = results.load(tmp_path / "b")
    got = InfluenceMatrix.from_loaded(loaded)
    want = build(res, tau, persist)
    for name in _FIELDS:
        _same(getattr(got, name), getattr(want, name), name)
    assert (got.batch_energy_mev is None) == (not persist)
    w = np.array([1.5, 0.25, 2.0, 0.5])[: want.n_beamlets]
    assert got.plan_dose(w).tobytes() == want.plan_dose(w).tobytes()
    assert got.plan_uncertainty(w).tobytes() == want.plan_uncertainty(w).tobytes()
    # zero-copy: the arrays are the loaded (read-only) arrays themselves
    assert got.voxel is loaded.arrays["influence__voxel"]


def test_from_loaded_refuses_a_bundle_without_influence(base: Result, tmp_path: Any) -> None:
    from ionmc import results
    from ionmc.errors import UnsupportedCombinationError

    res = Simulation(dataclasses.replace(base.requested_config, influence=None)).run()
    results.save(res, tmp_path / "t")
    with pytest.raises(UnsupportedCombinationError, match="kind"):
        InfluenceMatrix.from_loaded(results.load(tmp_path / "t"))
