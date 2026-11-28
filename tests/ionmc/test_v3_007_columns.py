"""Row INF-4 (diagnostic column API ``Simulation.influence_columns``, plan section B.10, amendments
A-3 item 1, A-4 items 1 and 4, A-5 items 2 and 4) and the context-reuse part of REUSE-1 for the
API. Fixed small seeds, not evidence. Not a clinical claim."""

from __future__ import annotations

import copy
import dataclasses
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))

from test_v3_007_reference import POS, rinf  # noqa: E402

import ionmc.results as results_mod  # noqa: E402
import ionmc.transport.warp_driver as wd  # noqa: E402
from ionmc.config import (  # noqa: E402
    DiagnosticsOptions,
    InfluenceOptions,
    RunOptions,
    SimulationConfig,
)
from ionmc.errors import TransportLimitError, UnsupportedCombinationError  # noqa: E402
from ionmc.influence import InfluenceMatrix  # noqa: E402
from ionmc.physics.projectiles import PROTON  # noqa: E402
from ionmc.simulation import (  # noqa: E402
    COLUMNS_HONOURED_CONFIG,
    COLUMNS_HONOURED_DIAGNOSTICS,
    COLUMNS_HONOURED_RUN,
    ColumnSet,
    Result,
    Simulation,
    _columns_refusals,
)
from ionmc.sources import Beamlet, BeamletSet, PencilBeamSource  # noqa: E402
from ionmc.transport.tables import TransportTables  # noqa: E402

LOW = (20.0, 24.0, 28.0, 32.0)


def cfg(
    tau: float,
    n: tuple[int, ...] = (100, 200, 100, 200),
    energies: tuple[float, ...] = (70.0, 90.0, 110.0, 130.0),
    **kw: Any,
) -> SimulationConfig:
    """R-INF CI variant with the unequal n_j of the PER-4 / INF-4 discard control."""
    c = rinf(n=100, influence=InfluenceOptions("dose", threshold_rel=tau, **kw))
    bs = tuple(
        Beamlet((x, y, -5.0), (0.0, 0.0, 1.0), e, 0.5, 3.0, nj)
        for (x, y), e, nj in zip(POS, energies, n, strict=True)
    )
    return dataclasses.replace(c, source=BeamletSet(PROTON, bs))


def low(tau: float = 0.0, n: int = 100, **kw: Any) -> SimulationConfig:
    return rinf(n=n, energies=LOW, influence=InfluenceOptions("dose", threshold_rel=tau, **kw))


def matrix_of(r: Result) -> InfluenceMatrix:
    return results_mod._influence_matrix(r)


def assert_columns_equal(cs: ColumnSet, r: Result) -> None:
    """Every ColumnSet field of the named beamlets is bitwise the full run's."""
    full, raw = matrix_of(r), r.beamlet_raw
    assert raw is not None and isinstance(r.requested_config.source, BeamletSet)
    m = cs.influence
    offs = r.requested_config.source.offsets()
    assert np.array_equal(cs.offsets, offs[list(cs.beamlet_ids)])
    assert m.threshold_rel == full.threshold_rel and m.n_batches == full.n_batches
    assert m.grid_name == full.grid_name and m.grid_shape == full.grid_shape
    for k, j in enumerate(cs.beamlet_ids):
        a, b = m.column(k), full.column(j)
        for name in (
            "voxel", "energy_mev", "energy_std_mev", "dose_gy", "dose_std_gy",
            "n_nonzero_batches", "defined", "sparse",
        ):  # fmt: skip
            assert np.array_equal(getattr(m, name)[a], getattr(full, name)[b]), (name, j)
        assert m.batch_energy_mev is not None and full.batch_energy_mev is not None
        assert np.array_equal(m.batch_energy_mev[:, a], full.batch_energy_mev[:, b]), j
        assert m.indptr[k + 1] - m.indptr[k] == full.indptr[j + 1] - full.indptr[j]  # nnz
        for name in (
            "discarded_energy_mev", "discarded_count", "discarded_max_dose_gy",
            "discarded_var_gy2", "in_grid_energy_mev", "histories_per_beamlet", "weights",
            "weights_defined", "discarded_fraction_defined",
        ):  # fmt: skip
            assert getattr(m, name)[k] == getattr(full, name)[j], (name, j)
        fa, fb = m.discarded_fraction[k], full.discarded_fraction[j]
        assert (np.isnan(fa) and np.isnan(fb)) or fa == fb
        assert m.labels[k] == full.labels[j]
        assert cs.balances[k] == raw.balances[j]  # per-beamlet balance, original id
        assert cs.balances[k].beamlet_id == j
    total = {k: sum(b.counters[k] for b in cs.balances) for k in cs.balances[0].counters}
    assert cs.counters.as_dict() == total and not cs.counters.any_nonzero


# ---- INF-4: bitwise column independence at both thresholds ------------------------------------


@pytest.mark.parametrize("tau", [0.0, 1e-2])
def test_inf4_named_beamlets_are_bitwise_the_full_runs(tau: float) -> None:
    """tau = 1e-2 on the R-INF energies (every beamlet discards, asserted below: A-5 item 4);
    tau = 0 on the cheap low-energy variant."""
    sim = Simulation(cfg(tau) if tau else cfg(tau, energies=LOW))
    full = sim.run()
    if tau:
        fm = matrix_of(full)
        assert np.all(fm.discarded_count >= 1), fm.discarded_count
        assert np.all(fm.discarded_energy_mev > 0.0), fm.discarded_energy_mev
    for ids in ([2], [0, 3]):
        cs = sim.influence_columns(ids)
        assert isinstance(cs, ColumnSet) and cs.beamlet_ids == tuple(ids)
        assert_columns_equal(cs, full)
    # a different order and a reused Simulation object are the same columns
    assert_columns_equal(sim.influence_columns([3, 1]), full)


def test_inf4_a_columnset_is_not_a_result_and_cannot_be_saved(tmp_path: Path) -> None:
    sim = Simulation(low())
    cs = sim.influence_columns([1])
    assert not isinstance(cs, Result)
    for name in ("grids", "diagnostics", "energy_balance", "channel_raw", "beamlet_raw"):
        assert not hasattr(cs, name)
    with pytest.raises(TypeError):
        results_mod.save(cs, tmp_path / "b")  # type: ignore[arg-type]
    assert not (tmp_path / "b").exists()


@pytest.mark.parametrize("bad", [[], [1, 1], [4], [-1], [0.5], ["a"], [True], [None]])
def test_inf4_invalid_subsets_are_refused(bad: list[Any]) -> None:
    sim = Simulation(low(n=8))
    with pytest.raises(UnsupportedCombinationError):
        sim.influence_columns(bad)


# ---- INF-4 capability controls (A-4 item 1) -----------------------------------------------------

REFUSED = {
    "SimulationConfig": {"tallies", "lookups"},
    "RunOptions": {"allow_invalid_result"},
    "DiagnosticsOptions": {"track_end_positions", "escape_records", "trace_histories"},
}


def test_inf4_pencil_source_and_missing_influence_are_refused() -> None:
    c = rinf(n=8, energies=LOW, influence=None)
    pencil = dataclasses.replace(
        c,
        source=PencilBeamSource(PROTON, (0.0, 0.0, -5.0), (0.0, 0.0, 1.0), 70.0, 0.5, 3.0),
        run=dataclasses.replace(c.run, n_histories=8),
    )
    with pytest.raises(UnsupportedCombinationError, match="BeamletSet"):
        Simulation(pencil).influence_columns([0])
    with pytest.raises(UnsupportedCombinationError, match="InfluenceOptions"):
        Simulation(c).influence_columns([0])


def test_inf4_allowlist_covers_every_config_field() -> None:
    """A field added to a config dataclass that is neither honoured nor refused fails here."""
    for cls, honoured, key in (
        (SimulationConfig, COLUMNS_HONOURED_CONFIG, "SimulationConfig"),
        (RunOptions, COLUMNS_HONOURED_RUN, "RunOptions"),
        (DiagnosticsOptions, COLUMNS_HONOURED_DIAGNOSTICS, "DiagnosticsOptions"),
    ):
        names = {f.name for f in dataclasses.fields(cls)}
        assert names == set(honoured) | REFUSED[key], (key, names ^ (set(honoured) | REFUSED[key]))
        assert not set(honoured) & REFUSED[key]


@pytest.mark.parametrize(
    "diag",
    [
        DiagnosticsOptions(trace_histories=2),
        DiagnosticsOptions(track_end_positions=True),
        DiagnosticsOptions(escape_records=True),
    ],
)
def test_inf4_each_diagnostic_field_is_refused(diag: DiagnosticsOptions) -> None:
    """Every DiagnosticsOptions field: refused by ``validate`` together with InfluenceOptions
    (plan B.7, S1 clarification note) AND, independently, by the columns refusal list (so a
    diagnostic that validate admitted could never reach the API). ``Simulation.config`` cannot
    be reassigned to bypass validate (``test_inf4_config_reassignment_is_refused``)."""
    c = dataclasses.replace(low(n=8), diagnostics=diag)
    with pytest.raises(UnsupportedCombinationError):
        Simulation(c)
    assert any("DiagnosticsOptions." in why for why in _columns_refusals(c))


@pytest.mark.parametrize("field", ["tallies", "lookups"])
def test_inf4_tally_and_lookup_requests_are_refused(field: str) -> None:
    """A nonempty tally or lookup request is outside the honoured allowlist of the columns API
    (independently of validate, which refuses tallies and lookups with InfluenceOptions)."""
    c = copy.copy(low(n=8))
    object.__setattr__(c, field, ("requested",))  # a nonempty request, never validated
    assert any(f"SimulationConfig.{field}" in why for why in _columns_refusals(c))


def test_inf4_a_later_added_field_is_refused() -> None:
    """Control for the enumeration: a new diagnostic field (a subclass here) that is set and not
    in the honoured allowlist is refused without any code naming it."""

    @dataclasses.dataclass(frozen=True)
    class Future(DiagnosticsOptions):
        future_diagnostic: bool = False

    base = low(n=8)
    sim = Simulation(dataclasses.replace(base, diagnostics=Future(future_diagnostic=True)))
    with pytest.raises(UnsupportedCombinationError, match="future_diagnostic"):
        sim.influence_columns([0])  # validate knows nothing of the field; the API refuses it
    sim = Simulation(dataclasses.replace(base, diagnostics=Future()))  # default: accepted
    assert sim.influence_columns([0]).beamlet_ids == (0,)


def test_inf4_config_reassignment_is_refused() -> None:
    """Codex REVIEW-14ca14e1: the columns are built from the configuration the run was validated
    with (``effective.requested``), never from the mutable ``Simulation.config``. Reassigning
    ``config`` to another, otherwise admissible configuration (different energies, same offsets
    and grid) is refused before any transport; restoring the validated object works again and
    gives the full run's columns."""
    base = low()
    sim = Simulation(base)
    full = sim.run()
    other = dataclasses.replace(
        base,
        source=BeamletSet(
            PROTON,
            tuple(dataclasses.replace(b, kinetic_energy_mev=b.kinetic_energy_mev + 5.0)
                  for b in base.source.beamlets),  # type: ignore[union-attr]
        ),
    )  # fmt: skip
    assert Simulation(other).effective is not None  # admissible on its own
    sim.config = other
    with pytest.raises(UnsupportedCombinationError, match="reassigned"):
        sim.influence_columns([0])
    sim.config = base
    assert_columns_equal(sim.influence_columns([0, 3]), full)


def test_inf4_allow_invalid_result_is_refused() -> None:
    c = low(n=8)
    c = dataclasses.replace(c, run=dataclasses.replace(c.run, allow_invalid_result=True))
    with pytest.raises(UnsupportedCombinationError, match="allow_invalid_result"):
        Simulation(c).influence_columns([0])


# ---- INF-4 forced truncation (A-5 item 2) -------------------------------------------------------


def test_inf4_a_truncated_beamlet_raises_and_returns_nothing() -> None:
    c = low(n=8)
    t = dataclasses.replace(c, run=dataclasses.replace(c.run, max_steps=2))
    with pytest.raises(TransportLimitError) as ei:
        Simulation(t).influence_columns([1])
    assert ei.value.result is None
    # the same configuration through run() with allow_invalid_result yields an invalid Result
    ok = dataclasses.replace(t, run=dataclasses.replace(t.run, allow_invalid_result=True))
    res = Simulation(ok).run()
    assert res.valid is False and res.counters.any_nonzero
    with pytest.raises(TransportLimitError):
        Simulation(t).run()  # existing behaviour without the flag
    # the untruncated configuration is accepted (the limit is what raised, not the subset)
    assert Simulation(c).influence_columns([1]).counters.any_nonzero is False


# ---- REUSE-1 for the API (warp-cpu) -------------------------------------------------------------


def test_reuse1_influence_columns_reuse_the_device_context(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    c = low(n=8, group_size=2)
    c = dataclasses.replace(c, run=dataclasses.replace(c.run, backend="warp-cpu"))
    sim = Simulation(c)
    full = sim.run()
    calls = {"to_warp": 0, "load_kernel": 0}
    o_to, o_load = TransportTables.to_warp, wd.load_kernel

    def to_warp(self: Any, *a: Any, **k: Any) -> Any:
        calls["to_warp"] += 1
        return o_to(self, *a, **k)

    def load_kernel(*a: Any, **k: Any) -> Any:
        calls["load_kernel"] += 1
        return o_load(*a, **k)

    monkeypatch.setattr(TransportTables, "to_warp", to_warp)
    monkeypatch.setattr(wd, "load_kernel", load_kernel)
    stats = dict(wd.CONTEXT_STATS)
    first = sim.influence_columns([2])
    second = sim.influence_columns([0, 3])
    assert dict(wd.CONTEXT_STATS) == stats and calls == {"to_warp": 0, "load_kernel": 0}
    assert_columns_equal(first, full)
    assert_columns_equal(second, full)
