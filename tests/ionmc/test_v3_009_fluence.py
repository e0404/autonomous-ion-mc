"""V3-009 S6a: species fluence of an ion + nuclear pencil run (per-request 0040 channels, Z-slice
expansion), tally guard, memory twin.  Synthetic table (no data dependency).  Not a clinical
claim."""

from __future__ import annotations

import dataclasses
import importlib.util
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc import config as cfg
from ionmc.errors import UnsupportedCombinationError
from ionmc.scoring import TallyRequest, z_slice_fluence_request
from ionmc.species import species_by_name
from ionmc.transport import reference as ref


def _load() -> Any:
    if "v3009_world" in sys.modules:
        return sys.modules["v3009_world"]
    p = Path(__file__).resolve().parent / "_v3_009_world.py"
    spec = importlib.util.spec_from_file_location("v3009_world", p)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_world"] = mod
    spec.loader.exec_module(mod)
    return mod


W = _load()


@pytest.fixture(scope="module")
def world() -> Any:
    return W.World3b()


C12 = species_by_name("carbon12").projectile


def _config(
    world: Any, mp: pytest.MonkeyPatch, tallies: tuple[TallyRequest, ...], **run: Any
) -> Any:
    world.patch(mp)
    c = W.make_config("carbon12", 200.0, n=8)
    return dataclasses.replace(
        c, tallies=tallies, run=dataclasses.replace(c.run, **run) if run else c.run
    )


def test_species_fluence_request_expands_z_slice() -> None:
    r = z_slice_fluence_request("f2", "dose", 2, C12, "secondary")
    assert r.species == ("helium3", "alpha") and r.generation == "secondary"
    r1 = z_slice_fluence_request("f1", "dose", 1, C12)
    assert r1.species == ("proton", "deuteron", "triton")
    rp = z_slice_fluence_request("f6", "dose", 6, C12, "primary")
    assert rp.species == ("carbon12",)
    with pytest.raises(UnsupportedCombinationError):
        z_slice_fluence_request("f7", "dose", 7, C12)  # no Z = 7 species from 12C
    assert z_slice_fluence_request("f6s", "dose", 6, C12, "secondary").species == (
        "carbon10", "carbon11")  # fmt: skip


def test_species_fluence_sums_to_total_fluence(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    slices = tuple(z_slice_fluence_request(f"z{z}", "dose", z, C12, "all") for z in range(1, 7))
    tal = (TallyRequest("flu", "dose", "fluence"), *slices)
    eff = cfg.validate(_config(world, monkeypatch, tal))
    raw = ref.run_reference(eff)
    assert raw.channels is not None and raw.channels.path_bound_exceeded == 0
    plan = eff.channels
    q = {x.name: x for x in plan.quantities}
    scale = {i: float(2.0**-c.k) for i, c in enumerate(plan.channels)}
    acc = raw.channels.acc.sum(axis=0).astype(np.float64)

    def vec(name: str) -> np.ndarray:
        i = q[name].numerator
        c = plan.channels[i]
        return acc[c.offset : c.offset + c.size] * scale[i]

    total = vec("flu")
    parts = sum(vec(f"z{z}") for z in range(1, 7))
    assert total.sum() > 0.0
    assert np.max(np.abs(total - parts)) <= 1e-12 * total.max()


def test_memory_tight_budget_twin(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    tal = (TallyRequest("flu", "dose", "fluence"),)
    eff = cfg.validate(_config(world, monkeypatch, tal))
    new = eff.channels.memory_bytes
    from ionmc.transport.tally import ION_NUCLEAR_TALLY_NAMES, N_FIXED_TALLIES, NUCLEAR_TALLY_NAMES

    cols = (
        N_FIXED_TALLIES + 2 * len(eff.requested.scoring) + eff.channels.n_residual
        + len(NUCLEAR_TALLY_NAMES) + len(ION_NUCLEAR_TALLY_NAMES)
    )  # fmt: skip
    new += int(eff.run.n_histories) * 8 * cols  # + per-history rows [2026-12-02, V3-009 S6b]
    assert new > eff.channels.memory_bytes
    g = eff.requested.scoring
    n_vox = sum(x.n_voxels for x in g)
    old = new - eff.run.n_batches * n_vox * 8 * 16 * eff.run.cpu_workers  # without the 16 planes
    assert old < new
    for budget, ok in ((old, False), (new - 1, False), (new, True)):
        c = _config(world, monkeypatch, tal, memory_budget_bytes=budget)
        if ok:
            cfg.validate(c)
        else:
            with pytest.raises(UnsupportedCombinationError):
                cfg.validate(c)


def test_let_lookup_refused_dose_fluence_accepted(
    world: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    cfg.validate(_config(world, monkeypatch, (TallyRequest("d", "dose", "dose"),)))
    cfg.validate(_config(world, monkeypatch, (TallyRequest("l", "dose", "let_d"),)))
    # [2026-12-02, V3-009 S6b] LET is accepted; the spectrum stays refused
    spec = TallyRequest("s", "dose", "fluence_spectrum", energy_edges_mev_per_u=(1.0, 100.0))
    with pytest.raises(UnsupportedCombinationError, match="ion-nuclear-spectrum-unsupported"):
        cfg.validate(_config(world, monkeypatch, (spec,)))
