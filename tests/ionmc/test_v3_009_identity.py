"""V3-009 S3b: the stopping identity block of an ion + nuclear run (default id resolves to v2) and
the ion + nuclear row widths of the beamlet allocation estimate.  Not a clinical claim."""

from __future__ import annotations

import copy
import dataclasses
import importlib.util
import sys
from pathlib import Path
from typing import Any

import pytest

from ionmc import config as cfg
from ionmc.errors import UnsupportedCombinationError as ConfigError
from ionmc.physics.stopping_selection import validate_identity_block
from ionmc.sources import Beamlet, BeamletSet
from ionmc.species import fragment_species, species_by_name
from ionmc.transport import reference as ref
from ionmc.transport.run import channel_columns
from ionmc.transport.tally import N_FIXED_TALLIES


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
V1, V2 = "bethe-ionmc-v1", "bethe-ionmc-v2"


@pytest.fixture(scope="module")
def world() -> Any:
    return W.World3b()


@pytest.fixture(autouse=True)
def _patched(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    world.patch(monkeypatch)


def _mk(proj: str = "carbon12", **kw: Any) -> cfg.SimulationConfig:
    c = W.make_config(proj, **kw)
    return dataclasses.replace(c, physics=dataclasses.replace(c.physics, stopping_model=V1))


def _block(**kw: Any) -> dict[str, Any]:
    c = _mk(**kw)
    return cfg.validate(c).stopping_identity()


def test_ion_nuclear_default_block_validates_and_tampering_fails() -> None:
    b = _block()
    assert (b["model_id_requested"], b["model_id_effective"]) == (V1, V2)
    assert {s.name for s in fragment_species()} & set(b["species_transported"])
    validate_identity_block(b)
    only_primary = copy.deepcopy(b) | {"species_transported": ["carbon12"]}
    for bad in (
        only_primary,
        b | {"model_id_requested": "bethe-ionmc-v1+ls-eff"},
        b | {"model_id_effective": "bethe-ionmc-v1+ls-eff"},
        b | {"model_id_requested": V2, "model_id_effective": V1},
    ):
        with pytest.raises(ValueError, match="differs"):
            validate_identity_block(bad)


def test_alpha_ion_nuclear_default_block() -> None:
    b = _block(proj="alpha", e_per_u=100.0)
    assert (b["model_id_requested"], b["model_id_effective"]) == (V1, V2)
    assert "helium3" in b["species_transported"]
    validate_identity_block(b)
    with pytest.raises(ValueError, match="differs"):
        validate_identity_block(b | {"species_transported": ["alpha"]})


def test_z1_ls_noop_still_passes_and_proton_v2_fails() -> None:
    p = _mk("proton", e_per_u=100.0, nuclear=False)
    b = cfg.validate(p).stopping_identity()
    validate_identity_block(b)
    ls = b | {"model_id_requested": "bethe-ionmc-v1+ls-eff", "model_id_effective": V1}
    validate_identity_block(ls)
    with pytest.raises(ValueError, match="differs"):
        validate_identity_block(b | {"model_id_requested": V1, "model_id_effective": V2})


def _beamlet_cfg(**run: Any) -> cfg.SimulationConfig:
    c = _mk(n=8)
    sp = species_by_name("carbon12").projectile
    bl = Beamlet((0.0, 0.0, -5.0), (0.0, 0.0, 1.0), 200.0 * sp.a, n_histories=8)
    return dataclasses.replace(
        c,
        source=BeamletSet(sp, (bl, dataclasses.replace(bl, n_histories=8))),
        run=dataclasses.replace(c.run, n_histories=16, **run),
    )


def test_beamlet_allocation_widths_match_reference_rows() -> None:
    c = _beamlet_cfg()
    try:
        eff = cfg.validate(c)
    except ConfigError as e:  # pragma: no cover - the contract refuses ion beamlets
        pytest.skip(f"ion beamlets refused by the contract: {e}")
    assert eff.ion_nuclear is not None
    r = ref._Reference(eff)
    n_g = len(eff.requested.scoring)
    w_t_ref = N_FIXED_TALLIES + 2 * n_g + channel_columns(eff) + len(r.ntally_names)
    w_c_ref = len(r.counter_names)
    off = [int(x) for x in c.source.offsets()]
    terms = cfg.allocation_terms(
        "python", c.run.n_batches, 6 * 6 * 5, 1, eff, c.run.n_histories,
        c.run.chunk_histories, 0, 2, off,
    )  # fmt: skip
    n = c.run.n_histories
    assert terms["tally_rows"] == 8 * n * w_t_ref
    assert terms["counter_rows"] == 4 * n * w_c_ref
    est = cfg.allocation_estimate(
        "python", c.run.n_batches, 6 * 6 * 5, 1, eff, n, c.run.chunk_histories, 0, 2, off
    )
    assert est == sum(terms.values())
    old = est - 8 * n * 21 - 4 * n * 8  # the undercounted estimate (W_t = 8, W_c = 11)
    assert old < est
    with pytest.raises(ConfigError):
        cfg.validate(_beamlet_cfg(memory_budget_bytes=old))
    below = _beamlet_cfg(memory_budget_bytes=est - 1)
    with pytest.raises(ConfigError):
        cfg.validate(below)
    cfg.validate(_beamlet_cfg(memory_budget_bytes=est))
