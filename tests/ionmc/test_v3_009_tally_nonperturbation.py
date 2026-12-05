"""V3-009 S7a precondition: the main-run tallies do not perturb the transport.  Same seed, with
and without scoring tallies (dose, LET, per-Z fluence): dose/energy balance, counters and the
nuclear tallies are bitwise identical.  Synthetic table.  Not a clinical claim."""

from __future__ import annotations

import dataclasses
import importlib.util
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc import config as cfg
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


def _run(proj: str, e: float, n: int, with_tallies: bool, mp: pytest.MonkeyPatch) -> Any:
    W.get_world().patch(mp)
    c = W.make_config(proj, e, n=n, depth_mm=60.0, seed=20905001)
    c = dataclasses.replace(c, run=dataclasses.replace(c.run, n_batches=2))
    if with_tallies:
        p = species_by_name(proj).projectile
        reqs = [TallyRequest("dose", "dose", "dose"), TallyRequest("lt", "dose", "let_t"),
                TallyRequest("ld", "dose", "let_d"),
                TallyRequest("le", "dose", "let_d_eps")]  # fmt: skip
        reqs += [z_slice_fluence_request(f"f{z}", "dose", z, p, "all") for z in (1, 2)]
        c = dataclasses.replace(c, tallies=tuple(reqs))
    return ref.run_reference(cfg.validate(c))


@pytest.mark.parametrize(("proj", "e", "n"), [("carbon12", 200.0, 20), ("oxygen16", 400.0, 20)])
def test_tallies_do_not_perturb_transport(
    proj: str, e: float, n: int, monkeypatch: pytest.MonkeyPatch
) -> None:
    a = _run(proj, e, n, False, monkeypatch)
    b = _run(proj, e, n, True, monkeypatch)
    assert list(a.counters) == list(b.counters)
    assert {k: int(v) for k, v in a.counters.items()} == {k: int(v) for k, v in b.counters.items()}
    assert set(a.tallies) == set(b.tallies)
    for k in a.tallies:
        assert np.array_equal(np.asarray(a.tallies[k]), np.asarray(b.tallies[k])), k
    assert len(a.edep_mev) == len(b.edep_mev) >= 1
    assert np.array_equal(np.asarray(a.edep_mev[0]), np.asarray(b.edep_mev[0]))
    assert a.outside_mev == b.outside_mev
