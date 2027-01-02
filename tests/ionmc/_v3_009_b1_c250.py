"""Shared synthetic C250 fixture of the V3-009 B1 phase-5 CI tests (synthetic world only).  Not a
clinical claim."""

from __future__ import annotations

import dataclasses
import importlib.util
import sys
from pathlib import Path
from typing import Any

import pytest

from ionmc import config as cfg
from ionmc.scoring import ScoringGrid, TallyRequest, z_slice_fluence_request
from ionmc.sources import PencilBeamSource
from ionmc.species import species_by_name

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parents[1] / "validation" / "scripts" / "nuclear"


def load(name: str, path: Path) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


PIN = load("v3009_pyref_pin", HERE / "_v3_009_pyref_pin.py")
W = PIN.world_module()


def c250(mp: pytest.MonkeyPatch, n: int = 8, n_batches: int = 4, seed: int = 11,
         trace: int = 8, diag: bool = True) -> Any:  # fmt: skip
    """12C 250 MeV/u, grids idd / flu / lat and per-Z fluence tallies (the campaign names)."""
    W.get_world().patch(mp)
    c = W.make_config(proj="carbon12", e_per_u=250.0, n=n, multiple_scattering=True, seed=seed)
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
    run = dataclasses.replace(c.run, n_batches=n_batches)
    d = (
        cfg.DiagnosticsOptions(track_end_positions=True, escape_records=True, trace_histories=trace)
        if diag
        else cfg.DiagnosticsOptions()
    )
    c = dataclasses.replace(
        c, source=src, scoring=grids, tallies=tuple(tallies), run=run, diagnostics=d
    )
    return cfg.validate(c)
