"""Shared synthetic world of the V3-009 S3b tests: an in-memory qualified ion table that tabulates
EVERY Z >= 2 registered species (so fragments re-interact), synthetic target masses and a config
builder.  Fixtures only, no physics results.  Not a clinical claim."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from typing import Any

from ionmc import config as cfg
from ionmc.geometry import BoxPhantom
from ionmc.materials import WATER, Material
from ionmc.nuclear import ion_events as IE
from ionmc.nuclear.ion_tables import NuclearIonTable
from ionmc.sources import PencilBeamSource
from ionmc.species import REGISTRY, species_by_name

TABLE_ID = "synthetic-ion-s3b"


def _fixture() -> Any:
    if "s3a_fixture" in sys.modules:
        return sys.modules["s3a_fixture"]
    path = Path(__file__).resolve().parents[2] / "validation/results/nuclear/v3-009/s3a_fixture.py"
    spec = importlib.util.spec_from_file_location("s3a_fixture", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["s3a_fixture"] = mod
    spec.loader.exec_module(mod)
    return mod


fx = _fixture()
PROJ_ALL = [
    (s.projectile.z, s.projectile.a)
    for s in REGISTRY
    if s.projectile is not None and s.projectile.z >= 2
]


class World3b:
    """Synthetic table over all Z >= 2 species; ``targets`` use the synthetic AME."""

    def __init__(self) -> None:
        self.ame = fx._synthetic_ame()
        opts = fx.B.IonBuildOptions(n_grid=5, z1_n_grid=4, require_closure=False, calibrated=())
        arrays, meta = fx.B.build_ion_arrays(PROJ_ALL, fx.ic.ELEMENTS, opts, self.ame, {})
        info = {
            "table_id": TABLE_ID,
            "projectiles": [list(p) for p in PROJ_ALL],
            "elements": [{"symbol": s, "z": z, "a": a} for s, z, a in fx.ic.ELEMENTS],
            "kinematics": {
                "sigma0_mev_c": fx.ion_xs.SIGMA0_MEV_C,
                "sigma_d_mev_c": fx.ion_xs.SIGMA_D_MEV_C,
                "parallel_shift_mev_c": fx.ion_xs.PARALLEL_SHIFT_MEV_C,
                "redraw_max": 16,
            },
            "kappa_z1": fx.ion_xs.KAPPA_Z1,
        }
        self.table = NuclearIonTable(info, arrays, Path("synthetic"))
        self.targets = {
            sym: IE.TargetNuclide(z, a, fx.nuclear_mass_mev(self.ame, z, a))
            for sym, (z, a) in fx.ELEMENT_NUCLIDE.items()
        }

    def mass(self, z: int, a: int) -> float:
        return float(fx.nuclear_mass_mev(self.ame, z, a))

    def patch(self, monkeypatch: Any) -> str:
        t = self.table
        monkeypatch.setattr(
            NuclearIonTable, "load", classmethod(lambda cls, tid, cache_dir=None, **_kw: t)
        )
        monkeypatch.setattr(cfg, "_ion_targets", lambda table: self.targets)
        return TABLE_ID


_WORLD: list[World3b] = []


def get_world() -> World3b:
    """The module-level shared synthetic world (built once per process)."""
    if not _WORLD:
        _WORLD.append(World3b())
    return _WORLD[0]


def make_config(
    proj: str = "carbon12",
    e_per_u: float = 200.0,
    n: int = 8,
    *,
    material: Material = WATER,
    depth_mm: float = 50.0,
    seed: int = 11,
    nuclear: bool = True,
    **physics: Any,
) -> cfg.SimulationConfig:
    sp = species_by_name(proj).projectile
    assert sp is not None
    from ionmc.scoring import ScoringGrid

    kw: dict[str, Any] = {"multiple_scattering": False, "straggling": True}
    kw.update(physics)
    return cfg.SimulationConfig(
        PencilBeamSource(sp, (0.0, 0.0, -5.0), (0.0, 0.0, 1.0), e_per_u * sp.a),
        BoxPhantom((-30.0, -30.0, 0.0), (60.0, 60.0, depth_mm), material),
        (ScoringGrid((-30.0, -30.0, 0.0), (10.0, 10.0, 10.0), (6, 6, int(depth_mm // 10))),),
        cfg.PhysicsOptions(
            nuclear=nuclear,
            nuclear_table_id=TABLE_ID if nuclear else None,
            # A-7: ion + nuclear needs v3 (an explicit v2 is refused); nuclear off keeps v2 (LET-3)
            stopping_model="bethe-ionmc-v3" if nuclear else "bethe-ionmc-v2",
            **kw,
        ),
        cfg.RunOptions("python", "float64", seed, n, n_batches=4, cpu_workers=1),
        cfg.DiagnosticsOptions(),
    )
