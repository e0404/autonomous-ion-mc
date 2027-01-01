"""V3-009 A-17, second dated correction (8)(b): ``evidence_class`` of the ion + nuclear setup
follows the physical definition of the geometry materials and voxel densities, not the material
name. Synthetic in-memory qualified table, no transport.  Not a clinical claim."""

from __future__ import annotations

import dataclasses
import importlib.util
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc import config as cfg
from ionmc.geometry import BoxPhantom, VoxelGeometry
from ionmc.materials import WATER, Material, fractions_from_atom_counts, water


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


@pytest.fixture(autouse=True)
def _patched(world: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    world.patch(monkeypatch)


def _voxels(override: float) -> VoxelGeometry:
    """The box of ``make_config`` as 2 voxels, the second one with density ``override``."""
    return VoxelGeometry(
        origin_mm=(-30.0, -30.0, 0.0),
        spacing_mm=(60.0, 60.0, 25.0),
        shape=(1, 1, 2),
        materials=(WATER,),
        material_index=np.zeros((1, 1, 2), dtype=np.int32),
        density_g_cm3=np.array([[[1.0, override]]]),
    )


def _box(material: Material) -> VoxelGeometry:
    return BoxPhantom((-30.0, -30.0, 0.0), (60.0, 60.0, 50.0), material).to_geometry()


CASES = {
    "c1h2-named-water": (
        _box(
            dataclasses.replace(
                WATER,
                mass_fractions=fractions_from_atom_counts({"C": 1, "H": 2}),
                density_g_cm3=0.94,
            )
        ),
        "theory-only",
    ),
    "water-other-density": (_box(dataclasses.replace(WATER, density_g_cm3=1.1)), "theory-only"),
    "water-75-ev": (_box(water(75.0)), "theory-only"),
    "one-overridden-voxel": (_voxels(1.2), "theory-only"),
    "builtin-water": (_box(WATER), "evidence"),
    "other-name": (_box(dataclasses.replace(WATER, name="liquid_water")), "evidence"),
    "override-exactly-one": (_voxels(1.0), "evidence"),
}


@pytest.mark.parametrize("case", list(CASES))
def test_evidence_class_follows_the_physical_definition(case: str) -> None:
    geometry, expected = CASES[case]
    assert cfg._is_campaign_water(geometry) is (expected == "evidence")
    config = dataclasses.replace(W.make_config(), geometry=geometry)
    setup = cfg.validate(config).ion_nuclear
    assert setup is not None
    assert setup.evidence_class == expected
