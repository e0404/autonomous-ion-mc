"""V3-009 S2c: the frozen species-support artifact against the species registry, the projectiles
and the sources. CI-cheap tests need no data; the regeneration test is data-gated (it reruns the
calibrated generator, about 1 minute). Not a clinical claim."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
from pathlib import Path

import pytest

from ionmc.data import cache
from ionmc.nuclear import ion_calibration, ion_partition, ion_xs
from ionmc.physics import stopping_models as sm
from ionmc.physics.projectiles import FRAGMENT_PROJECTILES
from ionmc.species import N_SPECIES_SLOTS, REGISTRY

REPO = Path(__file__).resolve().parents[2]
RES = REPO / "validation/results/nuclear/v3-009"
DOC = json.loads((RES / "species-support.json").read_text())
# bethe-ionmc-v2 spec_sha256 after the S2c domain extension
V2_SPEC_SHA256 = "c0bd31b8873619df79717df409f0fa45d4af62056ac7290e810ee29912398f98"


def test_registry_equals_json_and_ids_contiguous() -> None:
    sp = DOC["species"]
    reg = [s for s in REGISTRY if s.projectile is not None and s.id >= 7]
    assert [(s.id, s.name, s.projectile.z, s.projectile.a) for s in reg] == [  # type: ignore[union-attr]
        (x["id"], x["name"], x["z"], x["a"]) for x in sp
    ]
    assert [x["id"] for x in sp] == list(range(7, 7 + len(sp)))
    assert [(p.name, p.symbol, p.z, p.a) for p in FRAGMENT_PROJECTILES] == [
        (x["name"], x["symbol"], x["z"], x["a"]) for x in sp
    ]
    assert max(s.id for s in reg) < 64 and N_SPECIES_SLOTS >= 65
    existing = {(s.projectile.z, s.projectile.a) for s in REGISTRY if s.id < 7 and s.projectile}  # type: ignore[union-attr]  # noqa: E501
    za = [(x["z"], x["a"]) for x in sp]
    assert len(set(za)) == len(za) and not existing & set(za) and za == sorted(za)
    assert len({x["name"] for x in sp}) == len(sp)


def test_recorded_hashes_equal_current_sources() -> None:
    for key, mod in (
        ("ion_partition_sha256", ion_partition),
        ("ion_xs_sha256", ion_xs),
        ("ion_calibration_sha256", ion_calibration),
    ):
        assert hashlib.sha256(Path(mod.__file__).read_bytes()).hexdigest() == DOC[key], key


def test_v2_domain_and_spec_literal() -> None:
    spec = sm.STOPPING_MODELS["bethe-ionmc-v2"]
    expected = (
        set(sm._BETHE_SPECIES) | {"triton", "helium3"} | {p.name for p in FRAGMENT_PROJECTILES}
    )
    assert set(spec.domain.species) == expected
    assert all(spec.domain.e_min_per_u[s] == 1.0 for s in expected)
    assert all(spec.domain.e_max_per_u[s] == 500.0 for s in expected)
    assert sm.spec_sha256(spec) == V2_SPEC_SHA256


def test_species_support_regenerates_from_cached_sources() -> None:
    cdir = cache.resolve_cache_dir()
    try:
        for sid in ("ame2020-mass", "exfor-o1044", "exfor-o2441"):
            cache.verify(sid, cdir)
    except (FileNotFoundError, cache.IntegrityError):
        if os.environ.get("IONMC_REQUIRE_DATA") == "1":
            pytest.fail("IONMC_REQUIRE_DATA=1 but the species-support sources are not cached")
        pytest.skip("sources not cached")
    spec = importlib.util.spec_from_file_location("species_support", RES / "species_support.py")
    mod = importlib.util.module_from_spec(spec)  # type: ignore[arg-type]
    spec.loader.exec_module(mod)  # type: ignore[union-attr]
    assert json.loads(json.dumps(mod.compute(cdir))) == DOC
