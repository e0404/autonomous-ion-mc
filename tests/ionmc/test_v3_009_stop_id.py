"""V3-009 S2a: row STOP-ID. ``bethe-ionmc-v2`` (decision 0047) widens the species domain only;
``bethe-ionmc-v1`` and its numbers are untouched. Not a clinical claim."""

from __future__ import annotations

import numpy as np
import pytest

from ionmc.materials import WATER
from ionmc.physics import stopping_models as sm
from ionmc.physics.projectiles import PROJECTILES
from ionmc.physics.stopping_evidence import STOPPING_EVIDENCE

# spec_sha256 of bethe-ionmc-v1 captured at HEAD f6aef086 before any V3-009 S2a edit.
V1_SPEC_SHA256 = "3aa2d5b987c77afb228f4c015e579be7c9935fbbf1cfdb6accda44ccd9b9cc26"


def test_v1_spec_hash_and_default_unchanged() -> None:
    assert sm.spec_sha256(sm.STOPPING_MODELS["bethe-ionmc-v1"]) == V1_SPEC_SHA256
    assert sm.DEFAULT_STOPPING_MODEL_ID == "bethe-ionmc-v1"
    assert sm.STOPPING_MODELS["bethe-ionmc-v1"].domain.species == frozenset(sm._BETHE_SPECIES)


def test_v2_registered_with_wider_domain_and_own_hash() -> None:
    spec = sm.STOPPING_MODELS["bethe-ionmc-v2"]
    assert (spec.version, spec.decision) == ("2", "0047")
    assert {"triton", "helium3"} <= set(spec.domain.species)
    assert set(sm._BETHE_SPECIES) <= set(spec.domain.species)
    for sp in spec.domain.species:
        assert (spec.domain.e_min_per_u[sp], spec.domain.e_max_per_u[sp]) == (1.0, 500.0)
    assert sm.spec_sha256(spec) != V1_SPEC_SHA256
    (rec,) = STOPPING_EVIDENCE[sm.spec_sha256(spec)]
    assert rec.status == "unvalidated" and rec.plan.endswith("v3-009-acceptance.md")
    assert type(sm.resolve("bethe-ionmc-v2")) is type(sm.resolve("bethe-ionmc-v1"))


@pytest.mark.parametrize("species", sm._BETHE_SPECIES)
def test_v2_equals_v1_bitwise_on_v1_species(species: str) -> None:
    e = np.exp(np.linspace(0.0, np.log(500.0), 400))
    t1 = sm.resolve("bethe-ionmc-v1").table(WATER, PROJECTILES[species])
    t2 = sm.resolve("bethe-ionmc-v2").table(WATER, PROJECTILES[species])
    for f in ("stopping_at", "range_at"):
        a, b = getattr(t1, f)(e), getattr(t2, f)(e)
        assert a.view(np.uint64).tolist() == b.view(np.uint64).tolist()
