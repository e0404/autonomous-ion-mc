"""V3-009 S2c: the frozen species-support artifact against the species registry and the sources
(CI-cheap, no data). Not a clinical claim."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

from ionmc.nuclear import ion_partition, ion_xs
from ionmc.species import REGISTRY

REPO = Path(__file__).resolve().parents[2]
DOC = json.loads((REPO / "validation/results/nuclear/v3-009/species-support.json").read_text())


def test_no_duplicates_with_registry_and_contiguous_ids() -> None:
    sp = DOC["species"]
    existing = {(s.projectile.z, s.projectile.a) for s in REGISTRY if s.projectile is not None}
    za = [(s["z"], s["a"]) for s in sp]
    assert len(set(za)) == len(za) and not existing & set(za)
    assert len({s["name"] for s in sp}) == len(sp) == len({s["symbol"] for s in sp})
    assert {s["name"] for s in sp}.isdisjoint(s.name for s in REGISTRY)
    first = 1 + max(s.id for s in REGISTRY if s.projectile is not None and s.id < 7)
    assert first == 7 and [s["id"] for s in sp] == list(range(7, 7 + len(sp)))
    assert za == sorted(za)


def test_recorded_hashes_equal_current_sources() -> None:
    for key, mod in (("ion_partition_sha256", ion_partition), ("ion_xs_sha256", ion_xs)):
        assert hashlib.sha256(Path(mod.__file__).read_bytes()).hexdigest() == DOC[key], key
