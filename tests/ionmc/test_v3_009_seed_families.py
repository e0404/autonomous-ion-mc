"""Seed-family guard for V3-009 (pure python, no transport imports).

The ``frag9`` family is declared in validation/plans/v3-009-acceptance.md section C. The V3-006
family comes from test_v3_006_seed_families.py, V3-007 from test_v3_007_seed_families.py,
V3-008/V3-005 from test_v3_008_seed_families.py and V3-013 from test_v3_013_seed_families.py.
"""

import importlib.util
from pathlib import Path

HERE = Path(__file__).resolve().parent
PLAN = HERE.parents[1] / "validation" / "plans" / "v3-009-acceptance.md"


def _load(name: str, file: str):
    spec = importlib.util.spec_from_file_location(name, HERE / file)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


V6 = _load("_v3_006_seeds", "test_v3_006_seed_families.py")
V7 = _load("_v3_007_seeds", "test_v3_007_seed_families.py")
V8 = _load("_v3_008_seeds", "test_v3_008_seed_families.py")
V13 = _load("_v3_013_seeds", "test_v3_013_seed_families.py")

FRAG9_BASE = 20900000  # seed = base + 100*r + k
FRAG9_R_MAX = 49
FRAG9_K_MAX = 99
REHEARSAL = range(20905000, 20907000)  # 20905000-20906999, non-evidence
TOPAS_BASE = 20907000  # seed = base + 100*part + case
TOPAS_PART_MAX = 19
TOPAS_CASE_MAX = 40
EXCLUDED_V3_005_BASES = (20881004, 20891004, 20901004)


def frag9_seeds() -> set[int]:
    return {
        FRAG9_BASE + 100 * r + k for r in range(FRAG9_R_MAX + 1) for k in range(FRAG9_K_MAX + 1)
    }


def topas9_seeds() -> set[int]:
    return {
        TOPAS_BASE + 100 * p + c
        for p in range(TOPAS_PART_MAX + 1)
        for c in range(1, TOPAS_CASE_MAX + 1)
    }


def _all_mine() -> dict[str, set[int]]:
    return {"frag9": frag9_seeds(), "rehearsal": set(REHEARSAL), "topas9": topas9_seeds()}


def test_declared_extent():
    s = frag9_seeds()
    assert (min(s), max(s)) == (20900000, 20904999)
    assert len(s) == 5000
    assert (REHEARSAL.start, REHEARSAL.stop - 1) == (20905000, 20906999)
    t = topas9_seeds()
    assert (min(t), max(t)) == (20907001, 20908940)


def test_own_windows_disjoint():
    m = _all_mine()
    assert not m["frag9"] & m["rehearsal"]
    assert not m["frag9"] & m["topas9"]
    assert not m["rehearsal"] & m["topas9"]


def test_disjoint_from_v3_006_and_v3_007_families():
    for name, mine in _all_mine().items():
        assert not mine & V6.out6_seeds(), name
        assert not mine & V7.inf7_seeds(), name


def test_disjoint_from_v3_008_and_v3_005_families():
    for mname, mine in _all_mine().items():
        for name, fam in V8.v8_families().items():
            assert not mine & set(fam), (mname, name)
        for name, ranges in V8.V3_005_FAMILIES.items():
            for r in ranges:
                assert not mine & set(r), (mname, name, r)


def test_disjoint_from_v3_013_families():
    for mname, mine in _all_mine().items():
        for name, fam in V13.families().items():
            assert not mine & set(fam), (mname, name)


def test_excluded_v3_005_bases_would_collide():
    mine = frag9_seeds()
    listed = {r.start for rs in V8.V3_005_FAMILIES.values() for r in rs}
    for base in EXCLUDED_V3_005_BASES:
        assert base not in listed
        assert mine & set(range(base, base + V8.ENVELOPE)), base


def test_plan_section_c_matches_constants():
    c = PLAN.read_text(encoding="utf-8").split("## C. Seeds", 1)[1].split("\n## D.", 1)[0]
    assert f"seed = {FRAG9_BASE} + 100·r + k" in c
    assert f"k ≤ {FRAG9_K_MAX}" in c and f"r ≤ {FRAG9_R_MAX}" in c
    assert f"{min(frag9_seeds())}–{max(frag9_seeds())}" in c
    assert f"{REHEARSAL.start}–{REHEARSAL.stop - 1}" in c
    assert f"{TOPAS_BASE} + 100·part + case" in c
    assert f"part ≤ {TOPAS_PART_MAX}" in c and f"case ≤ {TOPAS_CASE_MAX}" in c
    assert f"{min(topas9_seeds())}–{max(topas9_seeds())}" in c
    for base in EXCLUDED_V3_005_BASES:
        assert str(base) in c


def test_topas_bundle_seeds_inside_topas_window_and_disjoint():
    """The seeds of the generated V3-009 TOPAS bundles (S8a) lie in the declared TOPAS window and
    outside every other family."""
    import json

    topas = HERE.parents[1] / "validation" / "reference_cases" / "topas"
    seeds = {
        json.loads((d / "case.json").read_text())["seeds"][0]
        for d in topas.iterdir()
        if d.name.startswith("v3009-")
    }
    assert len(seeds) == 59
    assert seeds <= topas9_seeds()
    assert not seeds & frag9_seeds() and not seeds & set(REHEARSAL)
    assert not seeds & V6.out6_seeds() and not seeds & V7.inf7_seeds()
