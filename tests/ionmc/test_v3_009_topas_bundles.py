"""V3-009 S8a: the TOPAS bundles equal the frozen tables (geometry, source, scorers, cuts, seeds),
the physics modules equal the V3-008 FULL bundles byte for byte, and the frozen manifest is
reproducible.  Pure python (no transport).  Not a clinical claim."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import re
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TOPAS = ROOT / "validation/reference_cases/topas"
MANIFEST = ROOT / "validation/results/nuclear/v3-009/topas-frozen-bundles.json"


def _mod(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


GEN = _mod("_gen_v3009_topas_test", ROOT / "validation/scripts/nuclear/gen_v3009_topas_bundles.py")

# frozen tables, written out independently of the generator: case -> (Z, A, MeV/u, thin)
FROZEN = {
    1: (2, 4, 120.0, False), 2: (2, 4, 220.0, False), 3: (6, 12, 200.0, False),
    4: (6, 12, 400.0, False), 5: (8, 16, 150.0, False), 6: (8, 16, 300.0, False),
    7: (8, 16, 400.0, False), 8: (2, 4, 180.0, False), 9: (6, 12, 300.0, False),
    10: (8, 16, 250.0, False), 11: (2, 4, 220.0, True), 12: (6, 12, 400.0, True),
    13: (8, 16, 400.0, True), 14: (6, 12, 400.0, False), 15: (6, 12, 400.0, False),
}  # fmt: skip
# frozen CutForElectron per case (plan B.7 after the P-CUT outcome): IDD-type cases 1-10 and P-CUT
# case 14 at 0.05 mm, THIN 11-13 and P-CUT case 15 at 1 km
CUT_TABLE = {**{c: "0.05 mm" for c in range(1, 11)}, 11: "1 km", 12: "1 km", 13: "1 km",
             14: "0.05 mm", 15: "1 km"}  # fmt: skip
P_FILT = (4, 12)  # keeps 1 km: its sum-over-Z criterion needs no transported electrons


def cut_of(c: int, p: int) -> str:
    return "1 km" if (c, p) == P_FILT else CUT_TABLE[c]


SMOKES = {(2, 10): 200, (4, 10): 200, (7, 10): 200, (4, 11): 20, (4, 12): 1000}


def _expected_bundles() -> dict[str, int]:
    out = {}
    for c in range(1, 14):
        for p in range(4):
            out[f"v3009-{c}-p{p}"] = 5000
    out["v3009-14-p0"] = out["v3009-15-p0"] = 2000
    for (c, p), n in SMOKES.items():
        out[f"v3009-{c}-p{p}"] = n
    return out


def _params(inp: str) -> dict[str, str]:
    d = {}
    for line in inp.splitlines():
        m = re.match(r"^(?:[a-z]+):(\S+) = (.*)$", line)
        if m:
            d[m.group(1)] = m.group(2)
    return d


def test_bundle_set_is_exactly_the_frozen_plan() -> None:
    exp = _expected_bundles()
    assert len(exp) == 59
    on_disk = sorted(d.name for d in TOPAS.iterdir() if d.name.startswith("v3009-"))
    assert on_disk == sorted(exp)


@pytest.mark.parametrize("name", sorted(_expected_bundles()))
def test_bundle_matches_frozen_tables(name: str) -> None:
    n = _expected_bundles()[name]
    c, p = (int(x) for x in re.fullmatch(r"v3009-(\d+)-p(\d+)", name).groups())  # type: ignore[union-attr]
    z, a, e_u, thin = FROZEN[c]
    case = json.loads((TOPAS / name / "case.json").read_text())
    inp = (TOPAS / name / "input.txt").read_text()
    prm = _params(inp)
    depth = 20 if thin else 400
    seed = 20907000 + 100 * p + c
    assert case["seeds"] == [seed] and prm["Ts/Seed"] == str(seed)
    assert case["histories"] == n and prm["So/Beam/NumberOfHistoriesInRun"] == str(n)
    # geometry
    assert prm["Ge/World/Material"] == '"G4_Galactic"'
    assert prm["Ge/Water/Material"] == '"G4_WATER"'
    assert (prm["Ge/Water/HLX"], prm["Ge/Water/HLY"]) == ("50 mm", "50 mm")
    assert (
        prm["Ge/Water/HLZ"] == f"{depth // 2} mm" and prm["Ge/Water/TransZ"] == f"{depth // 2} mm"
    )
    assert prm["Ge/Source/TransZ"] == "-5 mm"
    # source
    particle = {2: '"alpha"', 6: '"GenericIon(6,12)"', 8: '"GenericIon(8,16)"'}[z]
    assert prm["So/Beam/BeamParticle"] == particle
    assert float(prm["So/Beam/BeamEnergy"].split()[0]) == a * e_u
    assert prm["So/Beam/BeamEnergySpread"] == "0.5"  # percent: sigma_E = 0.5 % of E_tot
    assert prm["So/Beam/BeamPositionDistribution"] == '"Gaussian"'
    assert prm["So/Beam/BeamPositionSpreadX"] == prm["So/Beam/BeamPositionSpreadY"] == "3 mm"
    assert prm["So/Beam/BeamAngularDistribution"] == '"None"'
    # cuts
    assert prm["Ph/Default/CutForElectron"] == cut_of(c, p)
    assert prm["Ph/Default/CutForAllParticles"] == "0.05 mm"
    assert prm["Ph/Default/EMRangeMax"] == "10 GeV"
    # scorers
    nz_f = depth // 2
    assert (prm["Sc/IDD/Quantity"], prm["Sc/IDD/ZBins"]) == ('"EnergyDeposit"', str(depth))
    assert prm["Sc/IDD/XBins"] == prm["Sc/IDD/YBins"] == "1"
    for zz in range(1, z + 1):
        s = f"Sc/FluZ{zz}"
        assert prm[f"{s}/Quantity"] == '"Fluence"' and prm[f"{s}/ZBins"] == str(nz_f)
        assert prm[f"{s}/OnlyIncludeParticlesOfAtomicNumber"] == str(zz)
        assert f"{s}/OnlyIncludeParticlesOfGeneration" not in prm  # all generations
    assert f"Sc/FluZ{z + 1}/Quantity" not in prm
    sp = f"Sc/FluPrimZ{z}"
    assert prm[f"{sp}/OnlyIncludeParticlesOfGeneration"] == '"Primary"'
    assert prm[f"{sp}/OnlyIncludeParticlesOfAtomicNumber"] == str(z)
    for zz in (1, 2):
        s = f"Sc/LatZ{zz}"
        assert (prm[f"{s}/XBins"], prm[f"{s}/YBins"], prm[f"{s}/ZBins"]) == ("20", "20", str(nz_f))
        assert prm[f"{s}/OnlyIncludeParticlesOfAtomicNumber"] == str(zz)
        assert prm[f"{s}/OutputType"] == '"Binary"'
    assert len(case["expected_outputs"]) == len(set(case["expected_outputs"]))
    assert case["arguments"] == [] and case["input"] == "input.txt"
    # the seed is inside the TOPAS window and every smoke part is >= 10
    assert 20907001 <= seed <= 20908940
    assert (p >= 10) == ((c, p) in SMOKES)
    if (c, p) == (4, 12):
        assert prm["Sc/FluChargedAll/OnlyIncludeParticlesCharged"] == '2 "Positive" "Negative"'
        assert (
            "\nsv:Sc/FluChargedAll/OnlyIncludeParticlesCharged = 2" in inp
        )  # string vector, not b:
        assert prm["Sc/FluAncestor/OnlyIncludeIfParticleOrAncestorNamed"] == '1 "GenericIon(6,12)"'
        assert prm["Sc/FluAncestor/OnlyIncludeIfParticleOrAncestorNamed"] == (
            "1 " + prm["So/Beam/BeamParticle"]  # same string as the beam line
        )
        assert prm["Sc/EFluZP/Quantity"] == '"EnergyFluence"'
        assert "Sc/FluAncestor/OnlyIncludeIfParticleOrAncestorNamed" in prm
    else:
        assert "Sc/FluChargedAll/Quantity" not in prm


def test_physics_modules_byte_identical_to_v3_008_full_bundles() -> None:
    full = sorted(TOPAS.glob("*-r2-idd-full-part*"))
    assert full
    ref_lines = {
        ln
        for d in full
        for ln in (d / "input.txt").read_text().splitlines()
        if ln.startswith("sv:Ph/Default/Modules")
    }
    assert len(ref_lines) == 1
    (ref,) = ref_lines
    assert ref.count('"') == 14  # the seven modules
    for name in _expected_bundles():
        lines = [
            ln
            for ln in (TOPAS / name / "input.txt").read_text().splitlines()
            if ln.startswith("sv:Ph/Default/Modules")
        ]
        assert lines == [ref], name


def test_manifest_check_and_digest() -> None:
    assert GEN.check(GEN.DEFAULT_OUT, GEN.DEFAULT_MANIFEST)
    m = json.loads(MANIFEST.read_text())
    assert m["schema"] == "ionmc-v3009-topas-frozen-bundles-1"
    assert m["bundle_count"] == 59 and m["file_count"] == 118
    assert sorted(m["bundles"]) == sorted(_expected_bundles())
    for name, ent in m["bundles"].items():
        for f in ("case.json", "input.txt"):
            assert ent[f] == hashlib.sha256((TOPAS / name / f).read_bytes()).hexdigest()
    digest, n = GEN.bundle_set_digest(GEN.DEFAULT_OUT)
    assert digest == m["bundle_set_digest"] and n == 118


# the complete bundle set after the P-CUT revert (cases 1-10 at 0.05 mm): the set digest of
# validation/results/nuclear/v3-009/topas-frozen-bundles.json
BUNDLE_SET_DIGEST = "e04356e3fcd0d26d44015bbc2f9ca7ee1d7cdb6e7083df2bb636b6b1013ca30d"


def test_bundle_set_digest_pinned_and_cut_table() -> None:
    m = json.loads(MANIFEST.read_text())
    assert m["bundle_set_digest"] == BUNDLE_SET_DIGEST
    assert GEN.bundle_set_digest(GEN.DEFAULT_OUT)[0] == BUNDLE_SET_DIGEST
    assert GEN.PART_CUT_OVERRIDE == {(4, 12): None}
    assert GEN.CUT_ELECTRON_MM == {
        **{c: 0.05 for c in range(1, 11)}, 11: None, 12: None, 13: None, 14: 0.05, 15: None,
    }  # fmt: skip
    for name in _expected_bundles():
        c = int(name[len("v3009-") :].split("-")[0])
        text = (TOPAS / name / "input.txt").read_text()
        p = int(name.rsplit("-p", 1)[1])
        assert f"d:Ph/Default/CutForElectron = {cut_of(c, p)}\n" in text, name


def test_seeds_unique_and_in_topas_window() -> None:
    seeds = [
        json.loads((TOPAS / n / "case.json").read_text())["seeds"][0] for n in _expected_bundles()
    ]
    assert len(set(seeds)) == len(seeds)
    assert all(20907001 <= s <= 20908940 for s in seeds)


def test_bundles_are_small() -> None:
    for name in _expected_bundles():
        for f in ("case.json", "input.txt"):
            assert (TOPAS / name / f).stat().st_size < 40_000
