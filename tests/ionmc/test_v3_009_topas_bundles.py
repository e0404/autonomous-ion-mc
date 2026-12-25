"""V3-009 S8a: the TOPAS bundles equal the frozen tables (geometry, source, scorers, cuts, seeds),
the physics modules equal the V3-008 FULL bundles byte for byte, and the frozen manifest is
reproducible.  Pure python (no transport).  Not a clinical claim."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import os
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


# ----------------------------------------------------------------------------- campaign 2 (A-7(iv))
MANIFEST_C2 = ROOT / "validation/results/nuclear/v3-009/topas-frozen-bundles-c2.json"
# the complete campaign-2 bundle set: the set digest of topas-frozen-bundles-c2.json
BUNDLE_SET_DIGEST_C2 = "d5757523d8ff5c209b2e99f6b7713f11f3f2d505dc5f968132ecb383eac684a3"
# blind cases (ion, Z_P, A, MeV/u): written out independently of the generator
BLIND = {
    16: ("alpha", 2, 4, 150.0), 17: ("GenericIon(6,12)", 6, 12, 250.0),
    18: ("GenericIon(8,16)", 8, 16, 200.0), 19: ("alpha", 2, 4, 150.0),
    20: ("GenericIon(6,12)", 6, 12, 250.0), 21: ("GenericIon(8,16)", 8, 16, 200.0),
}  # fmt: skip
THIN_BLIND = (19, 20, 21)


def _expected_c2() -> dict[str, int]:
    out = {f"v3009c2-{c}-p{p}": 5000 for c in BLIND for p in range(4)}
    out |= {f"v3009c2-{c}-p{p}": 5000 for c in (11, 12, 13) for p in (4, 5, 6, 7)}
    out["v3009c2-11-p13"] = 1000
    return out


def _lines(name: str) -> list[str]:
    return (TOPAS / name / "input.txt").read_text().splitlines()


def _scorer_lines(name: str) -> list[str]:
    return [ln for ln in _lines(name) if re.match(r"^[a-z]+:Sc/", ln)]


def test_c2_bundle_set_is_exactly_plan_c2() -> None:
    exp = _expected_c2()
    assert len(exp) == 37 and GEN.PREFIX_C2 == "v3009c2-"
    assert sorted(d.name for d in TOPAS.iterdir() if d.name.startswith("v3009c2-")) == sorted(exp)
    assert sorted(f"{GEN.bundle_name_c2(c, p)}" for c, p, _k, _n in GEN.plan_c2()) == sorted(exp)
    for name, n in exp.items():
        assert json.loads((TOPAS / name / "case.json").read_text())["histories"] == n
    m = json.loads(MANIFEST_C2.read_text())
    assert m["schema"] == "ionmc-v3009-topas-frozen-bundles-c2-1" and m["campaign"] == 2
    assert m["bundle_count"] == 37 and m["file_count"] == 74 and sorted(m["bundles"]) == sorted(exp)
    assert m["bundle_set_digest"] == BUNDLE_SET_DIGEST_C2
    assert GEN.bundle_set_digest_c2(GEN.DEFAULT_OUT) == (BUNDLE_SET_DIGEST_C2, 74)
    assert GEN.check_c2(GEN.DEFAULT_OUT, GEN.DEFAULT_MANIFEST_C2)


def test_c2_seeds_formula_parts_and_window() -> None:
    c1_seeds = {
        json.loads((TOPAS / n / "case.json").read_text())["seeds"][0] for n in _expected_bundles()
    }
    seen = set()
    for name in _expected_c2():
        c, p = (int(x) for x in re.fullmatch(r"v3009c2-(\d+)-p(\d+)", name).groups())  # type: ignore[union-attr]
        seed = json.loads((TOPAS / name / "case.json").read_text())["seeds"][0]
        assert seed == 20907000 + 100 * p + c and p <= 19
        assert 20907001 <= seed <= 20908940 and seed not in c1_seeds
        assert f"i:Ts/Seed = {seed}" in _lines(name)
        seen.add(seed)
    assert len(seen) == 37
    assert json.loads((TOPAS / "v3009c2-11-p13/case.json").read_text())["seeds"] == [20908311]


def test_c2_scorers_identical_to_c1_kind_plus_pa_pv() -> None:
    c1_of = {16: 1, 17: 3, 18: 5, 19: 11, 20: 12, 21: 13}  # same ion, c1 main / THIN kind
    for c, c1 in c1_of.items():
        for p in range(4):
            c2s = _scorer_lines(f"v3009c2-{c}-p{p}")
            c1s = _scorer_lines(f"v3009-{c1}-p{p}")
            if c in THIN_BLIND:
                assert c2s[: len(c1s)] == c1s
                extra = c2s[len(c1s) :]
                assert extra and all(re.match(r"^[a-z]+:Sc/(FluPA|FluPV)", ln) for ln in extra)
                assert not any("OnlyIncludeParticlesOfGeneration" in ln for ln in extra)
            else:
                assert c2s == c1s
        assert (
            json.loads((TOPAS / f"v3009c2-{c}-p0/case.json").read_text())["expected_outputs"][
                : len(
                    json.loads((TOPAS / f"v3009-{c1}-p0/case.json").read_text())["expected_outputs"]
                )
            ]
            == json.loads((TOPAS / f"v3009-{c1}-p0/case.json").read_text())["expected_outputs"]
        )


def _t_mid(e0: float) -> float:
    m_u = 931.494
    g0 = 1.0 + e0 / m_u
    return m_u * (math.sqrt((1.0 + g0) / 2.0) - 1.0)


def test_c2_thresholds_follow_t_mid_formula() -> None:
    cases = {19: ("alpha", 2, 150.0, 0), 20: ("GenericIon(6,12)", 6, 250.0, 0),
             21: ("GenericIon(8,16)", 8, 200.0, 0), 11: ("alpha", 2, 220.0, 4),
             12: ("GenericIon(6,12)", 6, 400.0, 4),
             13: ("GenericIon(8,16)", 8, 400.0, 4)}  # fmt: skip
    quoted = {19: 36.8, 20: 60.5, 21: 48.7, 11: 53.5, 12: 95.1, 13: 95.1}  # MeV/u, amendment item 7
    for c, (particle, z_p, e0, p0) in cases.items():
        t = _t_mid(e0)
        assert round(t, 1) == quoted[c] and GEN.t_mid_mev_per_u(e0) == pytest.approx(t)
        for p in range(p0, p0 + 4):
            name = f"v3009c2-{c}-p{p}"
            prm = _params((TOPAS / name / "input.txt").read_text())
            zs = [z for z in (z_p - 1, z_p - 2) if z >= 1]
            scorers = {k.split("/")[1] for k in prm if k.startswith(("Sc/FluPA", "Sc/FluPV"))}
            expect_pv = (
                ["FluPV1p", "FluPV1d", "FluPV1t"]
                if z_p == 2
                else [f"FluPV{z}A{a}" for z in zs for a in GEN.PV_ISOTOPES[z]]
            )  # one scorer per isotope, summed in the reader
            assert scorers == {f"FluPAZ{z}" for z in zs} | set(expect_pv)
            for z in zs:
                pa = f"Sc/FluPAZ{z}"
                assert prm[f"{pa}/OnlyIncludeParticlesOfAtomicNumber"] == str(z)
                assert prm[f"{pa}/OnlyIncludeIfParticleOrAncestorNamed"] == f'1 "{particle}"'
                assert prm[f"{pa}/ZBins"] == "10" and prm[f"{pa}/OutputType"] == '"csv"'
            for nm in expect_pv:
                s = f"Sc/{nm}"
                z = int(nm[len("FluPV")])
                a = {"p": 1, "d": 2, "t": 3}[nm[-1]] if z == 1 else int(nm.split("A")[1])
                assert prm[f"{s}/OnlyIncludeParticlesOfAtomicMass"] == str(a)
                assert prm[f"{s}/OnlyIncludeParticlesOfAtomicNumber"] == str(z)
                thr = float(prm[f"{s}/OnlyIncludeParticlesWithInitialKEAbove"].split()[0])
                assert f"{thr:.1f}" == f"{a * GEN.t_mid_mev_per_u(e0):.1f}"
                assert thr == pytest.approx(a * t, abs=0.051) and prm[
                    f"{s}/OnlyIncludeParticlesWithInitialKEAbove"
                ].endswith(" MeV")
                assert f"d:{s}/OnlyIncludeParticlesWithInitialKEAbove = " in "\n".join(_lines(name))
                assert f"i:{s}/OnlyIncludeParticlesOfAtomicMass = " in "\n".join(_lines(name))
    # the main-kind blind bundles carry no PA / PV scorer
    for c in (16, 17, 18):
        assert not any("FluPA" in ln or "FluPV" in ln for ln in _lines(f"v3009c2-{c}-p0"))
    # the smoke has them (He 220), 1000 histories
    assert "i:Sc/FluPV1d/OnlyIncludeParticlesOfAtomicMass = 2" in _lines("v3009c2-11-p13")


def test_c2_cut_table() -> None:
    assert GEN.CUT_ELECTRON_MM_C2 == {
        16: 0.05, 17: 0.05, 18: 0.05, 19: None, 20: None, 21: None, 11: None, 12: None, 13: None,
    }  # fmt: skip
    assert GEN.CUT_ELECTRON_MM == {  # campaign-1 table untouched
        **{c: 0.05 for c in range(1, 11)}, 11: None, 12: None, 13: None, 14: 0.05, 15: None,
    }  # fmt: skip
    for name in _expected_c2():
        c = int(name[len("v3009c2-") :].split("-")[0])
        want = "0.05 mm" if c in (16, 17, 18) else "1 km"
        assert f"d:Ph/Default/CutForElectron = {want}" in _lines(name), name
        assert "d:Ph/Default/CutForAllParticles = 0.05 mm" in _lines(name)


def test_c1_digest_e04356e3_unchanged_with_c2_present() -> None:
    assert (TOPAS / "v3009c2-19-p0").is_dir()
    assert GEN.bundle_set_digest(GEN.DEFAULT_OUT)[0] == BUNDLE_SET_DIGEST
    assert json.loads(MANIFEST.read_text())["bundle_set_digest"] == BUNDLE_SET_DIGEST
    assert GEN.check(GEN.DEFAULT_OUT, GEN.DEFAULT_MANIFEST)
    assert GEN.bundle_set_digest(GEN.DEFAULT_OUT)[1] == 118  # no c2 file counted


def test_c1_dirs_exclude_c2_prefix(tmp_path: Path) -> None:
    for n in ("v3009-1-p0", "v3009c2-1-p0", "v3009x-1-p0", "other"):
        (tmp_path / n).mkdir()
    assert [d.name for d in GEN._dirs(tmp_path)] == ["v3009-1-p0"]
    assert [d.name for d in GEN._dirs_c2(tmp_path)] == ["v3009c2-1-p0"]
    names = [d.name for d in GEN._dirs(TOPAS)]
    assert len(names) == 59 and not any(n.startswith("v3009c2-") for n in names)
    assert len(GEN._dirs_c2(TOPAS)) == 37


def test_c2_geometry_matches_driver_build_config() -> None:
    """The blind units' ionmc tally grids, source and phantom (driver ``build_config``) equal the
    bundle bins, geometry and beam, bin for bin."""
    os.environ.setdefault("IONMC_CACHE_DIR", str(ROOT / ".ionmc-cache/ionmc-data"))
    drv = GEN.DRV
    for c, (particle, z_p, a, e_u) in BLIND.items():
        ion = {2: "He", 6: "C", 8: "O"}[z_p]
        thin = c in THIN_BLIND
        cfg = drv.build_config(
            {"ion": ion, "e_per_u": e_u, "thin": thin, "nuclear": True, "control": "none"},
            100, 1, 1, "table",
        )  # fmt: skip
        prm = _params((TOPAS / f"v3009c2-{c}-p0" / "input.txt").read_text())
        idd, flu, lat = cfg.scoring
        assert (idd.shape, flu.shape, lat.shape) == (
            (1, 1, int(prm["Sc/IDD/ZBins"])),
            (1, 1, int(prm["Sc/FluZ1/ZBins"])),
            (int(prm["Sc/LatZ1/XBins"]), int(prm["Sc/LatZ1/YBins"]), int(prm["Sc/LatZ1/ZBins"])),
        )
        assert idd.spacing_mm == (100.0, 100.0, 1.0) and flu.spacing_mm[2] == 2.0
        assert lat.spacing_mm == (5.0, 5.0, 2.0)
        assert cfg.geometry.size_mm == (100.0, 100.0, 2.0 * float(prm["Ge/Water/HLZ"].split()[0]))
        assert (
            cfg.source.kinetic_energy_mev == float(prm["So/Beam/BeamEnergy"].split()[0]) == a * e_u
        )
        assert cfg.source.energy_sigma_mev == pytest.approx(
            0.01 * float(prm["So/Beam/BeamEnergySpread"]) * a * e_u
        )
        assert cfg.source.lateral_sigma_mm == 3.0 and cfg.source.position_mm == (0.0, 0.0, -5.0)
        assert prm["So/Beam/BeamParticle"] == f'"{particle}"' and cfg.source.projectile.z == z_p
        for z in range(1, z_p + 1):  # per-Z fluence scorers Z = 1..Z_P
            assert f"Sc/FluZ{z}/Quantity" in prm
        assert f"Sc/FluZ{z_p + 1}/Quantity" not in prm


def test_c2_pv_one_scorer_per_isotope_with_own_threshold() -> None:
    assert GEN.PV_ISOTOPES == {
        4: (7, 8, 9, 10, 11, 12), 5: (8, 9, 10, 11, 12, 13, 14),
        6: (9, 10, 11, 12, 13, 14, 15, 16), 7: (12, 13, 14, 15, 16, 17, 18),
    }  # fmt: skip
    for name, e0, sets in (("v3009c2-20-p0", 250.0, (5, 4)), ("v3009c2-21-p0", 200.0, (7, 6))):
        prm = _params((TOPAS / name / "input.txt").read_text())
        t_mid = GEN.t_mid_mev_per_u(e0)
        pv = {k.split("/")[1] for k in prm if k.startswith("Sc/FluPV")}
        assert pv == {f"FluPV{z}A{a}" for z in sets for a in GEN.PV_ISOTOPES[z]}
        for z in sets:
            for a in GEN.PV_ISOTOPES[z]:
                s = f"Sc/FluPV{z}A{a}"
                assert prm[f"{s}/OnlyIncludeParticlesOfAtomicNumber"] == str(z)
                assert prm[f"{s}/OnlyIncludeParticlesOfAtomicMass"] == str(a)
                assert prm[f"{s}/OnlyIncludeParticlesWithInitialKEAbove"] == f"{a * t_mid:.1f} MeV"
        case = json.loads((TOPAS / name / "case.json").read_text())
        for z in sets:
            for a in GEN.PV_ISOTOPES[z]:
                assert f"flu_pv_z{z}a{a}.csv" in case["expected_outputs"]
