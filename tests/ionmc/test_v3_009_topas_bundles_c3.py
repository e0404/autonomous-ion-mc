"""V3-009 campaign 3 (A-13 item (4)): the generator of the 24 campaign-3 TOPAS bundles
``v3009c3-*`` and their frozen manifest.  Generates only into tmp_path (the bundles are written
after the seal-note commit, never by a test).  Pure python.  Not a clinical claim."""

from __future__ import annotations

import importlib.util
import json
import shutil
import sys
from pathlib import Path
from typing import Any

import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TOPAS = ROOT / "validation/reference_cases/topas"
NUC = ROOT / "validation/scripts/nuclear"


def _mod(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


GEN = _mod("_gen_v3009_topas_c3_test", NUC / "gen_v3009_topas_bundles.py")
sys.path.insert(0, str(NUC))
import v3009_c3 as C3  # type: ignore[import-not-found,unused-ignore]  # noqa: E402  (frozen definitions, read only)

MAIN = (22, 23, 24)
THIN = (25, 26, 27)
CASES = MAIN + THIN
Z_A = {"He": (2, 4), "C": (6, 12), "O": (8, 16)}


@pytest.fixture(scope="module")
def gen_dir(tmp_path_factory: pytest.TempPathFactory) -> Path:
    d = tmp_path_factory.mktemp("c3")
    GEN.generate_c3(d)
    (d / "manifest.json").write_text(GEN.manifest_text_c3(d))
    return d


def _inp(d: Path, c: int, p: int) -> str:
    return (d / f"v3009c3-{c}-p{p}" / "input.txt").read_text()


def _cj(d: Path, c: int, p: int) -> dict[str, Any]:
    return dict(json.loads((d / f"v3009c3-{c}-p{p}" / "case.json").read_text()))


def test_plan_and_constants_match_frozen_c3() -> None:
    plan = GEN.plan_c3()
    assert len(plan) == 24
    assert plan == [
        (c, p, "main-c3" if c in MAIN else "thin-c3", 5000) for c in CASES for p in (0, 1, 2, 3)
    ]
    assert {c: GEN.C3_CASES[c] for c in CASES} == {
        **{c: C3.CASES_DEPTH[c][:2] for c in MAIN},
        **{c: C3.CASES_THIN[c][:2] for c in THIN},
    }
    assert tuple(sorted(GEN.C3_CASES)) == tuple(C3.TOPAS_CASES) == CASES
    assert GEN.C3_THIN == THIN and GEN.C3_KINDS == ("main-c3", "thin-c3")
    assert (
        tuple(range(4)) == tuple(C3.TOPAS_PARTS)
        and C3.N_TOPAS_PART == 5000
        and C3.TOPAS_BASE == GEN.SEED_BASE
    )
    assert GEN.PREFIX_C3 == "v3009c3-"
    assert GEN.MANIFEST_SCHEMA_C3 == "ionmc-v3009-topas-frozen-bundles-c3-1"
    assert GEN.DEFAULT_MANIFEST_C3.name == "topas-frozen-bundles-c3.json"
    assert GEN.CUT_ELECTRON_MM_C3 == {22: 0.05, 23: 0.05, 24: 0.05, 25: None, 26: None, 27: None}


def test_names_seeds_histories_cuts_scorers(gen_dir: Path) -> None:
    names = sorted(d.name for d in gen_dir.iterdir() if d.is_dir())
    assert names == sorted(f"v3009c3-{c}-p{p}" for c in CASES for p in range(4))
    for c in CASES:
        ion, e_u = GEN.C3_CASES[c]
        z, a = Z_A[ion]
        for p in range(4):
            inp, cj = _inp(gen_dir, c, p), _cj(gen_dir, c, p)
            seed = 20907000 + 100 * p + c
            assert f"i:Ts/Seed = {seed}" in inp and cj["seeds"] == [seed]
            assert GEN.seed_of(p, c) == seed
            assert "NumberOfHistoriesInRun = 5000" in inp and cj["histories"] == 5000
            assert f"d:So/Beam/BeamEnergy = {a * e_u:g} MeV" in inp
            cut = "0.05 mm" if c in MAIN else "1 km"
            assert f"d:Ph/Default/CutForElectron = {cut}" in inp
            depth = 400 if c in MAIN else 20
            assert f"d:Ge/Water/HLZ = {depth / 2:g} mm" in inp
            thin_scorers = "FluPAZ" in inp and "FluPV" in inp
            assert thin_scorers == (c in THIN), (c, p)
            assert "IDD" in inp and "LatZ1" in inp and f"FluPrimZ{z}" in inp
            assert all(f"FluZ{k}" in inp for k in range(1, z + 1))
            assert "campaign 3" in inp.splitlines()[0] and "campaign 2" not in inp
            assert (
                "campaign 3" in cj["rationale"]
                and "not run before the campaign-3 seal" in cj["rationale"]
            )
            assert "campaign 2" not in cj["rationale"]


def test_t_mid_values(gen_dir: Path) -> None:
    assert round(GEN.t_mid_mev_per_u(200.0), 2) == 48.73
    assert round(GEN.t_mid_mev_per_u(350.0), 2) == 83.74
    for c, e in ((25, 200.0), (26, 350.0), (27, 350.0)):
        t = GEN.t_mid_mev_per_u(e)
        assert f"= {t:.3f} MeV/u (E0 = {e:g} MeV/u" in _inp(gen_dir, c, 0)
        assert f"({t:.3f} MeV/u; " in "".join(_cj(gen_dir, c, 0)["scorers"])


def test_generation_is_byte_identical_and_deterministic(gen_dir: Path, tmp_path: Path) -> None:
    GEN.generate_c3(tmp_path)
    for d in sorted(tmp_path.iterdir()):
        for f in ("case.json", "input.txt"):
            assert (d / f).read_bytes() == (gen_dir / d.name / f).read_bytes()
    assert GEN.manifest_text_c3(tmp_path) == (gen_dir / "manifest.json").read_text()


def test_manifest_content(gen_dir: Path) -> None:
    m = json.loads((gen_dir / "manifest.json").read_text())
    assert m["schema"] == GEN.MANIFEST_SCHEMA_C3 and m["campaign"] == 3
    assert m["generated_from"] == "gen_v3009_topas_bundles.py --campaign 3"
    assert m["bundle_count"] == 24 and m["file_count"] == 48 and len(m["bundles"]) == 24


def test_physics_modules_equal_campaign2_and_v3_008(gen_dir: Path) -> None:
    full = sorted(TOPAS.glob("*-r2-idd-full-part*"))
    assert full
    ref = {
        ln
        for d in full
        for ln in (d / "input.txt").read_text().splitlines()
        if ln.startswith("sv:Ph/Default/Modules")
    }
    assert len(ref) == 1
    for c in CASES:
        for p in range(4):
            lines = [
                ln
                for ln in _inp(gen_dir, c, p).splitlines()
                if ln.startswith("sv:Ph/Default/Modules")
            ]
            assert set(lines) == ref and len(lines) == 1


def test_c3_kinds_mirror_campaign2_kinds() -> None:
    """The scorer sets of main-c3 / thin-c3 are those of main-c2 / thin-c2 for the same ion (Z)."""
    c2_by_z = {Z_A[GEN.case_ion(c)[0]][0]: c for c in (16, 17, 18)}
    c2_thin_by_z = {Z_A[GEN.case_ion(c)[0]][0]: c for c in (19, 20, 21)}
    assert sorted(c2_by_z) == sorted(c2_thin_by_z) == [2, 6, 8]
    for c3_case in CASES:
        k3, k2, table = (
            ("main-c3", "main-c2", c2_by_z)
            if c3_case in MAIN
            else ("thin-c3", "thin-c2", c2_thin_by_z)
        )
        z = Z_A[GEN.case_ion(c3_case)[0]][0]
        j3, i3 = GEN.build(c3_case, 0, k3, 5000)
        j2, i2 = GEN.build(table[z], 0, k2, 5000)
        key = ("s:Sc", "i:Sc", "d:Sc", "sv:Sc")
        body3 = [ln for ln in i3.splitlines() if ln.startswith(key)]
        body2 = [ln for ln in i2.splitlines() if ln.startswith(key)]
        if GEN.case_ion(c3_case) == GEN.case_ion(table[z]):
            assert body3 == body2, c3_case
        else:  # other energy: same scorers, other THIN-PV thresholds
            names = [ln for ln in body3 if "/Quantity" in ln]
            assert names == [ln for ln in body2 if "/Quantity" in ln], c3_case
        assert j3["expected_outputs"] == j2["expected_outputs"], c3_case
        if GEN.case_ion(c3_case) == GEN.case_ion(table[z]):
            assert j3["scorers"] == j2["scorers"], c3_case


def test_check_c3_detects_tampering(tmp_path: Path) -> None:
    good = tmp_path / "good"
    GEN.generate_c3(good)
    mpath = tmp_path / "m.json"
    GEN.write_manifest_c3(good, mpath)
    assert GEN.check_c3(good, mpath) is True

    def tampered(name: str) -> Path:
        d = tmp_path / name
        shutil.copytree(good, d)
        return d

    d = tampered("case")
    p = d / "v3009c3-23-p1" / "case.json"
    p.write_text(p.read_text().replace('"histories": 5000', '"histories": 5001'))
    assert GEN.check_c3(d, mpath) is False
    d = tampered("inp")
    p = d / "v3009c3-26-p2" / "input.txt"
    p.write_text(p.read_text() + "# x\n")
    assert GEN.check_c3(d, mpath) is False
    d = tampered("extra")
    (d / "v3009c3-99-p0").mkdir()
    shutil.copy(good / "v3009c3-22-p0" / "case.json", d / "v3009c3-99-p0" / "case.json")
    shutil.copy(good / "v3009c3-22-p0" / "input.txt", d / "v3009c3-99-p0" / "input.txt")
    assert GEN.check_c3(d, mpath) is False
    bad = tmp_path / "bad.json"
    bad.write_text(
        mpath.read_text().replace("sha256", "x", 1)
        if "sha256" in mpath.read_text()
        else mpath.read_text() + " "
    )
    assert GEN.check_c3(good, bad) is False
    assert GEN.check_c3(good, tmp_path / "absent.json") is False


def test_campaign_1_and_2_unchanged() -> None:
    assert GEN.check(TOPAS) is True
    assert GEN.check_c2(TOPAS) is True
    c1 = ROOT / "validation/results/nuclear/v3-009/topas-frozen-bundles.json"
    c2 = ROOT / "validation/results/nuclear/v3-009/topas-frozen-bundles-c2.json"
    assert GEN.manifest_text(TOPAS) == c1.read_text()
    assert GEN.manifest_text_c2(TOPAS) == c2.read_text()


def test_cli_campaign_3_writes_only_to_out(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    out, mpath = tmp_path / "o", tmp_path / "m.json"
    assert GEN.main(["--campaign", "3", "--out", str(out)]) == 0
    assert len([d for d in out.iterdir() if d.name.startswith("v3009c3-")]) == 24
    assert (
        GEN.main(
            ["--campaign", "3", "--out", str(out), "--manifest", "--manifest-path", str(mpath)]
        )
        == 0
    )
    assert (
        GEN.main(["--campaign", "3", "--out", str(out), "--check", "--manifest-path", str(mpath)])
        == 0
    )
    assert (
        GEN.main(
            [
                "--campaign",
                "3",
                "--out",
                str(out),
                "--check",
                "--manifest-path",
                str(tmp_path / "no.json"),
            ]
        )
        == 1
    )
    with pytest.raises(SystemExit):
        GEN.main(["--campaign", "4"])
    capsys.readouterr()


def test_state_guard_manifest_and_bundles_together() -> None:
    """Before the seal-note commit neither the c3 manifest nor any ``v3009c3-*`` bundle is in the
    tree; once the manifest is committed the bundles exist and ``check_c3`` passes."""
    present = GEN.DEFAULT_MANIFEST_C3.is_file()
    dirs = list(TOPAS.glob("v3009c3-*"))
    if not present:
        assert dirs == []
    else:
        assert GEN.check_c3(TOPAS) is True
