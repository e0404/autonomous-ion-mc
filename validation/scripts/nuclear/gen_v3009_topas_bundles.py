"""Generate the V3-009 TOPAS reference bundles (S8a): case.json + input.txt per (case, part).

Single source of the bundles under validation/reference_cases/topas/v3009-<case>-p<part>/ (plan:
validation/plans/v3-009-acceptance.md sections B.3, B.7, C; brief s8a-brief.md section 1). Nothing is
run here. The geometry, source and scorer grids reproduce the sealed ionmc tally grids bin for bin
(validation/scripts/nuclear/v3009_driver.py ``build_config``), the seven physics modules are those
of the V3-008 FULL bundles (taken from ``gen_r2_bundles.FULL_MODULES``).

Bundles: cases 1-13 evidence parts 0-3 (5000 primaries per part; seed = 20907000 + 100 part + case),
P-CUT cases 14 (CutForElectron 0.05 mm) and 15 (1 km), both carbon 400 MeV/u, part 0, 2000
primaries; smokes (execution only, not evidence): timing cases 2/4/7 part 10, P-XS case 4 part 11,
P-FILT case 4 part 12. CutForElectron: 0.05 mm for cases 1-10 (P-CUT outcome, plan B.7), 1 km for
THIN cases 11-13 and P-CUT case 15; the P-FILT smoke keeps 1 km because its sum-over-Z criterion
needs no transported electrons (Z = 0 particles would enter the charged fluence but no Z filter).

Usage:
    python -I validation/scripts/nuclear/gen_v3009_topas_bundles.py [--out DIR]   # write
    python -I validation/scripts/nuclear/gen_v3009_topas_bundles.py --check       # regenerate, compare
    python -I validation/scripts/nuclear/gen_v3009_topas_bundles.py --manifest    # write manifest
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
DEFAULT_OUT = REPO_ROOT / "validation" / "reference_cases" / "topas"
REL_PREFIX = "validation/reference_cases/topas"
DEFAULT_MANIFEST = REPO_ROOT / "validation" / "results" / "nuclear" / "v3-009" / "topas-frozen-bundles.json"
MANIFEST_SCHEMA = "ionmc-v3009-topas-frozen-bundles-1"
PREFIX = "v3009-"
SEED_BASE = 20907000
EVIDENCE_PARTS = (0, 1, 2, 3)
N_EVIDENCE = 5000
N_PCUT = 2000
PCUT_CASES = {14: 0.05, 15: None}  # case -> CutForElectron [mm] (None: 1 km); carbon 400 MeV/u
PCUT_ION = ("C", 400.0)
# CutForElectron [mm] per case (None: 1 km). The P-CUT outcome (1 km vs 0.05 mm differ by more than a
# tenth of a row tolerance) reverts the IDD-type bundles (cases 1-10, all parts incl. smokes) to
# 0.05 mm (plan B.7); the THIN cases 11-13 (fluence-only rows) and P-CUT case 15 keep 1 km.
CUT_ELECTRON_MM: dict[int, float | None] = {
    **{c: 0.05 for c in range(1, 11)}, 11: None, 12: None, 13: None, 14: 0.05, 15: None,
}  # fmt: skip
# The P-FILT smoke (case 4 part 12) stays at 1 km: its criterion (the Z-filtered fluences summed over Z
# equal the all-charged fluence up to non-nuclear charged particles) is only meaningful without
# transported electrons (Z = 0 particles would enter the charged fluence but no Z filter).
PART_CUT_OVERRIDE: dict[tuple[int, int], float | None] = {(4, 12): None}


def cut_electron_mm(case: int, part: int) -> float | None:
    """CutForElectron [mm] of a bundle (None: 1 km)."""
    return PART_CUT_OVERRIDE.get((case, part), CUT_ELECTRON_MM[case])
# execution-only smokes: (case, part, kind, histories)
SMOKES = (
    (2, 10, "timing", 200),
    (4, 10, "timing", 200),
    (7, 10, "timing", 200),
    (4, 11, "p-xs", 20),
    (4, 12, "p-filt", 1000),
)
ION_NAME = {"He": "alpha", "C": "carbon12", "O": "oxygen16"}
TOPAS_PARTICLE = {"He": "alpha", "C": "GenericIon(6,12)", "O": "GenericIon(8,16)"}
ENGINE = "OpenTOPAS 4.3 / Geant4 11.4.2"
LAT_Z = (1, 2)
BEAM_SIGMA_MM = 3.0
SIGMA_E_PERCENT = 0.5
SIGMA_CUTOFF_MM = 60.0  # TOPAS needs a cutoff of the Gaussian position distribution: 20 sigma


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


R2 = _load("_gen_r2_bundles_for_v3009", REPO_ROOT / "validation/scripts/ion_em/gen_r2_bundles.py")
DRV = _load("_v3009_driver_for_bundles", HERE / "v3009_driver.py")
FULL_MODULES = R2.FULL_MODULES
CASES = dict(DRV.CASES)  # 1..13: (ion, MeV/u)
THIN_CASES = (11, 12, 13)


def case_ion(case: int) -> tuple[str, float]:
    return PCUT_ION if case in PCUT_CASES else CASES[case]


def registry(ion: str) -> tuple[int, int]:
    """(Z, A) of the projectile from the ionmc species registry."""
    from ionmc.species import species_by_name

    p = species_by_name(ION_NAME[ion]).projectile
    assert p is not None
    return int(p.z), int(p.a)


def seed_of(part: int, case: int) -> int:
    assert 0 <= part <= 19 and 1 <= case <= 40
    return SEED_BASE + 100 * part + case


def fmt(x: float) -> str:
    return f"{x:g}"


def bundle_name(case: int, part: int) -> str:
    return f"{PREFIX}{case}-p{part}"


def scorer_block(name, quantity, xb, yb, zb, out, outtype, atomic=None, gen=False, extra=()):
    lines = [
        f's:Sc/{name}/Quantity = "{quantity}"',
        f's:Sc/{name}/Component = "Water"',
        f"i:Sc/{name}/XBins = {xb}",
        f"i:Sc/{name}/YBins = {yb}",
        f"i:Sc/{name}/ZBins = {zb}",
    ]
    if gen:
        lines.append(f's:Sc/{name}/OnlyIncludeParticlesOfGeneration = "Primary"')
    if atomic is not None:
        lines.append(f"i:Sc/{name}/OnlyIncludeParticlesOfAtomicNumber = {atomic}")
    lines += list(extra)
    lines += [
        f's:Sc/{name}/OutputType = "{outtype}"',
        f's:Sc/{name}/OutputFile = "{out}"',
        f's:Sc/{name}/IfOutputFileAlreadyExists = "Overwrite"',
        f'sv:Sc/{name}/Report = 1 "Sum"',
    ]
    return lines


def build(case: int, part: int, kind: str, histories: int) -> tuple[dict, str]:
    ion, e_u = case_ion(case)
    z_p, a = registry(ion)
    e_tot = a * e_u
    thin = case in THIN_CASES
    depth = 20 if thin else 400
    nz_idd, nz_flu = depth, depth // 2
    ecut = cut_electron_mm(case, part)
    reverted = case <= 10 and ecut is not None
    pfilt_1km = (case, part) in PART_CUT_OVERRIDE
    cut_e = "1 km" if ecut is None else f"{fmt(ecut)} mm"
    seed = seed_of(part, case)
    particle = TOPAS_PARTICLE[ion]
    hdr = {
        "evidence": f"V3-009 TOPAS evidence, case {case}, part {part} (seed = 20907000 + 100*part + case).",
        "pcut": f"V3-009 P-CUT, case {case} (CutForElectron {cut_e}), part {part} (seed = 20907000 + 100*part + case).",
        "timing": f"V3-009 TIMING SMOKE (execution only), case {case}, part {part}; no evidence.",
        "p-xs": f"V3-009 P-XS SMOKE (execution only), case {case}, part {part}: the log prints the ion inelastic cross-section dataset; no evidence.",
        "p-filt": f"V3-009 P-FILT SMOKE (execution only), case {case}, part {part}: scorer filters accepted; no evidence.",
    }[kind]
    inp = [
        f"# Native OpenTOPAS 4.3 input. {hdr} No validation claim.",
        "i:Ts/NumberOfThreads = 1",
        f"i:Ts/Seed = {seed}",
        'b:Ts/PauseBeforeQuit = "False"',
        'b:Ts/ShowCPUTime = "True"',
        "i:Ts/TrackingVerbosity = 0",
        "# Step cap raised from the TOPAS default (1e6); any killed track (stderr 'stuck'/'killed') makes the run invalid.",
        "i:Ts/MaxStepNumber = 10000000",
        "",
        f"# Geometry (the sealed ionmc runs): 100 x 100 x {depth} mm G4_WATER box, entrance face at z = 0, beam axis +z through the face centre; world G4_Galactic (no material outside the box).",
        's:Ge/World/Material = "G4_Galactic"',
        "d:Ge/World/HLX = 20 cm",
        "d:Ge/World/HLY = 20 cm",
        "d:Ge/World/HLZ = 60 cm",
        's:Ge/Water/Parent = "World"',
        's:Ge/Water/Type = "TsBox"',
        's:Ge/Water/Material = "G4_WATER"',
        "d:Ge/Water/HLX = 50 mm",
        "d:Ge/Water/HLY = 50 mm",
        f"d:Ge/Water/HLZ = {fmt(depth / 2)} mm",
        f"d:Ge/Water/TransZ = {fmt(depth / 2)} mm",
        's:Ge/Source/Parent = "World"',
        's:Ge/Source/Type = "Group"',
        "d:Ge/Source/TransZ = -5 mm",
        "",
        f"# Source: pencil beam from z = -5 mm along +z, Gaussian lateral sigma {fmt(BEAM_SIGMA_MM)} mm per axis "
        f"(cutoff {fmt(SIGMA_CUTOFF_MM)} mm = 20 sigma, required by TOPAS), no divergence, Gaussian energy spread "
        f"sigma_E = {fmt(SIGMA_E_PERCENT)} % of E_tot. BeamEnergy = TOTAL kinetic energy ({a} x {fmt(e_u)} MeV/u = {fmt(e_tot)} MeV). "
        f"Fully stripped ion (Z = {z_p}, A = {a}) of the ionmc registry.",
        's:So/Beam/Type = "Beam"',
        's:So/Beam/Component = "Source"',
        f's:So/Beam/BeamParticle = "{particle}"',
        f"d:So/Beam/BeamEnergy = {fmt(e_tot)} MeV",
        f"u:So/Beam/BeamEnergySpread = {fmt(SIGMA_E_PERCENT)}",
        's:So/Beam/BeamPositionDistribution = "Gaussian"',
        's:So/Beam/BeamPositionCutoffShape = "Ellipse"',
        f"d:So/Beam/BeamPositionCutoffX = {fmt(SIGMA_CUTOFF_MM)} mm",
        f"d:So/Beam/BeamPositionCutoffY = {fmt(SIGMA_CUTOFF_MM)} mm",
        f"d:So/Beam/BeamPositionSpreadX = {fmt(BEAM_SIGMA_MM)} mm",
        f"d:So/Beam/BeamPositionSpreadY = {fmt(BEAM_SIGMA_MM)} mm",
        's:So/Beam/BeamAngularDistribution = "None"',
        f"i:So/Beam/NumberOfHistoriesInRun = {histories}",
        "",
        (
            "# Physics: the seven modules of the V3-008 FULL bundles (byte-identical line); "
            "CutForElectron = CutForAllParticles = 0.05 mm (P-CUT outcome: the IDD-type bundles revert "
            "from 1 km to 0.05 mm, plan B.7)."
            if reverted
            else "# Physics: the seven modules of the V3-008 FULL bundles (byte-identical line); CutForElectron = 1 km "
            "kept in the P-FILT smoke (its sum-over-Z criterion needs no transported electrons, Z = 0); CutForAllParticles 0.05 mm."
            if pfilt_1km
            else "# Physics: the seven modules of the V3-008 FULL bundles (byte-identical line); delta electrons deposit locally "
            "(CutForElectron = 1 km, except the P-CUT case 14); CutForAllParticles 0.05 mm for all other particles."
        ),
        's:Ph/Default/Type = "Geant4_Modular"',
        FULL_MODULES,
        "d:Ph/Default/CutForAllParticles = 0.05 mm",
        f"d:Ph/Default/CutForElectron = {cut_e}",
        "# Prints the per-particle process list so that the executed module set is verifiable from the log.",
        'b:Ph/ListProcesses = "True"',
        "d:Ph/Default/EMRangeMax = 10 GeV",
        "",
    ]
    outputs: list[str] = []
    scorers: list[str] = []
    inp.append(f"# IDD: energy deposit per 1 mm depth bin over the full 100 x 100 mm cross section ({nz_idd} bins).")
    inp += scorer_block("IDD", "EnergyDeposit", 1, 1, nz_idd, "idd_edep", "csv")
    outputs.append("idd_edep.csv")
    scorers.append(f"IDD: EnergyDeposit (MeV, run total), 1x1x{nz_idd} bins (1 mm; full 100x100 mm cross section); Report Sum")
    inp.append("")
    inp.append(f"# Per-Z fluence, Z = 1..{z_p}, ALL generations (the ionmc z_slice_fluence_request default), {nz_flu} planes of 2 mm.")
    for z in range(1, z_p + 1):
        inp += scorer_block(f"FluZ{z}", "Fluence", 1, 1, nz_flu, f"flu_z{z}", "csv", atomic=z) + [""]
        outputs.append(f"flu_z{z}.csv")
        scorers.append(f"FluZ{z}: Fluence (mm-2, run total), 1x1x{nz_flu} bins (2 mm), all generations, atomic number {z}; Report Sum")
    inp.append(f"# Diagnostic: Z = {z_p} fluence of the PRIMARY generation only (ATT like-for-like uses FluZ{z_p}).")
    inp += scorer_block(f"FluPrimZ{z_p}", "Fluence", 1, 1, nz_flu, f"flu_prim_z{z_p}", "csv", atomic=z_p, gen=True) + [""]
    outputs.append(f"flu_prim_z{z_p}.csv")
    scorers.append(f"FluPrimZ{z_p}: as FluZ{z_p} with OnlyIncludeParticlesOfGeneration = Primary (diagnostic); Report Sum")
    inp.append("# Lateral per-Z fluence, Z = 1 and 2, 20 x 20 bins of 5 mm (+-50 mm) x 2 mm depth planes. Binary, Sum only.")
    for z in LAT_Z:
        inp += scorer_block(f"LatZ{z}", "Fluence", 20, 20, nz_flu, f"lat_z{z}", "Binary", atomic=z) + [""]
        outputs += [f"lat_z{z}.bin", f"lat_z{z}.binheader"]
        scorers.append(f"LatZ{z}: Fluence (mm-2, run total), 20x20x{nz_flu} bins (5 mm x 5 mm x 2 mm), all generations, atomic number {z}; OutputType Binary; Report Sum")
    if kind == "p-filt":
        inp.append("# P-FILT smoke only: further filters and the EnergyFluence scorer (acceptance check).")
        inp += scorer_block("FluChargedAll", "Fluence", 1, 1, nz_flu, "flu_charged_all", "csv",
                            extra=['sv:Sc/FluChargedAll/OnlyIncludeParticlesCharged = 2 "Positive" "Negative"']) + [""]
        inp += scorer_block("EFluZP", "EnergyFluence", 1, 1, nz_flu, "eflu_zp", "csv", atomic=z_p) + [""]
        particle_name = particle  # TOPAS ion name, the same string as the beam line
        inp += scorer_block("FluAncestor", "Fluence", 1, 1, nz_flu, "flu_ancestor", "csv",
                            extra=[f'sv:Sc/FluAncestor/OnlyIncludeIfParticleOrAncestorNamed = 1 "{particle_name}"']) + [""]
        outputs += ["flu_charged_all.csv", "eflu_zp.csv", "flu_ancestor.csv"]
        scorers += [
            "FluChargedAll: Fluence, 1x1x%d, OnlyIncludeParticlesCharged = Positive, Negative (smoke only; Z-filtered sum over Z equals it within MC error)" % nz_flu,
            f"EFluZP: EnergyFluence, atomic number {z_p} (smoke only)",
            f"FluAncestor: Fluence with OnlyIncludeIfParticleOrAncestorNamed = {particle} (smoke only)",
        ]
    inp.append("")
    full_list = FULL_MODULES.split("=", 1)[1].split(None, 1)[1].replace('"', "").replace(" ", ", ")
    cuts = (
        f"CutForAllParticles = 0.05 mm; CutForElectron = {cut_e}"
        + (
            " (P-CUT outcome: IDD-type bundles revert from 1 km to 0.05 mm, plan B.7)"
            if reverted
            else " (P-FILT smoke keeps 1 km: the sum-over-Z criterion needs no transported electrons)"
            if pfilt_1km
            else " (P-CUT case 14, tested against 1 km in case 15)"
            if ecut is not None
            else " (matched electron cut, delta electrons deposit locally)"
        )
        + "; EMRangeMax = 10 GeV; Ts/MaxStepNumber = 1e7"
    )
    role = {
        "evidence": f"reference side of the V3-009 rows, case {case} ({ion} {fmt(e_u)} MeV/u), part {part} of 4 (N_T = 4 x {histories})",
        "pcut": f"P-CUT (CutForElectron {cut_e}), case {case} ({ion} {fmt(e_u)} MeV/u), 1 part",
        "timing": "execution-only timing smoke (wall time, killed tracks, module acceptance); not evidence",
        "p-xs": "execution-only P-XS smoke (the log prints the ion inelastic cross-section dataset); not evidence",
        "p-filt": "execution-only P-FILT smoke (scorer filters accepted; Z-filtered fluence summed over Z vs the charged fluence); not evidence",
    }[kind]
    case_json = {
        "input": "input.txt",
        "physics": [f"Geant4_Modular ({ENGINE}), FULL, byte-identical to the V3-008 FULL bundles: sv:Ph/Default/Modules = 7 {full_list}"],
        "source": f"{particle} ({ion} {fmt(e_u)} MeV/u, Z = {z_p}, A = {a}), BeamEnergy {fmt(e_tot)} MeV total kinetic energy, sigma_E 0.5 % (BeamEnergySpread {fmt(SIGMA_E_PERCENT)} %), Gaussian lateral sigma {fmt(BEAM_SIGMA_MM)} mm per axis, no divergence, from z = -5 mm along +z",
        "geometry": f"G4_WATER box 100 x 100 x {depth} mm (x,y centred on the beam axis; z from 0 to {depth} mm) in a G4_Galactic world 400 x 400 x 1200 mm",
        "materials": "G4_WATER (Geant4 NIST material, I=78 eV, density 1.0 g/cm3); G4_Galactic world",
        "cuts": cuts,
        "histories": histories,
        "seeds": [seed],
        "scorers": scorers,
        "units": "CSV: TOPAS run totals; EnergyDeposit in MeV per bin (divide by histories: MeV per primary per bin); Fluence = step length / bin volume in mm-2 (divide by histories: per primary per mm2; no further volume division). Binary lateral files: x-fastest float64, Sum. Bins 0-based, z from the entrance face, x,y centred on the beam axis",
        "rationale": f"V3-009 plan (validation/plans/v3-009-acceptance.md B.3/B.7/C): {role}; not run before the reviewed seal; outputs not materialized before the ionmc samples are sealed",
        "expected_outputs": outputs,
        "arguments": [],
    }
    return case_json, "\n".join(inp)


def plan() -> list[tuple[int, int, str, int]]:
    out: list[tuple[int, int, str, int]] = []
    for c in sorted(CASES):
        out += [(c, p, "evidence", N_EVIDENCE) for p in EVIDENCE_PARTS]
    out += [(c, 0, "pcut", N_PCUT) for c in sorted(PCUT_CASES)]
    out += [(c, p, k, n) for c, p, k, n in SMOKES]
    return out


def write(out: Path, name: str, case: dict, inp: str) -> None:
    d = out / name
    d.mkdir(parents=True, exist_ok=True)
    (d / "case.json").write_text(json.dumps(case, indent=2, ensure_ascii=False) + "\n")
    (d / "input.txt").write_text(inp.rstrip("\n") + "\n")  # exactly one trailing newline


def generate(out) -> list[tuple[str, int]]:
    out = Path(out)
    made = []
    for c, p, kind, n in plan():
        case, inp = build(c, p, kind, n)
        write(out, bundle_name(c, p), case, inp)
        made.append((bundle_name(c, p), seed_of(p, c)))
    return made


def _dirs(out: Path):
    return sorted(d for d in out.iterdir() if d.is_dir() and d.name.startswith(PREFIX)) if out.is_dir() else []


def bundle_set_digest(out) -> tuple[str, int]:
    lines = []
    for d in _dirs(Path(out)):
        for f in ("case.json", "input.txt"):
            h = hashlib.sha256((d / f).read_bytes()).hexdigest()
            lines.append((f"{REL_PREFIX}/{d.name}/{f}", f"{h}  {REL_PREFIX}/{d.name}/{f}"))
    lines.sort()
    return hashlib.sha256("".join(line + "\n" for _, line in lines).encode()).hexdigest(), len(lines)


def manifest_text(out) -> str:
    out = Path(out)
    bundles = {
        d.name: {f: hashlib.sha256((d / f).read_bytes()).hexdigest() for f in ("case.json", "input.txt")}
        for d in _dirs(out)
    }
    digest, nfiles = bundle_set_digest(out)
    m = {
        "schema": MANIFEST_SCHEMA,
        "generated_from": "gen_v3009_topas_bundles.py",
        "bundle_count": len(bundles),
        "file_count": nfiles,
        "bundle_set_digest": digest,
        "bundles": bundles,
    }
    return json.dumps(m, sort_keys=True, indent=1) + "\n"


def write_manifest(out, path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(manifest_text(out))
    return path


def check(committed, manifest_path=DEFAULT_MANIFEST) -> bool:
    committed, manifest_path = Path(committed), Path(manifest_path)
    with tempfile.TemporaryDirectory() as tmp:
        made = generate(tmp)
        fresh = manifest_text(tmp)
        bad = [
            f"{nm}/{f}"
            for nm, _ in made
            for f in ("case.json", "input.txt")
            if not (committed / nm / f).is_file()
            or (committed / nm / f).read_bytes() != (Path(tmp) / nm / f).read_bytes()
        ]
        names = {nm for nm, _ in made}
        extra = [d.name for d in _dirs(committed) if d.name not in names]
        digest, nfiles = bundle_set_digest(tmp)
    print(f"generated {len(made)} bundles, {nfiles} files; bundle-set digest {digest}")
    for b in bad:
        print("DIFFERS or MISSING:", b)
    for e in extra:
        print("EXTRA committed v3009 bundle:", e)
    mok = manifest_path.is_file() and manifest_path.read_text() == fresh
    print(f"manifest {manifest_path} " + ("matches a fresh regeneration" if mok else "MISSING or DIFFERS"))
    return not bad and not extra and mok


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--manifest", action="store_true")
    ap.add_argument("--manifest-path", type=Path, default=DEFAULT_MANIFEST)
    a = ap.parse_args(argv)
    if a.check:
        return 0 if check(a.out, a.manifest_path) else 1
    if a.manifest:
        print("wrote", write_manifest(a.out, a.manifest_path))
        return 0
    for nm, s in generate(a.out):
        print(s, nm)
    return 0


if __name__ == "__main__":
    sys.exit(main())
