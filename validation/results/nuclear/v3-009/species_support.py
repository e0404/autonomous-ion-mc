"""Dry-build generator of the V3-009 ion species support (decision 0047 section 8, S2c).

Runs the S2b channel generation (``ionmc.nuclear.ion_partition.nucfrg2_channels``, NUCFRG2-type,
transcribed, not reproduced; plan v3-009 amendment A-2) for 4He, 12C and 16O on H, C, N, O, P, Ca
over the 120-node ln grid 10-500 MeV/u, collects every bound fragment (Z_F, A_F) with Z_F >= 2 whose
normalised channel probability (channel sigma scaled so that the kept channels sum to
sigma_R - dropped, divided by sigma_R) is >= P_FLOOR = 1e-3 at any node, iterates the closure
(fragments of Z >= 2 as projectiles) up to generation 3 (0047 section 6) and writes
``species-support.json``.  Projectiles without a registered rms radius are recorded under
``no_radius`` (their own channels are not generated).  Run: ``python species_support.py`` with the
AME2020 file in the cache (``IONMC_CACHE_DIR``).  Not a clinical claim.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

from ionmc.data import cache
from ionmc.data.ame import load_ame2020
from ionmc.nuclear import ion_partition, ion_xs
from ionmc.nuclear.ion_partition import nucfrg2_channels
from ionmc.species import REGISTRY

P_FLOOR = 1.0e-3
N_GRID, E_MIN, E_MAX = 120, 10.0, 500.0
GENERATION_CAP = 3
ELEMENTS = ((1, 1), (6, 12), (7, 14), (8, 16), (15, 31), (20, 40))
PRIMARIES = ((2, 4), (6, 12), (8, 16))
NAMES = {3: "lithium", 4: "beryllium", 5: "boron", 6: "carbon", 7: "nitrogen", 8: "oxygen"}
SYMBOLS = {3: "Li", 4: "Be", 5: "B", 6: "C", 7: "N", 8: "O"}


def grid() -> np.ndarray:
    return np.exp(np.linspace(np.log(E_MIN), np.log(E_MAX), N_GRID))


def support_of(ame, zp: int, ap: int) -> tuple[dict[tuple[int, int], float], list[str]]:
    """Max channel probability per bound (Z_F >= 2) fragment of (zp, ap) over elements and nodes."""
    out: dict[tuple[int, int], float] = {}
    problems: list[str] = []
    for zt, at in ELEMENTS:
        for e in grid():
            try:
                ch = nucfrg2_channels(zp, ap, zt, at, float(e), ame=ame)
            except KeyError as exc:  # projectile without a registered rms radius
                problems.append(f"({zp},{ap}): {exc}")
                return out, sorted(set(problems))
            sig_r = float(
                ion_xs.sigma_r_tripathi(
                    e,
                    zp,
                    ap,
                    zt,
                    at,
                    m_p_mev=ion_xs.nuclear_mass_mev(zp, ap),
                    m_t_mev=ion_xs.nuclear_mass_mev(zt, at),
                )
            )
            if sig_r <= 0.0:  # no reaction at this node (Coulomb barrier): no channels
                continue
            # table normalisation (S2c): kept channels sum to sigma_R - dropped
            scale = (sig_r - ch.dropped_sigma_mb) / float(ch.sigma_mb.sum())
            for (zf, af), s in zip(ch.za, ch.sigma_mb, strict=True):
                if zf >= 2:
                    key = (int(zf), int(af))
                    out[key] = max(out.get(key, 0.0), float(s) * scale / sig_r)
    return out, problems


def main() -> int:
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--out", default=str(Path(__file__).with_name("species-support.json")))
    args = ap_.parse_args()
    ame_path = cache.verify("ame2020-mass", cache.resolve_cache_dir(None))
    ame = load_ame2020(ame_path.read_text(encoding="ascii"))
    probs: dict[tuple[int, int], float] = {}
    level = set(PRIMARIES)
    done: set[tuple[int, int]] = set()
    generations = []
    no_radius: dict[tuple[int, int], str] = {}
    for gen in range(GENERATION_CAP):
        new: set[tuple[int, int]] = set()
        for zp, ap in sorted(level):
            sup, prob = support_of(ame, zp, ap)
            if prob:
                no_radius[(zp, ap)] = prob[0]
            done.add((zp, ap))
            for k, v in sup.items():
                probs[k] = max(probs.get(k, 0.0), v)
                if v >= P_FLOOR and k not in done and k not in PRIMARIES:
                    new.add(k)
        generations.append({"generation": gen, "projectiles": sorted(level)})
        level = {k for k in new if k[0] >= 3 or k in ((2, 3), (2, 4))} - done
        if not level:
            break
    # nuclides already in the stable registry (read, not hard-coded) are not appended again
    existing = {(s.projectile.z, s.projectile.a) for s in REGISTRY if s.projectile is not None}
    first_id = 1 + max(s.id for s in REGISTRY if s.projectile is not None)
    support = sorted(
        k for k, v in probs.items() if v >= P_FLOOR and k[0] >= 3 and k not in existing
    )
    species = []
    for i, (z, a) in enumerate(support):
        e = ame[(z, a)]
        species.append(
            {
                "id": first_id + i,
                "name": f"{NAMES[z]}{a}",
                "symbol": f"{SYMBOLS[z]}{a}",
                "z": z,
                "a": a,
                "atomic_mass_u": float(e.atomic_mass_u) if hasattr(e, "atomic_mass_u") else None,
                "max_channel_probability": probs[(z, a)],
            }
        )
    mod = Path(ion_partition.__file__)
    doc = {
        "p_floor": P_FLOOR,
        "excluded_registered": [list(x) for x in sorted(existing)],
        "grid": {"n": N_GRID, "e_min": E_MIN, "e_max": E_MAX},
        "generation_cap": GENERATION_CAP,
        "elements": [list(x) for x in ELEMENTS],
        "primaries": [list(x) for x in PRIMARIES],
        "generations": generations,
        "ion_partition_sha256": hashlib.sha256(mod.read_bytes()).hexdigest(),
        "ion_xs_sha256": hashlib.sha256(Path(ion_xs.__file__).read_bytes()).hexdigest(),
        "ame2020_sha256": hashlib.sha256(ame_path.read_bytes()).hexdigest(),
        "radius_substituted": {
            f"{s['z']}-{s['a']}": list(ion_xs.nearest_measured(s["z"], s["a"]))
            for s in species
            if ion_xs.is_substituted(s["z"], s["a"])
        },
        "no_radius": {f"{z}-{a}": m for (z, a), m in sorted(no_radius.items())},
        "below_floor": {f"{z}-{a}": v for (z, a), v in sorted(probs.items()) if v < P_FLOOR},
        "species": species,
    }
    Path(args.out).write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps([(s["name"], round(s["max_channel_probability"], 4)) for s in species]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
