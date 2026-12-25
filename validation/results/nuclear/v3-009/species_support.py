"""Driver of the V3-009 ion species support (decision 0047 section 8, S2c), a thin layer over the
nuclear-ion builder: the support is read from the CALIBRATED channel arrays (same nodes, same
calibration, same normalisation as the table).

For 4He, 12C and 16O on H, C, N, O, P, Ca over the 120-node ln grid 10-500 MeV/u it collects every
bound fragment (Z_F, A_F) with Z_F >= 3 and channel probability (calibrated channel sigma /
sigma_R) >= P_FLOOR = 1e-3 at any node, iterates the closure (fragments of Z >= 2 as projectiles,
generation cap 3, 0047 section 6) and writes ``species-support.json``.  Nuclides already in the
stable registry (read from ``ionmc.species``) are not listed.  Needs the cached sources
(``IONMC_CACHE_DIR``).  The 12C and 4He calibration is derived exactly as in the builder.
Not a clinical claim.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

from ionmc.data import cache
from ionmc.data.ame import load_ame2020
from ionmc.nuclear import ion_build, ion_partition, ion_xs
from ionmc.nuclear import ion_calibration as ic
from ionmc.physics.projectiles import FRAGMENT_PROJECTILES
from ionmc.species import REGISTRY

P_FLOOR = 1.0e-3
N_GRID, E_MIN, E_MAX = 120, 10.0, 500.0
GENERATION_CAP = 3
PRIMARIES = ((2, 4), (6, 12), (8, 16))
NAMES = {3: "lithium", 4: "beryllium", 5: "boron", 6: "carbon", 7: "nitrogen", 8: "oxygen"}
SYMBOLS = {3: "Li", 4: "Be", 5: "B", 6: "C", 7: "N", 8: "O"}
ELEMENTS = ic.ELEMENTS


def compute(cdir: Path) -> dict[str, Any]:
    ame = load_ame2020(cache.verify("ame2020-mass", cdir).read_text(encoding="ascii"))
    grid = ion_build.log_grid(E_MIN, E_MAX, N_GRID)
    pts = ion_build.load_calibration_points(cdir)

    def node_fn(zp: int, ap: int, zt: int, at: int, e: float) -> ic.NodeChannels:
        return ic.channel_node(zp, ap, zt, at, e, ame)

    cals = {k: ic.derive_calibration(*k, pts[k], grid, node_fn) for k in ((2, 4), (6, 12))}
    probs: dict[tuple[int, int], float] = {}
    level, done = set(PRIMARIES), set()
    generations = []
    for gen in range(GENERATION_CAP):
        new: set[tuple[int, int]] = set()
        for zp, ap in sorted(level):
            done.add((zp, ap))
            cal = cals.get((zp, ap))
            for sym, zt, at in ELEMENTS:
                for e in grid:
                    nd = node_fn(zp, ap, zt, at, float(e))
                    if nd.sigma_r_mb <= 0.0:
                        continue
                    s = (
                        ic.calibrated_sigma(cal, sym, zp, nd, float(e))
                        if cal is not None and cal.status == "calibrated"
                        else nd.sigma_mb
                    )
                    for (zf, af), sg in zip(nd.za, s, strict=True):
                        if zf >= 2:
                            key = (int(zf), int(af))
                            probs[key] = max(probs.get(key, 0.0), float(sg) / nd.sigma_r_mb)
        generations.append({"generation": gen, "projectiles": sorted(level)})
        for k, v in probs.items():
            if v >= P_FLOOR and k not in done and k not in PRIMARIES and k[0] >= 2:
                new.add(k)
        level = {k for k in new if k not in done}
        if not level:
            break
    appended = {p.name for p in FRAGMENT_PROJECTILES}  # the list this driver defines
    stable = [s for s in REGISTRY if s.projectile is not None and s.projectile.name not in appended]
    existing = {(s.projectile.z, s.projectile.a) for s in stable if s.projectile is not None}
    first_id = 1 + max(s.id for s in stable)
    support = sorted(
        k for k, v in probs.items() if v >= P_FLOOR and k[0] >= 3 and k not in existing
    )
    species = [
        {
            "id": first_id + i, "name": f"{NAMES[z]}{a}", "symbol": f"{SYMBOLS[z]}{a}",
            "z": z, "a": a, "atomic_mass_u": float(ame[(z, a)].atomic_mass_u),
            "max_channel_probability": probs[(z, a)],
        }
        for i, (z, a) in enumerate(support)
    ]  # fmt: skip
    return {
        "p_floor": P_FLOOR,
        "source": "calibrated channel arrays (ion_build/ion_calibration, amendment A-4 ramp)",
        "excluded_registered": [list(x) for x in sorted(existing)],
        "grid": {"n": N_GRID, "e_min": E_MIN, "e_max": E_MAX},
        "generation_cap": GENERATION_CAP,
        "elements": [[z, a] for _, z, a in ELEMENTS],
        "primaries": [list(x) for x in PRIMARIES],
        "generations": generations,
        "calibration_status": {f"{z}-{a}": c.status for (z, a), c in cals.items()},
        "ion_partition_sha256": hashlib.sha256(
            Path(ion_partition.__file__).read_bytes()
        ).hexdigest(),
        "ion_xs_sha256": hashlib.sha256(Path(ion_xs.__file__).read_bytes()).hexdigest(),
        "ion_calibration_sha256": hashlib.sha256(Path(ic.__file__).read_bytes()).hexdigest(),
        "ame2020_sha256": hashlib.sha256(
            cache.verify("ame2020-mass", cdir).read_bytes()
        ).hexdigest(),
        "radius_substituted": {
            f"{s['z']}-{s['a']}": list(ion_xs.nearest_measured(s["z"], s["a"]))
            for s in species
            if ion_xs.is_substituted(s["z"], s["a"])
        },
        "below_floor": {f"{z}-{a}": v for (z, a), v in sorted(probs.items()) if v < P_FLOOR},
        "species": species,
    }


def main() -> int:
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--out", default=str(Path(__file__).with_name("species-support.json")))
    args = ap_.parse_args()
    doc = compute(cache.resolve_cache_dir())
    Path(args.out).write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps([(s["name"], round(s["max_channel_probability"], 4)) for s in doc["species"]]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
