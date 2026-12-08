# ruff: noqa: E501, UP031
"""NUCFRG2 missed-region check: impact-parameter shares of the full-disintegration channel.

For six projectile / target / energy systems it integrates, per reading, the geometric area, the
ablation-top and total-top impact-parameter bins of the committed partition module (hard radii,
Coulomb-corrected envelope, delta-A curves for the two weights 1 and 0) and compares the resulting
full-disintegration share (reading T: committed; reading B: ablation top only) with the module's
(0, 0) channel cross section.  Deterministic (no random numbers); reads the AME2020 mass table from
the data cache.  Not a clinical claim.

    IONMC_CACHE_DIR=.ionmc-cache/ionmc-data .venv/bin/python \
        validation/plans/v3-009/probes/missed_region_check.py --out OUT.json
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

import ionmc.nuclear.ion_partition as ip
from ionmc.data import ame, cache

SYSTEMS = [(6, 12, 8, 16, 250.0), (6, 12, 8, 16, 400.0), (2, 4, 8, 16, 250.0),
           (2, 4, 8, 16, 400.0), (8, 16, 8, 16, 250.0), (6, 12, 6, 12, 250.0)]  # fmt: skip


def shares(zp: int, ap: int, zt: int, at: int, e: float) -> dict[str, float]:
    r_p = ip.hard_radius_fm(zp, ap, is_target=False)
    r_t = ip.hard_radius_fm(zt, at, is_target=True)
    nodes = ip.r_nodes(r_p, r_t)
    e_i = e * ap * at / (ap + at)
    out: dict[str, float] = {"r_p": r_p, "r_t": r_t}
    acc = {"geo": 0.0, "tot_top": 0.0, "abr_top": 0.0, "bins": 0.0, "below": 0.0, "total": 0.0}
    abrmax = 0.0
    for w in (1.0, 0.0):
        _, da_n = ip.delta_a_curve(ap, r_p, r_t, e, nodes, w)
        e_tot = np.maximum(e_i - 5.0 * da_n, 0.05 * e_i)
        b2 = np.maximum(nodes * (nodes - zp * zt * ip.E2_MEV_FM / e_tot), 0.0)
        env = np.minimum.accumulate(b2[::-1])[::-1]
        area = math.pi * np.diff(env)
        mid = 0.5 * (nodes[:-1] + nodes[1:])
        abr_m, da_m = ip.delta_a_curve(ap, r_p, r_t, e, mid, w)
        k = np.rint(da_m)
        abrmax = max(abrmax, float(abr_m.max()))
        geo = math.pi * float(env[0]) if r_t > r_p else 0.0
        acc["geo"] += 0.5 * geo
        acc["tot_top"] += 0.5 * float(area[k >= ap].sum())
        acc["abr_top"] += 0.5 * float(area[abr_m >= ap - 0.5].sum())
        acc["bins"] += 0.5 * float(area[(k >= 1) & (k < ap)].sum())
        acc["below"] += 0.5 * float(area[k < 1].sum())
        acc["total"] += 0.5 * math.pi * float(env[-1])
    a = {kk: v * 10 for kk, v in acc.items()}  # mb
    # reading T (committed): full = geo + tot_top (r_P < r_T); reading B: full = geo + abr_top
    pt = r_t > r_p
    full_t = a["geo"] + (a["tot_top"] if pt else 0)
    full_b = a["geo"] + (a["abr_top"] if pt else 0)
    out.update(a)
    out["abr_max"] = abrmax
    out["shareT"] = full_t / (full_t + a["bins"])
    out["shareB"] = full_b / (full_b + a["bins"])
    out["geo_share_of_total"] = a["geo"] / a["total"]
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cache", type=Path, default=None, help="cache dir (default IONMC_CACHE_DIR)")
    ap.add_argument("--out", type=Path, default=None, help="write the numeric results as JSON")
    a = ap.parse_args()
    tab = ame.load_ame2020(
        Path(cache.verify("ame2020-mass", cache.resolve_cache_dir(a.cache))).read_text()
    )
    rows: list[dict[str, Any]] = []
    for sysd in SYSTEMS:
        s = shares(*sysd)
        c = ip.nucfrg2_channels(*sysd, ame=tab)
        za = [tuple(x) for x in c.za.tolist()]

        def part(z: int, a_: int, za: list = za, c: object = c) -> float:  # type: ignore[type-arg]
            return float(
                sum(sg for (zz, aa), sg in zip(za, c.sigma_mb, strict=True) if (zz, aa) == (z, a_))
            )  # type: ignore[attr-defined]

        f00 = part(0, 0)
        tot = float(c.sigma_mb.sum())
        print(
            sysd, "rP=%.3f rT=%.3f" % (s["r_p"], s["r_t"]),
            "geo=%.2f tot_top=%.1f abr_top=%.2f bins=%.1f below=%.1f total=%.1f abrmax=%.2f"
            % (s["geo"], s["tot_top"], s["abr_top"], s["bins"], s["below"], s["total"], s["abr_max"]),
            "shareT=%.3f shareB=%.4f geo/total=%.4f | module (0,0)=%.1f/%.1f=%.3f 11C=%.2f 11B=%.2f"
            % (s["shareT"], s["shareB"], s["geo_share_of_total"], f00, tot, f00 / tot,
               part(6, 11), part(5, 11)),
        )  # fmt: skip
        rows.append({"system": list(sysd), **s, "module_00_mb": f00, "module_total_mb": tot,
                     "module_00_share": f00 / tot, "module_11C_mb": part(6, 11),
                     "module_11B_mb": part(5, 11)})  # fmt: skip
    if a.out:
        a.out.write_text(json.dumps({"probe": "missed_region_check", "systems": rows},
                                    indent=1, sort_keys=True) + "\n")  # fmt: skip


if __name__ == "__main__":
    main()
