"""Reproduce the CURRENT module's QUAL-6 record (qual6-attempt-3.json): NUCFRG2-type model vs the
TP-3533 printed NUCFRG2 column, no N_R; prints JSON.  Reads the AME2020 file from IONMC_CACHE_DIR.

Attempt history: attempt 1 (never committed module: shift-to-A_F-1 unbound rule, mean-E_x), 5/12;
attempt 2 (commit 793cf8df: after-split unbound rule, mean-E_x), 4/12, superseded; attempt 3
(S2b fix 1: branch-wise E_x, eq.(23)), this script.  Not a clinical claim.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

from ionmc.data import ame, cache
from ionmc.nuclear.ion_partition import nucfrg2_channels

CASES = [
    ((6, 12), (6, 12), 250.0, (6, 11), 56.19),
    ((6, 12), (6, 12), 250.0, (5, 10), 57.46),
    ((6, 12), (6, 12), 250.0, (4, 7), 20.37),
    ((6, 12), (6, 12), 250.0, (3, 6), 30.80),
    ((6, 12), (6, 12), 403.0, 5, 114.62),
    ((6, 12), (6, 12), 403.0, 4, 40.79),
    ((6, 12), (6, 12), 418.0, 5, 114.50),
    ((5, 11), (6, 12), 326.0, 4, 99.31),
    ((8, 16), (6, 12), 441.0, 7, 133.8),
    ((8, 16), (6, 12), 441.0, 6, 111.3),
    ((8, 16), (6, 12), 491.0, 5, 75.5),
    ((8, 16), (6, 12), 491.0, 4, 32.8),
]


def load_ame() -> dict:
    path = cache.verify("ame2020-mass", cache.resolve_cache_dir())
    return ame.load_ame2020(Path(path).read_text())


def rows(table: dict) -> list[dict]:
    out = []
    for proj, targ, e, q, printed in CASES:
        c = nucfrg2_channels(*proj, *targ, e, ame=table)
        if isinstance(q, tuple):
            sel = (c.za[:, 0] == q[0]) & (c.za[:, 1] == q[1])
        else:
            sel = c.za[:, 0] == q
        ours = float(c.sigma_mb[sel].sum())
        rel = ours / printed - 1.0
        out.append(
            {
                "projectile": list(proj),
                "target": list(targ),
                "e_mev_per_u": e,
                "quantity": list(q) if isinstance(q, tuple) else f"Z={q}",
                "ours_mb": ours,
                "printed_mb": printed,
                "rel_diff": rel,
                "pass_10pct": abs(rel) <= 0.10,
            }
        )
    return out


if __name__ == "__main__":
    r = rows(load_ame())
    json.dump(r, sys.stdout, indent=1)
    print()
