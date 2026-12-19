# ruff: noqa: E501
"""CONS-5 attribution probe: nuclear-ion channel statistics (table channel draw only).

For each (projectile, target, E/u) it draws 20000 channels from the frozen nuclear table and
reports the effective cross section, the mean charge loss, the probability of full disintegration
(0, 0), the mean number of proton pieces and the four most frequent (Z, A) channels.  Fixed seed 7
(default generator, one stream over all points).  Not a clinical claim.

    IONMC_CACHE_DIR=.ionmc-cache/ionmc-data .venv/bin/python \
        validation/plans/v3-009/probes/cons5_chan.py --out OUT.json
"""

from __future__ import annotations

import argparse
import collections
import json
from pathlib import Path

import numpy as np

from ionmc.nuclear.ion_tables import NuclearIonTable

TABLE_ID = "ca653279b480d10806985603705784b31a602298be45d8557dd56238bbc74706"
SEED = 7
N_DRAWS = 20000


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cache", type=Path, default=None, help="cache dir (default IONMC_CACHE_DIR)")
    ap.add_argument("--out", type=Path, default=None, help="write the numeric results as JSON")
    a = ap.parse_args()
    t = NuclearIonTable.load(TABLE_ID, a.cache)
    rng = np.random.default_rng(SEED)
    rows: list[dict[str, object]] = []
    for zp, ap_ in [(6, 12), (8, 16), (2, 4)]:
        for el in ["H", "O"]:
            for e0 in [400, 200, 50]:
                e = 220 if (zp, ap_) == (2, 4) and e0 > 250 else e0
                dz: list[int] = []
                full = 0
                npr: list[int] = []
                c: collections.Counter[tuple[int, int]] = collections.Counter()
                for _ in range(N_DRAWS):
                    _node, za, cnt = t.sample_event_channel(
                        zp, ap_, el, e, rng.random(), rng.random(), rng.random()
                    )
                    dz.append(zp - za[0])
                    full += za == (0, 0)
                    npr.append(cnt[1])
                    c[za] += 1
                sig = t.sigma_rate(zp, ap_, el, e)
                print(
                    f"{zp},{ap_} {el} {e}: sig_eff={sig:.0f} mb, <dZ>={np.mean(dz):.2f}, "
                    f"P(full)={full / N_DRAWS:.3f}, <n_p pieces>={np.mean(npr):.2f}, "
                    f"top={c.most_common(4)}"
                )
                rows.append(
                    {
                        "z": zp,
                        "a": ap_,
                        "target": el,
                        "e_per_u": e,
                        "n_draws": N_DRAWS,
                        "sigma_eff_mb": float(sig),
                        "mean_dz": float(np.mean(dz)),
                        "p_full_disintegration": full / N_DRAWS,
                        "mean_proton_pieces": float(np.mean(npr)),
                        "top_channels": [[list(k), v] for k, v in c.most_common(4)],
                    }
                )
    if a.out:
        doc = {"probe": "cons5_chan", "table_id": TABLE_ID, "seed": SEED, "n_draws": N_DRAWS,
               "points": rows}  # fmt: skip
        a.out.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
