# ruff: noqa: E501
"""CONS-5 attribution probe: ion + nuclear event sampling only (no transport).

For every (projectile, target element, E/u) point it samples ``--n`` events with the committed
event model on the frozen nuclear table and reports the failure rate per event, the mean number of
draws, the above-domain pieces per event (E/A > 500 MeV/u), the protons above 250 MeV and the most
frequent failing channels.  Fixed seed 12345 (default generator, one stream over all points in the
loop order below), default 1500 events.  Not a clinical claim.

    IONMC_CACHE_DIR=.ionmc-cache/ionmc-data .venv/bin/python \
        validation/plans/v3-009/probes/cons5_probe.py --n 1500 --out OUT.json
"""

from __future__ import annotations

import argparse
import collections
import json
from pathlib import Path

import numpy as np

from ionmc.config import _ion_targets
from ionmc.nuclear.ion_events import SPECIES_NEUTRON, IonKinematics, sample_ion_event
from ionmc.nuclear.ion_tables import NuclearIonTable

TABLE_ID = "ca653279b480d10806985603705784b31a602298be45d8557dd56238bbc74706"
SEED = 12345
PROJECTILES = [(6, 12), (8, 16), (2, 4)]
ELEMENTS = ["H", "O"]
ENERGIES = [400, 300, 200, 100, 50, 20]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--n", type=int, default=1500, help="events per point (default 1500)")
    ap.add_argument("--cache", type=Path, default=None, help="cache dir (default IONMC_CACHE_DIR)")
    ap.add_argument("--out", type=Path, default=None, help="write the numeric results as JSON")
    a = ap.parse_args()
    n_ev = a.n
    t = NuclearIonTable.load(TABLE_ID, a.cache)
    kin = IonKinematics.from_sidecar(t.info)
    tg = _ion_targets(t)
    rng = np.random.default_rng(SEED)
    rows: list[dict[str, object]] = []
    for zp, ap_ in PROJECTILES:
        for el in ELEMENTS:
            for e in ENERGIES:
                if (zp, ap_) == (2, 4) and e > 250:
                    continue
                try:
                    if t.sigma_rate(zp, ap_, el, e) <= 0:
                        print(zp, ap_, el, e, "zero rate")
                        rows.append(
                            {"z": zp, "a": ap_, "target": el, "e_per_u": e, "zero_rate": True}
                        )
                        continue
                except Exception as ex:  # noqa: BLE001  (a point outside the table)
                    print(zp, ap_, el, e, ex)
                    rows.append({"z": zp, "a": ap_, "target": el, "e_per_u": e, "error": str(ex)})
                    continue
                fail = 0
                above: collections.Counter[tuple[int, int]] = collections.Counter()
                p250 = 0
                draws = 0
                failch: collections.Counter[object] = collections.Counter()
                for _ in range(n_ev):
                    cache: dict[tuple[object, object], float] = {}

                    def uni(a_: object, s_: object, cache: dict = cache) -> float:  # type: ignore[type-arg]
                        k = (a_, s_)
                        if k not in cache:
                            cache[k] = float(rng.random()) or 1e-300
                        return cache[k]

                    ev = sample_ion_event(
                        t, zp, ap_, el, tg[el], e * ap_, (0.0, 0.0, 1.0), uni, kin
                    )
                    draws += ev.n_draws
                    if ev.status != "ok":
                        fail += 1
                        failch[(ev.za_f, ev.counts)] += 1
                        continue
                    for pr in ev.products:
                        if pr.species_id == SPECIES_NEUTRON:
                            continue
                        if pr.t_lab_mev / pr.a > 500.0:
                            above[(pr.z, pr.a)] += 1
                        elif (pr.z, pr.a) == (1, 1) and pr.t_lab_mev > 250:
                            p250 += 1
                top_above = dict(above.most_common(4))
                print(
                    f"{zp},{ap_} on {el} E/A={e}: fail/ev={fail / n_ev:.4f} "
                    f"mean_draws={draws / n_ev:.2f} above/ev={sum(above.values()) / n_ev:.4f} "
                    f"{top_above} p250/ev={p250 / n_ev:.3f} topfail={failch.most_common(3)}",
                    flush=True,
                )
                rows.append(
                    {
                        "z": zp,
                        "a": ap_,
                        "target": el,
                        "e_per_u": e,
                        "n_events": n_ev,
                        "fail_per_event": fail / n_ev,
                        "mean_draws": draws / n_ev,
                        "above_domain_per_event": sum(above.values()) / n_ev,
                        "above_domain_top": {f"{k[0]},{k[1]}": v for k, v in top_above.items()},
                        "protons_250_to_500_per_event": p250 / n_ev,
                        "top_failing_channels": [[repr(k), v] for k, v in failch.most_common(3)],
                    }
                )
    if a.out:
        doc = {"probe": "cons5_probe", "table_id": TABLE_ID, "seed": SEED, "n_events": n_ev,
               "points": rows}  # fmt: skip
        a.out.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
