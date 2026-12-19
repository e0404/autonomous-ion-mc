# ruff: noqa: E501, UP031
"""A-7 stopping verification: the Bethe-term sizes of the committed stopping module at 500-1000 MeV/u.

For p, He-4, C-12 and O-16 at E/u = 500, 600, 800, 1000 MeV it evaluates the density-effect
correction, the shell, Barkas, Bloch and Mott terms, the Lindhard-Sorensen correction and the
effect of switching the Sternheimer density-effect parameters off, plus the node counts of the
stopping and nuclear log grids at the two table upper edges.  Deterministic (no random numbers, no
data cache).  Not a clinical claim.

    .venv/bin/python validation/plans/v3-009/probes/a7_stop_check.py --out OUT.json
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

import ionmc.physics.projectiles as pj
import ionmc.physics.stopping as st
from ionmc.materials import WATER
from ionmc.nuclear.ion_build import log_grid as nlog
from ionmc.physics.lindhard_sorensen import delta_l_ls


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=None, help="write the numeric results as JSON")
    a = ap.parse_args()
    projectiles = {"p": pj.PROTON, "He4": pj.ALPHA, "C12": pj.CARBON12,
                   "O16": pj._nucleus("oxygen16", "O16", 8, 16, 15.99491461957)}  # fmt: skip
    w0 = dataclasses.replace(WATER, sternheimer=None)
    sp = WATER.sternheimer
    print("water sternheimer", sp)
    x0_bg = 10**sp.x0
    x0_t = 931.49410242 * (math.sqrt(1 + 10 ** (2 * sp.x0)) - 1)
    print("X0 crossing: bg=", x0_bg, "T/u(amu)=", x0_t)
    rows: list[dict[str, Any]] = []
    for name, pr in projectiles.items():
        for e_u in (500.0, 600.0, 800.0, 1000.0):
            e = np.array([e_u])
            b2, bg2, tmax = st.kinematics(e, pr)
            beta = np.sqrt(b2)
            q = np.full(1, float(pr.z)) if pr.z == 1 else st.pierce_blann_charge(beta, pr)
            d = st.density_effect(bg2, WATER)
            c = st.shell_correction_over_z(bg2, WATER)
            bk = st.barkas_term(b2, q, WATER)
            bl = st.bloch_term(b2, q)
            mott = 0.5 * math.pi * st.ALPHA_FS * beta * q if pr.z >= 2 else 0 * beta
            ls = delta_l_ls(np.full(1, float(pr.z)), beta)
            l0 = 0.5 * np.log(2 * st.ELECTRON_MASS_MEV * bg2 * tmax / (78e-6) ** 2) - b2
            lt = l0 - d / 2 - c + bk + bl + mott
            s1 = st.bethe_mass_stopping(e, pr, WATER)
            s0 = st.bethe_mass_stopping(e, pr, w0)
            wh = 1.8 / np.sqrt(b2 / (st.ALPHA_FS**2 * 1))
            row = {
                "projectile": name, "e_per_u_mev": e_u, "gamma": float(1 + e_u * pr.a / pr.mass_mev),
                "bg": float(np.sqrt(bg2)[0]), "x": float(0.5 * np.log10(bg2)[0]),
                "delta": float(d[0]), "s_with_over_without_density_minus_1": float((s1 / s0 - 1)[0]),
                "l": float(lt[0]), "shell_c_over_z": float(c[0]), "barkas": float(bk[0]),
                "bloch": float(bl[0]), "mott": float(mott[0]), "ls": float(ls[0]),
                "ls_minus_bloch_mott_over_l": float(((ls - bl - mott) / lt)[0]),
                "w_h": float(wh[0]), "q_over_z_minus_1": float((q / pr.z - 1)[0]),
            }  # fmt: skip
            rows.append(row)
            print(
                f"{name:4s} {e_u:6.0f} gam={row['gamma']:.4f} bg={row['bg']:.4f} X={row['x']:.4f} "
                f"delta={row['delta']:.5f} S(d)/S(nod)-1={row['s_with_over_without_density_minus_1']:+.2e} "
                f"L={row['l']:.4f} C/Z={row['shell_c_over_z']:.2e} qL1={row['barkas']:.2e} "
                f"Bloch={row['bloch']:.2e} Mott={row['mott']:.2e} LS={row['ls']:.2e} "
                f"(LS-BM)/L={row['ls_minus_bloch_mott_over_l']:+.2e} W_H={row['w_h']:.4f} "
                f"q/z-1={row['q_over_z_minus_1']:.1e}"
            )
    g2 = st.log_grid(1.0, 500.0, 200)
    g3 = st.log_grid(1.0, 1000.0, 200)
    print("stopping grid sizes", g2.size, g3.size, "common nodes (bitwise):",
          np.intersect1d(g2, g3).size)  # fmt: skip
    n2 = nlog(10.0, 500.0, 120)
    n3 = nlog(10.0, 1000.0, 140)
    n3b = nlog(10.0, 1000.0, 141)
    step = float(np.diff(np.log(n2))[0])
    c23, c23b = int(np.intersect1d(n2, n3).size), int(np.intersect1d(n2, n3b).size)
    print("nuclear grid 120 nodes step(ln)=", step, "common with 140/141:", c23, c23b)
    step_dec = math.log10(50) / 119
    print("v2 nuclear step decades", step_dec, " ->1000 needs", 2 / step_dec + 1, "nodes; z1:",
          3 / (math.log10(500) / 159) + 1)  # fmt: skip
    if a.out:
        doc = {
            "probe": "a7_stop_check",
            "sternheimer_x0": float(sp.x0), "x0_crossing_bg": x0_bg, "x0_crossing_t_per_u_mev": x0_t,
            "points": rows,
            "grids": {"stopping_500_nodes": int(g2.size), "stopping_1000_nodes": int(g3.size),
                      "stopping_common_bitwise": int(np.intersect1d(g2, g3).size),
                      "nuclear_120_step_ln": step, "nuclear_common_with_140": c23,
                      "nuclear_common_with_141": c23b,
                      "v2_nuclear_step_decades": step_dec,
                      "v2_nodes_needed_to_1000": 2 / step_dec + 1},
        }  # fmt: skip
        a.out.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
