"""QUAL-5 report (plan v3-009; LV report, nothing asserted): lambda_water for 12C at 200 MeV/u and
16O at 400 MeV/u, lambda = 1 / (n_H2O (2 sigma_H + sigma_O)), n_H2O = 3.3428e22 cm^-3 (ENG, liquid
water at 1 g/cm3), against the research note's 20.2 cm and 17.3 cm (R:60-67 [M]).  The Tripathi
sigma_R is that of ``ionmc.nuclear.ion_xs`` (decision 0047 section 2); Kox/Sihver are report-only
theory rows not implemented here.  Not a clinical claim.
"""

from __future__ import annotations

from ionmc.nuclear import ion_xs

N_H2O = 3.3428e22


def main() -> None:
    for z, a, e, ref in ((6, 12, 200.0, 20.2), (8, 16, 400.0, 17.3)):
        mp = ion_xs.nuclear_mass_mev(z, a)
        s = {
            t: float(
                ion_xs.sigma_r_tripathi(
                    e, z, a, *t_za, m_p_mev=mp, m_t_mev=ion_xs.nuclear_mass_mev(*t_za)
                )
            )
            for t, t_za in (("H", (1, 1)), ("O", (8, 16)))
        }
        lam = 1.0 / (N_H2O * (2 * s["H"] + s["O"]) * 1e-27)
        print(f"{z}-{a} {e} MeV/u: sigma_H {s['H']:.1f} mb, sigma_O {s['O']:.1f} mb, ")
        print(f"  lambda_water {lam:.2f} cm (research note {ref} cm)")


if __name__ == "__main__":
    main()
