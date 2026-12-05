"""Projectile definitions: charge, mass number and nuclear mass.

Nuclear masses [MeV/c2]. Proton, deuteron, triton and alpha are the CODATA 2018 values
(Tiesinga et al., Rev. Mod. Phys. 93 (2021) 025010; proton 938.27208816, electron
0.51099895 MeV/c2, atomic mass unit 931.49410242 MeV/c2). Helium-3, carbon-12 and oxygen-16
are computed from the AME2020 atomic masses (Wang et al., Chin. Phys. C 45 (2021) 030003;
3.01602932008, 12 (exact) and 15.99491461957 u) minus Z electron masses, neglecting the
electron binding energy.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

ELECTRON_MASS_MEV = 0.51099895000
AMU_MEV = 931.49410242


@dataclass(frozen=True)
class Projectile:
    """Ion: charge number ``z``, mass number ``a``, nuclear mass ``mass_mev`` [MeV/c2]."""

    name: str
    symbol: str
    z: int
    a: int
    mass_mev: float

    def __post_init__(self) -> None:
        for field_name in ("name", "symbol"):
            value = getattr(self, field_name)
            if not isinstance(value, str) or not value.strip():
                raise ValueError(f"projectile {field_name} must be a non-empty string")
        for field_name in ("z", "a"):
            value = getattr(self, field_name)
            if isinstance(value, bool) or not isinstance(value, int):
                raise ValueError(f"projectile {field_name} must be an integer, got {value!r}")
        if not 1 <= self.z <= self.a:
            raise ValueError(f"projectile needs 1 <= z <= a, got z={self.z}, a={self.a}")
        if (
            isinstance(self.mass_mev, bool)
            or not isinstance(self.mass_mev, int | float)
            or not math.isfinite(self.mass_mev)
            or self.mass_mev <= 0.0
        ):
            raise ValueError(f"projectile mass must be finite and > 0, got {self.mass_mev!r}")
        if abs(self.mass_mev / (self.a * AMU_MEV) - 1.0) > 0.02:
            raise ValueError(
                f"projectile mass {self.mass_mev} MeV/c2 is inconsistent with mass number {self.a}"
            )


def _nucleus(name: str, symbol: str, z: int, a: int, atomic_mass_u: float) -> Projectile:
    mass = atomic_mass_u * AMU_MEV - z * ELECTRON_MASS_MEV
    return Projectile(name, symbol, z, a, mass)


PROTON = Projectile("proton", "p", 1, 1, 938.27208816)
DEUTERON = Projectile("deuteron", "d", 1, 2, 1875.61294257)
TRITON = Projectile("triton", "t", 1, 3, 2808.92113298)
HELIUM3 = _nucleus("helium3", "He3", 2, 3, 3.01602932008)
ALPHA = Projectile("alpha", "He4", 2, 4, 3727.3794066)
CARBON12 = _nucleus("carbon12", "C12", 6, 12, 12.0)
OXYGEN16 = _nucleus("oxygen16", "O16", 8, 16, 15.99491461957)

# V3-009 (decision 0047 section 8): fragment species appended to the registry, frozen from the
# calibrated channel table's closed support with P_FLOOR = 1e-3 (validation/results/nuclear/v3-009/
# species-support.json, driver species_support.py); atomic masses from AME2020 mass_1.mas20.txt
# (sha256 e8599c6d7f724fac91934e59f1b9de8fb8f63e820f4b39456b790665ed2a3307), asserted against the
# cached file by the data-gated tests. Not in PROJECTILES: they are never beam projectiles.
FRAGMENT_PROJECTILES: tuple[Projectile, ...] = (
    _nucleus("lithium6", "Li6", 3, 6, 6.01512288742),
    _nucleus("lithium7", "Li7", 3, 7, 7.016003434259999),
    _nucleus("lithium8", "Li8", 3, 8, 8.022486244),
    _nucleus("lithium9", "Li9", 3, 9, 9.026790191),
    _nucleus("beryllium7", "Be7", 4, 7, 7.016928714),
    _nucleus("beryllium9", "Be9", 4, 9, 9.012183062),
    _nucleus("beryllium10", "Be10", 4, 10, 10.013534691999999),
    _nucleus("beryllium11", "Be11", 4, 11, 11.02166108),
    _nucleus("beryllium12", "Be12", 4, 12, 12.026922082),
    _nucleus("boron10", "B10", 5, 10, 10.012936862),
    _nucleus("boron11", "B11", 5, 11, 11.009305165999999),
    _nucleus("boron12", "B12", 5, 12, 12.014352638),
    _nucleus("boron13", "B13", 5, 13, 13.017779981),
    _nucleus("carbon10", "C10", 6, 10, 10.016853217),
    _nucleus("carbon11", "C11", 6, 11, 11.011432596999999),
    _nucleus("carbon13", "C13", 6, 13, 13.00335483534),
    _nucleus("carbon14", "C14", 6, 14, 14.00324198862),
    _nucleus("nitrogen12", "N12", 7, 12, 12.01861318),
    _nucleus("nitrogen13", "N13", 7, 13, 13.005738608999998),
    _nucleus("nitrogen14", "N14", 7, 14, 14.00307400425),
    _nucleus("nitrogen15", "N15", 7, 15, 15.00010889827),
    _nucleus("oxygen13", "O13", 8, 13, 13.024815435),
    _nucleus("oxygen14", "O14", 8, 14, 14.008596705999999),
    _nucleus("oxygen15", "O15", 8, 15, 15.003065635999999),
)

PROJECTILES: dict[str, Projectile] = {
    p.name: p for p in (PROTON, DEUTERON, TRITON, HELIUM3, ALPHA, CARBON12, OXYGEN16)
}
