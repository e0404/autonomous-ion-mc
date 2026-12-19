"""Synthetic in-memory qualified ion table and helpers for the V3-009 S3a tests and records.

ONE definition used by ``tests/ionmc/test_v3_009_ion_events.py``, the loader tests and the record
generator ``s3a_records.py`` (its sha256 is bound in every S3a record).  The S2c builder's pure
``build_ion_arrays`` on a tiny grid with a synthetic AME (exact registry masses, liquid-drop binding
elsewhere); no data or cache dependency.  Fixture numbers, not physics results.  Not a clinical
claim.
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np

from ionmc.data.ame import ELECTRON_MASS_MEV, U_MEV, AmeEntry, nuclear_mass_mev
from ionmc.nuclear import ion_build as B
from ionmc.nuclear import ion_calibration as ic
from ionmc.nuclear import ion_xs
from ionmc.nuclear.ion_events import IonEvent, IonKinematics, TargetNuclide, sample_ion_event
from ionmc.nuclear.ion_tables import NuclearIonTable
from ionmc.species import REGISTRY

M_H, M_N = 1.00782503223, 1.00866491588  # atomic masses [u]
PROJ = ((2, 4), (6, 12), (8, 16))
ELEMENT_NUCLIDE = {sym: (z, a) for sym, z, a in ic.ELEMENTS}  # H 1H, C 12C, N 14N, O 16O, ...
E_PER_U = 250.0


def _binding(z: int, a: int) -> float:  # liquid drop [MeV]; synthetic fixture only
    n = a - z
    if a < 2:
        return 0.0
    pair = 0.0 if (z % 2) != (n % 2) else (1 if z % 2 == 0 else -1) * 11.18 / math.sqrt(a)
    b = (
        15.75 * a - 17.8 * a ** (2 / 3) - 0.711 * z * (z - 1) / a ** (1 / 3)
        - 23.7 * (a - 2 * z) ** 2 / a + pair
    )  # fmt: skip
    return max(b, 0.0)


def _synthetic_ame() -> dict[tuple[int, int], AmeEntry]:
    exact = {(0, 1): M_N, (1, 1): M_H}
    for s in REGISTRY:
        if s.projectile is not None:
            p = s.projectile
            exact[p.z, p.a] = (p.mass_mev + p.z * ELECTRON_MASS_MEV) / U_MEV
    out = {}
    for a in range(1, 41):
        for z in range(0, min(a, 20) + 1):
            u = exact.get((z, a), z * M_H + (a - z) * M_N - _binding(z, a) / U_MEV)
            out[z, a] = AmeEntry(z, a, "X", 0.0, 0.0, u, 0.0, False)
    return out


class World:
    """Synthetic qualified table, masses and target nuclides."""

    def __init__(self) -> None:
        self.ame = _synthetic_ame()
        opts = B.IonBuildOptions(n_grid=5, z1_n_grid=4, require_closure=False, calibrated=())
        arrays, meta = B.build_ion_arrays(list(PROJ), ic.ELEMENTS, opts, self.ame, {})
        assert all(meta["flags"].values())
        info = {
            "table_id": "synthetic",
            "projectiles": [list(p) for p in PROJ],
            "elements": [{"symbol": s, "z": z, "a": a} for s, z, a in ic.ELEMENTS],
            "kinematics": {
                "sigma0_mev_c": ion_xs.SIGMA0_MEV_C,
                "sigma_d_mev_c": ion_xs.SIGMA_D_MEV_C,
                "parallel_shift_mev_c": ion_xs.PARALLEL_SHIFT_MEV_C,
                "redraw_max": 16,
            },
        }
        self.arrays, self.meta, self.opts = arrays, meta, opts
        self.table = NuclearIonTable(info, arrays, Path("synthetic"))
        self.kin = IonKinematics.from_sidecar(self.table.info)
        self.targets = {
            sym: TargetNuclide(z, a, self.mass(z, a)) for sym, (z, a) in ELEMENT_NUCLIDE.items()
        }

    def mass(self, z: int, a: int) -> float:
        """Test-local nuclear mass from the synthetic AME (independent of the registry)."""
        return nuclear_mass_mev(self.ame, z, a)

    def events(
        self,
        zp: int,
        ap: int,
        element: str,
        e_per_u: float,
        n: int,
        seed: int,
        kin: IonKinematics | None = None,
        **forced: Any,
    ) -> list[IonEvent]:
        rng = np.random.default_rng(seed)

        def uni(_attempt: int, _slot: int) -> float:
            return 1.0 - float(rng.random())

        return [
            sample_ion_event(
                self.table, zp, ap, element, self.targets[element], e_per_u * ap,
                (0.0, 0.0, 1.0), uni, kin or self.kin, self.mass, **forced,
            )
            for _ in range(n)
        ]  # fmt: skip


FORCED = {(6, 12): ((5, 11), (0, 1, 0, 0, 0, 0)), (8, 16): ((8, 15), (1, 0, 0, 0, 0, 0))}


def boost(e: float, pz: float, y: float) -> tuple[float, float]:
    """Lorentz boost of ``(E, p_z)`` along z with rapidity ``y``."""
    return e * math.cosh(y) + pz * math.sinh(y), pz * math.cosh(y) + e * math.sinh(y)
