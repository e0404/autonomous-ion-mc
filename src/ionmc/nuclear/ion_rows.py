"""Macroscopic interaction rows of the ion nuclear model (decision 0047 sections 6, 14; row CAP-9).

``ion_material_rows`` turns the effective cross sections of a :class:`NuclearIonTable` into the
per-mass macroscopic rate of one transported projectile species in one material::

    Sigma_mass(E/A) = N_A 1e-27 sum_i w_i sigma_eff,i(E/A) / A_i      [cm2/g]

with ``w_i`` the mass fraction and ``A_i`` the molar mass of element ``i`` (``materials.ELEMENTS``,
never the table's nuclide mass), ``sigma_eff = sigma_R - dropped`` in mb (S2c fix 3: the dropped
share is excluded, not redistributed).  Hydrogen is included.  The runtime multiplies the row by
the voxel density; the element fractions do not depend on it.  ``cum_fraction`` is the cumulative
element-selection probability ``w_i sigma_eff,i / A_i`` over the elements of the material in the
table's element order (last row exactly 1; a zero-rate node has all-zero rows).  Below the 10 MeV/u
table floor the rate is 0 (declared: the runtime does not look up).  Not a clinical claim.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from ionmc._frozen import freeze_array
from ionmc.errors import UnsupportedCombinationError
from ionmc.materials import ELEMENTS, Material
from ionmc.nuclear.ion_tables import NuclearIonTable
from ionmc.nuclear.tables import DEFAULT_F_E, majorant

N_A = 6.02214076e23
"""Avogadro constant [1/mol]."""
MB_TO_CM2 = 1.0e-27


@dataclass(frozen=True)
class IonMaterialRows:
    """Rows of one (projectile, material) pair on the table's E/A grid."""

    species_z: int
    species_a: int
    material: str
    grid_e_per_u: NDArray[np.float64]
    sigma_mass_cm2_g: NDArray[np.float64]
    cum_fraction: NDArray[np.float64]
    element_order: tuple[str, ...]
    sigma_hat_window: NDArray[np.float64]
    sigma_hat_end: NDArray[np.float64]
    f_e: float


def ion_material_rows(
    table: NuclearIonTable,
    zp: int,
    ap: int,
    material: Material,
    f_e: float = DEFAULT_F_E,
) -> IonMaterialRows:
    """Macroscopic rows of projectile ``(zp, ap)`` in ``material``.  An element outside the table's
    elements raises ``UnsupportedCombinationError``."""
    p = table.projectiles.index((zp, ap)) if (zp, ap) in table.projectiles else -1
    if p < 0:
        raise UnsupportedCombinationError(f"nuclear-ion table: ({zp},{ap}) is not tabulated")
    for sym in material.mass_fractions:
        if sym not in table.elements:
            raise UnsupportedCombinationError(
                f"element {sym} of material {material.name!r} is not in the nuclear-ion table "
                f"(elements {table.elements})"
            )
    grid = np.asarray(table.arrays["grid_e_per_u"], dtype=np.float64)
    order = tuple(s for s in table.elements if s in material.mass_fractions)
    terms = np.zeros((len(order), grid.size))
    for k, sym in enumerate(order):
        t = table.elements.index(sym)
        w = float(material.mass_fractions[sym])
        terms[k] = N_A * MB_TO_CM2 * w * table.arrays["sigma_eff_mb"][p, t] / ELEMENTS[sym].A_g_mol
    total = terms.sum(axis=0)
    cum_sigma = np.cumsum(terms, axis=0)
    cum = np.where(total > 0.0, cum_sigma / np.where(total > 0.0, total, 1.0), 0.0)
    cum[-1] = np.where(total > 0.0, 1.0, 0.0)
    win, end = majorant(grid, total, f_e)
    return IonMaterialRows(
        zp,
        ap,
        material.name,
        freeze_array(grid, np.float64),
        freeze_array(total, np.float64),
        freeze_array(cum, np.float64),
        order,
        freeze_array(win, np.float64),
        freeze_array(end, np.float64),
        f_e,
    )
