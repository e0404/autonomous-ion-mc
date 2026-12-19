"""Raw species-resolved influence data of an ion + nuclear beamlet run (V3-009 S5b, decision 0047
section 13, rule E).

``SpeciesBeamletRaw`` is a :class:`BeamletRaw` whose ``accumulations`` are the COMPOSITE (the exact
int64 sum of the 16 species slices, identical in shape and quanta to the V3-007 representation)
and which carries the 16 slices beside it: ``species_accumulations[k][j]`` is the
:class:`BeamletAccumulation` of slice ``k = 2 (Z - 1) + {0 primary, 1 secondary}`` of beamlet
``j``. Rule E: a transported particle and its cutoff residual deposit into its own (Z, class)
slice; ``nuclear_local`` deposits go to the interacting parent's own (Z, class) slice. Not a
clinical claim.
"""

from __future__ import annotations

from dataclasses import dataclass

from ionmc.transport.tally import BeamletAccumulation, BeamletRaw

__all__ = ["SpeciesBeamletRaw"]


@dataclass
class SpeciesBeamletRaw(BeamletRaw):
    """See the module docstring. ``species_accumulations`` is a tuple of N_SPECIES (16) tuples,
    each with one accumulation per beamlet in beamlet order."""

    species_accumulations: tuple[tuple[BeamletAccumulation, ...], ...] = ()
