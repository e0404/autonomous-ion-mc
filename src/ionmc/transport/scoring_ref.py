"""Reference (Python, float64) implementation of the scoring-channel hook (decision 0040).

:class:`ReferenceChannelScorer` owns the int64 channel accumulators ``acc[B, sum_c size_c]``, the
per-history float64 residual columns and the lookup out-of-domain count. The transport calls

* :meth:`begin_step` once per step with ``s_act > 0`` (one water-row lookup at ``E_mid``) and
* :meth:`score_piece` for every scoring piece that lies inside a grid, right after the deposit of
  the same piece ``eps_p`` into the qualified ``edep`` grid (class "step"), and for the point
  deposits (cutoff energy, deposits at ``s_act = 0``; class "local", ``l = 0``).

The scientifically relevant arithmetic is in the shared functions of
:mod:`ionmc.transport.scoring_funcs` (twin of the Warp functions); this class is glue: channel
selection by grid, class mask, species and generation, table reads from numpy arrays,
quantization ``n = floor(x 2^k + 1/2)`` in float64, the integer add and the residual ``x - n q``.
V3-005A supplies other ``species`` and ``gen`` values; nothing here assumes primaries: with
deuteron companion tables (``tables.deuteron``, a nuclear run) :meth:`begin_step` selects the
water row *and* the mass number per species (the rows are on the total kinetic energy axis of
their species; the per-nucleon axes of spectra and lookups divide by the species' ``A``).
Without companion tables every species uses the constructor's ``a_nucleon`` and the proton row
exactly as before.
"""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np

from ionmc._wpfunc import python_twin
from ionmc.scoring import ScoringGrid
from ionmc.species import species_by_id
from ionmc.transport.channels import (
    CLASS_RESIDUAL_FLOOR,
    CLASS_STEP,
    KINDS,
    ChannelPlan,
    lookup_axis_params,
    spectrum_axis_params,
)
from ionmc.transport.funcs import make_transport_funcs
from ionmc.transport.scoring_funcs import KIND_CODES, make_scoring_funcs
from ionmc.transport.tables import TransportTables

_KIND_ASSERT = tuple(KIND_CODES[k] for k in KINDS)
assert _KIND_ASSERT == tuple(range(len(KINDS))), "channel kind codes follow channels.KINDS"


class ReferenceChannelScorer:
    """The scoring hook of the Python reference backend (see the module docstring)."""

    def __init__(
        self,
        plan: ChannelPlan,
        grids: Sequence[ScoringGrid],
        n_batches: int,
        *,
        tables: TransportTables | None = None,
        a_nucleon: int = 1,
        species_tables: dict[int, TransportTables] | None = None,
    ) -> None:
        self.plan = plan
        self.grids = tuple(grids)
        self.a = a_nucleon
        self.tables = tables
        self._species_a: dict[int, int] = {}
        self.species_tables = species_tables  # ion + nuclear runs: id -> water-row tables (LET-2)
        if tables is not None and tables.deuteron is not None:
            self._species_a = {0: tables.projectile.a, 1: tables.deuteron.projectile.a}
        if species_tables is not None:
            self._species_a = {i: t.projectile.a for i, t in species_tables.items()}
        self.SC = python_twin(make_scoring_funcs)
        self.F = python_twin(make_transport_funcs)
        self.acc = np.zeros((n_batches, plan.total_size), dtype=np.int64)
        self.residual = np.zeros(plan.n_residual)
        self.lookup_ood = 0
        self.sub_path: dict[int, float] = {}
        self.sub_path_exceeded = 0
        self._scale = [math.ldexp(1.0, c.k) for c in plan.channels]
        self._quantum = [math.ldexp(1.0, -c.k) for c in plan.channels]
        self._kind = [KIND_CODES[c.kind] for c in plan.channels]
        # per lookup table: axis start (ln for a log axis), inverse step, points, per-species rows
        self._lookups = []
        for lk in plan.lookups:
            a0, inv, n, log = lookup_axis_params(lk)
            self._lookups.append((a0, inv, n, log, lk.axis, dict(lk.values.items())))
        self._spectra: list[tuple[float, float, int, int] | None] = [
            None if c.spectrum is None else spectrum_axis_params(c.spectrum) for c in plan.channels
        ]
        self._ny_nz = [(g.shape[1], g.shape[2]) for g in grids]
        self.begin_history()
        self.set_step_state(0.0, 0.0, 0.0, 0.0)

    # -- per history / per step ------------------------------------------------------------
    def begin_history(self) -> None:
        """Zero the per-history residual columns and the out-of-domain count."""
        self.residual = np.zeros(self.plan.n_residual)
        self.lookup_ood = 0
        self.sub_path = {}  # channel index -> scored path (mm) of this history
        self.sub_path_exceeded = 0  # 1: a LS2 sub-accumulator path exceeded its own B_L,sigma

    def _a_of(self, species: int) -> int:
        """Mass number of ``species`` (the constructor's ``a_nucleon`` without companions)."""
        return self._species_a.get(species, self.a)

    def water_state(self, e_mid: float, species: int = 0) -> tuple[float, float]:
        """``(S_mid [MeV/mm], gamma)`` of the species' water row at the total kinetic energy
        ``e_mid`` (one lookup per step). Species 0 (proton) and, with companion tables,
        1 (deuteron); any other species raises."""
        t = self.tables
        if self.species_tables is not None:  # ion + nuclear: every transported species' own row
            if species not in self.species_tables:
                raise ValueError(f"no water row for species id {species}")
            t = self.species_tables[species]
        elif t is not None and species != 0:
            if t.deuteron is None or species != 1:
                raise ValueError(f"no water row for species id {species}")
            t = t.deuteron
        if t is None or t.water_ln_s_mass is None:
            raise ValueError("the scorer needs transport tables with a water row")
        row = t.water_ln_s_mass
        i, f = self.F.log_bin_index(e_mid, t.water_ln_e0, t.water_inv_dln_e, int(row.size))
        ly0, ly1 = float(row[i]), float(row[i + 1])
        s_mass = self.F.interp_exp(ly0, ly1, f)
        gamma = self.SC.loglog_slope(ly0, ly1, t.water_inv_dln_e)
        return float(s_mass) * t.water_density_g_cm3 / 10.0, float(gamma)

    def begin_step(self, e_mid: float, de_mean: float, s_act: float, species: int = 0) -> None:
        """Step-level quantities from the step's midpoint energy, CSDA mean loss and path length
        (``s_act > 0``) of a particle of ``species``: ``S_mid`` (that species' water row), the
        ramp slope ``k`` and the energy rate ``Edot``; the species' mass number is kept for the
        per-nucleon axes of the pieces that follow."""
        s_mid, gamma = self.water_state(e_mid, species)
        k = float(self.SC.let_ramp_slope(s_mid, gamma, de_mean, e_mid, s_act))
        e_dot = de_mean / s_act
        self.set_step_state(s_mid, k, e_mid, e_dot)
        self.a_step = self._a_of(species)  # after set_step_state, which resets it

    def begin_floor_step(self, e_lo: float, species: int = 0) -> None:
        """Step quantities of an end-of-range sub-step below the table floor ``e_lo``
        (``continuous_residual_v1``; the pieces carry the ``CLASS_RESIDUAL_FLOOR`` flag): the
        constant floor state ``S_mid = S_w(E_lo)``, ``k = 0``, ``E_mid = E_lo``, ``Edot = 0``,
        the constant stopping-power convention of the residual profile below the floor (as the
        kernel's ``deposit_residual``)."""
        s_mid, _gamma = self.water_state(e_lo, species)
        self.set_step_state(s_mid, 0.0, e_lo, 0.0)
        self.a_step = self._a_of(species)

    def set_step_state(self, s_mid: float, k: float, e_mid: float, e_dot: float) -> None:
        """Set the step quantities directly (hook-level tests with a synthetic stream)."""
        self.s_mid, self.k, self.e_mid, self.e_dot = s_mid, k, e_mid, e_dot
        self.a_step = self.a

    # -- per piece ---------------------------------------------------------------------------
    def score_piece(
        self,
        batch: int,
        g: int,
        vox: int,
        length: float,
        tau: float,
        eps: float,
        species: int,
        gen: int,
        cls: int,
    ) -> None:
        """Add one piece to every channel of grid ``g`` that selects its class, species and
        generation. ``vox`` is the flat voxel index (the piece must lie inside the grid);
        ``length``/``tau`` are 0 for a local point deposit. ``cls`` may carry the flag
        ``CLASS_RESIDUAL_FLOOR`` (a class-step piece of an end-of-range sub-step below the table
        floor): its lookups are clamped by definition and not counted as out-of-domain."""
        plan, SC = self.plan, self.SC
        clamped = bool(cls & CLASS_RESIDUAL_FLOOR)
        if cls & CLASS_STEP:
            s_bar, e_bar = SC.piece_state(self.s_mid, self.k, self.e_mid, self.e_dot, tau)
            m1, m2 = SC.piece_moments(s_bar, self.k, length)
            if s_bar <= 0.0:  # compile-time envelope violated: invalidate the result
                self.lookup_ood += 1
        else:
            s_bar = e_bar = m1 = m2 = 0.0
        for ci in range(plan.ch_begin[g], plan.ch_end[g]):
            c = plan.channels[ci]
            if not (c.class_mask & cls) or not plan.species_match[ci, species]:
                continue
            if not (c.gen_lo <= gen <= c.gen_hi):
                continue
            if (
                c.recombined_from
            ):  # [2026-12-05, S6b-2] scored by its single-species sub-accumulators
                # (selected by the piece's species and generation, i.e. the step's species and
                # class); a piece no sub-accumulator takes would be lost silently: invalidate
                if not any(
                    plan.species_match[j, species]
                    and plan.channels[j].gen_lo <= gen <= plan.channels[j].gen_hi
                    for j in c.recombined_from
                ):
                    self.lookup_ood += 1
                continue
            f = 1.0
            col = c.offset + vox
            if c.kind == "FE":
                f = self._lookup_value(
                    c.lookup, species, s_bar, e_bar, self._piece_a(species), clamped
                )
            elif c.kind == "FL":
                spec = self._spectra[ci]
                assert spec is not None
                a0, inv, nb, lg = spec
                b = int(SC.spectrum_bin(e_bar / self._piece_a(species), a0, inv, nb, lg))
                col = c.offset + vox * (nb + 2) + b
            x = float(SC.channel_value(self._kind[ci], eps, length, m1, m2, s_bar, f))
            if plan.sub_path_bound_mm and plan.sub_path_bound_mm[ci] < math.inf:
                # rule ls2-sub-path-guard: the capacity proof of this sub-accumulator assumes the
                # scored path of its (species, class) is within B_L,sigma in every history
                path = self.sub_path.get(ci, 0.0) + length
                self.sub_path[ci] = path
                if path > plan.sub_path_bound_mm[ci]:
                    self.sub_path_exceeded = 1
            n = math.floor(x * self._scale[ci] + 0.5)
            self.acc[batch, col] += n
            if c.residual_column >= 0:
                self.residual[c.residual_column] += x - n * self._quantum[ci]

    def _piece_a(self, species: int) -> int:
        """Mass number of the piece's species (the step's ``a_step`` without companions)."""
        return self.a_step if not self._species_a else self._a_of(species)

    def _lookup_value(
        self,
        li: int,
        species: int,
        s_bar: float,
        e_bar: float,
        a: int | None = None,
        clamped: bool = False,
    ) -> float:
        """Lookup value at the piece argument (clamped to the axis); an argument outside the axis
        counts as out-of-domain unless ``clamped`` (a residual floor piece)."""
        a0, inv, n, lg, axis, rows = self._lookups[li]
        x = e_bar / (self.a if a is None else a) if axis == "energy_per_nucleon_mev" else s_bar
        i, fr, inside = self.SC.lookup_bin(x, a0, inv, n, lg)
        if not inside and not clamped:
            self.lookup_ood += 1
        v = rows[species_by_id(species).name]
        return float(self.F.lerp(float(v[i]), float(v[i + 1]), fr))
