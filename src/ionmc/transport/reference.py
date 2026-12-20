"""Reference backend: the step algorithm of decision 0039 in a Python history loop.

Every physical decision is made by the shared functions of ``ionmc.physics`` and
``ionmc.transport.funcs`` in their pure-Python float64 twins (``ionmc._wpfunc.python_twin``:
the same source text re-executed without Warp; no Warp call of any kind is made at Python scope,
because Warp 1.17 Python-scope dispatch segfaulted intermittently in worker processes);
this module only
contains glue: table reads from numpy arrays, state bookkeeping, random-number draws from the
Python Philox, scoring and tallies. The Warp backends (V3-003B) repeat this glue in a kernel,
and the per-step trace produced here is the reference for trajectory-level parity.

Draw order (counter ``(history, genealogy 0, block, purpose)``, key from the seed):

* source sampling, purpose 1, block 0: normals ``(u0, u1)`` give the lateral offsets along
  the deterministic orthonormal basis of the direction, ``(u2, u3)`` the energy offset (the
  block is always drawn; the values are ignored when the corresponding sigma is zero);
* transport, purpose 0: the block counter starts at 0 and increases by one per Philox call;
  each step draws block A (hinge fraction, polar-angle uniform, azimuth, reserved), then
  block B (straggling attempts, at most 64; exactly one ignored block when straggling is
  off). A step that finds ``E <= E_cut`` draws nothing.

Scoring (decision amended in V3-003B): the deposit of a step (after straggling) is distributed
along both hinge legs for every scoring grid by an incremental DDA over the leg (``seg_piece``):
a piece of the path inside one voxel receives the integral over the piece of a linear
stopping-power ramp from S(E_old) to S(E_new), normalised over the step (``ramp_weight``), so the
pieces sum to the deposit and the residual step dependence is second order (the curvature of S
along the step); the energy left at the cutoff is deposited by the end-of-range model: a point
deposit at the end point (``point_v1``, protons) or, for ``continuous_residual_v1`` (ions), along
the straight residual path walked through the transport voxels (``_deposit_residual``). Pieces are
quantized to int64 quanta (``tally``).

Tallies (MeV, accumulated independently of the grids): ``initial``, ``cutoff`` (the
energy below ``E_cut`` deposited by the end-of-range model; scored into the grids like any
deposit), ``step_deposit``,
``escaped``, ``truncated`` (energy of histories stopped by the step limit or a stall, never
scored), ``unaccounted`` (genealogy overflow; always 0 here) and ``outside[g]`` (deposits
outside grid ``g``).
"""

from __future__ import annotations

import math
from bisect import bisect_right
from typing import Any

import numpy as np
from numpy.typing import NDArray

from ionmc import nuclear_controls as _nuclear_controls
from ionmc._wpfunc import python_twin
from ionmc.config import (
    MAX_REJECTION_ATTEMPTS,
    NUCLEAR_MAX_ENERGY_MEV,
    RESIDUAL_SUBSTEPS,
    EffectiveConfig,
)
from ionmc.errors import CounterOverflowError
from ionmc.physics.em import make_em
from ionmc.physics.ion_mcs import make_ion_mcs
from ionmc.physics.kinematics import make_kinematics
from ionmc.physics.nuclear import make_nuclear
from ionmc.rng.philox import (
    PURPOSE_NUCLEAR,
    PURPOSE_SOURCE,
    PURPOSE_TRANSPORT,
    child_genealogy_id,
    draw_block,
    key_from_seed,
    u01_py,
)
from ionmc.sources import BeamletSet
from ionmc.species import PSEUDO_BASE, species_of_projectile
from ionmc.transport.alloc import alloc_zeros, release
from ionmc.transport.channels import (
    CLASS_LOCAL,
    CLASS_RESIDUAL_FLOOR,
    CLASS_STEP,
    MAX_PARTICLES,
)
from ionmc.transport.funcs import BIG_LENGTH_MM, make_transport_funcs
from ionmc.transport.ion_event_host import (
    ION_EVENT_ATTEMPTS as ION_EVENT_ATTEMPTS,
)
from ionmc.transport.ion_event_host import (
    ION_EVENT_BLOCKS as ION_EVENT_BLOCKS,
)
from ionmc.transport.ion_event_host import (
    ION_EVENT_BLOCKS_PER_ATTEMPT as ION_EVENT_BLOCKS_PER_ATTEMPT,
)
from ionmc.transport.ion_event_host import (
    IonEventContext,
    IonEventRequest,
    apply_ion_event_outcome,
    ion_element_index,
    ion_event_outcome,
    partition_failure_resume,
)
from ionmc.transport.run import channel_columns, checked_merge_partials
from ionmc.transport.scoring_ref import ReferenceChannelScorer
from ionmc.transport.species_raw import SpeciesBeamletRaw
from ionmc.transport.tally import (
    COUNTER_NAMES,
    END_CUTOFF,
    END_ESCAPED,
    END_MISSED_WORLD,
    END_SOURCE_REJECTED,
    END_TRUNCATED,
    ION_COUNTER_NAMES,
    ION_NUCLEAR_COUNTER_NAMES,
    ION_NUCLEAR_TALLY_NAMES,
    N_FIXED_TALLIES,
    NUCLEAR_COUNTER_NAMES,
    NUCLEAR_TALLY_NAMES,
    QUANTUM_MEV,
    QUANTUM_SCALE,
    TALLY_NAMES,
    TRACE_COLUMNS,
    BeamletAccumulation,
    BeamletBalance,
    BeamletRaw,
    HistoryDiagnostics,
    PartialTransport,
    RawTransport,
    build_diagnostics,
    exact_components,
    rows_to_partial,
)

__all__ = [
    "COUNTER_NAMES",
    "END_CUTOFF",
    "END_ESCAPED",
    "END_MISSED_WORLD",
    "END_SOURCE_REJECTED",
    "END_TRUNCATED",
    "TRACE_COLUMNS",
    "RawTransport",
    "run_reference",
    "run_reference_range",
    "sample_source",
]


STACK_CAPACITY = MAX_PARTICLES
"""Capacity of the per-history LIFO particle stack (decision 0041 section 3)."""
NUC_SPECIES_KEYS = ("n", "p", "d", "a", "g")
"""Light-product keys of the nuclear event diagnostics (``ionmc.nuclear.events.SPECIES``)."""
ION_GENERATION_CAP = 6
"""Z >= 2 fragments interact up to this generation; deeper interaction points are suppressed and
counted in ``generation_cap_overflow`` (decision 0047 section 6).  Decision 0047 A-7(iii): the
candidate cap of the generation-cap probe (confirmed or STOPped by the probe record); the sealed
campaign-1 records were produced at cap 3 and are verified under the cap-3 override of the
campaign-1 verification path."""
SP_PITCH_MM = 2.0  # D5 depth-crossing plane pitch (A-11 clarification 3 (5))
_PDT = "pdt"
END_NUCLEAR = 5
"""History end code (diagnostics only, not part of ``tally``): the primary ended in a nuclear
event."""
EVENT_BLOCKS_PER_ATTEMPT = 164
"""Philox blocks reserved per event attempt: the largest slot ``particle_slot(79, 4) = 644`` of 80
products lies in block 161 (4 uniforms per block)."""
_BIG = 1.0e30


def ramp_weight(ta: float, tb: float, s_start: float, s_end: float, s_act: float) -> float:
    """Fraction of a step's energy deposited between the path coordinates ``ta`` and ``tb`` when the
    deposit density follows the linear stopping-power ramp ``s_start -> s_end`` along the step.
    (The same expression, in the same order, as ``ionmc.transport.kernels``.)"""
    return (s_start * (tb - ta) + (s_end - s_start) * (tb * tb - ta * ta) / (2.0 * s_act)) / (
        0.5 * (s_start + s_end) * s_act
    )


def sample_source(
    F: Any,
    key: tuple[int, int],
    h: int,
    position: tuple[float, float, float],
    direction: tuple[float, float, float],
    energy_mev: float,
    energy_sigma_mev: float,
    lateral_sigma_mm: float,
) -> tuple[float, tuple[float, float, float]]:
    """Sample the energy and the position of history ``h`` of one pencil (a pencil beam or one
    beamlet): source sampling, purpose 1, block 0, counter ``(h, 0, 0, purpose)`` with ``h`` the
    GLOBAL history index. The normals ``(u0, u1)`` give the lateral offsets along the orthonormal
    basis of the unit ``direction``, ``(u2, u3)`` the energy offset (the block is always drawn;
    the values are ignored when the corresponding sigma is zero). The one function every source
    uses (decision 0046: a beamlet differs from a pencil only in the parameters it reads)."""
    r, V = float, F.vec3
    w = draw_block(key, h, 0, 0, PURPOSE_SOURCE)
    u = [u01_py(x, "float64") for x in w]
    z1, z2 = F.gauss_pair(r(u[0]), r(u[1]))
    z3 = F.gauss_one(r(u[2]), r(u[3]))
    e1v, e2v = F.orthonormal_basis(V(r(direction[0]), r(direction[1]), r(direction[2])))
    energy = energy_mev
    if energy_sigma_mev > 0.0:
        energy = energy + energy_sigma_mev * float(z3)
    px, py, pz = position
    if lateral_sigma_mm > 0.0:
        sg = lateral_sigma_mm
        zz1, zz2 = float(z1), float(z2)
        px = px + sg * (zz1 * float(e1v[0]) + zz2 * float(e2v[0]))
        py = py + sg * (zz1 * float(e1v[1]) + zz2 * float(e2v[1]))
        pz = pz + sg * (zz1 * float(e1v[2]) + zz2 * float(e2v[2]))
    return energy, (px, py, pz)


N_SPECIES_SLICES = 16
"""Species slices of an ion + nuclear run: index 2 (Z - 1) + (0 primary | 1 secondary), Z = 1..8."""


def run_reference(eff: EffectiveConfig) -> RawTransport:
    """Transport ``n_histories`` primaries with the Python reference loop (float64)."""
    n = eff.n_histories
    part = run_reference_range(eff, 0, n)
    diag = eff.requested.diagnostics
    raw = checked_merge_partials(
        [part],
        n,
        len(eff.requested.scoring),
        channel_columns(eff),
        eff.nuclear is not None or eff.ion_nuclear is not None,
        eff.is_ion,
        eff.ion_nuclear is not None,
    )
    raw.diagnostics = build_diagnostics(
        [part], diag.track_end_positions, diag.escape_records, diag.trace_histories
    )
    raw.meta = {"workers": 1}
    raw.beamlets = part.beamlets
    return raw


def run_reference_range(eff: EffectiveConfig, h0: int, h1: int) -> PartialTransport:
    """Transport the histories ``[h0, h1)``; the result depends on no other history."""
    return _Reference(eff).run_range(h0, h1)


def f_short_t(tt: float, r0: float, f_short: object) -> bool:
    """True for a step in the inverse-range branch (not the short linear one, not end of range)."""
    return float(f_short) * r0 <= tt < r0  # type: ignore[arg-type]


class _RefSink:
    """Side-effect sink of the Python reference for ``apply_ion_event_outcome``: counters and
    tallies of the runner, the deposit of the interacting parent, the live particle stack."""

    __slots__ = ("batch", "ref", "stack")

    def __init__(self, ref: _Reference, batch: int, stack: list[tuple[float, ...]]) -> None:
        self.ref, self.batch, self.stack = ref, batch, stack

    def count(self, name: str, k: int) -> None:
        self.ref.counters[name] += k

    def ntally(self, name: str, x: float) -> None:
        self.ref.ntallies[name] += x

    def tally(self, name: str, x: float) -> None:
        self.ref.tallies[name] += x

    def deposit_point(
        self, pos: tuple[float, float, float], e: float, species: int, gen: int
    ) -> None:
        self.ref._deposit_point(self.batch, pos, e, species, gen)

    def push(self, entry: tuple[float, ...]) -> bool:
        if len(self.stack) >= STACK_CAPACITY:
            return False
        self.stack.append(entry)
        return True


class _Reference:
    def __init__(self, eff: EffectiveConfig) -> None:
        cfg = eff.requested
        self.eff = eff
        self.cfg = cfg
        self.tab = eff.tables
        self.geo = eff.geometry
        # pure-Python twins of the shared Warp functions (same source text, no Warp call)
        self.F = python_twin(make_transport_funcs)
        self.EM = python_twin(make_em)
        self.K = python_twin(make_kinematics)
        self.R = float
        self.V = self.F.vec3
        self.key = key_from_seed(cfg.run.seed)
        self.n_batches = cfg.run.n_batches
        ph = cfg.physics
        r = self.R
        self.e_cut = eff.e_cut_mev
        self.continuous_residual = eff.end_of_range_model == "continuous_residual_v1"
        self.c_alpha = r(ph.range_alpha)
        self.c_rho_f = r(ph.range_rho_f_mm)
        self.c_frac = r(ph.max_energy_loss_fraction)
        self.c_smax = r(ph.max_step_mm)
        self.path_bound_mm = math.inf if eff.channels is None else eff.channels.path_bound_mm
        self.path_exceeded = 0
        self.c_fshort = r(ph.short_step_fraction)
        self.mass = r(cfg.source.projectile.mass_mev)
        self.charge = r(float(cfg.source.projectile.z))
        self.is_ion = eff.is_ion
        if self.is_ion:  # z >= 2: f_dM through the exact-Omega mapping (decision 0043 section 3)
            assert eff.ion_mapping is not None
            im = eff.ion_mapping
            self.IM = python_twin(make_ion_mcs)
            self.map_ion = im.ion.tolist()
            self.map_pro = im.proton.tolist()
            self.map_comp = im.comp.tolist()
            self.map_quad = im.quad.tolist()
            self.map_eval = im.evaluation
            self.map_tab = None if im.table is None else im.table.tolist()
        self.trunc_diag = ph.truncated_hinge_diagnostic
        self.frag_local = "fragments_local" in ph.nuclear_control.split("+")  # diagnostic control
        # D5 secondary-proton diagnostic (A-11 clarification 3): None for every other control
        self.sp_mode = _nuclear_controls.secondary_proton_mode(ph.nuclear_control)
        self._sp_ctx = False  # per particle: a fragment proton (species p, generation >= 1)
        self._sp_nuc: Any = None  # D5ProtonSetup (0041 table and rows)
        self._sp_tau, self._sp_interacted = 0.0, False
        self._sp_marked: set[int] = set()  # genealogy ids of products of a fragment-proton event
        self._sp_d5: dict[str, Any] = {}
        self.straggle_attempt = (
            self.EM.straggle_attempt_gamma
            if ph.straggling_model == "bohr_gamma_v1"
            else self.EM.straggle_attempt
        )
        self.ctrl_res = 0.0
        self.ctrl_sum = [0.0, 0.0, 0.0]
        self.max_pieces = eff.scoring_pieces
        self.one = r(1.0)
        self.mat = self.geo.material_index
        self.dens = self.geo.densities_g_cm3()
        self.shape = self.geo.shape
        self.origin = self.V(*(r(x) for x in self.geo.origin_mm))
        self.spacing = self.V(*(r(x) for x in self.geo.spacing_mm))
        self.lo = self.V(*(r(x) for x in self.geo.lower_mm))
        self.hi = self.V(*(r(x) for x in self.geo.world_upper_mm))
        zc = self.geo.z_exit_mm
        self.z_clip = r(BIG_LENGTH_MM if zc is None else float(zc))
        self.grids = cfg.scoring
        self.g_origin = [self.V(*(r(x) for x in g.origin_mm)) for g in self.grids]
        self.g_inv = [self.V(*(r(1.0 / x) for x in g.spacing_mm)) for g in self.grids]
        self.g_spacing = [self.V(*(r(x) for x in g.spacing_mm)) for g in self.grids]
        self.edep: list[NDArray[np.int64]] = [
            alloc_zeros("grid", (self.n_batches, g.n_voxels), np.int64) for g in self.grids
        ]
        # ion + nuclear runs (decision 0047 rule E): the same integer quanta again, per species
        # slice 2 (Z - 1) + (0 primary | 1 secondary), summing to ``edep`` exactly; None otherwise
        self.edep_sp: list[NDArray[np.int64]] | None = (
            [
                alloc_zeros("grid", (self.n_batches, N_SPECIES_SLICES, g.n_voxels), np.int64)
                for g in self.grids
            ]
            if eff.ion_nuclear is not None
            else None
        )
        self._slice_override = -1
        self.outside = [0.0] * len(self.grids)
        self.quant = [0.0] * len(self.grids)
        self.tallies = dict.fromkeys(TALLY_NAMES, 0.0)
        self.counters = dict.fromkeys(COUNTER_NAMES, 0)
        self.species_id = 0
        self.generation = 0
        self.nuc = eff.nuclear
        self.counter_names: tuple[str, ...] = COUNTER_NAMES + (
            ION_COUNTER_NAMES if self.is_ion else ()
        )
        self.ntallies: dict[str, float] = {}
        self.ntally_names: tuple[str, ...] = ()
        self.ion_nuc = eff.ion_nuclear
        self.p_ion = self.is_ion  # per particle: Z >= 2 (EM-only Z = 1 secondaries of ion runs)
        self.z_cur, self.a_cur = int(cfg.source.projectile.z), int(cfg.source.projectile.a)
        self._ion_rows_sp: tuple[Any, ...] | None = None
        self._m_on, self._m_tau, self._max_alive_charge = False, 0.0, 0
        self.nuc_diag: dict[str, dict[str, Any]] = {}  # nuclear event diagnostics (nuclear runs)
        if self.nuc is not None:  # conditional nuclear blocks (decision 0041 sections 2-5)
            self.counter_names = COUNTER_NAMES + NUCLEAR_COUNTER_NAMES
            self.NU = python_twin(make_nuclear)
            self.tab_p, self.tab_d = self.tab, self.nuc.deuteron_tables
            self.mass_p, self.mass_d = self.mass, r(self.tab_d.projectile.mass_mev)
            self.e_cut_p, self.e_cut_d = self.e_cut, float(self.nuc.e_cut_deuteron_mev)
            self._models: dict[int, tuple[object, dict[str, np.ndarray]]] = {}
            self.counters = dict.fromkeys(self.counter_names, 0)
            self.ntally_names = NUCLEAR_TALLY_NAMES
            self.ntallies = dict.fromkeys(NUCLEAR_TALLY_NAMES, 0.0)
        if self.ion_nuc is not None:  # ion + nuclear (decision 0047): counter/tally block order 9
            self.NU = python_twin(make_nuclear)
            self.primary_id = self.ion_nuc.primary_id
            self.counter_names = (
                COUNTER_NAMES
                + ION_COUNTER_NAMES
                + NUCLEAR_COUNTER_NAMES
                + ION_NUCLEAR_COUNTER_NAMES
            )
            self.ntally_names = NUCLEAR_TALLY_NAMES + ION_NUCLEAR_TALLY_NAMES
            self.counters = dict.fromkeys(self.counter_names, 0)
            self.ntallies = dict.fromkeys(self.ntally_names, 0.0)
            self.sp_mass = {i: r(p.mass_mev) for i, p in self.ion_nuc.species.items()}
            self._sp_mapping: dict[int, Any] = {self.primary_id: eff.ion_mapping}
            self._lng: dict[int, NDArray[np.float64]] = {}
            self._ev_ctx = IonEventContext(
                self.ion_nuc, self.frag_local, self.K, self.R, self.NU, self.sp_mass, self._lng
            )
            if self.sp_mode is not None:
                self._sp_setup()
        self.e_table_max = float(self.tab.e_max_mev.min())
        # beamlet set (V3-007): the offsets s_j, the unit directions and the influence accumulators
        src0 = cfg.source
        self.beamlet_set: BeamletSet | None = src0 if isinstance(src0, BeamletSet) else None
        self.offsets_list: list[int] = []
        self.beamlet_dirs: list[tuple[float, float, float]] = []
        if self.beamlet_set is not None:
            self.offsets_list = [int(x) for x in self.beamlet_set.offsets()]
            self.beamlet_dirs = [b.unit_direction() for b in self.beamlet_set.beamlets]
        self.infl_grid = -1  # index of the influence grid (-1: no influence)
        # int64 [G B, V_inf] (ion + nuclear: [N_SPECIES_SLICES, G B, V_inf]), allocated by run_range
        self.infl: NDArray[np.int64] | None = None
        self.infl_row = 0  # row of the history being transported
        self.infl_slices: list[tuple[BeamletAccumulation, ...]] = []  # per beamlet, ion + nuclear
        if cfg.influence is not None:
            self.infl_grid = [g.name for g in self.grids].index(cfg.influence.grid)
        # scoring channels (decision 0040): None without tallies, then the qualified path is
        # untouched (no step precompute, no extra leg walks, no extra tally columns)
        self.scorer: ReferenceChannelScorer | None = None
        if eff.channels is not None:
            self.scorer = ReferenceChannelScorer(
                eff.channels, self.grids, self.n_batches, tables=self.tab,
                a_nucleon=cfg.source.projectile.a,
                species_tables=None if eff.ion_nuclear is None else eff.ion_nuclear.tables,
            )  # fmt: skip  # ion + nuclear: every species at its own water row (V3-009 S6b)
            self.species_id = species_of_projectile(cfg.source.projectile).id

    # -- D5 secondary-proton diagnostic (V3-009 A-11 clarification 3) -------------------------
    def _sp_setup(self) -> None:
        """Bind the 0041 proton table and rows, the proton / deuteron masses and cutoffs of the
        shared ``_event`` and the per-batch depth-crossing arrays (2 mm planes)."""
        it = self.ion_nuc
        assert it is not None and it.d5_proton is not None
        self._sp_nuc = it.d5_proton
        self.mass_p, self.mass_d = self.sp_mass[0], self.sp_mass[1]
        self.e_cut_p, self.e_cut_d = float(it.e_cut_mev[0]), float(it.e_cut_mev[1])
        self._models = {}
        self._sp_reset()

    def _sp_reset(self) -> None:
        z_lo = float(self.geo.lower_mm[2])
        z_hi = min(float(self.geo.world_upper_mm[2]), float(self.z_clip))
        n_pl = max(int(math.ceil((z_hi - z_lo) / SP_PITCH_MM)), 1)
        b = self.n_batches
        self._sp_d5 = {
            "z_lo": z_lo,
            "n_planes": n_pl,
            "sp_cross_total": np.zeros((b, n_pl), dtype=np.int64),
            "sp_cross_unint": np.zeros((b, n_pl), dtype=np.int64),
            "sp_cross_exptau": np.zeros((b, n_pl), dtype=np.float64),
            "sp_tau_sum": np.zeros((b, n_pl), dtype=np.float64),
            "sp_interactions": np.zeros(b, dtype=np.int64),
            "sp_track_above_250_mm": np.zeros(b, dtype=np.float64),
        }

    def _sp_step(
        self, batch: int, m: int, rho: float, s_act: float, e_pre: float, deposit: float,
        z0: float, z1: float,
    ) -> None:  # fmt: skip
        """One step of a fragment proton: tau increment (pre-step energy <= 250 MeV, else the
        length goes to ``sp_track_above_250_mm``; no step splitting) and the depth crossings
        (a plane crossed in either direction counts once, weight 1; tau linear in z)."""
        d5 = self._sp_d5
        tau0 = self._sp_tau
        if e_pre > NUCLEAR_MAX_ENERGY_MEV:
            d5["sp_track_above_250_mm"][batch] += s_act
        else:
            self._sp_tau += (
                rho * s_act / 10.0 * self._sigma(self._sp_nuc.rows[m], e_pre - 0.5 * deposit)
            )
        if z1 == z0:
            return
        a = (z0 - d5["z_lo"]) / SP_PITCH_MM
        b = (z1 - d5["z_lo"]) / SP_PITCH_MM
        if b > a:  # planes z_k in (z0, z1]
            k_lo, k_hi = int(math.floor(a)) + 1, int(math.floor(b))
        else:  # planes z_k in [z1, z0)
            k_lo, k_hi = int(math.ceil(b)), int(math.ceil(a)) - 1
        for k in range(max(k_lo, 0), min(k_hi, d5["n_planes"] - 1) + 1):
            frac = (d5["z_lo"] + k * SP_PITCH_MM - z0) / (z1 - z0)
            tau = tau0 + frac * (self._sp_tau - tau0)
            d5["sp_cross_total"][batch, k] += 1
            d5["sp_cross_unint"][batch, k] += 0 if self._sp_interacted else 1
            d5["sp_cross_exptau"][batch, k] += math.exp(-tau)
            d5["sp_tau_sum"][batch, k] += tau

    def _sp_event(
        self, h: int, batch: int, gid: int, nc: int, rows: object, u_target: float, t1: float,
        pos: tuple[float, float, float], direction: tuple[float, float, float],
        vox: tuple[int, int, int], stack: list[tuple[float, ...]],
    ) -> None:  # fmt: skip
        """A 0041 event of a fragment proton (``_event``); its event record goes to the D5 meta,
        and the proton products are marked as descendants of a proton interaction (their
        crossings are not 'non-interacted')."""
        n0 = len(stack)
        rej0 = self.counters["nuclear_rejection_limit"]
        diag, self.nuc_diag = self.nuc_diag, self._sp_d5.setdefault("nuclear_diagnostics", {})
        try:
            self._event(h, batch, gid, nc, rows, u_target, t1, pos, direction, vox, stack)
        finally:
            self.nuc_diag = diag
        if self.counters["nuclear_rejection_limit"] == rej0:
            self._sp_d5["sp_interactions"][batch] += 1
            self._sp_interacted = True
            for e in stack[n0:]:
                if int(e[7]) == 0:
                    self._sp_marked.add(int(e[8]))

    def _ev_table(self) -> Any:
        """The 0041 nuclear table of the event code: the run's (proton primary) or the D5 one."""
        return self._sp_nuc.table if self._sp_ctx else self.nuc.table  # type: ignore[union-attr]

    # -- table reads (shared bin location and interpolation, numpy memory access) -------------
    def _stopping_range(self, m: int, e: float) -> tuple[float, float]:
        t, r = self.tab, self.R
        i, f = self.F.log_bin_index(r(e), r(t.ln_e0[m]), r(t.inv_dln_e[m]), t.n_e)
        ls = t.ln_s_mass[m]
        s = self.F.interp_exp(r(ls[i]), r(ls[i + 1]), f)
        rng = self.F.range_in_bin(
            r(t.r_mass[m, i]), r(t.f_mass[m, i]), r(t.d_f[m, i]), r(1.0 / t.inv_dln_e[m]), f
        )
        return float(s), float(rng)

    def _energy_from_range(self, m: int, r_g_cm2: float) -> float:
        t, r = self.tab, self.R
        i, f = self.F.log_bin_index(r(r_g_cm2), r(t.ln_r0[m]), r(t.inv_dln_r[m]), t.n_r)
        row = t.ln_e_of_r[m]
        return float(self.F.interp_exp(r(row[i]), r(row[i + 1]), f))

    # -- scoring ------------------------------------------------------------------------------
    # Deposits are quantized (nearest multiple of QUANTUM_MEV, floor(x / q + 1/2)) and added to
    # int64 grids; the rounding residual of every in-grid piece is tallied per grid, deposits
    # outside a grid are tallied in float64 (see ionmc.transport.tally).
    def _deposit_voxel(self, batch: int, g: int, ix: int, iy: int, iz: int, de: float) -> int:
        """Deposit ``de`` into voxel ``(ix, iy, iz)`` of grid ``g``; returns its flat index, or -1
        if the voxel is outside the grid (the deposit is then tallied as outside)."""
        nx, ny, nz = self.grids[g].shape
        if 0 <= ix < nx and 0 <= iy < ny and 0 <= iz < nz:
            n = math.floor(de * QUANTUM_SCALE + 0.5)
            vox = (ix * ny + iy) * nz + iz
            self.edep[g][batch, vox] += n
            if self.edep_sp is not None:
                sl = self._slice_override
                self.edep_sp[g][batch, sl if sl >= 0 else self._cur_slice(), vox] += n
            if g == self.infl_grid and self.infl is not None:
                if self.edep_sp is not None:  # rule E (decision 0047 section 13), as ``edep_sp``
                    sl = self._slice_override
                    self.infl[sl if sl >= 0 else self._cur_slice(), self.infl_row, vox] += n
                else:
                    self.infl[self.infl_row, vox] += n
            self.quant[g] += de - n * QUANTUM_MEV
            return vox
        self.outside[g] += de
        return -1

    def _cur_slice(self) -> int:
        """Species slice of the particle being transported: the primary (generation 0) is class
        "primary" at its own Z, every transported secondary class "secondary" at its own Z."""
        return 2 * (self.z_cur - 1) + (1 if self.generation > 0 else 0)

    def _score_local(
        self, batch: int, g: int, vox: int, de: float, species: int = -1, gen: int = -1
    ) -> None:
        """Class "local" deposit (cutoff energy, deposit at ``s_act = 0``) into the channels; the
        species and generation default to those of the particle being transported."""
        if self.scorer is not None and vox >= 0:
            self.scorer.score_piece(
                batch, g, vox, 0.0, 0.0, de,
                self.species_id if species < 0 else species,
                self.generation if gen < 0 else gen,
                CLASS_LOCAL,
            )  # fmt: skip

    def _deposit_point(
        self,
        batch: int,
        pos: tuple[float, float, float],
        de: float,
        species: int = -1,
        gen: int = -1,
    ) -> None:
        """Point deposit (the energy left at the cutoff) in every grid.  Ion + nuclear slice
        (rule E): an explicit transported species deposits to its own (Z, class) slice (class from
        ``gen``); the pseudo-species (nuclear_local) and the default go to the current particle,
        the interacting parent."""
        r = self.R
        if self.ion_nuc is not None and 0 <= species < PSEUDO_BASE:
            self._slice_override = 2 * (self.ion_nuc.z_of[species] - 1) + (1 if gen > 0 else 0)
        p = self.V(r(pos[0]), r(pos[1]), r(pos[2]))
        for g, grid in enumerate(self.grids):
            nx, ny, nz = grid.shape
            ix, iy, iz, _inside = self.F.grid_index(p, self.g_origin[g], self.g_inv[g], nx, ny, nz)
            self._score_local(
                batch, g, self._deposit_voxel(batch, g, ix, iy, iz, de), de, species, gen
            )
        self._slice_override = -1

    def _deposit_leg(
        self,
        batch: int,
        g: int,
        p: tuple[float, float, float],
        u: tuple[float, float, float],
        length: float,
        deposit: float,
        s_act: float,
        t_off: float,
        s_start: float,
        s_end: float,
        cls: int = CLASS_STEP,
    ) -> None:
        """Deposit the share of ``deposit`` that belongs to each piece in every voxel of grid ``g``
        crossed by the straight segment from ``p`` along ``u`` of the given length (per-grid
        incremental DDA). The leg starts at the path coordinate ``t_off`` of the step; the share
        of a piece ``[ta, tb]`` is the integral of the linear stopping-power ramp
        ``w(t) = s_start + (s_end - s_start) t / s_act`` over it, divided by the integral over the
        whole step (the pieces of both legs sum to the deposit). ``cls`` is the channel class of
        the pieces (``CLASS_STEP``, possibly with the ``CLASS_RESIDUAL_FLOOR`` flag)."""
        r, F, V = self.R, self.F, self.V
        nx, ny, nz = self.grids[g].shape
        go, gs = self.g_origin[g], self.g_spacing[g]
        og, sg = self.grids[g].origin_mm, self.grids[g].spacing_mm
        px, py, pz = p
        ux, uy, uz = u
        uvec = V(r(ux), r(uy), r(uz))
        ix, iy, iz, _inside = F.grid_index(V(r(px), r(py), r(pz)), go, self.g_inv[g], nx, ny, nz)
        remaining = length
        tcur = t_off
        for _ in range(self.max_pieces):
            if remaining > 0.0:
                piece_w, axis = F.seg_piece(V(r(px), r(py), r(pz)), uvec, ix, iy, iz, go, gs,
                                            r(remaining))  # fmt: skip
                piece = float(piece_w)
                tb = tcur + piece
                eps_p = deposit * ramp_weight(tcur, tb, s_start, s_end, s_act)
                vox = self._deposit_voxel(batch, g, ix, iy, iz, eps_p)
                if self.scorer is not None and vox >= 0:
                    self.scorer.score_piece(
                        batch, g, vox, piece, tcur + 0.5 * piece - 0.5 * s_act, eps_p,
                        self.species_id, self.generation, cls,
                    )  # fmt: skip
                tcur = tb
                remaining = remaining - piece
                if axis >= 0:
                    px = px + ux * piece
                    py = py + uy * piece
                    pz = pz + uz * piece
                    ua = (ux, uy, uz)[axis]
                    upward = 1 if ua > 0.0 else 0
                    idx = (ix, iy, iz)[axis]
                    plane = float(F.plane_position(idx, upward, r(og[axis]), r(sg[axis])))
                    step = 1 if upward else -1
                    if axis == 0:
                        px = plane
                        ix = ix + step
                    elif axis == 1:
                        py = plane
                        iy = iy + step
                    else:
                        pz = plane
                        iz = iz + step
        if remaining > 0.0:  # exceeds the validated piece bound: conserve energy, invalidate
            self.counters["scoring_pieces_overflow"] += 1
            eps_p = deposit * ramp_weight(tcur, tcur + remaining, s_start, s_end, s_act)
            vox = self._deposit_voxel(batch, g, ix, iy, iz, eps_p)
            if self.scorer is not None and vox >= 0:
                self.scorer.score_piece(
                    batch, g, vox, remaining, tcur + 0.5 * remaining - 0.5 * s_act, eps_p,
                    self.species_id, self.generation, cls,
                )  # fmt: skip

    def _deposit_step(
        self,
        batch: int,
        p0: tuple[float, float, float],
        d0: tuple[float, float, float],
        leg1: float,
        hinge: tuple[float, float, float],
        d1: tuple[float, float, float],
        leg2: float,
        deposit: float,
        s_act: float,
        s_start: float,
        s_end: float,
    ) -> None:
        """Track-length apportioning of a step deposit along both hinge legs in every grid, with
        the linear stopping-power ramp from ``s_start`` (energy at the step start) to ``s_end``
        (energy after the step)."""
        for g in range(len(self.grids)):
            if s_act > 0.0:
                self._deposit_leg(batch, g, p0, d0, leg1, deposit, s_act, 0.0, s_start, s_end)
                self._deposit_leg(batch, g, hinge, d1, leg2, deposit, s_act, leg1, s_start, s_end)
            else:
                self._deposit_point_grid(batch, g, p0, deposit)

    def _let_species(self) -> int:
        """Species id of the scorer's step state: the current particle of an ion + nuclear run (its
        own water row, V3-009 S6b); 0 elsewhere (the proton path is unchanged)."""
        return self.species_id if self.ion_nuc is not None else 0

    def _residual_energy(self, m: int, r_g_cm2: float) -> float:
        """Energy at the remaining range ``r_g_cm2`` of the end-of-range segment: the table
        inverse above the range of the table floor, the constant-S start-range convention
        ``E_lo r / R(E_lo)`` below it (as ``kernels.residual_energy``)."""
        t = self.tab
        r_lo = float(t.r_mass[m, 0])
        if r_g_cm2 >= r_lo:
            return self._energy_from_range(m, r_g_cm2)
        return math.exp(float(t.ln_e0[m])) * r_g_cm2 / r_lo

    def _residual_range(self, m: int, energy: float) -> float:
        """CSDA range of ``energy`` in material ``m`` for the end-of-range segment: the table
        range above the table floor, ``R(E_lo) E / E_lo`` below it (as
        ``kernels.residual_range``)."""
        r, F, t = self.R, self.F, self.tab
        e_lo = math.exp(float(t.ln_e0[m]))
        i, f = F.log_bin_index(r(energy), r(t.ln_e0[m]), r(t.inv_dln_e[m]), t.n_e)
        r_g = float(
            F.range_in_bin(
                r(t.r_mass[m, i]), r(t.f_mass[m, i]), r(t.d_f[m, i]), r(1.0 / t.inv_dln_e[m]), f
            )
        )
        if energy < e_lo:
            r_g = float(t.r_mass[m, 0]) * energy / e_lo
        return r_g

    def _deposit_residual(
        self,
        batch: int,
        p: tuple[float, float, float],
        u: tuple[float, float, float],
        energy: float,
        ix: int,
        iy: int,
        iz: int,
        l_in: float,
    ) -> tuple[float, float]:
        """Model ``continuous_residual_v1`` (see ``kernels.deposit_residual``): the residual
        energy along the straight continuation, walked through the transport voxels with the
        transport traversal (``dda_next_clip``, plane snapping) in legs of constant material and
        density ending at a medium change, at the end of the remaining table range or at the
        world boundary; a leg of length ``L`` with the remaining range ``r_s`` (length ``l_s``)
        has ``max(1, ceil(RESIDUAL_SUBSTEPS L / l_s))`` equal sub-steps, sub-step ``j`` getting
        ``E_tab(r_{j-1}) - E_tab(r_j)`` uniformly along its length; sub-steps reaching below the
        table floor are scored at the constant floor state (flag ``CLASS_RESIDUAL_FLOOR``).
        ``l_in`` is the path length to the world boundary. Returns the energy left there (not
        deposited) and the scored path length inside the world."""
        r, F, V, t = self.R, self.F, self.V, self.tab
        nx, ny, nz = self.shape
        o, sp = self.geo.origin_mm, self.geo.spacing_mm
        n_sub = RESIDUAL_SUBSTEPS
        jx, jy, jz = ix, iy, iz
        qx, qy, qz = p
        uvec = V(r(u[0]), r(u[1]), r(u[2]))
        s_seg = 0.0
        e_prev = energy
        e_escape = 0.0
        path = 0.0
        n_cross = 0
        while True:
            m = int(self.mat[jx, jy, jz])
            rho = float(self.dens[jx, jy, jz])
            r_in = self._residual_range(m, e_prev)
            l_rem = r_in * 10.0 / rho
            l_world = max(l_in - s_seg, 0.0)
            stop = l_rem <= l_world
            leg = l_rem if stop else l_world
            # the transport voxels of the same medium along the leg (transport traversal)
            changed = False
            d_acc = 0.0
            while True:
                d_w, axis = F.dda_next_clip(V(r(qx), r(qy), r(qz)), uvec, jx, jy, jz,
                                            self.origin, self.spacing, self.z_clip)  # fmt: skip
                d_geo = float(d_w)
                d_next = d_acc + d_geo
                if d_next >= leg or axis == 3:
                    break
                if n_cross >= self.max_pieces:  # fail closed: the rest in this medium
                    self.counters["scoring_pieces_overflow"] += 1
                    break
                n_cross += 1
                upward = 1 if u[axis] > 0.0 else 0
                step = 1 if upward else -1
                qx, qy, qz = qx + u[0] * d_geo, qy + u[1] * d_geo, qz + u[2] * d_geo
                idx = (jx, jy, jz)[axis]
                plane = float(F.plane_position(idx, upward, r(o[axis]), r(sp[axis])))
                if axis == 0:
                    qx, jx = plane, jx + step
                elif axis == 1:
                    qy, jy = plane, jy + step
                else:
                    qz, jz = plane, jz + step
                if not (0 <= jx < nx and 0 <= jy < ny and 0 <= jz < nz):
                    break  # the world boundary (l_in) ends the leg
                if int(self.mat[jx, jy, jz]) != m or float(self.dens[jx, jy, jz]) != rho:
                    leg, stop, changed = d_next, False, True  # a new leg in the new medium
                    break
                d_acc = d_next
            n_leg = 1
            if l_rem > 0.0:
                n_leg = min(max(int(math.ceil(n_sub * leg / l_rem)), 1), n_sub)
            l_sub = leg / n_leg
            r_end = 0.0 if stop else max(r_in - leg * rho / 10.0, 0.0)
            for j in range(n_leg):
                s0 = s_seg + j * l_sub
                e_k = 0.0
                if not stop or j < n_leg - 1:
                    r_k = r_end + (r_in - r_end) * (n_leg - 1 - j) / n_leg
                    e_k = min(self._residual_energy(m, r_k), e_prev)
                if l_sub <= 0.0:
                    e_k = e_prev  # an empty leg deposits nothing
                de = e_prev - e_k
                if de > 0.0:
                    pk = (p[0] + u[0] * s0, p[1] + u[1] * s0, p[2] + u[2] * s0)
                    path += l_sub
                    cls = CLASS_STEP
                    if self.scorer is not None:
                        e_lo = math.exp(float(t.ln_e0[m]))
                        if e_k < e_lo:  # below the table floor: the constant floor state
                            self.scorer.begin_floor_step(e_lo, self._let_species())
                            cls = CLASS_STEP | CLASS_RESIDUAL_FLOOR
                        else:
                            self.scorer.begin_step(
                                0.5 * (e_prev + e_k), de, l_sub, self._let_species()
                            )
                    for g in range(len(self.grids)):
                        self._deposit_leg(batch, g, pk, u, l_sub, de, l_sub, 0.0, 1.0, 1.0, cls)
                e_prev = e_k
            s_seg += leg
            if not changed:
                if not stop:
                    e_escape = e_prev  # the energy left at the world boundary
                return e_escape, path

    def _deposit_point_grid(
        self, batch: int, g: int, pos: tuple[float, float, float], de: float
    ) -> None:
        r = self.R
        nx, ny, nz = self.grids[g].shape
        ix, iy, iz, _inside = self.F.grid_index(
            self.V(r(pos[0]), r(pos[1]), r(pos[2])), self.g_origin[g], self.g_inv[g], nx, ny, nz
        )
        self._score_local(batch, g, self._deposit_voxel(batch, g, ix, iy, iz, de), de)

    # -- driver -------------------------------------------------------------------------------
    def run_range(self, h0: int, h1: int) -> PartialTransport:
        n = h1 - h0
        diag = self.cfg.diagnostics
        n_g = len(self.grids)
        self.want_diag = diag.track_end_positions or diag.escape_records or diag.trace_histories > 0
        self.end_pos = np.full((n, 3), np.nan)
        self.end_dir = np.full((n, 3), np.nan)
        self.end_code = np.full(n, -1, dtype=np.int8)
        self.end_energy = np.full(n, np.nan)
        self.end_ctrl = np.zeros(n)
        self.end_ctrl_sum = np.zeros((n, 3))
        self.trace: list[list[float]] = []
        if self.sp_mode is not None:
            self._sp_reset()
        self.h_base = h0
        self.h_end = h1
        n_chan_cols = channel_columns(self.eff)
        counter_rows = alloc_zeros("counter_rows", (n, len(self.counter_names)), np.int32)
        n_nuc_t = len(self.ntally_names)
        tally_rows = alloc_zeros(
            "tally_rows", (n, N_FIXED_TALLIES + 2 * n_g + n_chan_cols + n_nuc_t), np.float64
        )
        c_chan = N_FIXED_TALLIES + 2 * n_g
        bs = self.beamlet_set
        group = 0  # beamlet group being accumulated (influence)
        group_size = self.eff.influence_group_size or 1
        accs: list[BeamletAccumulation] = []
        self.infl_slices = []
        if bs is not None and self.infl_grid >= 0:
            if h0 not in self.offsets_list or h1 not in self.offsets_list:
                raise ValueError("an influence run transports whole beamlets (aligned range)")
        for h in range(h0, h1):
            j = 0
            if bs is not None:
                j = self._beamlet_id(h)
                if self.infl_grid >= 0:
                    if self.infl is None:  # the one dense group accumulator of the run (plan B.3)
                        v_inf = self.grids[self.infl_grid].n_voxels
                        shape: tuple[int, ...] = (group_size * self.n_batches, v_inf)
                        if self.edep_sp is not None:  # MEM-9: one accumulator per species slice
                            shape = (N_SPECIES_SLICES, *shape)
                        self.infl = alloc_zeros("influence", shape, np.int64)
                        group = j // group_size
                    elif j // group_size != group:
                        self._flush_group(group, group_size, accs)  # consecutive beamlet ranges
                        group = j // group_size
                    self.infl_row = self._influence_row(j - group * group_size, h % self.n_batches)
            # per-history accumulators: a row depends on this history alone
            self.tallies = dict.fromkeys(TALLY_NAMES, 0.0)
            self.outside = [0.0] * n_g
            self.quant = [0.0] * n_g
            self.counters = dict.fromkeys(self.counter_names, 0)
            self.ntallies = dict.fromkeys(self.ntally_names, 0.0)
            self.ctrl_res = 0.0
            self.ctrl_sum = [0.0, 0.0, 0.0]
            self.path_exceeded = 0
            if self.scorer is not None:
                self.scorer.begin_history()
            self._history(h, j)
            row = h - h0
            tally_rows[row, :N_FIXED_TALLIES] = [self.tallies[k] for k in TALLY_NAMES]
            tally_rows[row, N_FIXED_TALLIES : N_FIXED_TALLIES + n_g] = self.outside
            tally_rows[row, N_FIXED_TALLIES + n_g : N_FIXED_TALLIES + 2 * n_g] = self.quant
            if self.scorer is not None:
                tally_rows[row, c_chan : c_chan + n_chan_cols - 2] = self.scorer.residual
                tally_rows[row, c_chan + n_chan_cols - 2] = self.scorer.lookup_ood
                tally_rows[row, c_chan + n_chan_cols - 1] = (
                    self.path_exceeded or self.scorer.sub_path_exceeded
                )  # global B_L or any LS2 sub-accumulator bound (ls2-sub-path-guard)
            if self.ntally_names:
                tally_rows[row, -n_nuc_t:] = [self.ntallies[k] for k in self.ntally_names]
            counter_rows[row] = [self.counters[k] for k in self.counter_names]
        beamlets = None
        if bs is not None:
            if self.infl is not None:
                self._flush_group(group, group_size, accs)
                release("influence", self.infl)  # the end of the run, after the last group
                self.infl = None
            beamlets = self._beamlet_raw(h0, h1, tally_rows, counter_rows, accs)
        diagnostics = None
        if self.want_diag:
            tr = np.array(self.trace, dtype=np.float64).reshape(-1, len(TRACE_COLUMNS))
            diagnostics = HistoryDiagnostics(
                end_position_mm=self.end_pos,
                end_direction=self.end_dir,
                end_energy_mev=self.end_energy,
                end_code=self.end_code,
                control_residual=self.end_ctrl,
                control_displacement=self.end_ctrl_sum,
                trace_int=tr[:, :8].astype(np.int32),
                trace_float=tr[:, 8:],
            )
        part = rows_to_partial(
            h0, h1, tally_rows, counter_rows, self.edep, diagnostics,
            channel_acc=None if self.scorer is None else self.scorer.acc,
        )  # fmt: skip
        if self.edep_sp is not None:
            part.meta["species_edep"] = self.edep_sp
        release("tally_rows", tally_rows)
        release("counter_rows", counter_rows)
        part.beamlets = beamlets
        if self.nuc is not None:
            part.meta["nuclear_diagnostics"] = self.nuc_diag
        if self.sp_mode is not None:  # D5 only (absent under every other control)
            part.meta["secondary_proton_d5"] = {
                "mode": self.sp_mode,
                "pitch_mm": SP_PITCH_MM,
                "n_planes": self._sp_d5["n_planes"],
                "n_batches": self.n_batches,
                "z_lo_mm": self._sp_d5["z_lo"],
                "table_id": self._sp_nuc.table.table_id,
                **{k: v for k, v in self._sp_d5.items() if isinstance(v, np.ndarray | dict)},
            }
        return part

    # -- beamlets (V3-007) --------------------------------------------------------------------
    def _beamlet_id(self, h: int) -> int:
        """``j = searchsorted(s, h, "right") - 1`` on the offsets; range-asserted (never wraps)."""
        j = bisect_right(self.offsets_list, h) - 1
        if not 0 <= j < len(self.offsets_list) - 1:
            raise ValueError(f"history {h} outside the beamlet offsets {self.offsets_list[-1]}")
        return j

    def _influence_row(self, j_local: int, batch: int) -> int:
        """Row of the influence accumulators of beamlet ``j_local`` (its index inside the group)
        and ``batch``: ``j_local * B + batch`` (plan section B.3)."""
        return j_local * self.n_batches + batch

    def _flush_group(self, group: int, group_size: int, accs: list[BeamletAccumulation]) -> None:
        """Reduce the accumulators of the finished group to one raw result per beamlet, then zero
        them (the next group reuses the same buffer; it is released once, at the end of the run).
        ``from_dense`` copies the kept cells, so no view of the dense buffer outlives this call."""
        assert self.infl is not None and self.beamlet_set is not None
        b = self.n_batches
        j0 = group * group_size
        offs = self.offsets_list
        j_lo, j_hi = offs.index(self.h_base), offs.index(self.h_end)  # beamlets of the range
        for j in range(max(j0, j_lo), min(j0 + group_size, j_hi)):
            local = j - j0
            rows = slice(local * b, (local + 1) * b)
            if self.infl.ndim == 3:
                # ion + nuclear (MEM-9): the composite is the EXACT int64 slice sum (the V3-007
                # shape and quanta, so every composite consumer is unchanged); the 16 slices are
                # kept beside it, per beamlet
                # the slices are extracted first, then summed IN PLACE into slice 0 (this beamlet's
                # rows are zeroed by ``fill`` below): no extra accumulator buffer (MEM-9)
                self.infl_slices.append(
                    tuple(
                        BeamletAccumulation.from_dense(j, self.infl[k, rows])
                        for k in range(self.infl.shape[0])
                    )
                )
                for k in range(1, self.infl.shape[0]):
                    self.infl[0, rows] += self.infl[k, rows]
                accs.append(BeamletAccumulation.from_dense(j, self.infl[0, rows]))
            else:
                accs.append(BeamletAccumulation.from_dense(j, self.infl[rows]))
        self.infl.fill(0)

    def _beamlet_raw(
        self,
        h0: int,
        h1: int,
        tally_rows: NDArray[np.float64],
        counter_rows: NDArray[np.int32],
        accs: list[BeamletAccumulation],
    ) -> BeamletRaw:
        """Exact per-beamlet balances from the per-history tally rows of ``[s_j, s_j + n_j)``
        (the existing exact reduction, so independent of any grouping) and the accumulations."""
        n_g = len(self.grids)
        n_nuc_t = len(self.ntally_names)
        offs = self.offsets_list
        in_grid = {
            a.beamlet_id: sum(int(x) for x in a.batch_quanta.sum(axis=1)) * QUANTUM_MEV
            for a in accs
        }
        balances = []
        for j in range(len(offs) - 1):
            lo, hi = max(offs[j], h0), min(offs[j + 1], h1)
            if lo >= hi:
                continue
            blk = slice(lo - h0, hi - h0)
            tot = [
                math.fsum(exact_components(tally_rows[blk, c])) for c in range(tally_rows.shape[1])
            ]
            tallies = dict(zip(TALLY_NAMES, tot[:N_FIXED_TALLIES], strict=True))
            if n_nuc_t:
                tallies.update(zip(self.ntally_names, tot[len(tot) - n_nuc_t :], strict=True))
            csum = counter_rows[blk].astype(np.int64).sum(axis=0)
            balances.append(
                BeamletBalance(
                    beamlet_id=j,
                    n_histories=hi - lo,
                    tallies=tallies,
                    outside_mev=tuple(tot[N_FIXED_TALLIES : N_FIXED_TALLIES + n_g]),
                    quantization_mev=tuple(tot[N_FIXED_TALLIES + n_g : N_FIXED_TALLIES + 2 * n_g]),
                    counters={k: int(csum[i]) for i, k in enumerate(self.counter_names)},
                    in_grid_mev=in_grid.get(j),
                )
            )
        inf = self.cfg.influence
        if self.infl_slices:  # ion + nuclear influence: the 16 species slices beside the composite
            return SpeciesBeamletRaw(
                offsets=np.array(offs, dtype=np.int64),
                group_size=self.eff.influence_group_size,
                balances=tuple(balances),
                accumulations=tuple(accs),
                influence_grid=None if inf is None else inf.grid,
                species_accumulations=tuple(
                    tuple(per[k] for per in self.infl_slices) for k in range(N_SPECIES_SLICES)
                ),
            )
        return BeamletRaw(
            offsets=np.array(offs, dtype=np.int64),
            group_size=self.eff.influence_group_size,
            balances=tuple(balances),
            accumulations=tuple(accs),
            influence_grid=None if inf is None else inf.grid,
        )

    def _end(
        self,
        h: int,
        code: int,
        pos: tuple[float, float, float],
        direction: tuple[float, float, float],
        energy: float,
    ) -> None:
        if self.generation != 0:  # the end record is that of the primary
            return
        i = h - self.h_base
        self.end_pos[i] = pos
        self.end_dir[i] = direction
        self.end_code[i] = code
        self.end_energy[i] = energy
        self.end_ctrl[i] = self.ctrl_res
        self.end_ctrl_sum[i] = self.ctrl_sum

    # -- nuclear events (decision 0041 sections 2-4) ------------------------------------------
    def _nuc_u(self, h: int, gid: int, block: int) -> list[float]:
        """The four uniforms of block ``block`` of the PURPOSE_NUCLEAR stream of the particle."""
        w = draw_block(self.key, h, gid, block, PURPOSE_NUCLEAR)
        return [u01_py(x, "float64") for x in w]

    def _sigma(self, rows: object, e: float) -> float:
        """``Sigma_mass(E)`` [cm2/g] of a material's rows: step lookup of the cell by the shared
        ``grid_locate``, lin-lin in E (clamped), as ``MaterialNuclear.sigma_at``."""
        if self.ion_nuc is not None and not self._sp_ctx:
            return self._sigma_ion(rows, e)
        g = rows.grid_e_mev  # type: ignore[attr-defined]
        k = int(self.NU.grid_locate(e, g, g.size))
        t = min(max((e - g[k]) / (g[k + 1] - g[k]), 0.0), 1.0)
        row = rows.sigma_mass_cm2_g  # type: ignore[attr-defined]
        return float((1.0 - t) * row[k] + t * row[k + 1])

    def _sigma_ion(self, rows: Any, e: float) -> float:
        """``Sigma_mass(E)`` [cm2/g] of an ion species' rows: linear in ln(E/A) between the nodes
        (the table's own interpolation); 0 below the table floor (declared, decision 0047)."""
        eu = e / self.a_cur
        g = rows.grid_e_per_u
        if eu < g[0]:
            return 0.0
        lg = self._lng.get(id(rows))
        if lg is None:
            lg = self._lng[id(rows)] = np.log(g)
        return float(np.interp(math.log(eu), lg, rows.sigma_mass_cm2_g))

    def _ion_k0(self, rows: Any, e: float) -> int:
        """Grid cell (step lookup) of the majorant at energy ``e``; -1 below the table floor."""
        eu = e / self.a_cur
        g = rows.grid_e_per_u
        return -1 if eu < g[0] else int(self.NU.grid_locate(eu, g, g.size))

    def _target_model(self, tgt: int) -> tuple[object, dict[str, np.ndarray]]:
        """Event model (masses, separation energies, residual masses) and product rows of a table
        target, built on first use from the cached AME2020 file."""
        if tgt not in self._models:
            from ionmc.data import cache
            from ionmc.data.ame import load_ame2020
            from ionmc.nuclear.events import build_event_model

            if not hasattr(self, "_ame"):
                path = cache.verify("ame2020-mass", cache.resolve_cache_dir(None))
                self._ame = load_ame2020(path.read_text(encoding="ascii"))
            t = self._ev_table()
            info = t.info["targets"][tgt]
            self._models[tgt] = (
                build_event_model(self._ame, int(info["z"]), int(info["a"])),
                t.product_rows(tgt),
            )
        return self._models[tgt]

    def _candidate(
        self,
        h: int,
        batch: int,
        gid: int,
        nc: int,
        rows: object,
        s_hat: float,
        energy: float,
        pos: tuple[float, float, float],
        direction: tuple[float, float, float],
        vox: tuple[int, int, int],
        stack: list[tuple[float, ...]],
    ) -> tuple[int, float, bool]:
        """A nuclear candidate at the post-step point with energy ``energy`` = E1: accept with
        probability ``Sigma(E1) / S^(E0)`` (``thinning_accept``). Returns the next nuclear block
        counter, the (resampled) optical depth and whether the primary has ended."""
        u = self._nuc_u(h, gid, nc)  # (u_accept, u_n_lambda, u_target, .)
        nc += 1
        r = self.R
        accepted, violation = self.NU.thinning_accept(
            r(u[0]), r(self._sigma(rows, energy)), r(s_hat)
        )
        if violation:  # fail closed: the majorant was violated
            self.counters["majorant_violation"] += 1
            self.tallies["unaccounted"] += energy
            self._end(h, END_NUCLEAR, pos, direction, energy)
            return nc, 0.0, True
        if not accepted:  # fictitious: resample the optical depth
            return nc, -math.log(u[1]), False
        if self._sp_ctx:  # D5 fragment proton: the 0041 event of the proton model
            if self.generation >= ION_GENERATION_CAP:  # suppressed interaction point, EM only
                self.counters["generation_cap_overflow"] += 1
                return nc, -math.log(u[1]), False
            self._sp_event(h, batch, gid, nc, rows, u[2], energy, pos, direction, vox, stack)
            self._end(h, END_NUCLEAR, pos, direction, energy)
            return nc, 0.0, True
        if self.ion_nuc is not None:
            if self.generation >= ION_GENERATION_CAP:  # suppressed interaction point, EM only
                self.counters["generation_cap_overflow"] += 1
                return nc, -math.log(u[1]), False
            ok = self._ion_event(h, batch, gid, nc, rows, u[2], energy, pos, direction, vox, stack)
            if ok:
                self._end(h, END_NUCLEAR, pos, direction, energy)
                return nc, 0.0, True
            # partition_failure: the parent continues, the optical depth is resampled from the
            # unused slot of the draw block; the event blocks are skipped
            nc2, lam = partition_failure_resume(nc, lambda b: self._nuc_u(h, gid, b))
            return nc2, lam, False
        self._event(h, batch, gid, nc, rows, u[2], energy, pos, direction, vox, stack)
        self._end(h, END_NUCLEAR, pos, direction, energy)
        return nc, 0.0, True

    def _event(
        self,
        h: int,
        batch: int,
        gid: int,
        nc: int,
        rows: object,
        u_target: float,
        t1: float,
        pos: tuple[float, float, float],
        direction: tuple[float, float, float],
        vox: tuple[int, int, int],
        stack: list[tuple[float, ...]],
    ) -> None:
        """An accepted nuclear event of the primary (energy ``t1`` = T1): the parent ends, the
        products are scored and the secondary p and d pushed (module docstring, decision 0041
        section 3 with the amendment of 2026-10-07)."""
        from ionmc.nuclear.events import interp_rows, sample_event_scalar

        r, nt, ctr = self.R, self.ntallies, self.counters
        cum = rows.cum_fraction_at(t1)  # type: ignore[attr-defined]
        tgt_list = rows.target_index  # type: ignore[attr-defined]
        chosen = -1
        for k in range(len(tgt_list)):
            chosen = int(
                self.NU.select_target(
                    r(u_target), r(float(cum[k])), k, chosen, int(k == len(tgt_list) - 1)
                )
            )  # fmt: skip
        model, prow = self._target_model(tgt_list[chosen])
        grid = self._ev_table().arrays["grid_e_mev"]
        erows = interp_rows(
            grid, prow["lam"], prow["edges_mev"], prow["r_pre"], prow["recoil_t_cm_mev"], t1
        )
        cache_blk: dict[int, list[float]] = {}

        def uni(attempt: int, slot: int) -> float:
            blk = nc + (attempt - 1) * EVENT_BLOCKS_PER_ATTEMPT + slot // 4
            if blk not in cache_blk:
                cache_blk[blk] = self._nuc_u(h, gid, blk)
            return cache_blk[blk][slot % 4]

        ev = sample_event_scalar(model, erows, t1, uni, self.NU)  # type: ignore[arg-type]
        if not ev.accepted:  # 64 attempts exhausted: fail closed
            ctr["nuclear_rejection_limit"] += 1
            self.tallies["unaccounted"] += t1
            return
        # independent event record (per table target): events, light products per species and
        # residual (Z_r, A_r), from which the binding of the run is recomputed from AME2020 masses
        rec = self.nuc_diag.setdefault(
            str(int(tgt_list[chosen])),
            {"events": 0, "light": dict.fromkeys(NUC_SPECIES_KEYS, 0), "residual": {}},
        )
        rec["events"] += 1
        for key, cnt in zip(NUC_SPECIES_KEYS, ev.counts, strict=True):
            rec["light"][key] += int(cnt)
        res_key = f"{int(ev.z_r)},{int(ev.a_r)}"
        rec["residual"][res_key] = rec["residual"].get(res_key, 0) + 1
        masses = [float(x) for x in model.species_mass_mev]  # type: ignore[attr-defined]
        gen = self.generation + 1
        # e_lab is the total energy of the lab product, T_lab = e_lab - m
        t_sum = alpha_t = 0.0
        # frame of the parent direction: e1, e2 perpendicular, the event frame has z along the beam
        d3 = self.V(r(direction[0]), r(direction[1]), r(direction[2]))
        e1, e2 = self.F.orthonormal_basis(d3)
        n_children = 0
        for sp_i, _ecm, _mu, _phi, e_lab, qx, qy, qz in ev.particles:
            si = int(sp_i)
            t_lab = e_lab - masses[si] if si < 4 else e_lab
            t_sum += t_lab
            if si == 0:
                nt["nuclear_escaped_neutron"] += t_lab
            elif si == 4:
                nt["nuclear_escaped_gamma"] += t_lab
            elif si == 3:
                alpha_t += t_lab
            else:  # p (1) or d (2): a secondary of generation + 1
                species = si - 1
                cut = self.e_cut_p if species == 0 else self.e_cut_d
                if t_lab < cut:  # below the species cutoff: deposited locally, tallied as cutoff
                    self.tallies["cutoff"] += t_lab
                    self._deposit_point(batch, pos, t_lab, species, gen)
                    continue
                n_children += 1
                try:
                    cid = child_genealogy_id(gid, self.generation, n_children)
                except CounterOverflowError:
                    ctr["genealogy_overflow"] += 1
                    self.tallies["unaccounted"] += t_lab
                    continue
                if len(stack) >= STACK_CAPACITY:
                    ctr["queue_overflow"] += 1
                    self.tallies["unaccounted"] += t_lab
                    continue
                pm = math.sqrt(qx * qx + qy * qy + qz * qz)
                if pm > 0.0:
                    c = (qx / pm, qy / pm, qz / pm)
                    dx = c[0] * float(e1[0]) + c[1] * float(e2[0]) + c[2] * direction[0]
                    dy = c[0] * float(e1[1]) + c[1] * float(e2[1]) + c[2] * direction[1]
                    dz = c[0] * float(e1[2]) + c[1] * float(e2[2]) + c[2] * direction[2]
                else:
                    dx, dy, dz = direction
                mass = self.mass_p if species == 0 else self.mass_d
                pv = float(self.K.pv_mev(r(t_lab), mass))
                stack.append(
                    (pos[0], pos[1], pos[2], dx, dy, dz, t_lab, float(species), float(cid),
                     float(gen), float(vox[0]), float(vox[1]), float(vox[2]), pv)
                )  # fmt: skip
        local = alpha_t + ev.recoil_t_mev
        nt["nuclear_local"] += local
        nt["nuclear_alpha_local"] += alpha_t
        nt["nuclear_binding"] += ev.binding_mev
        nt["nuclear_imbalance"] += ev.imbalance_mev
        self._deposit_point(batch, pos, local, PSEUDO_BASE, gen)
        # per-event ledger: T1 = sum T_lab + T_r + binding + imbalance
        miss = t1 - (t_sum + ev.recoil_t_mev + ev.binding_mev + ev.imbalance_mev)
        if abs(miss) > 1.0e-9 * t1:
            ctr["nuclear_conservation"] += 1
            self.tallies["unaccounted"] += miss

    def _ion_event(
        self,
        h: int,
        batch: int,
        gid: int,
        nc: int,
        rows: Any,
        u_target: float,
        t1: float,
        pos: tuple[float, float, float],
        direction: tuple[float, float, float],
        vox: tuple[int, int, int],
        stack: list[tuple[float, ...]],
    ) -> bool:
        """An accepted ion nuclear event of a Z >= 2 particle at energy ``t1`` (decision 0047
        sections 4-6, 9): element, exclusive event, products (neutrons escape, Z >= 1 products are
        stacked or dropped above the v2 domain, below the cutoff deposited), the residual to
        ``nuclear_local``, Q to ``nuclear_binding``.  Returns False on ``partition_failure``."""
        req = IonEventRequest(
            h, gid, self.generation, self.species_id, -1, nc, u_target, t1, pos, direction, vox,
            self.z_cur, self.a_cur,
        )  # fmt: skip
        out = ion_event_outcome(self._ev_ctx, req, rows, lambda b: self._nuc_u(h, gid, b))
        return apply_ion_event_outcome(out, _RefSink(self, batch, stack))

    def _ion_element(self, rows: Any, t1: float, u_target: float) -> int:
        """Index of the target element of an interaction at energy ``t1`` (see
        ``ion_element_index``)."""
        return ion_element_index(self._ev_ctx, rows, t1, self.a_cur, u_target)

    def _frag_escape(self, e: float) -> None:
        """Energy ``e`` carried out of the world by a generation >= 1 charged fragment (sub-term of
        ``escaped``, 0047 section 9)."""
        if self.ion_nuc is not None and self.generation >= 1:
            self.ntallies[f"fragment_escaped_z{self.z_cur}"] += e

    def _m_step(self, m: int, rho: float, s_act: float, e_mid: float) -> None:
        """One step of a Z = 1 track: optical depth of the omitted-interaction estimate (decision
        0047 section 6), ``rho s/10 sum_i (w_i/A_i) N_A 1e-27 kappa sigma_R,s,i(E_mid/A)``."""
        it = self.ion_nuc
        assert it is not None
        g = it.table.arrays["z1_grid"]
        eu = min(max(e_mid / self.a_cur, float(g[0])), float(g[-1]))
        name = ("proton", "deuteron", "triton")[self.species_id]
        rate = 0.0
        for sym, w_over_a in it.mat_elements[m]:
            rate += w_over_a * max(it.table.z1_sigma_r(name, sym, eu), 0.0)
        self._m_tau += rho * s_act / 10.0 * 6.02214076e23 * 1.0e-27 * it.kappa_z1 * rate

    def _load_mapping(self, species: int) -> None:
        """The exact-Omega mapping packs of a Z >= 2 species (memoised; the primary's is the
        validated one, the others are built on first use over the species' own domain)."""
        it = self.ion_nuc
        assert it is not None
        im = self._sp_mapping.get(species)
        if im is None:
            from ionmc.config import _ion_mapping_data, _source_e_hi

            tab = it.tables[species]
            cut = it.e_cut_mev[species]
            # fragments move at about the projectile's velocity: the mapping domain is the source's
            # E/A band (+10 %) scaled to the species, bounded by the species' table
            a_p = it.species[self.primary_id].a
            e_hi = min(
                1.1 * it.species[species].a * _source_e_hi(self.cfg.source) / a_p,
                float(tab.e_max_mev.min()),
            )
            im = self._sp_mapping[species] = _ion_mapping_data(
                tab, self.geo, self.cfg, cut, e_hi,
                projectile=it.species[species], e_cut_mev=cut,
            )  # fmt: skip
        self.map_ion, self.map_pro = im.ion.tolist(), im.proton.tolist()
        self.map_comp, self.map_quad = im.comp.tolist(), im.quad.tolist()
        self.map_eval = im.evaluation
        self.map_tab = None if im.table is None else im.table.tolist()

    # -- one history --------------------------------------------------------------------------
    def _source_parameters(
        self, j: int
    ) -> tuple[tuple[float, float, float], tuple[float, float, float], float, float, float]:
        """(position, unit direction, mean energy, energy sigma, lateral sigma) of the pencil that
        samples the histories of beamlet ``j``; a pencil source is the single pencil (``j = 0``)."""
        src = self.cfg.source
        if isinstance(src, BeamletSet):
            b = src.beamlets[j]
            return (
                b.position_mm,
                self.beamlet_dirs[j],
                b.kinetic_energy_mev,
                b.energy_sigma_mev,
                b.lateral_sigma_mm,
            )
        return (
            src.position_mm,
            self.eff.single_unit_direction(),
            src.kinetic_energy_mev,
            src.energy_sigma_mev,
            src.lateral_sigma_mm,
        )

    def _history(self, h: int, j: int = 0) -> None:
        F, K, V, r = self.F, self.K, self.V, self.R
        key = self.key
        nx, ny, nz = self.shape

        self.generation = 0
        self._sp_marked.clear()
        sid0 = self.primary_id if self.ion_nuc is not None else 0
        self._set_species(sid0)
        # source sampling (purpose 1) of the pencil of beamlet j (the pencil itself: j = 0)
        pos0, d, e_mean, e_sigma, l_sigma = self._source_parameters(j)
        energy, (px, py, pz) = sample_source(F, key, h, pos0, d, e_mean, e_sigma, l_sigma)
        if self.nuc is not None and energy > NUCLEAR_MAX_ENERGY_MEV:
            # nuclear runs: the cross sections end at 250 MeV and the Gaussian source is unbounded
            # (decision 0041 section 5, amended 2026-10-08), whatever the stopping tables cover;
            # the energy is booked as initial and unaccounted so that the ledger still closes
            self.counters["source_energy_out_of_range"] += 1
            self.tallies["initial"] += energy
            self.tallies["unaccounted"] += energy
            self._end(h, END_SOURCE_REJECTED, (px, py, pz), d, energy)
            return
        if not (self.e_cut <= energy <= self.e_table_max):
            self.counters["source_energy_out_of_range"] += 1
            self._end(h, END_SOURCE_REJECTED, (px, py, pz), d, energy)
            return
        self.tallies["initial"] += energy
        p1v1 = float(K.pv_mev(r(energy), self.mass))
        ux, uy, uz = d

        # entry into the world (vacuum outside)
        t_in, t_out = F.ray_box(V(r(px), r(py), r(pz)), V(r(ux), r(uy), r(uz)), self.lo, self.hi)
        t_in, t_out = float(t_in), float(t_out)
        if t_in > t_out or t_out < 0.0:
            self.tallies["escaped"] += energy
            self._end(h, END_MISSED_WORLD, (px, py, pz), (ux, uy, uz), energy)
            return
        t0 = max(t_in, 0.0)
        lo, hi = self.geo.lower_mm, self.geo.world_upper_mm
        px = min(max(px + ux * t0, lo[0]), hi[0])
        py = min(max(py + uy * t0, lo[1]), hi[1])
        pz = min(max(pz + uz * t0, lo[2]), hi[2])
        o, sp = self.geo.origin_mm, self.geo.spacing_mm
        ix = min(max(int(math.floor((px - o[0]) / sp[0])), 0), nx - 1)
        iy = min(max(int(math.floor((py - o[1]) / sp[1])), 0), ny - 1)
        iz = min(max(int(math.floor((pz - o[2]) / sp[2])), 0), nz - 1)

        self._path_mm = 0.0
        stack: list[tuple[float, ...]] = [
            (px, py, pz, ux, uy, uz, energy, float(sid0), 0.0, 0.0, ix, iy, iz, p1v1)
        ]
        # per-history LIFO stack (decision 0041 section 3): entries are (position, direction, T,
        # species id, genealogy id, generation, the parent's geometry voxel indices, p1v1)
        while stack:
            cur = stack.pop()
            if self.ion_nuc is not None:  # debug: the charge bound of the stack (decision 0047 s10)
                z_of = self.ion_nuc.z_of
                alive = z_of[int(cur[7])] + sum(z_of[int(e[7])] for e in stack)
                self._max_alive_charge = max(self._max_alive_charge, alive)
            self._particle(h, cur, stack)

    def _set_species(self, species: int) -> None:
        """Switch the per-particle table, mass, cutoff and species id (nuclear runs: p or d; ion +
        nuclear runs: any transported species of the registry)."""
        if self.ion_nuc is not None:
            it = self.ion_nuc
            sp = it.species[species]
            self.tab, self.mass, self.e_cut = (
                it.tables[species],
                self.sp_mass[species],
                it.e_cut_mev[species],
            )
            self.charge = self.R(float(sp.z))
            self.species_id, self.z_cur, self.a_cur = species, sp.z, sp.a
            self.p_ion = sp.z >= 2
            self._ion_rows_sp = it.rows.get(species)
            if self.p_ion and self.cfg.physics.multiple_scattering:
                self._load_mapping(species)
            return
        if self.nuc is not None:
            if species == 0:
                self.tab, self.mass, self.e_cut = self.tab_p, self.mass_p, self.e_cut_p
            else:
                self.tab, self.mass, self.e_cut = self.tab_d, self.mass_d, self.e_cut_d
            self.species_id = species  # without nuclear the species id is the source's

    def _particle(self, h: int, entry: tuple[float, ...], stack: list[tuple[float, ...]]) -> None:
        """Transport one particle of the stack; in an ion + nuclear run a Z = 1 track also books
        its omitted-interaction numerator ``T_birth (1 - exp(-tau))`` (decision 0047 section 6)."""
        if self.ion_nuc is None:
            self._particle_inner(h, entry, stack)
            return
        sid = int(entry[7])
        self._m_on, self._m_tau = sid in (0, 1, 2), 0.0
        if self.sp_mode is not None:  # D5: per-particle state of a fragment proton
            self._sp_ctx = sid == 0 and int(entry[9]) >= 1
            self._sp_tau = 0.0
            self._sp_interacted = self._sp_ctx and int(entry[8]) in self._sp_marked
        self._particle_inner(h, entry, stack)
        if self._m_on:
            self.ntallies["m_num_" + _PDT[sid]] += entry[6] * (1.0 - math.exp(-self._m_tau))

    def _particle_inner(
        self, h: int, entry: tuple[float, ...], stack: list[tuple[float, ...]]
    ) -> None:
        """Transport one particle of the stack (the step loop of decision 0039)."""
        cfg, F, EM, K, V, r = self.cfg, self.F, self.EM, self.K, self.V, self.R
        ph = cfg.physics
        key = self.key
        batch = h % self.n_batches
        nx, ny, nz = self.shape
        o, sp = self.geo.origin_mm, self.geo.spacing_mm
        px, py, pz, ux, uy, uz, energy = entry[:7]
        species, gid, gen = int(entry[7]), int(entry[8]), int(entry[9])
        ix, iy, iz = int(entry[10]), int(entry[11]), int(entry[12])
        p1v1 = entry[13]
        self.generation = gen
        self._set_species(species)
        trace_this = h < cfg.diagnostics.trace_histories and gen == 0
        # nuclear interactions of the PRIMARY proton only (decision 0041 section 3: secondaries
        # and deuterons have none in slice A)
        nuc_on = self.nuc is not None and gen == 0
        ion_on = self.ion_nuc is not None and self.p_ion and self._ion_rows_sp is not None
        nuc_on = nuc_on or ion_on
        sp_nuc = self._sp_ctx and self.sp_mode == "nuclear"  # D5: fragment proton, 0041 model
        nuc_on = nuc_on or sp_nuc
        nu_rows = None
        n_lam = 0.0
        nc = 0
        if nuc_on:  # birth: the optical depth to the first candidate (nuclear block 0, slot 0)
            n_lam = -math.log(self._nuc_u(h, gid, 0)[0])
            nc = 1
        steps = 0
        # first step of the particle's life: linearized analytic log-average of f_dM (~1e-3)
        birth = True
        blocks = 0
        zero_run = 0
        max_steps = self.eff.max_steps
        while True:
            if energy <= self.e_cut:
                if self.continuous_residual and (species == 0 or self.ion_nuc is not None):
                    _t_in, t_out = F.ray_box(V(r(px), r(py), r(pz)), V(r(ux), r(uy), r(uz)),
                                             self.lo, self.hi)  # fmt: skip
                    l_in = max(float(t_out), 0.0)
                    if uz > 0.0:
                        l_in = min(l_in, float((self.z_clip - r(pz)) / r(uz)))
                    e_esc, l_res = self._deposit_residual(
                        batch, (px, py, pz), (ux, uy, uz), energy, ix, iy, iz, l_in
                    )
                    self.tallies["cutoff"] += energy - e_esc
                    self.tallies["escaped"] += e_esc
                    self._frag_escape(e_esc)
                    if self.scorer is not None:
                        self._path_mm += l_res  # the residual sub-steps are scored path
                        if self._path_mm > self.path_bound_mm:
                            self.path_exceeded = 1
                    if e_esc > 0.0:  # the segment leaves the world: an escape at the crossing
                        pos = (px + ux * l_in, py + uy * l_in, pz + uz * l_in)
                        self._end(h, END_ESCAPED, pos, (ux, uy, uz), e_esc)
                        return
                else:
                    self.tallies["cutoff"] += energy
                    self._deposit_point(batch, (px, py, pz), energy)
                self._end(h, END_CUTOFF, (px, py, pz), (ux, uy, uz), energy)
                return
            if steps >= max_steps:
                self.tallies["truncated"] += energy
                self.counters["step_truncation"] += 1
                self._end(h, END_TRUNCATED, (px, py, pz), (ux, uy, uz), energy)
                return

            m = int(self.mat[ix, iy, iz])
            rho = float(self.dens[ix, iy, iz])
            s_hat = 0.0
            s0, r0 = self._stopping_range(m, energy)
            s_lin = s0 * rho / 10.0
            r_mm = r0 * 10.0 / rho
            pvec = V(r(px), r(py), r(pz))
            dvec = V(r(ux), r(uy), r(uz))
            d_geo, axis_pre = F.dda_next_clip(
                pvec, dvec, ix, iy, iz, self.origin, self.spacing, self.z_clip
            )
            s_el = F.eloss_step_limit(r(energy), r(s_lin), self.c_frac)
            s_rg = F.range_step_limit(r(r_mm), self.c_alpha, self.c_rho_f)
            # the D5 energy guard: no candidate on a step whose pre-step energy exceeds 250 MeV
            nuc_step = nuc_on and (not sp_nuc or energy <= NUCLEAR_MAX_ENERGY_MEV)
            if nuc_step:
                # majorant of the step: window value at the grid cell of E0 (step lookup) or the
                # end-of-range value for a range-limited step; d_nuc in mm (rate rho * S^ / cm)
                if ion_on:
                    assert self._ion_rows_sp is not None
                    nu_rows = self._ion_rows_sp[m]
                    k0 = self._ion_k0(nu_rows, energy)
                else:
                    if sp_nuc:
                        nu_rows = self._sp_nuc.rows[m]
                    else:
                        assert self.nuc is not None
                        nu_rows = self.nuc.rows[m]
                    k0 = int(
                        self.NU.grid_locate(energy, nu_rows.grid_e_mev, nu_rows.grid_e_mev.size)
                    )
                majorant_row = (
                    nu_rows.sigma_hat_end if float(s_rg) < float(s_el) else nu_rows.sigma_hat_window
                )
                s_hat = 0.0 if k0 < 0 else float(majorant_row[k0])
                if ion_on and s_hat <= 0.0:  # below the table floor: no interaction (declared)
                    d_nuc = BIG_LENGTH_MM
                else:
                    d_nuc = float(self.NU.nuclear_step_limit(r(n_lam), r(rho), r(s_hat)))
                s_w, reason = F.select_step_nuclear(d_geo, s_el, s_rg, self.c_smax, r(d_nuc))
            else:
                s_w, reason = F.select_step(d_geo, s_el, s_rg, self.c_smax)
            s = float(s_w)

            # block A
            wa = draw_block(key, h, gid, blocks, PURPOSE_TRANSPORT)
            blocks += 1
            ua = [u01_py(x, "float64") for x in wa]
            leg1 = ua[0] * s

            # multiple scattering
            d1x, d1y, d1z = ux, uy, uz
            if ph.multiple_scattering:
                e_mid = self._energy_from_range(m, r0 - rho * s / 20.0)
                inv_xs = r(self.tab.inv_rho_xs_cm2_g[m])
                pv_mid = K.pv_mev(r(e_mid), self.mass)
                if self.p_ion:
                    e_end = (
                        min(self._energy_from_range(m, r0 - rho * s / 10.0), energy)
                        if birth
                        else energy
                    )
                    if self.map_eval == "table":
                        var, st_map, miss = self.IM.mcs_variance_table(
                            self.map_ion, self.map_pro, self.map_comp, self.map_quad,
                            self.map_tab, m, self.charge, self.mass, pv_mid,
                            K.pv_mev(r(e_end), self.mass), r(p1v1), 1 if birth else 0, inv_xs,
                            r(rho), r(s),
                        )  # fmt: skip
                        self.counters["mcs_table_bracket_miss"] += int(miss)
                    else:
                        var, st_map = self.IM.mcs_variance(
                            self.map_ion, self.map_pro, self.map_comp, self.map_quad, m,
                            self.charge, self.mass, pv_mid, K.pv_mev(r(e_end), self.mass),
                            r(p1v1), 1 if birth else 0, inv_xs, r(rho), r(s),
                        )  # fmt: skip
                    var = float(var)
                    if st_map != 0:  # fail closed: the step scatters with zero variance
                        self.counters["mcs_mapping_failure"] += 1
                elif birth:
                    e_end = min(self._energy_from_range(m, r0 - rho * s / 10.0), energy)
                    var = float(
                        EM.scattering_variance_birth(
                            pv_mid,
                            K.pv_mev(r(e_end), self.mass),
                            r(p1v1),
                            self.one,
                            inv_xs,
                            r(rho),
                            r(s),
                        )
                    )
                else:
                    t_pow = EM.scattering_power_dm(pv_mid, r(p1v1), self.one, inv_xs, r(rho))
                    var = float(t_pow) * s
                theta = EM.polar_deflection(r(var), r(ua[1]))
                nd = EM.rotate_dir(dvec, theta, r(2.0 * math.pi * ua[2]))
                d1x, d1y, d1z = float(nd[0]), float(nd[1]), float(nd[2])

            # hinge and second leg
            hx, hy, hz = px + ux * leg1, py + uy * leg1, pz + uz * leg1
            if self.trunc_diag:
                # DIAGNOSTIC (T14 negative control, default off), "truncate-first": the planned
                # step already ends at the first plane the straight line (pre-hinge direction)
                # reaches (reason 0, axis_pre); the angle was sampled for that length, and the two
                # legs are travelled without cutting leg 2 again; the end point is then snapped
                # onto that plane (below) keeping the lateral displacement of the hinge path.
                leg2 = s - leg1
                axis2 = int(axis_pre) if int(reason) == 0 else -1
            else:
                leg2_w, axis2 = F.leg2_limit_clip(
                    V(r(hx), r(hy), r(hz)),
                    V(r(d1x), r(d1y), r(d1z)),
                    ix,
                    iy,
                    iz,
                    self.origin,
                    self.spacing,
                    r(s - leg1),
                    self.z_clip,
                )
                leg2 = float(leg2_w)
            nxp, nyp, nzp = hx + d1x * leg2, hy + d1y * leg2, hz + d1z * leg2
            exited = False
            if axis2 == 3:  # the clip plane z = z_exit: the particle leaves the world there
                if self.trunc_diag and s > 0.0:
                    self.ctrl_res = max(self.ctrl_res, abs(nzp - float(self.z_clip)) / s)
                    self.ctrl_sum[2] += float(self.z_clip) - nzp
                nzp = float(self.z_clip)
                exited = True
            elif axis2 >= 0:
                # the plane crossed: by the bent leg 2 normally, by the pre-hinge direction in the
                # truncate-first control
                d1a = (ux, uy, uz)[axis2] if self.trunc_diag else (d1x, d1y, d1z)[axis2]
                upward = 1 if d1a > 0.0 else 0
                idx = [ix, iy, iz]
                plane = float(F.plane_position(idx[axis2], upward, r(o[axis2]), r(sp[axis2])))
                if self.trunc_diag and s > 0.0:  # snap displacement relative to the step
                    got = (nxp, nyp, nzp)[axis2]
                    self.ctrl_res = max(self.ctrl_res, abs(got - plane) / s)
                    self.ctrl_sum[axis2] += plane - got
                idx[axis2] += 1 if upward else -1
                if axis2 == 0:
                    nxp = plane
                elif axis2 == 1:
                    nyp = plane
                else:
                    nzp = plane
                ix, iy, iz = idx
                exited = not (0 <= ix < nx and 0 <= iy < ny and 0 <= iz < nz)
            s_act = leg1 + leg2

            # energy loss
            tt = rho * s_act / 10.0
            e_r1 = self._energy_from_range(m, r0 - tt)
            if f_short_t(tt, r0, self.c_fshort) and e_r1 > energy:
                self.counters["energy_inversion"] += 1  # E1 > E0 from the inverse round trip
                e_r1 = energy
            s_branch = s0  # stopping power of the linear branch: at the midpoint energy
            if tt < float(self.c_fshort) * r0:
                e_half = energy - 0.5 * s0 * tt
                s_branch = self._stopping_range(m, e_half)[0]
            mean = EM.csda_mean_loss(r(energy), r(e_r1), r(s_branch), r(tt), r(r0), self.c_fshort)
            mean_f = float(mean)
            attempts = 1
            if ph.straggling:
                var_e = EM.bohr_variance(
                    r(energy - 0.5 * mean_f),
                    self.mass,
                    self.charge,
                    r(self.tab.z_over_a[m]),
                    r(rho),
                    r(s_act),
                )
                loss = mean_f
                accepted = False
                for k in range(MAX_REJECTION_ATTEMPTS):
                    wb = draw_block(key, h, gid, blocks, PURPOSE_TRANSPORT)
                    blocks += 1
                    ub = [u01_py(x, "float64") for x in wb]
                    lw, ok = self.straggle_attempt(
                        mean, var_e, r(ub[0]), r(ub[1]), r(ub[2]), r(ub[3])
                    )
                    attempts = k + 1
                    if ok:
                        loss = float(lw)
                        accepted = True
                        break
                if not accepted:
                    self.counters["straggling_rejection"] += 1
                    loss = mean_f
            else:
                draw_block(key, h, gid, blocks, PURPOSE_TRANSPORT)
                blocks += 1
                loss = mean_f
            loss = min(loss, energy)
            e_new = energy - loss
            deposit = energy - e_new

            # scoring: the deposit is apportioned along both legs by the linear stopping-power ramp
            # integrated over the path inside each voxel
            # (with scoring channels the legs of a step with s_act > 0 are walked even when
            # deposit = 0: fluence and LET do not depend on eps > 0)
            walk = deposit > 0.0 or (self.scorer is not None and s_act > 0.0)
            if walk:
                if self.scorer is not None and s_act > 0.0:
                    if self.nuc is None and self.ion_nuc is None:
                        self.scorer.begin_step(energy - 0.5 * mean_f, mean_f, s_act)
                    else:  # the species' water row and mass number
                        self.scorer.begin_step(energy - 0.5 * mean_f, mean_f, s_act, species)
                self._deposit_step(
                    batch, (px, py, pz), (ux, uy, uz), leg1, (hx, hy, hz), (d1x, d1y, d1z), leg2,
                    deposit, s_act, s0, self._stopping_range(m, e_new)[0],
                )  # fmt: skip
            if deposit > 0.0:
                self.tallies["step_deposit"] += deposit

            if self._m_on and s_act > 0.0:
                self._m_step(m, rho, s_act, energy - 0.5 * deposit)
            if self._sp_ctx:
                self._sp_step(batch, m, rho, s_act, energy, deposit, pz, nzp)
            px, py, pz = nxp, nyp, nzp
            ux, uy, uz = d1x, d1y, d1z
            energy = e_new
            steps += 1
            if self.scorer is not None:
                self._path_mm += s_act  # scored path of this history (the L channel's quantity)
                if self._path_mm > self.path_bound_mm:  # the capacity proof assumes L_h <= B_L
                    self.path_exceeded = 1
            if s_act > 0.0:
                birth = False
            if trace_this:
                self.trace.append(
                    [
                        h,
                        steps,
                        ix,
                        iy,
                        iz,
                        int(reason),
                        blocks,
                        attempts,
                        px,
                        py,
                        pz,
                        ux,
                        uy,
                        uz,
                        energy,
                        deposit,
                        s_act,
                    ]
                )
            if nuc_step:
                n_lam -= rho * s_hat * s_act / 10.0
                # majorant check after EVERY step (decision 0041 section 2): the Gamma straggling
                # tail is unbounded, so Sigma(E1) <= S^(E0) is not guaranteed by the window
                _acc, viol = self.NU.thinning_accept(
                    r(0.5), r(self._sigma(nu_rows, energy)), r(s_hat)
                )
                if viol:
                    self.counters["majorant_violation"] += 1
                    self.tallies["unaccounted"] += energy
                    self._end(h, END_NUCLEAR, (px, py, pz), (ux, uy, uz), energy)
                    return
                if int(reason) == 4 and axis2 < 0 and not exited and energy > self.e_cut:
                    # candidate at the post-step point (leg 2 not truncated)
                    nc, n_lam, done = self._candidate(
                        h, batch, gid, nc, nu_rows, s_hat, energy, (px, py, pz), (ux, uy, uz),
                        (ix, iy, iz), stack,
                    )  # fmt: skip
                    if done:
                        return
            if exited:
                self.tallies["escaped"] += energy
                self._frag_escape(energy)
                self._end(h, END_ESCAPED, (px, py, pz), (ux, uy, uz), energy)
                return
            zero_run = zero_run + 1 if s_act <= 0.0 else 0
            if zero_run > 3:
                self.tallies["truncated"] += energy
                self.counters["stall"] += 1
                self._end(h, END_TRUNCATED, (px, py, pz), (ux, uy, uz), energy)
                return
