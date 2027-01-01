"""Simulation driver, results and capabilities.

``Simulation(config)`` validates at construction (nothing is simulated if validation fails)
and ``run()`` returns a :class:`Result`. All reported quantities are per primary history:
energy in MeV, dose in Gy (``1 MeV/g = 1.602176634e-10 Gy``), computed with the exact
voxel-mass overlap of :mod:`ionmc.scoring`.

Fail-closed behaviour (decision 0037): a nonzero transport-limit counter makes the result
invalid; ``run()`` then raises :class:`~ionmc.errors.TransportLimitError` (carrying the invalid
result) unless ``RunOptions.allow_invalid_result`` is set, in which case the returned result has
``valid = False`` and every grid result is flagged ``valid = False``.
"""

from __future__ import annotations

import copy
import dataclasses
import time
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from types import MappingProxyType
from typing import Any, cast

import numpy as np
from numpy.typing import NDArray

from ionmc import config as _cfg_module
from ionmc import contract
from ionmc.config import (
    BACKENDS,
    CHANNEL_BACKENDS,
    DELTA_ELECTRON_MODELS,
    E_CUT_ION_DEFAULT_MEV_PER_U,
    ION_DOMAIN_MEV_PER_U,
    ION_PROJECTILES,
    MCS_MAPPING_EVALS,
    MCS_MODELS,
    PRECISIONS,
    STRAGGLING_MODELS,
    EffectiveConfig,
    SimulationConfig,
    cuda_available,
    validate,
)
from ionmc.environment import describe_environment
from ionmc.errors import TransportLimitError, UnsupportedCombinationError
from ionmc.influence import InfluenceMatrix, SpeciesInfluence
from ionmc.lookup import AXES as LOOKUP_AXES
from ionmc.lookup import AXIS_SPACINGS as LOOKUP_AXIS_SPACINGS
from ionmc.physics.exact_omega import (
    RESIDUAL_TOL,
    STEP_TOL,
    TABLE_BRACKET_FACTOR,
    TABLE_BRACKET_MIN,
    TABLE_EVAL_CONTRACT,
)
from ionmc.physics.projectiles import PROTON
from ionmc.provenance import data_block, models_block
from ionmc.scoring import (
    GENERATION_CHOICES,
    MEV_PER_G_TO_GY,
    TALLY_QUANTITIES,
    QuantityResult,
    ScoringGrid,
    reduce_batches,
    reduce_ratio,
    voxel_mass_g,
)
from ionmc.sources import BeamletSet
from ionmc.species import REGISTRY, producible
from ionmc.transport.channels import (
    CLASS_LOCAL,
    CLASS_STEP,
    EXCLUDED_CHANNEL_NAME,
    FE_F_MAX_EXPONENT,
    FE_F_MIN_EXPONENT,
    LOCAL_PIECE_COUNT_NAME,
    MAX_CHANNELS,
    MAX_PARTICLES,
    MAX_SPECTRUM_BINS,
    PIECE_COUNT_NAME,
    recombined_sums,
)
from ionmc.transport.run import run_range, run_transport
from ionmc.transport.species_raw import SpeciesBeamletRaw
from ionmc.transport.tally import (
    ION_NUCLEAR_TALLY_NAMES,
    NUCLEAR_TALLY_NAMES,
    QUANTUM_MEV,
    BeamletAccumulation,
    BeamletBalance,
    BeamletRaw,
    ChannelRaw,
    RawTransport,
)


@dataclass(frozen=True)
class TransportCounters:
    """Transport-limit counters; any nonzero value invalidates the result.

    ``step_truncation``: histories stopped by ``max_steps``; ``stall``: histories stopped after
    more than three consecutive zero-length steps; ``straggling_rejection``: straggling samples
    that exceeded 64 attempts; ``genealogy_overflow`` and ``queue_overflow``: secondary
    bookkeeping limits (always 0 until secondaries exist); ``source_energy_out_of_range``:
    sampled source energies outside ``[E_cut, table maximum]``; ``energy_inversion``: steps in
    which the inverse-range energy exceeded the initial energy (clamped to it);
    ``accumulator_overflow``: a fixed-point voxel accumulator reached its capacity;
    ``scoring_pieces_overflow``: a leg of the track-length scoring crossed more voxel pieces than
    the validated bound (the remainder is deposited in the last voxel and the result is invalid).
    """

    step_truncation: int = 0
    stall: int = 0
    straggling_rejection: int = 0
    genealogy_overflow: int = 0
    queue_overflow: int = 0
    source_energy_out_of_range: int = 0
    energy_inversion: int = 0
    accumulator_overflow: int = 0
    scoring_pieces_overflow: int = 0

    @property
    def any_nonzero(self) -> bool:
        """True if any counter is nonzero."""
        return any(self.as_dict().values())

    def as_dict(self) -> dict[str, int]:
        """The counters as a dictionary."""
        return {
            "step_truncation": self.step_truncation,
            "stall": self.stall,
            "straggling_rejection": self.straggling_rejection,
            "genealogy_overflow": self.genealogy_overflow,
            "queue_overflow": self.queue_overflow,
            "source_energy_out_of_range": self.source_energy_out_of_range,
            "energy_inversion": self.energy_inversion,
            "accumulator_overflow": self.accumulator_overflow,
            "scoring_pieces_overflow": self.scoring_pieces_overflow,
        }


@dataclass(frozen=True)
class IonTransportCounters(TransportCounters):
    """The counters of an ion run (z >= 2): the transport-limit counters plus
    ``mcs_mapping_failure``, the number of steps whose exact-Omega mapping of f_dM returned a
    nonzero status (decision 0043 section 3; the step scatters with zero variance and the result
    is invalid), and the diagnostic ``mcs_table_bracket_miss``, the number of steps of the
    table-accelerated root (``mcs_mapping_eval = "table"``) whose initial tight starting bracket
    had no sign change, so that the widened or the full bracket was used (performance only: the
    step still returns the exact root; it never invalidates a result). A step without a starting
    guess (state outside the table or in an uncovered cell) uses the full bracket from the start
    and is not counted."""

    mcs_mapping_failure: int = 0
    mcs_table_bracket_miss: int = 0

    @property
    def any_nonzero(self) -> bool:
        """True if any counter that invalidates a result is nonzero (not the diagnostic
        ``mcs_table_bracket_miss``)."""
        d = self.as_dict()
        d.pop("mcs_table_bracket_miss")
        return any(d.values())

    def as_dict(self) -> dict[str, int]:
        """The counters as a dictionary (with the ion block)."""
        return {
            **super().as_dict(),
            "mcs_mapping_failure": self.mcs_mapping_failure,
            "mcs_table_bracket_miss": self.mcs_table_bracket_miss,
        }


@dataclass(frozen=True)
class IonNuclearTransportCounters(TransportCounters):
    """The counters of an ion + nuclear run (decision 0047 section 9): every block in the order
    ``COUNTER_NAMES``, ion, nuclear, ion + nuclear.  ``generation_cap_overflow``,
    ``fragment_above_domain``, ``secondary_proton_above_250`` and ``partition_failure`` and the
    diagnostic ``mcs_table_bracket_miss`` are reported, they do not invalidate a result (the
    evidence-run thresholds of section 6 are applied by the grading script); every other counter
    does."""

    mcs_mapping_failure: int = 0
    mcs_table_bracket_miss: int = 0
    majorant_violation: int = 0
    nuclear_rejection_limit: int = 0
    nuclear_conservation: int = 0
    generation_cap_overflow: int = 0
    fragment_above_domain: int = 0
    secondary_proton_above_250: int = 0
    partition_failure: int = 0
    fragment_untabulated: int = 0
    partition_lambda_fallback: int = 0

    _REPORT_ONLY = (
        "mcs_table_bracket_miss",
        "generation_cap_overflow",
        "fragment_above_domain",
        "secondary_proton_above_250",
        "partition_failure",
        "fragment_untabulated",
        "partition_lambda_fallback",
    )

    @property
    def any_nonzero(self) -> bool:
        return any(v for k, v in self.as_dict().items() if k not in self._REPORT_ONLY)

    def as_dict(self) -> dict[str, int]:
        return {f.name: int(getattr(self, f.name)) for f in dataclasses.fields(self)}


@dataclass(frozen=True)
class NuclearTransportCounters(TransportCounters):
    """The counters of a ``nuclear=True`` run (decision 0041 section 5): the transport-limit
    counters plus the conditional block. ``majorant_violation``: candidates with
    ``Sigma(E1) > S^(E0)``; ``nuclear_rejection_limit``: events that exhausted 64 attempts;
    ``nuclear_conservation``: events whose ledger ``T1 = sum T_lab + T_r + binding + imbalance``
    missed by more than 1e-9 T1 (should never fire). Any nonzero value invalidates the result."""

    majorant_violation: int = 0
    nuclear_rejection_limit: int = 0
    nuclear_conservation: int = 0

    def as_dict(self) -> dict[str, int]:
        """The counters as a dictionary (with the nuclear block)."""
        return {
            **super().as_dict(),
            "majorant_violation": self.majorant_violation,
            "nuclear_rejection_limit": self.nuclear_rejection_limit,
            "nuclear_conservation": self.nuclear_conservation,
        }


@dataclass(frozen=True)
class EnergyBalance:
    """Energy bookkeeping summed over all histories [MeV] (not per primary).

    Every tally is accumulated independently. ``cutoff_mev`` (the energy below ``E_cut``
    deposited by the end-of-range model: at the end point for ``point_v1``, along the residual
    path for ``continuous_residual_v1``, whose part beyond the world is excluded here and tallied
    in ``escaped_mev``) is part of the grid and outside deposits; the closure identity is
    ``initial = step_deposit + cutoff + escaped + truncated + unaccounted`` and, for every
    grid, ``in_grid + quantization + outside = step_deposit + cutoff`` (``quantization`` is the
    summed rounding residual of the fixed-point grids, at most q/2 per deposited piece).
    """

    initial_mev: float
    step_deposit_mev: float
    cutoff_mev: float
    escaped_mev: float
    truncated_mev: float
    unaccounted_mev: float
    in_grid_mev: tuple[float, ...]
    outside_mev: tuple[float, ...]
    quantization_mev: tuple[float, ...] = ()

    @property
    def nuclear_destinations_mev(self) -> float:
        """Energy in the conditional nuclear destinations (0 here; see the nuclear subclass)."""
        return 0.0

    @property
    def local_deposit_mev(self) -> float:
        """Local deposits counted in the grid identity besides step deposit and cutoff (0 here)."""
        return 0.0

    @property
    def closure_residual_mev(self) -> float:
        """``initial`` minus the sum of all independently tallied destinations."""
        return self.initial_mev - (
            self.step_deposit_mev
            + self.cutoff_mev
            + self.escaped_mev
            + self.truncated_mev
            + self.unaccounted_mev
            + self.nuclear_destinations_mev
        )

    @property
    def relative_residual(self) -> float:
        """``|closure residual| / initial`` (0 if nothing was simulated)."""
        if self.initial_mev == 0.0:
            return 0.0
        return abs(self.closure_residual_mev) / self.initial_mev

    def grid_relative_residual(self, grid: int) -> float:
        """``|in_grid + quantization + outside - (step_deposit + cutoff)| / initial``."""
        if self.initial_mev == 0.0:
            return 0.0
        total = self.step_deposit_mev + self.cutoff_mev + self.local_deposit_mev
        quant = self.quantization_mev[grid] if self.quantization_mev else 0.0
        return abs(self.in_grid_mev[grid] + quant + self.outside_mev[grid] - total) / (
            self.initial_mev
        )


ION_FRAGMENT_ABOVE_DOMAIN = "fragment_above_domain_energy"


@dataclass(frozen=True)
class NuclearEnergyBalance(EnergyBalance):
    """Energy balance of a ``nuclear=True`` run (decision 0041 section 5, amended 2026-10-07):
    ``initial = step_deposit + cutoff + nuclear_local + escaped + nuclear_escaped_neutron +
    nuclear_escaped_gamma + nuclear_binding + nuclear_imbalance + truncated + unaccounted`` and,
    for every grid, ``in_grid + quantization + outside = step_deposit + cutoff + nuclear_local``.
    An ion + nuclear run also carries the additive destination ``fragment_above_domain_energy``
    (0047 section 9) in ``nuclear_mev``.
    ``nuclear_mev`` holds the six ``NUCLEAR_TALLY_NAMES`` (``nuclear_alpha_local`` is the alpha
    part of ``nuclear_local``, not a separate destination; ``nuclear_binding`` and
    ``nuclear_imbalance`` are signed)."""

    nuclear_mev: Mapping[str, float] = field(default_factory=dict)

    @property
    def nuclear_destinations_mev(self) -> float:
        n = self.nuclear_mev
        return (
            n["nuclear_local"]
            + n["nuclear_escaped_neutron"]
            + n["nuclear_escaped_gamma"]
            + n["nuclear_binding"]
            + n["nuclear_imbalance"]
            + n.get(ION_FRAGMENT_ABOVE_DOMAIN, 0.0)  # additive, ion + nuclear runs (0047 sec. 9)
        )

    @property
    def local_deposit_mev(self) -> float:
        return float(self.nuclear_mev["nuclear_local"])


@dataclass(frozen=True, eq=False)
class GridResult:
    """Results of one scoring grid; arrays have shape ``(nx, ny, nz)`` (batch array
    ``(B, nx, ny, nz)``). Everything is per primary.

    ``energy_mev``/``energy_std_mev``: mean deposited energy per primary and its standard
    error [MeV]; ``dose_gy``/``dose_std_gy``: dose per primary [Gy] and standard error;
    ``relative_uncertainty``: ``std / mean`` (NaN where the mean is 0: an undefined value is
    never reported as zero); ``defined_mask``: voxels with positive mean energy and mass;
    ``mass_g``: exact voxel mass [g] (0 outside the geometry; dose is NaN there);
    ``n_nonzero_batches``: batches with a nonzero sum; ``sparse_mask``: defined voxels with
    fewer than ``B/2`` nonzero batches (their uncertainty is unreliable);
    ``low_batch_count``: ``B < 10`` (variance estimate itself is poor); ``batch_energy_mev``:
    per-batch estimates ``E_b / (N/B)``; ``valid``: False if the run was invalid (the arrays
    are then not physically meaningful).
    """

    name: str
    energy_mev: NDArray[np.float64]
    energy_std_mev: NDArray[np.float64]
    dose_gy: NDArray[np.float64]
    dose_std_gy: NDArray[np.float64]
    relative_uncertainty: NDArray[np.float64]
    defined_mask: NDArray[np.bool_]
    mass_g: NDArray[np.float64]
    n_nonzero_batches: NDArray[np.int32]
    sparse_mask: NDArray[np.bool_]
    low_batch_count: bool
    batch_energy_mev: NDArray[np.float64]
    valid: bool
    species_energy_mev: NDArray[np.float64] | None = None
    """Ion + nuclear runs (0047 rule E): mean deposited energy per primary of every species slice,
    shape ``(nx, ny, nz, 16)``, last axis ``2 (Z - 1) + (0 primary | 1 secondary)``; the sum over
    the axis is ``energy_mev`` (to rounding). None for every other run."""
    species_dose_gy: NDArray[np.float64] | None = None
    """Dose of every species slice, shape of ``species_energy_mev`` (NaN where the mass is 0)."""
    quantities: Mapping[str, QuantityResult] = field(default_factory=lambda: MappingProxyType({}))


@dataclass(frozen=True, eq=False)
class Result:
    """Result of a transport run (see :class:`GridResult`, :class:`EnergyBalance`).

    ``valid`` is False if any transport-limit counter is nonzero. ``timings`` in seconds:
    ``setup``, ``compile`` (0 for the Python backend), ``transport``, ``reduce``, ``total``.
    ``diagnostics`` holds the optional diagnostics requested in the configuration;
    ``transport_report`` holds backend facts (workers, per-worker device, compile seconds,
    chunking, register count) that are not part of the physics result.
    """

    valid: bool
    requested_config: SimulationConfig
    effective_config: EffectiveConfig
    backend: str
    device: str
    precision: str
    seed: int
    rng: dict[str, Any]
    n_histories: int
    n_batches: int
    grids: tuple[GridResult, ...]
    energy_balance: EnergyBalance
    counters: TransportCounters
    timings: dict[str, float]
    environment: dict[str, Any]
    diagnostics: dict[str, Any] = field(default_factory=dict)
    transport_report: dict[str, Any] = field(default_factory=dict)
    channel_raw: ChannelRaw | None = None
    lookups: tuple[dict[str, Any], ...] = ()
    beamlet_raw: BeamletRaw | None = None
    """Raw per-beamlet balances and influence accumulators of a beamlet run (V3-007 S2; python
    backend; the CSC conversion and persistence are S4/S5), else None."""
    ion_nuclear_tallies: Mapping[str, float] = field(default_factory=dict)
    """The ``ION_NUCLEAR_TALLY_NAMES`` totals (MeV) of an ion + nuclear run (0047 section 9;
    persisted by schema 1.2), empty otherwise."""

    def channel_batches(self, index: int) -> NDArray[np.int64]:
        """Integer per-batch accumulators ``[B, size]`` of channel ``index`` of the compiled plan
        (``effective_config.channels``), in units of its quantum ``2^-k``."""
        plan = self.effective_config.channels
        if plan is None or self.channel_raw is None:
            raise KeyError("this result has no scoring channels")
        c = plan.channels[index]
        if c.recombined_from:
            raise KeyError(
                f"channel {index} is the exact recombination of the sub-accumulators "
                f"{list(c.recombined_from)} (no integer accumulator of its own)"
            )
        out: NDArray[np.int64] = self.channel_raw.acc[:, c.offset : c.offset + c.size].copy()
        return out

    def grid(self, name: str) -> GridResult:
        """The grid result named ``name``."""
        for g in self.grids:
            if g.name == name:
                return g
        raise KeyError(f"no scoring grid named {name!r}")


def _tally_capabilities(nuclear: bool = False) -> dict[str, Any]:
    """The scoring-channel part of the capability report (decision 0040). Every entry is derived
    from the objects that enforce it (``CHANNEL_BACKENDS``, ``TALLY_QUANTITIES``, ``AXES``,
    ``producible``), so the report cannot drift from the validation. With ``nuclear=True`` the
    producible species, the generations and their note follow the nuclear engine (secondary
    protons and deuterons, generation >= 1, are transported and accepted)."""
    pairs = sorted(producible(PROTON, nuclear=nuclear))
    producible_generations = sorted({g for _, g in pairs})
    # a proton source + nuclear=True runs on the Python reference only (warp kernels are
    # V3-005B): the proton-scope tally backends are limited accordingly and the warp ones listed
    # as deferred; [2026-12-16, CAP-B1 flip] an ion source + nuclear=True also scores on warp-cpu
    # float64 (pencil, one process): 'backends_by_source' is derived per source from the contract
    tally_backends = ("python",) if nuclear else CHANNEL_BACKENDS
    deferred = {
        "deferred_backends": {
            b: (
                "V3-005B (proton source); an ion source + nuclear=True is supported since the "
                "CAP-B1 flip (see 'backends_by_source')"
                if b == "warp-cpu"
                else "V3-005B"
            )
            for b in CHANNEL_BACKENDS
            if b != "python"
        },
        "backends_scope": (
            "proton source (decision 0041); the backends that score tallies for every source "
            "species are 'backends_by_source'"
        ),
        "backends_by_source": {
            proj.name: [
                b
                for b in CHANNEL_BACKENDS
                if contract.run_combination_status(b, "float64", True, True, False, 1, proj)[0]
                == contract.OK
            ]
            for proj in (PROTON, *ION_PROJECTILES)
        },
    }
    return {
        "quantities": list(TALLY_QUANTITIES),
        "backends": {
            b: {
                "quantities": list(TALLY_QUANTITIES),
                "available": b != "warp-cuda" or cuda_available(),
            }
            for b in tally_backends
        },
        **(deferred if nuclear else {}),
        "producible": [{"species": n, "generation": g} for n, g in pairs],
        "producible_scope": (
            "proton source; the matrix of every source species is 'producible_by_source' "
            "(equal to species_details[<species>]['tallies']['producible'])"
        ),
        "producible_by_source": {
            proj.name: [
                {"species": n, "generation": g}
                for n, g in sorted(producible(proj, nuclear=nuclear))
            ]
            for proj in (PROTON, *ION_PROJECTILES)
        },
        "generations": {
            "accepted": [
                g for g in GENERATION_CHOICES if g == "all" or g in producible_generations
            ],
            "rejected": [
                g for g in GENERATION_CHOICES if g != "all" and g not in producible_generations
            ],
            "note": (
                "secondary protons and deuterons (generation >= 1) are transported and accepted "
                "(nuclear=True, decision 0041)"
                if nuclear
                else "no secondary particles without nuclear interactions (nuclear=False); "
                "secondaries need nuclear=True (proton source, decision 0041)"
            ),
        },
        "let_medium": ["water"],
        "dose_reference": ["medium"],
        "lookup": {
            "axes": list(LOOKUP_AXES),
            "axis_spacings": list(LOOKUP_AXIS_SPACINGS),
            "uniform_axis_required": True,
            "non_uniform": "rejected; resample_uniform() is the explicit, recorded alternative",
            "values": "per species, finite and non-negative; clinical tables and RBE models "
            "do not ship",
            "max_value_range": [2.0**FE_F_MIN_EXPONENT, 2.0**FE_F_MAX_EXPONENT],
            "max_value_range_note": "the largest value of a requested table must lie in "
            f"[2^{FE_F_MIN_EXPONENT}, 2^{FE_F_MAX_EXPONENT}] (fixed-point scale and bound "
            "representable); other magnitudes fail closed",
        },
        "fluence_spectrum": {
            "edges": "uniform in energy or in ln energy (MeV per nucleon), under/overflow bins",
            "max_bins": MAX_SPECTRUM_BINS,
        },
        "automatic_channels": [PIECE_COUNT_NAME, LOCAL_PIECE_COUNT_NAME, EXCLUDED_CHANNEL_NAME],
        "max_channels": MAX_CHANNELS,
        "fail_closed": [
            "unknown or unproducible species"
            if nuclear
            else "unknown or unproducible species, generation 'secondary'",
            "let_medium other than water, dose_reference other than medium",
            "unknown grid or lookup, duplicate or reserved request names, unused lookups",
            "lookup species gaps, axis coverage gaps, sha256 mismatch, non-uniform tables or "
            "spectrum edges, negative or non-finite lookup values",
            "a quantum above the precision floor, accumulator memory above the budget",
            "a backend without channels"
            + (
                " (warp backends with a proton source + nuclear=True until V3-005B; an ion "
                "source + nuclear=True scores on warp-cpu float64 since the CAP-B1 flip, "
                "warp-cuda refused)"
                if nuclear
                else ""
            ),
        ],
    }


E_CUT_DEUTERON_DEFAULT_MEV = 4.0  # PhysicsOptions.e_cut_deuteron_mev (checked by a test)


def _ion_nuclear_capabilities() -> dict[str, Any]:
    """The ion-source counterpart of the proton nuclear fields (decision 0047); every value is
    read from the constant the validation or the engine reads it from."""
    from ionmc._result_schema_1_2 import VALIDATION_STATUS_ION_NUCLEAR
    from ionmc.config import A13_CANDIDATE_TABLE_ID, PhysicsOptions
    from ionmc.nuclear.ion_build import BUILDER_VERSION, SCHEMA
    from ionmc.physics.stopping_models import BETHE_V3_ID
    from ionmc.transport.ion_path_terms import PATH_TERMS_RULE, generation_cap
    from ionmc.transport.run import CONS5_BOUNDS, CONS5_EXACT_ZERO
    from ionmc.transport.warp_ion_nuclear import BACKEND_QUALIFICATION

    return {
        "sources": [p.name for p in ION_PROJECTILES],
        "backends": _nuclear_backends(ION_PROJECTILES[0]),
        "backend_qualification": BACKEND_QUALIFICATION,
        # [V3-009 A-17 (8)(c)] the value result.json records for every ion + nuclear run
        "validation_status": dict(VALIDATION_STATUS_ION_NUCLEAR),
        # [2026-12-20, V3-009 A-13] the explicit candidate arm; selected only by
        # physics.nuclear_ion_candidate="a12-k", never a default
        "candidates": [
            {
                "name": "a12-k",
                "table_id": A13_CANDIDATE_TABLE_ID,
                "labels": ["single-node", "same-technique"],
                "default": False,
            }
        ],
        "table_family": "nuclear-ion",
        "table": "derived nuclear-ion table by id (NuclearIonTable: loaded, re-hashed, "
        "source pins and qualification checked)",
        "table_builder": BUILDER_VERSION,
        "table_schema": SCHEMA,
        "stopping_model_required": BETHE_V3_ID,
        "stopping_model_rule": "ion-nuclear-v3-default (decision 0047 section 7, A-7)",
        "generation_cap": generation_cap(),
        "max_particles_per_history": MAX_PARTICLES,
        "path_terms_rule": PATH_TERMS_RULE,
        "capacity": "per-species path terms and the exothermic energy bound follow decision "
        "0047 (rule 'path_terms_rule'); MAX_PARTICLES bounds the particles of one history",
        "cutoff_rule": "e_cut_ion_mev_per_u x A per transported species (a secondary proton "
        "therefore uses e_cut_ion_mev_per_u x 1)",
        "cutoff_mev_per_u_default": PhysicsOptions.__dataclass_fields__[
            "e_cut_ion_mev_per_u"
        ].default,
        "e_cut_mev_applies": "proton sources only; refused for an ion source unless default",
        "cons5_bounds": dict(CONS5_BOUNDS),
        "cons5_exact_zero": list(CONS5_EXACT_ZERO),
        "cons5_reference": "row CONS-5 (validation plan v3-009; decision 0047 sections 5, 6, 9)",
    }


def _nuclear_backends(species: Any) -> list[str]:
    """The backends the contract accepts for ``species`` with nuclear=True (float64, pencil
    source, one process, no tallies or trace), derived from ``contract.run_combination_status``."""
    return [
        b
        for b in _cfg_module.BACKENDS
        if contract.run_combination_status(b, "float64", True, False, False, 1, species)[0]
        == contract.OK
    ]


def _nuclear_capabilities() -> dict[str, Any]:
    """The ``nuclear`` section of the capability report (only with ``nuclear=True``)."""
    pairs = sorted(producible(PROTON, nuclear=True))
    by_source = {
        proj.name: sorted(n for n, g in producible(proj, nuclear=True) if g == "secondary")
        for proj in (PROTON, *ION_PROJECTILES)
    }  # [2026-12-01, V3-009 S6a fix 2] source-aware: the fragments of an ion source included
    from ionmc.transport.warp_ion_nuclear import QUALIFICATION_EVIDENCE_SHA

    by_src = {p.name: _nuclear_backends(p) for p in (PROTON, *ION_PROJECTILES)}
    return {
        "backends": [b for b in _cfg_module.BACKENDS if any(b in v for v in by_src.values())],
        "warp_backends": "warp-cpu float64 only, ion model of decision 0047, qualified by the "
        "plan A-8 B1 rows at "
        + QUALIFICATION_EVIDENCE_SHA
        + "; warp-cuda rejected before transport",
        "backends_by_source": by_src,
        "source": "proton (E0 + 6 sigma_E <= 250 MeV) and, for ions, the ion + nuclear model "
        "(python or warp-cpu float64, bethe-ionmc-v3, decision 0047); 'producible' and "
        "'secondaries' are the proton scope, 'secondaries_by_source' the matrix of every source",
        "stopping": "analytic Bethe (deuteron table needed); 'nist-star' is rejected",
        "table": "derived nuclear-proton table by id (loaded, re-hashed, source pins checked)",
        "elements": "every element of every material needs an evaluated or surrogate entry",
        "producible": [{"species": n, "generation": g} for n, g in pairs],
        "secondaries": ["proton", "deuteron"],
        "secondaries_by_source": by_source,
        "local_deposit": "nuclear_local (alpha, residual recoil; generation = parent + 1)",
        "deuteron_cutoff_mev_default": E_CUT_DEUTERON_DEFAULT_MEV,
        "max_particles_per_history": MAX_PARTICLES,
        "capacity": "B_L and the E bound follow decision 0041 section 5 (amended 2026-10-08)",
        "scope_of_the_fields_above": "proton source only (decision 0041), except 'backends', "
        "'warp_backends' and 'backends_by_source', which cover every source; ion sources: see "
        "'ion'",
        "ion": _ion_nuclear_capabilities(),
    }


_PROTON_DOMAIN_NOTE = (
    "source energy E0 in [2 e_cut_mev, stopping-table maximum] total MeV (default e_cut_mev 2.0 "
    "MeV; the default Bethe table reaches 500 MeV); with nuclear=True E0 + 6 sigma_E <= 250 MeV"
)


def _proton_energy_domain() -> dict[str, Any]:
    """Proton source energy domain: numbers derived from the enforcing constants and the model
    registry (``contract.source_window_total_mev``); the prose is labelled informative."""
    from ionmc.physics.stopping_models import STOPPING_MODELS

    windows = {}
    for mid in STOPPING_MODELS:
        w = contract.source_window_total_mev(PROTON, mid)
        wn = contract.source_window_total_mev(PROTON, mid, nuclear=True)
        windows[mid] = {
            "min": None if w is None else w[0],
            "max": None if w is None else w[1],
            "max_nuclear": None if wn is None else wn[1],
        }
    return {
        "unit": "MeV (total kinetic energy)",
        "rule": "E0 and E0 + 6 sigma_E inside [2 x cutoff, model maximum]; see windows_by_model",
        "windows_by_model": windows,
        "informative": _PROTON_DOMAIN_NOTE,
    }


def _source_tallies(pairs: list[tuple[str, str]], ion: bool, nuclear: bool) -> dict[str, Any]:
    """Per-source tally capability of a mode ([2026-12-01, V3-009 S6a fix 1]): for an ion source
    with ``nuclear=True`` the accepted quantities are ``config.ION_NUCLEAR_TALLY_QUANTITIES`` (what
    ``validate`` enforces and the CAP-1 sweep checks) and the others are listed as refused with the
    contract rule; every other mode accepts every quantity."""
    from ionmc.config import ION_NUCLEAR_TALLY_QUANTITIES
    from ionmc.contract import run_combination_status

    accepted = [
        q for q in TALLY_QUANTITIES if not (ion and nuclear) or q in ION_NUCLEAR_TALLY_QUANTITIES
    ]
    entry: dict[str, Any] = {
        "producible": [{"species": n, "generation": g} for n, g in pairs],
        "quantities": accepted,
        "note": (
            "primary generation of the source species only; other species and "
            "generation 'secondary' fail closed"
            if not nuclear
            else "primary and nuclear secondaries (protons, deuterons, nuclear_local)"
            if not ion
            else "primary and nuclear secondaries (every transported species, "
            "species_transported == producible())"
        ),
    }
    if ion and nuclear:
        rule = run_combination_status(
            "python", "float64", True, True, False, 1, ION_PROJECTILES[0], True
        )[1]
        entry["refused_quantities"] = {q: rule for q in TALLY_QUANTITIES if q not in accepted}
        entry["conditional"] = {  # [2026-12-02, V3-009 S6b] documented open finding
            "rule": "let-quantum-floor",
            "quantities": [q for q in accepted if q.startswith(("let_", "lookup_"))],
            "note": _let_floor_note(),
        }
    return entry


LET_FLOOR_FROZEN_CASES: tuple[tuple[str, tuple[float, ...]], ...] = (
    ("alpha", (120.0, 180.0, 220.0)),
    ("carbon12", (200.0, 300.0, 400.0)),
    ("oxygen16", (150.0, 250.0, 300.0, 400.0)),
)
"""The ten frozen V3-009 cases (projectile, MeV/u) that pass the ``let-quantum-floor`` rule at
``LET_FLOOR_FROZEN_N`` histories in ``LET_FLOOR_FROZEN_B`` batches with the host-built table
``LET_FLOOR_FROZEN_TABLE`` (since S6b-2: per-species LS2 sub-accumulators and the v2 energy
bound; plan v3-009 and decision 0047 limitation 14).  The report's note is built from these."""
LET_FLOOR_FROZEN_N, LET_FLOOR_FROZEN_B = 3000, 10
LET_FLOOR_FROZEN_TABLE = (
    "d882c587a07ef61e31aa60e1f979604066df15ab12256c363c3203a6b556d095"  # A-7 (campaign 1: ca653279)
)


def _let_floor_note() -> str:
    cases = "; ".join(
        f"{name} " + "/".join(f"{e:g}" for e in energies)
        for name, energies in LET_FLOOR_FROZEN_CASES
    )
    return (
        "LET and lookup tallies are refused when the LS/LS2/FE quantum exceeds the precision "
        "floor (rule let-quantum-floor, evaluated by validate for every configuration); all "
        f"{sum(len(e) for _, e in LET_FLOOR_FROZEN_CASES)} frozen cases ({cases} MeV/u at "
        f"N = {LET_FLOOR_FROZEN_N}, B = {LET_FLOOR_FROZEN_B}, table "
        f"{LET_FLOOR_FROZEN_TABLE[:8]}) pass it; other configurations that would overflow "
        "the floor are still refused"
    )


def _species_capabilities(nuclear: bool = False) -> dict[str, Any]:
    """Per-species capability matrix, derived from the objects that enforce it
    (``ION_PROJECTILES``, ``ION_DOMAIN_MEV_PER_U``, ``producible``, ``validate``)."""
    out: dict[str, Any] = {}
    for proj in (PROTON, *ION_PROJECTILES):
        ion = proj.z >= 2
        pairs = sorted(producible(proj, nuclear=nuclear))  # ion + nuclear: fragments included
        entry: dict[str, Any] = {
            "symbol": proj.symbol,
            "z": proj.z,
            "a": proj.a,
            "kind": "ion (z >= 2)" if ion else "proton",
            "energy_domain": (
                {
                    "unit": "MeV/u",
                    "min": ION_DOMAIN_MEV_PER_U[proj.name][0],
                    "max": ION_DOMAIN_MEV_PER_U[proj.name][1],
                    "rule": (
                        "min <= (E0 - 6 sigma_E)/A and E0/A <= max and (E0 + 6 sigma_E)/A <= max "
                        "(the whole interval E0 +- 6 sigma_E lies inside [min, max]; ion + "
                        "nuclear, decision 0043 section 5, V3-009)"
                        if nuclear
                        else "min <= E0/A and (E0 + 6 sigma_E)/A <= max (decision 0043 section 5)"
                    ),
                }
                if ion
                else _proton_energy_domain()
            ),
            "cutoff": (
                {
                    "rule": "e_cut_ion_mev_per_u x A (total MeV); e_cut_mev stays at its default",
                    "e_cut_ion_mev_per_u_default": E_CUT_ION_DEFAULT_MEV_PER_U,
                    "e_cut_effective_mev_default": E_CUT_ION_DEFAULT_MEV_PER_U * proj.a,
                }
                if ion
                else {"rule": "e_cut_mev (total MeV)", "e_cut_mev_default": 2.0}
            ),
            "nuclear": (
                "supported on the backends "
                + ", ".join(_nuclear_backends(proj))
                + " (python reference; warp-cpu float64 pencil single-process since the CAP-B1 "
                "flip, warp-cuda refused) with nuclear=True and stopping_model "
                "'bethe-ionmc-v3' (V3-009: exclusive ion event model, fragment transport; "
                "water = evidence candidate, other H/C/N/O/P/Ca compositions theory-only; Z = 1 "
                "secondaries are EM-only and the omitted-interaction estimate M is a diagnostic; "
                "pencil tallies supported (dose, fluence, species fluence); LET/lookup S6b; "
                "influence as 16 species slices + composite (S5b; "
                "species dose slices are always scored); persisted: true (schema 1.2); "
                "transported species = the producible() set: the primary and every registry "
                "species with Z <= Z_P and A <= A_P); status: unvalidated (V3-009 A-17)"
                if ion
                else "supported on the python backend with nuclear=True (proton source only)"
            ),
            "mcs": (
                {
                    "model": "differential_moliere with the exact-Omega mapping of f_dM",
                    "evaluation": (
                        "exact root solve on every step in both modes: mcs_mapping_eval 'table' "
                        "(default: the root started from a tight bracket around a bilinear "
                        "pv_eq/pv table built by the root solve; the table is an accelerator "
                        "only) or 'root' (the root from the full proton-path bracket)"
                    ),
                    "mapping_domain": (
                        "the mapping is defined where the proton-equivalent state stays inside "
                        "the proton b-slab range; a source whose reachable states leave it fails "
                        "closed at validation in both modes (observed: oxygen16 at 100 and 150 "
                        "MeV/u in copper and lead; a monoenergetic scan of the oxygen16 domain "
                        "found the failure in copper up to 175 MeV/u (200 MeV/u and above "
                        "validate) and in lead up to 350 MeV/u (405 MeV/u validates); alpha and "
                        "carbon12 validate in every built-in material at both domain ends), so "
                        "every validated run has table coverage 1.0; runs with "
                        "multiple_scattering=False build no mapping table and are unaffected: "
                        "for an ion source no f_dM domain check, no proton path, no packing and "
                        "no root solve happen"
                    ),
                    "table_evaluation": {
                        "contract": TABLE_EVAL_CONTRACT,
                        "root_residual_tol": RESIDUAL_TOL["float64"],
                        "root_step_tol": STEP_TOL["float64"],
                        "bracket_factor": TABLE_BRACKET_FACTOR,
                        "bracket_min": TABLE_BRACKET_MIN,
                        "diagnostic_counter": "mcs_table_bracket_miss (never invalidates)",
                        "recorded": (
                            "summary mcs_mapping.table: interp_estimate (overall and per "
                            "material, a performance diagnostic), bracket half-widths, "
                            "table_coverage (overall minimum and per material: fraction of the "
                            "band cells with four valid nodes; 1.0 for every validated run)"
                        ),
                    },
                    "fdm_domain_status": (
                        "recorded per run (mcs_mapping: fdm_extrapolated, proton-equivalent "
                        "energies, domain edge); fails closed above the proton table edge; "
                        "not evaluated with multiple_scattering=False (mcs_mapping.fdm_domain)"
                    ),
                }
                if ion
                else {
                    "model": "differential_moliere (proton f_dM)",
                    "fdm_domain_status": "not applicable (no mapping; fdm_extrapolated False)",
                }
            ),
            "ls_default": "off" if ion else "not applicable (the proton model never changes)",
            "stopping": (
                "Bethe tables (Lindhard-Sorensen option 'ls' default 'off'); NIST ASTAR for "
                "alpha in water only, none for carbon12 and oxygen16"
                if ion
                else "tabulated (Bethe, NIST PSTAR) or analytic"
            ),
            "tallies": _source_tallies(pairs, ion=ion, nuclear=nuclear),
        }
        out[proj.name] = entry
    return out


def _species_roles(nuclear: bool = False) -> dict[str, Any]:
    """The species by role (derived from ``ION_PROJECTILES``, ``producible`` and the registry):
    ``source`` the primary source species; ``producible_secondary`` the species with a projectile
    that a source of the report's mode can produce as secondaries (generation 'secondary'; with
    ``nuclear=True`` the nuclear secondaries of a proton source and the fragment nuclides of an ion
    source: they are transported in that mode although the static ``Species.transported`` flag is
    False); ``producible_pseudo`` the pseudo-species (no projectile: local deposits) that can be
    produced; ``secondary_by_source`` the per-source secondary list [2026-12-01, V3-009 S6a fix 2].
    """
    sources = [PROTON, *ION_PROJECTILES]
    per = {
        proj.name: {n for n, g in producible(proj, nuclear=nuclear) if g == "secondary"}
        for proj in sources
    }
    secondary = set().union(*per.values())
    return {
        "source": [p.name for p in sources],
        "producible_secondary": [
            sp.name for sp in REGISTRY if sp.name in secondary and sp.projectile is not None
        ],
        "producible_pseudo": [
            sp.name for sp in REGISTRY if sp.name in secondary and sp.projectile is None
        ],
        "secondary_by_source": {
            n: [sp.name for sp in REGISTRY if sp.name in v and sp.projectile is not None]
            for n, v in per.items()
        },
    }


def _unsupported_species(nuclear: bool = False) -> list[dict[str, str]]:
    """Registry species with a projectile that are not supported as a primary source, with their
    status as a producible secondary in the report's mode (``nuclear``), derived from the
    per-source matrix of ``_species_roles`` (deuteron from a proton source, the fragment nuclides
    from the ion sources)."""
    supported = {PROTON.name, *(p.name for p in ION_PROJECTILES)}
    by_source = _species_roles(nuclear)["secondary_by_source"]
    out = []
    for s in REGISTRY:
        if s.projectile is None or s.name in supported:
            continue
        srcs = [n for n, v in by_source.items() if s.name in v]
        out.append(
            {
                "species": s.name,
                "as_source": "not supported (fails closed)",
                "as_secondary": (
                    "producible (nuclear secondary of "
                    + ", ".join(srcs)
                    + " sources, nuclear=True, decisions 0041/0047)"
                    if srcs
                    else "not producible (a request fails closed)"
                ),
            }
        )
    return out


def capabilities(nuclear: bool = False) -> dict[str, Any]:
    """What the engine supports (reported, not negotiated: unsupported requests raise).
    ``nuclear=True`` adds the ``nuclear`` section and the nuclear proton channels."""
    report = _capabilities_base()
    if nuclear:
        report["nuclear"] = _nuclear_capabilities()
        report["physics"]["nuclear"] = True
        report["tallies"] = _tally_capabilities(nuclear=True)
        report["species_details"] = _species_capabilities(nuclear=True)
        report["species_roles"] = _species_roles(nuclear=True)
        report["unsupported_species"] = _unsupported_species(nuclear=True)
    return report


def _stopping_model_capabilities() -> dict[str, Any]:
    """Every registered stopping model with domain, data pins (licence and use role) and the
    evidence records (decision 0044 section 3); selected by ``PhysicsOptions.stopping_model``."""
    from ionmc.physics.stopping_evidence import STOPPING_EVIDENCE
    from ionmc.physics.stopping_models import (
        DEFAULT_STOPPING_MODEL_ID,
        STOPPING_MODELS,
        _canonical,
        spec_sha256,
    )

    models = {}
    for mid, spec in STOPPING_MODELS.items():
        digest = spec_sha256(spec)
        models[mid] = {
            "version": spec.version,
            "kind": spec.kind,
            "spec_sha256": digest,
            "domain": _canonical(spec.domain),
            "data_pins": [
                {"dataset_id": p.dataset_id, "licence": p.licence, "use_role": p.use_role}
                for p in spec.data
            ],
            "evidence": [_canonical(r) for r in STOPPING_EVIDENCE.get(digest, ())],
            "decision": spec.decision,
        }
    return {
        "selected_by": "PhysicsOptions.stopping_model (a registered id) or PhysicsOptions.stopping",
        "default": DEFAULT_STOPPING_MODEL_ID,
        "models": models,
    }


def _trace_precisions() -> list[str]:
    """Precisions that accept ``trace_histories > 0`` (derived from the validate predicate)."""
    return [
        p
        for p in PRECISIONS
        if any(
            contract.run_combination_status(b, p, False, False, True, 1)[0] != contract.UNSUPPORTED
            for b in BACKENDS
        )
    ]


def _capabilities_base() -> dict[str, Any]:
    return {
        "species": [PROTON.name, *(p.name for p in ION_PROJECTILES)],
        "species_details": _species_capabilities(),
        "species_roles": _species_roles(),
        "unsupported_species": _unsupported_species(),
        "backends": {
            "python": "available (float64 reference; cpu_workers > 1 splits over processes)",
            "warp-cpu": "available (float32 production, float64 validation; cpu_workers > 1)",
            "warp-cuda": (
                "available (cuda:0, float32 and float64; chunked launches)"
                if cuda_available()
                else "not available (no usable CUDA device; no fallback)"
            ),
        },
        "trace": (
            f"{' and '.join(_trace_precisions())} only "
            "(other precisions with trace_histories > 0 are rejected)"
        ),
        "chunk_histories": {
            "default": _cfg_module.DEFAULT_CHUNK_HISTORIES,
            "minimum": _cfg_module.MIN_CHUNK_HISTORIES,
        },
        "max_cpu_workers": _cfg_module.MAX_CPU_WORKERS,
        "backend_names": list(BACKENDS),
        "precisions": list(PRECISIONS),
        "physics": {
            "nuclear": False,
            "stopping": "tabulated or analytic electronic stopping (CSDA, inverse range)",
            "stopping_models": _stopping_model_capabilities(),
            "straggling_models": list(STRAGGLING_MODELS),
            "mcs_models": list(MCS_MODELS),
            "mcs_mapping_evals": list(MCS_MAPPING_EVALS),
            "delta_electrons": list(DELTA_ELECTRON_MODELS),
        },
        "geometry": ["VoxelGeometry", "BoxPhantom"],
        "sources": [t.__name__ for t in contract.SOURCE_TYPES],
        "scoring": [
            "ScoringGrid (energy, dose)",
            "TallyRequest (edep, dose, fluence, LET, lookup averages, fluence spectra; "
            "species and generation channels; see 'tallies')",
        ],
        "tallies": _tally_capabilities(),
        "max_scoring_grids": _cfg_module.MAX_SCORING_GRIDS,
        "declared": contract.declared_capabilities(),
        "informative": {
            "free_text_keys": [
                "backends",
                "trace",
                "geometry",
                "sources",
                "scoring",
                "physics.stopping",
                "tallies",
            ],
            "meaning": "entries named here are prose; the derived declaration is 'declared'",
        },
    }


# Fields of the effective configuration that ``Simulation.influence_columns`` honours (plan B.10,
# A-4 item 1). Every other field of ``SimulationConfig``, ``RunOptions`` and ``DiagnosticsOptions``
# is refused when it differs from its default, so a diagnostic or tally field added later cannot
# be silently discarded: the allowlist test fails until the field is honoured or refused here.
COLUMNS_HONOURED_CONFIG = frozenset(  # ``diagnostics``: honoured as a container, fields below
    {"source", "geometry", "scoring", "physics", "run", "influence", "diagnostics"}
)
COLUMNS_HONOURED_RUN = frozenset(
    {
        "backend", "precision", "seed", "n_histories", "n_batches", "cpu_workers", "max_steps",
        "worker_timeout_s", "memory_budget_bytes", "chunk_histories",
    }
)  # fmt: skip
COLUMNS_HONOURED_DIAGNOSTICS: frozenset[str] = frozenset()


def _columns_refusals(cfg: SimulationConfig) -> list[str]:
    """Why ``influence_columns`` refuses ``cfg`` (empty: accepted); enumerated from the dataclass
    fields, not from a list of known diagnostics."""
    out: list[str] = []
    if not isinstance(cfg.source, BeamletSet):
        out.append("the source is not a BeamletSet (a pencil source has no columns)")
    if cfg.influence is None:
        out.append("InfluenceOptions are required")
    for owner, obj, honoured in (
        ("SimulationConfig", cfg, COLUMNS_HONOURED_CONFIG),
        ("RunOptions", cfg.run, COLUMNS_HONOURED_RUN),
        ("DiagnosticsOptions", cfg.diagnostics, COLUMNS_HONOURED_DIAGNOSTICS),
    ):
        for f in dataclasses.fields(obj):
            if f.name in honoured:
                continue
            default = (
                f.default
                if f.default is not dataclasses.MISSING
                else cast(Any, f.default_factory)()
            )
            if getattr(obj, f.name) != default:
                out.append(f"{owner}.{f.name} is set and not honoured by influence_columns")
    return out


@dataclass(frozen=True, eq=False)
class ColumnSet:
    """Diagnostic influence columns of named beamlets (``Simulation.influence_columns``); NOT a
    :class:`Result` (no composite grids, no statistics, no traces; it cannot be saved).

    ``beamlet_ids`` are the original beamlet ids in the requested order and ``offsets`` the
    configured offsets ``s_j`` of those beamlets; ``influence`` holds their columns (column k is
    beamlet ``beamlet_ids[k]``) with batch values, std, nnz and the discarded accounting;
    ``balances`` the per-beamlet energy balances (original ids) and ``counters`` the summed
    transport counters (all invalidating counters are zero in a returned set)."""

    beamlet_ids: tuple[int, ...]
    offsets: NDArray[np.int64]
    influence: InfluenceMatrix
    balances: tuple[BeamletBalance, ...]
    counters: TransportCounters
    species: SpeciesInfluence | None = None  # ion + nuclear: the 16 slice columns (CAP-10b)


class Simulation:
    """A validated simulation. Construction raises before any transport if the request is
    unsupported (``UnsupportedCombinationError`` / ``BackendUnavailableError``)."""

    def __init__(self, config: SimulationConfig) -> None:
        t0 = time.perf_counter()
        self.config = config
        self.effective: EffectiveConfig = validate(config)
        if not self.effective.runnable:  # defensive: validate() is called with purpose="run" here
            raise RuntimeError("an effective configuration with runnable=False cannot be run")
        self._validated_config = config  # the object validate() saw (reassignment guard)
        # requested -> effective reconciliation (decision 0045 section 4): raises before transport;
        # kept here (not a Result field); results.save recomputes it from the persisted blocks
        self.resolutions: tuple[contract.Resolution, ...] = contract.reconcile(
            config, self.effective, contract.evidence_from_effective(self.effective)
        )
        self._device_context: dict[str, Any] = {}  # Warp device context, reused across runs
        self._setup_s = time.perf_counter() - t0

    def run(self) -> Result:
        """Run the transport and return the result (raises on invalid results unless allowed)."""
        t_start = time.perf_counter()
        eff = self.effective
        raw = run_transport(eff, self._device_context)
        t_transport = time.perf_counter()
        result = _assemble(eff, raw)
        t_end = time.perf_counter()
        timings = {
            "setup": self._setup_s,
            "compile": _compile_seconds(raw),
            "transport": t_transport - t_start,
            "reduce": t_end - t_transport,
            "total": self._setup_s + (t_end - t_start),
        }
        result = _with_timings(result, timings)
        if not result.valid and not self.config.run.allow_invalid_result:
            nonzero = {
                k: v
                for k, v in result.counters.as_dict().items()
                if v and k != "mcs_table_bracket_miss"
            }
            if result.channel_raw is not None and result.channel_raw.lookup_out_of_domain:
                nonzero["lookup_out_of_domain"] = result.channel_raw.lookup_out_of_domain
            if result.channel_raw is not None and result.channel_raw.path_bound_exceeded:
                nonzero["path_bound_exceeded"] = result.channel_raw.path_bound_exceeded
            raise TransportLimitError(
                f"transport limits violated {nonzero}; the result is invalid "
                "(set RunOptions.allow_invalid_result to receive it anyway)",
                result,
            )
        return result

    def influence_columns(self, beamlets: Sequence[int]) -> ColumnSet:
        """Re-transport the named beamlets with their ORIGINAL history offsets (bit-identical
        streams and batch assignment) on the cached device context and return their influence
        columns (plan B.10). Refused (``UnsupportedCombinationError``) for a pencil source, without
        ``InfluenceOptions``, for any diagnostic/tally request, ``allow_invalid_result`` and an
        invalid subset; raises ``TransportLimitError`` unconditionally if any invalidating counter
        is nonzero."""
        if self.config is not self._validated_config:
            raise UnsupportedCombinationError(
                "influence_columns refused: Simulation.config was reassigned after validation "
                "(the columns must come from the configuration the run was validated with); "
                "create a new Simulation for another configuration"
            )
        cfg = self.effective.requested  # the validated configuration, not the mutable attribute
        why = _columns_refusals(cfg)
        if why:
            raise UnsupportedCombinationError("influence_columns refused: " + "; ".join(why))
        bs, infl = cfg.source, cfg.influence
        assert isinstance(bs, BeamletSet) and infl is not None
        n_j = bs.n_beamlets
        ids: list[int] = []
        for x in beamlets:
            if isinstance(x, bool) or not isinstance(x, int | np.integer):
                raise UnsupportedCombinationError(f"beamlet id {x!r} is not an integer")
            if not 0 <= int(x) < n_j:
                raise UnsupportedCombinationError(f"beamlet id {int(x)} outside [0, {n_j})")
            ids.append(int(x))
        if not ids or len(set(ids)) != len(ids):
            raise UnsupportedCombinationError("the beamlet subset is empty or has duplicates")
        eff = self.effective
        offs = bs.offsets()
        accs: list[BeamletAccumulation] = []
        bals: list[BeamletBalance] = []
        sp_accs: list[list[BeamletAccumulation]] = []
        for k, j in enumerate(ids):
            part = run_range(eff, int(offs[j]), int(offs[j + 1]), self._device_context)
            raw = part.beamlets
            assert raw is not None and len(raw.accumulations) == 1 and len(raw.balances) == 1
            bals.append(raw.balances[0])
            accs.append(dataclasses.replace(raw.accumulations[0], beamlet_id=k))  # column k
            if isinstance(raw, SpeciesBeamletRaw):  # ion + nuclear: the 16 slice columns as well
                if not sp_accs:
                    sp_accs = [[] for _ in raw.species_accumulations]
                for sl, per in zip(sp_accs, raw.species_accumulations, strict=True):
                    sl.append(dataclasses.replace(per[0], beamlet_id=k))
        total = {k: sum(b.counters[k] for b in bals) for k in bals[0].counters}
        counters: TransportCounters
        if eff.ion_nuclear is not None:
            counters = IonNuclearTransportCounters(**total)
        elif eff.nuclear is not None:
            counters = NuclearTransportCounters(**total)
        elif eff.is_ion:
            counters = IonTransportCounters(**total)
        else:
            counters = TransportCounters(**total)
        if counters.any_nonzero:
            nonzero = {k: v for k, v in counters.as_dict().items() if v}
            raise TransportLimitError(
                f"transport limits violated {nonzero}; no ColumnSet is returned"
            )
        grid = next(g for g in cfg.scoring if g.name == infl.grid)
        kw: dict[str, Any] = {
            "grid_shape": grid.shape, "mass_g": voxel_mass_g(grid, eff.geometry),
            "n_batches": cfg.run.n_batches, "threshold_rel": infl.threshold_rel,
            "persist_batches": infl.persist_batches,
            "weights": [bs.beamlets[j].weight for j in ids],
            "labels": [bs.beamlets[j].label for j in ids],
        }  # fmt: skip
        if sp_accs:
            ssub = SpeciesBeamletRaw(
                offs, eff.influence_group_size, tuple(bals), tuple(accs), infl.grid,
                tuple(tuple(sl) for sl in sp_accs),
            )  # fmt: skip
            species = SpeciesInfluence.from_accumulation(ssub, **kw)
            return ColumnSet(
                tuple(ids), offs[ids].copy(), species.composite, tuple(bals), counters, species
            )
        sub = BeamletRaw(offs, eff.influence_group_size, tuple(bals), tuple(accs), infl.grid)
        matrix = InfluenceMatrix.from_accumulation(sub, **kw)
        return ColumnSet(tuple(ids), offs[ids].copy(), matrix, tuple(bals), counters)


def _compile_seconds(raw: RawTransport) -> float:
    """Kernel compile/load seconds: the slowest worker's load plus, for a pool, the parent's
    compile before the workers were spawned (0 for the Python backend)."""
    parts = raw.meta.get("partials", [])
    worker = max((float(p.get("compile_s", 0.0)) for p in parts), default=0.0)
    parent = max((float(p.get("parent_compile_s", 0.0)) for p in parts), default=0.0)
    return worker + parent


def _device_description(eff: EffectiveConfig, raw: RawTransport) -> str:
    parts = raw.meta.get("partials", [])
    if eff.backend == "python":
        base = "python (float64)"
    else:
        base = str(parts[0].get("device", eff.backend)) if parts else eff.backend
    workers = eff.requested.run.cpu_workers
    return f"{base} x {workers} processes" if workers > 1 else base


def _run_environment(eff: EffectiveConfig, lookups: tuple[Any, ...]) -> dict[str, Any]:
    """``describe_environment()`` plus the run-time provenance snapshot: the effective summary as
    produced now (persisted unchanged by ``results.save``) and the data/models blocks derived
    from it, so that a later change of the registry or the live objects cannot alter them."""
    env = describe_environment()
    summary = copy.deepcopy(eff.summary())
    snap = env["provenance_snapshot"]
    snap["effective_summary"] = summary
    snap["data"] = data_block(summary, lookups)
    snap["models"] = models_block(summary)
    return env


def _with_timings(result: Result, timings: dict[str, float]) -> Result:
    return Result(
        valid=result.valid,
        requested_config=result.requested_config,
        effective_config=result.effective_config,
        backend=result.backend,
        device=result.device,
        precision=result.precision,
        seed=result.seed,
        rng=result.rng,
        n_histories=result.n_histories,
        n_batches=result.n_batches,
        grids=result.grids,
        energy_balance=result.energy_balance,
        counters=result.counters,
        timings=timings,
        environment=result.environment,
        diagnostics=result.diagnostics,
        transport_report=result.transport_report,
        channel_raw=result.channel_raw,
        lookups=result.lookups,
        beamlet_raw=result.beamlet_raw,
        ion_nuclear_tallies=result.ion_nuclear_tallies,
    )


def _channel_sums(eff: EffectiveConfig, ch: ChannelRaw, index: int) -> NDArray[np.float64]:
    """Per-batch sums ``[B, size]`` of channel ``index`` in the channel unit (float64)."""
    assert eff.channels is not None
    c = eff.channels.channels[index]
    if c.recombined_from:  # exact big-integer recombination, converted to float64 once
        return recombined_sums(eff.channels, ch.acc, index)
    block = ch.acc[:, c.offset : c.offset + c.size].astype(np.float64)
    return block * c.quantum


def ratio_rounding_bound(
    xhat: NDArray[np.float64],
    a: NDArray[np.float64],
    yhat: NDArray[np.float64],
    b: NDArray[np.float64],
    rhat: NDArray[np.float64],
) -> NDArray[np.float64]:
    """Deterministic fixed-point bound of a ratio ``R = X / Y`` by interval arithmetic: with the
    quantized sums ``X in [xhat - a, xhat + a]``, ``Y in [yhat - b, yhat + b]``, ``xhat, yhat >= 0``
    the bound is ``max(|(xhat + a)/(yhat - b) - rhat|, |(xhat - a)/(yhat + b) - rhat|)``. If
    ``yhat - b <= 0`` the true denominator may be zero and the bound is ``+inf`` (it never
    silently becomes 0). All arguments are per primary (the level where the counts are defined)."""
    lower = yhat - b
    with np.errstate(divide="ignore", invalid="ignore"):
        hi = np.abs((xhat + a) / lower - rhat)
        lo = np.abs((xhat - a) / (yhat + b) - rhat)
    return np.where(lower > 0.0, np.maximum(hi, lo), np.inf)


def _grid_quantities(gi: int, eff: EffectiveConfig, raw: RawTransport) -> dict[str, QuantityResult]:
    """Quantities of grid ``gi`` from the channels (decision 0040): linear ones through
    ``reduce_batches``, ratios through ``reduce_ratio``, plus the automatic channels."""
    plan, ch = eff.channels, raw.channels
    assert plan is not None and ch is not None
    cfg = eff.requested
    grid = cfg.scoring[gi]
    run = eff.run
    hpb = eff.n_histories // run.n_batches
    mass = voxel_mass_g(grid, eff.geometry).reshape(-1)
    vol = float(np.prod(grid.spacing_mm))
    nvox = grid.n_voxels
    n_step_ci = plan.count_channel(gi, CLASS_STEP)
    n_local_ci = plan.count_channel(gi, CLASS_LOCAL)
    # pieces per primary and voxel, step and local class (exact integer channels)
    n_step_pp = _channel_sums(eff, ch, n_step_ci).mean(axis=0) / hpb
    n_local_pp = _channel_sums(eff, ch, n_local_ci).mean(axis=0) / hpb

    def n_pp(ci: int) -> NDArray[np.float64]:
        """Pieces per primary and voxel that channel ``ci`` can receive (by its class mask)."""
        total = np.zeros(nvox)
        for ni in plan.piece_count_indices(ci):
            total = total + (n_step_pp if ni == n_step_ci else n_local_pp)
        return total

    out: dict[str, QuantityResult] = {}

    def shape_of(a: NDArray[Any], extra: int) -> NDArray[Any]:
        return a.reshape((*grid.shape, extra)) if extra else a.reshape(grid.shape)

    def linear(
        name: str, quantity: str, ci: int, units: str, definition: str, scale: NDArray[Any],
        lookup: dict[str, Any] | None = None, positive_scale_only: bool = False,
    ) -> QuantityResult:  # fmt: skip
        c = plan.channels[ci]
        sums = _channel_sums(eff, ch, ci)
        stats = reduce_batches(sums, hpb)
        bins = c.size // nvox
        sc = np.repeat(scale, bins) if bins > 1 else scale
        mean = stats.mean * sc
        std = np.sqrt(stats.variance_of_mean) * sc
        bound = np.repeat(n_pp(ci), bins) * (plan.rounding_quantum(ci) / 2.0) * sc
        defined = mean > 0.0
        if positive_scale_only:
            defined = defined & np.repeat(mass > 0.0, bins)
        extra = bins if bins > 1 else 0
        return QuantityResult(
            name, quantity, "linear", units, definition,
            shape_of(mean, extra), shape_of(std, extra), shape_of(defined, extra),
            shape_of(stats.n_nonzero, extra),
            shape_of(bound, extra), (c.k,), lookup,
        )  # fmt: skip

    ones = np.ones(nvox)
    for qd in plan.quantities:
        req = qd.request
        if req.grid != grid.name:
            continue
        lk = None if req.lookup is None else plan.lookups[
            [t.name for t in plan.lookups].index(req.lookup)
        ].provenance()  # fmt: skip
        if qd.kind == "linear":
            if req.quantity == "dose":
                with np.errstate(divide="ignore"):
                    sc = np.where(
                        mass > 0.0, MEV_PER_G_TO_GY / np.where(mass > 0, mass, 1.0), np.nan
                    )
                out[req.name] = linear(
                    req.name, "dose", qd.numerator, "Gy", qd.definition, sc, lk, True
                )
            elif req.quantity in ("fluence", "fluence_spectrum"):
                out[req.name] = linear(
                    req.name, req.quantity, qd.numerator, "mm^-2", qd.definition + " per volume",
                    ones / vol, lk,
                )  # fmt: skip
            else:
                out[req.name] = linear(
                    req.name, req.quantity, qd.numerator, qd.units, qd.definition, ones, lk
                )  # fmt: skip
        else:
            assert qd.denominator is not None
            xs = _channel_sums(eff, ch, qd.numerator)
            ys = _channel_sums(eff, ch, qd.denominator)
            st = reduce_ratio(xs, ys)
            cn, cd = plan.channels[qd.numerator], plan.channels[qd.denominator]
            xbar = xs.mean(axis=0) / hpb
            ybar = ys.mean(axis=0) / hpb
            bound = ratio_rounding_bound(
                xbar, n_pp(qd.numerator) * (plan.rounding_quantum(qd.numerator) / 2.0),
                ybar, n_pp(qd.denominator) * (plan.rounding_quantum(qd.denominator) / 2.0), st.mean,
            )  # fmt: skip
            bound = np.where(st.defined_mask, bound, np.nan)  # inf stays inf where defined
            out[req.name] = QuantityResult(
                req.name, req.quantity, "ratio", qd.units, qd.definition,
                st.mean.reshape(grid.shape), np.sqrt(st.variance_of_mean).reshape(grid.shape),
                st.defined_mask.reshape(grid.shape), st.n_nonzero.reshape(grid.shape),
                bound.reshape(grid.shape), (cn.k, cd.k), lk,
            )  # fmt: skip
    for ci in plan.channel_index("E", gi):
        if plan.channels[ci].class_mask == CLASS_LOCAL:
            out[EXCLUDED_CHANNEL_NAME] = linear(
                EXCLUDED_CHANNEL_NAME, "edep", ci, "MeV",
                "energy of cutoff and zero-length deposits, excluded from LET and lookups", ones,
            )  # fmt: skip
    out[PIECE_COUNT_NAME] = linear(
        PIECE_COUNT_NAME, "count", n_step_ci, "1", "scoring pieces of class step per primary", ones
    )
    out[LOCAL_PIECE_COUNT_NAME] = linear(
        LOCAL_PIECE_COUNT_NAME, "count", n_local_ci, "1",
        "scoring pieces of class local (point deposits) per primary", ones,
    )  # fmt: skip
    return out


def _grid_result(
    grid: ScoringGrid,
    batch_sums: NDArray[np.float64],
    eff: EffectiveConfig,
    valid: bool,
    quantities: Mapping[str, QuantityResult] | None = None,
    species_quanta: NDArray[np.int64] | None = None,
) -> GridResult:
    run = eff.run
    stats = reduce_batches(batch_sums, eff.n_histories // run.n_batches)
    shape = grid.shape
    mass = voxel_mass_g(grid, eff.geometry)
    flat_mass = mass.reshape(-1)
    mean = stats.mean
    std = np.sqrt(stats.variance_of_mean)
    defined = (mean > 0.0) & (flat_mass > 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = np.where(mean > 0.0, std / mean, np.nan)
        scale = np.where(flat_mass > 0.0, MEV_PER_G_TO_GY / flat_mass, np.nan)
    dose = np.where(flat_mass > 0.0, mean * scale, np.nan)
    dose_std = np.where(flat_mass > 0.0, std * scale, np.nan)
    sparse = defined & (stats.n_nonzero < 0.5 * run.n_batches)
    per_batch = (batch_sums / float(eff.n_histories // run.n_batches)).reshape(
        (run.n_batches, *shape)
    )
    sp_en: NDArray[np.float64] | None = None
    sp_dose: NDArray[np.float64] | None = None
    if species_quanta is not None:  # (B, 16, V) integer quanta: the same reduction per slice
        hpb = eff.n_histories // run.n_batches
        sp_en = np.stack(
            [
                reduce_batches(species_quanta[:, k, :].astype(np.float64) * QUANTUM_MEV, hpb).mean
                for k in range(species_quanta.shape[1])
            ],
            axis=-1,
        ).reshape((*shape, species_quanta.shape[1]))
        with np.errstate(divide="ignore", invalid="ignore"):
            sp_dose = np.where(
                (flat_mass > 0.0).reshape((*shape, 1)),
                sp_en * scale.reshape((*shape, 1)),
                np.nan,
            )
    return GridResult(
        species_energy_mev=sp_en,
        species_dose_gy=sp_dose,
        name=grid.name,
        energy_mev=mean.reshape(shape),
        energy_std_mev=std.reshape(shape),
        dose_gy=dose.reshape(shape),
        dose_std_gy=dose_std.reshape(shape),
        relative_uncertainty=rel.reshape(shape),
        defined_mask=defined.reshape(shape),
        mass_g=mass,
        n_nonzero_batches=stats.n_nonzero.reshape(shape),
        sparse_mask=sparse.reshape(shape),
        low_batch_count=run.n_batches < 10,
        batch_energy_mev=per_batch,
        valid=valid,
        quantities=MappingProxyType(dict(quantities or {})),
    )


def _assemble(eff: EffectiveConfig, raw: RawTransport) -> Result:
    cfg = eff.requested
    counters: TransportCounters
    if eff.ion_nuclear is not None:
        counters = IonNuclearTransportCounters(**raw.counters)
    elif eff.nuclear is not None:
        counters = NuclearTransportCounters(**raw.counters)
    elif eff.is_ion:
        counters = IonTransportCounters(**raw.counters)
    else:
        counters = TransportCounters(**raw.counters)
    ood = 0 if raw.channels is None else raw.channels.lookup_out_of_domain
    pbe = 0 if raw.channels is None else raw.channels.path_bound_exceeded
    valid = not counters.any_nonzero and ood == 0 and pbe == 0
    species_edep = raw.meta.get("species_edep")  # ion + nuclear integer quanta per slice
    used = set() if eff.channels is None else {c.grid for c in eff.channels.channels}
    grids = tuple(
        _grid_result(
            g,
            raw.edep_mev[i],
            eff,
            valid,
            _grid_quantities(i, eff, raw) if i in used else None,
            None if species_edep is None else species_edep[i],
        )  # fmt: skip
        for i, g in enumerate(cfg.scoring)
    )
    t = raw.tallies
    lookups = () if eff.channels is None else tuple(lk.provenance() for lk in eff.channels.lookups)
    has_nuc = eff.nuclear is not None or eff.ion_nuclear is not None
    balance_cls = NuclearEnergyBalance if has_nuc else EnergyBalance
    names = (
        *NUCLEAR_TALLY_NAMES,
        *((ION_FRAGMENT_ABOVE_DOMAIN,) if ION_FRAGMENT_ABOVE_DOMAIN in t else ()),
    )
    extra: dict[str, Any] = {"nuclear_mev": {k: float(t[k]) for k in names}} if has_nuc else {}
    balance = balance_cls(
        initial_mev=t["initial"],
        step_deposit_mev=t["step_deposit"],
        cutoff_mev=t["cutoff"],
        escaped_mev=t["escaped"],
        truncated_mev=t["truncated"],
        unaccounted_mev=t["unaccounted"],
        in_grid_mev=tuple(float(a.sum()) for a in raw.edep_mev),
        outside_mev=tuple(float(x) for x in raw.outside_mev),
        quantization_mev=tuple(float(x) for x in raw.quantization_mev),
        **extra,
    )
    return Result(
        valid=valid,
        requested_config=cfg,
        effective_config=eff,
        backend=eff.backend,
        device=_device_description(eff, raw),
        precision=eff.precision,
        seed=cfg.run.seed,
        rng=dict(eff.rng),
        n_histories=eff.n_histories,
        n_batches=cfg.run.n_batches,
        grids=grids,
        energy_balance=balance,
        counters=counters,
        timings={},
        environment=_run_environment(eff, lookups),
        diagnostics=raw.diagnostics,
        transport_report={k: v for k, v in raw.meta.items() if k != "species_edep"},
        channel_raw=raw.channels,
        lookups=lookups,
        beamlet_raw=raw.beamlets,
        ion_nuclear_tallies=(
            {k: float(t[k]) for k in ION_NUCLEAR_TALLY_NAMES} if eff.ion_nuclear is not None else {}
        ),
    )
