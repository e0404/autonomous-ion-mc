"""Frozen rules of result schema ``ionmc.result/1.1`` (decision 0046 section 6, plan V3-007 S5).

Schema 1.1 is a MINOR bump of 1.0 (decision 0045: MINOR = optional blocks). It adds, for a run of
a ``BeamletSet`` source only, the optional document blocks ``beamlets`` and (``kind = "influence"``)
``influence`` and the arrays under the safe-name prefixes ``beamlet__*`` and ``influence__*``. The
writer emits 1.1 for every run since the amendment below (2026-11-28); the reader accepts both
versions.

Amended 2026-11-28 (V3-007 S6a fix 2, Codex REVIEW-ae1b5d8f): the writer emits 1.1 for every run; a
1.1 pencil document (kind transport, no optional block, no beamlet/influence array) is admitted; 1.0
stays readable and strict (the original text, kept as history: "A pencil run keeps writing
byte-identical schema-1.0 bundles"). Not a clinical claim.

Kinds. ``kind = "influence"`` is a beamlet run with ``InfluenceOptions`` (the ``influence`` block
and the ``influence__*`` arrays are then required); a beamlet run WITHOUT influence (a composite
run, plan B.7) keeps the 1.0 kind ``"transport"`` with the ``beamlets`` block and the
``beamlet__*`` balance arrays but no ``influence`` block and no ``influence__*`` array. The kind
``"influence"`` is refused in a 1.0 document, a 1.1 document of a pencil source
is refused (history; see the amendment above).

Like ``_result_schema_1_0`` this module is data only (numpy-free): the reader takes its names,
units, definitions, text constants and the label grammar from here, never from the live engine.
"""

from __future__ import annotations

SCHEMA_VERSION = "1.1"
KIND_INFLUENCE = "influence"

LABEL_PATTERN = r"^[A-Za-z0-9_.-]{1,64}$"
MAX_BEAMLETS = 4096
MAX_HISTORIES_TOTAL = 2**32
UNIT_DIRECTION_STATUS = "not-applicable: beamlets"

REPRESENTATION = "csc-by-beamlet"
INFLUENCE_UNITS = "MeV and Gy per primary of beamlet j"
INFLUENCE_NORMALISATION = "per primary of beamlet j"
INFLUENCE_MASS_SOURCE = (
    "ionmc.scoring.voxel_mass_g (exact overlap integral of the geometry density)"
)
BEAMLET_BALANCE_TEXT = (
    "totals over the n_j histories of the beamlet [MeV]; outside and quantization per scoring grid"
)
BEAMLET_PROFILE_AXIS_TEXT = "profile axis taken from beamlet 0"

#: units accepted in addition to the 1.0 vocabulary, for the origin kinds below only
EXTRA_UNITS = frozenset({"Gy^2"})
ORIGIN_KINDS = ("influence", "beamlet")

# name -> (dtype, units, axes, definition); per-entry arrays have the length nnz
INFLUENCE_ARRAYS: dict[str, tuple[str, str, tuple[str, ...], str]] = {
    "indptr": ("<i8", "count", ("beamlet_ptr",), "CSC column pointer, length J + 1, last = nnz"),
    "voxel": ("<i8", "1", ("entry",), "flat C-order voxel index of the influence grid, sorted"),
    "energy_mev": ("<f8", "MeV", ("entry",), "mean deposited energy per primary of beamlet j"),
    "energy_std_mev": ("<f8", "MeV", ("entry",), "standard error of the mean of energy_mev"),
    "dose_gy": ("<f8", "Gy", ("entry",), "dose per primary of beamlet j (NaN where mass is 0)"),
    "dose_std_gy": ("<f8", "Gy", ("entry",), "standard error of the mean of dose_gy"),
    "n_nonzero_batches": ("<i4", "count", ("entry",), "batches with a nonzero sum"),
    "defined": ("|b1", "bool", ("entry",), "positive mean energy and positive voxel mass"),
    "sparse": ("|b1", "bool", ("entry",), "defined entries with fewer than B/2 nonzero batches"),
    "batch_energy_mev": (
        "<f8", "MeV", ("batch", "entry"), "per-batch energy estimates per primary of beamlet j"
    ),
    "discarded_energy_mev": (
        "<f8", "MeV", ("beamlet",), "in-grid energy dropped by the threshold, per primary"
    ),
    "discarded_fraction": (
        "<f8", "1", ("beamlet",), "discarded energy / in-grid energy (NaN where undefined)"
    ),
    "discarded_fraction_defined": (
        "|b1", "bool", ("beamlet",), "in-grid energy of the beamlet is positive"
    ),
    "discarded_count": ("<i8", "count", ("beamlet",), "entries dropped by the threshold"),
    "discarded_max_dose_gy": ("<f8", "Gy", ("beamlet",), "largest dropped dose per primary"),
    "discarded_var_gy2": (
        "<f8", "Gy^2", ("beamlet",), "sum of the variances of the means of the dropped entries"
    ),
    "in_grid_energy_mev": (
        "<f8", "MeV", ("beamlet",), "kept plus discarded in-grid energy, per primary"
    ),
}  # fmt: skip
INFLUENCE_PER_ENTRY = (
    "voxel", "energy_mev", "energy_std_mev", "dose_gy", "dose_std_gy", "n_nonzero_batches",
    "defined", "sparse",
)  # fmt: skip
INFLUENCE_PER_BEAMLET = (
    "discarded_energy_mev", "discarded_fraction", "discarded_fraction_defined", "discarded_count",
    "discarded_max_dose_gy", "discarded_var_gy2", "in_grid_energy_mev",
)  # fmt: skip

# per beamlet (length J unless stated); balances are totals over the n_j histories of the beamlet
BEAMLET_ARRAYS: dict[str, tuple[str, str, tuple[str, ...], str]] = {
    "direction": ("<f8", "1", ("beamlet", "component"), "unit direction of the beamlet"),
    "offsets": ("<i8", "count", ("beamlet_ptr",), "history offsets s_j, length J + 1"),
    "histories": ("<i8", "count", ("beamlet",), "histories n_j of the beamlet"),
    "weights": ("<f8", "count", ("beamlet",), "stored planning weight (0.0 where undefined)"),
    "weights_defined": ("|b1", "bool", ("beamlet",), "the beamlet has a stored weight"),
    "initial_mev": ("<f8", "MeV", ("beamlet",), "initial kinetic energy of the primaries"),
    "deposited_mev": ("<f8", "MeV", ("beamlet",), "step deposit + cutoff (+ nuclear local)"),
    "cutoff_mev": ("<f8", "MeV", ("beamlet",), "energy below the cutoff deposited at the end"),
    "escaped_mev": ("<f8", "MeV", ("beamlet",), "energy escaping the world"),
    "truncated_mev": ("<f8", "MeV", ("beamlet",), "energy of truncated tracks"),
    "unaccounted_mev": ("<f8", "MeV", ("beamlet",), "energy unaccounted"),
    "closure_residual_mev": ("<f8", "MeV", ("beamlet",), "initial minus every destination"),
    "in_grid_mev": ("<f8", "MeV", ("beamlet",), "energy in the influence grid (quanta)"),
    "outside_mev": ("<f8", "MeV", ("beamlet", "grid"), "energy deposited outside, per grid"),
    "quantization_mev": ("<f8", "MeV", ("beamlet", "grid"), "quantization residual, per grid"),
}  # fmt: skip


def nuclear_entry(name: str) -> tuple[str, str, tuple[str, ...], str]:
    """Catalogue row of ``beamlet__<name>`` (a nuclear tally of a nuclear python run, MeV)."""
    return ("<f8", "MeV", ("beamlet",), f"{name} summed over the histories of the beamlet")


BEAMLET_INFLUENCE_ONLY = ("in_grid_mev",)
BEAMLET_PER_GRID = ("outside_mev", "quantization_mev")
BEAMLET_SCALARS = (
    "initial_mev", "deposited_mev", "cutoff_mev", "escaped_mev", "truncated_mev",
    "unaccounted_mev", "closure_residual_mev",
)  # fmt: skip

DOC_BEAMLETS_KEYS = (
    "n_beamlets", "n_histories_total", "offsets", "table_sha256", "table_columns",
    "unit_direction_status", "profile_axis_source", "balances", "rows",
)  # fmt: skip
DOC_INFLUENCE_KEYS = (
    "grid", "shape", "n_voxels", "representation", "units", "normalisation", "threshold_rel",
    "group_size", "group_size_origin", "persist_batches", "batches", "n_batches", "nnz",
    "discarded", "mass_source",
)  # fmt: skip

# tolerances of the tier-1 bindings (relative, to the larger of 1 and the reference value)
RTOL_DERIVED = 1e-12
RTOL_BATCH = 1e-9
# per-beamlet closure INF-7 (plan Amendment A-9): by run.precision
RTOL_INF7 = 1e-12  # float64
# float32 (plan Amendment A-9, current rule of S5 fix 4). Per step, the in-grid apportioning
# weights telescope in float64 over the path coordinates of the pieces, ``sum_i w_i = W(t_end,1) -
# W(leg1) + W(leg1 + t_end,2) - W(s_act)`` with the ramp integral W (W(0) = 0, W(s_act) = 1) and
# |dW/dt| <= rho / s_act, rho = 2 max(s_start, s_end) / (s_start + s_end) <= 2 (INF7_RAMP_FACTOR c).
# The only float32 roundings are (a) s_act = fl(leg1 + leg2) (kernels.py ``s_act = leg1 + leg2``:
# 1 rounding, <= 2^-24 s_act) and (b) ``remaining = remaining - piece`` of each piece of each leg
# (kernels.py ``deposit_leg``; the last piece takes ``remaining`` itself, so the float32 errors of
# the DDA distances move energy between voxels but never leave the telescoping sum): <= 2^-24 of
# the leg length per subtraction, <= n_p pieces per leg, the two legs together <= 2 n_p
# subtractions of size <= 2^-24 s_act (1 + 2^-24). Hence
#   |1 - sum_i w_i| <= c (2 n_p + m) 2^-24 per step   (m = 2: the s_act rounding and the float64
# path sums and weights, which are below 1e-15). The per-beamlet relative residual is
# sum_s E_s eps_s / sum_s E_s <= max_s eps_s (a weighted mean never exceeds the largest term), so
# the same bound holds for the beamlet. The tolerance carries the safety factor S = 2.
# n_p is the bundle's own persisted ``effective.scoring_pieces``, at most MAX_SCORING_PIECES.
# Frozen supported maximum of the scoring pieces per step (a data constant of schema 1.1, never read
# from the live engine: the tier-1 reader must not depend on the engine's current limit; a writer
# change of ``ionmc.config.MAX_SCORING_PIECES`` needs a schema version bump, checked by a test).
MAX_SCORING_PIECES = 4096
INF7_RAMP_FACTOR = 2.0  # c
INF7_ROUNDINGS = 2  # m
INF7_SAFETY = 2.0  # S
_EPS_F32 = 2.0**-24


def rtol_inf7(precision: object, scoring_pieces: object) -> float:
    """INF-7 closure tolerance: 1e-12 for float64, ``S c (2 n_p + m) 2^-24`` for float32.

    Refuses an unknown precision and a missing, non-positive or above-maximum
    (``MAX_SCORING_PIECES``, frozen above) integer ``scoring_pieces``."""
    if precision not in ("float64", "float32"):
        raise ValueError(f"run.precision {precision!r}: expected float64 or float32")
    if (
        isinstance(scoring_pieces, bool)
        or not isinstance(scoring_pieces, int)
        or not 1 <= scoring_pieces <= MAX_SCORING_PIECES
    ):
        raise ValueError(
            f"effective.scoring_pieces {scoring_pieces!r}: expected an integer in "
            f"[1, {MAX_SCORING_PIECES}]"
        )
    if precision == "float64":
        return RTOL_INF7
    return INF7_SAFETY * INF7_RAMP_FACTOR * (2 * scoring_pieces + INF7_ROUNDINGS) * _EPS_F32


RTOL_COMPOSITE = 1e-9
