"""Frozen rules of result schema ``ionmc.result/1.2`` (decision 0047 section 13, plan V3-009 S5a).

Schema 1.2 is a MINOR bump of 1.1 (decision 0045: MINOR = optional blocks). It adds, for an ion +
nuclear run (a nuclear run of a Z >= 2 projectile, run type ``ion_nuclear``) only, the blocks
``accounting.energy_balance.ion_nuclear_mev``, ``accounting.ion_nuclear`` and the top-level
``species_axis`` table, and the ion + nuclear counter keys. The writer emits 1.2 for every run
(decision 0047 section 13); the reader accepts 1.0, 1.1 and 1.2. Every 1.0/1.1 rule, including the
exactly-six-key ``energy_balance.nuclear_mev`` block, is unchanged (this module imports from 1.1
and never edits it).

Energy-balance closure of an ion + nuclear run (1.2): ``initial = step_deposit + cutoff + escaped +
truncated + unaccounted + (signed nuclear destinations, alpha excluded) +
fragment_above_domain_energy``. ``fragment_above_domain_energy`` is the only additive term of the
block ``ion_nuclear_mev``; ``fragment_escaped_z1..z8`` are sub-terms of ``escaped``;
``secondary_energy_p/d/t`` are report-only. Not a clinical claim.

Like ``_result_schema_1_1`` this module is data only (numpy-free); the 1.1 rules stay in it.
"""

from __future__ import annotations

SCHEMA_VERSION = "1.2"

#: keys of ``accounting.energy_balance.ion_nuclear_mev`` (only the first is additive)
ION_NUCLEAR_BALANCE_KEYS = (
    "fragment_above_domain_energy",
    *(f"fragment_escaped_z{z}" for z in range(1, 9)),
    "secondary_energy_p",
    "secondary_energy_d",
    "secondary_energy_t",
)


def beamlet_entry(name: str) -> tuple[str, str, tuple[str, ...], str]:
    """Catalogue row of ``beamlet__<name>`` for a key of ``ION_NUCLEAR_BALANCE_KEYS`` (an ion +
    nuclear beamlet run, schema 1.2 only, MeV)."""
    return ("<f8", "MeV", ("beamlet",), f"{name} summed over the histories of the beamlet")


#: the additive destination of the closure (the other keys are sub-terms or report-only)
ION_NUCLEAR_ADDITIVE = "fragment_above_domain_energy"

#: keys of ``accounting.ion_nuclear``: ``m_num_s`` numerators of the omitted-interaction estimate
#: M (kappa inside the exponent, decision 0047 section 6), the derived ``M_s_estimate =
#: m_num_s / initial_mev``, ``M_estimate`` their sum, ``kappa_z1`` (bound to the sidecar-derived
#: ``effective.nuclear.kappa_z1``) and ``cons5`` (``counters_summary`` of the counters and N)
ION_NUCLEAR_ACCOUNTING_KEYS = (
    "m_num_p", "m_num_d", "m_num_t",
    "M_p_estimate", "M_d_estimate", "M_t_estimate", "M_estimate",
    "kappa_z1", "cons5", "path_terms_rule", "path_terms", "lookup_z_keys",
)  # fmt: skip
# [2026-12-02, V3-009 S6b: lookup Z-key provenance] ``lookup_z_keys`` (mapping lookup name ->
# {"Z=<z>": [expanded species names]}; empty without a Z-keyed lookup) records the original Z-key
# form of a lookup table; the persisted requested/effective lookups hold the EXPANDED species only.
# No evidence bundle exists yet, so no frozen record is invalidated.
# [2026-12-01, V3-009 S6a: path-term provenance] ``path_terms_rule`` (string, the derivation rule
# of the per-species fragment path-bound terms, "ion-nuclear-path-terms-v1") and ``path_terms``
# (mapping species -> {n_max, t_lab_max_mev, mpb_mm}; empty without scoring tallies) extend the
# 1.2 block; no evidence bundle exists yet, so no frozen record is invalidated.
# [2026-12-05, V3-009 S7a: diagnostic control provenance]
# ``effective.nuclear.nuclear_control`` (string,
# one of ``NUCLEAR_CONTROLS``; "none" for every evidence run) records the diagnostic-only control of
# the run; bound to ``requested.physics.nuclear_control`` (absent = "none").  No evidence bundle
# exists yet, so no frozen record is invalidated.
# [2026-12-20, V3-009 A-13: candidate selector] ``effective.nuclear.ion_candidate`` (record
# {name, table_id, labels, k1_status, evidence_class}) is present ONLY when the explicit candidate
# arm ``requested.physics.nuclear_ion_candidate == "a12-k"`` is selected (absent = "none"; every
# default record is unchanged); the record equals ``config.a13_candidate_record()`` and its
# ``table_id`` equals ``effective.nuclear.table_id``.  No evidence bundle is invalidated.
NUCLEAR_CONTROLS = (
    "none", "sigma_r_x1p10", "fragments_local", "zero_widths", "partial_zpm1_x1p5",
)  # fmt: skip
# [2026-12-xx, V3-009 A-7: partition_lambda_fallback] ``counters.partition_lambda_fallback`` (a
# non-negative integer, last key of ``ION_NUCLEAR_COUNTER_KEYS``) counts the ion nuclear events that
# used the momentum scale lambda < 1 of amendment A-7(ii); report-only, no bound, never a violation;
# ``accounting.ion_nuclear.cons5.report_only`` repeats it (count, fraction).  No evidence bundle of
# the earlier counter set was ever accepted as evidence: the reader requires the key.
ION_NUCLEAR_SPECIES = ("p", "d", "t")

#: counters of an ion + nuclear run beyond the nuclear block (same names as the engine)
ION_NUCLEAR_COUNTER_KEYS = (
    "generation_cap_overflow",
    "fragment_above_domain",
    "secondary_proton_above_250",
    "partition_failure",
    "fragment_untabulated",
    "partition_lambda_fallback",
)

#: species axis of the per-species tallies: index = 2 (Z - 1) + c, Z = 1..8, class c in
#: {primary = 0, secondary = 1}
SPECIES_CLASSES = ("primary", "secondary")
SPECIES_AXIS: tuple[dict[str, object], ...] = tuple(
    {"index": 2 * (z - 1) + c, "z": z, "class": SPECIES_CLASSES[c]}
    for z in range(1, 9)
    for c in range(2)
)
N_SPECIES = len(SPECIES_AXIS)  # 16

#: keys that exist in schema 1.2 only (a 1.0/1.1 document carrying one is refused)
TOP_KEYS_1_2 = ("species_axis", "validation_status")
#: [V3-009 A-17 (8)(c)] the only value of the optional top-level key ``validation_status``: the
#: writer adds it to every ion + nuclear run, the reader refuses any other value and refuses the
#: key in any other run; a bundle without it stays readable
VALIDATION_STATUS_ION_NUCLEAR: dict[str, str] = {
    "scope": "ion-nuclear",
    "status": "unvalidated",
    "amendment": "V3-009 A-17",
}
RTOL_DERIVED = 1e-12  # tier-1 relative tolerance of the derived ion + nuclear fields

# registered model ``bethe-ionmc-v2`` (decision 0047 section 8; a data copy of the registry entry,
# never read from the live engine): class, resolved window [MeV per nucleon] and material rule,
# in the shape of the 1.0 tables ``REGISTERED_*``
V2_MODEL_ID = "bethe-ionmc-v2"
V2_SPECIES = (
    "proton",
    "deuteron",
    "alpha",
    "carbon12",
    "oxygen16",
    "triton",
    "helium3",
    "lithium6",
    "lithium7",
    "lithium8",
    "lithium9",
    "beryllium7",
    "beryllium9",
    "beryllium10",
    "beryllium11",
    "beryllium12",
    "boron10",
    "boron11",
    "boron12",
    "boron13",
    "carbon10",
    "carbon11",
    "carbon13",
    "carbon14",
    "nitrogen12",
    "nitrogen13",
    "nitrogen14",
    "nitrogen15",
    "oxygen13",
    "oxygen14",
    "oxygen15",
)
# [2026-12-xx, V3-009 A-7: bethe-ionmc-v3] the registered model ``bethe-ionmc-v3`` (decision 0047
# amendment A-7): the v2 numerics and species set on the v3 grid, window 1-1000 MeV per nucleon for
# every species; a data copy of the registry entry, like V2.  A persisted campaign-1 result (v2,
# window 500) stays readable.
V3_MODEL_ID = "bethe-ionmc-v3"
V3_E_MAX_PER_U = 1000.0
REGISTERED_SOURCE_CLASS = {V2_MODEL_ID: "BetheStoppingSource", V3_MODEL_ID: "BetheStoppingSource"}
REGISTERED_E_MAX_PER_U = {
    V2_MODEL_ID: dict.fromkeys(V2_SPECIES, 500.0),
    V3_MODEL_ID: dict.fromkeys(V2_SPECIES, V3_E_MAX_PER_U),
}
REGISTERED_MATERIAL_RULE = {V2_MODEL_ID: "any", V3_MODEL_ID: "any"}


# [2026-12-01, V3-009 S6a fix 2 (REVIEW-98b086d2)] Engine definitions frozen for the 1.2 reader, so
# that the tier-1 derivations never depend on the mutable live registry or rule constants. A change
# of the live values (tests/ionmc/test_v3_009_schema12.py drift test) needs a schema 1.3 decision.
#: rule ids of the per-species path terms of the ion + nuclear block that the reader accepts
#: ([2026-12-05, V3-009 S6b-2: path-term rule v2]: v1 is the S6a rule; the writer emits v2 only)
PATH_TERMS_RULES = frozenset({"ion-nuclear-path-terms-v1", "ion-nuclear-path-terms-v2"})
#: [2026-12-05, V3-009 S6b-2 fix 1] the rule ids the 1.2 reader can READ: v1 bundles (single LS2
#: channel, no ``recombined_from`` or ``batch_sub_*``) were never persisted as evidence and are
#: refused
READABLE_PATH_TERMS_RULES = frozenset({"ion-nuclear-path-terms-v2"})
#: straggling margin of the per-history path bound B_L
STRAGGLING_MARGIN = 1.25


# [2026-12-05, V3-009 S6b-2: per-species LS2 sub-accumulators] In an ion + nuclear run every LS2
# channel is the exact recombination of single-species sub-accumulators (ordinary int64 channels
# with their own ``k`` and ``bound_per_history``), appended in this order after all requested
# channels and shared by key (kind, grid, class, species, generation); the recombined channel
# carries ``recombined_from`` (the channel indices, in this order), no residual column, ``k`` =
# the largest ``k`` of its sub-accumulators, and its value is the exact big-integer sum
# ``A 2^-K`` converted once to float64.
def ls2_sub_parts(
    row_ids: tuple[int, ...] | list[int],
    gen: tuple[int, int],
    proj_id: int,
    secondary_ids: tuple[int, ...] | list[int],
) -> list[tuple[int, tuple[int, int]]]:
    """``(species id, generation range)`` of the sub-accumulators of an LS2 channel: the primary
    ``(projectile, (0, 0))`` if generation 0 and the projectile are selected, then every selected
    path-term species as secondary ``(id, (max(lo, 1), hi))`` in id order."""
    lo, hi = gen
    out: list[tuple[int, tuple[int, int]]] = []
    if lo <= 0 and proj_id in row_ids:
        out.append((proj_id, (0, 0)))
    if hi >= 1:
        out.extend((i, (max(lo, 1), hi)) for i in sorted(row_ids) if i in secondary_ids)
    return out


#: species name -> id of the 1.2 registry (ids 0..30 ions, 64 the pseudo-species nuclear_local)
SPECIES_IDS: dict[str, int] = {
    "proton": 0,
    "deuteron": 1,
    "triton": 2,
    "helium3": 3,
    "alpha": 4,
    "carbon12": 5,
    "oxygen16": 6,
    "lithium6": 7,
    "lithium7": 8,
    "lithium8": 9,
    "lithium9": 10,
    "beryllium7": 11,
    "beryllium9": 12,
    "beryllium10": 13,
    "beryllium11": 14,
    "beryllium12": 15,
    "boron10": 16,
    "boron11": 17,
    "boron12": 18,
    "boron13": 19,
    "carbon10": 20,
    "carbon11": 21,
    "carbon13": 22,
    "carbon14": 23,
    "nitrogen12": 24,
    "nitrogen13": 25,
    "nitrogen14": 26,
    "nitrogen15": 27,
    "oxygen13": 28,
    "oxygen14": 29,
    "oxygen15": 30,
    "nuclear_local": 64,
}
N_SPECIES_SLOTS = 65  # channel species-row width
TRANSPORTED_IDS = (0, 1, 2, 3, 4, 5, 6)  # the transported species of a run without fragments
NUCLEAR_LOCAL_ID = 64
#: ion + nuclear projectile -> the transported species ids (Z <= Z_P, A <= A_P, id order)
ION_NUCLEAR_SPECIES_IDS: dict[str, tuple[int, ...]] = {
    "alpha": (0, 1, 2, 3, 4),
    "carbon12": (0, 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 20, 21),
    "oxygen16": (
        0,
        1,
        2,
        3,
        4,
        5,
        6,
        7,
        8,
        9,
        10,
        11,
        12,
        13,
        14,
        15,
        16,
        17,
        18,
        19,
        20,
        21,
        22,
        23,
        24,
        25,
        26,
        27,
        28,
        29,
        30,
    ),
}

# [2026-12-05, V3-009 S6b-1 fix 1 (REVIEW-686e6852)] species name -> (Z, A, transported) of the
# 1.2 registry, frozen for the reader's lookup Z-key check (never the live registry).
SPECIES_ZA: dict[str, tuple[int, int, bool]] = {
    "proton": (1, 1, True),
    "deuteron": (1, 2, True),
    "triton": (1, 3, True),
    "helium3": (2, 3, True),
    "alpha": (2, 4, True),
    "carbon12": (6, 12, True),
    "oxygen16": (8, 16, True),
    "lithium6": (3, 6, False),
    "lithium7": (3, 7, False),
    "lithium8": (3, 8, False),
    "lithium9": (3, 9, False),
    "beryllium7": (4, 7, False),
    "beryllium9": (4, 9, False),
    "beryllium10": (4, 10, False),
    "beryllium11": (4, 11, False),
    "beryllium12": (4, 12, False),
    "boron10": (5, 10, False),
    "boron11": (5, 11, False),
    "boron12": (5, 12, False),
    "boron13": (5, 13, False),
    "carbon10": (6, 10, False),
    "carbon11": (6, 11, False),
    "carbon13": (6, 13, False),
    "carbon14": (6, 14, False),
    "nitrogen12": (7, 12, False),
    "nitrogen13": (7, 13, False),
    "nitrogen14": (7, 14, False),
    "nitrogen15": (7, 15, False),
    "oxygen13": (8, 13, False),
    "oxygen14": (8, 14, False),
    "oxygen15": (8, 15, False),
}
