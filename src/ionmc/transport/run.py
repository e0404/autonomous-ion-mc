"""Backend dispatch: run the transport of a validated configuration and reduce it.

``python``, ``warp-cpu`` and ``warp-cuda`` all produce per-history exact tallies that are
reduced by :func:`ionmc.transport.tally.merge_partials`. ``cpu_workers > 1`` splits the
histories over spawned worker processes (:mod:`ionmc.transport.pool`).
"""

from __future__ import annotations

from typing import Any

import numpy as np

from ionmc.config import EffectiveConfig
from ionmc.transport.tally import (
    COUNTER_NAMES,
    ION_NUCLEAR_COUNTER_NAMES,
    MAX_QUANTA,
    PartialTransport,
    RawTransport,
    build_diagnostics,
    merge_partials,
)

_CHECK_CHUNK = 1 << 20  # elements per vectorized chunk (bounds the temporaries)


def channel_merge_overflows(parts: list[PartialTransport]) -> bool:
    """True if the integer sum of the channel accumulators of ``parts`` reaches
    ``tally.MAX_QUANTA`` (the accumulator capacity; ``rows_to_partial_many`` treats ``>=
    MAX_QUANTA`` or a negative value as invalid) or goes negative at any step of the merge order.
    [2026-12-05, V3-009 S6b-2 fix 1] ``merge_partials`` adds int64 unchecked; this pre-validation
    closes that hole without editing it. Pure int64 numpy, chunked (temporaries are a few chunks,
    never an object array): the running sum ``a`` stays in ``[0, MAX_QUANTA)`` while no violation
    is found, so ``b > MAX_QUANTA - 1 - a`` and ``b < -a`` cannot themselves wrap."""
    accs = [p.channel_acc for p in sorted(parts, key=lambda q: q.h0) if p.channel_acc is not None]
    if len(accs) < 2:
        return False
    top = np.int64(MAX_QUANTA - 1)
    flat = [np.ravel(x) for x in accs]
    for lo in range(0, flat[0].size, _CHECK_CHUNK):
        run = flat[0][lo : lo + _CHECK_CHUNK].copy()
        if (run < 0).any() or (run > top).any():
            return True
        for f in flat[1:]:
            b = f[lo : lo + _CHECK_CHUNK]
            if ((b > top - run) | (b < -run)).any():
                return True
            run += b
    return False


def checked_merge_partials(parts: list[PartialTransport], *args: Any) -> RawTransport:
    """:func:`merge_partials` after the pre-validation of the channel accumulators; a sum that
    reaches ``MAX_QUANTA`` (2**62) or goes negative is counted in ``accumulator_overflow``
    (invalidating the result, as for a per-partial overflow) and never wraps silently."""
    if channel_merge_overflows(parts):
        i = COUNTER_NAMES.index("accumulator_overflow")
        first = min(parts, key=lambda q: q.h0)
        first.counter_sums = list(first.counter_sums)
        first.counter_sums[i] += 1
    return merge_partials(parts, *args)


def channel_columns(eff: EffectiveConfig) -> int:
    """Extra per-history tally columns of the scoring channels: the residual of every channel but
    N, the lookup out-of-domain count and the path-bound violation flag (0 without channels)."""
    return 0 if eff.channels is None else eff.channels.n_residual + 2


def run_range(
    eff: EffectiveConfig, h0: int, h1: int, cache: dict[str, Any] | None = None
) -> PartialTransport:
    """Transport histories ``[h0, h1)`` in this process on the backend of ``eff``; ``cache`` holds
    the Warp device context across runs of one ``Simulation``."""
    if not eff.runnable:  # validate(purpose="verify-sealed") output is for digests only
        raise RuntimeError("an effective configuration with runnable=False cannot be run")
    if eff.backend == "python":
        from ionmc.transport.reference import run_reference_range

        return run_reference_range(eff, h0, h1)
    if eff.ion_nuclear is not None:  # [CAP-B1 flip] warp-cpu float64 ion + nuclear (decision 0047)
        from ionmc.transport.warp_ion_nuclear import run_public_range

        return run_public_range(eff, h0, h1, cache)
    from ionmc.transport.warp_driver import device_for_backend, run_warp_range

    return run_warp_range(eff, h0, h1, device_for_backend(eff.backend), cache)


def run_transport(eff: EffectiveConfig, cache: dict[str, Any] | None = None) -> RawTransport:
    """Run all histories of ``eff`` and return the reduced raw result (``cache``: the device
    context of a ``Simulation``, reused across its runs)."""
    run = eff.run
    n = eff.n_histories
    if run.cpu_workers > 1:
        from ionmc.transport.pool import run_pool

        parts = run_pool(eff)
    else:
        parts = [run_range(eff, 0, n, cache)]
    diag = eff.requested.diagnostics
    sp_parts = [p.meta.pop("species_edep") for p in parts if "species_edep" in p.meta]
    raw = checked_merge_partials(
        parts,
        n,
        len(eff.requested.scoring),
        channel_columns(eff),
        eff.nuclear is not None or eff.ion_nuclear is not None,
        eff.is_ion,
        eff.ion_nuclear is not None,
    )
    raw.diagnostics = build_diagnostics(
        parts, diag.track_end_positions, diag.escape_records, diag.trace_histories
    )
    raw.meta = {
        "workers": run.cpu_workers,
        "partials": [dict(p.meta) for p in sorted(parts, key=lambda q: q.h0)],
    }
    raw.beamlets = parts[0].beamlets  # beamlet runs are single-process: one part
    if sp_parts:  # ion + nuclear: integer quanta per (grid, batch, species slice, voxel)
        raw.meta["species_edep"] = [sum(g) for g in zip(*sp_parts, strict=True)]
    return raw


CONS5_BOUNDS: dict[str, float] = {
    "generation_cap_overflow": 1e-3,
    "fragment_above_domain": 1e-4,
    "fragment_untabulated": 1e-4,
    "partition_failure": 1e-4,
    "fragment_above_domain_energy_fraction": 1e-4,
}
"""Fail-closed bounds of row CONS-5 (validation plan v3-009; decision 0047 sections 5, 6, 9), the
one place they are read from: counter fractions ``count / N`` and the energy fraction
``fragment_above_domain_energy / initial``.  ``secondary_proton_above_250`` is counted and
reported but has no frozen bound (0047 section 7: counted, not refused)."""


CONS5_REPORT_ONLY: tuple[str, ...] = ("partition_lambda_fallback",)
"""Counters reported by ``counters_summary`` under ``report_only`` with no bound and never a
violation (decision 0047 A-7(ii): events that used the momentum scale lambda < 1)."""

CONS5_EXACT_ZERO: tuple[str, ...] = ("queue_overflow", "genealogy_overflow")
"""Counters that must be exactly 0 in every LV run (row CONS-5), read with ``CONS5_BOUNDS``."""


def counters_summary(result: Any, n_histories: int) -> dict[str, Any]:
    """CONS-5 bookkeeping of an ion + nuclear run: ``result`` is a :class:`RawTransport` (or an
    object with a ``raw`` attribute holding one) and ``n_histories`` the number of histories N.

    Returns the raw counts (``counts``), the fractions ``count / N`` (``fractions``, plus
    ``fragment_above_domain_energy_fraction``), ``n_histories``, the ``bounds``, the sorted list of
    violated keys (``violations``) and ``within_bounds``.  ``ValueError`` for N <= 0 or a run
    without the ion + nuclear counters."""
    raw = getattr(result, "raw", result)
    if n_histories <= 0:
        raise ValueError(f"counters_summary needs n_histories > 0, got {n_histories}")
    keys = tuple(k for k in ION_NUCLEAR_COUNTER_NAMES if k not in CONS5_REPORT_ONLY)
    if (
        any(k not in raw.counters for k in (*keys, *CONS5_REPORT_ONLY))
        or "fragment_above_domain_energy" not in raw.tallies
    ):
        raise ValueError("counters_summary needs the counters of an ion + nuclear run")
    counts = {k: int(raw.counters[k]) for k in (*CONS5_EXACT_ZERO, *keys)}
    fractions = {k: counts[k] / n_histories for k in keys}
    initial = float(raw.tallies["initial"])
    e_frac = float(raw.tallies["fragment_above_domain_energy"]) / initial if initial > 0 else 0.0
    fractions["fragment_above_domain_energy_fraction"] = e_frac
    violations = sorted(
        [k for k, b in CONS5_BOUNDS.items() if fractions[k] > b]
        + [k for k in CONS5_EXACT_ZERO if counts[k] != 0]
    )
    return {
        "n_histories": n_histories,
        "counts": counts,
        "fractions": fractions,
        "report_only": {
            k: {"count": int(raw.counters[k]), "fraction": int(raw.counters[k]) / n_histories}
            for k in CONS5_REPORT_ONLY
        },
        "bounds": {**CONS5_BOUNDS, "exact_zero": list(CONS5_EXACT_ZERO)},
        "violations": violations,
        "within_bounds": not violations,
    }
