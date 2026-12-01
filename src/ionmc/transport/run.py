"""Backend dispatch: run the transport of a validated configuration and reduce it.

``python``, ``warp-cpu`` and ``warp-cuda`` all produce per-history exact tallies that are
reduced by :func:`ionmc.transport.tally.merge_partials`. ``cpu_workers > 1`` splits the
histories over spawned worker processes (:mod:`ionmc.transport.pool`).
"""

from __future__ import annotations

from typing import Any

from ionmc.config import EffectiveConfig
from ionmc.transport.tally import PartialTransport, RawTransport, build_diagnostics, merge_partials


def channel_columns(eff: EffectiveConfig) -> int:
    """Extra per-history tally columns of the scoring channels: the residual of every channel but
    N, the lookup out-of-domain count and the path-bound violation flag (0 without channels)."""
    return 0 if eff.channels is None else eff.channels.n_residual + 2


def run_range(
    eff: EffectiveConfig, h0: int, h1: int, cache: dict[str, Any] | None = None
) -> PartialTransport:
    """Transport histories ``[h0, h1)`` in this process on the backend of ``eff``; ``cache`` holds
    the Warp device context across runs of one ``Simulation``."""
    if eff.backend == "python":
        from ionmc.transport.reference import run_reference_range

        return run_reference_range(eff, h0, h1)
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
    raw = merge_partials(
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
    return raw
