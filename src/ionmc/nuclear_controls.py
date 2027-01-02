"""Diagnostic-only controls of the ion + nuclear model (V3-009 S7a; not a default, not physics).

``PhysicsOptions.nuclear_control`` names ONE diagnostic perturbation of the frozen model, used by
the negative-control rows of the V3-009 validation plan (a control must FAIL the row it targets, or
the row is not discriminating).  The default is ``"none"``; a control is refused unless it is named
and unless the run is an ion (Z >= 2) + nuclear run on the python backend or the qualified
warp-cpu float64 ion path (CAP-B1 flip; both backends apply the same controls).  The controls are
applied at setup time to the loaded table / kinematics (this module) or in the product loop
(``fragments_local``: ``ionmc.transport.ion_event_host``, the event code shared by the python
reference and the Warp runner); ``ionmc.nuclear.*`` is untouched.

========================  =====================================================================
``none``                  the frozen model (default)
``sigma_r_x1p10``         the whole reaction cross-section x 1.10 with the channel branching
                          unchanged: every absolute cross-section of the table (``sigma_r_mb``,
                          ``sigma_eff_mb``, ``dropped_sigma_mb``, ``unregistered_dropped_mb``,
                          ``partition_excluded_mb``, ``chan_sigma_mb``) x 1.10; ``chan_cdf``, the
                          partitions and the Z = 1 omitted-interaction cross-sections are
                          unchanged.
``fragments_local``       no charged product of a nuclear event is stacked: its kinetic energy is
                          booked to ``nuclear_local`` at the interaction point (see reference.py)
``zero_widths``           ``sigma0 = sigma_D = 0`` in the fragment-kinematics draw
``partial_zpm1_x1p5``     the weights of the channels whose fragment has Z = Z_P - 1 are x 1.5 and
                          the weights of every other channel are scaled by ``(1 - 1.5 f)/(1 - f)``
                          (``f`` = the original Z_P - 1 share of the node), so that the channel
                          probabilities still sum to 1 and the retained total ``sigma_eff``
                          (= ``sigma_R`` minus the dropped part) is UNCHANGED; ``chan_cdf`` is
                          rebuilt.  If ``1.5 f >= 1`` all weight goes to the Z_P - 1 channels.
                          (The "renormalised to sigma_R" of the plan is implemented as this
                          sigma_eff-preserving renormalisation.)
========================  =====================================================================

``secondary_proton_nuclear`` / ``secondary_proton_tau`` (V3-009 A-11 clarification 3) are the two
D5 diagnostics of the fragment-born (generation >= 1) protons of an ion run: the first gives them
the decision-0041 proton nuclear model (table ``D5_PROTON_TABLE_ID``), the second only accumulates
the optical depth tau and a depth-crossing tally; both are python-backend only
(``WARP_REFUSED_CONTROLS``, rule ``nuclear-control-python-only``), have no table transform here
and are never persisted as result bundles.

Not a clinical claim.
"""

from __future__ import annotations

import copy
import dataclasses
from typing import Any

import numpy as np

CONTROLS: tuple[str, ...] = (
    "none",
    "sigma_r_x1p10",
    "fragments_local",
    "zero_widths",
    "partial_zpm1_x1p5",
    "secondary_proton_nuclear",
    "secondary_proton_tau",
)
CONTROL_RULES: dict[str, str] = {
    "none": "the frozen model",
    "sigma_r_x1p10": "sigma_R x 1.10 (all absolute cross-sections; branching unchanged)",
    "fragments_local": "charged products not stacked; their kinetic energy is booked to "
    "nuclear_local at the interaction point",
    "zero_widths": "sigma0 = sigma_D = 0 in the fragment-kinematics draw",
    "partial_zpm1_x1p5": "weights of the Z_P - 1 channels x 1.5, the other channels scaled by "
    "(1 - 1.5 f)/(1 - f); sigma_eff (the retained total) is unchanged (sigma_eff-preserving "
    "renormalisation); chan_cdf rebuilt",
    "secondary_proton_nuclear": "D5 diagnostic (python backend only): fragment-born protons "
    "(species p, generation >= 1) undergo nuclear interactions with the decision-0041 proton "
    "model and table; d, t and every Z >= 2 species unchanged; no interaction above 250 MeV",
    "secondary_proton_tau": "D5 diagnostic (python backend only): transport identical to none; "
    "every fragment proton accumulates tau = int Sigma_0041(E) dl (kappa = 1; no increment above "
    "250 MeV) and a depth-crossing tally scores exp(-tau); draws nothing",
}
# D5 secondary-proton diagnostic (V3-009 A-11 clarification 3): the decision-0041 proton table
# (the V3-005 ``steps_v5.py`` TABLE_ID; builder 5 / schema 3), loaded IN ADDITION to the ion table
# only when one of the two values is set; both values are python-only (never on warp).
D5_PROTON_TABLE_ID = "00e8031d5f67704f256e904ebab89b0c2a75845bcf1887c29e1518bffaafe5fb"
WARP_REFUSED_CONTROLS: tuple[str, ...] = ("secondary_proton_nuclear", "secondary_proton_tau")
SIGMA_R_FACTOR = 1.10
ABSOLUTE_SIGMA_ARRAYS = (
    "sigma_r_mb", "sigma_eff_mb", "dropped_sigma_mb", "unregistered_dropped_mb",
    "partition_excluded_mb", "chan_sigma_mb",
)  # fmt: skip
PARTIAL_FACTOR = 1.5


def secondary_proton_mode(control: str) -> str | None:
    """``"nuclear"`` / ``"tau"`` for the two D5 values, else ``None`` (the five other values)."""
    if control not in CONTROLS:
        raise ValueError(f"nuclear_control must be one of {CONTROLS}, got {control!r}")
    return {"secondary_proton_nuclear": "nuclear", "secondary_proton_tau": "tau"}.get(control)


def control_parts(control: str) -> tuple[str, ...]:
    """The single controls a (possibly composite) value consists of; ``()`` for ``none``."""
    if control not in CONTROLS:
        raise ValueError(f"nuclear_control must be one of {CONTROLS}, got {control!r}")
    return () if control == "none" else tuple(control.split("+"))


def fragments_local(control: str) -> bool:
    return "fragments_local" in control_parts(control)


def _with_arrays(table: Any, **new: Any) -> Any:
    """A shallow copy of a ``NuclearIonTable`` whose ``arrays`` mapping holds the new arrays."""
    out = copy.copy(table)
    out.arrays = {**table.arrays, **new}
    return out


def scale_partial(table: Any, factor: float = PARTIAL_FACTOR) -> Any:
    """Table copy with the Z_P - 1 channel weights x ``factor`` (module docstring rule)."""
    cdf = np.asarray(table.arrays["chan_cdf"], dtype=np.float64)  # [P, T, G, K]
    za = np.asarray(table.arrays["chan_za"])  # [P, K, 2]
    out = cdf.copy()
    for p, (zp, _ap) in enumerate(table.projectiles):
        hit = za[p, :, 0] == zp - 1
        pmf = np.diff(cdf[p], axis=-1, prepend=0.0)
        f = pmf[..., hit].sum(axis=-1, keepdims=True)
        up = factor * f
        rest = np.where(f < 1.0, (1.0 - up) / np.where(f < 1.0, 1.0 - f, 1.0), 0.0)
        rest = np.where(up < 1.0, rest, 0.0)
        tgt = np.where(up < 1.0, factor, 1.0 / np.where(f > 0.0, f, 1.0))
        new = np.where(hit, pmf * tgt, pmf * rest)
        new = np.where(f > 0.0, new, pmf)  # no Z_P - 1 channel at this node: unchanged
        c = np.cumsum(new, axis=-1)
        c[..., -1] = cdf[p, ..., -1]
        out[p] = c
    return _with_arrays(table, chan_cdf=out)


def apply_nuclear_control(
    table: Any, kin: Any, control: str
) -> tuple[Any, Any, Any, dict[str, Any]]:
    """``(rows_table, sampling_table, kinematics, record)`` of a run with ``control``.

    ``rows_table`` feeds ``ion_material_rows`` (macroscopic rates and majorants),
    ``sampling_table`` the event sampler and the persisted setup.  ``record`` is the provenance."""
    parts = control_parts(control)
    rows_table = samp = table
    if "sigma_r_x1p10" in parts:
        scaled = {
            k: np.asarray(table.arrays[k], dtype=np.float64) * SIGMA_R_FACTOR
            for k in ABSOLUTE_SIGMA_ARRAYS
            if k in table.arrays  # a legacy (verification-only) table lacks partition_excluded_mb
        }
        rows_table = samp = _with_arrays(table, **scaled)
    if "partial_zpm1_x1p5" in parts:
        samp = scale_partial(table)
    if "zero_widths" in parts:
        kin = dataclasses.replace(kin, sigma0_mev_c=0.0, sigma_d_mev_c=0.0)
    return rows_table, samp, kin, {"control": control, "diagnostic_only": True}
