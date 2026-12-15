"""Ion nuclear event sampling as a pure function (decision 0047, plan A-8 phase 1 (B1)): the ion
event sampling as a pure function shared by the Python reference and the warp-cpu host driver;
result-neutral by construction (see tests/ionmc/test_v3_009_pyref_pin.py).

``ion_event_outcome`` samples one accepted ion event from a block source ``block(b)`` (the four
uniforms of Philox block ``b`` of the PURPOSE_NUCLEAR stream of the particle) and returns the
outcome without any side effect; ``apply_ion_event_outcome`` replays the side effects (counters,
tallies, deposits, stack pushes) on a sink in the order of the original in-line implementation.
The live stack capacity is the only state the outcome does not depend on: it is checked by the
sink's ``push``.  Not a clinical claim."""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from enum import IntEnum
from typing import Any, Protocol

import numpy as np
from numpy.typing import NDArray

from ionmc.errors import CounterOverflowError
from ionmc.nuclear import ion_events as IE
from ionmc.rng.philox import child_genealogy_id
from ionmc.species import PSEUDO_BASE

ION_EVENT_BLOCKS_PER_ATTEMPT = 17
"""Philox blocks per redraw attempt and product of an ion event: 17 blocks cover the 16 products
of the largest event (16O), four uniforms each (decision 0047 sections 4-5, design section 3)."""
ION_EVENT_ATTEMPTS = 17  # 17 attempts = redraw_max 16 + 1 (``sample_ion_event`` attempts 1..17)
ION_EVENT_BLOCKS = 1 + ION_EVENT_ATTEMPTS * ION_EVENT_BLOCKS_PER_ATTEMPT
"""Blocks reserved per ion event (290): the draw block (attempt 0) plus 17 momentum attempts of
17 blocks each (``redraw_max`` 16 redraws = 17 draws; the stride 17 per attempt keeps the slot
arithmetic ``nc + 1 + (a - 1) 17 + s // 4`` simple).  ``sample_ion_event`` emits at most 16
products (64 slots, ``s // 4 <= 15``), so the last block ever touched is ``nc + 288``; the
reservation pads one block."""

_PDT = "pdt"

BlockSource = Callable[[int], list[float]]


class Disposition(IntEnum):
    """What becomes of one product of an ion event."""

    NEUTRON = 0
    LOCALISED = 1
    UNTABULATED = 2
    ABOVE_DOMAIN = 3
    CUTOFF = 4
    GENEALOGY_OVERFLOW = 5
    PUSH = 6


@dataclass(frozen=True, slots=True)
class IonEventContext:
    """Run-constant inputs of the event sampling (built once per runner / driver)."""

    it: Any  # IonNuclearSetup, the LIVE reference (tests mutate ``it.tables``)
    frag_local: bool
    K: Any
    R: Any
    NU: Any
    sp_mass: Mapping[int, float]
    lng: dict[int, NDArray[np.float64]]  # the SAME dict object as ``_Reference._lng``


@dataclass(frozen=True, slots=True)
class IonEventRequest:
    """One accepted ion nuclear event.  ``nc`` is the EVENT base block (candidate block + 1);
    ``z``/``a`` are the charge and mass number of the interacting particle."""

    history: int
    gid: int
    generation: int
    species: int
    material: int
    nc: int
    u_target: float
    t1: float
    pos: tuple[float, float, float]
    direction: tuple[float, float, float]
    vox: tuple[int, int, int]
    z: int
    a: int


@dataclass(frozen=True, slots=True)
class ProductOutcome:
    index: int
    species_id: int
    z: int
    a: int
    t: float
    disposition: Disposition
    secondary_key: str | None  # "p"/"d"/"t" if z == 1 and not LOCALISED
    proton_above_250: bool
    birth_order: int
    cid: int  # -1 unless PUSH (or GENEALOGY_OVERFLOW, where it is not available)
    entry: tuple[float, ...] | None  # the 14-tuple stack entry (PUSH only)


@dataclass(frozen=True, slots=True)
class IonEventOutcome:
    status: str  # "ok" | "partition_failure"
    element_index: int
    element: str
    event: Any  # raw IonEvent
    lambda_fallback: bool
    child_generation: int
    products: tuple[ProductOutcome, ...]
    t_sum: float
    local: float
    q_mev: float
    miss: float
    conservation_violation: bool
    pos: tuple[float, float, float]  # the interaction point (deposit position)


class Sink(Protocol):
    """Side-effect receiver of ``apply_ion_event_outcome``."""

    def count(self, name: str, k: int) -> None: ...
    def ntally(self, name: str, x: float) -> None: ...
    def tally(self, name: str, x: float) -> None: ...
    def deposit_point(
        self, pos: tuple[float, float, float], e: float, species: int, gen: int
    ) -> None: ...
    def push(self, entry: tuple[float, ...]) -> bool: ...


def ion_element_index(
    ctx: IonEventContext, rows: Any, t1: float, a_cur: int, u_target: float
) -> int:
    """Index of the target element of an interaction at energy ``t1``: probability
    ``n_i sigma_eff,i / sum_j n_j sigma_eff,j`` (the ratio of the interpolated rates, density
    independent; decision 0047 section 14)."""
    r = ctx.R
    lg = ctx.lng.get(id(rows))
    if lg is None:
        lg = ctx.lng[id(rows)] = np.log(rows.grid_e_per_u)
    le = math.log(max(t1 / a_cur, float(rows.grid_e_per_u[0])))
    tot = float(np.interp(le, lg, rows.sigma_mass_cm2_g))
    n_el = len(rows.element_order)
    chosen = -1
    for k in range(n_el):
        cum = float(np.interp(le, lg, rows.cum_fraction[k] * rows.sigma_mass_cm2_g)) / tot
        chosen = int(ctx.NU.select_target(r(u_target), r(cum), k, chosen, int(k == n_el - 1)))
    return chosen


def partition_failure_resume(nc_event: int, block: BlockSource) -> tuple[int, float]:
    """Next block counter and resampled optical depth of a particle whose event failed the
    partition: the event blocks are skipped, the depth comes from the unused slot 3 of the draw
    block (one uncached block call)."""
    return nc_event + ION_EVENT_BLOCKS, -math.log(block(nc_event)[3])


def _product(
    index: int,
    pr: Any,
    sid: int,
    tt: float,
    disp: Disposition,
    key: str | None = None,
    above250: bool = False,
    cid: int = -1,
    entry: tuple[float, ...] | None = None,
    n_birth: int = 0,
) -> ProductOutcome:
    return ProductOutcome(
        index, sid, int(pr.z), int(pr.a), tt, disp, key, above250, n_birth, cid, entry
    )


def ion_event_outcome(
    ctx: IonEventContext, req: IonEventRequest, rows: Any, block: BlockSource
) -> IonEventOutcome:
    """Sample the accepted ion event of ``req`` (no side effects): element, exclusive event and
    the disposition of each product (decision 0047 sections 4-6, 9)."""
    it, r = ctx.it, ctx.R
    nc, t1, direction, pos, vox = req.nc, req.t1, req.direction, req.pos, req.vox
    eidx = ion_element_index(ctx, rows, t1, req.a, req.u_target)
    elem = rows.element_order[eidx]
    cache_blk: dict[int, list[float]] = {}

    def uni(attempt: int, slot: int) -> float:
        if attempt == 0:
            blk = nc
        else:
            blk = nc + 1 + (attempt - 1) * ION_EVENT_BLOCKS_PER_ATTEMPT + slot // 4
        if blk not in cache_blk:
            cache_blk[blk] = block(blk)
        return cache_blk[blk][slot % 4]

    ev = IE.sample_ion_event(
        it.table, req.z, req.a, elem, it.targets[elem], t1, direction, uni, it.kin
    )
    gen = req.generation + 1
    if ev.status != "ok":
        return IonEventOutcome(
            ev.status, eidx, elem, ev, False, gen, (), 0.0, 0.0, 0.0, 0.0, False, pos
        )
    t_sum = 0.0
    n_children = 0
    local_extra = 0.0  # kinetic energy of the products of the fragments_local control
    products: list[ProductOutcome] = []
    for index, pr in enumerate(ev.products):
        tt = float(pr.t_lab_mev)
        t_sum += tt
        sid = int(pr.species_id)

        if pr.species_id == IE.SPECIES_NEUTRON:
            products.append(_product(index, pr, sid, tt, Disposition.NEUTRON))
            continue
        if ctx.frag_local:  # DIAGNOSTIC control fragments_local: not stacked, booked locally
            t_sum -= tt  # localised: booked through ``local``, not as a transported product
            local_extra += tt
            products.append(_product(index, pr, sid, tt, Disposition.LOCALISED))
            continue
        assert sid >= 0 and sid in it.species, "unregistered product (loader invariant)"
        key = _PDT[pr.a - 1] if pr.z == 1 else None
        if pr.z >= 2 and sid not in it.rows:  # a Z >= 2 species the table does not tabulate
            products.append(
                _product(index, pr, sid, tt, Disposition.UNTABULATED, key)
            )  # never silently transported EM-only
            continue
        tab = it.tables[sid]
        if tt > float(tab.e_max_mev.min()):  # outside the v2 domain: not transported, booked
            products.append(_product(index, pr, sid, tt, Disposition.ABOVE_DOMAIN, key))
            continue
        above250 = sid == 0 and tt > 250.0
        if tt < it.e_cut_mev[sid]:
            products.append(_product(index, pr, sid, tt, Disposition.CUTOFF, key, above250))
            continue
        n_children += 1
        try:
            cid = child_genealogy_id(req.gid, req.generation, n_children)
        except CounterOverflowError:
            products.append(
                _product(
                    index,
                    pr,
                    sid,
                    tt,
                    Disposition.GENEALOGY_OVERFLOW,
                    key,
                    above250,
                    n_birth=n_children,
                )
            )
            continue
        d = pr.direction
        pv = float(ctx.K.pv_mev(r(tt), ctx.sp_mass[sid]))
        entry = (
            pos[0], pos[1], pos[2], float(d[0]), float(d[1]), float(d[2]), tt, float(sid),
            float(cid), float(gen), float(vox[0]), float(vox[1]), float(vox[2]), pv,
        )  # fmt: skip
        products.append(
            _product(index, pr, sid, tt, Disposition.PUSH, key, above250, cid, entry, n_children)
        )
    local = ev.t_res_mev + ev.e_star_mev + local_extra
    miss = t1 - (t_sum + local + ev.q_mev)
    return IonEventOutcome(
        "ok",
        eidx,
        elem,
        ev,
        bool(ev.lam < 1.0),
        gen,
        tuple(products),
        t_sum,
        local,
        ev.q_mev,
        miss,
        bool(abs(miss) > 1.0e-9 * t1),
        pos,
    )


def apply_ion_event_outcome(out: IonEventOutcome, sink: Sink) -> bool:
    """Replay the side effects of ``out`` on ``sink`` in the order of the original in-line
    implementation.  Returns False on ``partition_failure`` (the parent continues)."""
    if out.status != "ok":
        sink.count("partition_failure", 1)
        return False
    if out.lambda_fallback:  # A-7(ii): report-only, no bound
        sink.count("partition_lambda_fallback", 1)
    pos, gen = out.pos, out.child_generation
    for p in out.products:
        d, tt = p.disposition, p.t
        if d == Disposition.NEUTRON:
            sink.ntally("nuclear_escaped_neutron", tt)
            continue
        if d == Disposition.LOCALISED:
            continue
        if p.secondary_key is not None:
            sink.ntally("secondary_energy_" + p.secondary_key, tt)
        if d == Disposition.UNTABULATED:
            sink.count("fragment_untabulated", 1)
            sink.ntally("fragment_above_domain_energy", tt)
            continue
        if d == Disposition.ABOVE_DOMAIN:
            sink.count("fragment_above_domain", 1)
            sink.ntally("fragment_above_domain_energy", tt)
            continue
        if p.proton_above_250:
            sink.count("secondary_proton_above_250", 1)
        if d == Disposition.CUTOFF:
            sink.tally("cutoff", tt)
            sink.deposit_point(pos, tt, p.species_id, gen)
            continue
        if d == Disposition.GENEALOGY_OVERFLOW:
            sink.count("genealogy_overflow", 1)
            sink.tally("unaccounted", tt)
            continue
        assert p.entry is not None
        if not sink.push(p.entry):  # the live stack is full
            sink.count("queue_overflow", 1)
            sink.tally("unaccounted", tt)
    sink.ntally("nuclear_local", out.local)
    sink.ntally("nuclear_binding", out.q_mev)
    sink.deposit_point(pos, out.local, PSEUDO_BASE, gen)
    sink.ntally("nuclear_imbalance", out.miss)
    if out.conservation_violation:
        sink.count("nuclear_conservation", 1)
    return True
