"""V3-009 B1 phase 1 (plan A-8 row PY-REF): the ion event refactor of the Python reference.

(N3) the thin ``_ion_event`` wrapper equals a direct ``ion_event_outcome`` call with a key-only
block source; (N4) ``partition_failure_resume`` equals the former in-line values; (N2-lite)
``apply_ion_event_outcome`` replays the side effects in the documented order, for a synthetic
outcome covering every ``Disposition``.  The bit-exact end-to-end gate is
``test_v3_009_pyref_pin.py``.  Fixtures only.  Not a clinical claim."""

from __future__ import annotations

import dataclasses
import importlib.util
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc.rng.philox import PURPOSE_NUCLEAR, draw_block, u01_py
from ionmc.transport import ion_event_host as H
from ionmc.transport import reference as ref


def _load() -> Any:
    if "v3009_pyref_pin" in sys.modules:
        return sys.modules["v3009_pyref_pin"]
    p = Path(__file__).resolve().parent / "_v3_009_pyref_pin.py"
    spec = importlib.util.spec_from_file_location("v3009_pyref_pin", p)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["v3009_pyref_pin"] = mod
    spec.loader.exec_module(mod)
    return mod


P = _load()


@pytest.fixture(scope="module")
def world() -> Any:
    return P.world_module().World3b()


def _same(a: Any, b: Any) -> bool:
    """Equality at the bit level: floats by ``float.hex``, arrays by dtype, shape and bytes."""
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        x, y = np.ascontiguousarray(a), np.ascontiguousarray(b)
        return bool(x.dtype == y.dtype and x.shape == y.shape and x.tobytes() == y.tobytes())
    if isinstance(a, float | np.floating):
        return isinstance(b, float | np.floating) and float(a).hex() == float(b).hex()
    if dataclasses.is_dataclass(a) and not isinstance(a, type):
        return type(a) is type(b) and all(
            _same(getattr(a, f.name), getattr(b, f.name)) for f in dataclasses.fields(a)
        )
    if isinstance(a, list | tuple):
        return (
            type(a) is type(b)
            and len(a) == len(b)
            and all(_same(x, y) for x, y in zip(a, b, strict=True))
        )
    return bool(a == b)


def _run(world: Any, name: str, patches: dict[str, Any]) -> Any:
    """Run configuration ``name`` of the pin helper with ``ref.<attr>`` wrapped by the factories
    of ``patches`` (``factory(real) -> wrapper``); returns the runner."""
    _desc, n, _seed, build = P.CONFIGS[name]
    with pytest.MonkeyPatch.context() as mp:
        eff = build(world, mp)
        for attr, factory in patches.items():
            mp.setattr(ref, attr, factory(getattr(ref, attr)))
        runner = ref._Reference(eff)
        runner.run_range(0, n)
    return runner


def test_constants_reexported() -> None:
    assert ref.ION_EVENT_BLOCKS_PER_ATTEMPT is H.ION_EVENT_BLOCKS_PER_ATTEMPT == 17
    assert ref.ION_EVENT_ATTEMPTS == H.ION_EVENT_ATTEMPTS == 17
    assert ref.ION_EVENT_BLOCKS == H.ION_EVENT_BLOCKS == 290
    assert ref.ION_GENERATION_CAP == 6


def test_n3_wrapper_equals_direct_call(world: Any) -> None:
    calls: list[tuple[Any, Any, Any]] = []

    def factory(real: Any) -> Any:
        def spy(ctx: Any, req: Any, rows: Any, block: Any) -> Any:
            out = real(ctx, req, rows, block)
            calls.append((ctx, req, rows, out))  # type: ignore[arg-type]
            return out

        return spy

    runner = _run(world, "P2", {"ion_event_outcome": factory})
    assert calls, "the run produced no ion event"
    assert any(o.status == "ok" and o.products for *_x, o in calls)
    for ctx, req, rows, out in calls:  # type: ignore[misc]
        assert ctx is runner._ev_ctx and ctx.lng is runner._lng and ctx.it is runner.ion_nuc

        def block(b: int, req: Any = req) -> list[float]:
            w = draw_block(runner.key, req.history, req.gid, b, PURPOSE_NUCLEAR)
            return [u01_py(x, "float64") for x in w]

        assert _same(H.ion_event_outcome(ctx, req, rows, block), out)


def test_n4_partition_failure_resume(world: Any) -> None:
    seen: list[tuple[int, list[list[float]], tuple[int, float]]] = []

    def factory(real: Any) -> Any:
        def spy(nc_event: int, block: Any) -> Any:
            blocks: list[list[float]] = []

            def rec(b: int) -> list[float]:
                assert b == nc_event  # one uncached call, of the draw block
                blocks.append(block(b))
                return blocks[-1]

            res = real(nc_event, rec)
            seen.append((nc_event, blocks, res))
            return res

        return spy

    _run(world, "P7", {"partition_failure_resume": factory})  # every event a partition failure
    assert seen
    for nc, blocks, (nc2, lam) in seen:
        assert len(blocks) == 1
        assert nc2 == nc + H.ION_EVENT_BLOCKS
        assert lam.hex() == (-math.log(blocks[0][3])).hex()


def _synthetic_outcome() -> H.IonEventOutcome:
    D = H.Disposition
    entry = tuple(float(i) for i in range(14))

    def prod(i: int, disp: Any, key: str | None, a250: bool, t: float) -> H.ProductOutcome:
        return H.ProductOutcome(
            i, i, 1, 1, t, disp, key, a250, 0, -1, entry if disp == D.PUSH else None
        )

    products = (
        prod(0, D.NEUTRON, None, False, 1.5),
        prod(1, D.LOCALISED, None, False, 2.5),
        prod(2, D.UNTABULATED, None, False, 3.5),
        prod(3, D.ABOVE_DOMAIN, "p", False, 4.5),
        prod(4, D.CUTOFF, "d", False, 5.5),
        prod(5, D.GENEALOGY_OVERFLOW, "t", True, 6.5),
        prod(6, D.PUSH, "p", True, 7.5),
        prod(7, D.PUSH, "p", False, 8.5),  # the sink refuses this push (full stack)
    )
    return H.IonEventOutcome(
        "ok", 0, "O", None, True, 3, products, 40.0, 1.25, 0.5, 2.0, True, (1.0, 2.0, 3.0)
    )


class _Recorder:
    def __init__(self, refuse_from: int) -> None:
        self.log: list[tuple[Any, ...]] = []
        self.pushes = 0
        self.refuse_from = refuse_from

    def count(self, name: str, k: int) -> None:
        self.log.append(("count", name, k))

    def ntally(self, name: str, x: float) -> None:
        self.log.append(("ntally", name, x))

    def tally(self, name: str, x: float) -> None:
        self.log.append(("tally", name, x))

    def deposit_point(self, pos: Any, e: float, species: int, gen: int) -> None:
        self.log.append(("deposit", pos, e, species, gen))

    def push(self, entry: tuple[float, ...]) -> bool:
        self.pushes += 1
        self.log.append(("push", entry))
        return self.pushes <= self.refuse_from


def test_n2_apply_replays_documented_order() -> None:
    from ionmc.species import PSEUDO_BASE

    out = _synthetic_outcome()
    rec = _Recorder(refuse_from=1)  # the first push succeeds, the second finds the stack full
    assert H.apply_ion_event_outcome(out, rec) is True
    entry = tuple(float(i) for i in range(14))
    pos = (1.0, 2.0, 3.0)
    assert rec.log == [
        ("count", "partition_lambda_fallback", 1),
        ("ntally", "nuclear_escaped_neutron", 1.5),
        ("count", "fragment_untabulated", 1),
        ("ntally", "fragment_above_domain_energy", 3.5),
        ("ntally", "secondary_energy_p", 4.5),
        ("count", "fragment_above_domain", 1),
        ("ntally", "fragment_above_domain_energy", 4.5),
        ("ntally", "secondary_energy_d", 5.5),
        ("tally", "cutoff", 5.5),
        ("deposit", pos, 5.5, 4, 3),
        ("ntally", "secondary_energy_t", 6.5),
        ("count", "secondary_proton_above_250", 1),
        ("count", "genealogy_overflow", 1),
        ("tally", "unaccounted", 6.5),
        ("ntally", "secondary_energy_p", 7.5),
        ("count", "secondary_proton_above_250", 1),
        ("push", entry),
        ("ntally", "secondary_energy_p", 8.5),
        ("push", entry),
        ("count", "queue_overflow", 1),
        ("tally", "unaccounted", 8.5),
        ("ntally", "nuclear_local", 1.25),
        ("ntally", "nuclear_binding", 0.5),
        ("deposit", pos, 1.25, PSEUDO_BASE, 3),
        ("ntally", "nuclear_imbalance", 2.0),
        ("count", "nuclear_conservation", 1),
    ]


def test_n2_apply_partition_failure_and_clean_event() -> None:
    rec = _Recorder(refuse_from=0)
    fail = dataclasses.replace(_synthetic_outcome(), status="partition_failure")
    assert H.apply_ion_event_outcome(fail, rec) is False
    assert rec.log == [("count", "partition_failure", 1)]
    rec = _Recorder(refuse_from=0)
    quiet = dataclasses.replace(
        _synthetic_outcome(), products=(), lambda_fallback=False, conservation_violation=False
    )
    assert H.apply_ion_event_outcome(quiet, rec) is True
    assert [e[:2] for e in rec.log] == [
        ("ntally", "nuclear_local"),
        ("ntally", "nuclear_binding"),
        ("deposit", (1.0, 2.0, 3.0)),
        ("ntally", "nuclear_imbalance"),
    ]
