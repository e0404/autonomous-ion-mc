"""V3-009 B1.0 (plan A-8 row PY-REF): bit-exact digests of the ion + nuclear Python reference.

The Python event path of ``ionmc.transport.reference`` is refactored result-neutrally in B1; this
helper builds nine small configurations (P1-P9) on the python backend (float64, nuclear on) and
computes a canonical SHA-256 digest of every output of ``_Reference.run_range``: the per-history
tally and counter rows (raw, before the exact-sum reduction, so a change of the per-history
summation order is visible), the exact-sum expansions, the integer grids (edep, per-species
edep, scoring channels), the end states and trace arrays, and the nuclear event diagnostics.
The pinned values live in ``tests/ionmc/data/v3_009_pyref_pin.json``; regenerating them is
forbidden except by a dated plan amendment.  Fixtures only, no physics results.  Not a clinical
claim.

Writer (run once, at a tree whose ``src/ionmc`` equals the A-8 commit be55995a)::

    .venv/bin/python tests/ionmc/_v3_009_pyref_pin.py --write
"""

from __future__ import annotations

import dataclasses
import hashlib
import importlib.util
import json
import subprocess
import sys
from collections.abc import Callable, Iterator
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PIN_JSON = HERE / "data" / "v3_009_pyref_pin.json"
P9_SEED = 20900000 + 100 * 18 + 1  # frag9 row 18, k = 1 (plan A-8 note)
P9_N = 20
NOTE = (
    "generated at a tree whose src/ionmc equals the A-8 commit be55995a (plan A-8 row PY-REF); "
    "regenerating this file is forbidden except by a dated plan amendment"
)


def _load_module(name: str, path: Path) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def world_module() -> Any:
    return _load_module("v3009_world", HERE / "_v3_009_world.py")


def driver_module() -> Any:
    return _load_module(
        "v3009_driver_pyref", ROOT / "validation" / "scripts" / "nuclear" / "v3009_driver.py"
    )


# -- canonical byte stream -------------------------------------------------------------------


def _arr(a: Any) -> bytes:
    x = np.ascontiguousarray(a)
    return f"nd:{x.dtype.str}:{x.shape}:".encode() + x.tobytes()


def _canon(v: Any) -> bytes:
    """Canonical bytes of a nested value: floats as ``float.hex``, ints as decimal, dict keys
    sorted, arrays with dtype and shape."""
    if isinstance(v, np.ndarray):
        return _arr(v)
    if isinstance(v, bool):
        return b"b:1" if v else b"b:0"
    if isinstance(v, int | np.integer):
        return f"i:{int(v)}".encode()
    if isinstance(v, float | np.floating):
        return b"f:" + float(v).hex().encode()
    if isinstance(v, str):
        return b"s:" + v.encode()
    if v is None:
        return b"none"
    if isinstance(v, dict):
        return b"{" + b",".join(_canon(k) + b"=" + _canon(v[k]) for k in sorted(v, key=str)) + b"}"
    if isinstance(v, list | tuple):
        return b"[" + b",".join(_canon(x) for x in v) + b"]"
    raise TypeError(f"cannot canonicalise {type(v)}")


def components_of(runner: Any, part: Any, tally_rows: Any, counter_rows: Any) -> dict[str, str]:
    """Named SHA-256 hex digests of every output component (insertion order is the stream order)."""
    comp: dict[str, bytes] = {
        "counter_names": _canon(list(runner.counter_names)),
        "ntally_names": _canon(list(runner.ntally_names)),
        "tally_rows": _arr(tally_rows),
        "counter_rows": _arr(counter_rows),
        "tally_components": _canon(part.tally_components),
        "counter_sums": _canon(dict(zip(runner.counter_names, part.counter_sums, strict=True))),
    }
    for g, a in enumerate(part.edep):
        comp[f"edep[{g}]"] = _arr(a)
    sp = part.meta.get("species_edep")
    if sp is not None:
        for g, a in enumerate(sp):
            comp[f"edep_sp[{g}]"] = _arr(a)
    comp["channel_acc"] = b"none" if part.channel_acc is None else _arr(part.channel_acc)
    d = part.diagnostics
    if d is not None:
        for f in dataclasses.fields(d):
            comp[f"diag.{f.name}"] = _arr(getattr(d, f.name))
    comp["nuc_diag"] = _canon(runner.nuc_diag)
    comp["meta_nuclear_diagnostics"] = _canon(part.meta.get("nuclear_diagnostics"))
    return {k: hashlib.sha256(v).hexdigest() for k, v in comp.items()}


def stream_digest(comps: dict[str, str]) -> str:
    h = hashlib.sha256()
    for k, v in comps.items():
        h.update(f"{k}={v};".encode())
    return h.hexdigest()


# -- configurations --------------------------------------------------------------------------

_DIAG: dict[str, Any] = {"track_end_positions": True, "escape_records": True, "trace_histories": 2}


def _with_diag(eff_cfg: Any) -> Any:
    from ionmc import config as cfg

    return dataclasses.replace(eff_cfg, diagnostics=cfg.DiagnosticsOptions(**_DIAG))


def _eff(world: Any, mp: pytest.MonkeyPatch, **kw: Any) -> Any:
    from ionmc import config as cfg

    W = world_module()
    world.patch(mp)
    return cfg.validate(_with_diag(W.make_config(**kw)))


def _force(mp: pytest.MonkeyPatch, proj: str, za: tuple[int, int], counts: tuple[int, ...]) -> None:
    from ionmc.nuclear import ion_events as IE
    from ionmc.species import species_by_name

    real = IE.sample_ion_event
    pz = species_by_name(proj).projectile
    assert pz is not None
    mp.setattr(
        IE,
        "sample_ion_event",
        lambda *a, **k: real(*a, force_channel=za, force_partition=counts, **k)
        if (a[1], a[2]) == (pz.z, pz.a)
        else real(*a, **k),
    )


def _p4(world: Any, mp: pytest.MonkeyPatch) -> Any:
    _force(mp, "carbon12", (0, 0), (0, 0, 0, 0, 0, 3))  # 12C -> 3 alpha (stack-capacity test)
    return _eff(world, mp, proj="carbon12", n=16, e_per_u=290.0)


def _p6(world: Any, mp: pytest.MonkeyPatch) -> Any:
    eff = _eff(world, mp, proj="carbon12", n=16, e_per_u=290.0)
    tab = eff.ion_nuclear.tables[0]
    small = dataclasses.replace(tab, e_max_mev=np.full_like(tab.e_max_mev, 20.0))
    mp.setitem(eff.ion_nuclear.tables, 0, small)  # every proton above 20 MeV is booked
    return eff


def _p7(world: Any, mp: pytest.MonkeyPatch) -> Any:
    from ionmc.nuclear import ion_events as IE

    def failing(*_a: Any, **_k: Any) -> Any:
        return SimpleNamespace(status="partition_failure")

    mp.setattr(IE, "sample_ion_event", failing)
    return _eff(world, mp, proj="carbon12", n=16, e_per_u=290.0)


def _p8(world: Any, mp: pytest.MonkeyPatch) -> Any:
    from ionmc.transport import reference

    mp.setattr(reference, "ION_GENERATION_CAP", 1)  # before validate: the path terms derive from it
    # 150 mm deep: the cap bites (generation_cap_overflow > 0); at 50 mm no fragment interacts
    return _eff(world, mp, proj="carbon12", n=16, e_per_u=290.0, depth_mm=150.0)


def _p9(world: Any, mp: pytest.MonkeyPatch) -> Any:
    from ionmc import config as cfg
    from ionmc.data import cache

    D = driver_module()
    tid = D.CAMPAIGN2_TABLE_ID
    derived = Path(cache.resolve_cache_dir(None)) / "derived"
    if not (derived / f"nuclear-ion-{tid}.json").is_file():
        raise TableUnavailable(f"the campaign-2 nuclear-ion table {tid[:8]} is not in the cache")
    p = {"ion": "C", "e_per_u": 250.0, "thin": False, "nuclear": True, "control": "none"}
    c = D.build_config(p, P9_N, 2, P9_SEED, tid, D.EVIDENCE_PHYSICS_EXTRA)
    return cfg.validate(_with_diag(c))


class TableUnavailable(Exception):
    """P9 needs the real campaign-2 table from the cache."""


def _simple(**kw: Any) -> Callable[[Any, pytest.MonkeyPatch], Any]:
    return lambda world, mp: _eff(world, mp, **kw)


CONFIGS: dict[str, tuple[str, int, int, Callable[[Any, pytest.MonkeyPatch], Any]]] = {
    "P1": ("4He 220 MeV/u synthetic world", 16, 11, _simple(proj="alpha", n=16, e_per_u=220.0)),
    "P2": ("12C 290 MeV/u synthetic world", 16, 11, _simple(proj="carbon12", n=16, e_per_u=290.0)),
    "P3": ("16O 300 MeV/u synthetic world", 12, 11, _simple(proj="oxygen16", n=12, e_per_u=300.0)),
    "P4": ("12C 290 MeV/u, forced channel 12C -> 3 alpha", 16, 11, _p4),
    "P5": (
        "12C 290 MeV/u, nuclear_control=fragments_local",
        16,
        11,
        _simple(proj="carbon12", n=16, e_per_u=290.0, nuclear_control="fragments_local"),
    ),
    "P6": ("12C 290 MeV/u, proton table e_max = 20 MeV (above-domain)", 16, 11, _p6),
    "P7": ("12C 290 MeV/u, every event a partition_failure", 16, 11, _p7),
    "P8": ("12C 290 MeV/u, 150 mm deep, ION_GENERATION_CAP = 1", 16, 11, _p8),
    "P9": (
        "campaign main C 250 MeV/u (v3009_driver.build_config, water box, all tallies, "
        "campaign-2 table, frag9 row 18 k = 1)",
        P9_N,
        P9_SEED,
        _p9,
    ),
}


SNAPSHOT_PATH = HERE / "data" / "reference_pre_b1_27a426e4.py.txt"
SNAPSHOT_SHA256 = "4919d0c052323e351c4be378b6f25c31e607f13efcae002ceaf475e3e2fc0cb6"
HOST_JSON = HERE / "data" / "v3_009_pyref_pin_host.json"


def load_snapshot_reference() -> Any:
    """``_Reference`` of the frozen pre-refactor ``reference.py`` (git 27a426e4; module
    ``ionmc_reference_pre_b1``), with its own pre-refactor ``_ion_event`` and constants."""
    name = "ionmc_reference_pre_b1"
    if name not in sys.modules:
        import importlib.machinery

        loader = importlib.machinery.SourceFileLoader(name, str(SNAPSHOT_PATH))
        spec = importlib.util.spec_from_loader(name, loader)
        assert spec is not None
        mod = importlib.util.module_from_spec(spec)
        sys.modules[name] = mod
        loader.exec_module(mod)
    return sys.modules[name]._Reference


def snapshot_sha256() -> str:
    return hashlib.sha256(SNAPSHOT_PATH.read_bytes()).hexdigest()


def fingerprint() -> dict[str, Any]:
    """Host fingerprint of the platform-bound pin (the ion + nuclear Python reference is not
    bit-reproducible across platforms, decision 0047 limitation 23)."""
    import platform

    cpu = ""
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                cpu = line.split(":", 1)[1].strip()
                break
    except OSError:
        pass
    return {
        "platform": platform.platform(),
        "libc": list(platform.libc_ver()),
        "machine": platform.machine(),
        "numpy": np.__version__,
        "python": sys.version.split()[0],
        "cpu_model": cpu,
    }


def compute(name: str, world: Any) -> tuple[str, dict[str, str], dict[str, int]]:
    """Digest, named components and summed counters of configuration ``name`` (raises
    ``TableUnavailable``)."""
    from ionmc.transport import reference as ref

    return compute_with(ref._Reference, name, world)


def compute_with(
    reference_cls: Any, name: str, world: Any
) -> tuple[str, dict[str, str], dict[str, int]]:
    """As ``compute`` with the given ``_Reference`` implementation (live or snapshot)."""
    from ionmc.transport import reference as live

    ref = sys.modules[reference_cls.__module__]
    _desc, n, _seed, build = CONFIGS[name]
    captured: dict[str, Any] = {}
    real = ref.rows_to_partial

    def spy(h0: int, h1: int, tally_rows: Any, counter_rows: Any, *a: Any, **k: Any) -> Any:
        captured["tally_rows"] = np.array(tally_rows, copy=True)
        captured["counter_rows"] = np.array(counter_rows, copy=True)
        return real(h0, h1, tally_rows, counter_rows, *a, **k)

    with pytest.MonkeyPatch.context() as mp:
        eff = build(world, mp)  # patches ``ionmc.transport.reference`` (P8: the generation cap)
        if ref is not live:  # the snapshot reads its own module globals
            mp.setattr(ref, "ION_GENERATION_CAP", live.ION_GENERATION_CAP)
        mp.setattr(ref, "rows_to_partial", spy)
        runner = reference_cls(eff)
        part = runner.run_range(0, n)
        comps = components_of(runner, part, captured["tally_rows"], captured["counter_rows"])
    counters = dict(zip(runner.counter_names, (int(x) for x in part.counter_sums), strict=True))
    return stream_digest(comps), comps, counters


def all_differences(a: dict[str, str], b: dict[str, str]) -> list[str]:
    return [k for k in dict.fromkeys([*a, *b]) if a.get(k) != b.get(k)]


def first_difference(a: dict[str, str], b: dict[str, str]) -> str:
    for k in dict.fromkeys([*a, *b]):
        if a.get(k) != b.get(k):
            return k
    return "<none>"


def _versions() -> dict[str, str]:
    return {"numpy": np.__version__, "python": sys.version.split()[0]}


def write_host_pin() -> None:
    HOST_JSON.write_text(json.dumps({"fingerprint": fingerprint()}, indent=1) + "\n")


def write_pin() -> None:
    world = world_module().World3b()
    rev = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True, check=True
    ).stdout.strip()
    configs: dict[str, Any] = {}
    for name, (desc, n, seed, _b) in CONFIGS.items():
        digest, comps, _ctr = compute(name, world)
        configs[name] = {
            "digest": digest,
            "n": n,
            "seed": seed,
            "describe": desc,
            "components": comps,
        }
        print(name, digest)
    out = {"generated_at_src_tree": rev, "note": NOTE, **_versions(), "configs": configs}
    PIN_JSON.write_text(json.dumps(out, indent=1, sort_keys=False) + "\n")


def iter_names() -> Iterator[str]:
    yield from CONFIGS


if __name__ == "__main__":
    if sys.argv[1:] != ["--write"]:
        raise SystemExit("usage: _v3_009_pyref_pin.py --write")
    write_pin()
