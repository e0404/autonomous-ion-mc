"""V3-009 S3a fix 4: loader invariants of the nuclear-ion table and the Z = 1 log-E accessor.

Data-free: the synthetic table of ``s3a_fixture.py`` is written with the real writer and loaded
with the real loader.  Each malformed bundle is resealed consistently (new ``npz_sha256`` and new
id), so only the invariants can refuse it.  Not a clinical claim.
"""

from __future__ import annotations

import io
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc.data.registry import DATASETS
from ionmc.nuclear import ion_build as B
from ionmc.nuclear.build import table_id as compute_table_id
from ionmc.nuclear.build import write_npz_deterministic
from ionmc.nuclear.ion_tables import NuclearIonTable
from ionmc.nuclear.tables import NuclearTableStaleError


def _fixture() -> Any:
    import importlib.util

    if "s3a_fixture" in sys.modules:
        return sys.modules["s3a_fixture"]
    path = Path(__file__).resolve().parents[2] / "validation/results/nuclear/v3-009/s3a_fixture.py"
    spec = importlib.util.spec_from_file_location("s3a_fixture", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["s3a_fixture"] = mod
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def good(tmp_path_factory: pytest.TempPathFactory) -> tuple[Any, Any, Path]:
    fx = _fixture()
    w = fx.World()
    tmp = tmp_path_factory.mktemp("ionloader")
    src = {
        s: {"sha256": DATASETS[s].sha256, "version": DATASETS[s].version, "role": DATASETS[s].role}
        for s in B.SOURCE_IDS
    }
    res = B.write_ion_table(
        tmp / "derived", w.arrays, w.meta, list(fx.PROJ), B.ic.ELEMENTS, w.opts, src
    )
    return w, res, tmp


def _reseal(
    good: tuple[Any, Any, Path],
    tag: str,
    mutate: Any = None,
    drop: tuple[str, ...] = (),
    sync_manifest: bool = False,
    mutate_info: Any = None,
) -> str:
    w, res, tmp = good
    with np.load(io.BytesIO(res.npz_path.read_bytes()), allow_pickle=False) as z:
        arrays = {k: z[k].copy() for k in z.files if k not in drop}
    if mutate is not None:
        mutate(arrays)
    out = tmp / f"derived-{tag}"
    out.mkdir(exist_ok=True)
    tmp_npz = out / "t.npz"
    sha = write_npz_deterministic(tmp_npz, arrays)
    info = json.loads(res.json_path.read_text())
    info["npz_sha256"] = sha
    if sync_manifest:  # the manifest follows the arrays: only the canonical schema can refuse
        info["npz_arrays"] = {k: [list(v.shape), str(v.dtype)] for k, v in sorted(arrays.items())}
    if mutate_info is not None:
        mutate_info(info)
    info["table_id"] = compute_table_id(info)
    tid = info["table_id"]
    (out / f"nuclear-ion-{tid}.npz").write_bytes(tmp_npz.read_bytes())
    (out / f"nuclear-ion-{tid}.json").write_text(json.dumps(info, sort_keys=True))
    (tmp / tag).mkdir(exist_ok=True)
    (tmp / tag / "derived").symlink_to(out) if not (tmp / tag / "derived").exists() else None
    return tid


def _load(good: tuple[Any, Any, Path], tag: str, tid: str) -> NuclearIonTable:
    return NuclearIonTable.load(tid, good[2] / tag)


def _live(a: dict[str, Any]) -> tuple[int, ...]:
    return tuple(int(x) for x in np.argwhere(a["chan_sigma_mb"] > 0.0)[0])


def _non_monotone(a: dict[str, Any]) -> None:
    p, t, g, c = _live(a)
    a["chan_cdf"][p, t, g, :] = 1.0
    a["chan_cdf"][p, t, g, 0] = 1.0
    a["chan_cdf"][p, t, g, 1] = 0.5


def _non_conserving(a: dict[str, Any]) -> None:
    p, t, g, c = _live(a)
    j = int(np.argmax(a["part_w"][p, t, g, c]))
    a["part_counts"][p, t, g, c, j, 0] += 1


def _flag_two(a: dict[str, Any]) -> None:
    a["qualification"][0] = 2


def _wrong_dtype(a: dict[str, Any]) -> None:
    a["sigma_eff_mb"] = a["sigma_eff_mb"].astype(np.float32)


def _broken_identity(a: dict[str, Any]) -> None:
    a["sigma_eff_mb"] = a["sigma_eff_mb"] * 0.9


def _non_finite(a: dict[str, Any]) -> None:
    a["sigma_r_mb"][0, 0, 0] = np.nan


def test_good_table_loads_and_every_malformed_bundle_is_refused(
    good: tuple[Any, Any, Path],
) -> None:
    tid = _reseal(good, "ok")
    assert _load(good, "ok", tid).table_id == tid  # control: the reseal itself is valid
    cases: list[tuple[str, Any, tuple[str, ...], str]] = [
        ("cdf", _non_monotone, (), "not monotone"),
        ("partition", _non_conserving, (), "conserve Z and A"),
        ("flag", _flag_two, (), "integers 0 or 1"),
        ("dtype", _wrong_dtype, (), "canonical"),
        ("missing", None, ("z1_grid",), "names differ"),
        ("identity", _broken_identity, (), "sum of the retained"),
        ("nan", _non_finite, (), "not finite"),
    ]
    for tag, mut, drop, why in cases:
        tid = _reseal(good, tag, mut, drop)
        with pytest.raises(NuclearTableStaleError, match=why):
            _load(good, tag, tid)


def test_z1_sigma_r_is_linear_in_ln_e(good: tuple[Any, Any, Path]) -> None:
    tab = good[0].table
    g = tab.arrays["z1_grid"]
    vals = tab.arrays["z1_sigma_r_mb"][0, 0]
    i = int(np.argmax(np.abs(np.diff(vals))))  # a bracket where the two rules differ
    e = math.sqrt(g[i] * g[i + 1])
    w = math.log(e / g[i]) / math.log(g[i + 1] / g[i])
    ref = (1 - w) * vals[i] + w * vals[i + 1]
    got = tab.z1_sigma_r("proton", tab.elements[0], e)
    lin = vals[i] + (e - g[i]) / (g[i + 1] - g[i]) * (vals[i + 1] - vals[i])
    assert abs(got - ref) <= 1e-12 * max(abs(ref), 1.0)
    assert abs(got - lin) > 1e-6 * max(abs(ref), 1.0)


def _extra_array(a: dict[str, Any]) -> None:
    a["unknown_extra"] = np.zeros(3)


def _other_cdf(a: dict[str, Any]) -> None:
    p, t, g, c = _live(a)
    n = a["chan_cdf"].shape[-1]
    a["chan_cdf"][p, t, g, :] = np.linspace(0.1, 1.0, n)  # monotone, ends at 1, wrong shape


def test_canonical_schema_and_cdf_consistency_with_resealed_manifest(
    good: tuple[Any, Any, Path],
) -> None:
    cases: list[tuple[str, Any, tuple[str, ...], str]] = [
        ("noz1", None, ("z1_grid",), "canonical schema"),
        ("extra", _extra_array, (), "canonical schema"),
        ("othercdf", _other_cdf, (), "cdf inconsistent with chan_sigma_mb|chan_cdf inconsistent"),
    ]
    for tag, mut, drop, why in cases:
        tid = _reseal(good, tag, mut, drop, sync_manifest=True)
        with pytest.raises(NuclearTableStaleError, match=why):
            _load(good, tag, tid)
    tid = _reseal(good, "okfull", sync_manifest=True)  # control: a synced reseal loads
    assert _load(good, "okfull", tid).table_id == tid


def _signed_null(a: dict[str, Any]) -> None:
    """n += 1, p += 1, d -= 1 keeps Z and A algebraically conserved."""
    p, t, g, c = _live(a)
    j = int(np.argmax(a["part_w"][p, t, g, c]))
    cnt = a["part_counts"]
    cnt[p, t, g, c, j, 0] += 1
    cnt[p, t, g, c, j, 1] += 1
    cnt[p, t, g, c, j, 2] -= 1


def test_negative_partition_multiplicity_is_refused(good: tuple[Any, Any, Path]) -> None:
    tid = _reseal(good, "negok")
    assert _load(good, "negok", tid).table_id == tid  # control: unmodified table loads

    # the live candidate may already hold deuterons; force a negative count robustly
    def mut(a: dict[str, Any]) -> None:
        p, t, g, c = _live(a)
        j = int(np.argmax(a["part_w"][p, t, g, c]))
        a["part_counts"][p, t, g, c, j, 2] = 0
        _signed_null(a)

    tid = _reseal(good, "neg", mut)
    with pytest.raises(NuclearTableStaleError, match="multiplicity is negative"):
        _load(good, "neg", tid)


def _src(f: Any) -> Any:
    def mut(info: dict[str, Any]) -> None:
        f(info["sources"])

    return mut


def test_source_set_is_enforced_exactly(good: tuple[Any, Any, Path]) -> None:
    first = B.SOURCE_IDS[0]
    cases: list[tuple[str, Any, str]] = [
        ("srcdrop", _src(lambda s: s.pop(first)), f"missing required id.*{first}"),
        ("srcempty", _src(lambda s: s.clear()), "missing required"),
        ("srcextra", _src(lambda s: s.update(bogus=dict(s[first]))), "unknown id.*bogus"),
        ("srctype", _src(lambda s: s[first].update(version=3)), "version is not a non-empty"),
        ("srcrole", _src(lambda s: s[first].update(role="")), "role is not a non-empty"),
        ("srcver", _src(lambda s: s[first].update(version="other version")), "version differs"),
        ("srcrel", _src(lambda s: s[first].update(role="evaluation")), "role differs"),
        ("srcsha", _src(lambda s: s[first].update(sha256="xyz")), "64-hex"),
        ("srckeys", _src(lambda s: s[first].update(note="x")), "exactly sha256"),
    ]
    for tag, mut, why in cases:
        tid = _reseal(good, tag, mutate_info=mut)
        with pytest.raises(NuclearTableStaleError, match=why):
            _load(good, tag, tid)
    tid = _reseal(good, "srcok", mutate_info=_src(lambda s: None))
    assert _load(good, "srcok", tid).table_id == tid  # control
