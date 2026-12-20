"""V3-009 D5a (plan A-11 (4), clarification 3 (7)): the forced-proton unit check of the
``secondary_proton_*`` controls (script ``v3009_b2.py``: ``d5a_run`` / ``d5a_check``).  Synthetic
tests of the statistic run everywhere; the real runs need the cached data (campaign-2 ion table and
the decision-0041 proton table) and are skipped without it unless ``IONMC_REQUIRE_DATA`` or
``IONMC_LV_TIER`` is 1.  The CI smoke (100 MeV, N = 1 000, k = 4) is not evidence; the full D5a
(3 energies x 2 arms x 20 000, k = 3) is LV tier.  Not a clinical claim."""

from __future__ import annotations

import importlib.util
import os
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "validation" / "scripts" / "nuclear"
LV = os.environ.get("IONMC_LV_TIER") == "1"
REQUIRED = "1" in (os.environ.get("IONMC_REQUIRE_DATA"), os.environ.get("IONMC_LV_TIER"))


def _load(name: str, path: Path) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


B = _load("v3009_b2", SCRIPTS / "v3009_b2.py")


def _res(energy: float, arm: str, unint: Any, exptau: Any, total: Any, r80: float = 100.0,
         **kw: Any) -> dict[str, Any]:  # fmt: skip
    u = np.asarray(unint, dtype=float)
    return {"energy_mev": energy, "arm": arm, "n": 100 * u.shape[0], "n_batches": u.shape[0],
            "pitch_mm": 2.0, "n_planes": u.shape[1], "r80_mm": r80, "unint": u,
            "exptau": np.asarray(exptau, dtype=float), "total": np.asarray(total, dtype=float),
            "tau_sum": np.zeros_like(u), "sp_track_above_250_mm": 1.0, **kw}  # fmt: skip


def _flat(n_planes: int, value: float, jitter: float, nb: int = 10) -> np.ndarray:
    rng = np.random.default_rng(5)
    return 100.0 * value + jitter * rng.standard_normal((nb, n_planes))


def test_d5a_plane_rounds_down() -> None:
    assert B.d5a_plane(100.0, 0.2, 2.0, 80) == 10  # 20 mm -> plane 10
    assert B.d5a_plane(101.0, 0.2, 2.0, 80) == 10  # 20.2 mm -> down
    assert B.d5a_plane(109.9, 0.2, 2.0, 80) == 10  # 21.98 mm -> down
    assert B.d5a_plane(110.0, 0.2, 2.0, 80) == 11
    assert B.d5a_plane(1e6, 0.95, 2.0, 80) == 79  # clipped
    assert B.d5a_plane(0.5, 0.2, 2.0, 80) == 0


def test_d5a_check_pass_fail_and_depths() -> None:
    npl = 100
    e = _flat(npl, 0.9, 0.2)
    tot = np.full((10, npl), 100.0)
    tau = _res(100.0, "tau", e, e, tot)
    nuc = _res(100.0, "nuclear", e + 0.1, e, tot)
    chk = B.d5a_check(tau, nuc)
    assert chk["pass"] and len(chk["points"]) == 5
    assert [p["plane"] for p in chk["points"]] == [10, 20, 30, 40, 47]
    nuc_bad = _res(100.0, "nuclear", e + 5.0, e, tot)  # 5 per 100 >> 3 SE (SE ~ 0.06)
    chk = B.d5a_check(tau, nuc_bad)
    assert not chk["pass"] and not chk["points_pass"]
    # a wide k passes it; the argument is honoured
    assert B.d5a_check(tau, nuc_bad, k=1000.0)["pass"]
    # the statistic uses the TAU arm's R80 (not the nuclear arm's)
    nuc2 = _res(100.0, "nuclear", e, e, tot, r80=50.0)
    assert B.d5a_check(tau, nuc2)["points"][0]["plane"] == 10
    with pytest.raises(ValueError):
        B.d5a_check(tau, _res(100.0, "nuclear", e[:5], e[:5], tot[:5]))


def test_d5a_check_300_guard_rows() -> None:
    npl = 100
    tot = np.zeros((10, npl))
    tot[:, 1:] = 100.0
    e = tot * 0.95
    tau = _res(300.0, "tau", e, np.where(tot > 0, tot, 0.0) * 0 + np.where(tot > 0, e, 0.0), tot)
    tau["exptau"] = tot.copy()  # tau = 0 at the first crossed plane: exptau == total
    tau["exptau"][:, 20:] *= 0.95
    nuc = _res(300.0, "nuclear", tau["exptau"].copy(), tau["exptau"], tot)
    nuc["unint"][:, 1] = tot[:, 1]
    chk = B.d5a_check(tau, nuc)
    assert chk["guard"]["first_crossed_plane"] == 1 and chk["guard_pass"] and chk["pass"]
    nuc0 = dict(nuc, sp_track_above_250_mm=0.0)  # no track above 250 MeV: guard row fails
    assert not B.d5a_check(tau, nuc0)["guard_pass"]
    tau_bad = dict(tau, tau_sum=np.ones((10, npl)))  # tau accumulated above 250 MeV
    assert not B.d5a_check(tau_bad, nuc)["guard_pass"]
    low = B.d5a_check(
        _res(200.0, "tau", e, tau["exptau"], tot), _res(200.0, "nuclear", e, tau["exptau"], tot)
    )
    assert "guard" not in low  # the guard rows apply only above 250 MeV


def test_d5a_all_with_a_fake_runner_and_seeds() -> None:
    seen: list[tuple[float, int, str]] = []
    npl = 60
    e = _flat(npl, 0.9, 0.2)
    e[:, 0] = 100.0  # tau = 0 on the first crossed plane (the 300 MeV guard row)
    tot = np.full((10, npl), 100.0)

    def fake(en: float, n: int, sd: int, arm: str, nb: int) -> dict[str, Any]:
        seen.append((en, sd, arm))
        return _res(en, arm, e, e, tot, sp_track_above_250_mm=1.0)

    out = B.d5a_all(1000, (100.0, 200.0, 300.0), 3.0, 10, runner=fake)
    assert out["status"] == "PASS"
    assert [(s[0], s[1]) for s in seen[::2]] == [(100.0, 30092500), (200.0, 30092501),
                                                 (300.0, 30092502)]  # fmt: skip
    assert all(seen[i][1] == seen[i + 1][1] for i in (0, 2, 4))  # both arms share the seed
    assert [s[2] for s in seen[:2]] == ["tau", "nuclear"]


def _have_data() -> bool:
    from ionmc.data import cache

    d = Path(cache.resolve_cache_dir(None)) / "derived"
    return all(
        (d / f"nuclear-ion-{t}.json").is_file() or any(d.glob(f"*{t[:8]}*")) for t in (B.TABLE_ID,)
    )  # the ion table; the 0041 table is read by the option


def _require_data() -> None:
    try:
        ok = _have_data()
    except Exception:  # noqa: BLE001 - an unresolvable cache is "no data"
        ok = False
    if not ok:
        if REQUIRED:
            pytest.fail("D5a: the campaign-2 ion table is not in the data cache")
        pytest.skip("campaign-2 ion table not in the data cache")


def test_d5a_smoke_100mev() -> None:
    """CI smoke: 100 MeV, N = 1 000, both arms, k = 4 (not evidence)."""
    _require_data()
    sd = B.seed(5, 0)
    tau = B.d5a_run(100.0, 1000, sd, "tau")
    nuc = B.d5a_run(100.0, 1000, sd, "nuclear")
    for r in (tau, nuc):  # the injection invariants (d5a_run itself refuses violations)
        assert r["forced_events"] == 1000 and r["birth_depth_max_mm"] < 2.0
        assert r["total"].shape[0] == 10 and r["total"].sum() > 0
        assert r["r80_mm"] > 0.0
    assert (tau["unint"] == tau["total"]).all()  # tau draws nothing
    assert tau["sp_interactions"] == 0 and nuc["sp_interactions"] > 0
    assert (nuc["total"] == tau["total"])[:, 0].all()
    chk = B.d5a_check(tau, nuc, k=B.D5A_K_SMOKE)
    assert chk["pass"], chk


@pytest.mark.skipif(not LV, reason="LV tier (IONMC_LV_TIER=1): the full frozen D5a")
def test_d5a_full() -> None:
    _require_data()
    out = B.d5a_all(B.D5A_N, B.D5A_ENERGIES, B.D5A_K)
    assert out["status"] == "PASS", [p["check"] for p in out["energies"]]
