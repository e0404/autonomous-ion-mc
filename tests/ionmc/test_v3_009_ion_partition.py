"""V3-009 S2b: NUCFRG2-type abrasion-ablation partition (TP-3533 equations transcribed).

QUAL-6 here is a REPRODUCIBILITY check of the committed attempt-3 record (the plan's QUAL-6
gate is a recorded FAIL, amendment A-2); it is not a pass gate.  AME2020-dependent tests skip
without the cache.

Not a clinical claim.
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc.data import ame as ame_mod
from ionmc.data import cache
from ionmc.nuclear import ion_partition as ip

REPO = Path(__file__).resolve().parents[2]
RESULTS = REPO / "validation/results/nuclear/v3-009"
PAIRS = [(3.0, 5.0), (4.6, 2.7), (3.0, 1.2)]  # (r_P, r_T) fm: T > P, P > T, P > T
SYSTEMS = [((6, 12), "C12"), ((8, 16), "O16"), ((2, 4), "He4")]
TARGETS = [(1, 1), (6, 12), (8, 16)]
ENERGIES = [100.0, 200.0, 400.0]


@pytest.fixture(scope="module")
def ame() -> dict[tuple[int, int], Any]:
    cdir = cache.resolve_cache_dir()
    try:
        path = cache.verify("ame2020-mass", cdir)
    except (FileNotFoundError, cache.IntegrityError):
        if os.environ.get("IONMC_REQUIRE_DATA") == "1":
            pytest.fail("IONMC_REQUIRE_DATA=1 but ame2020-mass is not cached")
        pytest.skip("AME2020 not in the cache")
    return ame_mod.load_ame2020(Path(path).read_text())


def test_a9_a12_and_a1_a7_continuity_at_case_boundaries() -> None:
    for r_p, r_t in PAIRS:
        if r_t > r_p:  # (A1)/(A2) vs (A7)/(A8) at r = r_T - r_P
            r = np.array([r_t - r_p])
            pp, ff = ip.pf_peripheral_t_gt_p(r_p, r_t, r)
            assert abs(pp[0] - (-1.0)) <= 1e-12 and abs(ff[0] - 1.0) <= 1e-12
            end = ip.pf_peripheral_t_gt_p(r_p, r_t, np.array([r_p + r_t]))
            assert abs(end[0][0]) <= 1e-12 and abs(end[1][0]) <= 1e-12
        else:  # (A9)/(A10) vs (A12)/(A13) at r = r_P - r_T
            r = np.array([r_p - r_t])
            p1, f1 = ip.pf_peripheral_p_ge_t(r_p, r_t, r)
            p2, f2 = ip.pf_central_p_gt_t(r_p, r_t, r)
            assert abs(p1[0] - p2[0]) <= 1e-12 and abs(f1[0] - f2[0]) <= 1e-12
            end = ip.pf_peripheral_p_ge_t(r_p, r_t, np.array([r_p + r_t]))
            assert abs(end[0][0]) <= 1e-12 and abs(end[1][0]) <= 1e-12


def test_delta_a_monotone_outside_the_destruction_region() -> None:
    # Region exempt: nodes with Delta A >= A_P - 0.5 (Delta A there is not monotone because the
    # f factor of eq.(16) is huge for light projectiles); beyond the last such node Delta A must
    # be non-increasing in r (eqs.(27)-(29)).
    for (zp, ap), _ in SYSTEMS:
        for zt, at in TARGETS:
            r_p = ip.hard_radius_fm(zp, ap, is_target=False)
            r_t = ip.hard_radius_fm(zt, at, is_target=True)
            for e in ENERGIES:
                r = np.linspace(abs(r_t - r_p), r_p + r_t, 4000)
                for ex_w in (1.0, 0.0):  # both branches of eq.(23)
                    _, da = ip.delta_a_curve(ap, r_p, r_t, e, np.maximum(r, 1e-9), ex_w)
                    big = np.nonzero(da >= ap - 0.5)[0]
                    tail = da[(int(big[-1]) + 1 if big.size else 0) :]
                    assert np.all(np.diff(tail) <= 1e-9 * max(1.0, tail.max(initial=0.0)))


def test_binding_order_and_particle_bound(ame: dict) -> None:
    order = ip.light_isotope_order(ame)
    assert order == [(1, 3), (2, 3), (1, 2)]  # t 8.48 > 3He 7.72 > d 2.22 MeV
    b = [ip.total_binding_mev(ame, *za) for za in order]
    assert b == sorted(b, reverse=True)
    assert not ip.particle_bound(2, 5, ame) and not ip.particle_bound(3, 5, ame)
    assert not ip.particle_bound(4, 8, ame)
    assert ip.particle_bound(2, 4, ame) and ip.particle_bound(6, 12, ame)
    assert ip.decay_to_bound(4, 8, ame) == (2, 4, (0, 0, 0, 0, 0, 1))
    assert ip.decay_to_bound(2, 5, ame) == (2, 4, (1, 0, 0, 0, 0, 0))
    assert ip.decay_to_bound(3, 5, ame) == (2, 4, (0, 1, 0, 0, 0, 0))
    assert ip.decay_to_bound(5, 9, ame) == (2, 4, (0, 1, 0, 0, 0, 1))


def test_conservation_sums_and_unbound_handling(ame: dict) -> None:
    t0 = time.perf_counter()
    for (zp, ap), _ in SYSTEMS:
        for zt, at in TARGETS:
            for e in ENERGIES:
                c = ip.nucfrg2_channels(zp, ap, zt, at, e, ame=ame)
                assert c.sigma_mb.min() > 0.0
                for i in range(len(c.sigma_mb)):
                    z_f, a_f = (int(x) for x in c.za[i])
                    assert abs(c.partition_w[i].sum() - 1.0) <= 1e-12
                    for j in range(2):
                        cnt = tuple(int(x) for x in c.partition_counts[i, j])
                        assert min(cnt) >= 0
                        ip.check_conservation(zp, ap, z_f, a_f, cnt)  # type: ignore[arg-type]
                    if (z_f, a_f) != (0, 0):
                        assert ip.particle_bound(z_f, a_f, ame)  # every reassigned sigma is bound
                        assert (z_f, a_f) not in ip.DROPPED_FRAGMENTS and a_f != 5
                assert abs(sum(c.dropped_by_da_mb.values()) - c.dropped_sigma_mb) <= 1e-9
                for k, s_da in c.sigma_da_mb.items():
                    if k == ap:
                        continue
                    sel = c.delta_a == k
                    if not sel.any():
                        continue
                    fac = float(c.rule_factor[sel][0])
                    total = float(c.sigma_mb[sel].sum()) + c.dropped_by_da_mb.get(k, 0.0)
                    assert abs(total - s_da * fac) <= 1e-12 * max(s_da * fac, 1e-300) * 10
                    # bound A = 8, 9 origins lost their fraction to the dropped record
                    a_f = ap - k
                    if a_f in (8, 9):
                        keep = {8: 0.1, 9: 0.5}[a_f]
                        bound_rows = c.sigma_mb[
                            sel
                            & np.array([ip.particle_bound(*za, ame) for za in c.origin_za.tolist()])
                        ]
                        assert (
                            c.dropped_by_da_mb.get(k, 0.0)
                            >= bound_rows.sum() * (1 - keep) / keep * 0.999
                        )
    assert time.perf_counter() - t0 <= 5.0


def _fresh_rows(ame: dict) -> list[dict]:
    sys.path.insert(0, str(RESULTS))
    try:
        import qual6_reproduce as q  # type: ignore[import-not-found]
    finally:
        sys.path.remove(str(RESULTS))
    return q.rows(ame)  # type: ignore[no-any-return]


def test_qual6_attempt3_record_reproducible(ame: dict) -> None:
    rec = json.loads((RESULTS / "qual6-attempt-3.json").read_text())
    fresh = _fresh_rows(ame)
    assert len(fresh) == len(rec["cases"]) == 12
    for a, b in zip(fresh, rec["cases"], strict=True):
        assert abs(a["ours_mb"] / b["ours_mb"] - 1.0) <= 1e-9
        assert a["quantity"] == b["quantity"] and a["printed_mb"] == b["printed_mb"]
    assert rec["n_pass"] == sum(x["pass_10pct"] for x in fresh)
    assert "FAIL" in rec["gate"]  # recorded outcome, amendment A-2: not a pass gate


def test_branchwise_eq23_differs_from_mean_ex_and_sums_close() -> None:
    zp, ap, zt, at, e = 6, 12, 6, 12, 250.0
    r_p = ip.hard_radius_fm(zp, ap, is_target=False)
    r_t = ip.hard_radius_fm(zt, at, is_target=True)
    e_i = e * ap * at / (ap + at)
    nodes = np.maximum(np.linspace(0.0, 2 * r_p, 6000), 1e-9)
    br1, br0, brm = (
        ip.branch_bins(zp, ap, zt, r_p, r_t, e, e_i, nodes, w) for w in (1.0, 0.0, 0.5)
    )
    for br in (br1, br0):  # each branch accounts for its whole sigma_abs (fm^2)
        tot = sum(br.sig.values()) + br.full + br.missed + br.below
        assert abs(tot - br.total) <= 1e-12 * br.total
    avg = {k: 0.5 * (br1.sig.get(k, 0.0) + br0.sig.get(k, 0.0)) for k in range(1, ap)}
    assert max(abs(avg[k] - brm.sig.get(k, 0.0)) for k in avg) > 1.0  # not the mean-E_x result


def test_channel_table_branches_average_identity(ame: dict) -> None:
    c = ip.nucfrg2_channels(6, 12, 6, 12, 250.0, ame=ame)
    ex, zero = c.sigma_da_branches_mb["ex"], c.sigma_da_branches_mb["zero"]
    for k, v in c.sigma_da_mb.items():
        assert abs(v - 0.5 * (ex.get(k, 0.0) + zero.get(k, 0.0))) <= 1e-12 * v
    for tot in c.branch_totals_mb.values():
        assert tot["abs"] > 0.0 and tot["below"] >= 0.0


def test_unitarity_factor_toy_table() -> None:
    za = np.array([[6, 11], [2, 4]], dtype=np.int64)
    counts = np.zeros((2, 2, 6), dtype=np.int64)
    counts[0, :, 0] = 1  # 11C + n -> 12
    counts[1, 0, 5] = 2  # 4He + 2 alpha -> 12
    counts[1, 1, 0] = 4  # 4He + 4 n -> 8
    w = np.array([[1.0, 0.0], [0.5, 0.5]])
    masses = ip.fragment_masses(za, counts, w)
    assert masses.tolist() == [12.0, 10.0]
    sigma = np.array([10.0, 30.0])
    # sigma_abs 40: N_R = 12 * 40 / (12*10 + 10*30)
    assert abs(ip.unitarity_factor(12, 40.0, sigma, masses) - 480.0 / 420.0) <= 1e-15
