"""V3-009 A-13 campaign 3: ``v3009_c3.py`` subcommands ``seeds`` and ``predicates`` (synthetic).

Tables and the stopping table are synthetic (constant cross sections, hand-checkable); the
subcommands run on temporary directories; the repository's c3 records are never touched.
Not a clinical claim.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCRIPTS = ROOT / "validation" / "scripts" / "nuclear"
PLAN = ROOT / "validation" / "plans" / "v3-009-acceptance.md"


def _load(name: str, path: Path) -> Any:
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


C = _load("v3009_c3", SCRIPTS / "v3009_c3.py")

# --- synthetic tables ----------------------------------------------------------------------------
GRID = np.array([10.0, 100.0, 1000.0])
# per target (H, O): channel sigma [mb] of (Delta Z = 1, Delta Z = 2, Delta Z = 0)
SIG_H = [10.0, 20.0, 70.0]
SIG_O = [30.0, 40.0, 200.0]
ELEMENTS = ["H", "O"]
PROJS = [(2, 4), (6, 12), (8, 16)]


class Tab:
    """Minimal NuclearIonTable stand-in (arrays, projectiles, elements, table_id, info)."""

    def __init__(self, tid: str, arrays: dict[str, np.ndarray], candidate: bool = False) -> None:
        self.table_id, self.arrays = tid, arrays
        self.projectiles, self.elements = list(PROJS), list(ELEMENTS)
        self.info: dict[str, Any] = {"npz_sha256": "0" * 64}
        if candidate:
            self.info["a12_candidate"] = True
        self.npz_path = None


def _cdf(sig: np.ndarray) -> np.ndarray:
    tot = sig.sum(-1, keepdims=True)
    return np.cumsum(sig, -1) / np.where(tot > 0, tot, 1.0)


def make_arrays(g: np.ndarray = GRID) -> dict[str, np.ndarray]:
    """P=3 projectiles, T=2 (H, O), G nodes, C=3 channels, J=4 candidates.  Channel 0: residual
    Z_P-1 plus p, d (nu_1 = 3 for Z=1; nucleon weight A_F + 2 + 2); channel 1: residual Z_P-2;
    channel 2: Delta Z = 0 (the residual keeps Z_P)."""
    n_g = g.size
    sig = np.zeros((3, 2, n_g, 3))
    for t, s in enumerate((SIG_H, SIG_O)):
        sig[:, t, :, :] = np.array(s)
    za = np.zeros((3, 3, 2), dtype=np.int16)
    for p, (z, a) in enumerate(PROJS):
        za[p] = [(z - 1, a - 1), (z - 2, a - 2), (z, a - 1)]
    w = np.zeros((3, 2, n_g, 3, 4))
    w[..., 0] = 1.0
    cnt = np.zeros((3, 2, n_g, 3, 4, 6), dtype=np.int16)
    cnt[:, :, :, 0, 0, 1] = 2  # channel 0: 2 p
    cnt[:, :, :, 0, 0, 2] = 1  # channel 0: 1 d
    return {"grid_e_per_u": g.copy(), "chan_sigma_mb": sig, "chan_cdf": _cdf(sig), "chan_za": za,
            "part_w": w, "part_counts": cnt}  # fmt: skip


def k_arrays(base: dict[str, np.ndarray], scale: float = 0.8) -> dict[str, np.ndarray]:
    """K differs from B only in the 12C rows: Delta Z >= 1 channels x scale, Delta Z = 0 absorbs."""
    a = {k: v.copy() for k, v in base.items()}
    sig = a["chan_sigma_mb"]
    tot = sig[1].sum(-1)
    sig[1, :, :, 0:2] *= scale
    sig[1, :, :, 2] = tot - sig[1, :, :, 0:2].sum(-1)
    a["chan_cdf"] = _cdf(sig)
    return a


class Stop:
    """Linear range-energy stub: R = 0.1 E [g/cm2] (rho = 1: the CSDA range is E0 in cm)."""

    def range_at(self, e: Any) -> Any:
        return 0.1 * np.asarray(e, dtype=np.float64)

    def energy_from_range(self, r: Any) -> Any:
        return np.asarray(r, dtype=np.float64) / 0.1


def tables() -> tuple[Tab, Tab]:
    base = make_arrays()
    return Tab("b" * 64, base), Tab("c" * 64, k_arrays(base), candidate=True)


def n_t() -> np.ndarray:
    from ionmc.materials import ELEMENTS as EL
    from ionmc.materials import N_A, WATER

    return np.array([N_A * WATER.density_g_cm3 * WATER.mass_fractions[el] / EL[el].A_g_mol * 1e-3
                     for el in ELEMENTS])  # fmt: skip


def compute(tab_b: Tab, tab_k: Tab) -> dict[str, Any]:
    from ionmc.materials import WATER

    stops = {p: Stop() for p in ("He", "C", "O")}
    return C.compute_predicates(tab_b, tab_k, stops, WATER, C.check_tolerances())


def by_id(doc: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {c["id"]: c for c in doc["components"]}


def run_stub_predicates() -> dict[str, Any]:
    tb, tk = tables()
    return compute(tb, tk)


# --- 1. seed formula -----------------------------------------------------------------------------
UNIT_ROWS = {35: (1, 2, 3), 36: (2, 3), 37: (1, 2, 3), 38: (2, 3), 39: (1, 2, 3), 40: (1, 2, 3),
             41: (1, 2, 3), 42: (1, 2, 3), 43: (1, 2, 3), 44: (1, 2, 3)}  # fmt: skip


def test_frag9_seed_literals() -> None:
    ev = C.evidence_entries()
    want = [20900000 + 100 * r + 10 * (i - 1) + s for r, ii in UNIT_ROWS.items() for i in ii
            for s in (0, 1)]  # fmt: skip
    assert [e["seed"] for e in ev] == want and len(want) == 56
    assert want[0] == 20903500 and want[-1] == 20904421 and want[6] == 20903610
    assert {e["k"] for e in ev} == {0, 1, 10, 11, 20, 21}
    assert {e["r"] for e in ev} == set(range(35, 45)) and not {e["r"] for e in ev} & {
        45,
        46,
        47,
        48,
        49,
    }
    assert [e["n"] for e in ev if e["r"] == 39] == [10000] * 6  # clarification 2 (b)
    assert all(e["n"] == 5000 for e in ev if e["r"] in (40, 41, 42, 43, 44))
    assert all(e["status"] == "planned" and e["run_id"] is None for e in ev)
    assert [e["model"] for e in ev if e["r"] == 39] == ["M_B"] * 2 + ["M_K"] * 4
    assert {e["table_id"] for e in ev if e["model"] == "M_K"} == {C.CANDIDATE_TABLE_ID}
    assert len({e["unit"] for e in ev}) == 28


def test_rehearsal_and_topas_literals() -> None:
    rh = C.rehearsal_entries()
    assert [e["seed"] for e in rh] == list(range(20906000, 20906056))
    assert all(e["purpose"] == "rehearsal" and e["status"] == "planned" for e in rh)
    assert [e["unit"] for e in rh[:4]] == ["c3-case22-B"] * 2 + ["c3-case23-B"] * 2
    tp = C.topas_block()["entries"]
    assert [e["seed"] for e in tp] == [
        20907000 + 100 * p + c for c in range(22, 28) for p in range(4)
    ]
    assert tp[0]["seed"] == 20907022 and tp[1]["seed"] == 20907122 and len(tp) == 24
    assert tp[0]["bundle"] == "v3009c3-22-p0" and tp[-1]["kind"] == "thin"


# --- guard / seeds / refusals --------------------------------------------------------------------
LEDGER_FILES = list(C.LEDGER_SOURCES)


def fake_root(tmp: Path, extra: dict[str, list[dict[str, Any]]] | None = None,
              bundles: dict[str, list[str]] | None = None) -> Path:  # fmt: skip
    root = tmp / "root"
    for rel in LEDGER_FILES:
        p = root / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps({"entries": (extra or {}).get(rel, [])}), encoding="utf-8")
    for rel, _ in C.TOPAS_MANIFESTS:
        p = root / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        names = (bundles or {}).get(rel, [])
        p.write_text(json.dumps({"bundles": {n: {} for n in names}}), encoding="utf-8")
    return root


def seeds_env(monkeypatch: pytest.MonkeyPatch, root: Path) -> None:
    monkeypatch.setattr(C, "ROOT", root)
    monkeypatch.setattr(C, "git_status_entries", lambda: [])
    monkeypatch.setattr(
        C, "code_identity", lambda: {"code_sha": "a" * 40, "src_ionmc_tree": "b" * 40}
    )


def test_seeds_written_once(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    seeds_env(monkeypatch, fake_root(tmp_path))
    out = tmp_path / "c3"
    assert C.cmd_seeds(out, PLAN) == 0
    path = out / "seed-ledger-c3.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    assert doc["family"] == "frag9" and doc["base"] == 20900000 and len(doc["entries"]) == 112
    assert doc["rehearsal_base"] == 20906000 and doc["reserved_rows"] == [45, 46, 47, 48, 49]
    assert doc["a13_rule_text_sha256"] == C.a13_rule_text_sha256(PLAN)
    assert doc["guard"]["checked"] is True and doc["not_a_clinical_claim"] is True
    assert (
        doc["footer"] == "Not a clinical claim." and doc["topas"]["entries"][0]["seed"] == 20907022
    )
    assert C.ledger_validate_c3(doc) is None
    before = path.read_bytes()
    with pytest.raises(SystemExit) as exc:
        C.cmd_seeds(out, PLAN)
    assert exc.value.code == 2 and path.read_bytes() == before


def test_ledger_validate_rules(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    seeds_env(monkeypatch, fake_root(tmp_path))
    C.cmd_seeds(tmp_path / "c3", PLAN)
    doc = json.loads((tmp_path / "c3" / "seed-ledger-c3.json").read_text(encoding="utf-8"))
    doc["entries"][0] |= {"status": "consumed", "run_id": "RUN-1"}
    assert C.ledger_validate_c3(doc) is None
    doc["entries"][0]["run_id"] = ""
    assert "run_id" in str(C.ledger_validate_c3(doc))
    doc["entries"][0] |= {"status": "planned", "run_id": "RUN-1"}
    assert "run_id" in str(C.ledger_validate_c3(doc))
    doc["entries"][0] |= {"status": "weird", "run_id": None}
    assert "status" in str(C.ledger_validate_c3(doc))
    doc["entries"][0] |= {"status": "planned"}
    doc["entries"][3]["seed"] += 1
    assert "differ" in str(C.ledger_validate_c3(doc))
    assert "header" in str(C.ledger_validate_c3({"schema": 2}))


def _guard(root: Path, mutate: Any = None) -> None:
    ev, rh, tp = C.evidence_entries(), C.rehearsal_entries(), C.topas_block()["entries"]
    if mutate:
        mutate(ev, rh, tp)
    C.collision_guard(ev, rh, tp, root)


def test_guard_passes_on_clean_sources(tmp_path: Path) -> None:
    g = C.collision_guard(C.evidence_entries(), C.rehearsal_entries(),
                          C.topas_block()["entries"], fake_root(tmp_path))  # fmt: skip
    assert g["checked"] is True and len(g["sources"]) == 5 and len(g["topas_manifests"]) == 2


@pytest.mark.parametrize("src", range(5))
def test_guard_every_ledger_source(tmp_path: Path, src: int) -> None:
    for sd in (20903500, 20906000, 20907022):  # frag9, rehearsal and TOPAS seeds
        root = fake_root(tmp_path / f"{src}-{sd}", {LEDGER_FILES[src]: [{"seed": sd}]})
        with pytest.raises(SystemExit) as exc:
            _guard(root)
        assert exc.value.code == 2


def test_guard_other_hits(tmp_path: Path) -> None:
    root = fake_root(tmp_path / "a", {LEDGER_FILES[0]: [{"seed": 20900001, "r": 35, "k": 1}]})
    with pytest.raises(SystemExit):  # a row-35 entry in a committed ledger
        _guard(root)
    root = fake_root(tmp_path / "b", bundles={C.TOPAS_MANIFESTS[0][0]: ["v3009-22-p0"]})
    with pytest.raises(SystemExit):  # campaign-1 TOPAS bundle seed 20907022
        _guard(root)
    root = fake_root(tmp_path / "c", bundles={C.TOPAS_MANIFESTS[1][0]: ["v3009c2-22-p1"]})
    with pytest.raises(SystemExit):  # campaign-2 TOPAS bundle seed 20907122
        _guard(root)
    root = fake_root(tmp_path / "d")

    def to_b2diag(ev: list[Any], rh: list[Any], tp: list[Any]) -> None:
        ev[0]["seed"] = 30092100

    def dup(ev: list[Any], rh: list[Any], tp: list[Any]) -> None:
        rh[1]["seed"] = rh[0]["seed"]

    def topas_out(ev: list[Any], rh: list[Any], tp: list[Any]) -> None:
        tp[0]["seed"] = 20910000

    def frag_in_topas(ev: list[Any], rh: list[Any], tp: list[Any]) -> None:
        ev[0]["seed"] = 20907500

    def bad_row(ev: list[Any], rh: list[Any], tp: list[Any]) -> None:
        ev[0]["r"] = 45

    for mut in (to_b2diag, dup, topas_out, frag_in_topas, bad_row):
        with pytest.raises(SystemExit) as exc:
            _guard(root, mut)
        assert exc.value.code == 2
    root2 = fake_root(tmp_path / "e")
    (root2 / LEDGER_FILES[2]).unlink()
    with pytest.raises(SystemExit):
        _guard(root2)  # an unreadable source is a refusal


def test_guard_parses_and_hashes_one_read_of_each_source(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    root = fake_root(tmp_path)
    rels = [*C.LEDGER_SOURCES, *(rel for rel, _ in C.TOPAS_MANIFESTS)]
    want = {rel: hashlib.sha256((root / rel).read_bytes()).hexdigest() for rel in rels}
    watched = {root / rel for rel in rels}
    real = Path.read_bytes

    def read_bytes(self: Path) -> bytes:  # replaced after the first read
        data = real(self)
        if self in watched:
            self.write_text("not json")
        return data

    monkeypatch.setattr(Path, "read_bytes", read_bytes)
    g = C.collision_guard(
        C.evidence_entries(), C.rehearsal_entries(), C.topas_block()["entries"], root
    )
    got = {e["path"]: e["sha256"] for e in [*g["sources"], *g["topas_manifests"]]}
    assert got == want


def test_collision_refuses_before_write(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    seeds_env(monkeypatch, fake_root(tmp_path, {LEDGER_FILES[4]: [{"seed": 20904421}]}))
    with pytest.raises(SystemExit) as exc:
        C.cmd_seeds(tmp_path / "c3", PLAN)
    assert exc.value.code == 2 and not (tmp_path / "c3").exists()


def test_dirty_tree_rules(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    repo = tmp_path / "repo"
    (repo / C.C3_REL).mkdir(parents=True)
    (repo / "a.txt").write_text("a")
    env = ["-c", "user.email=t@t", "-c", "user.name=t"]
    subprocess.run(["git", "init", "-q"], cwd=repo, check=True)
    subprocess.run(["git", "add", "-A"], cwd=repo, check=True)
    subprocess.run(["git", *env, "commit", "-q", "-m", "x", "--allow-empty"], cwd=repo, check=True)
    monkeypatch.setattr(C, "ROOT", repo)
    C.require_clean_tree()
    (repo / C.C3_REL / "predicates.json").write_text("{}")  # tolerated
    (repo / C.C3_REL / "seed-ledger-c3.json").write_text("{}")
    C.require_clean_tree()
    (repo / "stray.txt").write_text("x")  # not tolerated
    with pytest.raises(SystemExit) as exc:
        C.require_clean_tree()
    assert exc.value.code == 2
    (repo / "stray.txt").unlink()
    (repo / C.C3_REL / "other.json").write_text("{}")
    with pytest.raises(SystemExit):
        C.require_clean_tree()
    monkeypatch.setattr(
        C,
        "git_status_entries",  # a rename must have both sides allowed
        lambda: [("R ", (f"{C.C3_REL}/predicates.json", "x.json"))],
    )
    with pytest.raises(SystemExit):
        C.require_clean_tree()
    monkeypatch.setattr(C, "git_status_entries", lambda: [(" M", ("src/ionmc/x.py",))])
    with pytest.raises(SystemExit):
        C.cmd_seeds(tmp_path / "out", PLAN)
    assert not (tmp_path / "out").exists()


def test_head_must_be_40_hex(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(C, "_git", lambda *a: "notasha\n")
    with pytest.raises(SystemExit) as exc:
        C.code_identity()
    assert exc.value.code == 2


# --- rule text hash ------------------------------------------------------------------------------
def test_rule_text_markers_and_hash() -> None:
    text = PLAN.read_text(encoding="utf-8")
    rt = C.a13_rule_text(text)
    assert rt.startswith(C.RULE_HEADER) and rt.endswith("\n")
    assert rt.splitlines()[-1].startswith(C.RULE_END) and "clarification 2" not in rt
    assert C.a13_rule_text_sha256(PLAN) == hashlib.sha256(rt.encode()).hexdigest()
    lines = text.splitlines()
    end = next(i for i, ln in enumerate(lines) if ln.startswith(C.RULE_END))
    start = next(i for i, ln in enumerate(lines) if ln.startswith(C.RULE_HEADER))
    changed = "\n".join([*lines[:end], lines[end].replace("claim.", "claim!"), *lines[end + 1 :]])
    assert C.a13_rule_text(changed) != rt  # one character inside the region changes the text
    after = "\n".join([*lines[: end + 1], "(c) later text", *lines[end + 1 :]])
    assert C.a13_rule_text(after) == rt  # text after the (c) line is outside the region
    for bad in ("\n".join([*lines, lines[start]]), "\n".join([*lines, lines[end]]),
                "\n".join(lines[:start] + lines[end:])):  # fmt: skip
        with pytest.raises(SystemExit):
            C.a13_rule_text(bad)


# --- 6. hand-checkable predicate arithmetic ------------------------------------------------------
def test_constant_sigma_hand_values() -> None:
    doc = compute(*tables())
    comp = by_id(doc)
    nt = n_t() * C.MB_MM2
    sig_cc_b = nt[0] * (SIG_H[0] + SIG_H[1]) + nt[1] * (SIG_O[0] + SIG_O[1])
    p1 = nt[0] * SIG_H[0] * 3 + nt[1] * SIG_O[0] * 3  # nu_1 = p + d counts (2 + 1) of channel 0
    p5 = nt[0] * SIG_H[0] + nt[1] * SIG_O[0]  # nu_5: the channel-0 residual (Z_F = 5)
    q = nt[0] * (SIG_H[0] * 15 + SIG_H[1] * 10) + nt[1] * (
        SIG_O[0] * 15 + SIG_O[1] * 10
    )  # A_F + p + 2 d
    q2 = nt[0] * (SIG_H[0] * 225 + SIG_H[1] * 100) + nt[1] * (SIG_O[0] * 225 + SIG_O[1] * 100)
    r80 = 350.0  # mm (stub: 10 E0 / 100 mm per g/cm2 -> R0 = 35 g/cm2)
    assert doc["cases"]["23"]["r80_csda_mm"] == pytest.approx(r80, rel=1e-12)
    x_star = 0.9 * r80
    att = comp["ATT-C"]
    assert att["m_B"] == pytest.approx(sig_cc_b, rel=1e-8)  # m_ATT = n sigma_cc exactly
    assert att["S_B"] == pytest.approx(math.exp(-sig_cc_b * x_star), rel=1e-8)
    for f in C.PLANES:
        x = f * r80
        for z, pz in ((1, p1), (5, p5)):
            want = pz / sig_cc_b * (1.0 - math.exp(-sig_cc_b * x))
            got = comp[f"BUILD-Z-C-z{z}-p{f}"]["m_B"]
            assert got == pytest.approx(want, rel=1e-8)
    # DIST: the limit R80 = 350 mm exceeds x_grid = 340 mm (E(x) reaches the grid minimum 10 MeV/u)
    d = comp["DIST-C"]
    x_g = 340.0
    assert d["truncated"] is True and d["x_max_mm"] == pytest.approx(x_g, rel=1e-12)
    assert d["m_B"] == pytest.approx(q / sig_cc_b * (1.0 - math.exp(-sig_cc_b * x_g)), rel=1e-8)
    assert d["e_min_grid_mev_u"] == 10.0 and comp["ATT-C"]["truncated"] is False
    assert comp["BUILD-Z-C-z1-p0.95"]["truncated"] is False  # 0.95 * 350 = 332.5 < 340
    # THIN = BUILD-Z at 20 mm (the same m for THIN, THIN-PA, THIN-PV)
    thin = p1 / sig_cc_b * (1.0 - math.exp(-sig_cc_b * 20.0))
    for fam in ("THIN", "THIN-PA", "THIN-PV"):
        assert comp[f"{fam}-C-z5"]["m_B"] == pytest.approx(
            p5 / sig_cc_b * (1 - math.exp(-sig_cc_b * 20)), rel=1e-8
        )
        assert comp[f"{fam}-C-z5"]["plane_mm"] == 20.0
    assert thin > 0.0 and "THIN-He-z1" in comp and "THIN-He-z0" not in comp  # He: Z = 1 only
    assert {k for k in comp if k.startswith("THIN-O-") and "PA" not in k and "PV" not in k} == {
        "THIN-O-z7",
        "THIN-O-z6",
    }
    # compound-Poisson SE: BUILD-Z (w = 1): SE1 = 1 / sqrt(N m); DIST: sqrt(sum w^2 lam) / sum w lam
    b = comp["BUILD-Z-C-z5-p0.5"]
    assert b["se_pred_single_B"] == pytest.approx(1.0 / math.sqrt(20000 * b["m_B"]), rel=1e-8)
    assert b["se_pred"] == pytest.approx(math.sqrt(2.0) * b["se_pred_single_B"], rel=1e-12)
    g = (1.0 - math.exp(-sig_cc_b * x_g)) / sig_cc_b
    assert d["se_pred_single_B"] == pytest.approx(
        math.sqrt(q2 * g) / (q * g) / math.sqrt(20000), rel=1e-7
    )
    assert doc["grid"]["convergence_max_rel"] <= 1e-6


def test_node_lerp_of_products() -> None:
    """Two nodes with differing sigma and nu: the integrand is lerp(sigma nu), not the product."""
    a = make_arrays(np.array([10.0, 1000.0]))
    a["chan_sigma_mb"][:, :, 1, :] *= 3.0  # sigma differs between the nodes
    a["chan_cdf"] = _cdf(a["chan_sigma_mb"])
    a["part_w"][:, :, 1, 0, 0] = 0.5  # nu of channel 0 halves at the upper node
    tab = Tab("b" * 64, a)
    q = C.Quant(tab, "C", n_t())

    class Mid:
        def energy(self, x: Any) -> Any:
            return np.full_like(np.asarray(x, dtype=np.float64), 100.0)  # w = 0.5 exactly

    sc = 0.5 * q.sigcc[:, 0] + 0.5 * q.sigcc[:, 1]
    sig_eff = float((q.n_t * sc).sum())
    f1, _ = q.moments("count", 5)
    sig0 = np.array([SIG_H[0], SIG_O[0]])
    assert np.allclose(f1[:, 0], sig0) and np.allclose(f1[:, 1], 1.5 * sig0)  # 3 sigma x nu 0.5
    p_mid = float((q.n_t * (0.5 * f1[:, 0] + 0.5 * f1[:, 1])).sum())  # lerp of the products
    p_prod = float((q.n_t * 0.5 * (sig0 + 3.0 * sig0) * 0.75).sum())  # product of the lerps
    assert p_mid != pytest.approx(p_prod, rel=1e-3)
    r = C.integrate(q, Mid(), 5.0, 2000, (f1, f1))  # type: ignore[arg-type]
    assert r["m"] == pytest.approx(p_mid / sig_eff * (1.0 - math.exp(-sig_eff * 5.0)), rel=1e-7)


# --- 8. monotonicity -----------------------------------------------------------------------------
def test_k_lowers_sigma_cc_and_attenuation() -> None:
    doc = compute(*tables())
    att = by_id(doc)["ATT-C"]
    assert att["S_K"] > att["S_B"] and att["m_K"] < att["m_B"] and att["predicted_sign"] == -1
    assert att["ratio"] < 1.0 and att["delta"] == pytest.approx(
        1.0 - att["m_K"] / att["m_B"], rel=1e-12
    )
    g = doc["cases"]["23"]["sigma_cc_water_ratio_K_over_B_grid"]
    assert g["max"] < 1.0 and g["min"] == pytest.approx(g["max"])


def test_att_c_sign_is_a_defect_stop_when_k_raises_sigma_cc() -> None:
    tb, tk = tables()
    tk.arrays = k_arrays(tb.arrays, scale=1.2)
    with pytest.raises(SystemExit) as exc:
        compute(tb, tk)
    assert exc.value.code == 2


# --- 9. He and O ---------------------------------------------------------------------------------
def test_he_and_o_exact_zero_and_labels() -> None:
    doc = compute(*tables())
    comps = doc["components"]
    he = [c for c in comps if c["proj"] == "He" and c["m_B"] is not None]
    o = [c for c in comps if c["proj"] == "O" and c["m_B"] is not None]
    assert he and o
    assert all(
        c["delta"] == 0.0 and c["m_K"] == c["m_B"] and c["predicted_sign"] == 0 for c in he + o
    )
    assert all(c["label"] == C.LABEL_HE and c["can_contradict_K"] is False for c in he)
    assert all(c["label"] == C.LABEL_O and c["can_contradict_K"] is True for c in o)
    assert not any(c["k_evidence_eligible"] for c in he + o)
    assert all(c["se_pred"] is not None for c in he + o)


def test_he_o_difference_is_a_defect_stop() -> None:
    for proj_ix in (0, 2):  # a K table whose He or O rows differ from B
        tb, tk = tables()
        tk.arrays["chan_sigma_mb"][proj_ix, 0, :, 0] *= 1.0001
        tk.arrays["chan_cdf"] = _cdf(tk.arrays["chan_sigma_mb"])
        with pytest.raises(SystemExit) as exc:
            compute(tb, tk)
        assert exc.value.code == 2


# --- 10. rule ------------------------------------------------------------------------------------
def test_threshold_and_discriminating_branches() -> None:
    tols = C.check_tolerances()
    # BUILD-Z tolerance switch at Z = 3, DIST dist_rel only, THIN, ATT; both TOL sets
    assert (
        C.tolerance(tols, "BUILD-Z", "C", 2) == 0.25
        and C.tolerance(tols, "BUILD-Z", "C", 3) == 0.40
    )
    assert (
        C.tolerance(tols, "BUILD-Z", "O", 2) == 0.40
        and C.tolerance(tols, "BUILD-Z", "O", 5) == 0.50
    )
    assert (
        C.tolerance(tols, "DIST", "C", None) == 0.20
        and C.tolerance(tols, "DIST", "O", None) == 0.30
    )
    assert (
        C.tolerance(tols, "THIN-PV", "C", 5) == 0.35 and C.tolerance(tols, "THIN", "O", 6) == 0.50
    )
    assert C.tolerance(tols, "ATT", "C", 6) == 0.06
    # branch tol/2 dominates (tol 0.25: 0.125 > 3 * 0.01) and branch 3 SE dominates
    label, thr = C.judge("C", "BUILD-Z", 0.13, 0.01, 0.25)
    assert thr == pytest.approx(0.125) and label == C.LABEL_DISC
    label, thr = C.judge("C", "BUILD-Z", 0.12, 0.01, 0.25)
    assert label == C.LABEL_BELOW
    label, thr = C.judge("C", "BUILD-Z", 0.12, 0.05, 0.25)
    assert thr == pytest.approx(0.15) and label == C.LABEL_BELOW
    assert C.judge("C", "BUILD-Z", 0.16, 0.05, 0.25)[0] == C.LABEL_DISC
    se = math.sqrt(2.0) / math.sqrt(20000 * 4.0)  # SE_pred = sqrt(2) / sqrt(N m_B)
    assert C.judge("C", "BUILD-Z", 0.1, se, 0.25)[1] == pytest.approx(max(0.125, 3 * se))
    assert C.judge("He", "ATT", 0.0, 0.1, 0.06) == (C.LABEL_HE, None)
    assert C.judge("O", "ATT", 0.0, 0.1, 0.06) == (C.LABEL_O, None)
    for c in compute(*tables())["components"]:  # the recorded threshold follows the rule
        if c["proj"] == "C" and c["m_B"] is not None:
            assert c["threshold"] == pytest.approx(
                max(c["tol"] / 2.0, 3.0 * c["se_pred"]), rel=1e-12
            )
            assert (c["label"] == C.LABEL_DISC) == (c["delta"] >= c["threshold"])
            assert c["k_evidence_eligible"] == (c["label"] == C.LABEL_DISC)


def test_att_statistics_use_the_grader_b5_formula() -> None:
    att = by_id(compute(*tables()))["ATT-C"]
    se_b = C.GRADE.att_se_rel(att["S_B"], 20000)
    se_k = C.GRADE.att_se_rel(att["S_K"], 20000)
    assert att["se_pred"] == pytest.approx(math.hypot(se_b, se_k), rel=1e-12)
    assert att["tol"] == 0.06 and att["tolerance_set"] == "calibrated"


# --- 11. non-predictor rows ----------------------------------------------------------------------
def test_lat_frag_and_tdfulln_have_no_predictor() -> None:
    comp = by_id(compute(*tables()))
    for fam in ("LAT-FRAG", "TD-FULL-N"):
        for proj in ("He", "C", "O"):
            c = comp[f"{fam}-{proj}"]
            assert c["label"] == C.LABEL_NOPRED and c["m_B"] is None and c["m_K"] is None
            assert c["delta"] is None and c["predicted_sign"] is None
            assert c["k_evidence_eligible"] is False


# --- 12. refusals --------------------------------------------------------------------------------
def test_off_grid_energy_refused() -> None:
    tb, tk = tables()
    for t in (tb, tk):
        t.arrays = make_arrays(np.array([400.0, 800.0, 1000.0]))  # E0 = 200 / 350 below the grid
    with pytest.raises(SystemExit) as exc:
        compute(tb, tk)
    assert exc.value.code == 2


def test_check_table_refusals() -> None:
    tb, tk = tables()
    assert C.check_table(tb, "b" * 64, False)["table_id"] == "b" * 64
    rec = C.check_table(tk, "c" * 64, True)
    assert rec["a12_candidate"] is True and rec["k1_status"] == "UNVALIDATED"
    with pytest.raises(SystemExit):
        C.check_table(tb, "x" * 64, False)  # wrong id
    tk.info.pop("a12_candidate")
    with pytest.raises(SystemExit):
        C.check_table(tk, "c" * 64, True)  # missing candidate flag
    with pytest.raises(SystemExit):
        C.check_table(tb, "b" * 64, True)  # B must not be a candidate nor lack the flag


def test_tolerance_mismatch_refused() -> None:
    class G:
        TOL = {k: dict(v) for k, v in C.GRADE.TOL.items()}
        TOL_SET = dict(C.GRADE.TOL_SET)
        ATT_MU_REL = C.GRADE.ATT_MU_REL
        att_se_rel = staticmethod(C.GRADE.att_se_rel)

    assert C.check_tolerances(G)["ATT_MU_REL"] == 0.06
    G.TOL["calibrated"]["thin"] = 0.30
    with pytest.raises(SystemExit) as exc:
        C.check_tolerances(G)
    assert exc.value.code == 2
    G.TOL["calibrated"]["thin"] = 0.35
    G.ATT_MU_REL = 0.07
    with pytest.raises(SystemExit):
        C.check_tolerances(G)
    G.ATT_MU_REL = 0.06
    G.TOL_SET["O"] = "calibrated"
    with pytest.raises(SystemExit):
        C.check_tolerances(G)
    G.TOL_SET["O"] = "uncalibrated"
    G.att_se_rel = staticmethod(lambda s, n: 1.0)
    with pytest.raises(SystemExit):
        C.check_tolerances(G)


def test_chan_cdf_inconsistency_refused() -> None:
    tb, tk = tables()
    tb.arrays["chan_cdf"] = tb.arrays["chan_cdf"] * 0.5
    with pytest.raises(SystemExit):
        compute(tb, tk)


def pred_env(monkeypatch: pytest.MonkeyPatch, tmp: Path) -> Path:
    from ionmc.materials import WATER

    seeds_env(monkeypatch, fake_root(tmp))

    def boom() -> Any:
        raise AssertionError("tables loaded although the output exists")

    monkeypatch.setattr(C, "load_tables", tables)
    monkeypatch.setattr(C, "load_stopping", lambda: ({p: Stop() for p in C.PROJ}, WATER,
                        {"model": C.STOPPING_ID, "spec_sha256": "s" * 64}))  # fmt: skip

    def fake_check(t: Any, i: str, c: bool) -> dict[str, Any]:
        return {"table_id": i, "npz_sha256": "0" * 64, "npz_file_sha256": None,
                **({"a12_candidate": True} if c else {})}  # fmt: skip

    monkeypatch.setattr(C, "check_table", fake_check)
    return tmp / "c3"


def test_predicates_written_once_and_schema(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    out = pred_env(monkeypatch, tmp_path)
    assert C.cmd_predicates(out, PLAN) == 0
    path = out / "predicates.json"
    raw = path.read_bytes()
    doc = json.loads(raw)
    assert doc["schema"] == C.SCHEMA_PRED and doc["not_a_clinical_claim"] is True
    assert doc["footer"] == "Not a clinical claim." and doc["dirty"] is False
    assert doc["a13_rule_text_sha256"] == C.a13_rule_text_sha256(PLAN)
    assert doc["code_sha"] == "a" * 40 and doc["tables"]["K"]["a12_candidate"] is True
    assert doc["tolerances"]["ATT_MU_REL"] == 0.06 and len(doc["tolerances"]["grader_sha256"]) == 64
    assert doc["water"]["density_g_cm3"] == 1.0 and doc["n_frozen"] == {
        "depth": 20000,
        "thin": 20000,
    }

    def walk(o: Any) -> None:  # no key named ``source`` anywhere
        if isinstance(o, dict):
            assert "source" not in o
            [walk(v) for v in o.values()]
        elif isinstance(o, list):
            [walk(v) for v in o]

    walk(doc)
    assert raw.endswith(b"\n") and b"NaN" not in raw
    with pytest.raises(SystemExit) as exc:  # written once: an existing file is a refusal
        C.cmd_predicates(out, PLAN)
    assert exc.value.code == 2 and path.read_bytes() == raw


def test_predicates_existing_file_refused_before_any_load(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    out = pred_env(monkeypatch, tmp_path)
    out.mkdir()
    (out / "predicates.json").write_text("{}")

    def boom() -> Any:
        raise AssertionError("loaded")

    monkeypatch.setattr(C, "load_tables", boom)
    with pytest.raises(SystemExit) as exc:
        C.cmd_predicates(out, PLAN)
    assert exc.value.code == 2


def test_cli_refuses_a_noncanonical_out(tmp_path: Path) -> None:
    with pytest.raises(SystemExit) as exc:
        C.main(["seeds", "--out", str(tmp_path)])
    assert exc.value.code == 2


# --- 14. hygiene ---------------------------------------------------------------------------------
def test_no_transport_or_simulation_import() -> None:
    tree = ast.parse((SCRIPTS / "v3009_c3.py").read_text(encoding="utf-8"))
    names = []
    for n in ast.walk(tree):
        if isinstance(n, ast.Import):
            names += [a.name for a in n.names]
        elif isinstance(n, ast.ImportFrom):
            names.append(n.module or "")
    assert not [m for m in names if m.startswith(("warp", "ionmc.transport", "ionmc.simulation"))]
    code = (
        "import sys, importlib.util\n"
        f"sys.path.insert(0, {str(HERE)!r})\n"
        "spec = importlib.util.spec_from_file_location('t', "
        f"{str(Path(__file__))!r})\n"
        "m = importlib.util.module_from_spec(spec); sys.modules['t'] = m\n"
        "spec.loader.exec_module(m)\n"
        "m.run_stub_predicates()\n"
        "pre = ('ionmc.simulation', 'ionmc.transport.reference')\n"
        "bad = [k for k in sys.modules if k.startswith(pre)]\n"
        "print('BAD', bad)\n"
    )
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, cwd=ROOT)
    assert r.returncode == 0, r.stderr[-2000:]
    assert r.stdout.strip().endswith("BAD []")


# --- 15. frozen files unchanged ------------------------------------------------------------------
def test_frozen_files_unchanged_by_both_subcommands(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    watched = [
        SCRIPTS / n for n in ("v3009_driver.py", "v3009_b1.py", "v3009_b2.py", "v3009_grade.py")
    ]
    watched += sorted((ROOT / "validation/results/nuclear/v3-009/b1").glob("*.json"))
    watched += sorted((ROOT / "validation/results/nuclear/v3-009/b2").glob("*.json"))

    def digest() -> list[str]:
        return [hashlib.sha256(p.read_bytes()).hexdigest() for p in watched]

    before = digest()
    out = pred_env(monkeypatch, tmp_path)
    assert C.cmd_seeds(out, PLAN) == 0 and C.cmd_predicates(out, PLAN) == 0
    assert digest() == before
