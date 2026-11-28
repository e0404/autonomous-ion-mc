"""The ``inf7`` cases of plan v3-007 (step S8): beamlet sets and influence matrices, synthetic.

Not a clinical claim. ``seed = INF7_BASE + 100 * r + k`` is the only source of seeds here (plan
v3-007 section C, family ``inf7``; ``k <= 99``, ``r <= 49``). The r assignment is :data:`CASES`.
:func:`render` writes the configuration text of one case; the files in ``inf7/`` are its
``k = 0`` snapshots with the default parameters (a test keeps them equal to the generator), and
:func:`write_config` writes the text of any ``(r, k)`` with the optional overrides. The nuclear
table id of the cache (r = 7) and the spot file of r = 10 (the file form, written beside the
configuration with its sha256) are resolved by :func:`write_config`.
"""

from __future__ import annotations

import hashlib
import re
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

INF7_BASE = 20800000
INF7_R_MAX = 49
INF7_K_MAX = 99
HERE = Path(__file__).resolve().parent
TEMPLATES = HERE / "inf7"
SPOT_HEADER = (
    "x_mm,y_mm,z_mm,dx,dy,dz,kinetic_energy_mev,energy_sigma_mev,lateral_sigma_mm,"
    "n_histories,weight,label"
)

#: R-INF (plan section C): lateral positions and energies of the four beamlets
RINF_POS = ((-10.0, 0.0), (10.0, 0.0), (0.0, -10.0), (0.0, 10.0))
RINF_ENERGIES = (70.0, 90.0, 110.0, 130.0)
Beam = tuple[float, float, float, float, int]  # x, y, energy, lateral sigma, n_histories


@dataclass(frozen=True)
class Case:
    """One r of the family: geometry, source kind, defaults and what it is for."""

    r: int
    name: str
    backend: str
    precision: str
    notes: str
    projectile: str = "proton"
    box_z_mm: float = 200.0
    box_xy_mm: float = 60.0
    spacing_mm: float = 2.0
    n_batches: int = 10
    nj: int = 2000
    nuclear: bool = False
    spots_file: bool = False
    max_step_mm: float | None = None
    energy_sigma_mev: float = 0.5
    lateral_sigma_mm: float = 3.0


CASES: dict[int, Case] = {
    0: Case(0, "r0_rinf_python_f64", "python", "float64", "R-INF reference set, python float64"),
    1: Case(1, "r1_rinf_warp_cpu_f64", "warp-cpu", "float64", "R-INF on warp-cpu float64"),
    2: Case(2, "r2_rinf_warp_cpu_f32", "warp-cpu", "float32", "R-INF on warp-cpu float32"),
    3: Case(3, "r3_rinf_warp_cuda_f32", "warp-cuda", "float32", "R-INF on warp-cuda (HR)"),
    4: Case(
        4,
        "r4_unc2_warp_cpu_f32",
        "warp-cpu",
        "float32",
        "UNC-2 J = 16, k 0/1, pilot k 2",
        n_batches=20,
        nj=10000,
    ),  # fmt: skip
    5: Case(
        5,
        "r5_unc2_warp_cuda_f32",
        "warp-cuda",
        "float32",
        "UNC-2 on CUDA (HR)",
        n_batches=20,
        nj=10000,
    ),  # fmt: skip
    6: Case(
        6,
        "r6_unc3_warp_cpu_f32",
        "warp-cpu",
        "float32",
        "UNC-3 J = 4, 4 000 / 16 000",
        n_batches=20,
        nj=4000,
    ),  # fmt: skip
    7: Case(
        7,
        "r7_nuclear_python",
        "python",
        "float64",
        "nuclear python beamlets 150/200 MeV",
        box_z_mm=300.0,
        nj=200,
        nuclear=True,
    ),  # fmt: skip
    8: Case(
        8,
        "r8_carbon_warp_cpu",
        "warp-cpu",
        "float64",
        "carbon-12 beamlets on warp-cpu",
        projectile="carbon12",
        box_z_mm=40.0,
        box_xy_mm=20.0,
        nj=200,
        energy_sigma_mev=0.0,
        lateral_sigma_mm=1.0,
    ),  # fmt: skip
    9: Case(
        9,
        "r9_perf_warp_cuda_f32",
        "warp-cuda",
        "float32",
        "PERF-1/PERF-2 workload (HR)",
        box_z_mm=300.0,
        box_xy_mm=120.0,
        n_batches=20,
        nj=10000,
        max_step_mm=1.0,
    ),
    10: Case(
        10,
        "r10_cli_spot_file",
        "warp-cuda",
        "float32",
        "CLI-4 offline workflow, spot file",
        spots_file=True,
    ),  # fmt: skip
    11: Case(
        11, "r11_reproduction", "warp-cpu", "float32", "reproduction original (k = 0)", nj=500
    ),  # fmt: skip
}

#: r assignments of the family (plan section C), kept as text for the README and the tests
R_MEANING = {r: c.notes for r, c in CASES.items()}

#: mode -> (J, B, group_size) of the PERF runs, ``k = repeat * 10 + mode`` (plan section C)
PERF_MODES: dict[int, tuple[int, int, int | None]] = {
    0: (100, 20, None),  # PERF-1 grouped, G auto (also PERF-2 J = 100)
    1: (100, 20, 1),  # PERF-1 sequential, G = 1
    2: (100, 2, None),  # PERF-1 B = 2
    3: (100, 40, None),  # PERF-1 B = 40
    4: (100, 10, None),  # PERF-1 B = 10
    5: (1, 20, None),  # PERF-2 J = 1
    6: (10, 20, None),  # PERF-2 J = 10
}
PERF_REPEATS = 3


def seed_of(r: int, k: int) -> int:
    if not (0 <= r <= INF7_R_MAX and 0 <= k <= INF7_K_MAX):
        raise ValueError(f"inf7 index out of range: r={r}, k={k}")
    return INF7_BASE + 100 * r + k


def perf_k(repeat: int, mode: int) -> int:
    if not (0 <= repeat < PERF_REPEATS and mode in PERF_MODES):
        raise ValueError(f"no PERF run repeat={repeat} mode={mode}")
    return repeat * 10 + mode


def perf_decode(k: int) -> tuple[int, int]:
    repeat, mode = divmod(k, 10)
    perf_k(repeat, mode)
    return repeat, mode


def planned_draws() -> list[tuple[int, int]]:
    """Every ``(r, k)`` the evidence plan draws, each exactly once (a seed twin is a tag)."""
    out = [(r, 0) for r in (0, 1, 2, 3)]
    out += [(r, k) for r in (4, 5, 6) for k in (0, 1, 2)]
    out += [(7, 0), (8, 0), (10, 0), (11, 0)]
    out += [(9, perf_k(rep, m)) for rep in range(PERF_REPEATS) for m in PERF_MODES]
    return out


#: the one declared reuse of a seed: PAR-3 runs r = 3 k = 0 once more on warp-cpu (same seed)
SAME_SEED_TWINS = {(3, 0): "-cpu"}


def default_nj(r: int, k: int) -> int:
    if r == 6 and k == 1:
        return 16000  # UNC-3: four times the histories of k = 0 and of the pilot (k = 2)
    return CASES[r].nj


def beamlet_rows(r: int, nj: int, j: int | None = None) -> list[Beam]:
    """The beamlets of case ``r``; ``j`` selects an evenly spaced subset of the PERF layout."""
    c = CASES[r]
    es, sl = RINF_ENERGIES, c.lateral_sigma_mm
    if r in (0, 1, 2, 3, 10, 11):
        return [(x, y, e, sl, nj) for (x, y), e in zip(RINF_POS, es, strict=True)]
    if r in (4, 5):  # UNC-2: 4 energies x 4 positions
        return [(x, y, e, sl, nj) for e in es for (x, y) in RINF_POS]
    if r == 6:  # UNC-3: J = 4
        return [(x, y, e, sl, nj) for (x, y), e in zip(RINF_POS, es, strict=True)]
    if r == 7:
        return [(-8.0, 0.0, 150.0, sl, nj), (8.0, 0.0, 200.0, sl, nj)]
    if r == 8:
        return [(-3.0, 0.0, 1200.0, sl, nj), (3.0, 0.0, 1200.0, sl, nj)]
    # r == 9: 10 energies (70..160 MeV) x 10 lateral positions (5 x 2) = 100 beamlets
    full = [
        (x, y, e, sl, nj)
        for e in (70.0, 80.0, 90.0, 100.0, 110.0, 120.0, 130.0, 140.0, 150.0, 160.0)
        for y in (-20.0, 20.0)
        for x in (-40.0, -20.0, 0.0, 20.0, 40.0)
    ]
    n = j or 100
    if n not in (1, 10, 100):
        raise ValueError(f"PERF beamlet count {n}")
    return [full[i] for i in range(0, 100, 100 // n)]


def _beamlet_toml(rows: Sequence[Beam], c: Case) -> str:
    parts = []
    for x, y, e, sl, n in rows:
        parts.append(
            "[[source.beamlets]]\n"
            f"position_mm = [{x}, {y}, -5.0]\n"
            "direction = [0.0, 0.0, 1.0]\n"
            f"kinetic_energy_mev = {e}\n"
            f"energy_sigma_mev = {c.energy_sigma_mev}\n"
            f"lateral_sigma_mm = {sl}\n"
            f"n_histories = {n}\n"
        )
    return "\n".join(parts)


def spot_csv(rows: Sequence[Beam], c: Case) -> str:
    lines = [SPOT_HEADER]
    for i, (x, y, e, sl, n) in enumerate(rows):
        lines.append(f"{x},{y},-5.0,0.0,0.0,1.0,{e},{c.energy_sigma_mev},{sl},{n},,spot-{i}")
    return "\n".join(lines) + "\n"


def render(
    r: int,
    k: int = 0,
    *,
    nj: int | None = None,
    nb: int | None = None,
    group: int | None = None,
    j: int | None = None,
    backend: str | None = None,
    precision: str | None = None,
    table_id: str | None = None,
) -> str:
    """The configuration text of ``(r, k)``; ``nuclear`` cases carry ``@TABLE_ID@`` unless given;
    r = 9 takes J, B and G from the mode of ``k`` unless overridden."""
    c = CASES[r]
    n_batches, group_size, n_j = nb or c.n_batches, group, nj or default_nj(r, k)
    if r == 9:
        mj, mb, mg = PERF_MODES[perf_decode(k)[1]]
        j, n_batches = j or mj, nb or mb
        group_size = group if group is not None else mg
    rows = beamlet_rows(r, n_j, j)
    lo = -c.box_xy_mm / 2
    shape = [round(c.box_xy_mm / c.spacing_mm)] * 2 + [round(c.box_z_mm / c.spacing_mm)]
    head = [
        f"# inf7 case r = {r} ({c.notes}); k = 0 snapshot, not a clinical claim.",
        'schema = "ionmc.config"\nschema_version = "1.0"\n',
    ]
    if c.spots_file:
        sha = hashlib.sha256(spot_csv(rows, c).encode()).hexdigest()
        src = (
            f'[source]\ntype = "beamlets"\nprojectile = "{c.projectile}"\n'
            f'spots = {{ file = "spots.csv", sha256 = "{sha}" }}\n'
        )
    else:
        src = f'[source]\ntype = "beamlets"\nprojectile = "{c.projectile}"\n\n'
        src += _beamlet_toml(rows, c)
    phys = ["[physics]", f"nuclear = {str(c.nuclear).lower()}"]
    if c.nuclear:
        phys.append(f'nuclear_table_id = "{table_id or "@TABLE_ID@"}"')
    phys += [
        'stopping_model = "bethe-ionmc-v1"',
        f"multiple_scattering = {str(c.projectile == 'proton').lower()}",
    ]  # noqa: E501
    if c.max_step_mm is not None:
        phys.append(f"max_step_mm = {c.max_step_mm}")
    infl = ['[influence]\ngrid = "dose"\nthreshold_rel = 0.0\npersist_batches = true']
    if group_size is not None:
        infl.append(f"group_size = {group_size}")
    body = [
        src,
        f'[geometry]\ntype = "box"\nlower_mm = [{lo}, {lo}, 0.0]\n'
        f'size_mm = [{c.box_xy_mm}, {c.box_xy_mm}, {c.box_z_mm}]\nmaterial = "water"\n',
        f'[[scoring]]\nname = "dose"\norigin_mm = [{lo}, {lo}, 0.0]\n'
        f"spacing_mm = [{c.spacing_mm}, {c.spacing_mm}, {c.spacing_mm}]\n"
        f"shape = [{shape[0]}, {shape[1]}, {shape[2]}]\n",
        "\n".join(phys) + "\n",
        f'[run]\nbackend = "{backend or c.backend}"\nprecision = "{precision or c.precision}"\n'
        f"seed = {seed_of(r, k)}\nn_batches = {n_batches}\n",
        "\n".join(infl) + "\n",
    ]
    return "\n".join(head) + "\n" + "\n".join(body)


def template_path(r: int) -> Path:
    return TEMPLATES / f"{CASES[r].name}.toml"


def write_templates() -> list[Path]:
    """(Re)write the ``k = 0`` snapshots in ``inf7/`` (used once; a test keeps them current)."""
    out = []
    for r in sorted(CASES):
        p = template_path(r)
        p.write_text(render(r, 0), encoding="utf-8")
        out.append(p)
    return out


def nuclear_table_id(cache_dir: str | Path) -> str:
    """The id of a built, qualified nuclear table of ``cache_dir``; fails when there is none."""
    from ionmc.nuclear.tables import NuclearTable, NuclearTableError

    for p in sorted((Path(cache_dir) / "derived").glob("nuclear-proton-*.json")):
        tid = p.stem.removeprefix("nuclear-proton-")
        try:
            if "transport_path_bound_terms" in NuclearTable.load(Path(cache_dir), tid).info:
                return tid
        except NuclearTableError:
            continue
    raise RuntimeError("no built nuclear table in the cache")


def write_config(
    r: int,
    k: int,
    out_dir: str | Path,
    cache_dir: str | Path,
    *,
    name: str | None = None,
    backend: str | None = None,
    precision: str | None = None,
    nj: int | None = None,
    nb: int | None = None,
    group: int | None = None,
) -> Path:
    """Write ``out_dir/<name or r<r>k<k>>.toml`` (and ``spots.csv`` for r = 10); return the path."""
    if r not in CASES:
        raise ValueError(f"no inf7 case r = {r}")
    c = CASES[r]
    tid = nuclear_table_id(cache_dir) if c.nuclear else None
    text = render(r, k, nj=nj, nb=nb, group=group, backend=backend, precision=precision,
                  table_id=tid)  # fmt: skip
    if re.search(r"@[A-Z_]+@", text):
        raise ValueError("unresolved placeholder in the configuration text")
    d = Path(out_dir)
    d.mkdir(parents=True, exist_ok=True)
    if c.spots_file:
        (d / "spots.csv").write_text(spot_csv(beamlet_rows(r, nj or default_nj(r, k)), c),
                                     encoding="utf-8")  # fmt: skip
    dest = d / f"{name or f'r{r}k{k}'}.toml"
    dest.write_text(text, encoding="utf-8")
    return dest
