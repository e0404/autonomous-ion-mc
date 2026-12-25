"""Platform-deterministic transport tables (CI run 47534624847, V3-009 S6b-1 fix 2).

numpy's SIMD log/exp kernels differ by ULPs across CPU dispatch (AVX-512 SVML vs scalar libm), so
the persisted table path evaluates every transcendental with scalar ``math``. These tests rebuild
the affected arrays with plain ``math`` loops and require bitwise equality, and guard the source
against a silent reintroduction of numpy transcendentals."""

from __future__ import annotations

import inspect
import math
import re
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from ionmc.materials import WATER
from ionmc.physics.projectiles import ALPHA, PROTON
from ionmc.physics.stopping import BetheStoppingSource
from ionmc.transport.tables import TransportTables

TABLES_PY = Path(__file__).resolve().parents[2] / "src/ionmc/transport/tables.py"


@pytest.mark.parametrize("model", [None, "bethe-ionmc-v3"], ids=["v1", "v3"])
@pytest.mark.parametrize("proj", [PROTON, ALPHA], ids=lambda p: p.name)
def test_table_arrays_match_scalar_math_bitwise(proj, model) -> None:  # type: ignore[no-untyped-def]
    from ionmc.physics.stopping_models import resolve  # noqa: PLC0415

    src = BetheStoppingSource() if model is None else resolve(model)  # v3: 602 nodes to 1000 MeV/u
    t = src.table(WATER, proj)
    kw = {} if proj is PROTON else {"projectile": proj}
    tt = TransportTables.from_stopping_tables(
        [t], water=src.table(WATER, PROTON if proj is PROTON else proj), **kw
    )
    ln = lambda a: np.array([math.log(float(v)) for v in np.ravel(a)]).reshape(np.shape(a))  # noqa: E731
    n_e = tt.ln_s_mass.shape[1]
    lo, hi = math.log(t.energy_per_u[0]), math.log(t.energy_per_u[-1])
    ref_s = np.interp(np.linspace(lo, hi, n_e), ln(t.energy_per_u), ln(t.s_el_mass))
    assert np.array_equal(tt.ln_s_mass[0], ref_s)
    assert np.array_equal(tt.ln_r_mass[0], ln(tt.r_mass[0]))
    w = src.table(WATER, proj)
    wlo, whi = math.log(w.energy_per_u[0]), math.log(w.energy_per_u[-1])
    assert tt.water_ln_s_mass is not None
    ref_w = np.interp(
        np.linspace(wlo, whi, tt.water_ln_s_mass.size), ln(w.energy_per_u), ln(w.s_el_mass)
    )
    assert np.array_equal(tt.water_ln_s_mass, ref_w)


def test_tables_source_has_no_numpy_transcendentals() -> None:
    """The persisted table path must not call numpy log/exp/expm1/log1p (nor log2/log10/power)."""
    code = "\n".join(line.split("#", 1)[0] for line in TABLES_PY.read_text().splitlines())
    assert not re.search(r"\bnp\.(log|exp|expm1|log1p|log2|log10|power|sqrt)\s*\(", code)
    assert "def _range_increments" not in code  # the shared stopping function is the single source


def test_range_increments_function_has_no_numpy_transcendentals() -> None:
    """``exact_loglog_range_increments`` (feeds the persisted r_mass) uses scalar libm only."""
    import inspect

    from ionmc.physics.stopping import exact_loglog_range_increments

    src = inspect.getsource(exact_loglog_range_increments)
    body = src.split('"""', 2)[2]  # drop the docstring
    code = "\n".join(line.split("#", 1)[0] for line in body.splitlines())
    assert not re.search(r"\bnp\.(log|exp|expm1|log1p|log2|log10|power|sqrt)\s*\(", code)
    assert "math.expm1" in code and "math.exp" in code


def test_exact_omega_pack_path_has_no_numpy_transcendentals() -> None:
    """``pack_path`` (persisted mapping packing) must route every transcendental through the
    scalar helpers of ``ionmc.transport.tables``: no numpy log/exp/log1p/expm1/power name."""
    from ionmc.physics import exact_omega as xo

    def names(code):  # type: ignore[no-untyped-def]
        out = set(code.co_names)
        for c in code.co_consts:
            if hasattr(c, "co_names"):
                out |= names(c)
        return out

    used = names(xo.pack_path.__code__)
    banned = {"exp", "log1p", "expm1", "power", "log2", "log10"}
    assert not used & banned, sorted(used & banned)
    assert {"_plog", "_pexp"} <= used
    # math.log on scalars is allowed; numpy's would be reached as ``np.log``
    code = inspect.getsource(xo.pack_path)
    code = "\n".join(line.split("#", 1)[0] for line in code.split('"""', 2)[2].splitlines())
    assert not re.search(r"\bnp\.(log|exp|expm1|log1p|log2|log10|power)\s*\(", code)


def test_exact_omega_mapping_construction_path_has_no_numpy_transcendentals() -> None:
    """Every function on the path from the packed paths to the hashed mapping rows (grid
    abscissae, root-solved q rows, bracket widths; ``IonMappingData.table_summary`` hashes them)
    evaluates transcendentals with scalar libm only (``math.*`` or the ``_plog``/``_pexp``
    helpers): no ``np.<log|exp|log1p|expm1|power|log2|log10|sqrt>`` attribute and no
    ``from numpy import`` of those names, nested code objects included."""
    import ast
    import textwrap

    from ionmc.physics import exact_omega as xo

    fns = (
        xo.pack_path,
        xo.pack_quadrature,
        xo.pack_composition,
        xo.pack_transport_row,
        xo.root_pv_equivalent_batch,
        xo.table_domain,
        xo._band_cells,
        xo._table_axes,
        xo._neighbour_max,
        xo._valid_cells,
        xo._no_estimate,
        xo.estimate_pv_eq_table,
        xo.build_pv_eq_table,
        xo._band_nodes,
        xo.pv_eq_table_coverage,
        xo.build_pv_eq_table_and_estimate,
    )
    banned = {"log", "exp", "log1p", "expm1", "power", "log2", "log10", "sqrt"}
    for fn in fns:
        tree = ast.parse(textwrap.dedent(inspect.getsource(fn)))
        for node in ast.walk(tree):
            if isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name):
                assert not (node.value.id in {"np", "numpy"} and node.attr in banned), (
                    fn.__name__,
                    node.attr,
                )
            if isinstance(node, ast.ImportFrom) and node.module == "numpy":
                assert not {a.name for a in node.names} & banned, fn.__name__
        # nested code objects: the AST walk above already covers nested defs
    # the rest of the module's numpy-transcendental sites (none may remain on the module path
    # below the Warp kernels, which are device code); the grid sites use the scalar helper
    src = inspect.getsource(xo.estimate_pv_eq_table) + inspect.getsource(xo._band_nodes)
    assert "_pexp(" in src


def test_bethe_source_path_has_no_numpy_transcendentals() -> None:
    """The source-to-transport path in stopping.py (grid, Bethe stopping power and every callee,
    range assembly) uses scalar libm and explicit-order sums: no numpy log/exp/log10/power and no
    numpy floating-point reduction. np.sqrt, squares and np.cumsum (sequential) are deterministic
    (IEEE correctly rounded / fixed order) and allowed."""
    import inspect

    from ionmc.physics import stopping as st

    pat = re.compile(
        r"\bnp\.(log|exp|log10|log1p|expm1|power|log2|geomspace|logspace|sum|mean|prod|dot|"
        r"einsum|add\.reduce)\s*\(|\.(sum|mean|prod)\(|\bnp\.maximum\([^)]*\)\s*\*\*"
    )
    fns = (
        st.log_grid,
        st.log_grid_v3,  # the bethe-ionmc-v3 grid (the v2 nodes + an extension): scalar libm only
        st.kinematics,
        st.density_effect,
        st._shell_c,
        st.shell_correction_over_z,
        st.barkas_term,
        st._barkas_b,
        st.bloch_term,
        st._pairwise_row_sum,
        st._pairwise_col_sum,
        st._scalar_map,
        st._plog,
        st._pexp,
        st._plog10,
        st._ppow,
        st.pierce_blann_charge,
        st.bethe_mass_stopping,
        st.build_table,
        st.BetheStoppingSource.table,
        st.exact_loglog_range_increments,
    )

    # structural: every stopping-module function called (by name, nested code objects included)
    # from an inspected function must itself be inspected, so a new helper cannot be missed
    def names(code):  # type: ignore[no-untyped-def]
        out = set(code.co_names)
        for c in code.co_consts:
            if hasattr(c, "co_names"):
                out |= names(c)
        return out

    inspected = {f.__name__ for f in fns}
    for fn in fns:
        callees = {
            n
            for n in names(fn.__code__)
            if callable(getattr(st, n, None))
            and getattr(getattr(st, n), "__module__", None) == st.__name__
            and inspect.isfunction(getattr(st, n))
        }
        assert callees <= inspected, (fn.__name__, sorted(callees - inspected))
    for fn in fns:
        src = inspect.getsource(fn)
        body = src.split('"""', 2)[2] if '"""' in src else src
        code = "\n".join(line.split("#", 1)[0] for line in body.splitlines())
        hits = [m.group(0) for m in pat.finditer(code)]
        assert not hits, (fn.__name__, hits)


def test_pairwise_row_sum_equals_numpy_sum_order() -> None:
    """The explicit pairwise order reproduces np.sum(axis=1) bitwise (production unchanged)."""
    from ionmc.physics.stopping import _pairwise_row_sum

    rng = np.random.default_rng(3)
    n = np.arange(1, 2001, dtype=np.float64)
    for rows in (1, 7, 256):
        t = 1.0 / (n * (n * n + rng.uniform(1e-3, 3.0, (rows, 1))))
        assert np.array_equal(_pairwise_row_sum(t), np.sum(t, axis=1))
    for width in (1, 5, 8, 9, 100, 128, 129, 1000):
        t = rng.uniform(0.0, 1.0, (4, width))
        assert np.array_equal(_pairwise_row_sum(t), np.sum(t, axis=1)), width


def _scalar_pairwise(a: list[float]) -> float:
    """numpy's pairwise summation order for a 1-D list, on Python floats (test reproduction of
    the PRODUCTION order, whose point here is dispatch invariance, not formula independence)."""

    def pw(lo: int, n: int) -> float:
        if n < 8:
            res = 0.0
            for i in range(n):
                res += a[lo + i]
            return res
        if n <= 128:
            r = a[lo : lo + 8]
            for i in range(8, n - (n % 8), 8):
                for j in range(8):
                    r[j] += a[lo + i + j]
            res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]))
            for i in range(n - (n % 8), n):
                res += a[lo + i]
            return res
        n2 = n // 2
        n2 -= n2 % 8
        return pw(lo, n2) + pw(lo + n2, n - n2)

    return pw(0, len(a))


def _scalar_bethe_s(e_per_u: float, proj: Any, mat: Any) -> float:
    """The Bethe mass stopping power of one energy with scalar ``math`` only (default options:
    shell, Barkas, Bloch, Mott, effective charge, ls off). The formula is written out here;
    constants and tabulated data come from the production spec. Operation ORDER follows the
    production evaluation (documented: bitwise equality is the point)."""
    import ionmc.physics.stopping as st

    e = e_per_u * proj.a
    gamma = 1.0 + e / proj.mass_mev
    bg2 = gamma * gamma - 1.0
    beta2 = bg2 / (gamma * gamma)
    ratio = st.ELECTRON_MASS_MEV / proj.mass_mev
    tmax = 2.0 * st.ELECTRON_MASS_MEV * bg2 / (1.0 + 2.0 * gamma * ratio + ratio * ratio)
    beta = math.sqrt(beta2)
    z = float(proj.z)
    q = z * (1.0 - math.exp(-125.0 * beta * z ** (-2.0 / 3.0))) if proj.z >= 2 else z
    i_mev = mat.mean_excitation_eV * 1e-6
    sp = mat.sternheimer
    delta = 0.0
    if sp is not None:
        x = 0.5 * math.log10(bg2)
        ln10 = math.log(10.0)
        if x >= sp.x1:
            delta = 2.0 * ln10 * x - sp.cbar
        elif x >= sp.x0:
            delta = 2.0 * ln10 * x - sp.cbar + sp.a * math.pow(max(sp.x1 - x, 0.0), sp.m)
    bracket = 0.5 * math.log(2.0 * st.ELECTRON_MASS_MEV * bg2 * tmax / i_mev**2) - beta2
    bracket = bracket - 0.5 * delta
    eta = max(math.sqrt(bg2), st.ETA_SHELL_MIN)
    shell = 0.0
    for el, w in mat._fractions:
        ef = w * el.Z / el.A_g_mol / mat.z_over_a
        t1 = (
            0.422377 * math.pow(eta, -2.0)
            + 0.0304043 * math.pow(eta, -4.0)
            - 0.00038106 * math.pow(eta, -6.0)
        )
        t2 = (
            3.858019 * math.pow(eta, -2.0)
            - 0.1667989 * math.pow(eta, -4.0)
            + 0.00157955 * math.pow(eta, -6.0)
        )
        c = t1 * 1e-6 * el.I_eV**2 + t2 * 1e-9 * el.I_eV**3
        shell += ef * c / el.Z
    bracket = bracket - shell
    total, n_atoms = 0.0, 0.0
    for el, w in mat._fractions:
        n_i = w / el.A_g_mol
        n_atoms += n_i
        xx = beta2 / (st.ALPHA_FS**2 * el.Z)
        wv = st._barkas_b(el.Z) / math.sqrt(xx)
        f = float(np.interp(wv, st._BARKAS_F[:, 0], st._BARKAS_F[:, 1]))
        if wv > st._W_MAX:
            f = f * (st._W_MAX / wv)
        total += n_i * f / (math.sqrt(el.Z * xx) * xx)
    bracket = bracket + 1.29 * q * total / n_atoms
    y2 = (q * st.ALPHA_FS) ** 2 / beta2
    terms = [1.0 / (float(k) * (float(k) * float(k) + y2)) for k in range(1, 2001)]
    ssum = _scalar_pairwise(terms) + 0.5 / (2000.5) ** 2
    bracket = bracket + (-y2 * ssum)
    if proj.z >= 2:
        bracket = bracket + 0.5 * math.pi * st.ALPHA_FS * beta * q
    return st.K_MEV_CM2_MOL * q**2 * mat.z_over_a / beta2 * bracket


def test_stopping_table_from_bethe_spec_matches_scalar_math_bitwise() -> None:
    """Independent scalar reconstruction from the Bethe spec: grid, the full mass stopping power
    (formula written out above, no call into the production evaluation) and the exact range, all
    with plain ``math``; bitwise equal to the production StoppingTable (proton and alpha, water)."""
    src = BetheStoppingSource()
    for proj in (PROTON, ALPHA):
        t = src.table(WATER, proj)
        n = t.energy_per_u.size
        lo, hi = math.log10(src.e_min_per_u), math.log10(src.e_max_per_u)
        grid = np.array([math.pow(10.0, float(v)) for v in np.linspace(lo, hi, n)])
        grid[0], grid[-1] = src.e_min_per_u, src.e_max_per_u
        assert np.array_equal(t.energy_per_u, grid)
        s = np.array([_scalar_bethe_s(float(v), proj, WATER) for v in grid])
        assert np.array_equal(t.s_el_mass, s)
        ln_e = np.array([math.log(float(v)) for v in grid])
        ln_s = np.array([math.log(float(v)) for v in s])
        f = math.log(float(proj.a)) + ln_e - ln_s
        h, d = np.diff(ln_e), np.diff(f)
        inc = np.empty(n - 1)
        for i in range(n - 1):
            ratio = (
                1.0 + d[i] * (0.5 + d[i] / 6.0) if abs(d[i]) < 1.0e-8 else math.expm1(d[i]) / d[i]
            )
            inc[i] = h[i] * math.exp(f[i]) * ratio
        r0 = proj.a * float(grid[0]) / float(s[0])
        assert np.array_equal(t.csda_range_g_cm2, r0 + np.concatenate(([0.0], np.cumsum(inc))))
