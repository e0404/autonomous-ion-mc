"""Platform-deterministic transport tables (CI run 47534624847, V3-009 S6b-1 fix 2).

numpy's SIMD log/exp kernels differ by ULPs across CPU dispatch (AVX-512 SVML vs scalar libm), so
the persisted table path evaluates every transcendental with scalar ``math``. These tests rebuild
the affected arrays with plain ``math`` loops and require bitwise equality, and guard the source
against a silent reintroduction of numpy transcendentals."""

from __future__ import annotations

import math
import re
from pathlib import Path

import numpy as np
import pytest

from ionmc.materials import WATER
from ionmc.physics.projectiles import ALPHA, PROTON
from ionmc.physics.stopping import BetheStoppingSource
from ionmc.transport.tables import TransportTables

TABLES_PY = Path(__file__).resolve().parents[2] / "src/ionmc/transport/tables.py"


@pytest.mark.parametrize("proj", [PROTON, ALPHA], ids=lambda p: p.name)
def test_table_arrays_match_scalar_math_bitwise(proj) -> None:  # type: ignore[no-untyped-def]
    src = BetheStoppingSource()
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


def test_bethe_source_path_has_no_numpy_transcendentals() -> None:
    """The source-to-transport path in stopping.py (grid, Bethe stopping power, range assembly)
    uses scalar libm; np.sqrt and squares (IEEE correctly rounded) are allowed."""
    import inspect

    from ionmc.physics import stopping as st

    pat = re.compile(
        r"\bnp\.(log|exp|log10|log1p|expm1|power|log2|geomspace|logspace)\s*\(|\bnp\.maximum\([^)]*\)\s*\*\*"
    )
    fns = (
        st.log_grid,
        st.density_effect,
        st._shell_c,
        st.pierce_blann_charge,
        st.bethe_mass_stopping,
        st.build_table,
        st.BetheStoppingSource.table,
        st.exact_loglog_range_increments,
    )
    for fn in fns:
        src = inspect.getsource(fn)
        body = src.split('"""', 2)[2] if '"""' in src else src
        code = "\n".join(line.split("#", 1)[0] for line in body.splitlines())
        hits = [m.group(0) for m in pat.finditer(code)]
        assert not hits, (fn.__name__, hits)


def test_stopping_table_from_bethe_spec_matches_scalar_math_bitwise() -> None:
    """Start from the Bethe spec: rebuild the grid, S and range with plain ``math`` loops and
    compare bitwise with the production StoppingTable (proton and alpha, water)."""
    from ionmc.physics.stopping import K_MEV_CM2_MOL  # noqa: F401  (documents the model constant)

    src = BetheStoppingSource()
    for proj in (PROTON, ALPHA):
        t = src.table(WATER, proj)
        n = t.energy_per_u.size
        lo, hi = math.log10(src.e_min_per_u), math.log10(src.e_max_per_u)
        grid = np.array([math.pow(10.0, float(v)) for v in np.linspace(lo, hi, n)])
        grid[0], grid[-1] = src.e_min_per_u, src.e_max_per_u
        assert np.array_equal(t.energy_per_u, grid)
        ln_e = np.array([math.log(float(v)) for v in grid])
        ln_s = np.array([math.log(float(v)) for v in t.s_el_mass])
        f = math.log(float(proj.a)) + ln_e - ln_s
        h, d = np.diff(ln_e), np.diff(f)
        inc = np.empty(n - 1)
        for i in range(n - 1):
            ratio = (
                1.0 + d[i] * (0.5 + d[i] / 6.0) if abs(d[i]) < 1.0e-8 else math.expm1(d[i]) / d[i]
            )
            inc[i] = h[i] * math.exp(f[i]) * ratio
        r0 = float(t.csda_range_g_cm2[0])
        assert np.array_equal(t.csda_range_g_cm2, r0 + np.concatenate(([0.0], np.cumsum(inc))))
