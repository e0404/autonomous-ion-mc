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
