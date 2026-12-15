# mypy: ignore-errors
# (Warp function sources use Warp types in annotations; see ionmc._wpfunc.)
"""Device-side lookups of the ion nuclear model (V3-009 B1 phase 2, plan A-8 row PAR-FN).

``IonNucData`` is the Warp struct of the packed device arrays of
``ionmc.transport.ion_nuclear_device`` (layouts in that module).  The ``@wp.func`` twins below
replicate, statement by statement and in float64, the Python reference lookups of
``ionmc.transport.reference._Reference``; they are the
building blocks of the phase-3 transport kernel (no kernel here).  Each docstring names its Python
twin.  All energies are MeV (total kinetic energy), lengths mm, cross sections cm2/g.

Twins
-----

``ion_sigma``       ``_Reference._sigma_ion`` (``Sigma_mass(E)`` of a species row, ``np.interp`` in
                    ln(E/A))
``ion_k0``          ``_Reference._ion_k0`` (grid cell of the majorant, -1 below the table floor)
``ion_majorant``    the inline majorant selection of ``_Reference._particle_inner``
                    (``sigma_hat_end`` if ``s_rg < s_el`` else ``sigma_hat_window`` at ``k0``)
``z1_rate``         the element sum of ``_Reference._m_step``
``m_step_tau``      the ``tau`` increment of ``_Reference._m_step``
``stopping_range``  ``_Reference._stopping_range`` (species-indexed row lookup)

Element cumulative rates are NOT packed or uploaded: the target element of an accepted candidate
is selected on the host (``ion_element_index`` in the phase-1 event function), a once-per-event
job whose cost is below 1 % of the run, and the device never needs the element.

``np.interp`` is replicated exactly as in numpy's ``arr_interp`` (compiled_base.c, numpy 2.x, no
precomputed slopes for a scalar abscissa): NaN abscissa returns the abscissa, ``x >= xp[-1]``
gives ``fp[-1]``, ``x < xp[0]`` gives ``fp[0]``, otherwise ``j`` with ``xp[j] <= x < xp[j+1]``,
``x == xp[j]`` gives ``fp[j]``, else ``slope (x - xp[j]) + fp[j]`` with ``slope`` a division and
the NaN fall-back of numpy.  The installed numpy version is recorded by the parity test.
Not a clinical claim.
"""

import warp as wp

from ionmc.physics.nuclear import make_nuclear
from ionmc.transport.funcs import make_transport_funcs

wp.set_module_options({"enable_backward": False})

_NU = make_nuclear(wp.float64)
_FD = make_transport_funcs(wp.float64)

_ZERO = wp.constant(wp.float64(0.0))
_TEN = wp.constant(wp.float64(10.0))
_NA = wp.constant(wp.float64(6.02214076e23))
_MB = wp.constant(wp.float64(1.0e-27))


@wp.struct
class IonNucData:
    """Packed device arrays of one ion + nuclear configuration (float64 / int32); field names are
    those of ``ionmc.transport.ion_nuclear_device.REAL_FIELDS`` and ``INT_FIELDS``."""

    # species slots (K)
    slot_of_sid: wp.array(dtype=wp.int32)
    sid_of_slot: wp.array(dtype=wp.int32)
    z: wp.array(dtype=wp.int32)
    a: wp.array(dtype=wp.int32)
    pdt: wp.array(dtype=wp.int32)
    has_rows: wp.array(dtype=wp.int32)
    map_ok: wp.array(dtype=wp.int32)
    n_e: wp.array(dtype=wp.int32)
    n_r: wp.array(dtype=wp.int32)
    tab_off: wp.array(dtype=wp.int32)
    nuc_off: wp.array(dtype=wp.int32)
    map_off: wp.array(dtype=wp.int32)
    n_mat_el: wp.array(dtype=wp.int32)
    mat_el_t: wp.array2d(dtype=wp.int32)
    zf: wp.array(dtype=wp.float64)
    mass: wp.array(dtype=wp.float64)
    e_cut: wp.array(dtype=wp.float64)
    e_table_max: wp.array(dtype=wp.float64)
    # concatenated transport tables (row = tab_off[k] + m)
    ln_s_mass: wp.array2d(dtype=wp.float64)
    r_mass: wp.array2d(dtype=wp.float64)
    f_mass: wp.array2d(dtype=wp.float64)
    d_f: wp.array2d(dtype=wp.float64)
    ln_e_of_r: wp.array2d(dtype=wp.float64)
    ln_e0: wp.array(dtype=wp.float64)
    inv_dln_e: wp.array(dtype=wp.float64)
    ln_r0: wp.array(dtype=wp.float64)
    inv_dln_r: wp.array(dtype=wp.float64)
    z_over_a: wp.array(dtype=wp.float64)
    inv_rho_xs: wp.array(dtype=wp.float64)
    # ion Sigma rows on the shared E/A grid (row = nuc_off[k] + m)
    grid_eu: wp.array(dtype=wp.float64)
    lg_eu: wp.array(dtype=wp.float64)
    sigma_mass: wp.array2d(dtype=wp.float64)
    sig_hat_window: wp.array2d(dtype=wp.float64)
    sig_hat_end: wp.array2d(dtype=wp.float64)
    # Z = 1 omitted-interaction rows (z1_sig row = pdt * n_el_tab + element)
    z1_g: wp.array(dtype=wp.float64)
    z1_lg: wp.array(dtype=wp.float64)
    z1_sig: wp.array2d(dtype=wp.float64)
    mat_el_w: wp.array2d(dtype=wp.float64)
    # exact-Omega mapping packs (row = map_off[k] + m)
    map_ion: wp.array2d(dtype=wp.float64)
    map_pro: wp.array2d(dtype=wp.float64)
    map_comp: wp.array2d(dtype=wp.float64)
    map_quad: wp.array(dtype=wp.float64)
    map_tab: wp.array2d(dtype=wp.float64)
    # scalars
    n_slots: int
    n_mat: int
    n_el_tab: int
    kappa_z1: wp.float64


@wp.func
def interp_row(
    x: wp.float64,
    xp: wp.array(dtype=wp.float64),
    fp: wp.array2d(dtype=wp.float64),
    row: int,
) -> wp.float64:
    """``np.interp(x, xp, fp[row])`` for a scalar ``x`` and a strictly increasing ``xp`` (see the
    module docstring for the replicated branches)."""
    n = xp.shape[0]
    res = wp.float64(fp[row, 0])
    if wp.isnan(x):
        res = x
    elif x >= xp[n - 1]:
        res = fp[row, n - 1]
    elif x < xp[0]:
        res = fp[row, 0]
    else:
        lo = int(0)  # noqa: UP018 (Warp needs a dynamic variable)
        hi = n - 1
        for _step in range(31):
            if hi - lo > 1:
                mid = (lo + hi) // 2
                if xp[mid] <= x:
                    lo = mid
                else:
                    hi = mid
        if xp[lo] == x:
            res = fp[row, lo]
        else:
            slope = (fp[row, lo + 1] - fp[row, lo]) / (xp[lo + 1] - xp[lo])
            res = slope * (x - xp[lo]) + fp[row, lo]
            if wp.isnan(res):
                res = slope * (x - xp[lo + 1]) + fp[row, lo + 1]
                if wp.isnan(res) and fp[row, lo] == fp[row, lo + 1]:
                    res = fp[row, lo]
    return res


@wp.func
def ion_sigma(d: IonNucData, k: int, m: int, e: wp.float64) -> wp.float64:
    """``Sigma_mass(E)`` [cm2/g] of slot ``k`` in material ``m``: Python twin
    ``_Reference._sigma_ion`` (reference.py, ``eu = e / a_cur``; 0 below the table floor, else
    ``np.interp(math.log(eu), ln g, sigma_mass_cm2_g)``)."""
    eu = e / wp.float64(d.a[k])
    res = wp.float64(_ZERO)
    if not (eu < d.grid_eu[0]):
        res = interp_row(wp.log(eu), d.lg_eu, d.sigma_mass, d.nuc_off[k] + m)
    return res


@wp.func
def ion_k0(d: IonNucData, k: int, e: wp.float64) -> int:
    """Grid cell of the majorant at energy ``e`` for slot ``k``: Python twin
    ``_Reference._ion_k0`` (-1 below the table floor, else the shared ``grid_locate`` of the
    float64 nuclear functions, ``ionmc.physics.nuclear``)."""
    eu = e / wp.float64(d.a[k])
    k0 = int(-1)  # noqa: UP018 (Warp needs a dynamic variable)
    if not (eu < d.grid_eu[0]):
        k0 = _NU.grid_locate(eu, d.grid_eu, d.grid_eu.shape[0])
    return k0


@wp.func
def ion_majorant(
    d: IonNucData, k: int, m: int, k0: int, s_rg: wp.float64, s_el: wp.float64
) -> wp.float64:
    """Majorant ``S^`` of a step: Python twin of the inline selection in
    ``_Reference._particle_inner`` (``majorant_row = sigma_hat_end if s_rg < s_el else
    sigma_hat_window``; ``s_hat = 0.0 if k0 < 0 else majorant_row[k0]``)."""
    s_hat = wp.float64(_ZERO)
    if k0 >= 0:
        row = d.nuc_off[k] + m
        if s_rg < s_el:
            s_hat = d.sig_hat_end[row, k0]
        else:
            s_hat = d.sig_hat_window[row, k0]
    return s_hat


@wp.func
def z1_rate(d: IonNucData, k: int, m: int, e_mid: wp.float64) -> wp.float64:
    """Element sum of the omitted-interaction rate of a Z = 1 slot ``k`` (proton, deuteron or
    triton) in material ``m``: Python twin ``_Reference._m_step`` (``eu`` clamped to the Z = 1
    grid, ``rate += w_over_a * max(z1_sigma_r(name, sym, eu), 0.0)`` over the elements of the
    material in order, ``z1_sigma_r`` = ``np.interp(np.log(eu), np.log(g), sigma_r_mb[s, t])``)."""
    eu = wp.min(wp.max(e_mid / wp.float64(d.a[k]), d.z1_g[0]), d.z1_g[d.z1_g.shape[0] - 1])
    x = wp.log(eu)
    rate = wp.float64(_ZERO)
    for j in range(d.n_mat_el[m]):
        t = d.mat_el_t[m, j]
        sig = interp_row(x, d.z1_lg, d.z1_sig, d.pdt[k] * d.n_el_tab + t)
        rate = rate + d.mat_el_w[m, j] * wp.max(sig, _ZERO)
    return rate


@wp.func
def m_step_tau(
    tau: wp.float64, rho: wp.float64, s_act: wp.float64, kappa: wp.float64, rate: wp.float64
) -> wp.float64:
    """Optical depth after one step of a Z = 1 track: Python twin of the last line of
    ``_Reference._m_step``, ``tau += rho * s_act / 10.0 * 6.02214076e23 * 1.0e-27 * kappa_z1 *
    rate`` (strictly left to right)."""
    return tau + rho * s_act / _TEN * _NA * _MB * kappa * rate


@wp.func
def z1_m_step(
    d: IonNucData,
    tau: wp.float64,
    k: int,
    m: int,
    rho: wp.float64,
    s_act: wp.float64,
    e_mid: wp.float64,
) -> wp.float64:
    """One step of the omitted-interaction optical depth of a Z = 1 track (``_m_step`` as a whole;
    ``rho`` [g/cm3], ``s_act`` [mm], ``e_mid`` [MeV])."""
    rate = z1_rate(d, k, m, e_mid)
    return m_step_tau(tau, rho, s_act, d.kappa_z1, rate)


@wp.func
def stopping_range(d: IonNucData, k: int, m: int, e: wp.float64) -> tuple[wp.float64, wp.float64]:
    """Mass stopping power [MeV cm2/g] and CSDA range [g/cm2] of slot ``k`` in material ``m`` at
    energy ``e``: Python twin ``_Reference._stopping_range`` with the species-indexed row
    ``tab_off[k] + m`` of the concatenated tables (``n = n_e[k]`` grid points)."""
    row = d.tab_off[k] + m
    idx_f = _FD.log_bin_index(e, d.ln_e0[row], d.inv_dln_e[row], d.n_e[k])
    i = idx_f[0]
    f = idx_f[1]
    s = _FD.interp_exp(d.ln_s_mass[row, i], d.ln_s_mass[row, i + 1], f)
    rng = _FD.range_in_bin(
        d.r_mass[row, i],
        d.f_mass[row, i],
        d.d_f[row, i],
        wp.float64(1.0) / d.inv_dln_e[row],
        f,
    )
    return s, rng
