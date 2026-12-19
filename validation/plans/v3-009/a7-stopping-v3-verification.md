<!-- Research note (agent-authored, 2026-12-08, read-only analysis; not a result record; not a clinical claim). Source of the A-7 justification; committed verbatim from the orchestrator scratchpad. -->

# A-7(i) `bethe-ionmc-v3` verification (read-only, 2026-12-08; not a clinical claim)

Script: `scratchpad/v3-009/a7_stop_check.py`.

**1. Density effect: holds, but the draft's "v3 omits δ for water" is WRONG.** v2 already evaluates δ
(`stopping.py:410`, `density_effect` `:223-233`: δ = 2 ln10 X − C̄ + a(X1−X)^m for X0 ≤ X < X1, X = ½log10(βγ)²);
water stores exactly the quoted parameters (`materials.py:167,181`).
δ = 0 below βγ = 10^0.24 = 1.738, i.e. 936.1 MeV/u. Computed δ(1000 MeV/u) = 0.0238 (p), 0.0266 (α), 0.0269 (C), 0.0270 (O);
ΔS/S = −1.20e-3 … −1.35e-3; 0 at 600 and 800. The v2 formula carries over unchanged, no bound needed for water.
Other §14 compositions have `sternheimer=None` (only water has parameters) → δ = 0, already a v2 limitation;
the crude estimate is δ ≈ 1.35 (X−X0) for low X0, i.e. up to ~2 % of S at 1 GeV/u if X0 ≈ 0. This is theory-only and goes in the limitations.

**2. Shell/Barkas/Bloch: holds.** These are closed forms with no 500 MeV/u edge. Shell: Bichsel polynomial in η^-2, only a lower limit η ≥ 0.13
(`:236-242`); C/Z = 2.3e-4 at 1 GeV/u. Bloch: the exact series −y²Σ1/(n(n²+y²)) (`:339-354`). Mott: 0.5παβq (`:421`).
Barkas: ARB F table (`:107-121`, `np.interp` at `:271`), which clamps to F(0.02) = 21.5 for the H target once W = 1.8/√X < 0.02.
This already happens at ≥ 305 MeV/u inside v2 (W_H = 0.0173 at 500 MeV/u, 0.0150 at 1000), and qL1 ≤ 5e-4 (≤ 5e-5 of L), so it is negligible.


**3. LS/Mott: holds with a bound of ≤ 1.1e-3.** (ΔL_LS(z,β) − Bloch − Mott)/L from `lindhard_sorensen.delta_l_ls`, 500→1000 MeV/u:
α 4.7e-5→4.3e-5, C 4.2e-4→3.9e-4, O 7.5e-4→6.9e-4. For protons the term is absent in v2 (no Mott for z = 1, `:420`): 9.6e-4→1.03e-3.
Same regime as inside v2; keeping the default convention (ls = "off") is consistent with v2.

**4. Tripathi: holds (with an ENG note); the grid must be extended for ALL species, including the Z = 1 grid.** The TP-3621 abstract says
"valid for the entire energy range from a few AMeV to a few AGeV" (NTRS 19970022375; there is no cached copy, and the docstring
`ion_xs.py:1-40` gives no range). The builder default is `e_max_per_u = 500.0` (`ion_build.py:69`), and that single
option bounds both `grid_e_per_u` (`:108`) and `z1_grid` (`:240`). `z1_sigma_r` raises above the grid end (`ion_tables.py:331-333`), so
p/d/t above 500 MeV/u also need the extension, not only Z ≥ 2. The grids are linspace in ln E (`ion_build.py:81-82`), so with n = 120/160 no
extension preserves the old nodes (spacing gives 141.08 / 177.7 nodes, non-integer). Every node therefore moves → a new table id.

**5. A-4 calibration: the planner's rule is already the frozen text.** §3 (`0047:144-146`): "f_k is energy-independent and applied at every
grid node (extrapolation beyond the data energies is declared)". A-4 (`0047:841-848`) only adds a lower fade (E_lo/2…E_lo), with no upper limit.
"Held constant" = the frozen rule, so it is not a new DECIDE. Q < 1 must be re-evaluated at the new nodes, and failing it reverts the projectile (QUAL-7 sidecar).

**6. Spec/chain: STOP-ID-3 "bitwise on 1–500" holds only pointwise, not for the tables.** `stopping.log_grid` (`stopping.py:535-543`)
uses n = ceil(200 log10(Emax/Emin)) + 1 on a linspace, giving 541 nodes (v2) vs 601 nodes (1000). Only 1 node is shared bitwise, so the S/range tables differ on
the v2 domain unless v3 defines a concatenated grid (v2 nodes + extension). The row must state which is compared. Also changed:
`spec_sha256` (new spec; the v2 hash is unchanged), `_BETHE_E_MAX` / schema data copy (`_result_schema_1_2.py:93-96`, a new id ⇒ schema
clarification), the default rule (`stopping_selection.py:110-113,598`), path terms (`nuclear/build.py:581-613`, `channels.py:880-896`
envelopes up to T_lab,max,s), the mapping pin/D3, and the S3a/EVT/CONS/QUAL records (two-step regeneration).

## Provenance (re-run 2026-12-08, committed probe)

- **a7_stop_check** (script at code SHA e91fe683): command `.venv/bin/python -B validation/plans/v3-009/probes/a7_stop_check.py --out validation/plans/v3-009/probes/out/a7_stop_check.json`; deterministic (no random numbers); inputs: the committed stopping module and the water material; no cache object; log directory `/home/wahln/.local/share/ionmc-experiment/experiment-v3/telemetry/test-logs/20261208T040259Z-s8q3`; output `validation/plans/v3-009/probes/out/a7_stop_check.json`, sha256 `84951501f529fc9630d9837f28fef12366db9d8f6864ee367b2048d262a87327`.

The numbers of sections 1-4 and 6 were reproduced by this run (X0 crossing 1.738 / 936.1 MeV/u, delta(1000 MeV/u) 0.0238 / 0.0266 / 0.0269 / 0.0270 and dS/S -1.20e-3 ... -1.35e-3, zero at 600 and 800; C/Z 2.3e-4 at 1 GeV/u; W_H 0.0173 and 0.0150; the LS terms (alpha 4.7e-5 -> 4.3e-5, C 4.2e-4 -> 3.9e-4, O 7.5e-4 -> 6.9e-4, p 9.6e-4 -> 1.03e-3); grid sizes 541 / 601 with 1 common node; 141.08 and 177.7 nodes). One small difference: section 2 states qL1 <= 5e-4 (<= 5e-5 of L), but the probe gives qL1 = 5.18e-4 for O-16 at 500 MeV/u (5.2e-5 of L); the other points are below 5e-4. The note's analysis is unchanged.
