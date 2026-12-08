<!-- Research note (agent-authored, 2026-12-08, read-only analysis; not a result record; not a clinical claim). Source of the A-7 justification; committed verbatim from the orchestrator scratchpad. -->

# CONS-5 attribution (V3-009 sealed evidence, ecdd6b85 / table ca653279). Read-only. Not a clinical claim.

Probe: event sampling only, no transport (scratchpad/v3-009/cons5_probe.py, cons5_chan.py; 1500 events per point; 2e4 channel draws).

## 1. partition_failure (bound 1e-4·N; 0047 §5, ENG; "events left unchanged")
- What increments it: `ion_events.py:236-247`. No real root of the A-6 light-piece closure (K < g_min) in all 17 momentum draws (redraw_max 16, frozen in the sidecar check at `ion_events.py:100-104`), counted at `reference.py:1195-1197`. Handling (`reference.py:1029-1033`): no products, no energy moved, the parent continues and its optical depth is resampled. In effect σ_eff is lowered at low E/A.
- Where it happens: low E/A, mostly on the 1H target. Failure fraction per event: C+H 0.0 at ≥200 MeV/u, 2.3 % at 100, 48 % at 50 and 99 % at 20 MeV/u; O+H 16 % at 100 and 55 % at 50; He+H 25 % at 50; C+O 60 % at 20 (the full disintegration 6p6n). Every case is 0 at ≥200 MeV/u. That is why every THIN unit (entrance energy) shows 0 and every thick unit ~1e-2. Low-energy beams are worst (O150 3.2 %, C200 2.4 %).
- Mechanism: the Fermi-momentum draws (σ0 = 94.6 MeV/c per piece) add internal kinetic energy that exceeds the available c.m. energy. lat-O (zero widths) drops from 1.8 % to 0.1 %, so ≥ 90 % of failures come from the draws and not from Q thresholds. A residual part is deterministic: below about 17 MeV/u no C+H channel is feasible even with zero momenta. Estimate: survival × Σ_H × ~1 mm ≈ several 1e-4/history (UNVERIFIED; next check: the ion_rows low-E handling in `src/ionmc/nuclear/ion_rows.py`).
- Fix options (the bound stays):
  (a) Build-time model threshold: exclude, like σ_dropped (S2c fix 3), every channel whose zero-momentum closure is infeasible at the lower bracketing node. Needs a new table id. Bias: slightly less attenuation in the last mm of range; the dose effect is small because those fragments would deposit locally anyway.
  (b) Runtime fallback after draw 17: scale all projectile-frame momenta by the largest λ∈[0,1) that is feasible (bisection, deterministic). Combined with (a), feasibility is guaranteed. Bias: narrower momentum spectra only for low-E/A events (~1 % of histories).
  (c) Raise redraw_max. This changes the sidecar (new table id) and is insufficient where the per-draw feasibility p is ≪ 0.1 (20–50 MeV/u). Not sufficient alone.
  (d) Resample the channel on failure. This shifts yields toward small ΔA near threshold and needs (a) anyway.
  All options need a prospective 0047 amendment.

## 2. fragment_above_domain (1e-4·N and 1e-4·initial; 0047 §6, ENG)
- `reference.py:1220-1224`: a product with T > `e_max_mev.min()` of its species table, i.e. above the `bethe-ionmc-v2` domain of 500 MeV/u (`stopping_models.py:256`). It is not the §14 window. Composition at 400 MeV/u: ~90 % protons, then d, α, rare Li.
- Cause: under A-6 the light pieces absorb the fragment's Goldhaber fluctuation. In the lab, ±1σ ≈ ±93 MeV goes to the participants, so T/A > 500 needs only ~1.3σ at 400 MeV/u but ~2.6σ at 300 MeV/u. That explains why it is ~0 at ≤300 MeV/u. zero_widths (lat-O) gives 0.
- Ordering: the premise "O ≫ C" is wrong; the data give C > O ≫ He. Reason: the table gives C+O (and He+O) 66 % (73 %) full disintegration (0,0) with about 4.1 free protons per event, while O+O has 0 %. Per event above domain: C+O 0.49, O+O 0.15, C+H 0.063, O+H 0.096. With a 2 cm slab this predicts THIN 0.034 vs 0.0297 sealed (C) and 0.0148 vs 0.0137 (O). The probe therefore reproduces the sealed counters quantitatively.
- Fix: extend the domain (a new immutable stopping id, e.g. v3 at 1–1000+ MeV/u for every species; Bethe without density effect is adequate to ~1 GeV/u, UNVERIFIED) and the nuclear grid beyond 500 MeV/u for Z ≥ 2 pieces (α/Li ~3e-3 per event). This means a new table id, new MCS/LET ranges and new evidence. A kinematic cap would be an artificial bias and is rejected.

## 3. generation_cap_overflow (≤1e-3; 0047 §6, ENG)
- `reference.py:1024-1026`, cap 3 (`reference.py:140`). Observed 0.07–2.3 % (O400 1.4 %, lat-O 2.3 %), He 0.
- Genealogy allows up to cap 6 (`rng/philox.py:159-179`; 32^gen, id < 2^30). Stack bound Σ Z ≤ Z_P is unchanged (§10). Path-bound terms scale with the cap (`transport/ion_path_terms.py:113`, size UNVERIFIED). Per-generation ratio is r ≈ 0.2–0.4 (estimate) → cap 4 gives ~0.3–0.7 % (fails), cap 5 is borderline, and cap 6 plausibly meets 1e-3 for O400. Verify with a forced-chain probe before choosing.

## 4. secondary_proton_above_250
No CONS-5 bound (`run.py:120-130`; 0047 §6 "counted, not refused"). It counts protons with 250 < T ≤ 500 MeV that are transported EM-only. Protons above 500 MeV are already in fragment_above_domain. 1.47/history in case4 comes from the C+O disintegration channel (3.6 per event). It reveals no domain gap of its own, but it does show the (0,0) dominance: a physics question for BUILD-Z/THIN and SR-1 M, not CONS-5.

## 5. He units
Physics, not unexercised counters. He has no above-domain pieces at ≤220 MeV/u and needs no cap overflow, but partition_failure is exercised (0.6–0.8 % thick). case11/thinctl-He pass only because the slab sees entrance energies. The rehearsal summaries (`.ionmc-cache/v3009-rehearsal/summary-*.json`, N = 60/200) already showed violations in 20 of 27 units. The S7 rehearsal Status entry (plan:1230-1244) does not mention them.

## 6. Campaign-2 recommendation (ranked)
1. Domain extension (stopping id + nuclear grid to ≥1 GeV/u). This is the largest violator and an unambiguous code/data gap.
2. Partition fix (a)+(b) as one prospective amendment, with an event-level CI row: failure 0 on a grid of 10–430 MeV/u × H/O.
3. Generation cap 5–6, after a chain probe. Update ion_path_terms.
4. Driver: fail closed on CONS-5 before sealing (the gap that let the units seal).
Risks: new table/stopping ids invalidate all ionmc evidence (~10 h host). TOPAS evidence is reusable if the bundles are unchanged. The fallbacks are model changes that need review and cannot be fitted to TOPAS. The (0,0) share may itself fail THIN/BUILD-Z.

## Provenance (re-run 2026-12-08, committed probes)

- **cons5_probe** (script at code SHA e91fe683): command `env IONMC_CACHE_DIR=.ionmc-cache/ionmc-data .venv/bin/python -B validation/plans/v3-009/probes/cons5_probe.py --n 1500 --out validation/plans/v3-009/probes/out/cons5_probe.json`; seed 12345 (default generator, 1500 events per point, 32 points); inputs: nuclear-ion table `ca653279b480d10806985603705784b31a602298be45d8557dd56238bbc74706`; log directory `/home/wahln/.local/share/ionmc-experiment/experiment-v3/telemetry/test-logs/20261208T041448Z-s8r1`; output `validation/plans/v3-009/probes/out/cons5_probe.json`, sha256 `94e502949a6fa3ece3c019821438bfa22a6961802b5edd53464682aa997bfa7b`. Re-run 2026-12-08 (tag s8r1): only the label of one JSON field changed (`protons_above_250_per_event` -> `protons_250_to_500_per_event`, because it counts 250 < T <= 500 MeV; T > 500 MeV is above-domain); the numbers are identical to the earlier output (sha256 `fba91e90841dd32718ef579a4ec2eafd47a60697e8f366247444506e7cd0e4ee`) except that renamed field's key.
- **cons5_chan** (script at code SHA e91fe683): command `env IONMC_CACHE_DIR=.ionmc-cache/ionmc-data .venv/bin/python -B validation/plans/v3-009/probes/cons5_chan.py --out validation/plans/v3-009/probes/out/cons5_chan.json`; seed 7 (default generator, 20000 channel draws per point, 18 points); inputs: nuclear-ion table `ca653279b480d10806985603705784b31a602298be45d8557dd56238bbc74706`; log directory `/home/wahln/.local/share/ionmc-experiment/experiment-v3/telemetry/test-logs/20261208T040244Z-s8q2`; output `validation/plans/v3-009/probes/out/cons5_chan.json`, sha256 `f0d8b410d6de14be7c6cb245e5c66d8b3c05a23156dc85b4037e114a7b24d969`.

The probe-derived numbers quoted in sections 1, 2 and 4 were reproduced by this run: failure fractions per event (C+H 0.0 at >=200 MeV/u, 0.023 at 100, 0.479 at 50, 0.994 at 20; O+H 0.157 at 100, 0.554 at 50; He+H 0.246 at 50; C+O 0.603 at 20), above-domain pieces per event at 400 MeV/u (C+O 0.493, O+O 0.150, C+H 0.063, O+H 0.096), full disintegration (C+O 0.658, He+O 0.735 at 220 and 0.733 at 200 MeV/u, O+O 0.0), 4.14 proton pieces per C+O event and 3.57 protons with 250 < T <= 500 MeV per C+O event. No difference from the text. Numbers of the note that come from the sealed summaries or from code reading (sealed counters, the THIN prediction, line references) are not probe outputs and were not checked here.
