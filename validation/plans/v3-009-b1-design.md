# V3-009 Phase B1 design note: Warp CPU ion nuclear backend (amendment A-8)

Status: design note frozen with amendment A-8 (2026-12-15), before any Phase-B1 code. Companion to
`validation/plans/v3-009-acceptance.md` (amendment A-8, rows PY-REF, PAR-FN, PAR-HIST, PAR-STAT, PERF, CAP-B1) and
decision 0047 (A-8). The numbers in section 2 are sandbox scratch measurements at one repeat, not evidence; the
gating measurement is the host run of row PERF. Where this note and the plan differ, the plan governs.

## 1. Purpose and operator directive

The operator answered IR-20261215-104439-4BBA08 with Option B: PR #97 stays unmerged, every campaign-1/2 record
stands, and development continues on this branch. Warp CPU acceleration of nuclear transport comes before any
further validation campaign; backend parity is qualified separately from the physics; the Python reference stays
the correctness baseline; the V3-005B architecture may be reused without integrating PR #82; GPU nuclear transport is
deferred. This note fixes how phase B1 does that for the decision-0047 ion model (4He/12C/16O primaries with their
fragments and Z = 1 secondaries EM-only) on `warp-cpu` at float64. The decision-0041 proton-primary nuclear model on
Warp is not part of B1.

## 2. Profile summary (sandbox scratch, one repeat, informative)

Workload: the V3-009 evidence configuration (water box 10 x 10 x 40 cm, pencil sigma_lat 3 mm, sigma_E 0.5 %, all
campaign tallies), float64, single process, one thread, Python 3.12.0, numpy 2.5.3, Warp 1.17.0 (CPU only).
hist/s = N / wall time of `Simulation.run()` (setup and the Warp warm-up excluded).

| case | backend | nuclear | histories | hist/s |
|---|---|---|---|---|
| p 150 MeV | python | on | 1500 | 24.3 |
| p 150 MeV | python | off | 1500 | 25.4 |
| p 150 MeV | warp-cpu f64 | off | 5000 | 2883 |
| 12C 290 MeV/u | python | on | 40 | 1.34 (about 1.7 steady state) |
| 12C 290 MeV/u | python | off | 40 | 2.01 |
| 12C 290 MeV/u | warp-cpu f64 | off | 200 | 110 |
| 16O 300 MeV/u | python | on | 30 | 0.82 (about 1.05 steady state) |
| 16O 300 MeV/u | warp-cpu f64 | off | 200 | 118 |

About 7 s (12C) and 12 s (16O) of each short Python nuclear-on run are a one-time exact-Omega mapping build for the
fragment species. Warp-cpu / Python for EM-only transport: protons 113x, 12C 55x.

Where the Python time goes (cProfile, tottime grouped; cProfile inflates totals about 2x):

| group | 12C 290 on | 16O 300 on | p 150 on |
|---|---|---|---|
| EM physics (exact-Omega MCS, stopping/range interpolation, `log_bin_index`) | 48 % | 46 % | 20 % |
| other (mostly the one-time mapping build, scalar shims) | 25 % | 33 % | 15 % |
| numpy / builtins called from the above | 15 % | 14 % | 9 % |
| scoring / geometry | 10 % | 6 % | 42 % |
| step-loop glue | 1 % | 1 % | 8 % |
| Philox draws | 1.0 % | 0.6 % | 5.6 % |
| nuclear sampling (thinning, element choice, event sampler, partition, kinematics) | 0.4 % | 0.2 % | 0.9 % |

Conclusions. (1) Nuclear-specific computation is below 1 % of the Python time, so accelerating the nuclear sampler
alone cannot give more than about 1 %. (2) The cost is the Python EM step loop (for ions dominated by the exact-Omega
MCS mapping root per step and scalar table lookups), executed for the primary and for every fragment and secondary
(about one third of the nuclear-on time for 12C). (3) The existing Warp CPU ion EM kernel already runs that step 55x
(12C) to 113x (protons) faster on one thread; the gain comes from running all particles of an ion + nuclear history on
the Warp EM path. (4) Expected warp nuclear-on rate: 12C 290 about 70-90 hist/s and 16O 300 about 75-95 hist/s, i.e.
about 45-65x the current Python rate, single process. This is an expectation and a report-only quantity of row PERF.

## 3. How the Python reference samples nuclear events

(File:line references are to `src/ionmc` at 366cd8a9.)
- Delta tracking with a step-wise majorant: at birth the optical depth `n_lam = -ln u` (nuclear block 0,
  `reference.py:1474-1477`); a step is limited by the nuclear distance; at the end of a nuclear-limited step a
  candidate is accepted with probability `Sigma(E1)/S^(E0)` (`thinning_accept`, `reference.py:996-1039`); a majorant
  violation fails closed; fictitious candidates resample the optical depth. Z >= 2 particles interact up to
  `ION_GENERATION_CAP = 6` (`reference.py:141`); deeper candidates are counted and the particle continues EM-only.
  Z = 1 secondaries never interact; they accumulate the omitted-interaction optical depth per step (`_m_step`,
  `reference.py:1286-1297`) booked at track end (`reference.py:1434-1444`).
- The event (`_ion_event`, `reference.py:1161-1261`): target element by the ratio of interpolated rates
  (`_ion_element`, `reference.py:1263-1278`, `np.interp` in ln E/A), then `ion_events.sample_ion_event`
  (`src/ionmc/nuclear/ion_events.py:252-422`): node/channel/partition from dense table arrays
  (`ion_tables.py:321-357`), Goldhaber/Van Bibber momenta, the A-6 light-piece closure, the A-7(ii) lambda bisection,
  boost to the lab; up to 16 products. `partition_failure`: the parent continues, the optical depth is resampled
  and the 290 event blocks are skipped (`reference.py:1036-1039`).
- RNG: counter-based Philox4x32-10 with counter `(history, genealogy id, block, purpose)` (`reference.py:11-20`); the
  nuclear stream of a particle is `PURPOSE_NUCLEAR`, one block per candidate plus `ION_EVENT_BLOCKS = 290` reserved
  per event (`reference.py:131-140`); child ids from `child_genealogy_id` (`src/ionmc/rng/philox.py:159`).
  Consequence: every particle's random numbers depend only on its own genealogy id, not on processing order, so a
  breadth-first, cross-history processing order reproduces each particle's Python trajectory exactly. Deposits are
  int64 quanta (order-independent); per-history float tallies are reduced by exact expansions.
- Per-history stack capacity `MAX_PARTICLES = 32` (`src/ionmc/transport/channels.py:113`); `queue_overflow` and
  `genealogy_overflow` must be exactly 0 (CONS-5).

## 4. Options, choice and the per-particle-loop requirement

Common to every option: the Warp ion EM kernel (`src/ionmc/transport/kernels.py:819`, one thread per history, a
statement-by-statement copy of the Python step loop) must become multi-species (stopping/range rows, cutoffs, masses
and exact-Omega mapping packs for every transported species), and must carry the nuclear thinning, the generation
cap, the Z = 1 omitted-interaction optical depth, fragment escape tallies, species slices of the deposits and the
ion + nuclear tally/counter columns. Today the configuration refuses warp with ion + nuclear
(`src/ionmc/config.py:1310-1312`).

| option | summary | expected speedup | reuse from V3-005B | risk |
|---|---|---|---|---|
| A | Full port: per-history LIFO stack in global scratch, event sampling as `@wp.func` | about 50-65x | verbatim: Philox nuclear u01 funcs, `neumaier_add`, `interp_weight`, `choose_target`, stack/genealogy/counter pattern, per-process device cache, test design; adapt: species-concatenated tables, 16 products; new: the ion event as `@wp.func` (closure solve, lambda bisection, Newton polish, lab boost) | high: `sample_ion_event` uses `math.fsum`, `np.interp`, `np.searchsorted`, `np.linalg.norm`, closures; a twin-compatible rewrite changes the reference arithmetic (new digests, re-review of A-3/A-6/A-7); about 1.5-2k new kernel lines |
| B | Event-boundary hybrid: SoA particle queue transported by a kernel until each particle ends or reaches an accepted candidate; host runs the unchanged Python event code and queues the children | about 45-60x (host cost about 0.3-0.5 ms per event, about 0.7 events per 12C history: about 3 % overhead plus a few launches per chunk) | verbatim: Philox nuclear u01 funcs, thinning/candidate block and counter pattern, device cache, test design; adapt: species-concatenated tables; new: SoA queue, event-record buffer, round driver, per-particle to per-history tally reduction; not needed: any `@wp.func` port of the ion event | medium-low: the event physics is not duplicated and the A-3/A-6/A-7 code stays the single implementation; trajectory parity follows from the keyed RNG (section 3) |
| C | Rejected as main route: numpy-vectorised nuclear sampling (bounded by < 1 %); optimising the Python reference (about 2-3x, changes reference arithmetic, no 50x; also barred by plan §B.8 without a 3x bit-identical gain) | about 1-3x | none | not pursued |

**Choice: B.** It carries the same shared kernel work as A, avoids duplicating or changing the validated event
physics, and keeps the speedup within the event overhead of A. The profile (nuclear sampling < 1 % of the time)
shows that the event sampler is not where the time goes. Option A is deferred to the GPU task.

REQUIREMENTS.md states that designs must avoid a Python-level control loop for every transported particle or step.
In B the Python loop runs per nuclear event (about 0.7 per 12C history), not per step and not per transported
particle; every particle step runs in the Warp kernel. This satisfies the statement on CPU. On CUDA the host event
rate would become the bottleneck, so the event interface is a rule of the design: a flat event record in (history,
genealogy id, generation, species, kinetic energy, position, direction, voxel, block counter, optical depth) and flat
product records out, with no Python objects crossing it. A later `@wp.func` event kernel (option A's port) can then
replace the host call without touching the transport kernel. The B1 refactor makes the host event function pure
(`record, uni -> products, point deposits, tally deltas, counters`) and shared with the Python reference.

## 5. Parity design

Both backends are float64 on the same host, Python using scalar libm (`_pyshim`, decision 0047 limitation 17) and
Warp CPU using libm; the V3-003B EM kernel already passes trajectory parity T1, and V3-008 T1-ion passed at K = 256
(C 290, O 350, python vs warp-cpu f64). The RNG is shared by construction, so per-history parity is achievable.
- Level (iii), function and table parity: row PAR-FN (species-indexed row lookup, ion Sigma(E) in ln E/A with the
  `np.interp` formula replicated, majorant cell, `_m_step` rate, element cumulative rates, thinning accept, device
  tables equal to host arrays; discrete identical, continuous within 1e-12 relative, decision 0001 class).
- Level (i), trajectory and event parity: row PAR-HIST, strict (no tie clause): identical discrete columns, species,
  genealogy ids, event records and counters; continuous columns within 1e-10 (T1); int64 grids bit-identical;
  tallies within 1e-12 relative. Includes the forced paths (nuclear-dense, generation cap, `partition_failure`,
  lambda fallback, `fragment_above_domain`, `fragment_untabulated`, `fragments_local` control, below-cutoff products,
  fragment escape). Any failure is a defect to diagnose, never a tolerance change.
- Level (ii), statistical parity: row PAR-STAT at C 250 (distinct seeds, Python 3000 and warp 30 000 histories, the
  T12 rule unchanged, power check with `sigma_R x 1.10`). It guards the distinct-seed large-N mode of campaign 3.
- Row PY-REF: the Python reference does not change except by the result-neutral refactor of the event code; every
  existing digest, the A16/R1 nuclear-off digests, the campaign-2 `eff_digest`s and the pinned ion + nuclear digest
  (generated in B1.0 at a tree whose `src/ionmc` equals the A-8 commit's) reproduce bit for bit.

### 5a. CAP-B1 mechanism (frozen)

No opt-in exists. The public capability contract (`validate`, the CAP-1 contract matrix, the capability report, the CLI, persisted results and reports) keeps refusing warp-cpu + ion nuclear with `UnsupportedCombinationError` (rule nuclear-python-only), unchanged, until the CAP-B1 flip commit. The pre-flip capability report stays byte-identical to the A-8 commit: the `nuclear` section's `"warp_backends"` string is exactly "not before V3-005B (rejected before transport)" (`src/ionmc/simulation.py`) and is not changed before the flip. The B1 parity and performance runs exercise the backend through an INTERNAL qualification entry point, name frozen now: `ionmc.transport.warp_ion_nuclear.run_qualification(eff, h0, n, *, device="cpu")`. It (i) takes an effective configuration produced by the public path with `backend="python"` (so every window, material, table and tally check has run and the `eff_digest` is the python one); (ii) returns the same runner result structure as `_Reference.run_range` (tallies, counters, int64 grids, end states, trace, nuclear diagnostics) plus metadata `backend_qualification = "b1-unqualified"`; (iii) never writes a persisted result, report or capability record (it has no `Simulation`, CLI or config wiring); (iv) is called only by `validation/scripts/nuclear/v3009_b1.py` and tests. Tests frozen now: `test_cap_b1_public_contract_unchanged` (`Simulation`/`validate` with warp-cpu + ion nuclear still refuse; the capability report and the CAP-1 sweep expectations are byte-identical to the A-8 commit) and `test_run_qualification_never_persists` (no file written under the results root; the metadata flag is present). PERF measures hist/s at the runner level on both sides (`_Reference.run_range` vs `run_qualification`, same N, after warm-up) and additionally reports the `Simulation.run` python wall (report-only). At the flip commit the string becomes "warp-cpu float64 only, ion model of decision 0047, qualified by the plan A-8 B1 rows at <evidence SHA>; warp-cuda rejected before transport" (SHA filled at the flip) and `"backends"` becomes ["python", "warp-cpu"]; `test_cap_b1_public_contract_unchanged` pins the pre-flip string verbatim. The CAP-B1 flip commit later wires `backend="warp-cpu"` + ion nuclear through the public path, updates the CAP-1/CAP-4 expectations with the old ones kept as dated history, and removes nothing from `run_qualification`.

## 6. Performance criterion

Row PERF of the plan (restated, not redefined): at each of He 220, C 400, O 400 MeV/u (campaign main configuration)
the median hist/s ratio warp-cpu f64 / python >= 10 AND the absolute warp-cpu rate >= 20 hist/s; protocol, baselines
and justification are in the plan. PERF is a backend-qualification gate, not a ratified V2-PERF target (plan A-8 (h)). The benchmark record carries hardware, Warp/numpy/Python versions, commit,
configuration digest, seeds, N and precision.

## 7. Phased plan

Phase 0 is the A-8 commit plus the PY-REF pin commit (B1.0). Constraints throughout: single process, one heavy job at
a time (no sandbox pytest while a host job runs), explicit `device="cpu"`, `warp-cuda` and warp float32 refused for
nuclear transport, warp-cpu stays serial per launch.

| phase | content | files | tests / gate | effort |
|---|---|---|---|---|
| 0 | A-8 records; PY-REF digest pin | plan, decisions, `tests/` | Codex review | 0.5 d |
| 1 | Result-neutral refactor: `_ion_event` / `_candidate` outcome as a pure function used by the reference | `src/ionmc/transport/reference.py`, new `src/ionmc/transport/ion_event_host.py` | all existing tests; every reference digest, A16/R1 and campaign-2 `eff_digest`s bit-identical | 0.5-1 d |
| 2 | Device data: species-concatenated stopping/range rows, cutoffs, masses, exact-Omega mapping packs, ion Sigma rows in ln E/A, element cumulative rows, Z = 1 rate rows; per-process device cache | new `src/ionmc/transport/ion_nuclear_device.py`, `warp_driver.py` | PAR-FN table equality, cache test | 1-1.5 d |
| 3 | Kernel: multi-species ion step, thinning/candidate, generation cap, `_m_step`, fragment escape, species slices, event-record exit; `@wp.func`s with Python counterparts | new `src/ionmc/transport/kernels_ion_nuclear.py` | PAR-FN function parity | 2-3 d |
| 4 | Round driver: SoA queue, launches per round, host events through the phase-1 function, children and partition-failure re-entry, exact per-history tally reduction, chunking, overflow counters | `warp_driver.py`, `tally.py` | PAR-HIST CI K = 8 incl. forced paths; chunk invariance bit-identical | 1.5-2 d |
| 5 | Capability contract: public contract unchanged before PASS (internal `run_qualification` entry point only), then the CAP-B1 flip for warp-cpu float64 only | `config.py`, `contract.py`, `simulation.py` | CAP-B1 contract tests | 0.5 d |
| 6 | Benchmark script, host measurement, LV PAR-HIST/PAR-STAT/PERF (one host job at a time) | `benchmarks/transport/bench_ion_nuclear.py`, `validation/scripts/...`, `validation/results/nuclear/v3-009/b1/` | rows PASS at an exact SHA | 1 d |

**Not an optimization phase.** B1 is a functional port of nuclear transport onto the qualified Warp EM path and a
prerequisite of the performance calibration. It is the single complete implementation of option B (the kernel copies the
Python step statement by statement), its parity rows and one PERF measurement. No profiling-driven tuning, kernel
restructuring for speed, batching/threading change or precision change is done in B1; a PERF FAIL is a STOP decided by
dated amendment, not an optimization loop. See plan A-8 (h) for the calibration step that follows B1 PASS.

Warp nuclear-kernel compilation may exceed the CI budget; the plan's rule then moves rows to LV, and the cold-cache
compile time is measured in phase 3/4 and reported.

## 8. Open questions (to be settled in B1.0 before code)

1. Scope of the first release: are the per-Z and lateral fluence channels and influence/beamlet outputs in scope, or
   pencil dose/LET only (channels exist on Warp for EM, `CHANNEL_BACKENDS`)? Default if undecided: the campaign
   evidence tallies are required (PAR-HIST and PAR-STAT use them); influence/beamlet outputs stay refused.
2. Does the warp-cpu ion EM kernel's `ion_eval="table"` (the Warp default) give the same MCS root as the Python
   reference's exact root (`b_slab`) bit for bit? V3-008 T1-ion passed with the Warp default evaluation at K = 256,
   which supports parity, but the nuclear-on fragment species are not covered by that record. If not identical,
   PAR-HIST must be defined in the same evaluation mode (a plan amendment before any B1 run).
3. One-time exact-Omega mapping builds (7-12 s per run for fragment species): cache across runs (keyed by spec
   digest) in both backends? This also changes Python LV wall times and must be result-neutral (PY-REF).

Decided (not open): the implementation option is B (section 4); proton-primary nuclear transport is not part of B1.

## 9. Dated implementation notes

- **[2026-12-15, phase 3 kernel structure]** The phase 3-4 implementation specification (orchestrator scratchpad,
  performance-specialist design) replaces the SoA breadth-first particle queue of sections 4 and 7 by a per-history LIFO
  design: one kernel thread per history pops a per-history device stack (capacity `STACK_CAPACITY` = 32) and transports
  particles in the reference's depth-first order; it returns at an ACCEPTED candidate (generation below the cap), an empty
  stack or a mapping error, the host runs the unchanged phase-1 event function and pushes the children onto that history's
  stack, and the next launch continues. Every per-history float accumulation therefore happens in the reference's order
  (bitwise rows are expected and reported; the frozen PAR-HIST tolerance of 1e-12 is unchanged), the per-particle to
  per-history reduction of section 7 phase 4 is not needed, and `queue_overflow` semantics are identical. Rounds per chunk
  equal 1 + the maximum number of events in a history (about 5-12); on the serial Warp CPU backend the extra launches are
  negligible against the host event cost. Files: `ion_nuclear_support.py` (species-indexed deposit and channel helpers),
  `ion_nuclear_kernel.py` (kernel factory), `warp_ion_nuclear.py` (runner, phase 4). Option B, the parity design, the frozen
  rows and the CAP-B1 mechanism are unchanged; the phase table's file names were indicative. Phase 3A evidence (T3-A,
  single launch at generation cap 0, tests/ionmc/test_v3_009_ion_nuclear_kernel.py): the ENFORCED gate is the plan
  tolerance (tally rows 1e-12 relative, trace floats and end states rtol = atol = 1e-10; counters, deposits, channel
  accumulators and end codes identical); the test additionally reports the bitwise status, and on the experiment host
  (logged runs b1p3a-t3a-all2 and b1p3a-t3a-final2 at fb72c307, host fingerprint of
  `tests/ionmc/data/v3_009_pyref_pin_host.json`) P1, P2, P3 and C 250 MeV/u were OBSERVED bitwise identical (max |w - p|
  = 0 in tally rows, trace floats and end states). Bitwise agreement is not claimed for other platforms (decision 0047
  limitation 23); the exact-SHA evidence of the bitwise status at LV scale is the per-case flag of the PAR-HIST summary
  records written by phase 6. Not a clinical claim.

Not a clinical claim.
