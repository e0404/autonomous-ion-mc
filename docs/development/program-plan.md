# V3 program plan and task sequence

This page is the lead orchestrator's living plan for the v3 autonomous run. It
records intended milestones and task IDs so that progress, checkpoints and
scope can be traced in Git. It describes *planned* work; implemented behaviour
is documented in the architecture, physics and validation sections only once
it exists.

Governing inputs: `EXPERIMENT.md`, `REQUIREMENTS.md`,
`experiment/v3/{PROTOCOL,REQUIREMENTS,AGENTS}.md`, `experiment/v3/performance.json`
and `experiment/v3/requirements-index.json`. The requirement ledger that maps
every MUST requirement to planned evidence is `validation/requirement-ledger.md`.

## Operating rules applied to every task

1. One isolated task worktree per `V3-nnn` task, branch preserved after merge.
2. Tests and local validation run before commit; commit through the controlled
   commit tool; mandatory independent Codex review of the exact commit; fix,
   recommit, re-review until passed.
3. Exact-SHA local validation record, push, pull request, lightweight CI,
   squash merge into `v3/develop`, retire worktree.
4. Scientific evidence is recorded separately from review approval. Reference
   engine execution success is never physics validation.
5. Acceptance observables and tolerances are frozen (committed) before the
   corresponding qualification results are produced.

## Milestones

| Milestone | Content | Exit criterion |
|---|---|---|
| M0 Scaffold | Installable `ionmc` package, tooling, CI, plan, ledger, baseline architecture decision | V3-001 merged |
| M1 Proton core | External data layer, materials, geometry, scoring grids, proton EM transport on all three backends, uncertainty, LET, nuclear interactions, persisted outputs, CLI, influence matrices | Proton workflow runs end-to-end on python / warp-cpu / warp-cuda with analytic and tabulated validation |
| M2 Heavy ions | He/C/O stopping and scattering, reaction cross-sections, projectile fragmentation with transported fragments, species-resolved dose and mixed-field LET, oxygen supported domain | Ion-specific range/attenuation/fragment evidence collected |
| M3 Independent evidence | Native TOPAS/MCsquare/FRED case bundles, measured datasets with provenance, comparison tooling, numerical falsification suite | Evidence records for every physics suite; contradictions preserved |
| M4 Calibration and freeze | Performance harness, reference workload measurements, reviewed release plan with frozen targets and acceptance criteria | `validation/release-plan.json` frozen at a committed SHA |
| M5 Optimisation and qualification | Performance work within frozen targets, qualification runner, full exact-SHA qualification, promotion to `v3/main`, tag and GitHub release | `release_ready` true and promotion complete |

## Task sequence (planned IDs; may be refined, never renumbered after use)

| Task | Scope | Depends on |
|---|---|---|
| V3-001 | Package scaffold, uv tooling, CI update, program plan, requirement ledger, decision 0037 (architecture and conventions baseline) | – |
| V3-002 | External data layer: dataset registry, NIST PSTAR/ASTAR acquisition with checksum and provenance, cache location control, offline reuse, material definitions, physics table construction (analytic Bethe layer and tabulated layer behind one interface) | V3-001 |
| V3-003 | Geometry (homogeneous and voxel grids), independent scoring grid, sources with arbitrary direction, proton electromagnetic condensed-history transport (CSDA, straggling, multiple scattering) as shared Warp functions; reference, Warp CPU and Warp CUDA backends; batch uncertainty; dose and energy deposition scoring; backend parity tests | V3-002 |
| V3-004 | Extensible scoring: track- and dose-averaged LET, fluence, species-resolved tallies, external biological lookup tallies with provenance | V3-003 |
| V3-005 | Proton nuclear interactions: attenuation, secondary protons/deuterons/alphas, local deposition and escape accounting, conservation tests | V3-003 |
| V3-006 | Self-describing persisted results, human-readable reports and SVG plots, configuration files, `ionmc run` CLI, fail-closed capability contract with requested/effective configuration | V3-004, V3-005 |
| V3-007 | Beamlet-resolved transport and sparse dose influence matrices with per-beamlet uncertainty and persisted output | V3-006 |
| V3-008 | Helium, carbon and oxygen electromagnetic transport: effective-charge stopping, ion straggling and scattering, ion-specific tabulated range evidence | V3-003 |
| V3-009 | Nuclear reaction cross-sections and projectile fragmentation for He/C/O with transported secondary ions, distal fragment dose and mixed-field LET; the oxygen supported domain is declared explicitly and every claimed oxygen capability (range, attenuation, fragment build-up, distal dose, mixed-field LET) receives its own ion-specific evidence in suite `S-PHYS-OXYGEN`; unsupported oxygen combinations fail closed | V3-005, V3-008 |
| V3-010 | Reference evidence: native TOPAS/MCsquare/FRED case bundles and runs, measured data acquisition, parsers, comparison metrics (range metrics, gamma, z-tests), evidence records | V3-006, V3-009 |
| V3-011 | Adversarial numerical falsification suite and uncertainty coverage tests | V3-007, V3-009 |
| V3-012 | Performance measurement harness, calibration measurements of the three workload families, frozen release plan and targets (reviewed before merge) | V3-010, V3-011 |
| V3-013 | Explicit selection of stopping-power models and tabulated sources: immutable registry, fail-closed domains and data roles, persisted model identity, configuration-specific validation (`icru90-water-v1`; decision 0044) — assigned on 2026-11-17 as the follow-up directed by the operator's V3-008 integration authorization (IR-20261116-204824-29B867); integrated 2026-11-23 | V3-008 |
| V3-015 | Precomputed whole-event fragmentation library as an opt-in, lineage-labelled arm (decision 0048): feasibility gate FG-1 with OpenTOPAS phase-space capture, generator tooling outside the package, content-addressed banks outside Git, table-level grading on unconsumed independent data, python + warp-cpu sampler behind an explicit selector, fresh blind TOPAS cases | V3-009 |
| V3-014+ | Optimisation within frozen targets; qualification runner producing the exact-SHA report; full qualification; promotion | V3-012 |

Dated note (2026-11-23): the identifier V3-013 was taken by the stopping-selection follow-up (row above); the
optimisation/qualification/promotion row that this table previously listed as "V3-013+" is now "V3-014+" with
unchanged scope and dependencies.

Dated note (2026-12-21): the identifier V3-015 is assigned to the fragmentation event library (decision 0048,
operator response IR-20261220-163255-DFBCA9); the optimisation/qualification/promotion row keeps V3-014 and continues
at V3-016+ with unchanged scope and dependencies. V3-015 is created from `v3/develop` after the V3-009 merge.

Research supporting these tasks is delegated to scientific agents; their reports
are preserved under `docs/research/` once used for a decision.

## Checkpoints

Checkpoints are appended here as milestones complete (date, task, develop SHA,
summary).

- 2026-10-03, M0, V3-001 merged as `c4e63dd4` (PR #72): package scaffold,
  tooling, CI, program plan, requirement ledger, decision 0037, research
  reports under `docs/research/`, reproducible RNG and Warp architecture
  measurement archive. Ten independent review rounds were needed; the
  recurring theme was that every quoted number must be reproducible from
  committed scripts and archived raw outputs at a clean SHA.

- 2026-11-28, V3-007 merged as `7ecce78a` (PR #96; Codex REVIEW-01d32a15 at 09abacd2, VAL-20261128-223344-340E41,
  CI run 46197283354): beamlet-resolved transport, sparse dose influence matrices (CSC, lossless at tau = 0, discarded
  accounting), per-beamlet uncertainty, persisted influence bundles (result schema 1.1, written for every run until V3-009 S5, which writes schema 1.2), spot
  files, `ionmc run` beamlet reports, LV evidence at dc6c8809 and HR evidence at 7b79878d (five signed host-runner
  records); two driver failures preserved. M1 is NOT declared: proton nuclear transport runs on the python backend only
  (V3-005B deferred by the operator) and heavy-ion nuclear physics is not implemented (V3-009). The develop commit subject
  carries the S0 draft marker (integration tooling cannot retitle a PR; intervention IR-20261128-224507-47EB3C, answered
  2026-11-30: accepted as a historical metadata artifact). Not a clinical claim.

Dated note (2026-11-25): V3-007 started; its acceptance plan (`validation/plans/v3-007-acceptance.md`) and decision
0046 are frozen at the S0 commit. M1 will not be declared reached by V3-007 alone: the M1 wording is end-to-end
beamlet/influence runs on three backends with electromagnetic physics, with nuclear interactions on the python backend
only (V3-005B deferred by the operator).

Dated note (2026-11-30): V3-009 started; its acceptance plan (`validation/plans/v3-009-acceptance.md`) and decision
0047 are frozen at the S0 commit; no implementation exists at that commit. Planned (in progress): ion nuclear
interactions, fragmentation, transported secondaries and mixed-field LET on the python reference backend only
(V3-005B owns warp nuclear); results will be described as agreement with the specified TOPAS configuration. Not a
clinical claim.

Dated note (2027-01-02): V3-009 (PR #97) is to be merged, after its remaining gates, as an explicitly non-validated
nuclear interaction capability (operator decision IR-20261230-102001-108941, Option A; plan amendment A-17 in
`validation/plans/v3-009-acceptance.md` with its eight dated corrections). Integration section F of the plan is not
met: every recorded FAIL, NOT PROVEN, never-evaluated and unrecorded row stays as it is, the merge satisfies no
requirement, M2 is not declared, and the release cannot claim ion nuclear capability. The default ion table stays
d882c587 and the candidate K stays unadopted. The notices "Unvalidated capability (V3-009, amendment A-17)" were added
to the documentation pages by the same commit. The next scientific task is V3-015 (decision 0048). The merge itself is
recorded as a checkpoint by the first commit of V3-015.

Separate task after the integration, working name "V3-INFRA-011 (candidate): evidence integrity of the V3-009 campaign
scripts". Basis: seventh dated correction to A-17, item (6), as updated by the eighth, items (6) and (7), in the same
plan, which list every site by id. The task gets its own plan, branch and reviews; it does not block the merge. 43
audited sites are open. No committed record is known to be affected by one of them.

- Demonstrated defects, 5 sites (a fixed set of files gives a wrong output, digest or verdict, or a historical record
  is replaced, and nothing in the same command refuses it): G-7 in `v3009_grade.py` (a working-tree seal manifest
  without `evidence_sha` opens the campaign-1 commands, and one with an empty digest map gives a CONS-5 PASS with 0
  units); T-4 in `v3009_topas_records.py` (entries of `transfer-manifest.json` outside `work/` enter the run record
  unchecked); B2-8 (`a12` replaces its committed record) and B2-11 (`triggers` reads `d1`, `d2`, `d3`, `d3a` and `d4`
  without a recorded digest) in `v3009_b2.py`; D-1 in `v3009_driver.py` (the provenance chain is extended without a
  comparison with its pin; read from the code, not tried; to be closed before any further link, whichever task writes
  it). Also demonstrated, outside the audited sites: `d1`, `d2`, `d3`, `d3a`, `d3b`, `d3c`, `d4` and `triggers` of
  `v3009_b2.py` replace their committed records like `a12` (tried for `d4`, `d3b` and `d3c`). Until the task is done,
  none of these nine commands is run with the committed directory as `--out`.
- Additional defensive hardening, 38 sites (a file would have to change between two reads of one command, or the
  command by design cannot complete again, or a later check refuses, or the content never had a recorded digest and
  gives no wrong output): `v3009_b1.py` 3, `v3009_c3.py` 7, `v3009_grade.py` 5, `v3009_topas_records.py` 3,
  `v3009_b2.py` 9, `v3009_b2_a14.py` 5, `v3009_driver.py` 6.
- For the same task, outside the counts: `b1_refs` in `benchmarks/transport/perf_calibration.py` takes a rate from two
  records without their digests (projections only); `v3009_b2_a15.py` is not audited; no systematic search was made for
  other commands that replace a committed file (known: `build`, `smoke` and `pfilt` of `v3009_topas_records.py` and
  `report` of `v3009_grade.py`).
- Limitation in a checkout of the squashed history: `main`, `heldout` and `blind` of campaign 2 in `v3009_grade.py`,
  `check` and `pfilt` of `v3009_topas_records.py` and the campaign-3 seal check `verify_seal_c3_light` need commits of
  the task branch and refuse without them; they are reproducible from the preserved task branch. `cons5` of campaign 2
  needs neither history nor the reference-run cache.
- Documentation finding, minor (Codex REVIEW-58737143212748f1b1e6e720df8cb0a7,
  `validation/scripts/nuclear/v3009_grade.py:5`), verbatim: "The module docstring says every Campaign 2 command requires
  the signed reference-run cache. Campaign 2 CONS-5 runs from the pinned seal note, manifest, and 33 summaries without
  the cache or Git history. Narrow the cache requirement to main, heldout, and blind." It is correct and is left to this
  task because the code freeze was open for the last correction commit only.

Not a clinical claim.

- 2027-01-02, V3-009 merged as an explicitly non-validated capability (PR #97, operator decision
  IR-20261230-102001-108941, Option A; plan amendment A-17 with its nine dated corrections in
  `validation/plans/v3-009-acceptance.md`). Checkpoint of A-17 (7)(vii).
    - Squash commit `bd73f8d77a2dcb27e4942a816feda24faa784a2e` on `v3/develop`, parent `dd00c149`. Head L (= L2, ninth
      dated correction, item (4)(e)): `bfb9f3c21a35b0b3bca0b415ceacf047eeaabab2`, the last commit of the preserved
      branch `task/v3-009-nuclear-reaction-cross-sections-and-projectile-fragmentation`. Both commits have the tree
      `b166fc3405ba94df25ca67db55250d0037e9aafa`.
    - Gates of L2: Codex REVIEW-5289f63ca53440b6bc74ec0ee313c7fb PASS with one minor finding; delta review by an
      independent reviewer agent (section E item 2), PASS; full CI-equivalent suite with exactly the 17 known failure
      and error ids; VAL-20270102-071524-760B07; CI run 53264987110 fully green. Details, and the full suite at the
      merged state, are in the Status entry of 2027-01-02 in `validation/plans/v3-015-acceptance.md`.
    - Not verified: A-17 (7)(vi) requires a green CI run of the squash commit on `v3/develop`. No controlled tool
      shows that run, so its result is not recorded here, and the condition is not declared met (same Status entry,
      item (4)).
    - Content: ion nuclear interactions, projectile fragmentation, transported secondary ions and mixed-field LET for
      He, C and O (decision 0047), labelled unvalidated on the documentation pages and in new results. Integration
      section F is not met. Every recorded FAIL, NOT PROVEN, never-evaluated and unrecorded row and every fired
      trigger (H4-12C included) stays as it is. The merge satisfies no requirement and is no qualification evidence,
      M2 is not declared, and the release cannot claim ion nuclear capability. The default ion table stays d882c587; K
      stays unadopted.
    - Open after the merge: "V3-INFRA-011 (candidate)" as described above, which also keeps the minor finding of
      REVIEW-5289f63ca53440b6bc74ec0ee313c7fb (docstring, `validation/scripts/nuclear/v3009_grade.py:5`, not fixed). A
      separate V3-INFRA follow-up on the CI time, which is not part of V3-INFRA-011: the CI budget of the V3-009 plan
      (line 212) was not kept (test-step times of 29, 12 and 18 min in run 53264987110; job limit 45 min); needed are
      per-file durations, the V3-009 share, new shard weights and a decision on the budget. V3-013: a new derivation
      of its predictions (note of 2027-01-02 in `validation/plans/v3-013-acceptance.md`). The nuclear attenuation
      discrepancy (ATT) is investigated separately where necessary, never by re-grading.
    - Next: V3-015 starts with the commit that adds this checkpoint (documentation only). Decision 0048 stays Proposed
      / OPEN until the FG-1 outcome amendment, and no library arm inherits evidence from this merge. Not a clinical
      claim.
