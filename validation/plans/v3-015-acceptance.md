# V3-015 acceptance plan: precomputed whole-event fragmentation library as an opt-in, lineage-labelled arm (phase L0: feasibility gate FG-1)

> **Status: FROZEN at the V3-009 docs commit (2026-12-21)** together with decision 0048 (Proposed / OPEN).
>
> - Written before any V3-015 code, bundle, seed draw or reference run.
> - V3-015 is created from `v3/develop` only after the V3-009 merge. Its base then contains 0047, the A-13 selector, the TOPAS bundle tooling and this plan.
> - Phases L1-L5 are outlined only. Each needs a dated, prospective, independently reviewed amendment before it starts.
> - Later changes are dated amendments; earlier text is kept; failures are recorded and never re-graded.
>
> Not a clinical claim.

**Markers:**
- **FACT**: read at the V3-009 branch, file:line.
- **ENG**: engineering choice.
- **VERIFY**: not verified; tested by a row.
- **[EST]**: estimate.

**Tiers and execution rules:**
- **REF:** TOPAS through `run_reference_calculation`, engine `topas` = "OpenTOPAS 4.3 / Geant4 11.4.2".
- **CI:** synthetic tests.
- Single-process directive: one heavy job at a time (FACT `validation/plans/v3-009-acceptance.md:188`, `:532`); thread limits 1; `i:Ts/NumberOfThreads = 1`.
- Data-retention rule: materialise one run at a time, parse, delete the local copy (FACT `:1310`).

**Short names:**
- D48 = `decisions/0048-fragmentation-event-library.md`.
- D47 = `decisions/0047-ion-nuclear-fragmentation.md`.
- P9 = `validation/plans/v3-009-acceptance.md`.

## A. Requirement mapping

- Phase L0 advances no ledger row. It decides only whether OpenTOPAS phase-space capture can generate a whole-event bank (D48 §1).
- Later phases may move V1-MUST-005 / V2-ION / S-PHYS-* rows to "implemented" for an L arm only. They never move a row to "evidenced" or "satisfied" without conformant qualification, and never on shared-lineage TOPAS agreement alone (D48 §2.2).

## B. Design (frozen by D48; summary)

1. **Configurations** (`Ph/Default/Type = "Geant4_Modular"`):
   - G-QMD-noEM: `sv:Ph/Default/Modules = 3 "g4h-phy_QGSP_BIC_HP" "g4h-elastic_HP" "g4ion-QMD"`.
   - G-QMD-EM: the seven reference modules, byte-identical to `FULL_MODULES` (FACT `validation/scripts/ion_em/gen_r2_bundles.py:98-101`), `CutForAllParticles` 0.05 mm, `CutForElectron` 1 km.
   - G-INCL-noEM: as G-QMD-noEM with `"g4ion-inclxx"`.
   - `b:Ph/ListProcesses = "True"` in every bundle (it logs the process names).
2. **Geometry** (ENG):
   - G4_Galactic world.
   - One slab of a single-element custom material (O for P1-P3/P5/P6, H for P4) at a declared density ρ (O: 1.0 g/cm³; H: 0.0708 g/cm³; arbitrary for noEM, recorded).
   - Slab thickness t from n·t = −ln(1 − P_int)/σ_R, with P_int = 0.015 and σ_R the IonMC Tripathi value from the default table d882c587 at the node energy (never a TOPAS number).
   - The slab sits centred in a vacuum TsBox enclosure ("Enclosure", half-lengths ≥ 10× the slab thickness).
3. **Source:**
   - `So/Beam/Type = "Beam"`, point source (`BeamPositionDistribution = "None"`), `BeamAngularDistribution = "None"`, `BeamEnergySpread = 0`.
   - `BeamEnergy` = A × node E/A (total kinetic energy, the V3-009 convention).
4. **Scorer:**
   - `s:Sc/PS/Quantity = "PhaseSpace"`, `s:Sc/PS/Surface = "Enclosure/AnySurface"`, `s:Sc/PS/OnlyIncludeParticlesGoing = "Out"`, `s:Sc/PS/OnlyIncludeParticlesOfGeneration = "Secondary"`, `s:Sc/PS/OutputType = "Binary"`.
   - Included columns: EventID, TrackID, ParentID, Charge, CreatorProcess, VertexInfo.
   - Seed, TOPASTime and TimeOfFlight are excluded.
   - `s:Sc/PS/IncludeEmptyHistories = "AtEndOfRun"`.
   - VERIFY: that the filters attach to PhaseSpace. If they are refused, the bundle without the two filters is a DEFECT re-run (rule E.3), and the reader filters.
5. **Event classes, closure arithmetic and labels:** as D48 §1.2, verbatim.
   - Masses: AME2020 (D47 §4 step 4).
   - Isomers (PDG I ≠ 0): excluded from the ΔE/Δp statistics, kept in the A/Z checks.
6. **Event-class mapping to IonMC** (D48 §2.6; written now, before any FG-1 run; used from L1 on, not graded in L0):
   - (a) The IonMC interaction rate stays σ_eff = σ_R − σ_dropped of the selected table (D47 §3, S2c fix 3 clarification (1), FACT D47:170-177). It is never rescaled.
   - (b) Each clean bank event gets an IonMC channel key (Z_F, A_F) = the heaviest product, by A then Z, whose lab rapidity exceeds the mid-rapidity y_mid of the projectile-target system (ENG). An event with no such product gets key (0, 0), the full-disintegration channel (D47 limitation 20).
   - (c) Events whose key equals the unchanged projectile (Z_P, A_P) are excluded from the sampled set and counted. IonMC carries no projectile-unchanged channel, and σ_eff is normalised over projectile-changing channels. Their fraction is a recorded diagnostic and a declared limitation.
   - (d) Bank products are bound nuclides, so the D47 unbound-fraction exclusion (σ_dropped) has no bank counterpart. σ_eff is applied unchanged, and the bank's conditional distribution replaces the channel CDF, the partition and the kinematics of D47 §3-§5 for that arm.
   - (e) Off-node use follows D47 S2c fix 3 clarification (2): stochastic node interpolation, then a uniform event index at the drawn node. Momenta are stored in the projectile rest frame and boosted with the actual projectile velocity, followed by the closure step fixed in the FG-1 outcome amendment. The target element is drawn by n_i σ_eff,i as now (D47 §14).
   - (f) A revision of (a)-(e) after any FG-1 data are seen carries the label "designed after FG-1 data were seen".

## C. Seeds and determinism (declared before any run)

- Family (ENG): seed = 30150000 + 10·(attempt − 1) + run index, with run index P1..P6 = 1..6 and fallback runs 7..9.
- At the bundle commit, the SEED-1 collision guard checks the family against:
  - every committed frag9 ledger (`seed-ledger.json`, `cap-probe-ledger.json`, `b1/seed-ledger-b1.json`, `c3/seed-ledger-c3.json`);
  - b2diag 30092000-30092599;
  - perfcal1;
  - the rehearsal windows 20905000-20906999;
  - the TOPAS window 20907000-20909999 (FACT P9:1127, guard pattern P9:1219).
- The ledger `validation/results/nuclear/v3-015/fg1-seed-ledger.json` is written only by the bundle generator.
- Seeds are consumed once a run starts.

## D. Ordered steps

Each step: commit → Codex review → exact-SHA validation record → push → CI.

1. This plan and D48: committed on the V3-009 branch (docs only).
2. After the V3-009 merge: create the V3-015 worktree from `v3/develop`.
3. **Code commit** (no data):
   - `validation/scripts/nuclear/gen_v3015_fg1_bundles.py`: bundles, `--check`, frozen manifest, seed ledger.
   - `validation/scripts/nuclear/v3015_phsp.py`: Binary header/column reader, event classes, closure, contamination, f_pred, χ² tests.
   - `validation/scripts/nuclear/v3015_fg1.py`: the grader, writing `validation/results/nuclear/v3-015/fg1.json`.
   - Synthetic tests `tests/ionmc/test_v3_015_fg1.py`: round-trip of a synthetic Binary file with header, every event class, the closure arithmetic, the f_pred formula including the Z = 1 clamp, and the χ² tests. Row FG-1g is graded on these tests.
   - Nothing is added under `src/ionmc`.
4. **Bundle commit:**
   - Bundles `validation/reference_cases/topas/v3015fg1-P<n>-a<attempt>/` with `case.json` + `input.txt`.
   - Manifest `validation/results/nuclear/v3-015/fg1-frozen-bundles.json`.
   - Seed ledger.
   - The slab thicknesses and history counts are computed by the generator from the default table (rule E.2) and printed into `case.json`.
5. **Runs**, one at a time, each `run_reference_calculation(engine="topas", timeout=1200)` with the timeout passed explicitly (the runner default is 600 s, FACT `infrastructure/experiment_v3/reference.py:231`; accepted range `:235-236`).
   - Order: P1, P2, P3, P4, P5, P6.
   - Before each run: `df -h` and the `.ionmc-cache/reference-runs` size are checked; the cumulative signed `seconds` must allow the run inside the cap (E.1).
6. **Per run:** `list_reference_artifacts` → `materialize_reference_artifacts` → reader → delete the local copy.
7. **Grade:** `v3015_fg1.py` writes `fg1.json` (statistics only; rule E.5). Then a records commit.
8. **FG-1 outcome amendment** (dated, prospective for L1), in this plan and in D48:
   - PASS: freeze the generator configuration, the closure-step rule and the bank-build outline; D48 becomes Accepted after review.
   - Otherwise: the outcomes of D48 §1.3.

## E. Rules and gates of phase L0

1. **Cap:** REF ≤ 1.5 h in total (sum of signed `seconds`), including fallback and DEFECT re-runs. A run that would exceed it is not started (STOP).
2. **Sizing:**
   - histories N = ⌈target / P_int⌉, with targets 3000 clean events (P1-P5) and 1000 (P6);
   - P_int from rule B.2;
   - at the FG-1b boundary (2e4 events/h), 5 × 540 s + 180 s = 48 min.
   - A run reaching 1200 s is an FG-1b FAIL and is not re-run.
3. **DEFECT:** a bundle-authoring error (log line quoted, not attributable to TOPAS/Geant4) allows one corrected re-run under a dated amendment, with the earlier attempt kept. A reader/filter fault found by the FG-1d lower-side rule is a DEFECT investigation, never a re-run at P_int/2.
4. **Fallback:** if P1 fails FG-1a for a reason attributable to TOPAS/Geant4 (log line quoted):
   - P3-P6 (noEM) are not run;
   - P2 (G-QMD-EM) runs, and FG-1c/d/e are evaluated on P2 from VertexInfo with stopped-recoil accounting;
   - one fallback run P4-EM (4He + H 220, G-QMD-EM, run index 7) is allowed.
   - If G-QMD-EM also fails FG-1a, the operator question of D48 §6 is asked.
5. **Leakage control:**
   - `fg1.json` and every report carry only the FG-1 statistics of the table below.
   - For P3 (INCL), only FG-1a-e.
   - No ΔZ or multiplicity distribution is displayed or compared with any data or TOPAS result.
   - The implied Geant4 σ is a diagnostic field, never used.
   - FG-1 nodes are never L3 grading nodes, and an evaluation node within ±10 % of a pilot node is excluded.
6. **No physics claim:** no FG-1 statistic is compared with TOPAS depth results or evaluation data.

**Pilot runs and rows**

| Run | Configuration | System, node |
|---|---|---|
| P1 | G-QMD-noEM | 12C + O, 400 MeV/u |
| P2 | G-QMD-EM | 12C + O, 400 MeV/u |
| P3 | G-INCL-noEM | 12C + O, 400 MeV/u |
| P4 | G-QMD-noEM | 4He + H, 220 MeV/u |
| P5 | G-QMD-noEM | 12C + O, 60 MeV/u (not 95) |
| P6 | G-QMD-noEM | 12C + O, 800 MeV/u (rate only) |

- He 220 is case 2 and C 400 is case 4 of V3-009 (FACT P9:561).
- No node lies within ±10 % of He 200, C 350, O 350 or of 48.73 / 83.74 MeV/u (FACT P9:1211).

| Row | Runs | Criterion (verbatim from D48 §1.3) |
|---|---|---|
| FG-1a | all | exit 0; `histories_reported` = requested; 0 G4Exception blocks; 0 killed/stuck lines; noEM lists accepted |
| FG-1b | P1 (P5, P6 report-only) | clean first-interaction events/h from signed `seconds`: ≥ 1e5 PASS; 2e4-1e5 "feasible, costly"; < 2e4 FAIL |
| FG-1c | all | ≤ 6 kB per clean event; every file < 256 MiB (expected 1.2-3.6 kB [EST]) |
| FG-1d | P1, P4 | charged contamination f ≤ 2 % and f ≤ 2·f_pred, with f_pred = (n·t/2)·⟨Σ_j σ_R(Z_j, A_j, E_j)⟩ over the charged products of each clean event. σ_R: Tripathi (D47 §2) for Z ≥ 2 and the light branch for d/t; the 0041 proton table for p, with the 250 MeV value used above 250 MeV (ENG, declared; D47 limitation 24). Report-only if f_pred < 0.2 %. f < f_pred/2 → DEFECT investigation (E.3). Neutron-descendant fraction reported, not gating. |
| FG-1e | P1, P3, P4, P5 | gate: exact Σ A and Σ Z in ≥ 99.9 % of clean events. Report: ΔE and |Δp| distributions (AME2020, isomers excluded), isomer fraction, fractions above 1/5/20 MeV. |
| FG-1f | P1 vs P2 | two χ² homogeneity tests at α = 0.005 each (projectile-like ΔZ ≤ Z_P − 1 distribution; multiplicity per Z of charged products with β ≥ 0.5 β_P); P2 values from VertexInfo; statistics only |
| FG-1g | code commit | reader round-trip and event-class tests pass before any pilot data are read |


### Clarification 1 (2026-12-21, before any bundle, seed or run)

Prospective; written before any V3-015 code, bundle, seed draw or reference run. Answers Codex REVIEW-55c82c78 on
e2ddd330: the FG-1b row above grades throughput on P1 (G-QMD-noEM) only, although rule E.4 and D48 §1.3 ("FG-1f
fail") can select the G-QMD-EM route. The FG-1b row and rule E.4 stay as written; this clarification governs where
they differ. No threshold, target, seed family, node or cap changes.

(a) Selected route. The generator route that FG-1 selects is:
    - G-QMD-noEM (P1) if P1 passes FG-1a and P1 vs P2 passes FG-1f;
    - G-QMD-EM (P2) after either transition: (i) a P1 FG-1a refusal attributable to TOPAS/Geant4 (rule E.4), or
      (ii) an FG-1f failure (D48 §1.3, "FG-1f fail").
    G-INCL-noEM (P3) is never a route candidate in L0 (FG-1a-e only, rule E.5).

(b) FG-1b is graded on the selected route, with unchanged thresholds: clean first-interaction events per hour from the
    signed `seconds` of the route's 12C + O 400 MeV/u run (P1 for noEM, P2 for EM); ≥ 1e5/h PASS; 2e4-1e5/h
    "feasible, costly"; < 2e4/h route FAIL. A route FAIL rejects the TOPAS route for bank building and triggers the
    D48 §6 operator question.
    - For P2, "clean" means the D48 §1.2 event classes evaluated from VertexInfo, with stopped recoils counted, not
      required.
    - A P2 run that reaches 1200 s is an FG-1b FAIL of the EM route (rule E.2).
    - In transition (ii), the EM route can fail FG-1b although P1 passed. The noEM result does not rescue it.

(c) Throughput on the selected route: no additional measurement run is needed for the gate. P2 runs in every
    sequence: in the planned order P1, P2, …, and as the route run in transition (i). It has the same node, the same
    3000-clean-event target and the same 1200 s timeout as P1, so its signed record is the selected-route throughput
    measurement. P2 is never re-run for FG-1b (rule E.2).

(d) Projection points on the EM route. P5 and P6 are G-QMD-noEM and measure no EM-route rate. In either transition
    one rate-only run is added:
    - P6-EM: 12C + O 800 MeV/u, G-QMD-EM, 1000 clean events, run index 8 (seed 30150000 + 10·(attempt − 1) + 8,
      inside the reserved fallback indices 7..9 of section C), `timeout=1200`.
    - In transition (i) the fallback run P4-EM (run index 7, rule E.4) is also an EM-route projection point.
    Time is found inside the unchanged 1.5 h cap (rule E.1). At the 2e4/h boundary:
    - transition (ii): P1-P5 5 × 540 s + P6 180 s + P6-EM 180 s = 3060 s (51 min);
    - transition (i): P1 ≤ 1200 s (worst case, a refusal after start) + P2 540 s + P4-EM 540 s + P6-EM 180 s
      = 2460 s (41 min).
    Both leave ≥ 39 min for the DEFECT and P_int/2 re-runs of rules E.3 and FG-1d (each ≤ 540 s at the boundary). P6-EM
    is not started if the cumulative signed `seconds` plus 180 s would exceed the cap (rule E.1). The EM-route
    projection is then marked "single-node (400 MeV/u)", and no other run is shortened.

(e) Build projections (D48 §4; the FG-1 outcome amendment) use only rates measured on the selected route:
    - noEM route: P1, P5, P6;
    - EM route: P2, P4-EM (if run), P6-EM (if run).
    A rate from an unselected route never enters a projection, a scope decision or the L1/L2 budget.

(f) FG-1b on an unselected route is diagnostic only. It is reported in `fg1.json` under `diagnostic`, not graded,
    and never triggers or averts a route FAIL. This covers P2 when noEM is selected, and P1/P5/P6 when EM is
    selected.
    - If P1 is the route candidate and P2 reaches 1200 s or fails FG-1a, FG-1f is NOT EVALUABLE. The outcome is then
      "feasibility not established": no route is selected, and any further FG-1 run needs a new dated prospective
      amendment with its own budget.

(g) Consistency for transition (ii): FG-1c, FG-1d and FG-1e of the selected EM route are graded on P2 (and P6-EM for
    FG-1c), as rule E.4 already states for transition (i). The P1 values become diagnostic. For FG-1e, item (h)
    governs.

(h) FG-1e on the EM route (either transition). The gate is not weakened.
    - Data source: FG-1e is evaluated from the creation-point data (VertexInfo: initial KE, position and momentum)
      of every recorded product with ParentID = 1, not from the exit values of the phase space. Charge and
      nucleon-number balance and the ΔE / |Δp| residuals use AME2020 masses, isomers as in rule B.5.
    - Recording limit: the PhaseSpace scorer is a surface scorer. A product that stops inside the slab never crosses
      the enclosure, so neither it nor its creation-point data is recorded (D48 §1.2). On the EM route, a Σ A or Σ Z
      deficit therefore cannot be told apart from a detection loss.
    - Gate: applied as written (exact Σ A and Σ Z in ≥ 99.9 % of clean events), over the recorded ParentID = 1
      products only. No missing product is inferred, and no event is completed by a remainder.
    - Not evaluable: if the gate is not met on P2, or if the creation-point columns are absent or incomplete in P2's
      output, FG-1e is NOT EVALUABLE on the EM route. The outcome is "feasibility not established", handled as in
      (f): no route is selected, and any further FG-1 run needs a new dated prospective amendment with its own
      budget. It is never graded as a Geant4-model FAIL, and never passed by inference.
    - Cross-check: if P1 executed, FG-1e is additionally reported from P1 (no-EM) as a cross-check. It is not a
      substitute: the P1 result neither passes nor fails the EM route.

Not a clinical claim.

## F. Gates for the FG-1 outcome amendment

- Every FG-1 record is signed, and its bundle matches the frozen manifest (`--check`).
- REF ≤ 1.5 h.
- Codex review of the code, bundle, records and amendment commits.
- The independent review of the outcome amendment covers the lineage label (constructor energy split VERIFY in the 11.4.2 source) and the closure-step rule.
- If FG-1f failed, the amendment defines the CONS-6 bookkeeping for the EM route: the stopped-recoil share is booked to `nuclear_local` by the closure step, with a counter.

## G. Acquisitions

None in L0. Phase L3 lists its evaluation-role sets by acquisition id: only sets unconsumed under R4 (FACT P9:1139) plus the O2170/O2218 subentries reserved by V3-009 A-14 item (8) (metadata-only partition; D48 §2.2).

## Status

- 2026-12-21 (frozen at the V3-009 docs commit with D48, Proposed / OPEN): no code, bundle, seed or run exists. Not a clinical claim.
- 2026-12-21 (Clarification 1, section E; prospective, before any bundle, seed or run; answers Codex REVIEW-55c82c78 on e2ddd330): FG-1b is graded on the selected generator route (P1 G-QMD-noEM, or P2 G-QMD-EM after a noEM refusal or an FG-1f failure) with unchanged thresholds; one rate-only run P6-EM (run index 8) inside the unchanged 1.5 h cap in either transition; build projections use only selected-route rates; FG-1b of an unselected route is diagnostic only; on the EM route FG-1e is evaluated from the creation-point data of recorded ParentID = 1 products, without inference, and is NOT EVALUABLE ("feasibility not established") if the gate cannot be met or the data are incomplete, with a P1 cross-check that is not a substitute. No threshold, target, node, seed family or cap change. Not a clinical claim.
- 2027-01-02 (first commit of V3-015, documentation only, as A-17 (7)(vii) of the V3-009 plan prescribes; P9 line 3749, amended by the ninth dated correction, line 3771): the V3-009 merge has taken place, and V3-015 starts.
  (1) Merge. PR #97 was squash-merged by the controlled merge tool into `v3/develop` as
      bd73f8d77a2dcb27e4942a816feda24faa784a2e (commit time 2027-01-02T07:46:53Z, parent dd00c149), as an explicitly
      non-validated capability. The head is L2 = bfb9f3c21a35b0b3bca0b415ceacf047eeaabab2; it superseded L = 3d28de80
      under the ninth dated correction to A-17 (commit 132c0b27). The trees of bd73f8d7 and bfb9f3c2 are both
      b166fc3405ba94df25ca67db55250d0037e9aafa, as A-17 (7)(vi) requires. The branch
      `task/v3-009-nuclear-reaction-cross-sections-and-projectile-fragmentation` is preserved with head L2. This plan
      and D48 are part of that tree, so step D.2 is done: the V3-015 worktree was created from bd73f8d7.
  (2) Gates of L2, which could only be recorded after the merge (A-17 (7)(iv)):
      (a) Signed Codex review REVIEW-5289f63ca53440b6bc74ec0ee313c7fb, gpt-6.2-sol, signed 2027-01-02T03:47:47Z: PASS,
          one minor finding, the docstring at `validation/scripts/nuclear/v3009_grade.py:5`. It is not fixed and is left
          to the separate task V3-INFRA-011 (candidate). (L itself: REVIEW-cd009351ab5d4559beacad7e2b190f2e, PASS,
          two minor findings.)
      (b) Section E item 2 of the V3-009 plan, by an independent reviewer agent: final-head review of L, "VERDICT:
          FINDINGS" (seven text findings, disposed of in the ninth dated correction); delta review of L2, "VERDICT:
          PASS".
      (c) Full CI-equivalent suite at the clean L2, log 20270102T034510Z-ci-equivalent-l2: 11 failed, 7750 passed, 36
          skipped, 17 deselected, 3 xfailed, 6 errors. The 17 failure and error ids are those of the baseline, the FX41
          suite 20270101T231140Z-ci-equivalent-a17-fx41: 16 data-gated ids of `tests/ionmc/test_ion_em_p1c.py` and
          `tests/ionmc/test_steps_v13.py::test_predictions_reproduce_from_the_committed_inputs`.
      (d) Validation record VAL-20270102-071524-760B07 (passed); push 6b0974be..bfb9f3c2 at 07:16Z.
      (e) CI run 53264987110 on bfb9f3c2, fully green: docs, pre-commit, tests (0) 29 min, tests (1) 12 min, tests (2)
          18 min (step "Run lightweight tests"; job times within seconds), each of the three with the step
          "Require the pull request base for REG-4", and the aggregate job
          tests.
  (3) Pre-merge step C1 (A-17 (7)(vi)), log 20270102T074643Z-c1-premerge-removal: the 21 files of the seven intervention
      directories IR-20261228-115903-3320F7, IR-20261229-045930-85809F, IR-20261229-071957-21C192,
      IR-20261229-142345-CE7221, IR-20261230-102001-108941, IR-20261231-093810-B7A766 and IR-20270101-193635-650E52 were
      compared byte for byte with the committed copies at L2. All were identical, and the seven directories were removed
      from the primary checkout under the operator's answers to the last two requests. The directory of B7A766 also held
      two empty harness directories (`.claude/.cc-writes`) without a file. The primary checkout was then clean on
      `v3/develop` dd00c149.
  (4) Limitation: the CI run of the squash commit. A-17 (7)(vi) requires the CI run of bd73f8d7 on `v3/develop` to be
      green. `.github/workflows/ci.yml` is triggered by a push to that branch, but no controlled tool shows such a run
      from the sandbox: `inspect_task_ci` serves only the pushed head of a task branch with an open pull request, and the
      GitHub CLI is not permitted. The condition is NOT VERIFIED and is not declared met. What is known: the pull-request
      run 53264987110 tested the merge of bfb9f3c2 into dd00c149, and the tree of that merge equals the tree of bd73f8d7.
      This is no observation of the run on `v3/develop`. If that run is found not to be green, A-17 (9) applies: no
      V3-015 code, bundle or run starts until a dated entry explains it. The same holds while the run is not observed: step D.3 does not start before its result is recorded here. The operator is asked for it by an intervention request.
  (5) Full suite at the merged state bd73f8d7, log 20270102T075242Z-ci-equivalent-merged, compared with the baseline of
      (2)(c): 26 failed, 7726 passed, 45 skipped, 17 deselected, 3 xfailed, 6 errors in 3:25:53. The 32 failed or
      errored ids are the 17 ids of the baseline plus 15 NEW ids, all in `tests/ionmc/test_v3_009_a12_candidate.py`
      (2), `test_v3_009_a13_selector.py` (7), `test_v3_009_b1_script.py` (1) and `test_v3_009_c3_preflight.py` (5). No
      id vanished. All new ids have one cause (13 name it in the log; two c3_preflight ids show a KeyError that follows from the refused K units): the A-12 candidate table
      `nuclear-ion-a12cand-d89fb4213fd1bfdb78f5b6d662fa7b2a5877002ce60c2b75fca3202d95587f8a` was not in the rebuilt
      cache of (6), and under the logged runner's `IONMC_REQUIRE_DATA=1` and `IONMC_LV_TIER=1` the tests that need it
      run and fail instead of skipping. These ids are environment findings of the rebuilt cache, not a change of the merged
      tree: the tree equals the one of L2, and the same ids passed in the suite of (2)(c) with the former cache.
      A new failure id brings A-17 (9) into force; this entry is the dated explanation it requires. Remedy: the
      candidate table was rebuilt into the cache by `ionmc.nuclear.ion_a12_candidate.build_candidate_a12` (log
      20270102T111941Z-v3015-cache-build-a12-candidate; the identical table id d89fb421…; 73 s), and the four files
      were re-run under the same runner and environment: log 20270102T112105Z-merged-rerun-a12-a13-b1-c3, 387 passed,
      1 xfailed, 0 failed, 0 errors in 17:56, which includes all 15 ids. The full suite was not repeated; the 17
      baseline ids are unchanged (16 data-gated `test_ion_em_p1c` ids and the `test_steps_v13` tree pin, see (2)(c)).
      A vanished id would need a dated explanation too; none vanished.
      Skips: 45 against 36. Nine tests that passed in (2)(c) were skipped here and were not part of the re-run, so they
      have not run at the merged state. Seven lack local data that went with the V3-009 worktree: host-run records
      (`test_v3_009_b2.py` 1, `test_v3_009_c3_seal.py` 3), the sealed campaign-1 table and the campaign-1 shard records
      (`test_v3_009_capprobe.py` 2) and the 52 TOPAS run directories (`test_v3_009_topas_records.py` 1). Two
      (`test_perf_calibration_smoke.py` 1, `test_perf_propose.py` 1) need an earlier commit of
      `benchmarks/transport/perf_calibration.py`, which the squashed history does not have; a cache rebuild does not
      restore them. The nine skip reasons are logged: 20270102T114332Z-merged-skips-nine (9 skipped, same runner and
      environment). They are no failure ids under A-17 (9) and are recorded as a coverage gap. The seven data-dependent
      tests are expected to run again once the host-run records, the campaign-1 artifacts and the TOPAS runs are
      materialized again from the host-runner archive and the reference-engine artifacts through the controlled tools;
      that restoration and a logged re-run of the seven are a later dated entry, not a condition of this commit, and are
      done before any V3-015 step that reads that data. Whether all of it is still available there has not been checked
      for this entry; anything that cannot be restored is recorded in that later entry.
  (6) Worktree and cache. The V3-009 worktree was retired through the task manager after the merge (clean; branch
      preserved). Its ignored cache and virtual environment went with it. The V3-015 cache was rebuilt from the v3-005b
      cache, the eight re-materialized datasets and a rebuilt default nuclear-ion table, table id
      d882c587a07ef61e31aa60e1f979604066df15ab12256c363c3203a6b556d095 (log
      20270102T075045Z-v3015-cache-build-nuclear-ion). The A-12 candidate table was missing from that rebuild and was
      added after the suite of (5), see there. The suite of (5) ran with this rebuilt cache, the one of (2)(c) with
      the former V3-009 cache. Lesson for later worktrees: retiring a worktree deletes its cache; back it up first
      (ion tables including the candidate and the sealed campaign-1 table, host-run records, shard records, TOPAS runs).
  (7) PR text (A-17 (7)(v); optional according to the operator's answer to IR-20261231-093810-B7A766). The title proposed
      there was not used: the subject of bd73f8d7 is "V3-009: nuclear reaction cross-sections and projectile
      fragmentation for He/C/O with transported secondary ions, distal fragment dose and mixed-field LET (decision 0047)
      (#97)" and does not say "non-validated". The PR description was not inspected for this entry. The label is carried
      by decision 0047, the notices and the messages of L and L2, which the body of bd73f8d7 contains.
  (8) Authority, verbatim. Answer to IR-20261230-102001-108941, resolved 2026-12-31T00:10:07Z: "Following integration, prioritize the feasibility investigation and development of the precomputed fragmentation event library proposed in decision 0048 (V3-015). Autonomously determine the appropriate technical approach. Continue investigating nuclear attenuation discrepancies independently where necessary."
      Answer to IR-20261231-093810-B7A766, resolved 2027-01-01T12:35:10Z: "Subsequently prioritize V3-015 as previously instructed."
      Answer to IR-20270101-193635-650E52, resolved 2027-01-01T20:56:53Z: "Resume the autonomous development loop and proceed with the previously authorized integration and subsequent V3-015 work when eligible."
  (9) State of V3-015. Decision 0048 stays Proposed / OPEN until the FG-1 outcome amendment, and no library arm inherits
      evidence from this merge. No V3-015 code, bundle, seed or run exists, and sections A to G and Clarification 1 are
      unchanged. The next step is D.3, the code commit, subject to (4) and (5). No V3-009 row, verdict, tolerance, table,
      default or record changes; section F of the V3-009 plan stays unmet, and the merge satisfies no requirement.
      Not a clinical claim.
- 2027-01-02 (second commit of V3-015, documentation only; dated clarification of the first-commit entry above, answering Codex REVIEW-fbe49c552018419f980b7d1fc45118fc on 3e685c50, verdict changes_required; nothing above is rewritten):
  (1) Restoration of the skipped tests, per test (corrects the expectation in items (5) and (6) above, which named no
      evidence). Checked on 2027-01-02 from this worktree:
      (a) Git objects. The historical V3-009 commits the tests resolve (14497245 for the campaign-1 summary; de0c2a15, 96720385 and eb64e763 for the TOPAS records) are present
          here, although none is an ancestor of the squash commit: the task branch
          `task/v3-009-nuclear-reaction-cross-sections-and-projectile-fragmentation` is preserved in the shared
          repository and `git cat-file -e <sha>^{commit}` succeeds for all four. The squash commit itself carries none
          of that history; a fresh clone without the task branch would not resolve them.
      (b) Host-run records (`test_v3_009_b2.py` 1, `test_v3_009_c3_seal.py` 3). The V3-009 archive persists:
          `list_host_run_records` for V3-009 returned 401 runs with records available. `materialize_host_run_records`
          writes into the cache of the task that owns the archive, and that worktree is retired: a call for V3-015 with
          the V3-009 run id RUN-20261206T043458Z-c5e50a26 failed (tool error), as did `list_host_run_records` for
          V3-015. No controlled path from V3-015 to those records exists today. The four tests stay skipped until one
          exists; the options are an infrastructure follow-up that serves another task's signed records read-only, or a
          task-manager command that re-attaches a worktree to an existing task branch (today `create` refuses an ID whose
          branch exists). Both need an infrastructure change; neither is attempted here or is a V3-015 step.
      (c) Campaign-1 shard records (`test_v3_009_capprobe.py` 1, `validation/generated/*/v3009/evidence/*-s0.json`)
          and the sealed campaign-1 table ca653279… (`test_v3_009_capprobe.py` 1). The shard records are published host-run outputs. The
          record tool exports only record.json and the input manifest, so no controlled path to them is known, not even
          for V3-009. That test also needs the sealed table. The sealed
          table is a derived table of the campaign-1 builder path (the legacy loader); its rebuild recipe was not
          identified for this entry. Both tests stay skipped.
      (d) TOPAS runs (`test_v3_009_topas_records.py` 1, 52 reference-engine runs under `.ionmc-cache/reference-runs`).
          `list_reference_artifacts` and `materialize_reference_artifacts` work from V3-015: `record.json` of
          REF-b0f042348b128d68ad08-da6e0742 (3730 bytes, source SHA eb64e763) was materialized as a probe. The 52 runs
          are expected to be restorable this way (one file of one run was tested); that restoration and the logged re-run of this test are a later dated entry.
      (e) `test_perf_calibration_smoke.py` 1 and `test_perf_propose.py` 1 need an earlier commit touching
          `benchmarks/transport/perf_calibration.py`; the squashed history has none. Not restorable by any cache step.
      (f) Separation. Seven are reproductions of historical V3-009 evidence that need local data; CI skips them for
          lack of it. Two (e) are regression tests of the calibration scripts that need earlier history; the shallow CI
          checkout and the squashed history do not have it. All nine also execute code of the merged tree, and that code
          path was not exercised at the squash commit. Their last passing run is the suite at L2 (identical tree); it is
          historical evidence and is not counted as a run at the squash commit. The merged-tree comparison of item (5) above rests on the 17 baseline ids
          and the 15 explained ids; the nine skips change neither. The sentence of item (5) above ("expected to
          run again once … materialized again … through the controlled tools") holds only for (d).
  (2) Clean-primary precondition for the V3-015 integration. IR-20270102-075729-D784C2 was generated in the primary
      checkout, where its directory is untracked; its committed copy is in 3e685c50. Before `merge_task_pull_request` is
      called for V3-015: every untracked intervention directory in the primary checkout is compared byte for byte with
      its committed copy on the task branch, including the resolution once it exists, and removed only after that check
      and under the operator's authorization, as the C1 step of the V3-009 integration did; any difference is a STOP.
      The authoritative request and its resolution live in the intervention store of the controlled tool; the committed
      copies are the branch's record. The merge is not called while the primary checkout is dirty.
  (3) Times in `request.json` of IR-20270102-075729-D784C2 (file preserved unchanged). The attempt recorded as "tool
      result at about 08:05Z" preceded the request's creation at 07:57:29Z; "08:05Z" is an estimate error, and the order
      is fixed by the request quoting that attempt's failure text. The 07:44Z `inspect_task_ci` observation of the V3-009
      head was made before the merge (07:46:53Z), while PR #97 was open; the 07:55Z `inspect_task_pull_request` result
      (pr: null) was made after it. The approach label "after the merge" therefore applies to the 07:55Z result only. The "about 15 minutes" of
      the budget field is also an estimate; the merge and the request are 10 min 36 s apart.
  (4) State. No V3-015 code, bundle, seed or run exists; D.3 does not start before the develop-CI result is recorded
      (item (4) of the first-commit entry). Not a clinical claim.
- 2027-01-02 (third commit of V3-015, documentation only; the operator's answer to IR-20270102-075729-D784C2, and the
  consequences for items (4) and (9) of the first-commit entry):
  (1) Answer, verbatim (paragraph breaks removed), resolved 2027-01-02T12:02:02Z through the intervention tool: "In response to
      IR-20270102-075729-D784C2, Option A. The GitHub Actions CI workflow triggered by the push of
      bd73f8d77a2dcb27e4942a816feda24faa784a2e to v3/develop completed successfully. Run ID 53268108396. All six jobs
      passed. The PR title and description remain without the proposed A-17 updates. Authorize removal of this
      intervention's untracked directory from the primary checkout after verifying byte-identical committed copies,
      including the resolution. Record this response and resume the autonomous development loop, proceeding with
      V3-015." The copies of `request.json` (the tool changed only `status` and added `resolved_at_utc` and `response_file`) and `response.json` are committed with this entry
      under `reference_requests/interventions/IR-20270102-075729-D784C2/`; `README.md` is unchanged by the tool and
      still reads "Status: open".
  (2) A-17 (7)(vi). The operator reports the develop-branch run of bd73f8d7, run id 53268108396, as completed
      successfully with all six jobs passed. The condition is recorded as MET on the operator's report; the run was not
      observed from the sandbox, and the report is the record. With item (5) of the first-commit entry and the second
      entry, no A-17 (9) condition remains open: the 15 new ids are explained, and the nine skips are no failure ids.
      Step D.3 may start after this commit has passed its gates (Codex review, validation record, push, pull request, CI).
      D.3 reads no V3-009 host-run record, shard record or TOPAS run, so the restoration of item (1) of the second entry
      stays a later dated entry and does not precede D.3.
  (3) PR text. Item (7) of the first-commit entry stands: the operator confirms that the title and description of PR #97
      were not changed. The label is carried by decision 0047, the notices and the commit body of bd73f8d7.
  (4) Removal. The operator authorizes the removal of the untracked directory of this request from the primary checkout
      after byte-identical verification of the committed copies including the resolution. It is done after this commit,
      with a logged comparison of the three files against this commit, and is recorded in the next dated entry. Item (2)
      of the second entry (clean-primary precondition) is satisfied for this request only once that comparison and removal are recorded.
  (5) Disclosure. The `operator_note` field of `response.json` says the answer was pasted "at about 12:30Z"; the
      resolution timestamp in the same file is 12:02:02Z, and the note's time is an estimate error: the answer was pasted between the commit 13551da (11:59:31Z)
      and that timestamp. The file
      is preserved as written.
  (6) Corrections to the second entry, answering Codex REVIEW-8b7b261d06294d7f922130f970b8cb87 on 13551da
      (changes_required; one important, one minor finding):
      (a) Item (2) of the second entry says the authoritative request and resolution "live in the intervention store of
          the controlled tool". That is wrong. Both intervention scripts use the primary checkout itself:
          `infrastructure/interventions/request_intervention.py:16` and `resolve_intervention.py:12` set the request
          root to `reference_requests/interventions` under the repository root, and `resolve_intervention.py` locates
          a request by its directory there (line 32). There is no separate store; telemetry records the request id, category and summary, but neither the full request nor the response.
          Rules from here on: an OPEN request is never removed from the primary checkout, because the resolution needs
          its directory; removal follows resolution and the byte-identical check of the committed copies including
          `response.json`. Before `merge_task_pull_request` is called for V3-015, the primary checkout is verified clean
          and on `v3/develop` by a logged `git status --porcelain` and `git branch --show-current`, because the tool
          squashes the pull request on the remote first and only then runs `sync_develop`
          (`infrastructure/tasks/task_integration.py:584-600`, called at line 659), which refuses a dirty checkout or another branch after
          the remote squash has happened. An open V3-015 request therefore blocks the merge until it is resolved, copied, committed and removed. If
          `sync_develop` refuses after the squash, work stops: the cause is recorded, a resolved directory is removed
          only after a byte-identical check against the squash commit and under the operator's authorization, an open
          one is not removed, and then the fast-forward is repeated.
      (b) Item (1)(d) of the second entry: the probe run REF-b0f042348b128d68ad08-da6e0742 is the separate P-FILT smoke
          run, whose id is not in `validation/results/nuclear/v3-009/topas-evidence-runs.txt`. The probe shows only that
          V3-015 can read reference artifacts of a V3-009 run. Restoration of `test_v3_009_topas_records.py` needs the
          complete artifacts of the 52 runs listed in that file, at the commits named there; the test also reads the
          committed P-FILT summary.
  (7) State. No V3-015 code, bundle, seed or run exists. Next: D.3, the code commit, prepared by a planning read of
      sections B to E and Clarification 1. Not a clinical claim.
