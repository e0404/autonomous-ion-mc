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
