# 0047 — Nuclear reactions and projectile fragmentation of 4He, 12C and 16O with transported secondary ions, distal fragment dose and mixed-field LET (python reference backend)

- Status: Accepted (frozen with plan `validation/plans/v3-009-acceptance.md`, 2026-11-30). The frozen text is the S1
  fix 5 commit (before any result; §14 number densities edited in place by S1 fix 5, Codex REVIEW-24254c94 on
  6da7a28a; §14 target selection edited in place by S1 fix 4, Codex REVIEW-7bbfe4f6 on
  0f335aea; §4 step 3, §5 redraw pointer, §9 and §14 edited in place by S1 fix 3, Codex
  REVIEW-37ba6163 on 2f1e4db9; A-1, §3, §4, §5 and §6 by S1 fix 2, Codex REVIEW-7d2bba30 on 61b1dfc1; earlier: §1, §6, §9, §10, §14 and the limitations were revised by S0 fix 1 (Codex
  REVIEW-1bf94046 on 87ec5487), §6, §14 and the limitations again by S0 fix 2 (Codex REVIEW-d852aff8 on 53d8ac00) and §6, §14 and limitation 3
  by S0 fix 3 (Codex REVIEW-1a02f206 on c58d9817),
  without history notes (plan Status records the changes). Later changes are dated amendments; earlier
  text is kept. Not a clinical claim.
- Amended 2026-11-30 (A-1, S1 fix 1, Codex REVIEW-b93a6315 on 0a6d5ef3; prospective, before any table build):
  branch and role rule of the Tripathi formulas (§2; see Amendments).
- Amended 2026-11-30 (A-2, S2b; prospective, before any evidence sample): QUAL-6 outcome; the partial cross sections
  are "NUCFRG2-type (transcribed, not reproduced)" (§3; see Amendments).
- Amended 2026-11-30 (A-3, S3 preparation; prospective, before any sample): kinematic closure boost replaces the fixed
  parallel shift (§4 step 3, §5; see Amendments). Dated S2c clarifications in §2 and §3.
- Amended 2026-11-30 (A-4; prospective, before any sample): calibration factors apply at E/A ≥ E_lo with a linear
  fade-out to 1 at E_lo/2 (§3; see Amendments).
- Amended 2026-11-30 (A-5; prospective, before any evidence sample): EVT-5(c) is a recorded diagnostic after its first
  execution failed (see Amendments; limitation 12). [Superseded 2026-11-30 by A-5 revised: the EVT-5(c) FAIL stands as a
  gating FAIL; replacement discriminator EVT-6.]
- Amended 2026-11-30 (A-6; prospective, before any evidence sample): the closure boost acts on the light-piece
  (participant) system only; the projectile-like fragment keeps its projectile-frame Fermi draw (see Amendments).
- Amended 2026-12-08 (A-7; prospective, before any campaign-2 sample; it replaces the outline of the same day): campaign 2
  of the evidence after the campaign-1 CONS-5 fail-closed (see Amendments).
- Amended 2026-12-15 (A-8; prospective, after the campaign-2 grading, before any Phase-B1 code): operator
  disposition B (IR-20261215-104439-4BBA08); warp-cpu float64 ion nuclear transport with parity and performance
  qualification before any further campaign; the Python-only and "warp untouched" statements of §1, §10, §14,
  Preserved obligations and limitation 6 are superseded for warp-cpu float64 on this branch (see Amendments).
- Amended 2026-12-21 (pointer only; no 0047 text, row, record or verdict changes): the Rejected alternative "Geant4
  QMD/BIC/INCL tables as construction" (§3, Rejected alternatives) is reconsidered in decision 0048 (Proposed / OPEN,
  pending feasibility gate FG-1) for an explicitly selected, lineage-labelled library arm only; the exclusion stays in
  force for the default table and the current model (operator response IR-20261220-163255-DFBCA9).
- Amended 2026-12-21 (A-14; prospective, before any data-side value; mirror of the plan amendment): the frozen A-11
  discriminators D1 (H1, alpha/p above T_mid) and D2 (H2, theta_rms of fast Z = 1 fragments) become evaluable for 12C
  from the EXFOR O2170 energy-resolved spectra (operator Option C to IR-20261220-163255-DFBCA9; acquisitions
  baefd4e7… and 18b290ae…, role evaluation, CC-BY-4.0); choices C1-C12 are fixed in the plan, outputs go only under
  `validation/results/nuclear/v3-009/b2-a14/`; the A-13 item (13) hold stays until the A-14 disposition record exists;
  no model, table, row, tolerance or verdict changes by this note. Not a clinical claim.
- Later validation outcome (2026-12-21, A-14 results; mirror of the plan Status entry): on EXFOR O2170 (12C at 94.6 MeV/u) H1 = FIRED and H2 = NOT_FIRED (12C only; 4He and 16O NOT_EVALUABLE). D1 = σ(4He)/σ(p): C+C data 0.692 vs model 1.746 (d 1.523 > 0.409), C+O data 0.652 vs model 0.0773 (d 0.881 > 0.571); D2 θ_rms,win agrees within 0.15. Records `validation/results/nuclear/v3-009/b2-a14/{d1-a14,d2-a14,triggers-a14}.json` (commit 5e9990a2). A-14 writes no hold disposition in a FIRED row; the correction required by A-11 (6) and the disposition are decided by a follow-up amendment (A-15) before any campaign-3 rehearsal. The model's light-fragment α/p yield ratio is therefore an open defect of this decision for 12C (opposite sign on C and O targets). Not a clinical claim.
- Amended 2026-12-22 (A-15; mirror of the plan amendment): H1-12C FIRED and uncorrected; disposition `no_model_change` under A-14 (4) (i)-(iv) recorded in `validation/results/nuclear/v3-009/c3/hold-disposition.json` (sha256 3710f5ad…, review REVIEW-acabeaba, records commit 252bc071); the A-13 item (13) hold is cleared by the Status marker of 2026-12-22; limitation 26. Not a clinical claim.
- Later validation outcome (2026-12-29, A-13 campaign 3; mirror of the plan Status entries of 2026-12-29): campaign 3 was graded once at f3e3341f (fresh blind cases He 200 / C 350 / O 350 MeV/u, depth and 2 cm THIN; baseline arm B = default table d882c587, candidate arm K = d89fb421 for C and O only). Records `validation/results/nuclear/v3-009/c3/main-c3.json` (sha256 dd635d36703345d37cd27803e9f3d22edf6cad4a2c1686c4146c3d2a6ca31fc3) and `thin-c3.json` (sha256 8f0329150682665313bd33b6b463f6d67be1f487394b2da8d183352aad03f79e), records commit 4cab812c; every verdict is final. CONS-5 as recorded: FAIL in main-c3, because the three units c3-tdfulln-He, -C and -O carry the violation "no_counters" (the other 25 units are within bounds); PASS in thin-c3 (8 units). Disclosed grader DEFECT (plan A-13 clarification 15; Codex REVIEW-9a72984148fc4425b5195946dddc7dca): these three units are nuclear-off and exempt by A-13 clarification 4 (b), but the grader's exemption expected control "none" where the sealed summaries carry "nuclear-off"; the records stand and are not regenerated, the three TD-FULL-N controls were not compared with TOPAS, and whether they fail as required is not known. Row outcomes, 64 components in main-c3: 48 "non-discriminating", 7 "non-discriminating (no K arm: no K evidence)", 1 "non-discriminating (cannot support K: A-15 (5))", 1 "non-discriminating (pre-label, item (6))", 1 "non-discriminating for K (no a-priori predictor)", 3 "K contradicted vs TOPAS" (BUILD-Z-C-z3-p0.25, BUILD-Z-C-z3-p0.5, BUILD-Z-C-z4-p0.95) and 3 "NOT PROVEN — control not discriminating" (TD-FULL-N-He, -C, -O; control invalid); 15 components in thin-c3: 12 "non-discriminating" and 3 "non-discriminating (no K arm: no K evidence)"; none is "K supported vs TOPAS". All 21 controls that were compared fail as required. Arm B: ATT He, C, O FAIL; BUILD-Z passes 2 of 4 (He), 15 of 20 (C) and 9 of 28 (O) components; DIST He, C, O FAIL; LAT-FRAG He PASS, C and O FAIL; TD-FULL-N He and C pass, O fails (all three NOT PROVEN); THIN, THIN-PA and THIN-PV: He Z = 1 fails, C Z = 5 passes and Z = 4 fails, O Z = 6 passes and Z = 7 fails. Arm K: ATT C and O FAIL; BUILD-Z passes 13 of 20 (C) and 9 of 28 (O); DIST C PASS, O FAIL; LAT-FRAG C and O FAIL; TD-FULL-N C passes, O fails (both NOT PROVEN); THIN, THIN-PA and THIN-PV as for arm B. Default switch (A-13 (11)): no switch. No component supports K (condition (b)) and three contradict it (condition (c)); each decides this without CONS-5 and without any TD-FULL-N row. The default stays d882c587; K stays an explicitly selected candidate, "single-node", "same-technique", K1 UNVALIDATED. Keeping the default is not a validation of it. Reading (A-13 (10)): TOPAS agreement is not data validation, and a K-arm FAIL against TOPAS does not falsify K physically; the cross-section evidence for K stays single-node, same-technique, 113-241 MeV/u. Domain disclosure: K2 evidenced at 113-241 MeV/u only; the C 350 MeV/u entrance path is a K extrapolation (A-13 (6)). Seen-adjacent references: TD-FULL-N at He 200; TD-FULL-N, DIST and LAT-FRAG at O 350. H1 caveat: H1-12C FIRED and uncorrected (A-14, A-15; 12C only; 4He and 16O NOT_EVALUABLE; limitation 26); the campaign-3 verdicts apply to the uncorrected model, and K-arm differences in BUILD-Z-C Z = 1, 2 components are not evidence on alpha/p. Plan §F: baseline gating rows FAIL, so the integration criterion "every gating row PASS" is not met; every campaign-1/2/3 FAIL is retained, and integration of PR #97 needs the operator decision of A-13 (17). Not a clinical claim.
- Later validation outcome (2027-01-02, merge disposition; plan amendment A-17 and its nine dated corrections; no model, table, row, tolerance or verdict changes by this note): Operator decision IR-20261230-102001-108941 (Option A) and plan amendment A-17 authorize the merge of PR #97 as an explicitly non-validated nuclear interaction capability, on condition that its remaining gates are met; the completed merge is recorded at the checkpoint of A-17 (7)(vii). Section F is not met. • The capability is not validated against measured data, and it did not reach the acceptance target of agreement with the specified TOPAS configuration. TOPAS agreement is not data validation. • Campaign 3, default table: ATT, BUILD-Z, DIST and THIN FAIL for He, C and O; LAT-FRAG PASS for He and FAIL for C and O; TD-FULL-N NOT PROVEN for all three ions; CONS-5 FAIL as recorded in main-c3 (disclosed grader defect). All campaign-1 and campaign-2 FAILs stand. • The post-hoc evaluation of the three nuclear-off controls (A-16) is non-binding and changes no verdict. • The default table stays d882c587. K (d89fb421) is not adopted: no component is "K supported vs TOPAS" and three BUILD-Z-C components are "K contradicted vs TOPAS", which does not falsify K physically. Keeping the default is not a validation of it. • H1-12C FIRED and uncorrected: the 12C alpha/proton split deviates from held-out thin-target data (EXFOR O2170, 94.6 MeV/u; too alpha-rich on carbon, too proton-rich on oxygen); 4He and 16O were NOT_EVALUABLE. • H3-16O and H4-16O FIRED and uncorrected: the 16O cross sections are uncalibrated. H5 FIRED and deferred: the nuclear attenuation of fragment protons is not modelled. • H4-12C FIRED and uncorrected: in the default table the charge-changing cross sections of 12C are higher than held-out measured data at 4 of 4 nodes, by 42 % on hydrogen (290 and 400 MeV/u; data derived from CH2 minus C) and by 16 % (290 MeV/u) and 17 % (400 MeV/u) on carbon, against allowances of 7 to 13 % (`validation/results/nuclear/v3-009/b2/d4.json`; data set S3, Zeitlin et al., Phys. Rev. C 76 (2007) 014911). The one held-out node on water (168 MeV/u, statistical error only; `b2/a12.json`) is exceeded as well, by 11 % against an allowance of 7.5 %. Candidate K, the only drafted correction, is not adopted and was not graded at the four nodes of `b2/d4.json` (decision 0047, limitation 27). • H3-12C and H3-4He are FIRED in the record for a documented transcription choice (A-12 (1)) only; no comparison with data could be evaluated for them. • TD-FULL-N-O in campaign 3: the recorded verdict is NOT PROVEN, and the comparison itself is outside the tolerance: R20 - R80 is 19.0 % larger than in TOPAS with the default table and 21.5 % larger with K, tolerance 10 %; R80 is within tolerance. • Campaign 2, blindness: TOPAS point values of cases 1 to 13 had been displayed before that campaign (R80, survival at x* and R20 - R80 of the depth cases 1 to 10, the thin-target partials of cases 11 to 13). The records mark only cases 8 to 10 as seen-reference for TD-FULL-N, as the pre-registered rule says; the label blind for TD-FULL-N at cases 1 to 7 and for THIN at cases 11 to 13 does not make them blind evidence. For these two rows only the cases 16 to 21 were blind. • QUAL-6 FAIL: the partial cross sections are transcribed, not reproduced against the printed source values. • Backend qualification (python and warp-cpu float64) is not physics evidence; warp-cuda is refused. • The ledger statuses are unchanged, and the release cannot claim ion nuclear capability. • The next task is V3-015 (decision 0048), whose results will not close any FAIL of this model. • The other TOPAS-graded rows of campaign 1 were not evaluable, because CONS-5 failed; they count as unmet, not as passed. • The label evidence_class is assigned from the physical definition of the materials and the voxel densities since FX35; new ion + nuclear results, their report and the capability report carry the status unvalidated. • The list of every gating row with its last recorded verdict and commit, the operator's answers and the open items are in the two plan Status entries of 2027-01-02. Not a clinical claim.
- Task: V3-009. Base: `v3/develop` 7ecce78a (V3-007, decision 0046) plus the housekeeping commits a31f3558 and
  f2e17beb on the task branch.
- Affects: physics (new ion nuclear model), data (new derived table family), species registry (appends), stopping
  model registry (new model id), energy bookkeeping (new columns), capability contract, persisted format
  (`ionmc.result` 1.2), influence memory rule. **Warp kernels, the proton nuclear model of decision 0041 and every
  existing stopping spec stay unchanged.**
- Builds on: 0037 (Philox encoding, int64 accumulators), 0040 (LET definitions, species-partial recombination,
  exclusion convention), 0041 (proton nuclear model, table registry pattern, energy balance), 0043 (ion EM transport,
  ion domains), 0044 (stopping registry, immutability), 0045 (capability contract, schema versioning), 0046
  (influence matrices, species-axis reservation).
- Markers: **FACT** (read at f2e17beb, file:line), **ENG** (engineering choice of this decision), **VERIFY**
  (a constant or claim that is not verified at a primary source; it is a verification row of the plan, not a frozen
  value), **[M]** (literature value quoted from `docs/research/nuclear-physics.md` = R, not verified).

## Problem

V2-ION makes carbon nuclear interactions, attenuation, fragmentation, transported secondary ions and distal fragment
dose central release requirements, and the ledger suite S-PHYS-OXYGEN requires oxygen range, attenuation,
charge-resolved fragment build-up, distal fragment dose and mixed-field LET inside a declared domain
(`validation/requirement-ledger.md:20`). Today every ion source with `nuclear=True` fails closed
(`src/ionmc/config.py:1590-1596`).

## Context (FACT at f2e17beb)

- Lift points: `config.py:1590-1596` raises `fail(...)` for z ≥ 2 with nuclear; `fail` returns
  `UnsupportedCombinationError` (`src/ionmc/_validate.py:14-16`); the capability text is
  `src/ionmc/simulation.py:535-540`. Contract: `stopping.species_transported` adds only the deuteron for nuclear runs
  (`src/ionmc/contract.py:587-591`); the nuclear-options row (`contract.py:648-661`).
- Ion domains (decision 0043 §5, `decisions/0043-ion-em-transport.md:689-697`): 4He 50–250, 12C 80–430,
  16O 100–430 MeV/u; mixed-field LET deferred to V3-009 (`0043:686-687`); species append-only (`0043:684`).
- Species registry: append-only, ids 0–6 = proton, deuteron, triton, helium3, alpha, carbon12, oxygen16, pseudo 64
  `nuclear_local` (via plan verification note m-verification row 14: `src/ionmc/species.py:37-61`);
  `producible()` raises for nuclear with a non-proton source (`src/ionmc/species.py:105-121`, read).
- Proton nuclear: interactions of the PRIMARY proton only (`src/ionmc/transport/reference.py:1110-1112`), energy
  guard `reference.py:1043` (m-verification row 13). Per-history stack `MAX_PARTICLES = 32`
  (`src/ionmc/transport/channels.py:105`, shared with warp), overflow counters `genealogy_overflow` /
  `queue_overflow` (`src/ionmc/transport/tally.py:86-94`; m-verification rows 9–10).
- Tallies: `TALLY_NAMES`, `NUCLEAR_TALLY_NAMES` with `nuclear_alpha_local` a sub-term of `nuclear_local`, and
  `ION_COUNTER_NAMES` mutually exclusive with nuclear today (`tally.py:97-119`; m-verification row 11).
- Stopping: the default `bethe-ionmc-v1` domain is p, d, α, 12C, 16O, 1–500 MeV/u
  (`src/ionmc/physics/stopping_models.py:46`; decision 0044:156); specs are immutable and evidence is keyed by
  `spec_sha256` (0044:128-134); out-of-domain species raise, "no extrapolation, no fallback model" (0044:210-213)
  (m-verification row 3).
- LET water row: decision 0040:409-414 records that the scorer looks the water row up with total kinetic energy while
  the row is indexed per nucleon. At HEAD the transport tables put every row, the water row included, on the
  projectile's total-kinetic-energy axis: `src/ionmc/transport/tables.py:24` and the water grid
  `wgrid = ln(E/A grid) + ln A` (`tables.py:310-312`, `e_min_mev = energy_per_u[0]·a` at `tables.py:326-327`), so the
  lookup with total E is consistent for the primary ion's own row. The reference scorer accepts only species 0 and 1
  (`src/ionmc/transport/scoring_ref.py:98-106`, raises "no water row for species id"), and the species is passed only
  on the nuclear path (`reference.py:1347-1350`). Consequence: fragments need their own water rows on their own
  total-E axes; S3 adds them with CI row LET-2.
- Influence: decision 0046 reserves a species axis with its own memory rule and a MINOR schema version
  (0046:193-194; memory rule 0046:126-141; m-verification rows 5–6).
- Python ion throughput (smoke 2026-11-30, not evidence; seed 909; EM only, MCS on, 200 histories, whole process):
  α 880 MeV 1.9 hist/s, 12C 4800 MeV 1.4 hist/s, 16O 6400 MeV 1.6 hist/s; proton nuclear python 42–64 hist/s
  (`validation/results/transport/README.md:167`). This rate, not a guess, sizes every LV row.

## Decision

### 1. Scope and backend

Python reference backend only. Every warp backend with an ion source and `nuclear=True` raises
`UnsupportedCombinationError` (the 0041 pattern; V3-005B owns warp nuclear). The supported
domain is the support matrix of §14 (projectiles × materials × energy windows); everything outside it fails closed. Results are described as
"agreement with the specified TOPAS configuration", never as TOPAS equivalence; the measured evidence class stays
open for V3-010. [2026-12-15, A-8: superseded on this branch for `warp-cpu` float64 after the B1 rows of the plan pass; `warp-cuda` and warp float32 stay refused; text kept.]

### 2. Total reaction cross section σ_R

Tripathi universal form (NASA TP-3621) for every system with A ≥ 2 partners, and the Tripathi light-system form
(NASA TP-1999-209726, NIM B 155 (1999) 349) for 4He, 3He, t and d projectiles. The constants (r0 = 1.1 fm, the δE
terms, C_E, D, T1, G, X_m, R_c) are frozen as construction constants **with the TP citations**, cross-checked against
the Geant4 reference implementations `G4TripathiCrossSection.cc` and `G4TripathiLightCrossSection.cc` (Geant4
v10.7.0; scratchpad literature check items 4a/4b). The Geant4 code is a secondary source sharing lineage with the
TOPAS reference; the lineage concern applies to data, not to the arithmetic of a published formula (ENG). Row P-TRIP
(S1) re-reads the TPs (NTRS text or another readable copy) and records the outcome; a discrepancy is a dated
amendment before any table build. Sihver 1993 and Kox 1987 are report-only theory rows; Sihver r0/b0 enter only after
row P-SIHV verifies them (VERIFY); Kox uses the form verified in `G4IonsKoxCrossSection.cc` with the Koi c(E) fit
recorded as such.

Amended 2026-11-30 (A-1): the branch and role rule (lighter partner in the projectile role) is in Amendments.

2026-11-30 (S2c clarification, before any result): P-RAD generic rule: measured radii come from the IAEA NDS
charge-radius table (preliminary values excluded); a bound nuclide without a measured radius takes the nearest
measured isotope of the same element (ties → the heavier). The species-support closure
(`validation/results/nuclear/v3-009/species-support.json`, generator
`validation/results/nuclear/v3-009/species_support.py`; P_FLOOR 1e-3, generation cap 3, 120-node grid, six elements)
freezes the appended species (§8): their list and count are those of that committed file.

### 3. Partial (charge- and mass-changing) cross sections

Per (projectile, target element, E/A) table of channel probabilities over the heaviest projectile-like fragment
(Z_F, A_F), normalised so that Σ channels = σ_R exactly (construction identity).

- **Construction route (decided in S1, before any sample, recorded in the plan Status):** (a) NUCFRG2-type
  abrasion–ablation (NASA TP-3533 [M per R:121]) when S1 obtains a verified formula or implementation text; else
  (b) Sihver-1993-type semi-empirical partials once P-SIHV is verified. Geant4 QMD/BIC/INCL tables are excluded as
  construction (the reference contains `g4ion-QMD`, `reference_requests/operator-directives/2026-11-07-topas-validation-target.md:11-18`).
- **Calibration switch (D2, frozen):** the DEFAULT is the **uncalibrated** path with the wider tolerances of plan
  §B.4. The calibrated path is used only if S1 acquires at least one verified thin-target σ_cc data set per projectile
  through the reference-data role `calibration` (licence and provenance recorded; hand transcription from an open
  copy is allowed with a second-person check). Calibration is a per-channel multiplicative factor on the
  charge-changing partials, renormalised to σ_R, never fitted to TOPAS. The choice is recorded in S1 before any
  sample is drawn and cannot change after the sample seal.
  - 2026-11-30 (S1 note): route (a) chosen, NUCFRG2 TP-3533 partition rule verified at the primary (the TP itself
    calls its 12C light-fragment isotopic distributions "improperly distributed", hence the calibration path).
    Calibration outcome: 4He calibrated (EXFOR O2435, O2441), 12C calibrated (Toshito 2007, EXFOR O1044), 16O
    uncalibrated (EXFOR O1044 holds no 16O rows). Record: validation/results/nuclear/v3-009/README.md.

- **Calibration algorithm (frozen 2026-11-30, S1 fix 2, Codex REVIEW-7d2bba30; nothing in it may change after S2
  begins except by dated amendment; row QUAL-7).** Data sets: 12C — Toshito 2007 Table III (water, 364/312/255 MeV/u,
  partial charge-changing σ by ΔZ = 1…5 as printed) and the EXFOR O1044 water subentries (charge-changing partials by
  fragment Z at the three energies, total MeV converted to MeV/u); 4He — EXFOR O2441 total charge-changing σ on H and
  on O (four energies, 70–220 MeV/u; element-resolved, so H rows and O rows are calibrated separately); 16O — none
  (uncalibrated). Groups k: ΔZ = 1…5 for 12C; the single group "ΔZ ≥ 1" for 4He. For each data point j:
  q_kj = σ_data,kj / σ_R^model(E_j), with σ_R^model the Tripathi value on the same target (water: 2σ_H + σ_O per
  molecule; element-resolved data: that element), and w_kj^model = Σ(uncalibrated channel σ in group k)/σ_R at E_j.
  Factor f_k = [Σ_j (q_kj/w_kj^model)/δ_kj²] / [Σ_j 1/δ_kj²] (inverse-variance weighted; δ_kj = the data uncertainty
  propagated through the ratio). f_k is energy-independent and applied at every grid node (extrapolation beyond the
  data energies is declared). For water data the same f_k is applied to the H and the O rows of 12C; groups without data
  keep f = 1. The non-charge-changing remainder (ΔZ = 0 channels) is scaled by S = (σ_R − Σ_k f_k W_k)/(σ_R − Σ_k W_k),
  W_k = the uncalibrated group sums, so Σ channels = σ_R exactly. Feasibility: Q = Σ_k f_k W_k/σ_R < 1 at every node,
  else the calibration of that projectile is declared infeasible and the projectile reverts to the uncalibrated
  tolerance set (fail closed, recorded). **Amended 2026-11-30 (A-4):** f_k applies only at E/A ≥ E_lo (the lowest
  calibration-data energy of the projectile), ramps linearly to 1 at E_lo/2 and is 1 below; values and the feasibility
  rule unchanged; see Amendments.

Amended 2026-11-30 (A-2): the route (a) construction is "NUCFRG2-type (transcribed, not reproduced)"; see Amendments
(cause revised by S2b fix 1).

2026-11-30 (S2c clarification, before any result): (a) the 12C calibration groups are ΔZ = 1, 2, 3 (Toshito 2007 Table
III prints only those; the EXFOR O1044 water subentry 7 holds ΔZ = 1 at three and ΔZ = 2 at two energies, numerically
identical to Toshito's cited values); ΔZ = 4, 5 keep f = 1 and are flagged. (b) Nodes where the Tripathi σ_R = 0 (e.g.
4He + H below ≈ 22 MeV/u) carry zero channels ("no reaction"). (c) The kept channels are scaled so that Σ channels =
σ_R − σ_dropped at every node (the TP states unbound fractions without destinations); σ_dropped is persisted per node
and row QUAL-2 checks the identity in this form, which replaces "Σ channels = σ_R" wherever this section states it
(the remainder scaling S uses σ_R − σ_dropped in place of σ_R). (d) Feasibility Q = Σ_k f_k W_k / (σ_R − σ_dropped).
(e) Asymmetric EXFOR uncertainties: δ = ½(δ⁺ + δ⁻).

2026-11-30 (S2c fix 3 clarifications, Codex REVIEW-0638ce6f; before any result): (1) the dropped share (the
unbound-fraction removals of bound A = 8/9 nuclides) is EXCLUDED, never redistributed: the transported interaction
rate uses the retained sum σ_eff = σ_R − σ_dropped (persisted per node), and the channel CDF is normalised over the
retained channels; the Tripathi σ_R remains the value of the Z = 1 omitted-interaction estimate (§6) and of rows
QUAL-1 and QUAL-5. (2) Off-grid sampling: at an energy between two grid nodes the node is drawn first (stochastic node
interpolation with the ln-E weight), and the channel and its partition candidates are drawn from that same node
(consistent partitions; unbiased in expectation); the S3 design wording "channels from the normalised CDF, dropped
share redistributed" is superseded.

### 4. Exclusive event model (D3) with exact Z and A conservation

1. Sample (Z_F, A_F) from the channel CDF at the fragment's E/A and the target element.
2. Partition the removed nucleons (ΔZ = Z_P − Z_F, ΔA = A_P − A_F) among n, p, d, t, 3He, α from a table of allowed
   partitions per (ΔZ, ΔA) whose entries conserve Z and A exactly; weights are construction data frozen in S2 with
   their source (row P-PART, VERIFY).
3. Four-momentum contract (row CONS-6), constructed in the LAB. Incoming: P_in = P_beam (projectile with its AME2020
   mass and its lab kinetic energy at the interaction point) + P_T (the target nuclide of §14 at rest, AME2020 mass).
   Products: the projectile-like fragment and the removed projectile nucleons/light clusters (n, p, d, t, 3He, α per
   the partition) get three-momenta drawn in the PROJECTILE rest frame (Goldhaber parallel width with σ0, Van Bibber
   transverse term; the fixed shift 0 is replaced by A-3), energies from their true masses, then a boost to the lab with the projectile's velocity.
   The target residual takes the rest by four-momentum difference: P_res = P_in − Σ_products P_i. Feasibility:
   M_res = sqrt(P_res·P_res) ≥ M_res,ground, the AME2020 ground-state mass of the residual nuclide (Z_T, A_T). No
   projectile nucleon is absorbed by the target in the NUCFRG2 picture (ENG: the target stays the target nuclide;
   abraded projectile nucleons are emitted as the partition's n/p/clusters). Infeasible (M_res² < M_res,ground² or
   P_res energy ≤ 0) → redraw the product momenta (≤ 16 times, then `partition_failure`: the event is discarded, the
   primary continues unchanged, counted). Bookkeeping per event: `nuclear_local` += T_res + E*_res with
   T_res = E_res − M_res (recoil kinetic energy) and E*_res = M_res − M_res,ground (excitation), both deposited
   locally and never transported; `nuclear_binding` += Q = Σ_products m_i + M_res,ground − M_P − M_T (the AME2020
   mass deficit). By construction T_beam = Σ T_products + (T_res + E*_res) + Q up to rounding. For a 1H target the
   residual is the proton and E*_res is the small off-shell remainder (ENG).
   **Amended 2026-11-30 (A-3):** after the boost to the lab, the product system receives one common longitudinal
   boost solved per event so that the residual is exactly on-shell at its ground mass (E*_res = 0; T_res into
   `nuclear_local`; `nuclear_binding` = Q). Redraws (≤ 16, then `partition_failure`) remain only where no real
   solution exists (refined: K < g_min, the transverse-mass condition of A-3 refined); the feasibility text above applies
   in that form. Equation, sign convention and root-selection rule (smaller |y|): A-3 refined (Amendments).
   [2026-11-30, S3a: the closure compresses the fragment's parallel width by ≈ 6 % (EVT-5(c), A-5) and decelerates
   fragments (magnitude vs the systematics to be stated from the corrected S3a fix 1 record; EVT-4, limitation 12);
   EVT-5(c) FAIL stands (A-5 revised), replacement discriminator EVT-6.]
   **Amended 2026-11-30 (A-6):** the closure boost above is applied to the LIGHT-PIECE system only (P_in replaced by
   P_in − P_fragment); the projectile-like fragment keeps its drawn projectile-frame momentum unchanged (A-6).
4. Energy deficit from AME2020 masses (pinned by 0041 §6) → `nuclear_binding`; target fragments and recoils →
   `nuclear_local` (0041 disposition); neutrons → `nuclear_escaped_neutron`, never stacked.

Exclusive generation is chosen over inclusive mean-yield sampling because 0041 Amendment 1 / limitation 4 recorded a
per-event energy imbalance with inclusive sampling.

### 5. Kinematics (constants VERIFY unless stated)

- Parallel momentum width: Goldhaber form σ∥² = σ0² A_F (A_P − A_F)/(A_P − 1) with σ0² = p_F²/5 (form verified,
  secondary: arXiv:1111.1862). The value σ0 (86–90 MeV/c [M]) is **not frozen**: row P-GOLD (S1) fixes it from the
  primary source (Goldhaber PLB 53 (1974) 306 or Greiner PRL 35 (1975) 152).
- Morrissey width σ∥² = (150²/3)·ΔA (MeV/c)² (≈ 86.6 √ΔA MeV/c; verified, secondary) is a report-only cross-check of
  the Goldhaber width; the parallel shift (−8 MeV/c per removed nucleon [M]) is **not frozen**: row P-MORR.
- Transverse: Van Bibber two-component form with σ_D (≈ 200 MeV/c [M]) **not frozen**: row P-VANB.
- Light fragments (n, p, d, t, 3He, α from the partition): isotropic emission in the projectile frame with the
  Goldhaber width of a single nucleon cluster (ENG), plus the wide Z = 1 component only if P-WIDE finds published
  systematics (never fitted to TOPAS); otherwise absent and listed as an evidence limitation.

2026-11-30 (S1 note, constants frozen before any sample; record validation/results/nuclear/v3-009/README.md):
sigma0 = 94.6 ± 2.2 MeV/c (S1 fix 1, same day, before any sample; Codex REVIEW-b93a6315): the inverse-variance
weighted fit of the Goldhaber form to the primary FRAGM widths of 12C at 300 MeV/u (arXiv:2501.14354 Table 1; role
construction, acquisition 211e6ac1b4c34d35a848150294f49f0b): 10B, 11B, 9Be, 7Be give σ0,i = 98.6 ± 4.4, 100.0 ± 7.0,
87.4 ± 5.1, 94.2 ± 3.4 MeV/c, χ² = 3.4 for 3 degrees of freedom. Cross-check: 90 MeV/c, the experimental systematics
of Greiner PRL 35 (1975) 152 and Viyogi PRL 42 (1979) 33 as quoted by arXiv:nucl-ex/0203010 (secondary). Goldhaber's
own 112-116 MeV/c is not used. Limitation: σ0 is measured for 12C at 300 MeV/u and applied to 4He, 16O and every
energy; sigma_D = 200 MeV/c (Van Bibber
PRL 43 (1979) 840 as quoted by arXiv:nucl-ex/0702050; limitation: verified only near 100 MeV/u, energy dependence
noted by the source, not verified at 200-430 MeV/u); the shift is determined by the closure, A-3 [A-6, 2026-11-30: the closure acts on the light pieces
only; the fragment keeps its Goldhaber/Van Bibber draw] (refined 2026-11-30; the -8 MeV/c per removed nucleon is
UNVERIFIABLE and is a report-only comparison, row EVT-4; the corrected S3a fix 1 record states the measured closure
shift, limitation 12); wide Z = 1 component absent (no readable published systematics at 200-430 MeV/u;
limitation).
- Kinematic infeasibility (amended 2026-11-30, A-3: no real solution of the closure boost of §4 step 3) → redraw, at most 16 times (ENG); the
  17th failure counts the event in `partition_failure` and the primary continues unchanged (no products, no energy
  moved); the count has the fail-closed bound of row CONS-5.

### 6. Secondary transport and re-interaction (D4 as amended)

- Every projectile-like fragment with Z ≥ 1 is transported with its true (Z, A) and mass through the V3-008 EM
  machinery (MCS on).
- Z ≥ 2 fragments interact again with the same event model up to generation 3 (σ_R: Tripathi universal; 3He and α
  with the Tripathi light-system branch) [σ_eff since S2c fix 3, 2026-11-30: the transported interaction rate uses
  σ_eff = σ_R − σ_dropped; §3]; an interaction point reached
  by a generation-3 fragment is suppressed (EM only) and counted in `generation_cap_overflow`; an evidence run with
  `generation_cap_overflow / histories > 1e-3` fails closed (ENG).
- **Every Z = 1 secondary (p, d, t; all energies) is transported EM-only** in V3-009: nuclear interactions of
  secondary protons are a new capability not provided by 0041 (`reference.py:1110-1112`), and d and t produced by the
  event model are treated the same way. The reference.py:1043 energy guard applies to the primary proton only; a
  fragment proton above 250 MeV is not refused, it is counted in `secondary_proton_above_250` (explicit rule).
  **Omitted-interaction estimate (declared diagnostic; ENG).** M is the first-order omitted-interaction ESTIMATE of the
  EM-only Z = 1 secondaries. It is explicitly NOT an error bound and NOT a validated uncertainty. Per run and species
  s ∈ {p, d, t}: f_s = energy fraction carried by s at creation, and
  M_s = Σ_tracks of s (E_track / E_0) · (1 − exp(−∫ Σ_i n_i κ σ_R,s,i(E) dl)), E_0 = the run's initial energy, summed
  over every element i of the material and every energy along the track (no energy cap); M = M_p + M_d + M_t.
  Construction: envelope factor κ = 1.3 on every σ_R (ENG; above the 5–10 % scatter of the Tripathi parameterisation,
  `docs/research/nuclear-physics.md:16,86` [M]); σ_R clamped at ≥ 0; proton = the TP-1999 p + X rule
  (eq. (10), the A-1 convention used for every proton partner; the TP-3621 D = 2.05 rule is the superseded alternative); deuteron = TP-1999 eq. (11) rule;
  triton = max(deuteron rule, 3He rule of TP-1999 eq. (12)) (conservative, ENG; TP-1999 has no triton rule), for
  every supported element (H, C, N, O, P, Ca). These σ_R are built with the S2 tables, κ is recorded in the table
  sidecar and in the result bundle (`kappa_z1`), and the persisted fields carry the suffix `_estimate` (M_p_estimate, M_d_estimate,
  M_t_estimate, M_estimate; result nuclear block and capability report; exact names fixed in S4/S5). The 0041 proton
  tables are not used here; the 0041 σ_R stays what primary-proton transport uses, unchanged.
  **The evidence classification never rests on M.** The EM-only treatment of p, d, t is an always-declared
  approximation of every accepted ion + nuclear run, not a support criterion. The gating rows (ATT, BUILD-Z, DIST,
  LAT-FRAG, THIN, TD-FULL-N) are graded against TOPAS exactly as frozen, and M is reported next to every graded row.
  2 % is a REPORTING threshold: at a main-set case with M > 2 %, the S8b grading script adds the flag
  "approximation-dominant" to the DIST and BUILD-Z verdicts and downgrades the ledger claim for that (ion, energy) to
  "theory-only for the distal fragment field" (a limitation record, not an amendment). The rule acts in the
  conservative direction only: an underestimated M cannot upgrade any claim, because no claim is ever raised by a small
  M. No run is refused by M; fail-closed is the support matrix of §14, enforced before transport.
- A fragment whose (species, E/A) lies outside the `bethe-ionmc-v2` domain is not transported and not deposited: its
  kinetic energy goes to the additive balance term `fragment_above_domain_energy` (§9), the fragment is dropped and
  the counter `fragment_above_domain` increments. An evidence run fails closed if the count exceeds 1e-4·N or the
  energy exceeds 1e-4 × `initial` (ENG).
  [2026-12-08] These fail-closed sentences are applied by the S8b grader as a validity gate (plan pre-registration
  (8)); the S7 driver did not apply them at sealing (process finding, plan S8b Status entry; fixed before campaign 2).

[2026-12-01, implemented (S3b), commit 339e0ba2; evidence: see the S3b evidence note at the end of this section] §6 is implemented on the python
backend: Z ≥ 2 fragments re-interact and Z = 1 secondaries are EM-only, with the per-step M integrals of SR-1
(partial; f_s ≤ 1). New fail-closed rule: a Z ≥ 2 fragment species absent from the table is counted in
`fragment_untabulated`, and its energy is dropped like an above-domain fragment, under the CONS-5 bound ≤ 1e-4·N (0 on
the full table by construction). The ion-MCS mapping is built lazily per fragment species over the source E/A band +
10 %; the LV-tier MCS-on test (12C at 200 MeV/u, 200 histories) passed in a logged local run [2026-12-02, correction: bound by the
signed local validation VAL-20261201-021741-223188 at 036fd335; evidence note below]. Tallies and influence with ion + nuclear
were refused fail-closed at S3b. [2026-12-02, current state] On python, ion + nuclear pencil runs accept the
tally quantities edep, dose and fluence (incl. species fluence; S6a) and beamlet runs accept influence (S5b); LET and
lookup quantities are refused ("ion-nuclear-let-lookup-pending") until S6b; the spectrum quantity
(`fluence_spectrum`) is refused under the same rule and stays refused in V3-009 (no frozen row needs it); beamlets
with tallies stay refused ("beamlet-tallies", V3-007); pencil + influence stays refused.

S3b evidence (corrected 2026-12-01, S3b fix 2, review REVIEW-4a5e0a62ab9e459b8c5525775ca9633c): the pytest tests in
`tests/ionmc/test_v3_009_contract.py` and `tests/ionmc/test_v3_009_ion_transport.py`, plus the logged local runs on
the tree committed as 339e0ba2 under telemetry/test-logs: 20261130T231041Z-s3b-tests2 (LV tier, 270 passed),
20261130T231315Z-s3b-tests2-ci (CI-like, 263 passed) and 20261130T234732Z-v3009-s3b-fix1-full-ci-like (the full
CI-equivalent suite, 5096 passed; the record-binding test failed by design before the regeneration in 9cce1d5f). CI
run 46529536174 is the S3a evidence at the parent commit 373f5e80, not S3b evidence. [2026-12-02] CI: run 46559985148 at
036fd335 (first CI exposure of the S3b commits; PR #97 CLEAN) superseded by the green run 46569236148 at 66e63ea3.
The LV MCS-on run is the LV-tier test
`test_lv_mcs_on_carbon_with_fragments_runs_and_identity_closes` in `tests/ionmc/test_v3_009_ion_transport.py` (it
skips in CI), executed in the logged run 20261130T231041Z-s3b-tests2 on that tree. [2026-12-02, dated correction] It is
bound by the signed exact-SHA local validation VAL-20261201-021741-223188 at 036fd335 (S3b validation and push
entry of the plan).

### 7. Stopping (D11): new model `bethe-ionmc-v2`

A new registered model `bethe-ionmc-v2`: the same Bethe implementation as `bethe-ionmc-v1` with the domain extended
to every transported species (p, d, t, 3He, α, and the Li…O isotopes of §8; 1–500 MeV/u). `bethe-ionmc-v1` and its
`spec_sha256` stay unchanged (0044 immutability). CI identity row STOP-ID: v2 equals v1 bitwise on the v1 domain.
Ion + nuclear runs require `bethe-ionmc-v2` (default for that combination, `derived`); `bethe-ionmc-v1`,
`icru90-water-v1` and `nist-pstar-astar-water-2005` with ion nuclear fail closed.

[2026-12-01, implemented (S3b); dated clarification] The DEFAULT stopping id of an ion + nuclear run resolves to
`bethe-ionmc-v2` by the reconciliation rule "ion-nuclear-v2-default", recorded as derived. Explicit `bethe-ionmc-v1`,
the LS variants, `icru90-water-v1` and `nist-pstar-astar-water-2005` are refused (row CAP-4 PASS).

### 8. Species registry (append-only)

Triton (2), helium3 (3) and alpha (4) become producible for ion + nuclear runs. New ids 7… are appended for the
isotopes the partition and channel tables can produce: the list is frozen in S2 as the union of the channel
supports with probability above the table floor, restricted to Z = 3…8 isotopes with a measured AME2020 mass
(ENG). `producible(projectile, nuclear=True)` returns, for an ion source, the primary plus every registered species
with Z ≤ Z_P as `secondary`, and `nuclear_local`.

[2026-12-01, implemented (S3b)] The species appends and `producible()` per projectile are implemented;
`species_transported` equals `producible()` (row CAP-2 PASS).

### 9. Energy bookkeeping and counters

The frozen energy identity of an ion + nuclear run (every additive term; ENG extension of the 0041 balance):

`initial = step_deposit + cutoff + nuclear_local + escaped + nuclear_escaped_neutron + nuclear_escaped_gamma +
nuclear_binding + fragment_above_domain_energy + truncated + unaccounted + nuclear_imbalance`

Non-additive sub-terms: `nuclear_alpha_local` ⊂ `nuclear_local` (0041); `fragment_escaped_z1 … fragment_escaped_z8`
⊂ `escaped` (energy carried out of the world by generation ≥ 1 charged fragments of charge z; `escaped − Σ_z
fragment_escaped_z` is the primary's escaped energy). `fragment_above_domain_energy` is additive (§6; expected ≈ 0).
Per nuclear event (§4 step 3): `nuclear_local` += T_res + E*_res and `nuclear_binding` += Q, which closes the identity
exactly up to rounding.
Report-only columns outside the identity: `secondary_energy_{p,d,t}` and the §6 estimate fields `M_p_estimate`, `M_d_estimate`, `M_t_estimate`, `M_estimate` with `kappa_z1` (row SR-1). Counter block order when both blocks
are present: `COUNTER_NAMES`, `ION_COUNTER_NAMES`, `NUCLEAR_COUNTER_NAMES`, then the new `ION_NUCLEAR_COUNTER_NAMES`
(`generation_cap_overflow`, `fragment_above_domain`, `secondary_proton_above_250`, `partition_failure`). With the
exclusive model `nuclear_imbalance` is at rounding level (row CONS-2).

[2026-12-01, implemented (S3b/S4)] The full energy identity of this section is implemented, including the additive
`fragment_above_domain_energy` and the non-additive escape sub-terms `fragment_escaped_z1 … fragment_escaped_z8` (rows
CONS-2 and CONS-4: `tests/ionmc/test_v3_009_ion_transport.py::test_cons2_cons4_end_to_end_and_forced_above_domain`, as
named in the plan rows). Persistence of these columns is S5 (schema 1.2).

### 10. Stack capacity (D12)

Bound: target fragments are deposited locally and neutrons are tallied without stacking, so every stacked particle
is a projectile-like charged piece. Z is conserved per event among the projectile-like pieces and Z = 1 secondaries
(p, d, t) do not interact, so the sum of the charges of all simultaneously alive charged pieces is ≤ Z_P. Each piece has
Z ≥ 1, hence alive pieces ≤ Z_P = 8 for 16O (the pending stack ≤ 7). This is tighter than the
2A_P − 1 sketch. `MAX_PARTICLES = 32` is kept (warp untouched); CI row CAP-STACK drives an adversarial event
(16O → 8 p + 8 n, then every Z ≥ 2 path) and asserts the bound; overflow stays fail-closed through
`queue_overflow`/`genealogy_overflow`.

[2026-12-01, implemented (S3b)] The stack bound holds: CAP-STACK PASS, `MAX_PARTICLES` = 32 unchanged.

[2027-01-02, exception; plan A-17, ninth dated correction] The bound holds for the model of this decision. It is not
guaranteed with the diagnostic option `nuclear_control = "secondary_proton_nuclear"` (python only, refused on Warp, never
a default; used in Phase B2 D5 only, in no TOPAS-graded row): fragment protons then take the event of decision 0041,
which stacks protons and deuterons of the proton-target reaction, i.e. target-origin pieces. Overflow stays fail-closed.
Not a clinical claim.

[2026-12-01, capacity re-derivation, S3b/S4] CAP-STACK passes and `MAX_PARTICLES` = 32 is unchanged. The Σ Z ≤ Z_P
proof holds with the A-6 closure: the closure changes only momenta, never the product set. The Philox reservation per
ion event is 290 blocks: 1 draw block plus 17 attempts × a 17-block stride. With at most 16 products the last
production block is nc + 288, leaving one block of padding (S3b fix 5 corrected the earlier 273).

### 11. LET (0040 unchanged in definition)

Mixed-field LET is the 0040 species-partial recombination over every transported charged particle, each step with
the water row of its own species at its own total kinetic energy (equivalently S_w at E/A on the per-nucleon grid);
neutrons, cutoff residuals and nuclear-local deposits are excluded and go to `edep_excluded_from_let` (0040:125-132).
S3 adds per-species water rows and the species dispatch of `water_state`; the 0040:409-414 concern is closed by row
LET-2 and a dated note in 0040.

[2026-12-01, path bounds implemented (S6a)] For ion + nuclear runs the per-species path-bound terms of the 0040 tally
machinery are derived at run time from the existing table (`src/ionmc/transport/ion_path_terms.py`, rule
"ion-nuclear-path-terms-v1"; no builder or table-id change). N_s,max = m_s·(1 + (cap − 1)·⌊Z_P/2⌋), with m_s the
maximum number of pieces of s per event, from charge conservation and the generation cap; T_lab,max,s = the
`bethe-ionmc-v2` domain cap 500 MeV/u × A_s (the 6σ × 3-generation kinematic bound exceeds it everywhere); Q_min = 0
for 12C/16O. B_L = 1.25 Σ (primary + Σ_s N_s,max·mpb_s(T_lab,max,s)); the runtime `path_bound_exceeded` check stays
the backstop. The bound is loose but rigorous (limitation 14).

[2026-12-02, implemented (S6b-1), uncommitted at this marker] Pencil ion + nuclear LET and lookup tallies on python:
every transported charged species is scored with its own water row (the S6a scorer used the primary's row for every
species, a defect no result carried because LET was refused until S6b-1); LS/LS2/ES envelopes over every transported
species up to its own T_lab,max; lookup tables keyed by species, with a Z-key input form expanded to the producible
isotopes before transport (§13); the lookup channels of a run share one common quantum. `fluence_spectrum` is refused
("ion-nuclear-spectrum-unsupported"; limitation 15). Exclusion (LET-4): exact under `point_v1`; under the ion default
`continuous_residual_v1` the cutoff residual stays in LET (limitation 16). The precision floor refuses the C/O frozen
cases at N = 3000, B = 10 (limitation 14 correction); remedy below.

[2026-12-02, planned (S6b-2), not implemented] (a) Path rule "ion-nuclear-path-terms-v2": B_L = 1.25·(mpb(E_hi) +
min(Σ_s N_s,max·mpb_s(T_lab,max,s), E_avail/S*_min)), with E_avail the history energy bound max(E_hi, E_hi − Q_min)
and S*_min the numeric minimum of the linear stopping power over every transported species, every material present
(at its lowest density) and E ∈ [E_floor, T_lab,max,s], attained at bin ends of the log-log rows. Justification: the
scored path of a history is at most its total electromagnetic energy loss divided by S*_min, and that loss is at most
E_avail (§9 identity); like v1, it is a checked assumption with the 1.25 margin and the runtime backstop
`path_bound_exceeded`. The persisted rule is a frozen set {v1, v2}; the writer emits v2. (b) Per-species LS2 quanta:
for ion + nuclear runs every LS2 channel is stored as single-(species, class) sub-accumulators, each with its own
bound and exponent; the multi-species value is their exact recombination at the finest common power-of-two quantum
(integer arithmetic), so the species-partial identity (LET-1) stays exact; the precision floor keeps the global unit u
and is checked for every kind. Proton runs (0040/0041) keep the single quantum.

[2026-12-05, implemented (S6b-2), uncommitted at this marker] (a) and (b) above are implemented: per-(species, class)
LS2 sub-accumulators with exact big-integer recombination (`recombine_ls2`; LET-1 exact), the floor per
sub-accumulator with the global u, and the v2 bound `energy_path_bound` (E_avail/S*_min; S*_min at bin ends). B_L v1 →
v2: 12C 400 MeV/u 284174 → 22330 mm; 16O 400 MeV/u 465612 → 29572 mm. Sub-accumulator keys: He 5, C 18, O 31. On the
real table ca653279 at N = 3000, B = 10 every frozen case passes the floor (LS2 margins: He 120 316, He 180/220 153,
C 200/300/400 4.77, O 150 4.77, O 250/300/400 2.38); the v2 bound alone (single quantum) would still fail O 250/300/400.
[2026-12-05, S6b-2 fix 1] Each per-(species, class) LS2 bound is a runtime-checked assumption like B_L: every
history accounts its path per (species, class), a child exceeding its own bound invalidates the result through the
invalidating counter, and the partial merges of the accumulators are overflow-checked.

[2026-12-05, S6b-1 fix 2/fix 3: deterministic table path] The CI run 47534624847 showed last-digit differences of
let_t/let_d/let_d_eps on the GitHub runner; the suspected cause (unproven locally: numpy's vectorised log/exp kernels
under AVX-512 dispatch in the table construction) is removed by evaluating the complete source-to-table path with
scalar libm; confirmation pending the exact-head CI run. The LET definitions are unchanged; the generating host's
tables, the LET-3 fixture and the REG-1/REG-2 digests are bitwise unchanged; a source guard test keeps numpy
transcendentals off that path.
[2026-12-06] The LET-3 cross-platform confirmation was obtained by CI run 47620255475 at 36f70dac
(`test_let3_nuclear_off_bitwise_vs_fixture` passed on the GitHub runner), and the suite fits the 30-minute CI step
again (24:21).

[2026-12-05, S6b-1 fix 5: performance, values unchanged] The sequential `bloch_term` sum is replaced by a resolution of
numpy's pairwise-summation recursion on integer block sizes with exactly-rounded adds (`_pairwise_col_sum`), bitwise
identical to `np.sum` (tested); the 32-table hash identity holds; the table build time is restored (60 builds 0.22 s).

### 12. Data registry and roles

Builder `ionmc data build nuclear-ion` → `<cache>/derived/nuclear-ion-<id>.npz` + JSON sidecar; id = sha256 of the
canonical sidecar carrying `npz_sha256`, source hashes, builder version and options (the 0041 builder-5 pattern;
plan v3-005:107); the loader re-hashes and refuses unqualified tables; no table in Git. Roles through
`assign_reference_data_role`: construction (Tripathi constants, AME2020, radii, partition and kinematic sources),
calibration (thin-target σ_cc, only if acquired), report-only theory (Sihver, Kox), evaluation (TOPAS FULL).

### 13. Persisted output and influence (D5, D16)

Tallies by Z = 1…8 × {primary, secondary}. Result schema MINOR bump 1.1 → 1.2 (`_result_schema_1_2.py`; 1.0 and 1.1
stay readable; the writer emits 1.2 for every run). Influence species axis: payload class (ii) of 0046 becomes
`8·G·B·V_inf·n_sp` with n_sp = 16, present only for ion + nuclear influence runs (ENG); MEM-1-style audit row.
[2026-11-30, S3a fix 3, Codex REVIEW-f59370ed] The above-domain energy destination and every other ion-nuclear key
enter only schema 1.2 (S5), never the frozen schemas 1.0/1.1; the schema 1.2 contents: version-dispatched validation
rules (1.0/1.1 keep the exact six-key nuclear block and closure semantics; 1.2 adds the ion-nuclear tally block incl.
`fragment_above_domain_energy`, the `fragment_escaped_z1..z8` sub-terms, the `M_*_estimate` fields and the species
axis), the beamlet array for the above-domain destination with its reconciliation in `_check_beamlet_bundle`,
old-version rejection of the new keys, 1.2 round-trip tests, and the forced above-domain beamlet save/reopen
regression (CONS-2 end-to-end). Until S5 an ion + nuclear result is not persistable: `save()` refuses it fail-closed
("schema 1.2 pending").

[2026-12-01, implemented (S5a: pencil; beamlets S5b)] Schema 1.2 (`src/ionmc/_result_schema_1_2.py`,
`src/ionmc/results.py`); the writer emits 1.2 for every run; 1.0/1.1 stay readable and reject the new keys. The 1.2
ion + nuclear keys are `ion_nuclear_mev` {`fragment_above_domain_energy`, `fragment_escaped_z1..z8`,
`secondary_energy_p/d/t`}; `accounting.ion_nuclear` {`m_num_p/d/t`, `M_p/d/t_estimate`, `M_estimate`, `kappa_z1`,
`cons5`}; top-level `species_axis` (16 rows: index 2·(Z − 1) + class, Z = 1…8, class primary/secondary); the five
ion-nuclear counters; per-grid `species_energy_mev` and `species_dose_gy` arrays (x, y, z, 16). The species dose
slices are always scored for ion + nuclear runs by rule E: transported particles and their cutoff residuals deposit
into their own (Z, class) slice; `nuclear_local` deposits go to the interacting parent's own (Z, class) slice. The
memory budget counts 1 + 16 grid planes for ion + nuclear. Beamlet + ion nuclear save is refused until S5b;
fluence/LET/lookup tallies wait for S6.

[2026-12-01, implemented (S5b: beamlets + influence)] The ion + nuclear influence accumulator is [16, G·B, V_inf]
int64 with the rule-E slice; the composite is the exact int64 sum of the 16 slices. `SpeciesInfluence`
(`src/ionmc/influence.py`) holds the composite and the 16 slices, with `plan_dose`, `plan_uncertainty`,
`plan_dose_by_species` and per-slice τ; persisted layout: the composite keeps the plain `influence__<array>` names;
slices `influence__s00..s15__<array>` carry the same 17 arrays and shapes as 1.1 (origin name "sNN"); per-beamlet
`beamlet__<k>` [J] for the 12 `ION_NUCLEAR_BALANCE_KEYS`; top-level `species_axis` (S5a). 1.1 documents carrying these
arrays are refused. MEM-9: n_sp = 16 for ion + nuclear influence only.

[2026-12-01, implemented (S5c: CLI/report)] `src/ionmc/report.py` renders the schema-1.2 ion + nuclear sections
"Species axis", "Ion-nuclear energy block", "Omitted-interaction estimate" (M_*_estimate with kappa_z1, labelled an
estimate), "CONS-5 summary" and "Influence species slices" (influence bundles), and the plots
`species__dose_depth.svg` and `species__distal.svg`; `ionmc run/verify/report` handle 1.2 bundles; the 1.0 and 1.1
golden reports regenerate byte-identical.

[2026-12-01, dated clarification, V3-009 S6a: path-term provenance] Schema 1.2 `accounting.ion_nuclear` gains
`path_terms_rule` (string) and `path_terms` (species → `n_max`, `t_lab_max_mev`, `mpb_mm`); the numeric terms also
appear in `tallies.bounds` (`path_term:<species>:…`, `Q_min_mev`). No evidence bundle existed before this
clarification.

[2026-12-02, dated clarification, V3-009 S6b: lookup Z-key provenance] A lookup table may be given in a Z-keyed form;
it is expanded to the producible isotope ids before transport and persisted expanded, and the Z-key form is recorded
in schema 1.2 `accounting.ion_nuclear.lookup_z_keys` (frozen keys, writer and reader validation). Attribution stays
per true species id. No evidence bundle existed before this clarification.

[2026-12-05, dated clarification, V3-009 S6b-2: per-species LS2 sub-accumulators and the path-term rule set] For
ion + nuclear runs the raw LS2 sub-accumulators are persisted as int64 `batch_sub_NN` arrays next to the float64
`batch_num` and a `recombined_from` index; the reader re-sums them exactly and requires bitwise equality with the
persisted recombined value. `path_terms_rule` takes a value of the frozen set {"ion-nuclear-path-terms-v1",
"ion-nuclear-path-terms-v2"}; the writer emits v2 and the reader recomputes B_L by the recorded rule. No ion +
nuclear evidence bundle existed before this clarification.

[2026-12-05, dated clarification, V3-009 S6b-2 fix 1 (review REVIEW-8e632771); supersedes the rule-set sentence
above] The readable rule set is {"ion-nuclear-path-terms-v2"} only: a bundle recording v1 is refused with a named
`ResultFormatError` before any plan derivation, because the v2 sub-accumulator layout cannot be derived from a v1
bundle and no evidence bundle was ever persisted under v1 (the S6a/S6b-1 writer produced test artefacts only; the
sample seal is S7). `PATH_TERMS_RULES` keeps both names as the historical record.

### 14. Support matrix and oxygen domain (S-PHYS-OXYGEN)

One explicit support matrix (python backend, `bethe-ionmc-v2`): projectiles {4He, 12C, 16O} × materials {water;
compositions of the elements H, C, N, O, P, Ca (tissue)} × the V3-008 energy windows (He 50–250, C 80–430,
O 100–430 MeV/u, E0 ± 6σ_E inside; the S-PHYS-OXYGEN domain is 16O at 100–430 MeV/u). Runs on any other element,
outside the windows or on a warp backend fail closed (`UnsupportedCombinationError`). The gating evidence rows of
the plan use water; runs on tissue compositions are accepted and reported with `evidence_class = "theory-only"` in
the capability report (0045 contract) and a documented limitation, the 0043 pattern for non-water materials (ENG:
the field is new). No evidence is claimed for tissue. The matrix is enforced before transport (row CAP-5); the EM-only
Z = 1 approximation (§6) is declared for every accepted run and never refuses one; its omitted-interaction estimate M is a diagnostic, never a
support or evidence criterion. [2026-12-15, A-8: superseded on this branch for `warp-cpu` float64 after the B1 rows of the plan pass; `warp-cuda` and warp float32 stay refused; text kept.]

**Target nuclides (frozen; used by the cross sections AND the kinematics; row CAP-8).** H → 1H (CODATA proton mass),
C → 12C, N → 14N, O → 16O, P → 31P, Ca → 40Ca (AME2020 masses for all but 1H): the dominant natural isotope of each
supported element (natural abundances 99.985 / 98.9 / 99.6 / 99.76 / 100 / 96.94 %; ENG, a declared approximation:
minor isotopes are not sampled). The mapping is persisted in the table sidecar and in the result bundle's nuclear
block. Target selection (frozen, S1 fix 4): the number density of element i is n_i = ρ N_A w_i / M_i, where w_i is the
elemental MASS fraction of the `Material` (field `mass_fractions`, `src/ionmc/materials.py:88-95`), ρ the interaction
voxel's effective density (the per-voxel override `VoxelGeometry.density_g_cm3`, `src/ionmc/geometry.py:27,39`, resolved
at `geometry.py:101-103`; the nominal `Material.density_g_cm3` only where no override exists) and
M_i the element's molar mass from the same `ELEMENTS` table the mass fractions were built with (standard IUPAC atomic
weights, `src/ionmc/materials.py:8-9,44-50`; ENG: n_i counts atoms of element i whatever their isotope, so the
material's own atomic weights are used; the AME2020 nuclide masses of the mapping above are used for the kinematics
only). Water check: with the repository's water fractions (w_H = 0.111898, w_O = 0.888102, built from the atom counts
H2O, `materials.py:159,179`) n_H : n_O = 2 : 1 exactly; the AME2020 nuclide masses would give 1.99967 (a 3.3e-4
error, which is why they are not used here). (S2c fix 4: σ_eff throughout; the earlier σ_R equations are superseded) The SAME n_i give the macroscopic interaction
rate Σ_i n_i σ_eff,i(E) (mean free path), with σ_eff,i = σ_R,i − σ_dropped,i the retained sum of §3, and the element
selection probability n_i σ_eff,i(E) / Σ_j n_j σ_eff,j(E) of each interaction; the Z = 1 omitted-interaction estimate
(§6) keeps κ σ_R. In a compound material the excluded dropped share is therefore excluded per element and never
redistributed between elements. The element probabilities are density-independent (ρ cancels); the interaction rate
scales with ρ.

[2026-12-01, implemented (S3b)] The support matrix is enforced before transport (CAP-3, CAP-5 PASS: tissue
compositions accepted with `evidence_class` theory-only, Na refused, 16O at 99 MeV/u refused, warp refused); target
nuclides and selection with σ_eff are implemented (CAP-8, CAP-9 PASS).

[2026-12-05, implemented (S7a), uncommitted at this marker: diagnostic controls] The negative controls of the plan are a
diagnostic-only option `PhysicsOptions.nuclear_control` (none | sigma_r_x1p10 | fragments_local | zero_widths |
partial_zpm1_x1p5; `src/ionmc/nuclear_controls.py`): never a default, refused unless ion + nuclear on python and named,
persisted as `effective.nuclear.nuclear_control` and `nuclear_control_rule` (omitted when "none"; dated 1.2
clarification). `fragments_local` books every charged product to `nuclear_local` at the interaction point (§6
transport disabled for the control only); `partial_zpm1_x1p5` preserves σ_eff (§3, §14). No physics default changes.

## Rejected alternatives (summary)

- Inclusive mean-yield sampling (0041 lesson). - Geant4 QMD/BIC/INCL tables as construction (circular with the
  reference). - Extending `bethe-ionmc-v1` in place (changes an immutable spec and the V3-013 identity rows).
- Nuclear interactions of Z = 1 secondaries (p via the 0041 tables, d/t via the Tripathi light branch; a new
  capability with its own rows; deferred).
- A larger shared `MAX_PARTICLES` (touches warp memory; unnecessary by §10).
- Calibrating partials or widths to TOPAS (circular).

## Known evidence limitations

1. No independent mixed-field LET reference: TOPAS documents only `ProtonLET` (literature check 7a); LET-MIX is
   self-consistency plus a report-only curve.
2. THIN compares our partials with TOPAS QMD partials, which themselves deviate from data by 10–30 % [M, R:202-206];
   THIN gates only Z_P − 1 and Z_P − 2. [2026-12-08, definitional clarification: 4He has no charged Z_P − 2 species
   (Z = 0 is scored by no Z filter on either side; the sealed ionmc Z-slices start at Z = 1), so THIN-He grades Z_P − 1
   only; this surfaced when the TOPAS records builder raised on case 11, before any record was written or compared
   with ionmc; no tolerance or definition of a computable quantity changes.]
3. Every Z = 1 secondary (p, d, t) is transported EM-only (§6). The omitted-interaction estimate M (κ = 1.3 envelope,
   Tripathi σ_R for every supported element, no energy cap; triton = max(deuteron, 3He rule), ENG) is a declared
   diagnostic, not an error bound or a validated uncertainty. It is persisted for every run and reported beside every
   graded row; M > 2 % only adds the "approximation-dominant" flag and the theory-only distal-fragment downgrade.
   Tissue-element runs carry no evidence: they are accepted and reported as `evidence_class = "theory-only"` (§14).
4. Target fragments are local (0041 disposition); large-angle Z = 1 production from the target is not transported.
5. Kinematic and Sihver constants were not verified at primary sources at S0; they are S1 verification rows.
6. Python-only; LV statistics are limited by 0.7–1.9 hist/s; V3-005B owns warp nuclear. [2026-12-15, A-8: superseded on this branch for `warp-cpu` float64 after the B1 rows of the plan pass; `warp-cuda` and warp float32 stay refused; text kept.]
7. The 0041 proton-target α approximation (0041 §7) is unchanged and inconsistent with transported α here; recorded
   for V3-005B.
8. Partial fragment cross sections: NUCFRG2-type model, transcribed, not reproduced against the source's printed
   outputs (QUAL-6 FAIL; after S2b fix 1, attempt 3: 3 of 12 within 10 %; amendment A-2); 4He and 12C are data-calibrated (QUAL-7), 16O is uncalibrated and its fragment
   rows carry the flag "construction not source-reproduced".
9. Parallel momentum shift: the per-event kinematic closure boost of A-3 replaces the empirical Morrissey shift
   (ENG); its agreement with −8 MeV/c per removed nucleon is report-only (row EVT-4).
10. Calibration range (A-4): the data calibration constrains only E/A ≥ E_lo (12C: 113 MeV/u; 4He: the lowest O2441
    energy); below E_lo the factors fade linearly to 1 at E_lo/2, so the low-energy partials are uncalibrated (ENG).
11. Dropped share (S2c fix 3): the unbound-fraction removals of bound A = 8/9 nuclides are excluded, not
    redistributed, so the transported interaction rate σ_eff = σ_R − σ_dropped is lower than Tripathi σ_R where the
    dropped share is large: up to 0.62 for light fragment projectiles at ≤ 10–20 MeV/u, ≤ 8.3 % for the primaries.
12. Closure deceleration (rewritten 2026-11-30 under A-6; the A-3 text is superseded): the participants (the
    removed nucleons and light clusters) carry the deceleration that pays the mass deficit and their Fermi kinetic
    energy, while the spectator fragment keeps its drawn momentum, so fragment ranges are no longer biased low by the
    closure. The light-piece shift and the fragment shift are reported separately (EVT-4 re-defined). History: under
    the superseded A-3 closure the fragment was decelerated by 2–5× the −8 MeV/c per removed nucleon Morrissey
    systematics in the projectile frame (S3a fix 1 record `evt4-cons6-record.json`). The participant energies may be
    biased low instead; the TOPAS rows DIST, BUILD-Z (Z = 1, 2) and LAT-FRAG judge the effect; no tuning.
13. Fragment parallel widths (EVT-6, EVT-5(c)): the sampled post-closure parallel widths are 10–17 % below the
    Greiner 2.1 GeV/u measurements and ≈ 6 % below the Goldhaber input width at 300 MeV/u; the lateral spread of
    fragments and the LAT-FRAG expectations are affected, and the TOPAS LAT-FRAG row judges the consequence.
    [2026-11-30, A-6: the closure compression is removed for the fragment. Correction of the EVT-6 interpretation
    (arithmetic from the recorded widths): the Greiner 2.1 GeV/u widths do not follow the Goldhaber A_F dependence of
    the FRAGM fit; their implied σ0 is 106, 99.4, 84.9, 81.3 MeV/c for 11B, 10B, 9Be, 7Be (weighted mean ≈ 86), so
    they lie above the frozen 94.6 MeV/c only for 11B and 10B and below it for 9Be and 7Be; the data sets disagree in
    the A_F dependence, and the model follows the primary 300 MeV/u fit.]
    [2026-11-30, A-6 scope: the single-σ0 Goldhaber form overestimates large-mass-loss fragment widths by up to
    ≈ 16 % against the Greiner widths and would still fail EVT-6 (2 of 4) under A-6; not a tuning target; no
    ΔA-dependent width in V3-009.]
14. Path-bound precision (S6a): the per-species path bound is rigorous but loose (B_L ≈ 2.84e5 mm for 12C 200
    MeV/u against ≈ 136 mm for the primary alone), which coarsens the adaptive LET quanta. The precision floor holds
    at N = 3000, B = 10 for 16O 430 MeV/u (L quanta ≥ 2^-16 mm; an inflated bound is refused at validation); the bound
    is to be tightened in S6b/S7 if the LET quanta prove too coarse. [2026-12-02, dated correction: "the precision
    floor holds" covered kind L only; under the v1 bound kind LS2 is above the floor for every C and O frozen case
    (C 200/300/400, O 150/250/300/400 MeV/u) at N = 3000, B = 10 with LET + lookup tallies; He 120/180/220 pass. Such
    a run is refused fail-closed (let-quantum-floor); remedy planned in S6b-2 (§11); N and B stay frozen; a case still
    failing after S6b-2 gets LET-5 recorded as a limitation for that case.]
    [2026-12-05, S6b-2 update: with the per-species LS2 quanta and the v2 bound (§11) the floor holds for every
    frozen case at N = 3000, B = 10 on the real table ca653279 (LS2 margins: He 120 316, He 180/220 153, C 200/300/400
    4.77, O 150 4.77, O 250/300/400 2.38); B_L is tighter (12C 400 MeV/u 22330 mm, 16O 400 MeV/u 29572 mm) but remains
    a checked assumption with the runtime backstop.]
15. Spectrum tallies (2026-12-02, orchestrator decision): the `fluence_spectrum` quantity is refused for ion + nuclear
    runs in V3-009 (rule "ion-nuclear-spectrum-unsupported" from S6b), so the tally mode "full" stays refused for
    ion + nuclear; no frozen row requires spectra (plan rows and this decision checked). A documented limitation, not
    a pending item.
16. LET end-of-range convention (2026-12-02, S6b-1): ion runs default to `continuous_residual_v1`, which scores the
    cutoff residual as step pieces with a path, kept in LET by the V3-008 convention (encoded in the LET-3 fixture).
    The LET-4 identity `edep_excluded_from_let` = cutoff + nuclear_local is exact under `point_v1`, the end-of-range
    model 0040 defined it with, and is tested there; under the default the cutoff residual is part of the mixed-field
    LET, and the LET-5 curves carry it (in the LET-4 test configuration 5.94 MeV of cutoff energy over 400 histories).
17. Platform determinism of the tables (2026-12-05, S6b-1 fix 3; reworded 2026-12-05, S6b-1 fix 4, review
    REVIEW-e9dbfd10): the persisted `bethe-ionmc-v1`/`v2` table path is evaluated with scalar libm and is
    bitwise-invariant between the vectorised and scalar paths on the generating host (32 tables hashed identically);
    cross-platform (CPU-dispatch) invariance is the goal and its confirmation is pending the exact-head CI run; glibc
    libm versions may still differ between hosts (a residual limitation). The scope is that path only; the
    Lindhard–Sørensen corrections (`lindhard_sorensen.py`, used by the LS variants), `stopping_icru90.py` and
    `exact_omega.py` remain vectorised and are outside the V3-009 persisted path; a bitwise CI check of those paths is
    a follow-up item for a later task.
    [2026-12-06] The LET-3 cross-platform confirmation was obtained by CI run 47620255475 at 36f70dac
    (`test_let3_nuclear_off_bitwise_vs_fixture` passed on the GitHub runner); the suite fits the 30-minute CI step
    again (24:21).
    [2026-12-06, scope widened] The same CI run exposed one further path outside the declared scope:
    `src/ionmc/physics/exact_omega.py::pack_path` (the mapping packing of a Bethe table) used numpy SIMD log/exp and
    differed from the scalar-libm transport-table path in the last digits on the runner
    (`tests/ionmc/test_ion_em_mapping_src.py::test_packing_equals_transport_tables_row_and_default_hash_untouched`).
    The scope is widened to that path: it now calls the same scalar helpers and is covered by the structural guard;
    the fix lands in a reviewed commit before the evidence SHA (commit 1d1507f7). The remaining numpy exp sites of
    `exact_omega.py` (mapping-cell grid abscissae, ~lines 1231 and 1363) are in-memory grids not traced to any
    persisted or hashed artifact; outside the declared scope by design. [superseded by the 2026-12-06 correction
    below]
    [2026-12-06, CORRECTION (review REVIEW-1846bf977a0e4a2e945c431175f97939)] The sentence above is wrong: the numpy
    exp sites of `exact_omega.py` (mapping-cell grid abscissae) DO feed a hashed artifact, namely the root-solved q and
    bracket-width rows hashed by `IonMappingData.table_summary()` and persisted in the effective-configuration /
    evidence digest. They are now scalarised; the structural guard covers the whole mapping-construction path; a
    pinned mapping-table hash regression (one frozen case) is added, whose cross-platform invariance is confirmed only
    by CI.
18. Non-RFC JSON in sealed summaries (2026-12-07, REVIEW-492ddbc4 minor): eleven sealed S7 summaries (the THIN cases
    and others with undefined values) contain bare NaN tokens, valid for Python's json module but not RFC 8259. The
    sealed artifacts are kept as sealed (a regenerated summary cannot be resealed against the sealed driver without
    re-running the campaign); every reader must use a NaN-tolerant parser (Python json is), and all new S8 records
    (TOPAS aggregates, grading records) serialise undefined values as null.
19. Campaign-1 evidence failed closed (2026-12-08): the evidence of seal de0c2a15 failed closed on the CONS-5 counter
    bounds in 23 of the 25 units with counters (2 within bounds; the 2 nuclear-off units carry none). `partition_failure`, `fragment_above_domain` and `generation_cap_overflow` occur at the
    evidence configurations at rates far above the frozen ENG bounds, although the CI/LV tests and records of S3–S4
    (small N, other configurations) stayed within them. The attribution is open (amendment A-7, outline). [2026-12-08:
    attributed; A-7 lists the fixes.]
20. Full-disintegration share (2026-12-08; missed-region rule of TP-3533 eqs (38)-(39), transcribed faithfully). For r_P < r_T, every cell with total ΔA = Δ_abr + Δ_abl (eq. (24)) ≥ A_P − 0.5 is
    assigned to the (0,0) channel (the projectile 'disintegrates into single nucleons', no α); for r_P ≥ r_T that
    region is ignored (σ_dropped). At 250 MeV/u the (0,0) share of the channel weight is 0.660 for 12C + 16O and
    0.836 for 4He + 16O; 16O + 16O and 12C + 12C give 0 (equal radii; dropped). Under the abraded-only reading the
    shares would be 0.003 and 0.34, but that reading contradicts the printed symbol (missed-region check of 2026-12-08, `validation/plans/v3-009/nucfrg2-missed-region-check.md`). The size follows from the implemented ΔA(r) curve, whose top region
    is 50–57 % of the geometric area for C + C and C + O, although the TP calls it 'the central collisions'. The
    'single nucleons, no α' assumption is physically poor: measured 12C breakup has an α production of the order of
    1 b at 400 MeV/u (Toppi et al., PRC 93 (2016) 064601 — FROM MEMORY, not verified) and large multi-α channels;
    4He mass-changing exceeds charge-changing (Horst 2019, EXFOR O2441). Expected effects: more free protons and
    fewer α in BUILD-Z (Z = 1/2), THIN, DIST and SR-1 M; more protons above 250/500 MeV. No change in V3-009.
    Campaign 2 grades the model as transcribed. Any correction is a later source-justified decision (A-8) with its
    own blind discriminator, never justified by the TOPAS comparison. [2026-12-15: "A-8" here is read as A-9 or later; A-8 is the sequencing amendment and makes no model change.]
    [2026-12-15, citation check (planner, record-level web search, no number read): the Toppi et al. PRC 93 (2016) 064601 record
    describes 12C on a GOLD target at forward angles, not a water-like target; the "order of 1 b" alpha-production figure above stays FROM MEMORY and unverified, is not a water-target value, and is used for no calibration, grading or verdict; a replacement source is left to the follow-up task. Not a clinical claim.]
21. Fast Z = 1 emission (2026-12-15, campaign 2, THIN-PV reading B at He 150, blind): behind 2 cm of water the TOPAS
    Z = 1 fluence per entrance He that carries an initial kinetic energy above the mid-rapidity value T_mid(E0) is
    1.56 x the ionmc Z = 1 fluence (THIN-PV; the velocity cut removes only 11-15 % of the TOPAS Z = 1 fluence), so the
    THIN-He deficit (campaign 1 -55 %, campaign 2 -43 %) is projectile-velocity Z = 1 that the transcribed model does
    not emit, not target-rapidity protons. The BUILD-Z-He Z = 1 deficit at 0.25 R80 (0.63-0.74) and the O Z = 1
    deficit at every plane (0.28-0.58) are consistent with it. Candidate sources are limitation 20 (the (0,0)
    full-disintegration channel with no alpha and the dropped equal-radius region), the one-nucleon-ablation
    partials and the Goldhaber-only momentum model; none is tested here. Not corrected in V3-009; A-8 territory. [2026-12-15: "A-8" here is read as A-9 or later; A-8 is the sequencing amendment and makes no model change.]
22. Campaign-2 TOPAS grading (2026-12-15): the ion nuclear model of this decision is not TOPAS-validated. For C and O
    the gating rows BUILD-Z, DIST, LAT-FRAG and THIN fail on the main, held-out and blind sets (TD-FULL-N-C passes;
    TD-FULL-N-O fails the R20 - R80 criterion at O 400 and O 200): ionmc overpredicts the Z >= 2 fragment fluences
    (C Z = 4 1.4-1.9 x; O Z = 2-4 and Z = 7 1.4-3.8 x TOPAS), the distal fragment dose (1.22-1.55 x in the 1-10 cm bins
    beyond R80) and underpredicts the Z = 1 lateral second moment (0.44-0.62 x). For He the Z = 1 build-up at 0.25 R80
    and THIN fail (limitation 21) while LAT-FRAG and TD-FULL-N pass on every set and DIST passes at the blind case
    only. ATT (report-only) is outside its 6 % everywhere (8-23 %). Every FAIL is preserved; nothing is re-graded;
    the disposition is an operator decision. Not a clinical claim.
23. Platform dependence of the ion + nuclear Python reference (2026-12-15, B1.0 correction 1): the pin fixture of B1.0
    (27a426e4) failed on the GitHub runner (Ubuntu 26.04) in the CI run 49585708187: the 4He 220 MeV/u configuration
    (P1) reproduces the pinned digest there, but every 12C and 16O configuration (P2-P8) differs, first in the per-
    history tally rows, while the same test on the experiment host reproduces all digests, also in CI-like mode (empty
    cache, LV env unset). Consequence: PY-REF is enforced by the host-bound pin
    (`tests/ionmc/data/v3_009_pyref_pin_host.json` fingerprint: platform, libc, machine, numpy, Python, CPU model; the
    pin file itself is unchanged) in the LV tier on the experiment host, where a fingerprint mismatch FAILS, and by
    the snapshot A/B comparison on every platform including CI: the live `_Reference` digest must equal the digest of
    the frozen pre-refactor `reference.py` (git 27a426e4, `tests/ionmc/data/reference_pre_b1_27a426e4.py.txt`, sha256
    4919d0c0...cb6) on the same machine, bit for bit, naming every differing component; off the recorded host the pin
    test warns with the differing components and skips. Cross-platform bit-reproducibility of the ion + nuclear Python
    reference is NOT claimed; it is recorded as decision 0047 limitation 23. The cause is to be isolated in B1
    (candidates: libm transcendental functions in the A-6 closure; the Warp-built exact-Omega mapping packs). Nothing
    else changes: no tolerance, row or gate is relaxed.

## Uncertainty

Tripathi validity ≈ 5–10 % against data at 100–400 MeV/u [M, R:86]; uncalibrated partials may miss He/H yields by
tens of percent [M]; the Glauber–Gribov independence of the TOPAS σ_R is [M] and a step-1 smoke prints it (P-XS).

## Validation strategy

Plan `validation/plans/v3-009-acceptance.md`: verification rows (P-*), construction qualification (QUAL-*),
conservation (CONS-*), contract (CAP-*), LET self-consistency (LET-*), regressions (REG-*), and TOPAS-graded rows
(ATT, BUILD-Z, DIST, LAT-FRAG, THIN, TD-FULL-N and the O-* rows) on fresh blind cases behind a reviewed sample seal,
each with a negative control that must fail.

[2026-12-05, process finding (S6b-1 fix 2)] A cache-only pin (`tests/ionmc/test_nuclear_transport_config.py`,
CAPABILITIES_SHA256) was stale since d4d68a7 because the test runs only with the data cache and was not in the LV rerun
sets after S3b; it is now in the LV rerun set. Every test that skips without the cache must be part of the LV reruns
of each step that can change its subject.

## Expected tradeoffs

Python-only and slow (counts frozen by rule from the measured rate); wider tolerances on the uncalibrated path;
simpler light-fragment kinematics than QMD.

## Preserved obligations

0041 unchanged; every existing stopping spec unchanged; warp kernels and `MAX_PARTICLES` unchanged; nuclear-off ion
runs bitwise equal to V3-008; V3-007 influence rows green; no table in Git; no clinical claim. [2026-12-15, A-8: superseded on this branch for `warp-cpu` float64 after the B1 rows of the plan pass; `warp-cuda` and warp float32 stay refused; text kept.]

## Later validation outcome

To be filled at integration (rows, exact SHAs, verdicts). Not a clinical claim.

[2026-12-07, status] The ionmc evidence samples (main, held-out, THIN and the controls) are sealed at de0c2a15
(evidence SHA ecdd6b85; plan S7 Status entry); no row is graded yet. Grading follows in S8b against the TOPAS package
of S8a.

[2026-12-08, status] The TOPAS reference evidence of S8a is complete (52 parts: 51 at code_sha 96720385, one at its ancestor
eb64e763 with byte-identical bundle files; records committed
at 5f161007 under `validation/results/nuclear/v3-009/topas/`); no ionmc quantity was recomputed and no row is graded
yet (S8b).

[2026-12-08, campaign 1] CONS-5 FAIL as recorded: 23 of the 25 evidence units with counters exceed the frozen counter bounds of §6 /
CONS-5 (`partition_failure` up to 3.2 %, `fragment_above_domain` up to 8.4 % with an energy fraction up to 1 %,
`generation_cap_overflow` up to 2.3 %); under §6 these runs fail closed, and no TOPAS comparison is computed on them.
THIN-He is to be graded (case 11 and its control within the bounds; grading records `grading/cons5.json` and
`grading/thin-he.json`, cited by commit in the plan once written); every other TOPAS-graded row is
not evaluable in campaign 1. Campaign 2 follows by prospective amendment (A-7, outline); campaign 1 stays recorded.
Not a clinical claim.

[2026-12-15, campaign 2, GRADED ONCE] Evidence: ionmc summaries sealed at 7313726e (seal commit U = 59d46ffe, review
REVIEW-869174a5, VAL-20261215-044820-7DB69A); 37 TOPAS runs (the PA smoke at 314e6981, the 36 blind and report-only runs at 58c96901; records d84e6e25); grading records
`grading/cons5-c2.json` and `main-c2.json` (e9adb001), `heldout-c2.json` (864eef35), `blind-c2.json` (8e87a764),
`report.md` (2f8d0671); the blind cases 16-21 were sealed before any TOPAS bundle existed and no TOPAS point value of
16-21 was displayed before `blind-c2.json`. CONS-5: PASS (0 of 31 units violate; the A-7 fixes hold at the evidence
N). All 17 negative controls FAIL (discriminating). Row verdicts (main / held-out / blind; a FAIL stays FAIL):
BUILD-Z He, C, O FAIL in every set; DIST He FAIL / FAIL / PASS, C and O FAIL in every set; LAT-FRAG He PASS in every
set, C and O FAIL in every set; TD-FULL-N He PASS and C PASS in every set (the held-out set is seen-reference), O FAIL
/ PASS (seen-reference) / FAIL on the R20 - R80 criterion; THIN He, C, O FAIL (main and blind); THIN-PA FAIL (bitwise
equal to THIN, as expected in A-7(iv) item (6)); THIN-PV FAIL with readings He B, C C, O C; ATT (report-only in
campaign 2) outside 6 % at every case (8.4-23.2 %). Pattern: ionmc emits too few Z = 1 (He: 0.63-0.74 of TOPAS at
0.25 R80; O: 0.28-0.58 at every plane) and, for C and O, too many Z >= 2 fragments (C Z = 4 1.4-1.9 x, O Z = 2-4 and
Z = 7 1.4-3.8 x), deposits 22-55 % too much distal dose (DIST bins), and gives Z = 1 lateral second moments 38-56 %
too small for C and O (0.44-0.62 x). THIN-PV (the held-out discriminator for the campaign-1 THIN-He FAIL): the projectile-velocity
cut removes 11-15 % of the TOPAS Z = 1 fluence behind 2 cm for He and < 0.1 % of any Z >= 4 fluence; He reads B (the
Z = 1 deficit is fast Z = 1 that ionmc does not emit; the slow-proton attribution hypothesis of 2026-12-08 is NOT
supported; limitation 21); C and O read C as pre-registered, and the C Z = 4 / O Z = 7 excess (ionmc about 2 x TOPAS)
is a fragment-yield discrepancy, not a velocity-class effect: consistent with the partial-cross-section model (§2,
QUAL-6 FAIL, O uncalibrated) but not isolated to it (the total reaction rate, multiplicity, re-interaction and transport
also enter, and ATT disagrees as well). The
pre-registered consequences apply: the distal fragment field is theory-only at He 220, C 400, O 300, O 400 (S8b
downgrade); oxygen fragment build-up and distal fragment dose are theory-only (A-2); the ion nuclear capability of
this decision is NOT validated against TOPAS. Validated against TOPAS (blind): LAT-FRAG-He, TD-FULL-N-He,
TD-FULL-N-C, and DIST-He at the single blind case 16. Plan §F: the STOP condition (gating row FAIL without a reviewed
prospective amendment) is met; the integration criterion is not met; no tolerance or row is relaxed; the task's
disposition is requested from the operator by intervention (authorization; precedent IR-20261116-204824-29B867 for
V3-008). Any model correction is a later source-justified decision (A-8) with its own blind discriminator, never
justified by these TOPAS comparisons. Not a clinical claim. [2026-12-15: "A-8" here is read as A-9 or later; A-8 is the sequencing amendment and makes no model change.]

[2027-01-02, reading note; plan A-17, ninth dated correction] The sentence above that begins "Validated against TOPAS
(blind)" is of 2026-12-15 and claims no validation: it lists rows that passed in campaign 2 against the specified TOPAS
configuration. For TD-FULL-N-He and -C only the cases 16 and 17 were blind; the TOPAS point values of cases 1 to 10 had been
displayed before that campaign. Campaign 3 has since recorded DIST-He FAIL and TD-FULL-N-He, -C and -O NOT PROVEN;
LAT-FRAG-He passed there. TOPAS agreement is not data validation. Not a clinical claim.

[2026-12-15, operator disposition] IR-20261215-104439-4BBA08: Option B. PR #97 stays unmerged, the campaign-2
outcome above stands as graded, and the work continues on the branch under A-8 (B1 warp-cpu backend parity and
performance; B2 investigation; B3 campaign 3 with fresh blind cases). This section is filled again at integration.
Not a clinical claim.

[2026-12-29, campaign 3, GRADED ONCE] Records commit 4cab812c; the outcome, the disclosed grader DEFECT and the "no switch" result are in the header entry "Later validation outcome (2026-12-29, A-13 campaign 3 …)"; the integration criterion is not met and PR #97 stays unmerged pending the operator decision of A-13 (17). Not a clinical claim.

[2027-01-02, merge disposition] PR #97 may be merged, after its remaining gates, under plan amendment A-17 with section F not met; the frozen statements are in the header entry "Later validation outcome (2027-01-02, merge disposition …)". Every verdict above stands. Not a clinical claim.

## Amendments

### A-1 (2026-11-30, prospective, before any table build; S1 fix 1, Codex REVIEW-b93a6315 on 0a6d5ef3): branch and role rule of §2

σ_R is evaluated with the LIGHTER collision partner in the "projectile" role of the TP rules. The TP form is symmetric
in E_cm, and the light-system rules of TP-1999 are keyed to the light partner. The asymmetry term
0.91 (A_T − 2 Z_T) Z_P/(A_T A_P) and D, T1 and R_c are therefore taken with the swapped roles (light partner = P).
Consequences: a 12C or 16O beam, or a Li…O fragment, on H uses the TP-1999 p + X rule (eq. (10): T1 = 23 for protons, the TP
prints "T1 = 18(23)" with 18 for neutrons; D = 1.85 + 0.16/(1 + exp((500 − E)/200)); the TP-1999 R_c table
p + d 13.5, p + 3He 21, p + 4He 27, p + Li 2.2, else 1; X_m as printed). The TP-3621 D = 2.05 proton rule is the
superseded alternative (`docs/research/nuclear-physics.md:16,49-56` recommends the light-system branch). The same
p + X rule gives the proton σ_R of the §6 Z = 1 estimate (one convention everywhere); on d, t, 3He or 4He partners the light branch applies; heavy–heavy pairs use the
universal branch. The energy argument is the kinetic energy per nucleon of the relative motion, which is the same in
both rest frames. ENG: the TPs do not state the inverse-kinematics convention. Rows: QUAL-1 (extended points and the
positivity and continuity check on H). Not a clinical claim.

### A-2 (2026-11-30, prospective, before any evidence sample; the sample seal has not happened; S2b): QUAL-6 outcome

QUAL-6 attempt 1 FAIL (5 of 12 printed TP-3533 Table 3 values within 10 %; an orchestrator engineering rule not in the
TP, "shift the unbound fraction to A_F − 1 before the charge split", piled cross section onto A = 7) and attempt 2
FAIL (4 of 12; the TP-consistent rule: Rudstam charge split first, then the A = 9 ÷ 2.6 and A = 7 × 1.25 rules, then
the unbound fractions removed from their (A_F, Z_F) channels and reassigned to their particle-decay products); both
records preserved and never re-graded (source: S2b diagnostic records, scratchpad notes of 2026-11-30, and
`validation/results/nuclear/v3-009/qual6-attempt-1.json` / `qual6-attempt-2.json` (committed with S2b)).

*Superseded in its cause statement by the S2b fix 1 paragraph below.*

Cause. The NUCFRG2 equations (1)–(39), (59)–(60), (A1)–(A13) were transcribed from the TP-3533 page images by one
agent and re-read independently by a second (54/54 agree; (A9) printed μ^(1/2) is a misprint for μ³ by continuity;
(A4) uses r). Diagnostic pattern (12C + C 250 MeV/u): 11B matches (57.3 vs printed 56.3 mb) but 11C is 10.6 vs printed
56.2 mb, because the printed single-nucleon-removal charge split is ≈ 50/50 while the transcribed Rudstam formula (eq.
30, S = 0.486, T = 3.8e-4, R = 11.8/A^0.45) gives 11C : 11B ≈ 0.18 (the same formula reproduces the printed 10B : 10Be
: 10C ratios 94 : 5.7 : 0.6 % at ΔA = 2). The printed σ(ΔA) falls with ΔA (≈ 113, 61, …, ≈ 32 mb at ΔA = 5) while the
transcription gives a nearly flat 68, 67, 67, 64, 60, 53 mb; the surface-energy ambiguities (argument of the f factor;
E_s vs E'_S in eq. 22) change nothing material (variants tested). Conclusion: the TP-3533 implementation used rules
the report does not state (at least the ΔA = 1 charge split and the ΔA(b) excitation shape); reverse-engineering them
against the printed numbers would be fitting to the source's outputs, which the plan forbids.

Declared construction: "NUCFRG2-type abrasion–ablation: the TP-3533 equations as transcribed (two independent
readings, committed in `validation/results/nuclear/v3-009/nucfrg2-equations.md`) with the TP-consistent
unbound-fraction rule; the printed NUCFRG2 outputs are NOT reproduced (QUAL-6 FAIL preserved)". Consequences: (a) the
model is never called NUCFRG2; documents and the ledger say "NUCFRG2-type (transcribed, not reproduced)"; (b) the
quantitative anchors of the partial cross sections are the frozen data calibration (QUAL-7: 4He on H and O, Horst
2019; 12C on water, Toshito 2007 and Golovchenko 2002) and the TOPAS comparison rows; (c) 16O has no calibration data
(S1), so its partial tables rest on the transcribed model alone: the 16O fragment rows (BUILD-Z, DIST, LAT-FRAG, THIN)
keep the uncalibrated tolerance set AND carry the grading flag "construction not source-reproduced"; the S-PHYS-OXYGEN
claims for fragment build-up and distal fragment dose are limited to "theory-only, NUCFRG2-type model, uncalibrated"
unless those rows pass against TOPAS, in which case the TOPAS agreement stands on its own as the evidence; (d) S3 may
start under this declared limitation (this amendment records the cause, which satisfies the QUAL-6 "blocks S3"
sentence); (e) the QUAL-6 CI test becomes a REPRODUCIBILITY check of the recorded attempt-2 numbers (the committed
record equals a fresh computation to 1e-9), not a pass gate; (f) the limitation is carried into decision 0047 "Known
evidence limitations" and the V2-ION / V1-MUST-005 ledger notes. Not a clinical claim.

S2b fix 1 (2026-11-30, before any sample; Codex REVIEW-acb79aee, blocking). The module averaged the excitation energy
of eq. (23) before the nonlinear binning, whereas TP-3533 p.5 prescribes two ΔA(b) curves (E_x = E'_x and E_x = 0,
probability ½ each) whose cross sections are averaged; attempts 1 and 2 therefore evaluated a mis-transcribed model.
Classification: attempt 1 "preserved, not reproducible from committed code, excluded from the causal argument";
attempt 2 "superseded (mean-E_x treatment)". Attempt 3 (branch-wise evaluation; N_R denominator over every fragment
including light pieces; `validation/results/nuclear/v3-009/qual6-attempt-3.json`, reproducible by
`tests/ionmc/test_v3_009_ion_partition.py::test_qual6_attempt3_record_reproducible`) gives 3 of 12 within 10 %: FAIL.
Relative differences in the frozen case order: −0.775, −0.171, −0.162, −0.139, +0.014, −0.366, +0.015, −0.692, +0.073,
−0.139, −0.149, −0.316 (passes: 12C Z = 5 at 403 and 418 MeV/u, 16O Z = 7 at 441 MeV/u). 12C + C 250 MeV/u: σ(ΔA =
1…6) = 81.1, 50.8, 37.9, 31.6, 28.5, 26.9 mb (branches: E'_x 18.5, 37.1, 37.5, 35.8, 36.2, 37.0; E_x = 0 143.7, 64.6,
38.3, 27.4, 20.7, 16.8 mb); 11C = 12.6 vs printed 56.2 mb and 11B = 68.4 vs printed 56.3 mb: the printed near-equal
11C : 11B split is still not produced by the transcribed Rudstam formula, which reproduces the printed ΔA = 2 isotope
ratios; N_R = 1.019; σ_abs (retained) 357.3 mb [superseded by S2b fix 2]; dropped σ 7.2 mb. Conclusion unchanged in substance: the TP-3533
implementation used at least one rule the report does not state (the ΔA = 1 charge split); no reverse-engineering; the
construction stays "NUCFRG2-type (transcribed, not reproduced)"; consequences (a)–(f) unchanged, with (e) now the
reproducibility check of the attempt-3 record (fresh computation equals the record to 1e-9), not a pass gate. Source:
S2b fix 1 diagnostic records and scratchpad notes of 2026-11-30.
(S2b fix 2, 2026-11-30, Codex REVIEW-1c490fb0) N_R is now computed with the model's absorption cross section σ_abs =
Tripathi σ_R and the denominator Σ A_j σ_j over EVERY inclusive fragment yield (light pieces, dropped shares as single
nucleons, branch-mixture weighted): 12C + C 250 MeV/u σ_abs = 858.96 mb, Σ A_j σ_j = 4293.7 mb, N_R = 2.4006 (the
earlier N_R = 1.019 with a retained-yield σ_abs of 357.3 mb is superseded); 16O + C 441 MeV/u σ_abs = 994.48 mb, N_R =
1.897. N_R > 1 because the TP drops the central full-disintegration region for r_P ≥ r_T; N_R is diagnostic, not
applied. The light-particle partitions are branch-specific mixtures (up to four candidates per channel, weights by
branch σ share). None of the 12 QUAL-6 values changed (3 of 12, FAIL). The attempt-3 record carries the module and
ion_xs hashes, the clean commit and src/ionmc tree named in the record itself (`computed_at_head`, `src_ionmc_tree`, verified by the reproducibility test; the record is regenerated at a clean commit whenever ion_xs.py or ion_partition.py change — S2b fix 3b at 41b3797b, S2c stage 1 at b0fa134f; the first binding statement naming 3e4c9016 was wrong and is superseded) and the gate wording "every one of the 12 values within 10 %", and every
diagnostic is reproduced by the committed test. Not a clinical claim.

[2026-12-08, QUAL-6 attribution note; no re-grading, the FAIL stands] Attribution of the 12C + C 250 MeV/u 11C deficit
(ours 12.6 mb vs printed 56.19 mb): It is not reached by the missed-region rule (r_P = r_T; the top region is dropped,
and the ΔA = 1 bin is identical under both readings). It comes from (1) the eq. (30) Rudstam charge split at A = 11,
which gives 11C = 15.5 % of the A = 11 yield vs the printed 50 % (at A = 10 the Rudstam split matches the print:
10C/10B 0.0065 vs 0.0064). The TP code evidently does not use Rudstam for ΔA = 1; its 50/50 matches the Z_P/A_P ratio
of eq. (33). And from (2) the one-nucleon-removal cross section σ(ΔA = 1) = 81 mb vs 112.5 mb printed (−28 %; the E_x
= E'_x branch gives only 18.5 mb). Recorded as attribution only (missed-region check of 2026-12-08); no change in
V3-009.

### A-3 (2026-11-30, prospective, before any sample; S3 preparation): kinematic closure replaces "shift = 0"

Physics. With every product momentum drawn around zero in the projectile rest frame and no longitudinal shift, the
products keep the projectile's velocity on average, so the mass deficit Q and the products' Fermi kinetic energies (≈
50–150 MeV) cannot be paid by the relative motion. The on-shell condition M_res ≥ M_res,ground of §4 step 3 then fails
for about 64 % of draws on 12C, and 16 redraws leave ≈ 8e-4 of events in `partition_failure`, above the CONS-5 bound
of 1e-4, while the redraw filter biases the accepted momentum distribution (S3 design notes of 2026-11-30,
orchestrator scratchpad, open point 1). Closure requires the products' total longitudinal momentum to point backward
in the lab by ≈ (E_T/p_T)·ΔE, about 165 MeV/c for 12C + C at 250 MeV/u. That backward shift is what the empirical
Morrissey systematics describe, so a kinematic closure can replace the unverifiable empirical value (P-MORR).

Decision. After the Fermi-motion draws (Goldhaber parallel width, Van Bibber transverse term) the whole
projectile-like product system receives one common Lorentz boost along the beam axis, solved per event so that the
target residual is exactly on-shell at its ground mass: E*_res = 0, T_res from the recoil into `nuclear_local`,
`nuclear_binding` = Q as before (ENG, recorded). The resulting mean shift per event is persisted as a diagnostic and
compared, report-only, with −8 MeV/c per removed nucleon (row EVT-4). Redraws (≤ 16, then `partition_failure`) remain
only where no real solution exists (product invariant mass above the available energy). EVT-2 is evaluated in the
projectile frame BEFORE the closure boost; CONS-6 is unchanged (closure exact by construction) and the CONS-5 bound is
unchanged. Not a clinical claim.

#### A-3 refined (2026-11-30, before any sample; Codex REVIEW-3fbe9843 on aa312f62)

Frame and sign convention. Work in the projectile rest frame with the beam axis z; the target moves along −z with P_T
= (E_T, 0, 0, −p_T), E_T² − p_T² = M_T², so P_in = (E_in, 0, 0, −p_T) with E_in = m_P + E_T and s = E_in² − p_T² =
m_P² + M_T² + 2 m_P E_T. The sampled product system (fragment plus partition pieces, Fermi-motion draws) has total
four-momentum (E_0, p_⊥, p_∥0), invariant mass M_prod² = E_0² − p_⊥² − p_∥0² and transverse mass M_⊥² = M_prod² + p_⊥²
= E_0² − p_∥0². A boost of the whole product system along z with rapidity y gives E(y) = E_0 cosh y + p_∥0 sinh y and
p_∥(y) = p_∥0 cosh y + E_0 sinh y, with p_⊥ unchanged.

Closure equation. The residual P_res = P_in − P_prod(y) is on-shell at the target ground mass M_T iff (E_in − E(y))² −
p_⊥² − (−p_T − p_∥(y))² = M_T². Because E(y)² − p_∥(y)² = M_⊥² is boost-invariant, this reduces to g(y) ≡ E_in E(y) +
p_T p_∥(y) = K with K = (s − M_T² + M_prod²)/2 = (m_P² + 2 m_P E_T + M_prod²)/2. The cross term is +p_T p_∥(y) because
the target moves along −z. With A = E_in E_0 + p_T p_∥0 and B = E_in p_∥0 + p_T E_0, g(y) = A cosh y + B sinh y, and
A² − B² = (E_in² − p_T²)(E_0² − p_∥0²) = s·M_⊥² > 0 with A > 0, so g(y) = g_min cosh(y − y*) with g_min = √s·M_⊥ and
tanh y* = −B/A.

Feasibility (replaces "product invariant mass above the available energy"). A real solution exists iff K ≥ g_min, i.e.
m_P² + 2 m_P E_T + M_prod² ≥ 2 √s·M_⊥, with s = m_P² + M_T² + 2 m_P E_T. The TRANSVERSE mass of the sampled product
system enters; for p_⊥ = 0 the condition is √s ≥ M_prod + M_T, the threshold. Otherwise the product momenta are
redrawn (≤ 16, then `partition_failure`).

Roots and selection. y± = y* ± arccosh(K/g_min). The chosen root is the one with the smaller |y| (the product system
stays closest to the beam velocity: peripheral fragmentation); a tie (|y+| = |y−|, measure zero) takes the negative y
(deceleration). The implementation asserts the rule per event, and the unchosen root's |Δp_∥| is persisted as a
diagnostic. Rows: EVT-4 (report-only closure-shift statistics), EVT-5 (gating root, sign, width and rate checks),
CONS-6 unchanged (exact closure). Not a clinical claim.

### A-4 (2026-11-30, prospective, before any sample): energy range of the calibration factors

Facts. S2c stage-2 diagnostic (frozen algorithm): 12C water-family factors f(ΔZ = 1) = 0.8737 (6 points), f(ΔZ = 2) =
1.3506 (5), f(ΔZ = 3) = 1.0986 (3); all 14 data points reproduced within max(2δ, 10 %); feasibility Q < 1 holds on O
(0.986–0.992) but FAILS on H at 14 nodes between 28.6 and 43.9 MeV/u (Q up to 1.088), where the uncalibrated Q is
already 0.976–0.980 and the data (113–364 MeV/u) give no constraint. 4He: f(H) = 0.5621 (Q 0.494–0.534), f(O) = 0.8804
(Q 0.848–0.861), feasible, all points within tolerance. Under the frozen rule the whole 12C projectile would revert to
uncalibrated because of nodes 3–8× below the data range.

Decision. The group factors f_k apply at every node with E/A ≥ E_lo, where E_lo is the lowest calibration-data energy
of that projectile (12C: 113 MeV/u from EXFOR O1044; 4He: the lowest EXFOR O2441 energy); for E_lo/2 ≤ E/A < E_lo each
factor ramps linearly in E/A from 1 at E_lo/2 to f_k at E_lo, and it is 1 below E_lo/2 (ENG; a smooth fade-out without
extrapolation of the data). The factor VALUES are unchanged (the frozen inverse-variance algorithm); the feasibility
rule (Q < 1 at every node, else the projectile reverts to the uncalibrated set) is unchanged and is re-evaluated under
A-4 (expected feasible: the failing 12C + H nodes lie below E_lo/2 = 56.5 MeV/u); E_lo per projectile is persisted in
the table sidecar (QUAL-7 (e)). A-4 changes the energy range of application after a feasibility failure outside the
data range; it was not made after inspecting any fit residual or any TOPAS comparison. The S1 record "12C calibrated"
stands under A-4 with the limitation that the calibration constrains only E/A ≥ E_lo. Not a clinical claim.

### A-5 (2026-11-30, prospective, before any evidence sample): EVT-5(c) becomes a recorded diagnostic

*Superseded 2026-11-30 by "A-5 revised" below (S3a fix 1, Codex REVIEW-e4f5ef37): EVT-5(c) is NOT converted into a
diagnostic.*

Outcome of the first execution (S3a, uncommitted tree; records validation/results/nuclear/v3-009/evt5-attempt-1.json
and evt4-cons6-record.json (committed with S3a)): EVT-5 for 12C → 11B + p at 300 MeV/u on O, 2e4 events: (a) root rule
exact, both roots verified on 2 000 events, PASS; (b) mean lab longitudinal shift −67.8 ± 1.2 MeV/c, PASS; (d) redraw
and `partition_failure` 0, PASS; (c) post-boost / pre-boost parallel-width ratio 0.9424, FAIL against the frozen
"within 5 %". Cause: the closure boost is a function of the sampled product system's total momentum, so it is
correlated with the fragment's parallel momentum and compresses the post-boost distribution by ≈ 6 % (the pre-boost
width equals Goldhaber: ratio 0.998); this is a property of the A-3 closure, not an implementation error.

Decision. EVT-5(c) becomes a recorded diagnostic: the ratio is persisted and reproduced by the committed test at the
fixed seed, with no pass gate. Sub-rows (a), (b) and (d) stay gating. The FAIL of the first execution stands as the
row's record and is never re-graded. The closure's deceleration relative to the empirical systematics is limitation
12. Not a clinical claim.

#### A-5 revised (2026-11-30, prospective, before EVT-6 is evaluated; S3a fix 1, Codex REVIEW-e4f5ef37)

EVT-5(c)'s first-execution FAIL (post-/pre-boost width ratio 0.9424 against "within 5 %") stands as a GATING FAIL of
the frozen row; the row is not converted into a diagnostic. The ratio stays persisted and reproduced by the committed
test as the row's record. EVT-5(a), (b) and (d) are unchanged.

Replacement discriminator, defined before it is evaluated: gating row EVT-6 (CI), a held-out evaluation of the full
kinematic chain after the A-3 closure. Forced channels 12C → 11B, 10B, 9Be, 7Be at 2.1 GeV/u on a 12C target
(kinematics only, no table; the closure energy uses the beam energy), 2e4 events each. The post-closure
parallel-momentum width of the fragment in the frame moving with the beam is compared with the Greiner et al. 2.1
GeV/u measured widths quoted in arXiv:2501.14354 Table 1 (11B 106 ± 4, 10B 134 ± 3, 9Be 133 ± 3, 7Be 145 ± 2 MeV/c).
These values were not used in the σ0 fit, which used only the FRAGM 300 MeV/u column, and they lie at a different
energy, so they are held out. Pass iff at least 3 of the 4 widths satisfy |w_model − w_exp| ≤ √((2σ_exp)² + (0.10
w_exp)²) (ENG, quadrature) and the 4th is within 25 %. The model prediction is computed once; no parameter may change
after the evaluation.

Integration gate. If EVT-6 passes, the EVT-5(c) FAIL is retained in the record and the integration gate treats it as
superseded by the held-out evidence, with the documented limitation that the closure compresses the sampled parallel
width by ≈ 6 % at 300 MeV/u. If EVT-6 fails, both FAILs stand and integration requires an operator authorization of
the retained failure (the V3-008 I3 precedent); no tuning.

EVT-4 correction. The S3a EVT-4 values were lab-frame shifts compared with the projectile-frame Morrissey systematics
(an error). The post-minus-pre shift is being recomputed in the projectile rest frame (S3a fix 1); the magnitude
relative to −8 MeV/c per removed nucleon is to be stated from the corrected record: projectile-frame post-minus-pre longitudinal shift of the heavy fragment per removed nucleon (S3a fix 1 record evt4-cons6-record.json, 3 000 events each): 12C on O 200 MeV/u −24.5 ± 2.3, 12C on H 300 MeV/u −37.4 ± 1.6, 16O on C 300 MeV/u −17.8 ± 1.3, 4He on O 150 MeV/u −35.7 ± 3.3 MeV/c (SE), i.e. 2–5× the −8 MeV/c Morrissey systematics; the earlier lab-frame values (−29.7 / −49.2 / −23.5 / −41.5 MeV/c) were compared in the wrong frame and are superseded. Not a clinical claim.

Outcome (2026-11-30, S3a fix 1 execution record; `validation/results/nuclear/v3-009/evt6-attempt-1.json`, reproduced
by the committed test; forced 12C → 11B + p, 10B + n + p, 9Be + 3He, 7Be + n + α at 2.1 GeV/u on C, 2e4 events each,
seeds 601–604, zero partition failures). EVT-6 FAILS: 1 of 4 widths within tolerance against the required 3 (11B 88.0
vs 106 ± 4, 10B 113.8 vs 134 ± 3, 9Be 117.1 vs 133 ± 3 outside; 7Be 131.2 vs 145 ± 2 within; all four within 25 %);
preserved, never re-graded. Interpretation (recorded, no tuning): the frozen σ0 = 94.6 MeV/c (FRAGM 300 MeV/u fit)
lies ≈ 11 % below the σ0 implied by the Greiner 2.1 GeV/u widths, and the A-3 closure compresses the width further (≈
6 % at 300 MeV/u, less at 2.1 GeV/u); the two data sets disagree at the 10 % level and the model follows the lower
one. EVT-5(c) FAIL and EVT-6 FAIL both stand as gating failures. Per the two-way rule above, integration of V3-009
requires an operator authorization of the retained failures (the V3-008 row I3 precedent: an Appendix-A style request
at the integration step); no model parameter changes. Limitation 13 records the consequence. Not a clinical claim.

### A-6 (2026-11-30, prospective, before any evidence sample; Codex REVIEW-5ef07e11 on 7f0f42e4): closure on the participants

Model revision (physically motivated, not a parameter fit). The spectator projectile-like fragment keeps its drawn
projectile-frame Fermi momentum (Goldhaber parallel width with σ0, Van Bibber transverse term) unchanged. The
four-momentum closure of §4 step 3 is applied to the LIGHT-PIECE system only: the removed nucleons and clusters, the
participants, absorb the reaction energy. One common longitudinal boost of the light-piece system is solved with the
closed-form equation, feasibility condition and root rule of A-3 refined, with the product system replaced by the
light-piece system and P_in replaced by P_in − P_fragment; the target residual is on-shell at its ground mass; redraws
≤ 16, then `partition_failure`. For ΔA = 1 the single light piece's longitudinal momentum is fixed by the closure (one
unknown).

Consequences. The fragment's sampled parallel width equals the Goldhaber input width by construction (the A-3
compression is removed); the light pieces are decelerated instead (their mean longitudinal shift is negative). EVT-4
is re-defined to report the light-piece shift and the fragment shift separately; limitation 12 is rewritten. The
EVT-5(c) and EVT-6 FAILs stay recorded as evaluations of the A-3 closure. Under A-6 the EVT-5 row is re-executed as
EVT-5′ with the same criteria (a)–(d); (c) is expected to hold by construction and is kept gating as a consistency
check. EVT-6 is not re-run; its outcome is a recorded FAIL of the A-3 model.

New held-out gating row EVT-7 (frozen now). σ0,eff = the post-closure beam-frame parallel width of the fragment
divided by sqrt(A_F (A_P − A_F)/(A_P − 1)), for the forced channels 12C → 11B at 300 MeV/u and 16O → 15N at 300 MeV/u
(2e4 events each, fixed seeds), must agree with BOTH independent fitted reduced widths of arXiv:nucl-ex/0702050 (93.5
± 7.9 and 97.4 ± 8.0 MeV/c; acquisition 627e9be5e4924cdb81b6718f252f3b81; not used in any V3-009 fit or tolerance so
far) within 1 σ_exp (ENG). In addition the light-piece mean longitudinal shift must be negative (3 SE) and
`partition_failure`/N ≤ 1e-4. The S1 source notes place these fitted widths at ≈ 90 MeV/u (fragments A = 9–36, Be and
Ta targets; the source states σ0 is energy-independent at relativistic energies).

Pre-evaluation note (arithmetic, not a run). Because the fragment keeps its Goldhaber draw, σ0,eff ≈ 94.6 MeV/c,
within 1.1 and 2.8 MeV/c of the two values. EVT-7 therefore tests the frozen σ0 against independent data and the
absence of compression, not the light-piece closure itself. The closure is tested by EVT-5′ (a), (b), (d), CONS-6 and
the light-piece shift sign of EVT-7.

Integration rule. If EVT-5′ and EVT-7 pass, the EVT-5(c) and EVT-6 FAILs are retained as records of the superseded A-3
closure (documented, no waiver needed). If EVT-7 fails, A-6 is recorded as not validated and integration requires the
operator decision. Limitation 13 stays, with the dated correction of the EVT-6 interpretation. Not a clinical claim.

2026-11-30 (A-6 scope of EVT-7). EVT-7 tests the fragment width scale at small mass loss (ΔA = 1 channels) against two
independent fitted reduced widths. It does not test the participant (light-piece) closure, whose kinematics are
validated by CONS-6 (exact four-momentum closure) and judged by the TOPAS rows BUILD-Z and DIST for Z = 1, 2 (the
light pieces are the Z = 1, 2 yields in those rows). The Greiner 2.1 GeV/u widths imply a reduced width that decreases
with mass loss (≈ 106, 99, 85, 81 MeV/c for 11B, 10B, 9Be, 7Be). The FRAGM 300 MeV/u widths show a weaker,
non-monotonic trend (100.0, 98.6, 87.4, 94.2 MeV/c for the same fragments). The frozen single-σ0 Goldhaber form (σ0 =
94.6 MeV/c, inverse-variance mean) therefore overestimates the widths of large-mass-loss fragments against the Greiner
widths by up to ≈ 16 % (7Be: 168.8 vs 145 MeV/c), and it would still fail EVT-6 under A-6 by arithmetic (2 of 4). This
is a recorded limitation of the kinematic model (limitation 13), not a tuning target; a ΔA-dependent width is not
adopted in V3-009. Not a clinical claim.

Outcome (2026-11-30, S3a fix 2 execution record; records `validation/results/nuclear/v3-009/evt5prime-attempt-1.json`,
`evt7-attempt-1.json` and the regenerated `evt4-cons6-record.json`; the A-3 records `evt5-attempt-1.json` and
`evt6-attempt-1.json` are kept, tagged `superseded_by_amendment` A-6 and `reproducible_at_commit` 7f0f42e4, and their
reproducibility tests are removed). EVT-5′ (12C → 11B + p on O, 300 MeV/u, 2e4 events): (a) PASS (root rule exact;
closure residual 9e-15; on-shell residual 1.5e-15), (b) PASS (light-piece lab shift −79.4 ± 1.3 MeV/c; fragment shift
0 by construction), (c) PASS (width ratio 1.0000000000000002), (d) PASS (`partition_failure` 0, redraw rate 0.0012).
EVT-7 PASS: σ0,eff 94.26 MeV/c for 12C → 11B (+0.10 σ from 93.5 ± 7.9) and 94.27 MeV/c for 16O → 15N (−0.39 σ from
97.4 ± 8.0); light-piece shifts −81.3 and −70.1 MeV/c (negative at > 50 SE); `partition_failure` 0. CONS-6 under A-6:
`partition_failure` 0 everywhere; redraw rates on H 0.114 (4He), 0.193 (12C), 0.275 (16O), ≤ 0.001 elsewhere. EVT-4
(report-only; light-piece system, per removed nucleon, projectile frame): 12C on O 200 −35.9 ± 2.9, 12C on H 300 −50.5
± 1.6, 16O on C 300 −27.6 ± 1.5, 4He on O 150 −65.8 ± 5.2 MeV/c (the participants carry the deceleration). Both gating
rows (EVT-5′, EVT-7) pass, so under the A-6 integration rule the EVT-5(c) and EVT-6 FAILs are retained as records of
the superseded A-3 closure (documented; no waiver needed). EVT-7 tests the ΔA = 1 width scale, not the participant
closure (A-6 scope paragraph above); limitation 13 stands. Not a clinical claim.

### A-7 (2026-12-08, prospective, before any campaign-2 sample; frozen when the probe record enters the cap value): campaign 2 after the CONS-5 fail-closed

**Status of campaign 1 (unchanged).** CONS-5 FAIL (23 of the 25 units with counters); THIN-He FAIL (graded 2026-12-08);
the other TOPAS-graded rows are not evaluable in campaign 1; the seal de0c2a15 is preserved.

**Frozen (unchanged by A-7):**
- every plan row text, tolerance set and bound (CONS-5: `queue_overflow` = `genealogy_overflow` = 0;
  `partition_failure`, `fragment_above_domain`, `fragment_untabulated`/N ≤ 1e-4; `fragment_above_domain_energy` ≤
  1e-4 × initial; `generation_cap_overflow`/N ≤ 1e-3);
- the cases 1–13, N, B and the shards;
- the controls and their definitions;
- the S8b pre-registration (1)–(9);
- the SEEN flags;
- the blind cases 16–21 and the THIN-PA row (below);
- the target nuclides;
- the support matrix (§14), except the internal domain upper edge named in (i);
- the §6 EM-only Z = 1 treatment;
- the A-6 closure, except the fallback of (ii).

**Changes.** Each is justified by the attribution (internal counters and event sampling), independent of any TOPAS
value. Each lands as reviewed code with its regression before any campaign-2 sample.

#### (i) Stopping/transport domain extension: `fragment_above_domain` (CONS-5 attribution of 2026-12-08, `validation/plans/v3-009/cons5-attribution.md`)

**Finding.** Under A-6 the light pieces take the fragment's Goldhaber fluctuation. At 400 MeV/u a ≈ 1.3σ draw lifts
a proton above 500 MeV, the `bethe-ionmc-v2` upper edge (`stopping_models.py:256`). That gives up to 8.4 % of
histories with dropped energy up to 1 % of `initial`; most are protons (≈ 90 %), then d, α and rare Li. A kinematic
cap is rejected as an artificial bias.

**Change** (after the A-7(i) verification of 2026-12-08, `validation/plans/v3-009/a7-stopping-v3-verification.md`):
- A new immutable stopping id `bethe-ionmc-v3` (0044 immutability; v1/v2 untouched): the v2 formula unchanged,
  including the Sternheimer density effect it already evaluates, and the per-species water rows, extended to 1–1000
  MeV/u for every registered species.
- **Frozen construction rule:** the v3 energy grid = the v2 nodes (`stopping.log_grid`, 541 nodes on the v2 domain) +
  an appended extension segment to 1000 MeV/u. A fresh `log_grid` to 1000 MeV/u would give 601 nodes sharing only one
  node with v2. Interpolation is unchanged on the v2 domain, so S and range on the v2 domain are bitwise equal to v2.
- **Ion-nuclear table:** BOTH grids are extended to 1000 MeV/u. The Z ≥ 2 grid (`grid_e_per_u`) and the Z = 1 grid
  (`z1_grid`; p/d/t above 500 MeV/u currently raise, `ion_tables.py:331-333`) are both bounded by
  `e_max_per_u = 500` (`ion_build.py:69`). The grids are linspace in ln E (`ion_build.py:81-82`), so no extension
  preserves the old nodes: every node moves, and the table id is new.
- **Calibration** (not a new decision): the frozen §3/A-4 rule already applies f_k at every node above the data
  energies ("extrapolation beyond the data energies is declared"). The Q < 1 check is re-evaluated at the new nodes;
  a failure reverts the projectile (QUAL-7 sidecar rule).

**Physics justification** (verified 2026-12-08, the A-7(i) verification, `validation/plans/v3-009/a7-stopping-v3-verification.md`):
- **Density effect.** v2 already evaluates δ (`stopping.py:223-233, 410`; water Sternheimer parameters
  `materials.py:167,181`). For water δ = 0 below βγ = 1.738 (936.1 MeV/u); at 1000 MeV/u δ = 0.024–0.027 (p…O), i.e.
  ΔS/S = −1.20e-3 … −1.35e-3. The v2 formula carries over unchanged; no bound is needed for water. The non-water §14
  compositions have no Sternheimer data (δ = 0), already a v2 limitation; the estimate is up to ≈ 2 % of S at 1 GeV/u
  (theory-only materials; limitation update).
- **Shell, Barkas, Bloch: verified.** These are closed forms with no 500 MeV/u edge.
  - Shell (Bichsel, lower limit only): C/Z = 2.3e-4 at 1 GeV/u.
  - Bloch: exact series.
  - Barkas (ARB F table): clamps to F(0.02) for the H target above ≈ 305 MeV/u, already inside v2; qL1 ≤ 5e-5 of L.
- **LS/Mott beyond the default: verified bound ≤ 1.1e-3 of L.** (ΔL_LS − Bloch − Mott)/L at 500 → 1000 MeV/u:
  α 4.7e-5 → 4.3e-5, C 4.2e-4 → 3.9e-4, O 7.5e-4 → 6.9e-4, p (no Mott in v2) 9.6e-4 → 1.03e-3. The default
  convention (LS off) is consistent with v2; this is recorded as a limitation.
- **Effective charge.** Fully stripped (as v2).
- **Tripathi σ_R.** The TP-3621 abstract states validity "for the entire energy range from a few AMeV to a few AGeV"
  (NTRS 19970022375; no cached copy; ENG note).
- **Selection (CAP-4; orchestrator decision 2026-12-08):**
  - with ion + nuclear, an explicit `bethe-ionmc-v2` is refused (fail closed, `UnsupportedCombinationError` naming
    the fragment-domain reason), and the default rule becomes `ion-nuclear-v3-default`;
  - v2 stays accepted for nuclear-off ion runs and readable in persisted campaign-1 results (frozen data);
  - no silent switching: the effective id is persisted as before.
- **Row STOP-ID-3:** `bethe-ionmc-v3` equals `bethe-ionmc-v2` bitwise at the v2 nodes (S, range and every table
  array on the v2 domain); v2 `spec_sha256` is unchanged; v3 has its own `spec_sha256`.

**Consequences, to regenerate and verify:**
- the new spec and `_BETHE_E_MAX`, plus the schema-1.2 frozen data copy for the reader (`_result_schema_1_2.py:93-96`;
  dated schema clarification);
- the default stopping rule for ion + nuclear (`stopping_selection.py:110-113, 598`) switches to v3; nuclear-off and
  proton defaults are unchanged (REG-1/REG-2/LET-3 bitwise; VERIFY);
- new transport tables (the scalar-libm path; the 32-table hash check extends);
- the ion MCS mapping coverage to 1000 MeV/u (mapping pin, D3 record: two-step);
- the LET water rows and envelopes up to T_lab,max,s (`channels.py:880-896`);
- the path terms (`nuclear/build.py:581-613`; T_lab,max,s = 1000 MeV/u × A_s), with the floor margins re-evaluated;
- the S2 qualification records (QUAL-1..7; QUAL-6 stays a recorded FAIL) and the S3a/EVT/CONS records, all by the
  two-step rule.

[2026-12-08, A-7(i) implementation note] With the builder-4 table format and the CAP-4 refusal of v2 + nuclear,
the sealed campaign-1 manifest can no longer be re-verified through the "run" contract. Decision: a VERIFICATION-ONLY
path. The loader accepts builder-3 tables only when explicitly asked (`legacy_builders`); the contract's
`validate(purpose="verify-sealed")` accepts only the frozen campaign-1 pair (`bethe-ionmc-v2` + table ca653279…) and
marks it non-runnable; the driver takes `--campaign 1|2`, with campaign 1 accepted only by the manifest, combine and
ledger-bind verification and refused by shard, prof1 and capprobe. Campaign 2 = `CAMPAIGN2_TABLE_ID`
d882c587a07ef61e31aa60e1f979604066df15ab12256c363c3203a6b556d095 (A-7(ii) builder-5: builder 4's 1000 MeV/u grids,
qualified Q < 1 at the new nodes, plus the build-time partition-feasibility exclusion; this supersedes the builder-4
id 2a609c61f9ee7ea6f29baa6a338ae5d41272132847694cfaf5a3f1feb8b69291) + `bethe-ionmc-v3` (spec_sha256 d7c21700…), node rule: the 541 v2 nodes + 61 extension nodes to 1000
MeV/u. The floor sweep passes for all ten frozen cases under v3 (minimum LS2 margin 1.55 at C 400 and O 250/300/400;
≥ 3.1 elsewhere; alpha 117–158); the mapping pin is unchanged; `CAPABILITIES_SHA256` is re-pinned d3f1e447 →
d4e4b0c8… (the capability report names v3). The sealed campaign-1 manifest must reproduce byte-identically through
the verification path (CONFIRMED 2026-12-08 at the clean A-7(i) commit edbed470: every planned campaign-1 shard's
effective-configuration digest and loaded table id recomputed through `validate(purpose="verify-sealed")`
equal the signed shard records bound by `seal-manifest.json`, 45 of 45 shards, 27 distinct configurations,
table ca653279…; log `telemetry/test-logs/20261208T104622Z-a7i-verify-sealed`; the `manifest --campaign 1`
subcommand itself refuses any HEAD other than the evidence sha by design, so the check used the driver's
own `_validate`/`build_config`/`eff_digest` functions from a read-only script).

#### (ii) Partition feasibility: `partition_failure` (CONS-5 attribution of 2026-12-08, `validation/plans/v3-009/cons5-attribution.md`)

**Finding.**
- 17 failed draws of the A-6 light-piece closure (no real root) occur at low E/A, mostly on 1H.
- They are 0 at ≥ 200 MeV/u and up to 99 % per event at 20 MeV/u.
- ≥ 90 % of failures come from the Fermi draws: zero widths reduce lat-O from 1.8 % to 0.1 %.
- The remainder is deterministic infeasibility near threshold (no C + H channel below ≈ 17 MeV/u, even with zero
  momenta).

**Change.**
- **(a) Build-time threshold.** Every channel whose zero-momentum closure is infeasible at the lower bracketing energy
  node is excluded from that node's CDF and added to σ_dropped (the S2c fix 3 mechanism: excluded, not
  redistributed). This gives a new table id.
- **(b) Runtime fallback.** After the 17th failed draw, all projectile-frame momenta of the event are scaled by the
  largest λ ∈ [0, 1) for which the closure is feasible. λ comes from a deterministic bisection with a fixed iteration
  count and consumes no extra random numbers (Philox reservation unchanged; VERIFY).
- **Consequence.** With (a), λ = 0 is always feasible at the event's energy (feasibility is non-decreasing in energy
  above the node; VERIFY), so `partition_failure` = 0 by construction. A new report-only counter
  `partition_lambda_fallback` records the fallback events; it needs a dated schema-1.2 clarification for the counter
  key.

**Biases (recorded, limitation update):**
- (a) σ_eff is slightly lower in the bins near the threshold (the last millimetres of fragment ranges; deposits there
  are local anyway). Limitation 11 is extended.
- (b) The momentum spectra are narrower for low-E/A fallback events (≈ 1 % of histories). Limitations 12/13 are
  extended.

**Rows.**
- New CI row EVT-8: event-level failure = 0 on the grid 10–430 MeV/u × targets {H, O} for 4He, 12C, 16O and every
  re-interacting fragment species (synthetic and full table, LV); the fallback fraction is reported.
- EVT-5′/EVT-7 records are regenerated (the ion_events module is bound). They must still pass. If one fails, the
  FAIL is recorded and the frozen-criteria rule applies.

[2026-12-08, A-7(ii) implementation note (builder-5, table d882c587…; worker log
telemetry/test-logs/20261208T113139Z-a7-partition)] Implemented rule (a precision of the amendment text; frozen as
implemented): at every energy node k a channel is excluded from the node CDF (its σ added to the dropped share, recorded
per node in the sidecar array `partition_excluded_mb`, never redistributed) when the A-6 closure with ALL projectile-frame
momenta zero is infeasible (K < g_min) at the LOWEST energy the node can be drawn at, grid[max(k − 1, 0)] (a node is also
drawn as the upper bracket of the interval below it; feasibility is non-decreasing in energy, so λ = 0 is then feasible
wherever the node is drawn); one infeasible partition candidate of nonzero weight excludes the whole channel (variants
"all candidates infeasible" / weight share give similar deficits). Runtime: after the 17th failed draw the last draw's
momenta are scaled by the largest feasible λ ∈ [0, 1) from a fixed 40-step bisection (no extra random numbers; the
uniform call sequence and the products of 4767 non-fallback events are bitwise identical to the pre-change code,
`ION_EVENT_BLOCKS` = 290 unchanged); counter `partition_lambda_fallback` (report-only, no bound). Row EVT-8: 0
`partition_failure` on the grid {10 … 430} MeV/u × {H, O} × {4He, 12C, 16O} on the synthetic (CI) and the full (LV) table.
Biases to carry into limitations 11–13: (a) the excluded σ fraction reaches 1.0 at 10 MeV/u on H and stays above 1e-3 up
to about 42 / 55 / 64 MeV/u (4He / 12C / 16O) on H; on O the maximum is 0.36 / 0.62 / 0.33, up to about 22 / 21 / 17
MeV/u; (b) fallback fractions (full table): 12C+H 0.45 at 50, 0.16 at 75, 0.02 at 100 MeV/u; 16O+H 0.57 at 30, 0.14 at
100; 12C+O 0.60 at 15–20; mean λ 0.25–0.8; about 0 above 150 MeV/u on H and above 30 MeV/u on O. These are low-E/A
(last-millimetre) model biases; the dose effect is bounded by the local deposition of those fragments (UNVERIFIED; the
campaign-2 TD-FULL-N / DIST rows test it). Not a clinical claim.

#### (iii) Generation cap: `generation_cap_overflow` (CONS-5 attribution of 2026-12-08, `validation/plans/v3-009/cons5-attribution.md`)

**Finding.** With cap 3, 0.07–2.3 % of histories reach a suppressed generation-3 interaction (O 400 1.4 %; lat-O
2.3 %; He 0). The per-generation ratio is r ≈ 0.2–0.4 (estimate).

**Change.** 0047 §6 "up to generation 3" is amended (the cap value N_cap is entered here from the probe record by a
dated note before freezing; until then A-7 is not frozen): the cap is the smallest value that meets ≤ 1e-3 at every
frozen case (including blind 16–18) by a forced-chain probe. Candidates are 5 or 6; the genealogy encoding allows up
to 6 (`rng/philox.py:159-179`; VERIFY that the id fits below 2^30 at the chosen cap).

**Consequences.**
- The stack bound Σ Z ≤ Z_P is unchanged (§10; CAP-STACK re-run).
- Path terms: N_s,max = m_s·(1 + (cap − 1)·⌊Z_P/2⌋) grows (O: ×9 → ×21 at cap 6). The v2 energy bound min(…)
  usually binds; the floor margins are re-evaluated.
- Memory of per-history rows and sub-accumulators is unchanged in structure.
- The Philox per-event reservation is unchanged; more events per history.
- REG-1 is unaffected (nuclear off).
- The probe record (cap → overflow fraction per case, N ≥ 1e4 events, non-evidence seeds of row 13) is committed
  before the choice.

[2026-12-08, A-7(iii) probe rule clarification (prospective: no probe has run; from review
REVIEW-23b339c812594169a10418d950e3ceef)] The probe runs every candidate cap EXACTLY (`ION_GENERATION_CAP` = c for c ∈
{5, 6}, one run per case and cap, N ≥ 1e4 per case, non-evidence seeds of row 13: k = i + 20·(c − 5) for case index i
in the probe case list, contingent second shard k + 50) and the selection quantity is the run's own
`generation_cap_overflow` counter divided by N, the quantity the CONS-5 rule bounds, not a history count inferred from
a higher-cap trajectory (a suppressed particle continues EM-only and can reach further candidates, so no lower cap is
reproducible from a cap-6 run). Choice rule: N_cap = the smallest c ∈ {5, 6} whose one-sided 95 % Clopper–Pearson
upper bound of the overflow fraction is ≤ 1e-3 at every probed case (1–13 and the blind cases 16–21); the point
estimates are reported. If neither candidate meets it: STOP (a criterion/model question; the cap is not chosen;
frozen-criteria rule). Readiness (fail closed): `capprobe` refuses until the A-7(ii) partition-feasibility builder is
committed; campaign-2 `shard`/`prof1` refuse until the frozen cap is entered in the driver. Every probe record is
bound to its signed host-run record, a clean code SHA shared by all records and reachable from HEAD, the campaign-2
table id, `bethe-ionmc-v3`, its case, cap, shard and ledger seed before aggregation. Statistical note (prospective):
the CONS-5 point rule `generation_cap_overflow` ≤ 1e-3·N admits only ⌊1e-3·N⌋ counts per unit, so the campaign-2 N per
unit is set before the rehearsal such that P(count > 1e-3·N) ≤ 1 % at the chosen cap's upper95 rate (Poisson), subject
to the host budget (STOP if unaffordable). Not a clinical claim.

[2026-12-08, A-7(iii) probe rule revision 2 (prospective: no probe has run; from review
REVIEW-d340b1b7574f4fabbeed5a35ce92432d)] (1) The candidate set is {6} (the genealogy maximum): a higher cap
suppresses fewer interactions and is the more complete model, and the path-term cost difference between 5 and
6 is immaterial (N_s,max = m_s·(1 + (cap − 1)·⌊Z_P/2⌋); memory unchanged in structure); the "smallest cap"
rule was a cost rule only and would have doubled the probe host time (19 cases × 2 caps × ≥ 1e4 histories).
The cap-6 probe seeds are unchanged (row 13, k = i + 20, contingent shard k + 50); the cap-5 ledger entries
are withdrawn unused. (2) The probe applies the candidate cap during validation AND transport (path terms,
tally capacity and effective metadata derive from the probed cap), records the full counter set and the result
validity; a record with `valid` ≠ True or a nonzero `genealogy_overflow` / `queue_overflow` is refused by the
aggregation. (3) `generation_cap_overflow` is a per-history count X_h ≥ 0 (several suppressed candidates per
history are possible), not a Bernoulli outcome, so no binomial bound applies. The probe retains the
per-history counts (histogram) and the choice rule on the i.i.d. history-level sample is: N_cap = 6 iff at
every probed case x̄ ≤ 5e-4 (the point estimate at half the CONS-5 bound: the margin, not a distributional
assumption, carries the guarantee) AND x̄ + 1.645·s/√N ≤ 1e-3 (the one-sided 95 % large-sample limit of the
mean from the sample SD s, N ≥ 1e4, reported with the full histogram); otherwise STOP (the cap is not chosen).
(4) Sizing of the campaign-2 N per unit: the non-parametric bootstrap of the probe's per-history counts (2000
replicates, fixed generator seed 20901300) gives P(Σ_{h≤N} X_h > 1e-3·N) per case for N ∈ {3000, 5000, 10000,
20000}; the campaign-2 N per unit is the smallest N of that grid with P ≤ 1 % at every case, entered by the
dated freeze note (STOP if unaffordable within the host budget). The Poisson sizing note above is superseded.
(5) Binding until the freeze: the aggregation requires every probe record's code SHA to EQUAL the (clean)
aggregation HEAD and records that commit's `src/ionmc` tree hash; the freeze note enters it as
`A7_FROZEN_SRC_TREE`, and campaign-2 `shard`/`prof1` refuse unless `HEAD:src/ionmc` equals it, so any
transport-code change after the probe requires a new probe. Not a clinical claim.

[2026-12-08, A-7(iii) probe rule revision 3 (prospective: no probe has run; from review
REVIEW-58e0021dae8e4259be317e100e242d64)] (1) No distribution-free finite-sample upper bound on the per-history mean of a
rare recurrent count is attainable at the 1e-3 scale with an affordable N: the per-history multiplicity has no hard engine
bound, and even with a multiplicity bound M the exact Bernoulli route M·p_u(95 %) on P(X ≥ 1) exceeds 1e-3 at N = 1e4 as
soon as about 5 histories are affected (M = 3) or for an all-zero sample (M ≥ 4), while Bernstein-type bounds are looser
still. The probe therefore makes NO coverage claim; the large-sample limit of revision 2 is withdrawn. The choice rule is
an explicit empirical margin rule: N_cap = 6 iff at every probed case the point estimate x̄ ≤ 5e-4 at N ≥ 1e4, reported
with the per-history histogram, the maximum multiplicity, the number of affected histories and the exact one-sided 95 %
Clopper–Pearson bound on P(X ≥ 1) (diagnostics). The test of the cap is the fail-closed CONS-5 gate on the campaign-2
evidence itself. (2) Sizing is a projection, not a guarantee: the bootstrap P(Σ_{h≤N} X_h > 1e-3·N) from the probe
histogram assigns zero mass to unseen tails, carries Monte-Carlo error (reported as its bootstrap SE), and the control
units are not probed. The campaign-2 N per unit is the smallest grid N ∈ {3000, 5000, 10000, 20000} with projected
P ≤ 1 % at every probed case (never below 3000), entered by the dated freeze note. A CONS-5-invalid evidence unit fails
closed as before; a CONS-5-invalid CONTROL unit makes its row NOT PROVEN (a row never passes on an invalid control; the
grader implements this before campaign-2 grading), so unprobed controls cannot produce a false pass. (3) Freeze binding
beyond `src/ionmc`: the aggregation records the driver-inputs digest (table id, physics options, stopping id, cases,
probe cases, the geometry/source constants and the source text of `build_config`) in `cap-probe.json`; the freeze note
enters `A7_FROZEN_PROBE_SHA256` (sha256 of the committed `cap-probe.json`) and `A7_FROZEN_INPUTS_SHA256`, and campaign-2
`shard`/`prof1` refuse unless the committed summary has that digest, its `n_cap` equals the frozen cap and the engine cap,
its inputs digest equals the frozen one and the digest recomputed now, and its `src/ionmc` tree equals the frozen one and
`HEAD:src/ionmc`. Addendum (2026-12-08, review REVIEW-564c7efd50f545719c359c7fd52b7e8e): the driver-inputs digest binds the complete driver source (normalized only in the four freeze-constant lines) and the canonical campaign plans (`shard_plan`, `rehearsal_plan`, `capprobe_plan`: controls, nuclear/thin modes, history plans, seeds) together with the `src/ionmc` tree, so any driver or plan change after the probe other than entering the freeze constants invalidates the freeze and requires a new probe or a dated re-binding amendment. Not a clinical claim.

[2026-12-08, A-7(iii) engine cap entered before the probe (review REVIEW-9c508db5617b424ab9017b63900834f6)]
`ION_GENERATION_CAP` = 6 is entered in the engine BEFORE the exact-SHA probe, so that the probe commit's `src/ionmc`
tree is the one the freeze binds; the probe then confirms the cap (x̄ ≤ 5e-4 at every case) or STOPs it, and on STOP
campaign 2 does not run under any cap until a dated amendment. The sealed campaign-1 records (cap 3) are verified under a
cap-3 override on the campaign-1 verification path only (`FROZEN_GENERATION_CAP`); the override is refused for every
campaign-2 run. Consequences at cap 6: N_s,max = m_s·(1 + 5·⌊Z_P/2⌋) (O: ×21 against ×9 at cap 3), the floor margins are
re-evaluated (values in the Status entry of the commit), the memory structure is unchanged and the Philox genealogy ids
stay below 2^30. Not a clinical claim.

[2026-12-08, A-7(iii) histories per batch at cap 6 (prospective, before the probe)] At cap 6 the LS2 sub-accumulator quantum at 300 histories per batch (2^-20) lies above the 2^-16·u precision floor for C and O (u ≈ 0.048), i.e. the path-term capacity growth costs one bit; cap 5 would not recover a full bit (capacity ratio 17/21). The designed remedy is applied as a run parameter: every campaign-2 unit and the cap probe run at 50 histories per batch (`CAMPAIGN2_HISTORIES_PER_BATCH`; n_batches = N / 50; the rehearsal uses 2 batches of at most 50 histories, which only lowers the quantum), the largest value of the sweep grid (300, 150, 100, 75, 50) at which the floor sweep passes every frozen and blind case on the campaign-2 table at cap 6 and which divides every planned N (75 also passes the floor but divides neither 5000 nor 10000; minimum LS2 margin 1.55). The sealed campaign-1 configuration (cap 3, 300 per batch) is unchanged and verified under the cap-3 override. The path-term rule string `PATH_TERMS_RULE` is not bumped: the formula is unchanged and the cap is an input read from the engine, not copied. Not a clinical claim.

[2026-12-08, A-7(iii) probe sharding (prospective, before the probe; review REVIEW-9d45d5344b804b7fb1597f1694c45796)] At 50 histories per batch a 10 000-history probe shard would need 200 batches, whose per-batch tally arrays of a full-depth case (≈ 2.2 GB) exceed the run memory budget (2^31 B); the probe therefore runs as four shards of 2 500 histories (50 batches each; seeds of row 13, k = 20 + i + 20·s for case index i and shard s = 0..3), all four required and summed per case before the choice rule and the sizing. A CI test validates the heaviest planned configurations (probe shard, main and THIN evidence shards, the largest sizing-grid N per unit as sharded by the campaign-2 plan) under the engine cap 6. Not a clinical claim.

[2026-12-08, A-7(iii) superseded probe records] Probe shards run at a code SHA other than the aggregation HEAD (the first
two shards of case 1 ran at 55769e3e before a lint-only commit) are superseded: never used, never deleted, listed in
`cap-probe.json` under `superseded_records` with their run ids and SHAs; exactly one record at the aggregation HEAD is
required per (case, cap, shard). Not a clinical claim.

[2026-12-09, A-7 FREEZE (cap probe complete; decision 0047 (iii))] Probe record `cap-probe.json` (commit f97fcb02, sha256

[2026-12-09, A-7 re-binding transition (prospective; before any campaign-2 run)] The driver's campaign-2 evidence plan
still used the campaign-1 seed rows 1–12 and lacked the blind units 16–21 (plan §C reserves rows 21–32, 33 and 34 for
campaign 2); no campaign-2 shard had been run. The correction changes the driver and the canonical plans, hence the
frozen inputs digest, but not a single physics input of the probe (the `src/ionmc` tree, table id, physics options,
stopping id, geometry and source, `build_config`, the probed cases, and the per-unit physics tuples ion / energy /
control / nuclear / thin / N / batches). The transition rule, defined and tested before use: `physics_inputs_digest()`
(all of the above; seeds, rows and k excluded by construction) must be identical between the driver as committed at the
probe SHA and the new driver; `capprobe-rebind --from <probe sha>` recomputes both inputs digests and both physics
digests from those two sources, refuses on any physics difference, and writes the records-only chain
`cap-probe-rebinding.json` (old → new inputs digest, the physics digest, the normalized-source diff and the evidence
units added). `require_a7_probe_binding` accepts a HEAD whose recomputed inputs digest ends the committed chain (sha256
pinned in `A7_FROZEN_REBIND_SHA256`) and whose recomputed physics digest equals every link's; any other drift still
refuses. `capprobe` is refused after the freeze. The campaign-2 rehearsal uses fresh seeds of the non-evidence window
(base 20905100) and includes the blind units. RE-BOUND 2026-12-09: `capprobe-rebind --from 89aa3ef3` at the clean commit 5b855767 wrote the chain record
`cap-probe-rebinding.json` (sha256 7d5e44f6f6949cc3bcf6afaff0b85a09afc65ebc4dd049bd4dc607274eac878c; one link
89aa3ef3 → 5b855767, inputs digest 696a2d53… → c4c36ee24d53343dfabab8973af6db534f5510d13cd40847729c13adf7d76e03,
physics digest d26ca01f219b038d8693a8ec6c1cf4cb385adadbd53a37370583cc711d4904c9 equal on both sides, evidence
units added case16–case21 only, none removed, no physics tuple changed); `A7_FROZEN_INPUTS_SHA256` is re-entered as
c4c36ee2… and `A7_FROZEN_REBIND_SHA256` as 7d5e44f6…; the campaign-2 seed ledger entries (rows 21–34) were merged
into `seed-ledger.json` by the committed `ledger` subcommand at the same clean commit. Round 2 (2026-12-09, review REVIEW-2cc57f913dbf4583b0a25c621881be36): the physics digest now covers every unit
including the blind ones; a re-binding link may only add blind units whose ion, energy and slab equal their probed case
and whose histories and batches equal the campaign-2 standard of their kind, must keep every existing unit's physics
tuple identical, and records both sides' physics digests and a separate core-physics digest; the gate compares the
recomputed full digest with the last link and the core digest with every link. The first chain record is regenerated
by the corrected generator before any campaign-2 run (its predecessor, sha256 7d5e44f6…, never authorized a run). RE-BOUND (round 2, 2026-12-09): the chain record was regenerated by the corrected generator at the clean commit
c129f7a2 (sha256 74694668cd69c4b3acc6ab5236d937baed9ac7f6b052a314be33259314c959aa; one link 89aa3ef3 → c129f7a2,
inputs digest 696a2d53… → 94c9d1739e3de93d452c9618eb82c4ce3cf7b5c84360fc7cb8c3edf036fe6c1f, physics digests
0cb3d6f2… → e64d27a5… differing exactly by the six added blind units, core physics digest ab74985c… equal on both
sides); `A7_FROZEN_INPUTS_SHA256` is re-entered as 94c9d173… and `A7_FROZEN_REBIND_SHA256` as 74694668…; the
round-1 constants (c4c36ee2…, 7d5e44f6…) and record never authorized a run. Round 3 (2026-12-14, review REVIEW-08b30a1215424508b44af4d364bba7f2): the first-link validator compares the plans as
multisets of full per-shard entries and requires the added entries to equal EXACTLY the frozen canonical blind plans
(all six units, their shard counts, histories and batches, for the evidence and the rehearsal plan); omissions,
duplicates and deviations are refused, and the run-time gate re-checks the canonical blind plans. The chain record is
regenerated once more before any campaign-2 run (the round-2 record, sha256 74694668…, never authorized a run). RE-BOUND (round 3, 2026-12-14): the chain record was regenerated by the round-3 generator at the clean commit
03fcc4f2 (sha256 1bde83baa7a1b6dd19f6a565b382cebadb0114c0343c2a3108aca4300fff98e6; one link 89aa3ef3 → 03fcc4f2,
inputs digest 696a2d53… → 0deec5be6d181961440d2357b63e787cc4932b9706a06c12260a9d6303c62fa5, physics digests
0cb3d6f2… → e64d27a5… differing exactly by the 12 canonical blind entries, core physics digest ab74985c… equal on
both sides); `A7_FROZEN_INPUTS_SHA256` is re-entered as 0deec5be… and `A7_FROZEN_REBIND_SHA256` as 1bde83ba…; the
round-1 and round-2 constants and records never authorized a run. Not a clinical claim. RE-BOUND (round 4, 2026-12-14; after the campaign-2 rehearsal, before any evidence run): the driver change of commit
0834562d (historical-driver loader at a deep temp path with the environment restored, identical-entry rule for a link
that adds no unit, CONS-5 table in `project`) changed the inputs digest; `capprobe-rebind --from e0255247` at 0834562d
appended the second link e0255247 -> 0834562d (0deec5be... -> c0ac131bb96851f6454967fbbd852760254668db6124bfb3295f899236ad77de; physics digests equal, e64d27a5dbdd3b2448de2dd8303350d89f6c11463054ba345bb2597607717e53; core
ab74985cd506c97d6e93ef98537a274a194a5d0fd6e1a1c7d3db169268ba80e5; no unit added, removed or changed); `A7_FROZEN_INPUTS_SHA256` = c0ac131bb96851f6454967fbbd852760254668db6124bfb3295f899236ad77de, `A7_FROZEN_REBIND_SHA256` =
e4e00be14d5c3d41b2aa51720c59da2a45b91224f74857f9ffe1d11058f1b3d3. The round-3 constants authorized the 67 rehearsal runs of 2026-12-14 only. Not a clinical claim. RE-BOUND (round 5, 2026-12-14; still before any evidence run): the independent review of the round-4 commit
(REVIEW-7a0d390a, changes required) found that the re-binding comparison omitted rows, k and seeds, so a link could
have changed pre-registered seed allocations unnoticed, that the CONS-5 table of `project` was not fail-closed, and
that `added_entries` was mis-counted; commit fdb6efd5 compares the full entries (seeds, rows, k), pins the blind
units' (row, k, seed) as `CANONICAL_BLIND_SEEDS_*` (also enforced by the run-time gate), makes the CONS-5 table fail
closed (every planned unit present, counters for every nuclear unit, disagreement is an error) and counts the added
entries from the multiset difference; for an adding link the non-blind REHEARSAL seeds necessarily shift (consecutive
allocation), so only the evidence seeds and the pinned blind rehearsal seeds are checked there (the rehearsal is
non-evidence). `capprobe-rebind --from 9017ad90` at fdb6efd5 appended the third link 9017ad90 -> fdb6efd5
(c0ac131b... -> e3cc31c05e3422c09d10f6206fc2b7743c0202eb9b915631f51e2d3e37afc57f; physics digests equal; no unit, seed or row changed;
added_entries 0); `A7_FROZEN_INPUTS_SHA256` = e3cc31c05e3422c09d10f6206fc2b7743c0202eb9b915631f51e2d3e37afc57f, `A7_FROZEN_REBIND_SHA256` =
ab19189430940225ef8bcc163f260ab9994709aa111cb38e2b43137ae637303f. The round-4 constants (c0ac131b..., e4e00be1...) never authorized a run. Not a
clinical claim. RE-BOUND (round 6, 2026-12-14; still before any evidence run): the review of the round-5 commit (REVIEW-f2ba454e,
changes required) found that only the blind seeds were pinned, that the stored links were never re-validated and that
the CONS-5 table of `project` trusted each summary's own bounds and accepted malformed payloads; commit 6ff96bfc pins
the COMPLETE campaign-2 seed maps (`CANONICAL_SEEDS_EVIDENCE`, 58 entries; `CANONICAL_SEEDS_REHEARSAL`, 67 entries;
digest `CANONICAL_SEED_MAPS_SHA256` = 0005ab81ba81fe20f47ebe6697fefc1a8d6c45f1a8b60d8b61b1765da6f53fa1), enforced by the run-time gate on
both live plans and by every re-binding link; `capprobe-rebind` loads the from- and to-driver of every stored link,
refuses unless each link ends at a plan with the pinned seed maps and records the verification (schema-2 record with
`verified_links`, the legacy `added_entries` of links 1-2 annotated by `added_entries_recomputed` 12 / 0; the legacy
links stay byte-identical); the run-time chain check requires schema 2 and the verified digests; `project` validates
the exact frozen CONS-5 schema (bounds equal to the grader's and the engine's, key sets, finite values, history count,
consistency, an explicit boolean). `capprobe-rebind --from 01677209` at 6ff96bfc appended the fourth link
01677209 -> 6ff96bfc (e3cc31c0... -> db91c9eeece85ddb35a01aaa51c93ddcda2f40bb1b78eabab5633b2798f3c692; physics digests equal; no unit, seed
or row changed) and verified links 1-4 (every to-plan seed map = the pinned digest; link 1's from-plan, the R1 rows,
differs as the dated row amendment records); `A7_FROZEN_INPUTS_SHA256` = db91c9eeece85ddb35a01aaa51c93ddcda2f40bb1b78eabab5633b2798f3c692,
`A7_FROZEN_REBIND_SHA256` = 060843bc60ad05a81bbe73d36466d5d0d9221718b1355b21c90f6305da06fd3f. The round-5 constants never authorized a run.
Not a clinical claim. RE-BOUND (round 7, 2026-12-14; still before any evidence run): the review of the round-6 commit (REVIEW-03b14c05,
changes required) found the CONS-5 table still fail-open for a float history count equal to the integer one and for
a nuclear-off unit carrying counters; commit 4e62d5ed requires every summary's n to be a non-boolean positive
integer equal to the unit's planned rehearsal or evidence total and reports nuclear-off counters as an error.
`capprobe-rebind --from 76e6835e` at 4e62d5ed appended the fifth link 76e6835e -> 4e62d5ed (db91c9ee... ->
12f87f20a1c01c30e4f3e1cc86aca4b1a812d2496de5284416c32d89e20cdbc9; physics digests equal; no unit, seed or row changed; links 1-5
verified against the pinned seed maps); `A7_FROZEN_INPUTS_SHA256` = 12f87f20a1c01c30e4f3e1cc86aca4b1a812d2496de5284416c32d89e20cdbc9,
`A7_FROZEN_REBIND_SHA256` = 5beade49fd255748ca811f80b05414f9f777ab62cd8e4732f941f2c7e85fe31f. The round-6 constants never authorized a run.
Not a clinical claim.
Not a clinical claim. RE-BOUND (round 8, 2026-12-15; AFTER the campaign-2 evidence seal, which binds the runs to 7313726e):
the signed review of the seal commit 59d46ffe (REVIEW-360fa12a, changes required) found `project` accepting evidence-sized
summaries; commit 3e3082e6 makes it a rehearsal-only gate (an evidence total is an error) and binds the campaign-1 TOPAS
records to the sealed campaign-1 manifest blob. `capprobe-rebind --from 7313726e` at 3e3082e6 appended the sixth link
7313726e -> 3e3082e6 (12f87f20... -> 773a0554a4543426d79713b460c0efff15c770b332d6a630c28b38affe0c02a5; physics digests equal; no unit, seed or row changed;
links 1-6 verified against the pinned seed maps); `A7_FROZEN_INPUTS_SHA256` = 773a0554a4543426d79713b460c0efff15c770b332d6a630c28b38affe0c02a5,
`A7_FROZEN_REBIND_SHA256` = dd2cb031570316d716eb653d80ff512726f635489e7a10a62e93831dbf09fe9e. No campaign-2 `shard`/`prof1` runs after the seal; the
evidence stays bound to 7313726e (round-7 constants).
d4aab598687c8e47fe145ac923aca1a71ba8ff7cf3e8b96d4ef72a1273c638a1, generated at 89aa3ef3 by `capprobe-summary`): 19 cases
(1–13 and the blind cases 16–21) × 4 shards × 2 500 histories at cap 6 (190 000 histories, 22.7 h host time, 76 signed
host runs RUN-20261208T183848Z-5fe6773b … RUN-20261209T201331Z-103fe983), every record valid with zero hard-counter
violations and `generation_cap_overflow` = 0 in every history; the per-history mean 0.0 ≤ 5e-4 at every case → N_cap = 6:
the engine cap entered on 2026-12-08 is confirmed, no STOP. (For comparison, campaign 1 at cap 3 had 0.07–2.3 % of
histories overflowing.) Sizing projection: p_fail = 0 at every grid N (all-zero histograms; the projection's caveats
hold: unseen tails carry no bootstrap mass and the control units were not probed) → the campaign-2 N per unit stays
3 000 (the floor; 1 500 per shard, 50 histories per batch). A-7 is FROZEN by the driver constants `A7_FROZEN_CAP` = 6,
`A7_FROZEN_SRC_TREE` = 2bcd4b15918a8fb567dbc4c53e5b6c338983b793, `A7_FROZEN_PROBE_SHA256` =
d4aab598687c8e47fe145ac923aca1a71ba8ff7cf3e8b96d4ef72a1273c638a1 and `A7_FROZEN_INPUTS_SHA256` =
696a2d53ff5e5612555fdecd70138daf8daab98d069648455d201b69593fcf41; campaign-2 `shard`/`prof1` are enabled by them and
refuse any drift of `src/ionmc`, the driver or the plans; further probe runs are procedurally prohibited (a new probe
requires a dated re-binding amendment). The two case-1 shards run at 55769e3e before the lint-only commit are superseded
and listed in the record. Next: the campaign-2 rehearsal (plan §S7 pattern) and the evidence campaign under the
fail-closed CONS-5 gate. Not a clinical claim.

#### (iv) Driver fail-closed

`combine` and `ledger-bind` refuse a unit with `within_bounds` False in evidence mode (being implemented). The
rehearsal reports the CONS-5 outcome of every unit and STOPs before evidence on any violation.

**Blind cases (pre-registered; part of A-7).**
- Held-out 16–18: He 150, C 250, O 200 MeV/u; ionmc N = 3000, B = 10, 2 × 1500, seed row 33.
- Blind THIN 19–21: 2 cm water at the same energies; ionmc N = 10 000, 2 × 5000, seed row 34.
- k = 10·(i − 1) + shard in both rows.
- TOPAS: 4 × 5000 per case (16–18 at `CutForElectron` 0.05 mm as cases 1–10; 19–21 at 1 km as 11–13); seeds
  20907000 + 100·part + case; run only after the campaign-2 seal.
- Rows and tolerances as for the held-out and THIN rows; graded once, after the campaign-2 main and held-out
  grading.
- SEEN flags: TD-FULL-N and ATT at 8–10 (pre-registration (9)). The THIN 11–13 SEEN flag is NOT triggered, because
  no ΔA correction enters A-7; the display of the THIN partials on 2026-12-08 stays disclosed in the plan.

**THIN-PA discriminator (new pre-registered row, 2026-12-08; prospective).** The campaign-1 THIN-He FAIL (Z_P − 1
partial: ionmc 0.0574 vs TOPAS 0.1357 per entrance He) has the UNVERIFIED attribution hypothesis that the TOPAS Z = 1
fluence includes target-fragmentation and secondary-generation protons, which ionmc does not transport (target
fragments are local, limitation 4). For the blind THIN cases 19–21 (and, report-only, for cases 11–13 in campaign 2) the
TOPAS bundles additionally score the projectile-ancestry Z = 1 and Z = 2 fluence (ancestor filter
`OnlyIncludeIfParticleOrAncestorNamed`, exercised by P-FILT). The row THIN-PA (the projectile-ancestry partial: the
last-plane projectile-ancestry fluence of Z_P − 1 and Z_P − 2 over the entrance Z_P fluence; He Z_P − 1 only) is
graded with the THIN tolerances. The original THIN rows keep their frozen definition, and the campaign-1 THIN-He FAIL
stands.

**Fragmentation model unchanged.** The (0,0) full-disintegration rule is faithful to TP-3533 (missed-region check of 2026-12-08, `validation/plans/v3-009/nucfrg2-missed-region-check.md`), so A-7 makes no change; campaign 2 grades the model as transcribed (limitation 20). Any correction is a
later, source-justified decision (A-8) with its own blind cases. [2026-12-15: "A-8" here is read as A-9 or later; A-8 is the sequencing amendment and makes no model change.]

**Scope rule.** No other model or parameter change is part of A-7. Any further change needs its own source-based
justification and amendment. If any bound or criterion must change: STOP (frozen-criteria-after-FAIL).

Not a clinical claim.

**[2026-12-15, A-7(iv) (prospective; after the campaign-2 seal U = 59d46ffe, before any blind TOPAS bundle or run): campaign-2
TOPAS and grading mechanics, and the NEW row THIN-PV.]** The full text is the dated A-7(iv) block of the plan (§D, after the S8b
campaign-2 order). In brief: (1) blind bundles `v3009c2-*` frozen in the separate manifest `topas-frozen-bundles-c2.json`
(digest df3a1925349665d28cf22bad1f4952e1de4ee909a1310c2b5bca0b359d08e04f; **[2026-12-15 correction 1: regenerated, digest d5757523d8ff5c209b2e99f6b7713f11f3f2d505dc5f968132ecb383eac684a3]**); the campaign-1 manifest and bundles stay byte-identical. (2) Campaign-2 TOPAS records in `topas-c2/`,
bound to seal note 2 (`campaign` key; one note per campaign). (3) Grading records `cons5-c2.json`, `main-c2.json`,
`heldout-c2.json`, `blind-c2.json`; an invalid CASE unit -> not evaluable; an invalid CONTROL -> NOT PROVEN (no row passes on
an invalid control; A-7(iii) rev. 3). (4) THIN-PA is expected to be degenerate with THIN: the TOPAS ancestor filter keeps a
particle if it OR ANY ancestor carries the name, and every particle of a single-primary event descends from the primary
(OpenTOPAS source; P-FILT entrance bin); THIN-PA stays frozen and is graded as written, with a non-evidence PA smoke recording
the expected equality. (5) NEW row THIN-PV (projectile-velocity partial): the TOPAS Z_P-1 / Z_P-2 fluence restricted to
particles whose initial kinetic energy per nucleon exceeds the mid-rapidity value T_mid(E0) = m_u·(sqrt((1 + γ0)/2) − 1)
(the velocity half-way between target and projectile on the rapidity scale; no free parameter; derived before any campaign-2
TOPAS output and not from campaign-1 numbers; Goldhaber-model loss of projectile-like p/d/t below the cut < 0.2 %, slab energy
loss irrelevant because the filter acts on the vertex energy); ionmc side as THIN (ionmc emits Z < Z_P pieces only in the
projectile frame); THIN tolerances; graded at the blind THIN cases 19-21, report-only at 11-13 from non-evidence re-runs; the
pre-registered reading: (A) THIN-PV passes while THIN fails -> the THIN-He gap is slow target-rapidity Z = 1 (definitional);
(B) THIN-PV fails with TOPAS/ionmc still above 1 + tolerance -> fast Z = 1 that ionmc does not emit (physics gap; a plausible
outcome, since He + O collisions involve more target than projectile participants); (C) intermediate -> partial attribution.
The campaign-1 THIN-He FAIL stands whatever THIN-PV shows. Sources: OpenTOPAS filter documentation and source
(TsFilterByType.cc, TsTrackingAction.cc, TsFilterByInitialKE.cc); Goldhaber, Phys. Lett. B 53 (1974) 306; Greiner et al., Phys.
Rev. Lett. 35 (1975) 152; Dudouet et al., Phys. Rev. C 88 (2013) 024606. Not a clinical claim.

**[2026-12-15, A-7(iv) correction 1 (prospective; no campaign-2 TOPAS run; review REVIEW-03df2db2 on e93edcdc).]** THIN-PV for
Z >= 3 is scored per isotope (`FluPV{Z}A{A}`, Z AND A filters, initial kinetic energy above A·T_mid, A over Be 7-12, B 8-14, C 9-16,
N 12-18) and summed per Z, not by one A_min scorer (which counted a single isotope). The PA smoke is a tooling-enforced STOP
gate, and every campaign-2 record is bound to seal note 2 and the index run ids. Full text in the plan (A-7(iv) correction 1).
Not a clinical claim.

### A-8 (2026-12-15, prospective, after the campaign-2 grading and before any Phase-B1 code): operator disposition B and backend sequencing

**Decision record.** The operator answered IR-20261215-104439-4BBA08 with Option B: PR #97 stays unmerged, every
result is preserved, and work continues on this branch. Warp CPU acceleration of nuclear transport comes before
another validation campaign. Backend parity is qualified separately from the physics. The Python reference
remains the correctness baseline. GPU nuclear transport is deferred. Resource and concurrency restrictions,
scientific requirements, tolerances and integration gates remain in force. The request itself is recorded as
nonconforming (the §F gate consequence was autonomous); the reply is recorded in the directive file of 2026-12-15
(`reference_requests/operator-directives/`), where its sequencing is recorded as nonconforming steering. A-8 rests on the
autonomous sequencing decision in that file's note (about 77 h of host time for a TOPAS-matched Python campaign against
the 16 h LV cap), the autonomous §F gate consequence and the design note's technical decision.

**What changes.** (1) §1 and §14: in addition to the python backend, `warp-cpu` at float64 may run `nuclear=True`
for this decision's ion model (4He/12C/16O primaries), but only after the plan rows PY-REF, PAR-FN, PAR-HIST,
PAR-STAT, PERF (ratio >= 10 and >= 20 hist/s at He 220, C 400 and O 400) and CAP-B1 pass (plan A-8). Until then the
combination stays refused everywhere in the public contract; B1 runs use the internal qualification entry point
`ionmc.transport.warp_ion_nuclear.run_qualification` (plan CAP-B1), which has no public wiring and persists nothing. `warp-cuda`, warp float32 and the decision-0041 proton-primary
nuclear model on Warp stay refused. The support matrix, windows, materials, target nuclides and every physics
section are unchanged. B1 is a functional port, not an optimization; its relation to the performance calibration is plan A-8 (h). The implementation is the event-boundary hybrid (Warp CPU transports every particle until it
ends or reaches an accepted nuclear candidate; the host runs the unchanged Python event code through a result-neutral
refactor), see `validation/plans/v3-009-b1-design.md`. (2) §10 and Preserved obligations: warp kernels may be
extended for ion nuclear transport. `MAX_PARTICLES` stays 32, the CAP-STACK bound must hold in the kernel, and the
nuclear-off warp outputs stay bitwise unchanged (REG). (3) Limitation 6 is superseded for warp-cpu float64 once B1
passes. The proton-target alpha approximation of limitation 7 is unchanged. (4) A-8 makes no model change. The
phrase "a later source-justified decision (A-8)" in limitations 20 and 21, A-7 and the Later validation outcome now
refers to the next amendment(s), A-9 onward, each with its own blind cases.

**What does not change.** Every verdict of campaigns 1 and 2. Every FAIL (limitations 19-22). The rule that no
model parameter is chosen from a TOPAS comparison. Decision 0041 and V3-005B/C/D: its architecture may be reused as
code, but its records, verdicts and disposition are neither imported nor reopened, and PR #82 is not integrated.

Not a clinical claim.

**[2026-12-16, CAP-B1 flip (orchestrator decision; all B1 rows PASS; the public contract now supports `warp-cpu` float64 ion nuclear transport; supersedes the sentence "which has no public wiring and persists nothing" of A-8 for the public path only)]**
(1) Evidence. PY-REF, PAR-FN, PAR-HIST and PERF PASS at 8a9570d1 (evidence commit ab5f07d4); PAR-STAT attempt 1 FAIL/STOP stands and is superseded prospectively by amendment A-9's PAR-STAT-B, PASS at 36b0d632 (evidence commit 0fe30eb8145ef931e2ab8ae6c0db0e5273204c54, VAL-20261216-140246-673B5A); cumulative host wall about 4.5 h of the 6 h cap. (2) Contract rules (`run_combination_status`, in this order for `nuclear and backend != "python"`): `species.z < 2` -> `nuclear-python-only` (the proton model of decision 0041, unchanged); `backend != "warp-cpu"` -> `ion-nuclear-warp-cpu-only` (`warp-cuda` is refused before transport, never reported as unavailable); `precision != float64` -> `ion-nuclear-float64-only`; `cpu_workers > 1` -> `ion-nuclear-warp-single-process`; beamlets -> `ion-nuclear-warp-pencil-only`; `validate` additionally refuses `truncated_hinge_diagnostic` on `warp-cpu`. (3) Routing. `ionmc.transport.run.run_range` sends ion + nuclear on `warp-cpu` to `ionmc.transport.warp_ion_nuclear.run_public_range`, which uses the same `IonNuclearWarpRunner` as the B1 qualification entry; `run_qualification` is retained unchanged (metadata "b1-unqualified"). The public path marks the in-memory `transport_report` partials with `backend_qualification` = "qualified: plan v3-009 A-8 B1 rows (PY-REF, PAR-FN, PAR-HIST, PERF at 8a9570d1; PAR-STAT-B per A-9 at 36b0d632), evidence 0fe30eb8145ef931e2ab8ae6c0db0e5273204c54"; nothing is added to the persisted `result.json` (schema 1.2 unchanged). (4) Capability report. `nuclear.backends` = ["python", "warp-cpu"]; `nuclear.warp_backends` = "warp-cpu float64 only, ion model of decision 0047, qualified by the plan A-8 B1 rows at 0fe30eb8145ef931e2ab8ae6c0db0e5273204c54; warp-cuda rejected before transport"; derived `nuclear.backends_by_source` (proton: python only; alpha, carbon12, oxygen16: python + warp-cpu); `nuclear.ion.backends` and `nuclear.ion.backend_qualification`. The pre-flip expectations are kept as dated history in `tests/ionmc/data/cap_b1_history/pre-flip-2026-12-16.json` (full pre-flip nuclear section, declared section and the 9216-cell CAP-1 sweep at 0fe30eb8) and in the test `test_cap_b1_pre_flip_contract_history`. (5) Byte-identity guard. `reference.py`, `ion_event_host.py`, `ion_nuclear_kernel.py`, `ion_nuclear_device.py` and `ion_nuclear_support.py` are byte-identical to 8a9570d1 (empty diff); `warp_ion_nuclear.py` changes additively only. The source-consumer allowlist grew by one key for `_ion_nuclear_setup_checks` (260 -> 261 keys, 410 -> 411 occurrences; no earlier decision text quotes the earlier size). (6) What stays refused: `warp-cuda`, warp float32, the decision-0041 proton nuclear model on Warp, beamlets and influence matrices on the Warp ion nuclear path, `cpu_workers > 1`. (7) No optimization, batching, threading or precision change (plan A-8 item (h)); the bounded performance calibration (at most 8 h) is the carried-forward follow-up obligation. No physics section, window, material, target nuclide, threshold or earlier verdict changes. Not a clinical claim.

### A-12 (2026-12-19, prospective, before any corrected model value): Phase-B2 corrections where triggers fired

Recorded here as the decision-level pointer; the binding text is plan A-12 (`validation/plans/v3-009-acceptance.md`).
(1) H3-transcription: the eq. (15) clamp `0.95 * max(Delta S, 0) * f` and the eq. (19) `C_t = 0` central-region choice
of `ion_partition.py` are engineering choices, now documented in `nucfrg2-engineering-notes.md` (the audited
`nucfrg2-equations.md` stays byte-identical) and, with the next
`src/ionmc` commit, in the module docstring; the source-faithful removal was rejected (negative excitation energies of
order GeV; the paper's small-distortion formula). (2) H3-16O: no admissible correction under R2 (the paper applies the
Rudstam eq. (30) charge split to every Delta A; eq. (33) only splits the removed charge; no calibration-role 16O data
on C); the finding stays FIRED and uncorrected (operator checkpoint). (3) H4-12C: the frozen QUAL-7 calibration
algorithm is extended by a C family (group tot, Delta Z 1-6, EXFOR O1044 subentry 002 totals) and a water remainder
group (Delta Z 4-6, O1044 subentry 004 totals; Delta Z 1-3 fixed), sigma_R and `dropped` fixed, Delta Z = 0 absorbing
(caveat recorded); K is a persisted CANDIDATE table only (`a12_candidate: true`, loader opt-in, never a default
table in any backend; ordinary source-transition link, PY-REF bitwise). (4) Fresh held-out nodes (S13 H@362, S12 H@928,
S12 C@928) all lie outside the calibration domains of the corrected groups (113-241 / 112-254 MeV/u), so both branches
are UNVALIDATED by construction unless a bounded search finds an independent in-domain `evaluation` source before any
K value; branch-specific power control; decisions graded once. Enabling K, B1-R and the campaign-3 fresh cases belong
to a later A-13 (review corrections REVIEW-d2511445, REVIEW-16a6be59). Not a clinical claim.

A-12 clarification 1 (2026-12-19): attribution correction, EXFOR O1044 is Golovchenko et al. 2002 (PRC 66 014609), not
Toshito 2007 (PRC 75 054606); the calibration-outcome line above ("Toshito 2007, EXFOR O1044") reads as "Toshito 2007
Table III and EXFOR O1044 (Golovchenko 2002)". In-domain evaluation node N4 from Golovchenko 1999 (NIM B 159 233,
water, ~168 MeV/u, same-technique label) decides K2; K1 stays UNVALIDATED. Not a clinical claim.

A-12 results (2026-12-20, recorded at 147f3825, `b2/a12.json`): K2 ACCEPTED_SINGLE_NODE on the Golovchenko 1999 water
node (B deviates d = 0.108, K d = 0.015, over-applied N d = 0.153; labels single-node, same-technique); K1 UNVALIDATED
(no in-domain node; the 12C + C row stays 18.1 % above S12 at 928 MeV/u in the baseline and 13.4 % even with K1). K stays a candidate;
enabling it is an A-13 matter (campaign-3 fresh cases, B1-R). Not a clinical claim.
24. Fragment-proton nuclear attenuation (2026-12-20, V3-009 B2 D5, A-12 addendum 1): Z = 1 secondaries are transported EM-only by this decision. The D5b on/off diagnostic (python-only `nuclear_control` values `secondary_proton_tau` / `secondary_proton_nuclear`, never a default) resolved the expected not-yet-interacted fragment-proton reduction at 0.95 R80 of 0.125 ± 0.006 (He 220), 0.051 ± 0.001 (C 400), 0.033 ± 0.002 (O 400 MeV/u) with N = 500 per arm, while total Z = 1 fluence and distal dose on/off were consistent with 1 within 1 SE. The H5 correction is DEFERRED by the A-11 (6) joint rule (H2 not evaluable); no model change. Fragment protons above 250 MeV and d/t have no source-backed nuclear model in this repository (0041 domain ≤ 250 MeV; no deuteron data), so the C/O values are lower bounds of the omitted attenuation. Not a clinical claim.
25. H4-16O (2026-12-20, A-12 addendum 1): the 16O charge-changing cross sections on carbon targets exceed the S4 data allowance (O + C at 290 MeV/u d 0.101 vs 0.083; at 400 MeV/u d 0.138 vs 0.086; H4-16O FIRED) and no source-backed correction exists (the only calibration-candidate 16O rows are hydrogen-target); the 16O rows stay uncalibrated. Not a clinical claim.
26. H1-12C alpha/proton split (2026-12-22, A-14/A-15): on EXFOR O2170 (12C, 94.6 MeV/u) D1 FIRED (C+C model 1.746 vs data 0.692; C+O 0.0773 vs 0.652). Cause: the TP-3533 central-region rule (limitation 20): the region is dropped for r_P ≥ r_T, leaving the alpha-rich peripheral partition, and becomes the (0,0) row of 6 p + 6 n with projectile-frame kinematics for r_P < r_T; central rule, peripheral partition and participant kinematics are co-causes not separable with two nodes. The same rule acts on 4He (r_P < r_T on O) and 16O (r_P ≥ r_T in water), both NOT_EVALUABLE. No admissible cited form (A-15 (2)). Uncorrected; campaign-3 verdicts apply to the uncorrected model; a correction needs its own fresh blind cases. Not a clinical claim.
27. H4-12C (2027-01-02, plan A-17, ninth dated correction; record of 2026-12-19, B2 D4): in the default table d882c587 the charge-changing cross sections of 12C exceed held-out data (S3, Zeitlin et al. 2007, PRC 76 014911; role `evaluation`) at 4 of 4 nodes, H4-12C FIRED: 12C + H 225.0-230.6 mb vs 158 ± 9 at 290 MeV/u (d 0.424 vs allowance 0.117) and 227.6-233.2 vs 160 ± 11 at 400 (d 0.422 vs 0.129), the H data derived from CH2 minus C; 12C + C 819.9-827.1 vs 706 ± 7 at 290 (d 0.161 vs 0.070) and 831.3-838.6 vs 713 ± 11 at 400 (d 0.166 vs 0.075). Record `validation/results/nuclear/v3-009/b2/d4.json`; d is taken from the lower end of the model interval. No oxygen-target node exists. The calibration scales the 12C rows on H and O for the removal of one, two and three charges only; the 12C + C row is not calibrated. Same sign at other held-out nodes (`b2/a12.json`): 12C + H d 0.282 at 362 and 0.150 at 928 MeV/u, 12C + C 0.181 at 928 (information only), 12C + water 0.108 at 168 (allowance 0.075, statistical error only), 12C + C 0.232 at 937 (report-only, same group as 928). Uncorrected: the only drafted correction, candidate K (A-12 (3)), is not adopted; it was not graded at the four D4 nodes, whose data are consumed, and at 12C + H 362 and 12C + C 928 it still deviates (d 0.177 and 0.134). A correction needs its own amendment and fresh held-out data. Not a clinical claim.

A-13 (2026-12-20, plan amendment, records only at this commit): the A-12 candidate table K (d89fb421…) is admitted into campaign 3 as an explicitly selected arm (`physics.nuclear_ion_candidate = "a12-k"`, refused unless chosen on every backend); the default table d882c587 is unchanged and is the baseline arm; only K2 (water remainder group) is reachable in water, K1 stays UNVALIDATED, 4He and 16O are bitwise; the labels "single-node" and "same-technique" are carried; fresh blind cases He 200 / C 350 / O 350 MeV/u depth and 2 cm THIN with per-row negative controls and a-priori table-only discriminating predicates; B1-R re-qualifies warp-cpu on the K-selected model; a pre-registered default-switch rule applies only after grading (any switch would be a "provisional default pending data validation"); no fresh-case transport before IR-20261220-163255-DFBCA9 is answered or its default is recorded. TOPAS agreement is not data validation. Not a clinical claim.

Implemented 2026-12-20 (selector commit ea14b449 and review corrections f73bf750, 90cabe72, 7f48f4e3; A-7 links 23-26); the candidate arm is reachable only through `physics.nuclear_ion_candidate = "a12-k"`, the default is unchanged. Not a clinical claim. B1-R attempt 2 (A-13 item (12), clarification 3) completed 2026-12-21 at B1-R SHA ab73c160: all five re-qualified rows (14, 17, 18, 19, 20) PASS on the arm M_K (records commits 65dfeaa9, e0d683ab, 4ac89813, 0a2529e8, 0db6d5b6; 3.33 h of the 4.0 h budget); backend qualification only, no physics evidence; the default remains d882c587. Not a clinical claim. Campaign 3 graded once 2026-12-29 (records commit 4cab812c): no default switch under A-13 (11), the default remains d882c587 and K stays a candidate; see the header entry "Later validation outcome (2026-12-29, A-13 campaign 3 …)". Not a clinical claim.
