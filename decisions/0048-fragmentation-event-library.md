# 0048: Precomputed whole-event fragmentation library as an opt-in, lineage-labelled arm (reconsideration of the 0047 exclusion)

Not a clinical claim.

Markers used in this document:
- [V]: verified on 2026-12-21 at the cited repository line or URL.
- [NV]: not verified.
- [EST]: estimate.

Repository paths are relative to the repository root.

---

## Header

- **Status:** Proposed / OPEN, pending feasibility gate FG-1 (2026-12-21).
  - "Proposed / OPEN" means that no code, table, selector, plan row or default is in force under this decision until a dated FG-1 outcome amendment is committed and reviewed.
  - Until then, the only effect of this decision is the record itself and the frozen FG-1 plan `validation/plans/v3-015-acceptance.md`.
  - Written before any FG-1 bundle, seed draw or pilot run, and before any library code. Later changes are dated amendments; earlier text is kept. Not a clinical claim.
- **Task:** V3-015 (fragmentation event library; program-plan ID, see §6). Recorded on the V3-009 branch as a docs-only commit (§6). V3-015 work starts after V3-009 is merged.
- **Base:** the V3-009 branch tip at the docs commit (it carries 0047, the A-13 selector and the TOPAS bundle tooling that this decision cites).
- **Affects:**
  - Now: nothing in force.
  - After FG-1: new opt-in arms only. The default table d882c587, every PY-REF pin and every campaign-1/2/3 record stay byte-identical.
- **Builds on:**
  - 0047: §2 σ_R, §3 partials, §4 exclusive events, §12 data registry; the A-8 hybrid host event step; the A-13 selector pattern.
  - 0041 Amendment 1: the inclusive-sampling lesson.
  - 0044: no silent switching.
  - Operator response IR-20261220-163255-DFBCA9: `reference_requests/interventions/IR-20261220-163255-DFBCA9/response.json`, cited as DIR.
  - Operator directive 2026-11-07: the TOPAS target.
- **Research input:** the advisory memo `docs/research/fragmentation-library-review.md` (cited as "memo §n"; listed in `docs/research/index.md`). It is the source of the published-approach and licence tables summarised in §0.2 and §3. Its dated editor's header states where this decision supersedes it: the evaluation-role data set, the generator route, the pilot and node plan, and the events per node. Its line citations were corrected on 2026-12-21.
- **Review:** Codex review REVIEW-55c82c78b01540d2b01384c56c19cc69 of commit e2ddd330 (changes required: the FG-1b route gap closed by V3-015 clarification 1); the follow-up commit ef578649 passed Codex review REVIEW-6df65a406ecb4edbbc25d277f9e3d84e (2026-12-21), and an independent agent review of the lineage, evaluation-data and licensing sections (2026-12-21): no blocking findings after revision 2.
- Amended 2026-12-21 (V3-015 plan Clarification 1; prospective, before any FG-1 bundle, seed or run; Codex
  REVIEW-55c82c78): FG-1b (§1.3) is graded on the selected generator route (G-QMD-noEM via P1, or G-QMD-EM via P2
  after an FG-1a refusal or an FG-1f failure) with unchanged thresholds; build projections (§4) use only that route's
  measured rates; FG-1b of an unselected route is diagnostic only; on the EM route FG-1e is evaluated from the
  creation-point data of recorded ParentID = 1 products without inference, else NOT EVALUABLE ("feasibility not
  established"). No threshold, node or cap changes.
- **Start of V3-015 (2027-01-02):** the V3-009 merge has taken place, and V3-015 starts. PR #97 was squash-merged into
  `v3/develop` as bd73f8d77a2dcb27e4942a816feda24faa784a2e (head L2 = bfb9f3c21a35b0b3bca0b415ceacf047eeaabab2, same
  tree) as an explicitly non-validated capability under amendment A-17 of `validation/plans/v3-009-acceptance.md`;
  section F of that plan is not met.
  - Decision 0048 stays Proposed / OPEN until the FG-1 outcome amendment, and no library arm inherits evidence from this
    merge.
  - Nothing in §0 to §7 changes. Next are the steps of §6 "Later": FG-1 bundles and reader, pilot, FG-1 outcome
    amendment.
  - Identifiers, the full suite at the merged state and the open CI observation: Status entry of 2027-01-02 in
    `validation/plans/v3-015-acceptance.md`. Not a clinical claim.

---

## §0 Decision

### 0.1 Options

**(A) Retain only.**
- The current model: Tripathi σ_eff, NUCFRG2-type partials, partitions, Goldhaber kinematics with A-6 closure.
- K remains the A-13 candidate arm.
- Structural gaps are fixed by source-justified amendments.

**(B) Retain + library arm "L".**
- An exclusive whole-event bank per (projectile, element, E/A node), generated offline from Geant4 11.4.2.
- Opt-in through the selector pattern of A-13 item (3) (`src/ionmc/config.py:1337,1365`).
- The current model stays the independent baseline.
- Generation route: OpenTOPAS 4.3 phase-space capture through the controlled `run_reference_calculation`. It is chosen because it is the only controlled Geant4-based engine. The memo prefers plain Geant4, which needs operator provisioning (§6).

**(C) Defer.**
- Record the reconsideration now. Start no library work until V3-009 is integrated.

### 0.2 Evaluation on the four axes the directive names (DIR: "accuracy, computational performance, GPU suitability and maintainability")

| Axis | (A) retain | (B) retain + L arm | (C) defer |
|---|---|---|---|
| Accuracy vs TOPAS (shared lineage for L-QMD) | Campaign-2 FAILs stand: limitation 22 (C Z = 4 at 1.4-1.9x, distal dose at 1.22-1.55x, Z = 1 lateral second moment at 0.44-0.62x) and limitation 21 (He fast Z = 1), in `decisions/0047-ion-nuclear-fragmentation.md` "Known evidence limitations". Each fix needs a source-justified amendment. | L-QMD very probably closes most gaps, by shared construction (≈ 0.8 [EST]). That is not physics evidence (§2). L-INCL is partly independent (provisional). | as (A) until later |
| Accuracy vs nature (independent data) | Known: K2 ACCEPTED_SINGLE_NODE, K1 UNVALIDATED (`decisions/0047-ion-nuclear-fragmentation.md:1538-1540`) | Open. Published Geant4 QMD/BIC yields are 10-30 % from data (0047 limitation 2, `:562-563`; memo §2). ≈ 0.5 [EST] that either arm beats A+K on independent thin-target data. | open |
| CPU performance | Warp CPU ≈ 55x Python: He 220 121.1, C 400 71.2, O 400 54.2 hist/s (`validation/results/nuclear/v3-009/b1/perf-grade-attempt-2.json`) | No measurable CPU gain expected (≈ 0.9): nuclear sampling is 0.2-0.4 % of Python time for C/O (`validation/plans/v3-009-b1-design.md:38-50`). Cost changes only through the number of transported products. | as (A) |
| GPU suitability | Poor: the branchy partition/closure runs on the host by design (A-8 hybrid) | Good: index draw + boost + small closure is branch-light. Deferred by DIR ("defer nuclear GPU execution for now"). | as (A) |
| Maintainability | Every physics change is a formula amendment with fresh blind cases | Physics changes become pinned regenerations. Cost: a generation pipeline, versioned banks, a second sampler path. | — |
| Licensing / storage | Clean; MB-scale | Clean on verified facts (§3). ≈ 0.4-4 GB per arm (bank) outside Git, plus 3-9 GB raw in the runner archive per arm (water) [EST] (§4) | — |

### 0.3 Recommendation

**(B), staged and gated.**
- Confidence ≈ 0.85 that (B) beats (A)-only for long-term TOPAS agreement and GPU readiness.
- Confidence ≈ 0.6 that (B)-staged beats (C). The memo's figure was also ≈ 0.6.
- Honest note: the pilot now runs only after the campaign-3 seal (§0.4), so "(B) staged" and "(C) with an early record" differ in practice only in this:
  - the FG-1 criteria and the lineage rules are frozen now, before any library data exist;
  - the one foreseeable operator dependency (a bare Geant4 engine) surfaces right after the seal instead of after V3-009 integration.

  That is the whole argument for (B) over (C).

### 0.4 Sequencing

1. **V3-009 first and unchanged.**
   - Order: EXFOR O2170/O2218 suitability → A-14, with the O2170/O2218 partition of §2.2 → A-11 (6) joint rule → H5 disposition → lift the A-13 item (13) hold → campaign 3 (rehearse, run, seal, TOPAS references, grade) → B2 close-out → integration.
   - The library is not folded into V3-009:
     - (a) A-13 is frozen: "No existing row, tolerance set (§B.4), allowance, N, seed, verdict, cap or frozen criterion changes" (`validation/plans/v3-009-acceptance.md:1203`).
     - (b) The campaign-3 budgets cover arms A and K only. LV is ≈ 2.6 h of the 16 h cap (`:1217`). REF is "≤ 2 h projected (campaign 2: 37 runs in 3272.8 s; cap 10 h)" (`:1231`; cap `:90`).
     - (c) Campaign 3 answers a narrower question that stays meaningful whatever the library outcome.
2. **FG-1 pilot.**
   - It runs only **after the V3-009 campaign-3 seal**, whatever the pilot energies are.
   - It runs only when no other heavy job is active: "one heavy job" (`validation/plans/v3-009-acceptance.md:188`; "Never in parallel: any two host jobs", `:532`).
   - Its REF time is booked to V3-015 and never counts against V3-009's caps.
   - Its bundles and plan live on the V3-015 branch, which is created after V3-009 merges (§6).
3. **Blind-case hygiene.**
   - Campaign-3 TOPAS outputs will be seen before any L arm exists.
   - L arms are graded only on fresh blind TOPAS cases (V3-015 campaign L1).
   - Campaign-1/2/3 cases may appear for L arms as report-only, labelled "seen".

---

## §1 Feasibility of TOPAS as the whole-event generator

### 1.1 Verified facts

| Fact | Source | Status |
|---|---|---|
| Controlled engines: fred 3.76.0, mcsquare, topas = "OpenTOPAS 4.3 / Geant4 11.4.2". No bare Geant4 engine. | `list_reference_engines` (2026-12-21); `infrastructure/experiment_v3/reference.py:69` | [V] |
| Per run: wall ≤ 7200 s (`reference.py:73`); output files ≤ 512 MiB (`:203`); stdout/stderr tails ≤ 2000 B (`:27`); the runtime installation (libraries and physics data) is hashed (`runtime_inventory`, `:76-92`) | repo copy | [V] repo. [NV] deployed runner equality. |
| Bundle and freeze mechanism: `case.json` + `input.txt`; sha256 manifest per bundle with `--check` regeneration | `validation/scripts/nuclear/gen_v3009_topas_bundles.py` (`seed_of` :149, `_manifest_of` :504, `_check` :547) | [V] |
| Reference modules: `g4em-standard_opt4 g4h-phy_QGSP_BIC_HP g4decay g4h-elastic_HP g4stopping g4ion-QMD g4radioactivedecay` | `validation/scripts/ion_em/gen_r2_bundles.py:98-101` | [V] |
| Ion modules `g4ion-QMD`, `g4ion-inclxx`, `g4ion-binarycascade`, `g4ion`; no ABLA module listed; a `"Transportation_Only"` list is documented | https://opentopas.readthedocs.io/en/latest/parameters/physics/modular.html | [V] (`Transportation_Only` per review). This supports, but does not prove, that a list without EM is accepted. |
| PhaseSpace columns: base X, Y, Z, U, V, E, weight, PDG, two flags. Optional (ASCII/Binary): EventID, TrackID, ParentID, Charge, CreatorProcess, VertexInfo (initial KE, position, momentum), Seed, times. `IncludeEmptyHistories`. Binary carries a self-describing header. | https://opentopas.readthedocs.io/en/latest/parameters/scoring/phasespace.html | [V] |
| Surfaces: `s:Sc/X/Surface = "<Component>/<Surface>"`; `AnySurface` for TsBox/TsCylinder/TsSphere. Filters: `OnlyIncludeParticlesOfGeneration` (Primary/Secondary), `OnlyIncludeParticlesGoing` (In/Out), `OnlyIncludeParticles[Not]FromProcess`, `OnlyIncludeIfParticleOrAncestor[Not]FromProcess`, `OnlyIncludeParticles[Not]Named` | https://opentopas.readthedocs.io/en/latest/parameters/scoring/surface.html ; https://opentopas.readthedocs.io/en/latest/parameters/scoring/filter.html | [V] docs. Attachment of filters to PhaseSpace is [NV] (FG-1 tests it). |
| Forced interaction is documented for photons only; cross-section enhancement only with an eBrem example | https://opentopas.readthedocs.io/en/latest/parameters/variance/forced_interaction.html , `.../crosssection_enhancement.html` | [V] (not relied on) |
| Measured TOPAS cost on this host, 7-module physics, 5000 primaries, 20 mm water THIN, signed records incl. initialisation: He 150 2.7 s; C 250 5.9 s; O 200 8.0-9.3 s | `validation/results/nuclear/v3-009/topas-evidence-runs-c2.txt`; `.../topas-c2/runs/REF-d969332cd33564474d4b-6cce5e99.json` (`seconds` 2.678) | [V] |
| Measured thick-target TOPAS cost: C 400 MeV/u ≈ 16 ms/primary at a 1 km electron cut, ≈ 127 ms at 0.05 mm (P-CUT runs) | `validation/plans/v3-009-acceptance.md:90` (dated P-CUT amendment) | [V] |
| Implied lower bound on the C+water nuclear-event rate with full EM: ≥ 60 events/s ≈ 2e5/h at 250 MeV/u (≈ 7-8 % of primaries interact in 20 mm). The rate at other energies is not known. | derived | [EST, single-node] |

### 1.2 Generator design to be tested (thin-target event capture)

**Geometry**
- One single-element target slab per element (custom TOPAS material), in a G4_Galactic world.
- Areal density gives P_int = 0.015 per primary (plan rule B.2). P_int is computed from IonMC's own Tripathi σ_R (default table d882c587), never from a TOPAS number.
- A vacuum enclosure carries a PhaseSpace scorer on `<Enclosure>/AnySurface` with `OnlyIncludeParticlesGoing "Out"`.

**Source**
- Pencil beam from a point, `BeamEnergySpread = 0`.

**Configurations**
- **G-QMD-noEM:** `g4h-phy_QGSP_BIC_HP g4h-elastic_HP g4ion-QMD`. No EM, decay or radioactive-decay modules.
  - Without ionisation or MSC, every product leaves the enclosure exactly once with its creation four-momentum, and slow recoils cannot stop.
  - [NV] that this list is accepted and that GenericIon is transported.
- **G-QMD-EM:** the seven reference modules, `CutForElectron` 1 km, products taken from VertexInfo. This is the fallback route; recoils that stop are lost and counted.
- **G-INCL-noEM:** as G-QMD-noEM with `g4ion-inclxx`.

**Scorer columns and filters**
- Columns: EventID, TrackID, ParentID, Charge, CreatorProcess, VertexInfo. Seed and the time columns are dropped.
- Filter: `OnlyIncludeParticlesOfGeneration "Secondary"`. If the filters are refused on PhaseSpace, everything is recorded and the reader filters.
- `IncludeEmptyHistories "AtEndOfRun"` gives the primary count. The implied Geant4 σ is diagnostic only (§2.5).

**Event classes** (reader, defined before any run)
- *First-interaction event:* at least one product has ParentID = 1 and an inelastic CreatorProcess. The exact names are read from `Ph/ListProcesses` [NV].
- *Primary-elastic-first:* a hadElastic recoil with ParentID = 1 is present. Rejected and counted.
- *Charged-contaminated:* any recorded charged particle has ParentID ∉ {1, TrackIDs of neutral first-interaction products}, or a charged first-interaction product has descendants (its TrackID appears as a ParentID). Rejected and counted.
  - A product's elastic scatter in the slab is detected through its recoil (ParentID = the product's TrackID).
  - Recoil-less scatters are undetectable and bounded by ≈ n·t·σ_el/2 [EST].
  - An optional second diagnostic PhaseSpace scorer with an interaction-count filter may count them [applicability NV].
- *Neutron-descendant:* descendants of first-interaction neutrons (e.g. an HP elastic O recoil). These are reported, not gating. The descendants are dropped and the event is kept, flagged.
- *Clean:* first-interaction and none of the rejecting classes.

**Closure arithmetic (clean noEM events)**
- Mass number: Σ A_i = A_P + A_T. Charge: Σ Z_i = Z_P + Z_T. Pions carry charge and A = 0.
- Masses: AME2020 for both sides (IonMC's pinned masses, 0041 §6 via 0047 §4 step 4). Geant4's own mass table (G4NucleiProperties) is not used. The mass-table difference is part of the residual.
- Isomeric products (PDG I digit ≠ 0) carry an unrecorded excitation energy. Their fraction is recorded, and they are excluded from the energy and momentum statistics but not from the A/Z checks.
- Geant4 per-event energy conservation in QMD/INCL is [NV]. Geant4 hadronic models carry per-model conservation-check tolerances.

**Lineage label**
- `geant4-11.4.2:g4ion-QMD-constructor:via-opentopas-4.3`. The constructor, not the model, is named, because it delegates by energy (BIC at low E/A, QMD, FTF at high E/A [NV, to verify in the 11.4.2 source]).
- `geant4-11.4.2:g4ion-inclxx-constructor:via-opentopas-4.3`.

### 1.3 Feasibility gate FG-1 (pre-registered in `validation/plans/v3-015-acceptance.md` before any bundle is written)

**Pilot runs**

| Run | Configuration | Projectile + target, node | Purpose |
|---|---|---|---|
| P1 | G-QMD-noEM | 12C + O, 400 MeV/u | main |
| P2 | G-QMD-EM | 12C + O, 400 MeV/u | FG-1f, fallback evidence |
| P3 | G-INCL-noEM | 12C + O, 400 MeV/u | FG-1a-e only |
| P4 | G-QMD-noEM | 4He + H, 220 MeV/u | light projectile, H target, recoils |
| P5 | G-QMD-noEM | 12C + O, 60 MeV/u | low node in the BIC-delegation regime [NV]; deliberately not 95 MeV/u (the Dudouet energy) |
| P6 | G-QMD-noEM | 12C + O, 800 MeV/u | rate scaling only; short |

**Node constraints**
- The energies are already-seen V3-009 energies (He 220, case 2; C 400, case 4; `validation/plans/v3-009-acceptance.md:561`) plus two nodes away from any planned evaluation energy.
- No pilot node lies within ±10 % of a campaign-3 case energy (He 200, C 350, O 350 MeV/u) or of the campaign-3 mid-target energies 48.73 and 83.74 MeV/u (`validation/plans/v3-009-acceptance.md:1211`).
- FG-1 nodes are never V3-015 table-level grading nodes. An evaluation node within ±10 % of a pilot node is excluded from grading.

**Sizing rule**
- Histories per bundle = target clean events / P_int(Tripathi), fixed in the bundle before any run. Targets: P1-P5 3000 clean events; P6 1000.
- At the FG-1b FAIL boundary of 2e4 events/h, P1-P5 take ≤ 540 s each and P6 ≤ 180 s: 5 × 540 s + 180 s = 2880 s = 48 min in total.
- Every FG-1 `run_reference_calculation` call passes `timeout=1200` explicitly. The runner default is 600 s (`infrastructure/experiment_v3/reference.py:231`; accepted range 1..7200, `:235-236`).
- A run that reaches 1200 s is an FG-1b FAIL and is not re-run.
- **Cap: 1.5 h REF in total for V3-015 FG-1**, including the fallback and DEFECT re-runs. Exceeding it is a STOP.

**Seeds**
- A new generator seed family. It is guarded against the frag9 ledgers, b2diag 30092000-30092599, perfcal1, the rehearsal windows and the TOPAS window 20907000-20909999 (`validation/plans/v3-009-acceptance.md:1127`, guard pattern `:1219`).
- Bundles and the frozen manifest are committed before any run.
- The Binary reader and its synthetic round-trip tests are committed and reviewed before any pilot data are read.

**Pass criteria**

| ID | Criterion | Threshold |
|---|---|---|
| FG-1a | Execution: exit 0; `histories_reported` = requested; 0 G4Exception blocks; 0 killed/stuck lines; noEM lists accepted (P1, P3-P6) | every run |
| FG-1b | Clean first-interaction events per hour from the signed `seconds` (incl. initialisation), P1 | ≥ 1e5/h PASS; 2e4-1e5/h "feasible, costly"; < 2e4/h FAIL. P5/P6 rates are recorded for the §4 projection (report-only). |
| FG-1c | Bytes per clean event and per file (Binary, §1.2 columns) | Expected [EST] 20-40 particles/event incl. n and γ at ≈ 60-90 B each, i.e. 1.2-3.6 kB. Gate: ≤ 6 kB/event and every file < 256 MiB. CreatorProcess encoding is unknown until FG-1g. |
| FG-1d | Charged contamination fraction f (P1, P4) | f ≤ 2 % **and** within a factor 2 of f_pred = (n·t/2)·⟨Σ_j σ_R(Z_j, A_j, E_j)⟩ over the charged products of each clean event. σ_R: IonMC Tripathi for Z ≥ 2, the 0041 proton table for Z = 1, Tripathi light branch for d/t. For Z = 1 above 250 MeV, the 250 MeV value of the 0041 table is used (ENG, declared; the table domain ends at 250 MeV, 0047 limitation 24). Report-only if f_pred < 0.2 % (too few counts). Neutron-descendant fraction reported, not gating. A measured f < f_pred/2 opens a reader/filter DEFECT investigation (dated amendment), not a P_int/2 re-run. |
| FG-1e | Closure (P1, P3, P4, P5; clean events) | **Gate:** exact Σ A and Σ Z in ≥ 99.9 % of events. **Report (sets the IonMC closure step, R5):** the distributions of ΔE (after AME2020 masses, isomers excluded) and |Δp|, the isomer fraction, and the fractions above 1, 5 and 20 MeV. No energy threshold is a route gate. |
| FG-1f | noEM vs EM equivalence (P1 vs P2), restricted to products that leave the slab in both: projectile-like fragments ΔZ ≤ Z_P − 1, and charged products with β ≥ 0.5 β_P. For P2, β and ΔZ are taken from VertexInfo (creation values). | Two pre-registered χ² homogeneity tests (projectile-like ΔZ distribution; fast-product multiplicity per Z), each at α = 0.005 (family-wise ≈ 0.01). Only the statistics are reported, not the distributions (§2.5). |
| FG-1g | Reader: header/columns parse unambiguously; round-trip tests pass before pilot data are read | pass |

**Outcomes**
- **PASS:** the FG-1 outcome amendment freezes the generator configuration (§2.3), the closure-step rule (from FG-1e) and the bank-build plan. 0048 → Accepted after review.
- **FG-1a:**
  - A refusal attributable to TOPAS/Geant4, not to bundle syntax, with the log line quoted, leads to the pre-registered fallback: the noEM runs P3-P6 are not run; P2 (G-QMD-EM with VertexInfo) becomes the route run, with FG-1c/d/e evaluated on it; one additional fallback run P4-EM (4He + H 220) is allowed inside the cap (plan rule E.4).
  - A bundle-authoring error is a DEFECT: one corrected re-run under a dated amendment, and the earlier attempt is kept.
- **FG-1d:** f > 2 % or f > 2·f_pred: one pre-registered re-run at P_int/2, then FAIL. The remedy is a thinner target; EM does not help. f < f_pred/2 is a reader/filter DEFECT investigation, never a re-run at P_int/2.
- **FG-1e:**
  - A residual in ΔE or Δp is not a route rejection. Its distribution sets the IonMC per-event closure step.
  - If Σ A or Σ Z is not exact in ≥ 99.9 % of events, the generator model is rejected for every route (a Geant4 model property). (A) stays and 0048 is closed as "not adopted".
- **FG-1b:**
  - < 2e4/h: the TOPAS route is rejected for bank building. The single operator question (§6) is asked: a bare Geant4 direct-model generator, which a rate failure could actually fix.
  - 2e4-1e5/h: reduce scope by amendment (water elements H and O, 10^4 events/node, fewer nodes), or defer.
- **FG-1f fail:** the bank must use G-QMD-EM with VertexInfo, with the stopped-recoil loss accounted. Stopped recoils are absent from the phase space, so the clean-event closure cannot be evaluated directly. The FG-1 outcome amendment then defines the CONS-6 bookkeeping: the missing recoil share is booked to `nuclear_local` by the closure step, with a counter (target recoils are booked `nuclear_local` anyway, 0047 §4 step 4).
- FG-1 judges no physics. No pilot statistic is compared with TOPAS depth results or with evaluation data.

---

## §2 Lineage, independence and calibration rules (text for 0048)

### 2.1 Labels

Every arm, table, record and graded row carries:
- `construction_lineage` ∈ {`independent-analytic` (A/K), `geant4-11.4.2:g4ion-QMD-constructor:via-opentopas-4.3` (L-QMD), `geant4-11.4.2:g4ion-inclxx-constructor:via-opentopas-4.3` (L-INCL)};
- `evidence_independence` ∈ {full, partial, partial (provisional), none} for its comparison partner.

L-INCL is "partial (provisional)" until the shared components are verified in the 11.4.2 source:
- the ion-ion inelastic cross section (Glauber-Gribov) and G4ExcitationHandler de-excitation [NV];
- INCL++ light-ion projectile applicability at the node energies [NV].

### 2.2 Comparison matrix

| Partner | A / K | L-QMD | L-INCL |
|---|---|---|---|
| TOPAS 7-module (g4ion-QMD) | full | **none**: implementation consistency only (sampling, interpolation, mixture, coupling to IonMC EM/MCS, generation-3 / Z = 1 cuts, node transformation) | partial (provisional) |
| Evaluation-role data (definition below) | full | full | full |

**Evaluation-role data for L arms:**
- Only acquisitions that are unconsumed under R4 (`validation/plans/v3-009-acceptance.md:1139`) at the time the V3-015 table-level predicates are frozen, listed by acquisition id in the V3-015 plan.
- Calibration-role data never grade an L arm: Toshito 2007 Table III, EXFOR O1044, O2435, O2441.
- Consumed acquisitions never grade an L arm: S1-S4 and S12-S14.
- Seen-but-unconsumed sets (S10, S11) carry the label "values seen 2026-12-19".
- For EXFOR O2170/O2218, the V3-009 A-14 text records a prospective partition **before any A-14 model value**: the subentries used by A-14, and the subentries reserved unseen for later arms. Reserved subentries are never given a model value by V3-009.
- The partition is defined from metadata only (subentry number, target, fragment species or angle range). It is stated in A-14 before any data value is plotted or compared with a model, and the inspection already performed (operator retrieval and inspection of both files; the suitability check of the acquisition records) is disclosed. V3-009 A-14 item (8) carries this rule and disclosure, and 0048 cites it.
- The reserved subentries, and the acquisition records of O2170 and O2218 by acquisition id, are the core L-arm evaluation set.
- If no reserved or unconsumed set remains at a node, the L-arm table-level rows there are pre-registered as UNVALIDATED (R10).

**Acceptance wording:**
- A PASS of an L-QMD row vs TOPAS meets only the TOPAS-agreement component of the acceptance target (directive 2026-11-07; DIR "Agreement with the specified TOPAS configuration remains the simulation acceptance target"). It is labelled `evidence_independence: none`.
- It contributes no physical evidence and does not close any campaign-1/2/3 FAIL of model A/K.
- It cannot by itself qualify ion fragmentation for release. An L arm can be qualified only if its pre-registered independent table-level rows pass as well.
- The L arm was proposed after the campaign-2 FAILs were seen. This is recorded as a post-hoc motivation, and its TOPAS rows are graded only on fresh blind cases.

### 2.3 Freeze before comparison

The FG-1 outcome amendment fixes:
- engine identity (runtime-inventory digest), module set, target materials and densities;
- node grid, events per node, seed family, generator version and code commit, closure-step rule.

This happens before any table-level comparison of an L arm with evaluation data and before any IonMC-vs-TOPAS comparison of an L arm.

A bank is never regenerated after any TOPAS result or evaluation-data result of an L arm has been seen. A DEFECT regeneration needs its own dated amendment, and every earlier L verdict stands.

### 2.4 Selection and switching

- The choice of which L arm proceeds is made only by pre-registered table-level predicates against the evaluation-role data of §2.2, on the A-12 D-A pattern (baseline, candidate, over-applied control).
- No switch or ranking rule between L-QMD, L-INCL and A/K may use agreement with TOPAS as the discriminator.
- A default switch to an L arm additionally requires non-inferiority to the current default on the pre-registered independent-data rows. It is then a "provisional default pending data validation" (A-13 (11) wording, `validation/plans/v3-009-acceptance.md:1225`).

### 2.5 Calibration / evaluation separation and leakage control

- The library is construction-role, generated data.
- Nothing is fitted on it: no K-factor or QUAL-7 factor.
- No library setting (events, grid, model, density) is tuned to evaluation data or to TOPAS.
- The 0047 rules stay in force: "Calibrating partials or widths to TOPAS (circular)" (`decisions/0047-ion-nuclear-fragmentation.md:556`), and no "model parameter is chosen from a TOPAS comparison" (`:1506`).
- Calibration-role sets are never reused as evaluation, and R4 consumption is permanent (`validation/plans/v3-009-acceptance.md:1139`).
- The Geant4 interaction rate implied by any FG-1 or bank run is diagnostic only. It never enters an IonMC table, never rescales σ_eff, and never informs the event-class mapping or arm selection.
- FG-1 reports only the §1.3 statistics. For P3 (INCL), only FG-1a-e. No ΔZ or multiplicity distribution of any configuration is displayed or compared with data before the V3-015 predicates are frozen.

### 2.6 Rate and event-class mapping

- The interaction rate stays IonMC's σ_eff (0047 §2). This keeps ATT rows lineage-independent for every arm.
- The bank supplies conditional final states only.
- The mapping between Geant4's inelastic event set and IonMC's σ_eff = σ_R − σ_dropped (0047 §2-§3, S2c fix 3; the ΔZ = 0 rule) is written in the V3-015 plan before any FG-1 run, from documented Geant4 and 0047 semantics.
- Candidate rule, to be checked against 0047 §3 text:
  - bank events are keyed by the IonMC channel (Z_F, A_F) of the heaviest projectile-like fragment;
  - events in IonMC's dropped set are excluded;
  - σ_eff is applied unchanged.
- If the mapping is revised after FG-1 data are seen, it carries the label "designed after FG-1 data were seen".

### 2.7 0047 is not edited

- The sentences at `decisions/0047-ion-nuclear-fragmentation.md:125-128` and `:551-552` stay as written.
- 0048 records that the exclusion is superseded only for an explicitly selected, lineage-labelled arm. It stays in force for the default table and for arm A.
- A dated pointer line is added to the 0047 header (§6).

### 2.8 History

- Every campaign-1/2/3 verdict remains history of A/K. R1 applies: "nothing recorded is re-graded" (`validation/plans/v3-009-acceptance.md:1139`). The A-13 rule "Every campaign-1/2 FAIL stays a gating FAIL" also applies (`:1203`).
- An L PASS never supersedes an A/K FAIL.
- No failed frozen row is weakened.

---

## §3 Licensing (text for 0048). Not legal advice.

Upstream licence facts are in memo §3. The [V] items below were verified on 2026-12-21 at the cited URLs.

- **Geant4 11.4.2:** Geant4 Software License v1.0, https://geant4.web.cern.ch/download/license [V, verified 2026-12-21 at the cited URL].
  - Clauses 1-2 (notices, acknowledgment) bind redistribution of the software. Clause 3 forbids using the Geant4 name to endorse or promote products. The patent clause concerns the Geant4 software, not generated data.
  - The licence does not address outputs and does not restrict commercial use.
  - IonMC links and redistributes no Geant4 code. The generator tooling invokes the controlled OpenTOPAS installation and bundles no Geant4 or TOPAS code.
- **Geant4 data libraries loaded by the frozen module list:** G4NDL (through the _HP modules), G4PARTICLEXS, G4ENSDFSTATE, PhotonEvaporation, and RadioactiveDecay only if that module is on (it is off in the noEM configurations). INCL data apply if they exist in 11.4.2 [NV].
  - Their terms are [NV].
  - Before the bank build, read the READMEs in the hashed runtime (`reference.py:76-92`) and record them.
  - Values from these datasets may enter the bank indirectly.
- **OpenTOPAS 4.3:** MIT, https://github.com/OpenTOPAS/OpenTOPAS/blob/master/LICENSE.txt [V, verified 2026-12-21 at the cited URL]. Nothing restricts output.
- **FLUKA- and PHITS-derived data:** excluded. FLUKA: non-commercial licence, partly [NV]. PHITS: registration-bound, terms [NV] (memo §3).
- **EXFOR:** the licence of the IAEA-NDS `exfor_master` GitHub repository is recorded from the acquisition record at acquisition, not assumed here. EXFOR remains evaluation-role.
- **The generated bank:**
  - It is IonMC-generated numerical data under the same terms as the IonMC repository (currently `license = { text = "Autonomous experiment; see repository" }`, `pyproject.toml:11`). No data-specific terms are added.
  - "Generated with Geant4 11.4.2 via OpenTOPAS 4.3" is a voluntary provenance attribution, not a licence condition. It is listed through the existing `THIRD_PARTY_NOTICES.md` mechanism (`pyproject.toml:12`, `src/ionmc/THIRD_PARTY_NOTICES.md`) only if a bank is ever distributed.
  - **No additional licensing restriction is introduced.** Commercial use of IonMC is preserved on the verified facts.
  - Banks stay outside the distributed package and outside Git (DIR: "Where redistribution rights remain uncertain, keep affected data outside the distributed package and provide reproducible generation tooling").
  - Operator or legal confirmation is recommended before any commercial redistribution of a bank. Open points: EU database right, dataset terms.
- **The record documents:**
  - runtime-inventory digest and module list;
  - target materials and densities, node grid, events per node, seed family and per-run seeds;
  - bundle hashes and frozen manifest, generator version and commit, signed run IDs;
  - bank sha256 and sidecar, licence/notice text, storage location.

---

## §4 Storage, tooling and reproducibility

**Tooling placement**
- The generator, bundle writer and converter live under `validation/scripts/nuclear/` (or a separate tools package), with their own `generator_version` and bank schema version.
- `ionmc` only loads a bank by id and verifies its sha256 and sidecar.
- Without a bank, the L selector fails closed: no fallback, no silent switch (0044 rule).
- The default path never reads a bank.
- There is no runtime dependency on TOPAS or Geant4 (DIR).

**Raw data**
- Raw phase space stays in the controlled runner's archive.
- It is materialised one run at a time to `.ionmc-cache/reference-runs/<run-id>`, converted, then the local copy is deleted (data-retention rule, `validation/plans/v3-009-acceptance.md:1310`).
- No second local raw copy is kept.

**Archive growth and ceiling**
- Raw build columns are minimised: no Seed, TOPASTime or TimeOfFlight; EventID, TrackID, ParentID, Charge, CreatorProcess and VertexInfo only where needed.
- Before the bank build, the V3-015 plan states the projected archive growth from the FG-1-measured bytes per event, and sets a task storage ceiling.
- Projection [EST]: 1.2-3.6 kB/event × 10^4 events × 240 nodes ≈ 3-9 GB per arm (water elements); about 3x that for 6 elements.
- A projection above 10 GB is announced to the operator before the build (storage is operator-managed).
- `df -h` and the `.ionmc-cache/reference-runs` size are checked before every batch.

**Compact bank**
- Layout: `ionmc-data/nuclear-ion-bank/<arm>/<sha256>.npz` per (projectile, element, node), on the 0047 §12 pattern (`decisions/0047-ion-nuclear-fragmentation.md:436-442`).
- Per event: n_products (u8), excitation/recoil (f32).
- Per product: species index (u16), projectile-frame p⃗ (3×f32), ≈ 14 B.
- Neutrons and gammas are aggregated per event (count, Σ energy).
- Sidecar: the §3 provenance plus per-node closure statistics. Bank id = sha256 of the sidecar. One manifest per arm; arm id = manifest sha256.

**Sizes [EST]**

| Events per node | Per node | Water C-lite (240 nodes) |
|---|---|---|
| 10^4 | ≈ 1.5-2 MB | ≈ 0.4-0.5 GB |
| 10^5 | ≈ 15-20 MB | ≈ 2.4-4 GB |

- 6 elements: 3x.
- Events per node are set by a variance-inflation (event-reuse) check before the build.

**Generation time [EST, single-node rate]**
- At 1e5 events/h: 2.4e6 events (water, 10^4/node) ≈ 24 h serial.
- P6 measures the high-E/A cost. The projection is redone from P1/P5/P6 in the FG-1 outcome amendment.

**Deduplication**
- One bank per (arm, frozen configuration). Identical configurations hash identically and are never regenerated.
- No downsampled copies (index ranges at load).

**Git contents**
- Bundle generator and frozen bundle manifest; converter, reader and loader with tests; arm manifests; sidecars.
- Never banks or raw data.

**Regeneration**
- With the controlled runner: re-materialise from the archive, re-convert, compare the manifest.
- External users: run the committed bundles with OpenTOPAS 4.3 / Geant4 11.4.2. Bitwise identity holds only on the identical runtime build [NV]; statistical equivalence is the documented guarantee otherwise.

**Node transformation**
- Mapping a bank event from its node energy to the actual E/A (boost plus closure) is an IonMC model approximation.
- It is tested only by the shared-lineage TOPAS rows and the independent data, and is labelled as such.

---

## §5 Impact on existing results and gates; task plan

**Preserved unchanged:**
- every campaign-1/2/3 verdict; B1/B1-R (backend qualification of A and K);
- QUAL-6/7, A-12 K2/K1, ATT/σ_R and Tripathi rows;
- the default table d882c587, every PY-REF pin, the V3-009 LV 16 h and REF 10 h caps;
- A-13 as frozen.

**R4 effect:**
- Any V3-009 model value on an O2170/O2218 subentry consumes it for L arms.
- Hence the A-14 partition (§2.2) is a prerequisite of meaningful L-arm grading.

**New obligations for an L arm (V3-015 plan, own caps):**
- A selector value or key, decided in the sampler phase. "none"/absent keeps every default byte, digest and pin bitwise (the A-13 item (3) pattern). Each arm has its own PY-REF candidate-path pin.
- B1-R-style parity per arm: PAR-HIST, PAR-STAT, PERF, and PAR-FN if a device twin exists. Warp CPU first; the sampler runs in the A-8 host event step. Nuclear GPU is deferred.
- CONS-5 per arm:
  - `partition_failure` → `bank_closure_failure`;
  - `fragment_untabulated` / `fragment_above_domain` apply to bank species;
  - `generation_cap_overflow` is unchanged;
  - species-support closure is recomputed (`validation/results/nuclear/v3-009/species-support.json`).
- CONS-6 is kept per event: exact Z/A; energy within the committed bound after the closure step.
- EVT-4/5/6 and QUAL-6/7 do not apply to L. They are replaced by table-level bank-vs-evaluation rows and bank-integrity rows.
- Fresh blind TOPAS cases (THIN, BUILD-Z, DIST, LAT-FRAG, TD-FULL-N) with labels. ATT stays lineage-independent.

**V3-015 phases** (one task, sequential phases; each phase gated by its own dated amendment)

| Phase | Content | Budget [EST] | Gate |
|---|---|---|---|
| L0 feasibility | FG-1 bundles, reader, pilot, FG-1 outcome amendment | REF ≤ 1.5 h (cap) | after V3-009 merge (the campaign-3 seal has then happened) |
| L1 tooling | node bundles, converter, sidecar/manifest, dataset-licence check, storage projection | small | FG-1 PASS |
| L2 build | serial generation (QMD, then INCL), integrity rows | REF ≈ 24-50 h in runs ≤ 7200 s, cap set by amendment; > 10 GB announced | L1 |
| L3 table-level grading | pre-registered predicates on the evaluation-role set of §2.2; arm selection | minutes | L2 |
| L4 sampler | python reference + warp-cpu host step, selector, pins, CONS-5/6, parity | LV ≈ 4 h per arm | L3 (passing arms only) |
| L5 campaign L1 | fresh blind TOPAS cases, per-arm grading with labels and negative controls | per plan | L4 |

---

## §6 Artifacts, reviewers, operator question

**Commit now: one docs-only commit on the V3-009 branch (V3-015 has no branch until the V3-009 merge), containing:**
1. `decisions/0048-fragmentation-event-library.md` (Proposed / OPEN, this text), the advisory memo `docs/research/fragmentation-library-review.md` (line citations corrected, dated editor's header), and its entry in `docs/research/index.md`.
2. `validation/plans/v3-015-acceptance.md`:
   - FG-1 (§1.3) frozen;
   - the event-class mapping (§2.6);
   - the seed-family rule, REF cap 1.5 h;
   - an empty Status section.
3. A pointer line in the 0047 header: "Amended 2026-12-21 (pointer only): the Rejected alternative 'Geant4 QMD/BIC/INCL tables as construction' is reconsidered in decision 0048 for an explicitly selected, lineage-labelled arm only; no 0047 text, row or verdict changes."
4. A V3-009 plan Status line (no amendment): "Architectural reconsideration per IR-20261220-163255-DFBCA9 recorded in decision 0048 (Proposed / OPEN); library work is task V3-015 after the V3-009 merge; no V3-009 row, cap, seed or sequence changes."
5. In `docs/development/program-plan.md`: a V3-015 task-table row and a dated note in the 2026-11-23 style ("V3-015 is assigned to the fragmentation event library; the optimisation/qualification/promotion row keeps V3-014 and continues at V3-016+"). IDs are never renumbered after use.

**Timing of the commit**
- Outside the A-13 item (14) evidence-SHA steps: before the campaign-3 evidence SHA S is fixed, or after the seal; never between S and the seal.
- Never while a Codex review is in flight.
- Preferably together with, or before, A-14, because A-14 must contain the O2170/O2218 reservation of §2.2. A-14 cites 0048 §2.2, or 0048 is committed first.

**Later**
- On the V3-015 branch, created from v3/develop after the V3-009 merge: FG-1 bundles and reader (reviewed), pilot, FG-1 outcome amendment → 0048 Accepted or closed.

**Reviewers**
- Codex independent review of the exact docs commit. The review request states that the commit carries another task's plan (`validation/plans/v3-015-acceptance.md`), a program-plan row and a research memo, besides 0048 and the V3-009 pointer and Status lines.
- The independent agent review of the lineage, evaluation-data and licensing sections (2026-12-21) is recorded in the header. No further full review is required.

**Single operator question, asked only on FG-1b < 2e4/h or on an FG-1a refusal by TOPAS that the fallback also fails:**
- "Provision a bare Geant4 11.4.2 application (same build and datasets as the controlled OpenTOPAS runtime) as a controlled engine for offline event generation?"
- Otherwise no question is needed: the directive authorises Geant4-derived construction data and delegates the decision to reviewed amendments.

**Notice, not a question:** an archive projection above 10 GB before L2 (§4).

---

## §7 Risks

| # | Risk | p / confidence | Mitigation |
|---|---|---|---|
| R1 | Lists without EM refused, or noEM ≠ EM capture | 0.3 [NV] (`Transportation_Only` is documented) | FG-1a/f; fallback G-QMD-EM; then the operator question |
| R2 | Filters on PhaseSpace or the Binary CreatorProcess encoding differ | 0.3 | reader first (FG-1g); filter in the reader |
| R3 | Rate too low across E/A (QMD at 800 MeV/u) | 0.3 [EST] | P6; scope reduction; bare Geant4 direct-model route |
| R4 | Event-class mismatch with σ_eff | 0.5 that it needs a non-trivial rule | mapping written before FG-1 (§2.6) |
| R5 | Per-event energy non-conservation in Geant4 | 0.3 [NV] | IonMC closure step with a counter, set from FG-1e |
| R6 | Shared-lineage agreement misread as validation | process | §2.2 wording; the grader refuses unlabelled rows |
| R7 | Library work delays V3-009 | 0.2 (pilot after the seal; phases after the merge) | V3-009 priority |
| R8 | Geant4 dataset terms constrain derived values | 0.15 [NV] | README check before L2; banks outside the package |
| R9 | Host storage pressure (archive) | 0.3 | §4 ceiling, > 10 GB notice, `df -h` per batch |
| R10 | No unconsumed independent data at the relevant nodes | 0.5 | A-14 reservation; pre-registered UNVALIDATED outcomes; never select on TOPAS |
| R11 | Deployed runner limits differ from the repo copy | 0.2 | small runs; limits read from the first signed record |
| R12 | Low-node regime boundary (BIC vs QMD) misassigned in the label | 0.3 [NV] | verify in the 11.4.2 source before the FG-1 outcome amendment |

### Rejected alternatives

- **Inclusive double-differential secondary-spectrum library** (goCMC-style). It breaks per-event conservation (CONS-6), and exclusive generation was chosen because of the 0041 imbalance (`decisions/0047-ion-nuclear-fragmentation.md:213-214`).
- **Depth- or fluence-level precomputed fragment kernels.** Incompatible with voxel MC transport, heterogeneity and per-species LET (memo §5(D)).
- **FLUKA- or PHITS-derived construction data**, including extraction from MonteRay or FRED tables (FLUKA: non-commercial licence, partly [NV]; PHITS: registration-bound, terms [NV]; the tables are not public; memo §3).
- **Replacing model A by L.** It would lose the only fully independent physics baseline.
- **Generating inside V3-009.** Frozen A-13 scope and caps (§0.4).

Not a clinical claim.
