# V3-009 A-15: independent reviewer record (A-8 table row B2; A-14 (4) condition (ii))

Two read-only reviews by the independent physics reviewer (Opus physics-researcher agent), 2026-12-22, copied verbatim from the orchestrator scratchpad. Review 1 examined the planner's proposal; review 2 examined the final A-15 text and the condition-(i) search record. Not a clinical claim.

## Review 1 — proposal (a15-plan.md)

# Independent review of the A-15 plan (a15-plan.md), V3-009, worktree HEAD 9a1688ab

Read-only. Not a clinical claim. Paths are repo-relative to the task worktree.
UNVERIFIED = not checked at a primary file/source. The A-14 verdict is not re-graded; nothing below uses an E1/O2170
value to choose a form or magnitude.

## 0. Independent reproduction (table-only, no data, no seed)
I ran `ion_partition.nucfrg2_channels` (raw, before normalisation and calibration) for 12C at 94.6 MeV/u on H/C/N/O, with
AME2020 freshly downloaded from IAEA-NDS (script and output in scratchpad a15rev/; not a project file):

| target | r_T fm | kept ch. mb | missed mb | below mb | (0,0) mb | α/rxn | p/rxn | α/p | α/p excl. (0,0) |
|---|---|---|---|---|---|---|---|---|---|
| H | 1.085 | 249.5 | 160.1 | 83.0 | 0 | 1.262 | 0.445 | 2.84 | 2.84 |
| C | 2.997 (= r_P) | 349.7 | **611.4** | 126.7 | 0 | 1.098 | 0.557 | 1.97 | 1.97 |
| N | 3.117 | 1002.7 | 0 | 128.9 | 646.2 | 0.387 | 4.069 | 0.095 | 1.92 |
| O | 3.309 | 1071.1 | 0 | 132.6 | 704.0 | 0.370 | 4.144 | 0.089 | 1.85 |

C+C multiplicities reproduce `b2/d1.json` `exact` bitwise to the printed digits (α 1.098, p 0.557); O differs in the
third digit (0.370/4.144 vs 0.377/4.141) because the table O row carries the water-family ΔZ 1-3 factors.
Sources of α in the peripheral channels (C+C): heavy-fragment 4He 0.238/rxn, partition + decay (eq.(35) and 8Be/9B/5Li
decays) 0.860/rxn.

## 1. Findings

**F1 (confirmation; no action). The mechanism is implemented as the plan says.**
- `src/ionmc/nuclear/ion_partition.py:495-501`: `top` = area with rint(ΔA) ≥ A_P; for r_T > r_P it is added to `full`
  together with the central disc π·env[0] (l.496); otherwise it is `missed` (l.501) and dropped.
- `:588-597`: the (0,0) row has counts `(ap - zp, zp, 0, 0, 0, 0)` = 6n + 6p, no α, single candidate weight 1.
- `:212`, `:496`, `:500-501`, `:391`: all comparisons are strict `r_t > r_p`, so r_P = r_T (C+C, O+O) goes to the
  "missed/dropped" branch (docstring `:23`, `:35-37`, `:73-75`).
- `:359`: eq.(35) alpha-first ablation `n_alpha = min(z_abl//2, a_abl//4, n_abl//2)`.
- `src/ionmc/nuclear/ion_calibration.py:96-103`: kept channels are scaled uniformly to σ_R − dropped.
- 0047 limitation 20 (`decisions/0047-ion-nuclear-fragmentation.md:671-686`) describes exactly this.
The recorded windowed yields follow: 4π α/p 1.97 (C) and 0.091 (O) become 1.746 and 0.0773 in the 4°-39°, >T_mid window
(acceptance ≈ 78 % for α and ≈ 90 % for p on both targets, from the `exact` × σ_rate vs `report_only_12C` numbers).

**F2 (should fix). The C+C mechanism is mis-stated: renormalisation cannot change α/p.**
The σ_R − dropped scaling at `ion_calibration.py:103` multiplies every channel by the same factor (2.74 for C+C), so it
leaves α/p unchanged. The C+C value 1.97 is purely the peripheral-channel partition (eq.(35) + heavy-fragment 4He + decays).
On every target that partition gives α/p ≈ 1.85-2.84 (table column "excl. (0,0)"). The correct statement is "one rule,
two failure modes". The 64 % of the reacting area with ΔA ≥ A_P − 0.5 (611 of 961 mb for C+C, not the "50-57 %" quoted
from 0047 l.676) is either
(a) absent (r_P ≥ r_T), so the observable is the alpha-rich peripheral mix alone, or
(b) 12 free nucleons (r_P < r_T).
On C the per-reaction comparison is mostly a proton deficit: model 0.49 p/rxn vs data 0.96 in the window, while α is
0.85 vs 0.67, only 1.28×. That is the H2-type "missing fast Z = 1" also seen in 0047 limitation 21. The plan's ranking of
eq.(35) as "secondary" is unproven. A symmetric central-region treatment alone could move both nodes toward the data only
if central events are proton-rich with some α. Whether the peripheral partition is also too alpha-rich cannot be
separated with two nodes. A-15 should say so instead of claiming one cause.

**F3 (should fix). A second co-cause on O is dismissed by a circular argument: the kinematics of the (0,0) nucleons.**
`src/ionmc/nuclear/ion_events.py:6-11` and `:12-24` show that every light piece, including the 12 (0,0) nucleons, gets
an isotropic projectile-frame Goldhaber momentum plus one common closure boost. So the model emits central-collision
nucleons near beam velocity: about 90 % land in the >T_mid forward window (≈ 3.7 p/rxn on O). Physically, central-collision
participants populate mid-rapidity, roughly half below T_mid and much of it beyond 39°. The plan's window check (A.4,
"cut moves m by about 2 %") uses the model's own kinematics, so it cannot exclude this. The A-14 text and 0047 limitation
21 ("Goldhaber-only momentum model") list it. H2 NOT_FIRED is one-sided (below only) and does not clear it.
Consequence: any R1 form that changes only the α content of the (0,0) row, without participant kinematics, would be
under-determined.

**F4 (nit). Other checks in A.4 hold.** Units, target identity, C4 angles, the release/cut robustness of the data
(0.677/0.645 vs 0.692/0.652) and histogram sensitivity are as stated (`b2/d1.json` `report_only_12C`; A-14 Status entry,
plan l.3542). The continuity mislabel (`jump_at_rp_eq_rt.between = ["H","C"]` while the step is C→N) is confirmed in
`b2/d1.json` `continuity` for the C projectile. It is report-only.

**F5 (blocking for the R2 recommendation as written). Condition (i) is pre-judged, and the candidate list is too thin.**
Plan l.1669: (i) "it records the search for a cited or `calibration`-role form (sources, dates, and the R2/R3 reason each
candidate is inadmissible)". The plan asserts "No admissible form and magnitude exists today" (B, "Recommendation") before
doing that search. The C.3 list omits at least these:
- **NUCFRG3** (Adamczyk, Norman, Sriprisan, Townsend, Norbury, Blattnig, Slaba 2012; APS DNP 2011 abstract verified; the
  journal is very probably Nucl. Instrum. Meth. A 678 (2012) 21, UNVERIFIED). It is the direct successor of TP-3533 by the
  same NASA group and "replaced the simple light ion production model with a light ion coalescence model". It is the most
  natural cited form for d/t/3He/α from abraded and disintegrated nucleons. Whether its coalescence parameters are printed,
  and what data they were fitted to, is UNVERIFIED. If they were fitted to Dudouet data, it is circular (R3) and
  inadmissible. If they come from other systems, they are a cited magnitude.
- Norbury NASA/TP-2018-220077 and NASA/TP-2020-5001740 (light-ion DDCS, coalescence; content UNVERIFIED).
- Independent thin-target light-fragment data at a different experiment, as a possible new `calibration`-role
  acquisition: De Napoli et al. 2012, PMB 57 7651 (LNS, 62 MeV/u 12C on thin C, Z-resolved angular yields; isotope
  resolution UNVERIFIED). Divay et al. 2017, PRC 95 044602 (GANIL, 50 MeV/u, H/C/O, same group and technique as Dudouet:
  admissible only with a "same-technique" label, and its overlap with O2170/O2218 must be checked).
- The classical coalescence parameterisations (Gutbrod et al. 1976 PRL 37 667; Nagamiya et al. 1981 PRC 24 971). Their
  p0 values are measured on other systems and energies, so the transfer is an extrapolation and must be argued.
- A zero-parameter form inside the already-transcribed source: apply TP-3533 eqs.(33)-(37) (abraded p/n plus eq.(35)
  ablation) to the ΔA ≥ A_P − 0.5 cells using the cell Δ_abr, and treat both radius branches the same way. This is not
  cited, because the TP prescribes eqs.(38)-(39) there, so it is ENG and very probably inadmissible under R2. It must
  nonetheless be listed with that reason.
- A literature Fermi-breakup implementation (Fermi 1950; Epherre & Gradsztajn 1967). It needs an excitation-energy
  prescription with no source in the transcription. It also shares lineage with G4ExcitationHandler in the TOPAS target.
  Inadmissible or partial-lineage; list it with the reason.
Until these are recorded with dates and reasons, R2 does not meet (i). With them, R2 may well survive: NUCFRG3-type
coalescence needs participant momentum distributions that the 0047 §4 event model does not have (F3). That is a
non-schedule, structural reason for deferral, valid only if A-15 states it explicitly.

**F6 (blocking). The "scheduled for replacement" argument contradicts decision 0048.**
`decisions/0048-fragmentation-event-library.md:17-24` puts nothing in force before FG-1, and FG-1 runs only after the
campaign-3 seal (§0.4). `:54`: "The current model stays the independent baseline". `:296`: the Geant4 exclusion "stays in
force for the default table and for arm A". `:342`: "The default path never reads a bank". `:270`: an L default needs
non-inferiority on independent data and would be provisional. So the analytic sampler is not scheduled for replacement. It
remains the default, the baseline arm and the only `independent-analytic` lineage, and FG-1 may fail
(FG-1b/FG-1e outcomes, `:209-216`). Consequences:
- The plan's supporting reason ("patching … would consume fresh cases on a model scheduled for replacement") and the
  admissibility note ("the library architecture superseding the transcribed model is such a reason") must be removed.
  Under A-14 (4) last sentences (plan l.1675-1677) they would read as schedule-driven deferral.
- Section D's open question is already answered by 0048 §2.7: a Geant4-generated form for arm A or the default table is
  excluded. The operator's "permissible in principle" (IR response) was taken up only for L arms.
- A model fix to the central-region rule is therefore not wasted effort. Whatever L does, the A arm keeps being graded and
  reported.

**F7 (should fix). The cost argument against R1 overstates the K conflict.**
K (d89fb421) is a factor table built on the default construction (plan l.1145, l.1205). R1 would indeed rebuild the base
and invalidate A-13's pre-registered B/K pair. That is a real reason, but it is a campaign-sequencing reason, not a
scientific "no admissible form" reason. A-14 (4) allows "record, before any fresh-case transport, why it is deferred to a
later campaign with fresh cases" (l.1675-1676). So R2 is the wrong label for that argument. The honest route is: H1-12C
FIRED; candidate form X identified or not (F5); if identified, deferral to a later campaign with a non-schedule reason (the
structural kinematics dependency of F3, and the need to keep campaign 3's pre-registered B/K comparison interpretable).

**F8 (should fix). Campaign-3 consequences: mostly right, with three corrections.**
- Correct: K2 = water remainder group ΔZ 4-6 on 12C+H and 12C+O (plan l.1145). ΔZ is computed as Z_P − Z_F
  (`ion_calibration.py:113-118`), so (0,0) is ΔZ = 6. On 12C+O the ΔZ = 6 group is only the (0,0) row (no Z_F = 0
  fragment rows exist, `ion_partition.py:547`), and it holds ≈ 66 % of the channel weight. K2's 0.823 therefore mostly
  scales the defective row (≈ −0.7 fast p per 12C+O reaction, table-only estimate). The caveat that K movement in
  BUILD-Z-C Z = 1/2 and DIST-C is not α/p evidence is correct and should be made stronger.
- Missing: the item (11) default-switch rule (plan l.1225) can be triggered by a "K supported" BUILD-Z-C Z = 1/2 or DIST-C
  component that is driven by suppressing the H1-defective row. The A-15 caveat (iii) should state this for item (11)
  explicitly. It changes no rule.
- Imprecise: LAT-FRAG and TD-FULL-N are pre-labelled "non-discriminating for K (no a-priori predictor)", and every O row is
  never K evidence (plan l.1213, item (6)). They are affected by H1 only as baseline verdicts. The THIN-C Z_P−1/Z_P−2
  rows sit in the calibrated ΔZ 1-3 groups, with ΔZ = 0 absorbing (`ion_calibration.py:121-130`). So they are
  essentially insensitive to the (0,0) share, as the plan says.
- Missing: 16O primaries in water never get a (0,0) row (r_T ≤ r_P for both H and O). The O-case Z = 1/2 rows therefore
  sit in the alpha-rich, dropped-centre mode. H1 is NOT_EVALUABLE for 16O, so this is a caveat, not a finding. 4He on O
  is the opposite mode, with (0,0) share 0.836 (0047 l.674).

**F9 (nit).** The "(0,0) share 0.657 supplies about 3.9 p" arithmetic is right (0.657 × 6 = 3.94). The proposed settling
check (A.4) is useful and table-only. My numbers above already provide variant (a) and the missed-area size. Variants (b)
and (c) remain to be computed if A-15 cites them.

## 2. Physics (Q2)
- Established: 12C has strong α clustering. Peripheral or "white-star" dissociation 12C → 3α and 8Be + α is a leading
  channel at relativistic energies (emulsion: e.g. Belaga et al. 1995, Phys. At. Nucl. 58; Engelage et al. 1986; citation
  details UNVERIFIED). At 50-95 MeV/u, thin-target data (Dudouet 2013 PRC 88 024606; Divay 2017; De Napoli 2012 at
  62 MeV/u) show large α yields at forward angles, with α/p in a forward window of order 0.5-1 that depends weakly on the
  target (my recollection of these papers, UNVERIFIED in detail; the A-14 record shows 0.69/0.65 on C/O).
- Central collisions at ~95 MeV/u: the projectile is largely participant, and light clusters there arise mostly from
  coalescence or statistical breakup near mid-rapidity, not from beam-velocity spectators. A physically motivated prior
  for the (0,0) row therefore has two parts, cluster content and participant kinematics. Neither is fixed by any
  calibration-role dataset in the registry: Toshito 2007, O1044 (charge-changing, Z_F ≥ 3), O2435/O2441 (4He σ_cc/σ_mc).
  Checked at `ion_build.py:45-55` and 0047 l.140-160.
- Admissibility: a "data-free physically motivated prior" is admissible only if it is a cited source's form and magnitude
  (rule (1), plan l.1393-1394). A parameter-free ENG extension is not cited (A-12 precedent, plan l.1143 and l.1195:
  uncited or pattern-motivated forms rejected). The only plausible cited candidate is NUCFRG3 coalescence (F5), and its
  admissibility depends on its parameter provenance (UNVERIFIED).

## 3. Verdict
**Undecidable without the condition-(i) search, specifically the NUCFRG3 parameter provenance and the
De Napoli/Divay/coalescence candidates (F5).** The likely outcome is R2-with-deferral: H1-12C FIRED and uncorrected, with
a recorded non-schedule reason. The reason must be the structural one (the cited cluster form needs participant
kinematics absent from 0047 §4, F3) plus keeping A-13's pre-registered B/K comparison interpretable (F7). It must not be
"the library replaces the sampler" (F6). As drafted, the R2 recommendation is not justified, because of F5 and F6.

If the search finds that NUCFRG3 prints coalescence parameters not fitted to Dudouet data and the orchestrator chooses R1:
- **Smallest admissible correction:** only the TP-3533 central-region rule. Treat both radius branches the same way
  (remove the r_P = r_T drop and discontinuity), and give the ΔA ≥ A_P − 0.5 products NUCFRG3-coalescence cluster
  multiplicities, with participant kinematics (mid-rapidity source) from the same source. No change to eq.(35),
  peripheral channels, σ_R, K factors or 4He/16O. Calibration source: the NUCFRG3 printed parameters (cited source). No
  registry data are fitted.
- **Held-out discriminator, frozen before any corrected value:** α/p in a forward window above T_mid at a different
  experiment and energy, e.g. De Napoli 2012 (12C + C, 62 MeV/u), acquired in role `evaluation` and graded once with the
  A-14 d-rule and threshold form. Add a table-only C/N continuity gate: the |α/p(N)/α/p(C) − 1| step must fall below a
  pre-set bound, as a DEFECT check rather than a trigger. Divay 2017 is acceptable only with a "same-technique" label.
  O2218 and the reserved O2170 subentries stay reserved for L arms (0048 §2.2).
- It must land after campaign 3 with fresh cases of its own (A-14 (4)(iv)), not inside A-13.

## Review 2 — final A-15 text and search record

# A-15 independent review (A-14 (4) condition (ii); A-8 table row B2): amendment text and condition-(i) search record

Reviewer: scientific-research subagent, read-only, 2026-12-22. Not a clinical claim.
Worktree the task worktree at HEAD 1eb4073 (paths repo-relative).
Objects reviewed: scratchpad `v3-009/b2-optc/a15-text.md` (60 lines) and `v3-009/b2-optc/a15-source-search.md`
(387 lines), byte state at 2026-12-22.

## What I checked (explicit, for citation by the Status entry)
1. Every code/record citation in a15-text against the files:
   - `src/ionmc/nuclear/ion_partition.py` (l.24, 212, 359, 391, 495-501, 547, 588-597);
   - `src/ionmc/nuclear/ion_calibration.py:96-130`;
   - `src/ionmc/nuclear/ion_events.py:6-24`;
   - `validation/results/nuclear/v3-009/b2/d1.json` (`exact`, `report_only_12C`, `continuity`);
   - `validation/results/nuclear/v3-009/c3/predicates.json` (`components`, `summary`);
   - `decisions/0047-ion-nuclear-fragmentation.md` (limitations 1-25 at l.571-703 and l.1553-1554);
   - `decisions/0048-fragmentation-event-library.md` (l.17-24, 54, 270, 296, 342).
2. Plan texts, all in `validation/plans/v3-009-acceptance.md`:
   - A-8 (g) rule (1), l.1393-1394;
   - A-12 (0)(b), (2), and addendum 1 (3)/(4), l.1139-1195;
   - A-13 items (6), (9), (11), l.1213-1225, and clarifications 1-6, l.1239-1434 (clarification 1 (b) as recorded at
     l.3532);
   - A-14 (4) FIRED-row readings and conditions (i)-(iv), l.1660-1694.
3. `validation/scripts/nuclear/v3009_c3.py`:
   - `_hold_lines` l.969-971; `plan_section_bytes` l.1009-1023; `hold_disposition_load` l.1025-1053;
   - `_answered_problem` l.1056-1113; `hold_evaluate` l.1116-1160;
   - `a13_rule_text` l.210-225 (A-13 header through clarification 1 (c) only).
4. The search record: every candidate entry for citation, date, provenance, R2/R3 reasoning and UNVERIFIED marks.
   I did NOT re-fetch the external URLs; I checked internal consistency and plausibility only. NUCFRG3 bibliographic
   data (NIM A 678 (2012) 21) agree with my own earlier search (APS DNP 2011 abstract). I did not read any O2170,
   O2218, De Napoli, FAZIA, IMP or Divay data value.

## Findings

**T1 (confirmation). My earlier findings F2, F3, F5, F6, F7 and F8 are incorporated with correct substance.**
- F2: text (1), first bullet: uniform σ_R scaling leaves α/p unchanged; peripheral partition alpha-rich; fast-proton
  deficit on C.
- F3: text (1), second bullet, and l.9: projectile-frame kinematics; co-causes not separable with two nodes.
- F5: text (2) plus the search record.
- F6: text (6), last sentence: decision 0048 is not in force and is not a reason.
- F7: text (6): sequencing given as a supporting reason only.
- F8: text (5): K2 scales the (0,0) row; the item (11) reading; LAT-FRAG, TD-FULL-N and O rows; 16O caveat.
Code line citations are correct (ion_partition.py:24 is the docstring statement of the r_P = r_T assignment; the
operative strict comparisons are l.212/496/500-501, and adding l.212 would be more precise; nit).

**T2 (should fix). Two numbers in text (1) are not traceable to a committed record.**
"α/p 1.85-2.84 on every target" and "611 of 961 mb" come from my raw, uncommitted `nucfrg2_channels` computation
(a15-review §0, scratchpad). A plan text must cite committed evidence. Two options:
- Derive the values from `b2/d1.json` `exact` (calibrated table) instead. Excluding the (0,0) row: H 2.93, C 1.97,
  O = 0.377 / (4.141 − 6 × 0.657) = 1.89.
- Or label them as reviewer computations.

Replacement for the first bullet's clause:
"the peripheral partition alone (eq.(35), l.359) gives α/p ≈ 1.9-2.9 on every target (`b2/d1.json` `exact`, (0,0) row
excluded: H 2.93, C 1.97, O 1.89)".
Replacement for the l.5 parenthesis:
"(on 12C + C at 94.6 MeV/u, 611 of 961 mb of the raw reacting area before σ_R scaling; table-only reviewer computation,
B2 review, not a committed record)".
Also: "about 90 % above T_mid in 4°-39°" holds for all model protons on O: 4060.4 / (4.141 × 1080.3) = 0.91 from
`b2/d1.json`. Write "about 90 % of the model protons on O (`b2/d1.json`)".

**T3 (should fix). Text (6) is mislabelled "Deferral".**
The A-14 (4) deferral clause (l.1675-1677) applies only "If an admissible form is identified". The search finds none, so
the disposition is the A-12 addendum 1 (4) / H4-16O precedent: FIRED and uncorrected, no deferral. Calling it a
"deferral" invites the reading that a form exists and is being postponed. The structural sentence is valid as the reason
why no admissible form exists, not as a deferral reason.
Replacement heading and first words:
"(6) **Why no correction is made (A-14 (4); no admissible form, so the deferral clause is not engaged).** Structural
reason: …"
Keep the rest, and add: "The sequencing remark is context only and is not a ground of this disposition."

**T4 (should fix). The search record mixes outcome reasoning into one inadmissibility reason (R3 hygiene).**
- Search record §3, C3 (l.353-355) ends with "It would also leave the O node essentially unchanged". That argues from
  the fired data's pattern and must not be a ground. Delete the sentence from §3.
- Every "Expected D1 effect" paragraph in §1 (l.73-76, 98, 128-129, 146-151, 182, 206-208, 235-238) should open with
  "(information only, using only the A-14 signs; not a ground of any verdict)".
- The C1 heading at l.34 still says "IN PROGRESS"; change it to "CLOSED (see l.152-159)" (nit).
- Before copying the record into `validation/plans/v3-009-a15-source-search.md`, replace the absolute scratchpad path at
  l.32 with "downloads kept outside the repository (not committed)" (hygiene; the path is ephemeral and user-specific).

**T5 (should fix). The search is substantively complete and honest, but misses one model family; add a row.**
Each candidate has a citation, a fetch date (2026-12-22), provenance, an R2/R3 reason and UNVERIFIED marks where full
texts were not read (NUCFRG3 p0, Gutbrod p0, De Napoli content, licences). No candidate is dismissed for schedule
reasons. NUCFRG3 is handled correctly: magnitude provenance is UNDETERMINED (closed access), but it is inadmissible
regardless because the inclusive, impact-parameter-averaged coalescence prescribes no central-channel content or
kinematics (de Wet 2017, p. 9). Add these rows (all expected to be inadmissible; the point is that condition (i) records
them):
- QMSFRG (Cucinotta and co-workers, NASA; quantum multiple-scattering fragmentation with cluster knockout and
  coalescence; exact citations UNVERIFIED). Reason: code-specific model, parameters derived or validated at
  ≥ 200 MeV/u (UNVERIFIED), inclusive light-ion yields, no TP-3533 central-channel rule (R2).
- CEM03/LAQGSM coalescence plus Fermi break-up (Mashnik et al., LANL; UNVERIFIED citation). Reason: code-specific
  coalescence parameters inside its own cascade (R2, as RAADFRG); Fermi break-up needs U (as C6).
- ABRABLA/ABLA07 (Gaimard & Schmidt 1991; Kelić, Ricciardi, Schmidt 2008). Reason: an ablation-side model for a
  surviving prefragment; it defines no (0,0)/central channel (R2).
- Sihver 1993 / EPAX semi-empirical partials (0047 route (b)). Reason: heavy-fragment partials only, no light-ion
  partition (not a candidate).

No admissible form is missed in my judgement. The only cited parameter-free form (Westfall/Gosset fireball, C5) is
correctly "not adoptable": its tested domain is ≥ 250 MeV/u, and the projectile-plus-target participant mapping onto the
projectile-only (0,0) row is uncited.

**T6 (confirmation, plus one should-fix disclosure). The item (11) reading is scientifically justified, removes support
only, and is consistent with the frozen A-13 texts.**
- Facts (`c3/predicates.json` `summary`): the discriminating C components are ATT-C, BUILD-Z-C-z1-p0.25, -p0.5, -p0.75
  and BUILD-Z-C-z2-p0.25 (count 5). DIST-C (Δ 0.051 < 0.10) and every THIN-C/-PA/-PV component (Δ 0.006) are below
  threshold. LAT-FRAG-C and TD-FULL-N-C carry the "no a-priori predictor" label. After the exclusion only ATT-C can
  satisfy (11)(a)/(b), as the text says.
- Necessity: on the 12C + O row the ΔZ 4-6 group that K2 scales is dominated by the (0,0) row (share 0.657 of the
  channels; ΔZ = 6 is the (0,0) row only, `ion_partition.py:547`, `ion_calibration.py:113-118`). That row carries
  6 Z = 1 per event against ≲ 1-2 for the Z_F = 1, 2 channels, so K's BUILD-Z Z = 1 shift is overwhelmingly a rescaling
  of the H1-defective row. The Z = 2 shift rescales Z_F = 2 heavy fragments and α in ΔZ = 4, 5 channels, i.e. the
  alpha-rich peripheral mode H1 also implicates. A "K supported vs TOPAS" class at those components could therefore
  arise from compensating a composition error, not from K2's σ_cc being right.
- A report caveat alone is not enough: (11) is mechanical, and a caveat does not stop the switch.
- The exclusion only removes support. (11)(c) blocking is kept, a deliberate fail-closed asymmetry with the same
  structure as clarification 1 (b), under which O components "can contradict K … but never support it" (l.3532).
- Consistency: it changes no predicate label, row, arm, N, seed, tolerance, verdict or class definition of item (9). It
  tightens item (11) as clarification 1 did. The A-13 rule-text hash (`v3009_c3.py:210-225`, header through
  clarification 1 (c)) is untouched because A-15 sits after A-14.
- Should fix: the change was drafted after `c3/predicates.json` (table-only) was seen, knowing it leaves ATT-C as the
  sole support. Add to (5):
  "Disclosure: drafted after the table-only `c3/predicates.json` (no transport, no TOPAS value) was seen; the reading only
  removes support and can only prevent, never cause, a default switch."
  Also reword the header bracket to:
  "… no row, tolerance, node, seed, case, predicate label or verdict changes; the A-13 (11) support set is narrowed
  (support removed only) …".

**T7 (should fix). Text (5), fourth bullet, says O rows are "never K evidence"; they can contradict.**
Per clarification 1 (b), O components can contradict K and block the switch; LAT-FRAG/TD-FULL-N cannot
(`can_contradict_K` false in predicates.json).
Replacement:
"LAT-FRAG and TD-FULL-N are never K evidence (item (6)); O rows never support K but can contradict it (clarification 1
(b)); H1 affects all of them as baseline verdicts."

**T8 (should fix). The `H1_CAVEAT` understates a FIRED result.**
"is not validated" reads as "untested", but D1 fired against held-out data. Replacement (two sentences, non-clinical):
"H1-12C FIRED and uncorrected (A-14, A-15; 12C only; 4He and 16O NOT_EVALUABLE): the ion model's alpha/proton split of
12C fragmentation deviates from held-out thin-target data (EXFOR O2170, 94.6 MeV/u; too alpha-rich on carbon, too
proton-rich on oxygen), and campaign-3 verdicts apply to the uncorrected model. K-arm differences in BUILD-Z-C Z = 1, 2
components are not evidence on alpha/p and cannot support the A-13 (11) default switch (A-15 (5))."

**T9 (confirmation, plus one should-fix test). The writer and marker are consistent with `v3009_c3.py`.**
- `_answered_problem` (l.1056-1113) does not pin the A-14 heading: it takes `amendment_heading` from the disposition
  record and checks it occurs exactly once and that `plan_section_bytes` matches `amendment_text_sha256` (l.1099-1103).
  An A-15 heading therefore clears.
- The marker in text (8)(b) contains every required literal:
  - it starts with `- 2026-12-` (l.969-971);
  - `A-13 item (13) hold cleared` (l.103) and the IR id (l.102);
  - `answered by the operator; no model change` (l.963) as a substring;
  - `response sha256 <hex>` (l.977) and `disposition sha256 <hex>` (l.1002);
  - not `default (B) recorded at` (l.1148).
- The indented, backticked copy in the section body does not start with `- 2026-12-`, so `_hold_lines` counts only the
  Status line.
- The eight keys match `_HOLD_DISP_KEYS` and `hold_disposition_load` (l.1003, 1025-1053). `disposition`
  "no_model_change" is required (l.1097-1098).
- The (8)(a) line, limitation 26 and the 0047 mirror lie outside the A-15 section (next `##`/`###` boundary), so the
  section hash is stable.
- Should fix 1: A-14 (4) requires the marker line to name "H1-12C" and "uncorrected" (l.1692-1694), and
  `hold_evaluate` does not enforce it. Add to (7)'s test list:
  "a test that the committed marker line contains `H1-12C` and `uncorrected` (A-14 (4) marker reading), and that the
  writer refuses if the A-15 text's marker template lacks them".
- Should fix 2 (clarity): "the search record has `<S_SHA>`" should read "the sha256 of the committed
  `validation/plans/v3-009-a15-source-search.md` equals the value printed in (2)".

**T10 (should fix). Limitation 26 numbering and text.**
Limitations 1-23 are at 0047 l.571-703 and 24-25 at l.1553-1554, so 26 is correct, but "(21 is taken)" is wrong.
Write "(1-25 exist; appended after 25 at l.1554)". In the text, replace "Cause: the TP-3533 central-region rule …" with:
"Cause: the TP-3533 central-region rule (limitation 20): the region is dropped for r_P ≥ r_T, leaving the alpha-rich
peripheral partition, and becomes the (0,0) row of 6 p + 6 n with projectile-frame kinematics for r_P < r_T; the central
rule, the peripheral partition and the participant kinematics are co-causes not separable with two nodes. The same rule
acts on 4He (r_P < r_T on O) and 16O (r_P ≥ r_T in water), both NOT_EVALUABLE."
The rest is accurate.

**T11 (nit). Text (6), "Discriminator frozen before any corrected value: …", reads as if A-15 freezes it now.**
Write "Proposed discriminator, to be frozen by the later amendment before any corrected value: …". The FAZIA set covers
2°-8° only; add "(partial window overlap)".

**T12 (confirmation). Nothing changes a frozen seed, case, tolerance, allowance, arm, N, row, budget or verdict.**
- (9) budget: CI +≤ 1 min, local ≤ 0.1 h, host 0, TOPAS 0; no campaign cap changes.
- The H1_CAVEAT and `A15_SWITCH_SUPPORT_EXCLUDED` constants and the new writer module add code before R. Every plan edit
  precedes R, as clarification 4 requires through `plan_sha256`.
- The only rule-level effect is the narrowing of the (11) support set (T6), which removes support only and must be
  disclosed in the header (T6).

## Verdict
**Changes required, none blocking.** The scientific content is correct and the search satisfies condition (i):
complete in substance, honest about UNVERIFIED items, and no schedule-based dismissal. Apply the should-fix edits
T2-T10 (wording, traceability, disclosure, one test); after that the text is ready to insert without a further
substantive B2 review. Codex review of the edited bytes still applies.

## Review 3 — R2 rule ruling (Codex REVIEW-5f117520 question: is the central-channel wording a rule criterion?)

# R2 ruling on the A-15 search record, NUCFRG3 row C1 (answer to Codex REVIEW-5f117520)

Read-only; 2026-12-22; worktree HEAD 6b6a4999. Not a clinical claim.

Texts read:
- `validation/plans/v3-009-acceptance.md`: A-8 (g) rule (1) at l.1393-1394; A-12 (0)(b), (1), (2) at l.1139-1143;
  A-12 addendum 1 (3), (4) at l.1193-1195; A-14 (4) at l.1660-1694; A-15 (2) and (6) as committed (section from
  l.1876).
- The committed record `validation/plans/v3-009-a15-source-search.md`: C1 l.41-84; C15 l.386-462; §2 l.475-507;
  §3 l.509-573.

## 1. Is "it does not prescribe the (0,0)-row cluster content or kinematics" an admissibility criterion?

**No, not as phrased.** Codex is right about the wording. Rule (1) says "where its trigger fired, with form and magnitude
fixed by a cited source or by calibration-role data". "Where its trigger fired" means the (hypothesis, projectile),
here H1-12C (A-11 (6) wording at l.1065-1067: "corrections only for the fired (hypothesis, projectile)"). It does not
mean the diagnosed model component. A correction of the 12C α/p split need not act on the (0,0) row. The A-15 (1)
diagnosis is information, not an admissibility condition. Rejecting C1 because it "does not address the central
channel" adds a criterion the rule does not contain.

**There is a criterion inside the rule that reaches nearly the same result for a different reason.** A-12 applied R2 as
"the correction as applied in this model must be authorised by the source text". It rejected:
- the "ΔA = 1 charge split by Z_P/A_P" as "NOT source-authorised" (l.1139 (0)(b));
- the "book the below share as non-mass-changing" form because the source sentence "does not state" it (same line);
- a 16O factor on carbon derived from hydrogen-target rows as "uncited (R2)" (l.1195).

None of these lacked a cited ingredient. Each was rejected because the step from the source to the model value was not
in the source. So the operative test is: **after adoption, is the corrected value of the fired observable fixed by the
source, or by choices the source does not make?**

**What "adopting NUCFRG3 coalescence" would require.** This is the public-record form: inclusive, averaged over impact
parameter, σ_A from the proton cross section and nucleon multiplicities through a momentum-space radius p0 (de Wet 2017
p. 9, quoted at record l.51-56). IonMC's ion model is an exclusive event generator: per-channel partitions with exact
Z/A conservation (`ion_partition.py:346-374`, `:396-429`), and kinematics from `ion_events.py`. Adoption needs:
- (a) **The σ_p input.** Either NUCFRG3's own nucleon yields, which IonMC does not compute (NUCFRG3's abrasion differs
  from the TP-3533 transcription), or IonMC's table yields. IonMC's yields include the H1-implicated 3.9 beam-velocity
  protons per 12C + O reaction and no target participants. The source makes neither choice for IonMC, and the choice
  sets σ_α (coalescence goes as σ_p^A, so it is strongly non-linear).
- (b) **Which nucleons coalesce.** All free nucleons of every channel candidate, only abraded ones, only the (0,0) row,
  projectile side only? NUCFRG3 averages over b and separates projectile and target contributions. That fixes an
  inclusive total, not an assignment to channels.
- (c) **An exclusive realisation.** Turning an inclusive σ_A into per-channel partition candidates that conserve Z and A
  (which candidates lose 2p + 2n to an α, with what weights) has many solutions. The windowed D1 depends on which
  channels gain α, because channel kinematics differ (`ion_events.py:6-11`).
- (d) **Kinematics.** These are not a new choice if the existing 0047 §4 light-piece kinematics are kept. That is an
  implementation choice already in the model, not an R2 matter. So kinematics are not an admissibility criterion.
  (Coalescence itself sets p_A = A·p_p, which the existing Goldhaber-of-mass-a rule does not reproduce. That is a caveat,
  not a ground.)

Steps (a)-(c) are unavoidable and uncited, and each sets the corrected D1 value. Under the A-12 reading, that is exactly
what R2 forbids: the form applied in the model, and hence the magnitude of the correction, would not be "fixed by a cited
source". **C1 is therefore inadmissible on the public record, but the ground is "transfer from an inclusive source to
the exclusive event partition requires uncited choices that set the fired observable". It is not "no central-channel
rule".** This ground does not depend on the unseen p0 values. It falls only if the NIM A full text prints an exclusive,
per-channel prescription that settles (a)-(c), which contradicts de Wet's description. That residual must be stated.

## 2. Is "outside the source's tested energy domain" an inadmissibility reason in A-12, or a caveat?

**It depends, and the precedents fix the line.**
- **Inadmissibility when the source fixes no value there.** A-12 addendum 1 (3), l.1193: "No source-backed form exists
  above 250 MeV (extending 0041 is out of scope, A-11 (4)/(9) Q5)". The 0041 model has no values above 250 MeV. Also
  when the source itself disclaims transfer: de Wet's "not clear … below 100 MeV/A" (C1b), and Nagamiya's "yield ratio …
  strongly depends on … beam energy" (C4). In these cases the source does not fix the magnitude at 95 MeV/u.
- **Caveat when the source's form gives a definite value there.** The frozen QUAL-7 algorithm applies energy-independent
  factors "at every grid node (extrapolation beyond the data energies is declared)" (0047 §3, l.140-160). A-12 (4)/A-13
  carry K2's out-of-domain use at C 350 as a reported "domain extrapolation" (A-13 (17)), not as inadmissibility.
- **For C1:** if NUCFRG3 prints energy-independent p0 constants with no stated domain limit, using them at 95 MeV/u is a
  caveat, not a ground. Whether it states a domain is UNVERIFIED. Record reason (c) for C1 (l.76-77) must be demoted to a
  caveat. The domain grounds stay valid for C1b, C4 and C2 only where the source disclaims or the parameter is physically
  inapplicable. For example, a fireball Θ_C = 110 MeV at 95 MeV/u exceeds the c.m. kinetic energy available per nucleon
  (≈ 23 MeV): physical inapplicability, not mere extrapolation.

## 3. If C1 were admissible: what A-14 (4) requires

- **Adoption before campaign 3 is not mandatory.** A-14 (4), l.1675-1677: "must either adopt it before any fresh-case
  transport (disposition `model_changed`) or record, before any fresh-case transport, why it is deferred to a later
  campaign with fresh cases; deferral for schedule reasons alone is not admissible". `model_changed` keeps the A-13 hold
  in force and forces B1-R (l.1678-1680).
- **Minimal implementation.**
  - A coalescence step in `ion_partition.py` over a pre-declared nucleon set (a)-(c), Z/A conserving.
  - A table rebuild with a new id. The QUAL-7 and K factors are untouched, because coalescence does not change Z_F; the
    groups are bitwise but the arrays are rebuilt. K would be rebuilt with the same factors.
  - The PY-REF physics-transition route, the warp-cpu partition arrays, and B1-R.
  - A-13 re-registered for the new base (the B/K pair as registered no longer exists).
- **Held-out discriminator, frozen first.** α/p above T_mid in each paper's acceptance, using the A-14 d-rule, on
  De Napoli 2012 or FAZIA 2026 (12C + C, 62 MeV/u) and Divay 2017 (12C + O, "same-technique"). Acquire them as
  `evaluation` and transcribe with two readers before any corrected value. Add the C/N continuity DEFECT gate.
- **"No held-out α/p data except the fired and reserved sets" is NOT a valid reason: it is false.** Unseen, unassigned
  independent sets exist (record C7/C8: De Napoli, FAZIA, IMP, Divay). Valid non-schedule reasons would be:
  - (i) the uncited choices (a)-(c) must themselves be frozen and justified by a separate amendment. This reason makes
    C1 inadmissible rather than deferred, so it is §1's ground, not a deferral.
  - (ii) adoption replaces the base table under the pre-registered A-13 B/K comparison, which was registered before H1
    was graded. Running a different base would turn a pre-registered test into a post-hoc one. This is a design-integrity
    reason and arguably non-schedule, but it is the weakest and must not stand alone.

## 4. Is "R2 fails for every candidate" (A-15 (2)) supportable now?

**Not as worded.** The committed record is internally inconsistent:
- C1's own row says "Admissibility: UNDETERMINED, leaning inadmissible" (l.72);
- §2/§3 say inadmissible (l.477-480, l.541-545);
- the §3 C1 ground is the central-channel criterion Codex rejects;
- reason (c) is a domain caveat presented as a ground.

The statement becomes supportable if C1's ground is restated as the transfer ground of §1, with the residual stated.
That is the branch I recommend: **inadmissible on the public record**, because the ground does not depend on the unseen
magnitude. The A-15 text should still distinguish "inadmissible (public record)" from "unsettled".

### Replacement wording

**Branch I (recommended): inadmissible on the public record.**

A-15 (2), replace the last sentence of the first paragraph:
"No admissible form: R3 holds for every candidate. R2 fails for every candidate on the public record. For NUCFRG3 (C1)
the printed p0 values are not verified (closed access), and its inadmissibility does not rest on them. Its coalescence
is inclusive and averaged over impact parameter (de Wet 2017, p. 9), so applying it to the exclusive event partitions
of this model needs three choices the source does not make: the nucleon-yield input, which channels' nucleons
coalesce, and the Z/A-conserving exclusive realisation. Each of them sets the corrected D1 value, so the corrected value
would not be fixed by the cited source (R2 as applied in A-12 (0)(b) and A-12 addendum 1 (4)). Residual: only an
exclusive, per-channel prescription in the full text would remove this ground."

A-15 (2), in the "Inadmissible (R2)" list, replace "NUCFRG3 (Adamczyk 2012; inclusive, no central-channel rule)" with:
"NUCFRG3 (Adamczyk 2012; inclusive source, uncited transfer to the exclusive partition; p0 unverified, not a ground)".

A-15 (6), replace the "Structural reason" sentence:
"Ground: no cited source or `calibration`-role data fixes a correction of the 12C α/p split as it would act in this
exclusive event model at 95 MeV/u. Every cited light-ion form is inclusive, or needs an excitation energy, a participant
mapping or a nucleon-source density that the source does not supply (search record §3). Energy-domain extrapolation is
recorded as a caveat where the source fixes a value, and as a ground only where the source gives no value or disclaims
transfer (A-12 addendum 1 (3) precedent)."
Keep "Context only, not a ground: …" and the 0048/schedule sentence.

Record edits, same commit, re-pinned sha in A-15 (2) and the writer:
- C1 row l.72: "UNDETERMINED, leaning inadmissible" → "INADMISSIBLE on the public record (transfer ground; magnitude
  unverified and not relied on)".
- Demote reason (c) to "Caveat (not a ground): …".
- Rewrite §3 C1 (l.541-545) with the Branch I sentence.
- Check C2's ground the same way: rest it on inclusive transfer plus the physical inapplicability of Θ_C at 95 MeV/u,
  not on "fitted at ~1 GeV/n" alone.

**Branch A: admissible (only if a full text shows a per-channel prescription and printed magnitudes).**

A-15 (2):
"Admissible form identified: NUCFRG3 coalescence (C1), form and magnitude from NIM A 678 (2012) 21 [section/equation,
table]; R3 holds. All other candidates are inadmissible (R2), as recorded."

A-15 (6):
"(6) **Admissible form deferred to a later campaign with fresh cases (A-14 (4)).** Non-schedule reason: adoption
replaces the base table of the pre-registered A-13 B/K comparison (registered before H1 was graded), which would convert
it into an unregistered test; the adoption amendment freezes its held-out discriminator (De Napoli 2012 or FAZIA 2026;
Divay 2017, "same-technique"; `evaluation`, two-reader, before any corrected value) and its own fresh cases. Schedule
and decision 0048 are not grounds."
Then the disposition stays `no_model_change`, but H1-12C reads "FIRED; admissible correction deferred", not
"uncorrected without an admissible form". The H1_CAVEAT and limitation 26 must say so, and the reviewers must accept the
design-integrity reason as non-schedule. I judge that reason defensible but contestable.

**Branch U: unsettled pending a reference request for the NIM A full text.**

A-15 (2):
"Unsettled: NUCFRG3 (C1). Its admissibility depends on the closed-access full text (reference request
<IR id>/<date>). Every other candidate is inadmissible (R2); R3 holds."

Consequence under A-14 (4): condition (i) requires "the R2/R3 reason each candidate is inadmissible" (l.1669-1670). An
unsettled candidate does not meet (i), so `no_model_change` cannot be recorded and the A-13 hold stays in force until
the text is obtained. Only choose this branch if the transfer ground of §1 is rejected by the reviewers.

## Ruling
- The central-channel/kinematics wording is not a rule criterion. Codex's objection to the wording is correct.
- C1 is still inadmissible under R2 as A-12 applied it, on a different, magnitude-independent ground: the inclusive form
  needs uncited transfer choices (a)-(c) that set D1.
- An energy-domain extrapolation is a ground only where the source gives no value or disclaims transfer (A-12 addendum 1
  (3)); otherwise it is a caveat.
- Recommended: Branch I, with the record and A-15 (2)/(6) edits above.
