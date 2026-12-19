# V3-009 S1 verification record (2026-11-30)

Scope: the P-rows of `validation/plans/v3-009-acceptance.md` (section D) and the calibration decision of decision
0047 section 3, fixed before any sample is drawn. Sources are cited from the orchestrator research notes of
2026-11-30 (not committed): `s1-sources-A.md`, `s1-sources-B.md`, `s1-acquisitions.md`, `s2-charge-radii.md`,
`literature-check.md`. No table is stored in Git; the materialized sources are in the ignored reference cache,
addressed by the sha256 below. This record is a verification record of a software experiment, not a clinical claim.

## 1. P-row outcomes

| Row | Outcome | Consequence |
|---|---|---|
| P-TRIP | VERIFIED at the primary TPs (TP-3621, TP-1999-209726): every constant of decision 0047 section 2 matches. Discrepancies recorded, no formula amended (they are TP text): (i) X_m and R_c belong to TP-1999-209726 (light systems), not TP-3621, and TP-3621 fixes T1 = 40; (ii) the proton rule differs between the TPs (TP-3621 D = 2.05; TP-1999 D = 1.85 + 0.16/(1 + exp((500 - E)/200)), T1 = 23): primary-proton transport keeps the decision 0041 tables (unchanged); the Z = 1 omitted-interaction ESTIMATE of row SR-1 (not an error bound) uses the TP-1999 p + X rule (eq. (10), T1 = 23, D = 1.85 + 0.16/(1 + exp((500 - E)/200)); S1 fix 2, the decision 0047 A-1 convention; TP-3621 D = 2.05 superseded) for p, TP-1999 eq. (11) for d and max(deuteron rule, 3He rule of eq. (12)) for t, and the 0041 tables are not used for it; (iii) neither TP names the source of r_rms; (iv) the triton has no TP-1999 rule (the SR-1 estimate takes max(deuteron rule, 3He rule of eq. (12)), ENG, conservative). | Formulas frozen as read. Unit wording of E_cm differs between the TPs (MeV vs A MeV) and is a source inconsistency. R_c = 1 for unlisted pairs and the application of X_m to charged projectiles are not stated in the TP (UNVERIFIABLE; carried as construction assumptions of S2, recorded as limitations). |
| P-RAD (new sub-row of P-TRIP) | r_i = 1.29 r_rms; r_rms from the IAEA NDS nuclear charge radii CSV (Angeli and Marinova 2013 + updates), role construction. The table holds 19 of the 22 needed nuclides; 11C, 13N and 15O are absent. | Substitution rule "r_rms of the nearest measured isobar of the same element (12C, 14N, 16O)" (ENG, limitation). Proton radius: CODATA 2018 0.8414(19) fm (NIST allascii_2018.txt; the table's older 0.8783 fm is NOT used). Deuteron: CODATA 2018 2.12799(74) fm. Every other nuclide: the table's own value with its uncertainty, transcribed by S2. The triton sigma_R of the SR-1 omitted-interaction estimate (not an error bound) is max(deuteron rule, 3He rule of TP-1999 eq. (12)) (ENG, limitation); it is never used for transport (tritons are EM-only). Updated 2026-11-30 (S2c stage 1): measured radii now 23 nuclides, including 8Li, 9Li, 11Be and 14C (IAEA CSV rows). The generic rule (nearest measured, non-preliminary isotope of the same element, ties to the heavier; ENG) replaces "nearest isobar"; ten nuclides use it (see `species-support.json`, `radius_substituted`: 12Be, 12B, 13B, 10C, 11C, 12N, 13N, 13O, 14O, 15O). Preliminary CSV values are excluded. |
| P-GOLD | (S1 fix 1, 2026-11-30, before any sample; Codex REVIEW-b93a6315) Primary source: FRAGM, arXiv:2501.14354 Table 1 (12C at 300 MeV/u; role construction, acquisition 211e6ac1b4c34d35a848150294f49f0b): sigma_par 10B 133 +/- 6, 11B 100 +/- 7, 9Be 137 +/- 8, 7Be 168 +/- 6 MeV/c. The Goldhaber form sigma^2 = sigma0^2 A_F (12 - A_F)/11 gives sigma0,i = 98.6 +/- 4.4, 100.0 +/- 7.0, 87.4 +/- 5.1, 94.2 +/- 3.4 MeV/c; inverse-variance weighted mean 94.6 +/- 2.2 MeV/c, chi^2 = 3.4 for 3 degrees of freedom. Cross-check: the experimental systematics 90 MeV/c (Greiner PRL 35 (1975) 152; Viyogi PRL 42 (1979) 33, as quoted by arXiv:nucl-ex/0203010, secondary). Goldhaber's own Fermi-gas estimate 112-116 MeV/c is NOT used. | sigma0 = 94.6 +/- 2.2 MeV/c frozen as the construction constant (decision 0047 section 5). Limitation: measured for 12C at 300 MeV/u and applied to 4He, 16O and every energy. The FRAGM widths are construction data, so they are no longer an independent check of row EVT-2. |
| P-MORR | Shift of -8 MeV/c per removed nucleon: UNVERIFIABLE (coefficient and sign not readable; only a qualitative linear decrease is verified). Width (150^2/3) dA verified (secondary, arXiv:1111.1862) and consistent with the Goldhaber form at small dA. | Else-branch: parallel shift = 0, limitation recorded. Only the Goldhaber form is sampled. Updated 2026-11-30 (S2c stage 1): the shift is no longer 0; amendment A-3 determines it by the four-momentum closure, with the -8 MeV/c per removed nucleon only a report-only comparison (EVT-4). |
| P-VANB | Value + citation (secondary, arXiv:nucl-ex/0702050): sigma_D = 190-220 MeV/c for 16O at 92.5 and 117.5 MeV/u (Van Bibber PRL 43 (1979) 840). | sigma_D = 200 MeV/c frozen as a construction constant. Limitation: verified only near 100 MeV/u; the source notes an energy dependence; not verified at 200-430 MeV/u. |
| P-SIHV | Secondary only (Geant4 v10.7.4 G4IonsSihverCrossSection, r0 = 1.36 fm, b0 form as coded); primary PRC 47 1225 not read. Proton-nucleus variant and Sihver partials: UNVERIFIABLE. | Report-only Sihver row stays PRESENT, labelled "secondary-verified (Geant4 code), primary not read". Not used for construction; route (b) of decision 0047 section 3 is closed. |
| P-PART | NUCFRG2 TP-3533 partition rule VERIFIED at the primary: one nucleon removed per 10 MeV excitation, helium maximised first, other light isotopes in order of decreasing binding energy, p/n from charge and mass conservation. The TP states that its 12C light-fragment isotopic distributions are "improperly distributed". | Construction route (a) CHOSEN (decision 0047 section 3). The TP statement is the reason the calibration path matters. |
| P-WIDE | No published two-component parametrisation at 200-430 MeV/u is readable (Dudouet 2013 at 95 MeV/u gives a Gaussian + exponential form; role exploratory). | The wide Z = 1 component is ABSENT (limitation). Light-fragment angular widths come from the Goldhaber + Van Bibber transverse width only. |
| P-DATA | Per projectile, see section 3. | Tolerance set fixed per projectile before any sample: 4He calibrated, 12C calibrated, 16O uncalibrated. |

## 2. Acquisitions (reference-data role, code_sha 7ecce78a, 2026-11-30)

Licence basis in one phrase: NTRS = API field copyright.determinationType "GOV_PUBLIC_USE_PERMITTED" (a textual
public-domain statement was not read); arXiv = arXiv open access (copyright with the authors/journal); EXFOR = IAEA
NDS open compilation (terms page not read); IAEA radii CSV = IAEA NDS open download (terms not read).

| role | item | sha256 | bytes | acquisition_id |
|---|---|---|---|---|
| construction | Tripathi TP-3621 (1997), NTRS 19970011098; NTRS API field | 870b7012c754b4155cce8e3e284c80838bd4fa7a65394b66619351a85c9e88a4 | 627072 | 5087f0aa4b96411aa48721b1a8ab4c76 |
| construction | Tripathi TP-1999-209726 (light systems), NTRS 20000004258; NTRS API field | 033c6414848609e3717e50a83714c9175c3893cf9699f4423dc87757924582a8 | 520218 | 69895898147447488dc88bdff5a0d55a |
| construction | NUCFRG2 TP-3533 (1995), NTRS 19960003438, partition rule; NTRS API field | b92c992112ee72f9ad41ca3a2a89b6527bd9fc55d00ab6ad92ba61af95d99e49 | 615422 | 9872a9c34ea54e14a7c45616260e46c3 |
| calibration | Toshito 2007 (PRC 75 054606), arXiv:nucl-ex/0703043; arXiv open | 6433902a4b4f5fd11b2f952203200b570f15638646cb120b497a80d6ee375ded | 829158 | cdd709bf202a41728621331e0159b37a |
| calibration | EXFOR O1044 Golovchenko 2002 (PRC 66 014609); EXFOR open | 7e94d5a449e7eaebdfefdb355b2be3bbffef0c6490ee5e551eeb1e86671bf373 | 12150 | 7578a58ff6cd4c87a78be7c7e03a6eb4 |
| calibration | EXFOR O2435 Horst 2017 (PRC 96 024624), 4He + 12C; EXFOR open | bc6580e87fa7ad2a5e218009f6b390c4724f2d4aa611ee49ff8d2f820d33c501 | 7209 | 494b13c5d229435ca012ea03bee93b21 |
| calibration | EXFOR O2441 Horst 2019 (PRC 99 014603), 4He on C/H/Si/O; EXFOR open | 44b31396da342eb5c3575c106fd1604c2dd7338327706e24d33caf037be62b06 | 28836 | 1191f91b24f64bbcbb7a2637906375ee |
| construction | arXiv:nucl-ex/0203010 (Goldhaber form, sigma0 systematics); arXiv open | 121be7026757ae0cf864d2ca94860e1e5142a53515488d985ca0ba531ae969c9 | 149244 | 9ff6663d029e4e50b49f2a6a8fa7a763 |
| construction | arXiv:1111.1862 (Morrissey width); arXiv open | 6229c051b7ab7b40ed75542152983c8232c74f41193e106ea8693d8fa4eeb440 | 502482 | f648b2ac062c4f1da4a2a79ebff00e84 |
| construction | arXiv:nucl-ex/0702050 (Van Bibber transverse form, sigma_D); arXiv open | 69315775f78ccb7e350d2fe41c2991ec31ddbb104903d88a49f2ee39827ea019 | 972458 | 627e9be5e4924cdb81b6718f252f3b81 |
| construction | arXiv:2501.14354 (12C 300 MeV/u fragment widths, FRAGM); arXiv open | cb2356408643f31417d8c2a1a6548eba15c47b7d78fc02b1898067eef78edfe4 | 12480461 | 211e6ac1b4c34d35a848150294f49f0b |
| exploratory | Dudouet 2013 (PRC 88 024606), arXiv:1306.0378, 95 MeV/u; arXiv open | a35073d46fc75ad86625762d0a1f6295df6b5a5ec3d33df8dfa43748ecfcc629 | 2507403 | 8d231400cb694a10b4f28c92d8069310 |
| construction | IAEA NDS nuclear charge radii CSV (Angeli and Marinova 2013 + updates; P-RAD); IAEA NDS open | 683d028dae93235376ddf7a345f736561ee7c0dba070091912c034bdf740eee6 | 28869 | 56c49d70ff304835b6196b5d9e169b29 |

Already pinned by decision 0041 (reuse, no new acquisition): AME2020 mass_1.mas20.txt sha256
e8599c6d7f724fac91934e59f1b9de8fb8f63e820f4b39456b790665ed2a3307 (acquisition e92c13e7..., 2026-10-07).

## 3. Per-projectile calibration decision (P-DATA, D2 switch)

| Projectile | Verified thin-target data | Decision |
|---|---|---|
| 12C | Toshito 2007 (water, 200-400 MeV/u, total charge-changing + partial by dZ; Tables I-IV); EXFOR O1044 (12C on water/C/CH2, about 110-250 MeV/u, total + partial by element) | Calibrated tolerance set |
| 4He | EXFOR O2435 (Horst 2017, 4He + 12C, TCC and mass-changing); EXFOR O2441 (Horst 2019, C/H/Si/O targets, TCC and mass-changing) | Calibrated tolerance set |
| 16O | None. `grep -c -E '8-O|O-16'` on EXFOR O1044 (sha256 7e94d5a4...) returns 0: its REACTION lines hold only 6-C-12 projectile rows. The notes found no other readable 16O data set. | UNCALIBRATED tolerance set (wider tolerances of plan section B.4) |

## 4. Unreadable primaries (recorded UNVERIFIABLE, not acquired)

Goldhaber 1974 (PLB 53 306), Greiner 1975, Viyogi 1979, Morrissey 1989, Van Bibber 1979 (all read only as quoted by
the secondary sources above), Sihver 1993, Kox 1987 (and Kox's tabulated c(E); Geant4's B_c as coded lacks the 1.44
MeV fm factor, primary definition unread), Zeitlin 2007/2011, Webber 1990, Schall 1996, Haettner 2013, Matsufuji 2005,
TP-3656 (neutron model); the EXFOR terms page and the AMDC index (HTTP 403); AME2020 terms of use; the choice between
rct2 and rct2_1 files. Goldhaber-formula alternatives (pF = 118 or 95 MeV/c in other studies) are context only.

## 5. QUAL-6 outcome (S2b)

Records (committed with S2b, never re-graded): `qual6-attempt-1.json` and `qual6-attempt-2.json` in this directory;
they hold the per-point values for the 12 frozen printed TP-3533 Table 3 values. Source of this section: the S2b
diagnostic records and the scratchpad notes of 2026-11-30.

| Attempt | Unbound-fraction rule | Points within 10 % | Verdict |
|---|---|---|---|
| 1 | engineering rule not in the TP: shift the unbound fraction to A_F - 1 before the charge split (piled cross section onto A = 7) | 5 of 12 | FAIL |
| 2 | TP-consistent: Rudstam split first, then A = 9 / 2.6 and A = 7 x 1.25, then the unbound fractions reassigned to their particle-decay products | 4 of 12 | FAIL |

Diagnostic pattern (12C + C 250 MeV/u). 11B matches (57.3 vs printed 56.3 mb), but 11C is 10.6 vs printed 56.2 mb,
because the printed single-nucleon-removal charge split is about 50/50 while the transcribed Rudstam formula (eq. 30)
gives 11C : 11B of about 0.18, although it reproduces the printed 10B : 10Be : 10C ratios at dA = 2. The printed
sigma(dA) falls with dA (about 113, 61, ..., 32 mb at dA = 5) while the transcription gives a nearly flat 68, 67, 67,
64, 60, 53 mb, and the surface-energy ambiguities change nothing material. The TP-3533 implementation therefore used
rules the report does not state, and fitting them to the printed outputs is forbidden.

Amendment: plan v3-009 Status "2026-11-30 (S2b, QUAL-6 outcome and amendment A-2)" and decision 0047 Amendments A-2.
The construction is "NUCFRG2-type (transcribed, not reproduced)"; the 16O fragment rows carry the flag "construction
not source-reproduced".

### 5.1 S2b fix 1 (2026-11-30, before any sample; Codex REVIEW-acb79aee)

Attempts 1 and 2 averaged the excitation energy of eq. (23) before the nonlinear binning, whereas TP-3533 p.5 averages
the cross sections of two dA(b) curves (E_x = E'_x and E_x = 0, probability 1/2 each): they evaluated a mis-transcribed
model. Attempt 1 is preserved, not reproducible from committed code and excluded from the causal argument; attempt 2
is superseded (mean-E_x treatment).

| Attempt | Evaluation | Points within 10 % | Verdict |
|---|---|---|---|
| 3 (`qual6-attempt-3.json`, reproducible by `tests/ionmc/test_v3_009_ion_partition.py::test_qual6_attempt3_record_reproducible`) | branch-wise dA(b), N_R over every fragment incl. light pieces | 3 of 12 (12C Z = 5 at 403 and 418 MeV/u; 16O Z = 7 at 441 MeV/u) | FAIL |

Relative differences in the frozen case order: -0.775, -0.171, -0.162, -0.139, +0.014, -0.366, +0.015, -0.692, +0.073,
-0.139, -0.149, -0.316. 12C + C 250 MeV/u: sigma(dA = 1...6) = 81.1, 50.8, 37.9, 31.6, 28.5, 26.9 mb; 11C = 12.6 vs
printed 56.2 mb and 11B = 68.4 vs printed 56.3 mb, so the printed near-equal dA = 1 charge split is still not
produced by the transcribed Rudstam formula (which reproduces the printed dA = 2 isotope ratios); N_R = 1.019 [superseded by S2b fix 2]. The
conclusion is unchanged: "NUCFRG2-type (transcribed, not reproduced)" (decision 0047 A-2 with its S2b fix 1 paragraph).

(S2b fix 2, 2026-11-30, Codex REVIEW-1c490fb0) N_R is now computed with the model's absorption cross section sigma_abs
= Tripathi sigma_R and the denominator Sum A_j sigma_j over EVERY inclusive fragment yield (light pieces, dropped
shares as single nucleons, branch-mixture weighted): 12C + C 250 MeV/u sigma_abs = 858.96 mb, Sum A_j sigma_j = 4293.7
mb, N_R = 2.4006 (the earlier N_R = 1.019 with a retained-yield sigma_abs of 357.3 mb is superseded); 16O + C 441
MeV/u sigma_abs = 994.48 mb, N_R = 1.897. N_R > 1 because the TP drops the central full-disintegration region for r_P
>= r_T; N_R is diagnostic, not applied. The light-particle partitions are branch-specific mixtures (up to four
candidates per channel, weights by branch sigma share). None of the 12 QUAL-6 values changed (3 of 12, FAIL). The
attempt-3 record carries the module and ion_xs hashes, the clean commit and src/ionmc tree named in the record itself (`computed_at_head`, `src_ionmc_tree`, verified by the reproducibility test; the record is regenerated at a clean commit whenever ion_xs.py or ion_partition.py change — S2b fix 3b at 41b3797b, S2c stage 1 at b0fa134f; the first binding statement naming 3e4c9016 was wrong and is superseded) and the gate wording "every one of
the 12 values within 10 %", and every diagnostic is reproduced by the committed test.

## 6. QUAL-7 input provenance: Toshito 2007 transcription check (S2c stage 2, 2026-11-30)

`src/ionmc/nuclear/data/toshito_2007_table3.json` (Table III of Toshito et al., PRC 75 (2007) 054606, partial
charge-changing cross sections of 12C in water, ΔZ = 1–3; the paper does not present ΔZ = 4, 5) was transcribed by the
S2c worker and independently re-read from 200 dpi renders of the cached arXiv PDF by a second agent on 2026-11-30:
all 11 entries (9 "our measurements" rows and 2 Ref. [5] rows; 44 numbers incl. energies, ranges, cross sections,
uncertainties; units MeV/nucleon and mb; ΔZ labels; water target) AGREE. The JSON now names PDF page 15 (page 14 holds Tables I and II) and records
this second check; it holds Table III only (Table I totals are not used by the frozen calibration). The JSON file itself
is NOT hashed into the table sidecar. The sidecar binds (i) in `sources` the nine registered datasets (sha256, version,
role), among them the Toshito PDF `toshito-2007-arxiv`, and (ii) in `calibration` the derived quantities per projectile:
status, reason, factors by ΔZ and element, the groups (factor, number of points), every data point used (value,
uncertainty, energy, source label, uncalibrated and calibrated model values, residual, tolerance), the Q range per
element, `e_lo_mev_u` and the A-4 ramp text. Any change of the transcription that alters a used value therefore changes
the table id through the `calibration` block. Not a clinical claim.


## 7. S3a execution records (2026-11-30)

| Record | Row | Verdict |
|---|---|---|
| `evt5-attempt-1.json` | EVT-5 (12C → 11B + p, 300 MeV/u, O, 2e4 events) | (a), (b), (d) PASS; (c) width ratio 0.9424 FAIL against 5 % (gating FAIL stands, A-5 revised) |
| `evt4-cons6-record.json` | EVT-4 (report-only closure shift) | recorded; the first S3a values were lab-frame shifts (an error); the corrected projectile-frame values are those of S3a fix 1 (plan EVT-4 note) |
| `evt4-cons6-record.json` | CONS-6 (four-momentum closure) | PASS in every event; `partition_failure` 0; redraw rates 0 on C/N/O/P/Ca, on H 4He 0.017, 12C 0.110, 16O 0.193; no-recoil control fails as required |
| `evt6-attempt-1.json` | EVT-6 (held-out Greiner 2.1 GeV/u widths) | FAIL, 1 of 4 within tolerance (3 required), all within 25 %; preserved, never re-graded |

Amendments: decision 0047 A-3 (closure), A-5 and A-5 revised (EVT-5(c) and EVT-6 FAILs stand; integration needs an
operator authorization of the retained failures, V3-008 I3 precedent), limitations 12 and 13.

### 7.1 All S3a records after A-6 (S3a fix 2, 2026-11-30)

| Model | Record | Row | Verdict | Reproducibility / binding |
|---|---|---|---|---|
| A-3 (superseded) | `evt5-attempt-1.json` | EVT-5 | (a), (b), (d) PASS; (c) FAIL 0.9424 | kept; tagged `superseded_by_amendment` A-6, `reproducible_at_commit` 7f0f42e4; reproducibility test removed |
| A-3 (superseded) | `evt6-attempt-1.json` | EVT-6 | FAIL, 1 of 4 | kept; tagged `superseded_by_amendment` A-6, `reproducible_at_commit` 7f0f42e4; reproducibility test removed |
| A-6 | `evt5prime-attempt-1.json` | EVT-5′ | PASS (a)-(d); width ratio 1.0000000000000002 | reproduced by the committed test |
| A-6 | `evt7-attempt-1.json` | EVT-7 | PASS; sigma0,eff 94.26 / 94.27 MeV/c vs 93.5 +/- 7.9 / 97.4 +/- 8.0 | reproduced by the committed test |
| A-6 | `evt4-cons6-record.json` (regenerated) | CONS-6 / EVT-4 | CONS-6 PASS (partition_failure 0); EVT-4 report-only (light-piece shifts -27.6 to -65.8 MeV/c per removed nucleon) | reproduced by the committed test |

Under the A-6 integration rule the A-3 FAILs are retained as records of the superseded closure; no waiver is needed
(decision 0047 A-6 outcome paragraph).

### 7.2 Records regenerated under A-7 (2026-12-08)

`evt5prime-attempt-1.json`, `evt7-attempt-1.json`, `evt4-cons6-record.json` and `species-support.json` were regenerated
at the clean commit abeb50a3 by their committed generators after amendment A-7 (i)/(ii) changed `ion_build.py`,
`ion_events.py`, `ion_tables.py`, `tally.py` and the stopping tables (decision 0047, A-7). The synthetic fixture table is
now built by builder-5 (1000 MeV/u grids, exact end points, partition-feasibility exclusion), which moves the EVT-4
closure-shift means and the CONS-6 redraw rates; `species-support.json` changed in the last floating-point digit only.
`qual6-attempt-3.json` (bound to `ion_partition.py` / `ion_xs.py`) reproduces unchanged. The campaign-1 evidence
(`seal-manifest.json`, summaries, TOPAS and grading records) is untouched and verified through the A-7(i)
verification-only path. Not a clinical claim.

### 7.3 Cap probe and A-7 freeze (2026-12-09)

[2026-12-09, A-7 FREEZE (cap probe complete; decision 0047 (iii))] Probe record `cap-probe.json` (commit f97fcb02, sha256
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

### 7.4 Campaign-2 rehearsal and re-binding rounds 4 to 7 (2026-12-14)

Campaign-2 rehearsal (diagnostic, NON-EVIDENCE): 67 signed host runs at the clean evidence SHA e0255247 (66 shards of
the 33 rehearsal units plus PROF-1), all exit 0, empty stderr; the 67 seeds were bound by `ledger-bind --rehearsal`
(ledger commit c01c66ec) and `manifest --rehearsal` sealed (evidence_sha e0255247, seal_sha c01c66ec, plan_blob
a3db7e25, decision_blob 9f2daac1, table d882c587, 166 digests, ledger sha256 8f017089...). The campaign-1 rehearsal
artifacts under `validation/generated/` made `discover` refuse ambiguous names, so the 67 run directories were passed
with `--generated` from the ignored `.ionmc-cache/v3009-reh2-generated/`.

CONS-5 outcome: `within_bounds` True for all 31 nuclear units; every hard counter (`queue_overflow`,
`genealogy_overflow`, `generation_cap_overflow`, `fragment_above_domain`, `partition_failure`, `fragment_untabulated`)
is 0 in every unit; TD-FULL-N C/O are nuclear-off; report-only `partition_lambda_fallback` counts are nonzero only for
att-O 1, buildz-O 3, case10 1, case18 2, case3 1, case6 1, case7 1, case9 2, dist-C 1. No violation, no STOP.

Projection (log `20261214T111255Z-reh2-project`): 15.32 h of LV host time without the BUILD-Z / TD-FULL-N / THIN
controls and 17.48 h with them (cap 16 h), so the §B.6 order rule applies and the dated amendment of 2026-12-14 in the
plan budgets the remainder on measured host time (the campaign-1 rehearsal over-projected by about 40 %).

Re-binding round 4: the driver change of commit 0834562d (historical-driver loader at a deep temp path, identical-entry
rule for a link that adds no unit, per-unit CONS-5 table in `project`) changed the inputs digest; `capprobe-rebind
--from e0255247` at 0834562d appended the second link e0255247 -> 0834562d (0deec5be... -> c0ac131bb96851f6454967fbbd852760254668db6124bfb3295f899236ad77de; physics digests equal,
e64d27a5dbdd3b2448de2dd8303350d89f6c11463054ba345bb2597607717e53; core physics digest ab74985cd506c97d6e93ef98537a274a194a5d0fd6e1a1c7d3db169268ba80e5; no evidence unit added, removed or changed).
`A7_FROZEN_INPUTS_SHA256` = c0ac131bb96851f6454967fbbd852760254668db6124bfb3295f899236ad77de; `A7_FROZEN_REBIND_SHA256` = e4e00be14d5c3d41b2aa51720c59da2a45b91224f74857f9ffe1d11058f1b3d3. Not a clinical claim.

Re-binding round 5: the review of the round-4 commit (REVIEW-7a0d390a) found the re-binding comparison blind to
seeds, rows and k, the CONS-5 table not fail-closed and `added_entries` mis-counted; commit fdb6efd5 compares the full
entries, pins the blind units' (row, k, seed) (`CANONICAL_BLIND_SEEDS_*`, also gated at run time), makes the CONS-5
table fail closed and counts the added entries from the multiset difference. `capprobe-rebind --from 9017ad90` at
fdb6efd5 appended the third link 9017ad90 -> fdb6efd5 (c0ac131b... -> e3cc31c05e3422c09d10f6206fc2b7743c0202eb9b915631f51e2d3e37afc57f;
physics digests equal; no unit, seed or row changed). `A7_FROZEN_INPUTS_SHA256` =
e3cc31c05e3422c09d10f6206fc2b7743c0202eb9b915631f51e2d3e37afc57f; `A7_FROZEN_REBIND_SHA256` =
ab19189430940225ef8bcc163f260ab9994709aa111cb38e2b43137ae637303f. The round-4 constants never authorized a run. Not a clinical claim.

Re-binding round 6: the review of the round-5 commit (REVIEW-f2ba454e) required the complete seed maps pinned, the
stored links verified and a strict CONS-5 schema; commit 6ff96bfc pins all 58 evidence and 67 rehearsal
(unit, shard, r, k, seed) entries (`CANONICAL_SEED_MAPS_SHA256` = 0005ab81ba81fe20f47ebe6697fefc1a8d6c45f1a8b60d8b61b1765da6f53fa1),
enforced at run time and by every link; the chain record is schema 2 with `verified_links` (every stored link's
to-plan verified against the pinned maps by loading its driver; legacy `added_entries` annotated); `project` validates
the frozen CONS-5 schema. `capprobe-rebind --from 01677209` at 6ff96bfc appended the fourth link 01677209 -> 6ff96bfc
(e3cc31c0... -> db91c9eeece85ddb35a01aaa51c93ddcda2f40bb1b78eabab5633b2798f3c692; physics digests equal; no unit, seed or row
changed). `A7_FROZEN_INPUTS_SHA256` = db91c9eeece85ddb35a01aaa51c93ddcda2f40bb1b78eabab5633b2798f3c692;
`A7_FROZEN_REBIND_SHA256` = 060843bc60ad05a81bbe73d36466d5d0d9221718b1355b21c90f6305da06fd3f. The round-5 constants never authorized a
run. Not a clinical claim.

Re-binding round 7: the review of the round-6 commit (REVIEW-03b14c05) found the CONS-5 table fail-open for a float
history count and for nuclear-off units carrying counters; commit 4e62d5ed validates the history count against the
planned totals and treats nuclear-off counters as an error. `capprobe-rebind --from 76e6835e` at 4e62d5ed appended the
fifth link 76e6835e -> 4e62d5ed (db91c9ee... -> 12f87f20a1c01c30e4f3e1cc86aca4b1a812d2496de5284416c32d89e20cdbc9; physics digests
equal; no unit, seed or row changed). `A7_FROZEN_INPUTS_SHA256` = 12f87f20a1c01c30e4f3e1cc86aca4b1a812d2496de5284416c32d89e20cdbc9;
`A7_FROZEN_REBIND_SHA256` = 5beade49fd255748ca811f80b05414f9f777ab62cd8e4732f941f2c7e85fe31f. The round-6 constants never authorized a
run. Not a clinical claim.

### 7.5 Campaign-2 evidence sealed (2026-12-15)

Campaign-2 EVIDENCE: 58 signed host runs at the clean evidence SHA 7313726e (57 shards of the 33 units plus PROF-1;
RUN-20261214T154117Z-62e40e76 ... RUN-20261215T035017Z-913f2f8c), all exit 0, empty stderr, one host job at a time in
the §B.6 order of the 2026-12-14 plan amendment; the budgeted controls (TD-FULL-N, BUILD-Z, THIN control) all fit under
the 16 h cap on MEASURED time; total 41632 s = 11.56 h (the rehearsal projected 17.48 h). `ledger-bind` at 7313726e
(log `20261215T035321Z-ev2-ledger-bind`) bound the 58 seeds and wrote the 33 summaries (ledger commit 5b07a40f, T);
`manifest` at T (log `20261215T035711Z-ev2-manifest`) sealed: evidence_sha 7313726e, seal_sha 5b07a40f, plan_blob
1d897c8b, decision_blob 512fa064, table d882c587, 148 digests, ledger sha256 f0d22197... (seal commit 59d46ffe, U).
The seal replaced the campaign-1 `seal-manifest.json` and the 27 campaign-1 summaries in the tree; the campaign-1
records stay in history at de0c2a15 (seal manifest) / 14497245 (summaries) and remain bound by the input digests of
`grading/cons5.json` and `grading/thin-he.json`; campaign-1 TOPAS records bind to that sealed blob (round 8).

CONS-5 outcome (table printed by `project` at 59d46ffe, log `20261215T040318Z-ev2-project`, see the plan Status
entry of 2026-12-15): `within_bounds` True for all 31 nuclear units, every hard counter 0, TD-FULL-N C/O nuclear-off;
report-only `partition_lambda_fallback` counts nonzero in 21 units (largest att-O 57 of 4000, 1.4 %). The campaign-2
evidence is VALID under the 0047 §6 gate for every unit. Grading follows the S8b campaign-2 order of the plan
(`grading/cons5-c2.json`, `main-c2.json`, `heldout-c2.json`, `blind-c2.json`). Not a clinical claim.

Re-binding round 8 (2026-12-15, after the seal): commit 3e3082e6 (rehearsal-only `project`, campaign-1 TOPAS records bound
to the sealed campaign-1 manifest blob) changed the inputs digest; `capprobe-rebind --from 7313726e` at 3e3082e6 appended
the sixth link 7313726e -> 3e3082e6 (12f87f20... -> 773a0554a4543426d79713b460c0efff15c770b332d6a630c28b38affe0c02a5; physics digests equal; no
unit, seed or row changed). `A7_FROZEN_INPUTS_SHA256` = 773a0554a4543426d79713b460c0efff15c770b332d6a630c28b38affe0c02a5; `A7_FROZEN_REBIND_SHA256` =
dd2cb031570316d716eb653d80ff512726f635489e7a10a62e93831dbf09fe9e. The evidence stays bound to 7313726e. Not a clinical claim.

Campaign-2 TOPAS mechanics (2026-12-15, A-7(iv)): 37 blind / report-only / smoke bundles `v3009c2-*` generated and frozen in
`topas-frozen-bundles-c2.json` (digest d5757523d8ff5c209b2e99f6b7713f11f3f2d505dc5f968132ecb383eac684a3 after A-7(iv) correction 1 of 2026-12-15, which superseded df3a19253496...); records go to `topas-c2/`, grading to `grading/*-c2.json`;
the NEW row THIN-PV (projectile-velocity partial) is pre-registered next to the frozen, expectedly degenerate THIN-PA. No
campaign-2 TOPAS run yet. Not a clinical claim.

## 8. Evidence samples and TOPAS reference records (campaign 1: 2026-12-08; campaign 2: 2026-12-15)

Aggregates only (REG-4); no bundle, partial or array is stored in Git.

| Record | Content |
|---|---|
| `seed-ledger.json` | consumed seeds with host run ids and record digests: campaign-1 rows 1-12 (S7, 2026-12-07) and campaign-2 rows 21-34 (2026-12-15, 58 seeds consumed at 7313726e) |
| `seal-manifest.json` | CURRENT: the campaign-2 seal (2026-12-15): evidence_sha 7313726e, sealing head 5b07a40f, added by 59d46ffe, 148 digests. HISTORICAL: the campaign-1 (S7) seal, evidence_sha ecdd6b85, sealing head 14497245, added by de0c2a15, is the blob at de0c2a15 (bound there by the campaign-1 TOPAS records and grading records) |
| `summary-case1..13.json`, `summary-case16..21.json`, `summary-<control>-<ion>.json` | CURRENT: the 33 campaign-2 sealed ionmc summaries (main, held-out, THIN, blind 16-21, controls; 2026-12-15). HISTORICAL: the 27 campaign-1 summaries are the blobs at 14497245 (CONS-5 FAIL, graded in `grading/cons5.json`) |
| `topas-frozen-bundles.json` | frozen TOPAS bundle manifest (bundle-set digest) |
| `topas-evidence-runs.txt` | run list of the 52 TOPAS evidence parts |
| `topas/index.json`, `topas/runs/<REF>.json` | per-run bindings to the signed reference-runner records, bundles, seal and logs |
| `topas/case-1..13.json`, `topas/summary.json` | per-case TOPAS point values and part-to-part SEs (K = 4) |
| `topas/filter-consistency.json` | P-FILT criteria (a)–(e) |
| `grading/cons5.json` | S8b campaign 1: CONS-5 graded from the campaign-1 sealed counters (FAIL; 23 of 25 units with counters violate); input digests = campaign-1 blobs |
| `grading/thin-he.json` | S8b campaign 1: THIN-He graded (FAIL) |
| `topas-evidence-runs-c2.txt` | run list of the 37 campaign-2 TOPAS runs (PA smoke, blind 16-21 parts 0-3, report-only 11-13 parts 4-7; the PA smoke at 314e6981, the other 36 at 58c96901) |
| `topas-c2/index.json`, `topas-c2/runs/<REF>.json`, `topas-c2/pa-smoke.json` | campaign-2 bindings to the signed reference-runner records, bundles, seal note 2 and the PA smoke gate (FluPAZ == FluZ bitwise) |
| `topas-c2/case-16..21.json`, `topas-c2/report-only/case-11..13.json`, `topas-c2/summary.json` | per-case campaign-2 TOPAS point values (blind evidence; non-evidence THIN re-runs with the PA / PV scorers) |
| `grading/cons5-c2.json` | S8b campaign 2: CONS-5 of every campaign-2 unit (PASS; 0 of 31 violate) |
| `grading/main-c2.json` | S8b campaign 2: main 1-7 + THIN 11-13, 17 controls (all FAIL as required); BUILD-Z / DIST / THIN FAIL, LAT-FRAG-He PASS, TD-FULL-N He and C PASS, ATT report-only |
| `grading/heldout-c2.json` | S8b campaign 2: held-out 8-10 graded once (TD-FULL-N and ATT seen-reference) |
| `grading/blind-c2.json` | S8b campaign 2: blind 16-21 graded once (incl. THIN-PA and THIN-PV; THIN-PV readings He B, C C, O C) |
| `grading/report.md` | generated by `v3009_grade.py report` (counts and verdicts) |

The topas and summary records are ungraded inputs; the grading records are produced by `validation/scripts/nuclear/v3009_grade.py` (S8b).

Campaign-2 grading (2026-12-15, graded once, blind cases unsealed by `blind-c2.json`): CONS-5 PASS for all 31 units; 17/17 negative controls FAIL (discriminating). Row verdicts (main / held-out / blind): BUILD-Z FAIL for He, C, O in every set; DIST He FAIL / FAIL / PASS, C and O FAIL; LAT-FRAG He PASS, C and O FAIL; TD-FULL-N He PASS, C PASS, O FAIL / PASS (seen-reference) / FAIL; THIN, THIN-PA and THIN-PV FAIL for He, C, O (THIN-PA is bitwise identical to THIN, as pre-registered; THIN-PV readings He B, C C, O C, i.e. the He Z = 1 deficit is fast Z = 1 that ionmc does not emit, and the C / O Z_P - 2 / Z_P - 1 excess is a fragment-yield discrepancy consistent with, but not isolated to, the partial cross sections). ATT is report-only in campaign 2 and lies outside its 6 % everywhere. The plan §F integration criterion is not met; every FAIL is preserved; the disposition is requested from the operator (decision 0047 "Later validation outcome", plan Status 2026-12-15). Operator disposition 2026-12-15 (IR-20261215-104439-4BBA08): Option B, PR #97 stays unmerged, every record stands; plan amendment A-8 (Phase B1 warp-cpu backend parity and performance, B2 investigation, B3 campaign 3). Not a clinical claim.

Not a clinical claim.
